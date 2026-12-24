# Written by Daniel Lundin and released under the MIT license, as part of nf-core/taxmarker.
"""Constants and helpers shared by the bin/ scripts, so that all of them treat names and gaps the same way."""
import gzip
import re
import unicodedata
import zlib
from collections import Counter, defaultdict

# Tree tools such as RAxML-NG and EPA-ng can mangle other characters in leaf names,
# which would desync the alignment and taxonomy names from the tree's.
# Replacing them up front keeps all three identical.
UNSAFE_CHARS = re.compile(r'[^A-Za-z0-9_.|/-]')


def sanitize(name):
    return UNSAFE_CHARS.sub('_', name)


# Inputs may be gzipped; their name says so.
def opener(path):
    return gzip.open(path, 'rt') if path.endswith('.gz') else open(path)


# Alignment gap and missing-data characters. IUPAC ambiguity codes such as N count as
# sequence: they are an uncertain base call, not an absent one.
GAP_CHARS = '-.?'


# Columns of the mislabels table that SATIVAEPANG_MISREPORT and RAXTAXFILTER write and the workflow
# concatenates under one header. identical_seq_other_taxon and stem_only_placement come after method,
# so that reading the other columns by position keeps working.
MISLABELS_COLUMNS = ('seq_name', 'original_label', 'predicted_label', 'lwr', 'original_label_exclusion',
                     'mismatch_rank', 'method', 'identical_seq_other_taxon', 'stem_only_placement')


# A rank may carry a prefix of one to three letters and two underscores (UNITE's `k__`,
# GTDB's `d__`); the name is what follows it.
RANK_PREFIX = re.compile('^[A-Za-z]{1,3}__')


def rank_name(rank):
    return RANK_PREFIX.sub('', rank.strip(), count=1)


# Columns of the taxonomic backbone table that TAXONOMYBACKBONE_BUILD writes and
# TAXONOMYBACKBONE_CHECK reads: one row per usage of a name at one of BACKBONE_NAMED, so a
# homonym has several. The classification is the accepted placement above the usage.
# `extinct` (true for a fossil name) is optional, so that tables built before it still read.
BACKBONE_COLUMNS = ('name', 'rank', 'kingdom', 'status', 'accepted_name', 'classification', 'id')
BACKBONE_OPTIONAL = ('extinct',)
# The ranks of a placement, coarsest first, and those whose names the table holds.
BACKBONE_RANKS = ('kingdom', 'phylum', 'class', 'order', 'family', 'genus', 'species')
BACKBONE_NAMED = ('class', 'order', 'family', 'genus', 'species')


# CoL statuses of a usage that is not accepted: synonym, ambiguous synonym, misapplied.
def is_any_synonym(status):
    return 'synonym' in status or 'misapplied' in status


# Lineage names of prokaryotes, which the Catalogue of Life is not the backbone of: the
# domains, and the kingdoms the CoL gives them. subworkflows/local/taxonomy_backbone's
# needsBackbone() has the same list.
PROKARYOTES = {'bacteria', 'archaea', 'prokaryota', 'bacillati', 'pseudomonadati', 'fusobacteriati', 'thermotogati',
               'methanobacteriati', 'nanobdellati', 'promethearchaeati', 'thermoproteati'}

# Cyrillic letters that look like Latin ones, as a few CoL names carry them (Pyrenopeziza
# pоаe), and dashes other than the hyphen-minus (unguis‐cati).
HOMOGLYPHS = str.maketrans('аеорсухіјѕАВЕКМНОРСТХ‐‑‒–—', 'aeopcyxijsABEKMHOPCTX-----')


def fold(name):
    """A name in plain letters: diacritics dropped (Kovácikia: Kovacikia), Cyrillic
    look-alikes and dashes made Latin and hyphens, so that names written either way meet."""
    name = unicodedata.normalize('NFKD', name.translate(HOMOGLYPHS))
    return ''.join(c for c in name if not unicodedata.combining(c))


def read_taxonomy(path):
    """{sequence name: [rank, ...]} from a tab-separated taxonomy file."""
    tax = {}
    with open(path) as fh:
        for line in fh:
            line = line.rstrip('\n')
            if not line:
                continue
            name, _, lineage = line.partition('\t')
            tax[name] = [r.strip() for r in lineage.split(';')]
    return tax


# raxtax separates the ranks by commas, so a comma inside a name is escaped in its input, and with it
# the escape character, so that read_raxtax gives every name back as it was.
def raxtax_lineage(ranks):
    return ','.join(rank.replace('%', '%25').replace(',', '%2C') for rank in ranks)


def read_raxtax(path):
    """{sequence name: [(predicted lineage, confidence per rank), ...]} from raxtax.out.
    raxtax reports the full FASTA header (`name;tax=...;`) as the query."""
    hits = defaultdict(list)
    with open(path) as fh:
        for line in fh:
            line = line.rstrip('\n')
            if not line:
                continue
            query, lineage, confidences, _local_signal, _global_signal = line.split('\t')
            ranks = [rank.replace('%2C', ',').replace('%25', '%') for rank in lineage.split(',')]
            hits[query.split(';', 1)[0]].append((ranks, [float(c) for c in confidences.split(',')]))
    return hits


def best_hit(candidates, index):
    """The candidate raxtax is most sure of at the rank `index` (counted from the root, from 0),
    ties going to the more confident species: (predicted lineage, confidence), or None when
    no candidate reaches that rank."""
    reaching = [c for c in candidates if len(c[1]) > index]
    if not reaching:
        return None
    predicted, confidences = max(reaching, key=lambda c: (c[1][index], c[1][-1]))
    return predicted, confidences[index]


def taxon_counts(tax):
    """{lineage down to a rank: number of sequences in that taxon}."""
    return Counter(tuple(lineage[:i + 1]) for lineage in tax.values() for i in range(len(lineage)))


def unresolved_matcher(pattern):
    """A function telling whether a rank name is a placeholder: `pattern` is searched in the name
    without its rank prefix, as PREPAREINPUT does. No pattern matches nothing."""
    regex = re.compile(pattern) if pattern else None
    return lambda name: regex is not None and regex.search(rank_name(name)) is not None


def disagreement(declared, candidates, index, min_confidence):
    """(predicted lineage, confidence) when the best hit names another taxon than `declared` at
    the rank `index` (counted from the root, from 0) with at least `min_confidence`, else None."""
    best = best_hit(candidates, index)
    if best is not None and declared[index] != best[0][index] and best[1] >= min_confidence:
        return best
    return None


def first_pass_flags(tax, hits, filter_rank, min_confidence):
    """The sequences whose best hit disagrees with the declared taxon at the rank `filter_rank`
    (counted from the deepest rank of the taxonomy, from 1) with at least `min_confidence`: {name:
    original, predicted, confidence, mismatch_rank}. A lineage that stops above that rank, or a taxon
    with no member besides the sequence itself, is not checked, as raxtax never sees the sequence it
    classifies."""
    members = taxon_counts(tax)
    index = rank_index(tax, filter_rank)
    flagged = {}
    for name, candidates in hits.items():
        declared = tax.get(name)
        if declared is None:
            continue
        if not 0 <= index < len(declared) or members[tuple(declared[:index + 1])] < 2:
            continue
        best = disagreement(declared, candidates, index, min_confidence)
        if best is not None:
            flagged[name] = {'original': declared, 'predicted': best[0], 'confidence': best[1],
                             'mismatch_rank': index + 1, 'method': 'raxtax'}
    return flagged


def doubted_by_first_pass(tax, hits, filter_rank, leave_out_rank, confidence, unresolved):
    """The sequences the first pass doubts: the best hit names another taxon with at least `confidence`
    at the rank `filter_rank` or at any rank above it, and at the rank just above the left-out one even
    when the lineage is shortened below the filter rank. Above the filter rank a placeholder name,
    declared or predicted, is no evidence. They are left out of the references of the second pass, so
    that a wrong sequence does not flag its mates, however far up its lineage is wrong."""
    members = taxon_counts(tax)
    filter_index = rank_index(tax, filter_rank)
    covered = rank_index(tax, leave_out_rank) - 1
    doubted = set()
    for name, candidates in hits.items():
        declared = tax.get(name)
        if declared is None:
            continue
        for index in range(min(len(declared) - 1, max(filter_index, covered)), -1, -1):
            if members[tuple(declared[:index + 1])] < 2:
                continue
            best = disagreement(declared, candidates, index, confidence)
            if best is not None and (index == filter_index or not (unresolved(declared[index]) or unresolved(best[0][index]))):
                doubted.add(name)
                break
    return doubted


def lineage_depth(tax):
    """The number of ranks of the deepest lineage."""
    return max((len(lineage) for lineage in tax.values()), default=0)


def depth_outlier(tax):
    """(deepest, usual) lineage lengths when the deepest lineage is longer than the most common length, else None.
    Ranks are counted from the deepest lineage, so then every checked rank sits one or more steps lower than it does
    in the lineages most sequences have."""
    lengths = Counter(len(lineage) for lineage in tax.values())
    if not lengths:
        return None
    usual = max(lengths, key=lambda n: (lengths[n], n))
    return (lineage_depth(tax), usual) if lineage_depth(tax) > usual else None


def rank_index(tax, rank):
    """The position, counted from the root from 0, of the rank `rank` counted from the deepest rank of
    the taxonomy (1 is the most specific). A lineage the pipeline shortened at an unresolved rank keeps the
    position of its ranks, so that it is checked and left out with the rest of its taxon."""
    return lineage_depth(tax) - rank


def leave_out_group(declared, index):
    """The taxon at position `index` as its lineage down to it, or None when the lineage stops above."""
    return tuple(declared[:index + 1]) if 0 <= index < len(declared) else None


def deal_folds(groups, folds):
    """{group: fold number from 1}: the groups in an order that depends on their names only, dealt
    in turn, so the same input gives the same folds on every run."""
    ordered = sorted(set(groups), key=lambda g: (zlib.crc32(';'.join(g).encode()), g))
    return {g: i % folds + 1 for i, g in enumerate(ordered)}
