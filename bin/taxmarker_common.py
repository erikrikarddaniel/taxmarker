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
            hits[query.split(';', 1)[0]].append((lineage.split(','), [float(c) for c in confidences.split(',')]))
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


def first_pass_flags(tax, hits, filter_rank, min_confidence):
    """The sequences whose best hit disagrees with the declared taxon at the rank `filter_rank`
    (counted from the leaf, from 1) with at least `min_confidence`: {name: original, predicted,
    confidence, mismatch_rank}. A taxon with no member besides the sequence itself is not checked,
    as raxtax never sees the sequence it classifies."""
    members = Counter(tuple(lineage[:i + 1]) for lineage in tax.values() for i in range(len(lineage)))
    flagged = {}
    for name, candidates in hits.items():
        declared = tax.get(name)
        if declared is None:
            continue
        index = len(declared) - filter_rank
        if index < 0 or members[tuple(declared[:index + 1])] < 2:
            continue
        best = best_hit(candidates, index)
        if best is None:
            continue
        predicted, confidence = best
        if declared[index] != predicted[index] and confidence >= min_confidence:
            flagged[name] = {'original': declared, 'predicted': predicted, 'confidence': confidence,
                             'mismatch_rank': index + 1}
    return flagged


def leave_out_group(declared, rank):
    """The taxon at `rank` (counted from the leaf, from 1) as its lineage down to it, or None when
    the lineage is shorter."""
    index = len(declared) - rank
    return tuple(declared[:index + 1]) if index >= 0 else None


def deal_folds(groups, folds):
    """{group: fold number from 1}: the groups in an order that depends on their names only, dealt
    in turn, so the same input gives the same folds on every run."""
    ordered = sorted(set(groups), key=lambda g: (zlib.crc32(';'.join(g).encode()), g))
    return {g: i % folds + 1 for i, g in enumerate(ordered)}
