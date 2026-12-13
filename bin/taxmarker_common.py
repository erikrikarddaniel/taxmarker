# Written by Daniel Lundin and released under the MIT license, as part of nf-core/taxmarker.
"""Constants and helpers shared by the bin/ scripts, so that all of them treat names and gaps the same way."""
import gzip
import re
import unicodedata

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
