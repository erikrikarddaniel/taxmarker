# Written by Daniel Lundin and released under the MIT license, as part of nf-core/taxmarker.
"""Constants shared by the bin/ scripts, so that all of them treat names and gaps the same way."""
import gzip
import re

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
BACKBONE_COLUMNS = ('name', 'rank', 'kingdom', 'status', 'accepted_name', 'classification', 'id')
# The ranks of a placement, coarsest first, and those whose names the table holds.
BACKBONE_RANKS = ('kingdom', 'phylum', 'class', 'order', 'family', 'genus', 'species')
BACKBONE_NAMED = ('class', 'order', 'family', 'genus', 'species')


# CoL statuses of a usage that is not accepted: synonym, ambiguous synonym, misapplied.
def is_any_synonym(status):
    return 'synonym' in status or 'misapplied' in status
