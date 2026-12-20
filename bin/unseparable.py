#!/usr/bin/env python3
# Written by Daniel Lundin and released under the MIT license, as part of nf-core/taxmarker.
"""Find species that the marker cannot separate from a neighbour, among the flags of the placement.

A flag at the species rank sends species A to species B: the lineages differ first at the last rank of the sequence's own lineage.
When a large share of the sequences of A is sent to the same B, the flags say that the marker does not tell A from B, not that the sequences are mislabelled.
Writes <pairs>, one row per (A, B) with at least one such flag and its verdict, and <flags>, the flags
that remain after the sequences of the pairs that are not separable are taken out.
"""
import argparse
import csv
import sys
from collections import Counter
from taxmarker_common import read_taxonomy

parser = argparse.ArgumentParser(description=__doc__)
parser.add_argument('mislabels')
parser.add_argument('taxonomy', help='seq_name<TAB>lineage of the sequences that were placed')
parser.add_argument('out_pairs')
parser.add_argument('out_flags')
parser.add_argument('--selection', help='selection.tsv of the clustering, to count the sequences each placed representative stands for')
parser.add_argument('--min-share', type=float, default=0.5,
                    help='Share of the sequences of a species that is flagged towards one other species, over the placed ones and over all they stand for, at or above which the pair is not separable.')
parser.add_argument('--min-placed', type=int, default=5,
                    help='Placed sequences a species needs for its share to count.')
opts = parser.parse_args()

# A species is the lineage of the sequence here, not original_label, and is normalised as misreport.py does it.
lineage = {name: ';'.join(ranks) for name, ranks in read_taxonomy(opts.taxonomy).items()}
placed = Counter(lineage.values())

# Identical correct sequences collapse into one representative while divergent mislabelled ones stay apart, so the
# share is also counted over every cluster member.
size = Counter()
if opts.selection:
    with open(opts.selection) as fh:
        members = list(csv.DictReader(fh, delimiter='\t'))
    representative = {(m['cluster_id'], m['taxon']): m['seq_name'] for m in members if m['is_representative'] == 'True'}
    size.update(representative[m['cluster_id'], m['taxon']] for m in members)
    missing = sorted(set(lineage) - set(size))
    if missing:
        sys.exit(f'{len(missing)} placed sequences are not representatives in {opts.selection}, for example {missing[0]}')
else:
    size.update(lineage.keys())
sequences = Counter()
for name, species in lineage.items():
    sequences[species] += size[name]

with open(opts.mislabels) as fh:
    reader = csv.DictReader(fh, delimiter='\t')
    header = reader.fieldnames
    rows = list(reader)


def species_flag(row):
    return int(row['mismatch_rank']) == len(lineage[row['seq_name']].split(';'))


unplaced = sorted({row['seq_name'] for row in rows if row['seq_name'] not in lineage})
if unplaced:
    sys.exit(f'{len(unplaced)} flagged sequences are not in the taxonomy of the placed sequences, for example {unplaced[0]}')


def pair(row):
    species = lineage[row['seq_name']]
    # The proposed lineage can go deeper than the species, below a lineage that stops at the genus for instance.
    return species, ';'.join(row['predicted_label'].split(';')[:len(species.split(';'))])


flagged = Counter()
flagged_sequences = Counter()
for row in rows:
    if species_flag(row):
        flagged[pair(row)] += 1
        flagged_sequences[pair(row)] += size[row['seq_name']]
pairs = []
for (species, neighbour), n in flagged.items():
    share = n / placed[species]
    sequence_share = flagged_sequences[species, neighbour] / sequences[species]
    verdict = 'not_separable' if placed[species] >= opts.min_placed and min(share, sequence_share) >= opts.min_share else 'mislabel'
    pairs.append((species, neighbour, placed[species], n, share,
                  sequences[species], flagged_sequences[species, neighbour], sequence_share, verdict))
pairs.sort(key=lambda p: (-p[4], p[0], p[1]))
not_separable = {(p[0], p[1]) for p in pairs if p[-1] == 'not_separable'}

with open(opts.out_pairs, 'w') as out:
    print('species\tneighbour\tplaced\tflagged\tshare\tsequences\tflagged_sequences\tsequence_share\tverdict', file=out)
    for species, neighbour, n_placed, n, share, n_sequences, n_flagged_sequences, sequence_share, verdict in pairs:
        print(f'{species}\t{neighbour}\t{n_placed}\t{n}\t{share:.3f}\t{n_sequences}\t{n_flagged_sequences}\t{sequence_share:.3f}\t{verdict}', file=out)

with open(opts.out_flags, 'w') as out:
    if header is None:
        sys.exit(0)
    writer = csv.DictWriter(out, fieldnames=header, delimiter='\t', lineterminator='\n')
    writer.writeheader()
    writer.writerows(row for row in rows if not (species_flag(row) and pair(row) in not_separable))
