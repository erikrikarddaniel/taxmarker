#!/usr/bin/env python3
# Written by Daniel Lundin, with contributions from Auguste Gardette, and released under the MIT license, as part of nf-core/taxmarker.
import argparse
import json
import sys
from taxmarker_common import MISLABELS_COLUMNS, read_taxonomy

parser = argparse.ArgumentParser()
parser.add_argument('mis_file')
parser.add_argument('manifest_file')
parser.add_argument('taxonomy_file', help='The taxonomy sativa-epang was given, for the declared lineages.')
parser.add_argument('mislabels_tsv')
parser.add_argument('summary_txt')
parser.add_argument('--min-lwr', type=float, default=0.5,
                     help='Minimum confidence at the mismatching rank required to trust it enough to flag a mislabel.')
opts = parser.parse_args()

# .mis rows: SeqID, MislabeledLevel, OriginalLabel, ProposedLabel, Confidence, OriginalTaxonomyPath,
# ProposedTaxonomyPath, PerRankConfidence. The columns sativa-epang appends after these are read by
# header name, NA when absent: OriginalLabelExclusion (0.10.2+), IdenticalSeqOtherTaxon and
# StemOnlyPlacement (0.10.6+). Other extra columns are ignored.
# original_label is the declared lineage, from the taxonomy by sequence name. OriginalTaxonomyPath is the lineage
# of the sequence in sativa-epang's taxonomic tree, which names the merged taxon with -merge-identical, fills an
# empty rank inside a lineage with a parentN_ name and can stop above taxa that hold only that sequence. mismatch_rank still comes from the two .mis paths, so that it
# is the rank sativa-epang tested and lwr is the confidence of: the first token where they differ, because
# MislabeledLevel is a rank name, not a position.
declared = read_taxonomy(opts.taxonomy_file)
EXTRA_COLUMNS = {
    'OriginalLabelExclusion': 'original_label_exclusion',
    'IdenticalSeqOtherTaxon': 'identical_seq_other_taxon',
    'StemOnlyPlacement': 'stem_only_placement',
}
rows = []
extra_cols = {}
with open(opts.mis_file) as fh:
    for line in fh:
        line = line.rstrip('\n')
        if line.startswith(';SeqID\t'):
            header = line[1:].split('\t')
            extra_cols = {name: header.index(mis_name) for mis_name, name in EXTRA_COLUMNS.items() if mis_name in header}
            continue
        if not line or line.startswith(';'):
            continue
        fields = line.split('\t')
        seq_name, _level, _original, _proposed, confidence, original_path, proposed_path, _per_rank = fields[:8]
        extra = {name: fields[extra_cols[name]] if name in extra_cols and extra_cols[name] < len(fields) else 'NA'
                 for name in EXTRA_COLUMNS.values()}
        if seq_name not in declared:
            print(f"WARNING: {seq_name} is not in {opts.taxonomy_file}; its original_label is sativa-epang's OriginalTaxonomyPath",
                  file=sys.stderr)
        original_label = ';'.join(declared[seq_name]) if seq_name in declared else original_path
        original_ranks = original_path.split(';')
        proposed_ranks = proposed_path.split(';')
        mismatch_rank = None
        for i, (o, p) in enumerate(zip(original_ranks, proposed_ranks)):
            if o != p:
                mismatch_rank = i + 1
                break
        if mismatch_rank is None and len(original_ranks) != len(proposed_ranks):
            # One path is a prefix of the other: the mismatch is the first rank past the shared prefix.
            mismatch_rank = min(len(original_ranks), len(proposed_ranks)) + 1
        rows.append({
            'seq_name': seq_name,
            'original_label': original_label,
            'predicted_label': proposed_path,
            'lwr': float(confidence),
            'mismatch_rank': mismatch_rank,
            'method': 'sativa',
            **extra,
        })

with open(opts.mislabels_tsv, 'w') as fh:
    print('\t'.join(MISLABELS_COLUMNS), file=fh)
    for row in rows:
        if row['lwr'] >= opts.min_lwr:
            print('\t'.join(str(row[column]) for column in MISLABELS_COLUMNS), file=fh)

with open(opts.manifest_file) as fh:
    n_leaves = json.load(fh)['n_leaves']

with open(opts.summary_txt, 'w') as fh:
    # .mis lists only flagged sequences, so the total scored comes from manifest.json.
    print(f"sequences scored: {n_leaves}", file=fh)
    print(f"min_lwr threshold: {opts.min_lwr}", file=fh)
    print(f"putative mislabels: {sum(1 for r in rows if r['lwr'] >= opts.min_lwr)}", file=fh)
