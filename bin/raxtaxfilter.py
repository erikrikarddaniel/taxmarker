#!/usr/bin/env python3
# Written by Daniel Lundin, with contributions from Auguste Gardette, and released under the MIT license, as part of nf-core/taxmarker.
import argparse
from collections import Counter
from Bio import SeqIO
from taxmarker_common import best_hit, first_pass_flags, read_raxtax, read_taxonomy


parser = argparse.ArgumentParser()
parser.add_argument('raxtax_out')
parser.add_argument('taxonomy')
parser.add_argument('alignment')
parser.add_argument('out_taxonomy')
parser.add_argument('out_alignment')
parser.add_argument('out_mislabels')
parser.add_argument('--filter-rank', type=int, default=1,
                     help='Leaf-counted rank (1 = most specific) at which the best raxtax '
                          'hit must agree with the declared taxonomy; disagreement there '
                          'flags the sequence as a likely mislabel.')
parser.add_argument('--min-confidence', type=float, default=0.0,
                    help='Minimum raxtax confidence at --filter-rank for a disagreement to be flagged.')
parser.add_argument('--folds', help='Table of the folds of the second pass, from raxtaxfolds.py.')
parser.add_argument('--second-pass-out', nargs='*', default=[], help='raxtax.out of every fold of the second pass.')
parser.add_argument('--leave-out-rank', type=int, default=0,
                    help='Leaf-counted rank whose taxa were left out in the second pass (see raxtaxfolds.py).')
opts = parser.parse_args()

tax = read_taxonomy(opts.taxonomy)
flagged = first_pass_flags(tax, read_raxtax(opts.raxtax_out), opts.filter_rank, opts.min_confidence)

if opts.folds:
    # Second pass: each fold was classified against a database of the other folds, without the sequences the
    # first pass flagged. Every rank above --leave-out-rank is checked, as a taxon of the left-out group can only
    # be found at the ranks above it, and a rank is skipped when the declared taxon has no member in the database.
    fold, in_database = {}, {}
    with open(opts.folds) as fh:
        next(fh)
        for line in fh:
            name, k, flag = line.rstrip('\n').split('\t')
            fold[name], in_database[name] = int(k), flag == '1'
    in_all, in_fold = Counter(), Counter()
    for name, lineage in tax.items():
        if in_database.get(name):
            for i in range(len(lineage)):
                in_all[tuple(lineage[:i + 1])] += 1
                in_fold[(fold[name], tuple(lineage[:i + 1]))] += 1
    for path in opts.second_pass_out:
        for name, candidates in read_raxtax(path).items():
            declared = tax.get(name)
            if declared is None or name in flagged:
                continue
            for index in range(len(declared) - opts.leave_out_rank - 1, -1, -1):
                taxon = tuple(declared[:index + 1])
                if in_all[taxon] - in_fold[(fold[name], taxon)] < 1:
                    continue
                best = best_hit(candidates, index)
                if best is not None and declared[index] != best[0][index] and best[1] >= opts.min_confidence:
                    flagged[name] = {'original': declared, 'predicted': best[0], 'confidence': best[1],
                                     'mismatch_rank': index + 1}
                    break

kept_names = set(tax) - set(flagged)

with open(opts.out_taxonomy, 'w') as fh:
    for name in sorted(kept_names):
        print(f"{name}\t{';'.join(tax[name])}", file=fh)

with open(opts.out_alignment, 'w') as fh:
    for record in SeqIO.parse(opts.alignment, 'fasta'):
        if record.id in kept_names:
            print(f">{record.id}", file=fh)
            print(str(record.seq), file=fh)

with open(opts.out_mislabels, 'w') as fh:
    # original_label_exclusion is sativa-epang's; raxtax has no equivalent, so NA keeps
    # the schema identical for the merged final report.
    print('seq_name\toriginal_label\tpredicted_label\tlwr\toriginal_label_exclusion\tmismatch_rank\tmethod', file=fh)
    for name in sorted(flagged):
        info = flagged[name]
        print(f"{name}\t{';'.join(info['original'])}\t{';'.join(info['predicted'])}\t"
              f"{info['confidence']:.6f}\tNA\t{info['mismatch_rank']}\traxtax", file=fh)
