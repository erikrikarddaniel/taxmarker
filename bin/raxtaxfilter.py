#!/usr/bin/env python3
# Written by Daniel Lundin, with contributions from Auguste Gardette, and released under the MIT license, as part of nf-core/taxmarker.
import argparse
from collections import Counter
from Bio import SeqIO
from taxmarker_common import depth_outlier, disagreement, first_pass_flags, lineage_depth, rank_index, read_raxtax, read_taxonomy, unresolved_matcher


parser = argparse.ArgumentParser()
parser.add_argument('raxtax_out')
parser.add_argument('taxonomy')
parser.add_argument('alignment')
parser.add_argument('out_taxonomy')
parser.add_argument('out_alignment')
parser.add_argument('out_mislabels')
parser.add_argument('out_warnings')
parser.add_argument('--filter-rank', type=int, default=1,
                     help='Rank, counted from the deepest rank of the taxonomy (1 = most specific), at which the best raxtax '
                          'hit must agree with the declared taxonomy; disagreement there '
                          'flags the sequence as a likely mislabel.')
parser.add_argument('--min-confidence', type=float, default=0.0,
                    help='Minimum raxtax confidence at --filter-rank for a disagreement to be flagged.')
parser.add_argument('--folds', help='Table of the folds of the second pass, from raxtaxfolds.py.')
parser.add_argument('--second-pass-out', nargs='*', default=[], help='raxtax.out of every fold of the second pass.')
parser.add_argument('--leave-out-rank', type=int, default=0,
                    help='Rank, counted from the deepest rank of the taxonomy, whose taxa were left out in the second pass (see raxtaxfolds.py).')
parser.add_argument('--unresolved-pattern', default='',
                    help='Regular expression for placeholder rank names, which are no evidence in the second pass.')
opts = parser.parse_args()

tax = read_taxonomy(opts.taxonomy)
check_index = rank_index(tax, opts.filter_rank)
with open(opts.out_warnings, 'w') as out:
    if sum(1 for lineage in tax.values() if not 0 <= check_index < len(lineage)) * 2 > len(tax):
        print(f'Most lineages do not reach rank {opts.filter_rank} of the deepest lineage '
              f'({lineage_depth(tax)} ranks), so most sequences are not checked by the first pass.', file=out)
    outlier = depth_outlier(tax)
    if outlier:
        print(f'The deepest lineage has {outlier[0]} ranks, but most lineages have {outlier[1]}, '
              f'so rank {opts.filter_rank} is counted from a rank that most lineages lack.', file=out)
flagged = first_pass_flags(tax, read_raxtax(opts.raxtax_out), opts.filter_rank, opts.min_confidence)

if opts.folds:
    # Second pass: each fold was classified against a database of the other folds, without the sequences the
    # first pass doubted. Every rank above the left-out one is checked, as a taxon of the left-out group can only
    # be found at the ranks above it; a rank is skipped when the declared taxon has no member in the database or
    # when a name is a placeholder.
    unresolved = unresolved_matcher(opts.unresolved_pattern)
    leave_out = rank_index(tax, opts.leave_out_rank)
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
            for index in range(min(leave_out, len(declared)) - 1, -1, -1):
                taxon = tuple(declared[:index + 1])
                if in_all[taxon] - in_fold[(fold[name], taxon)] < 1:
                    continue
                best = disagreement(declared, candidates, index, opts.min_confidence)
                if best is not None and not (unresolved(declared[index]) or unresolved(best[0][index])):
                    flagged[name] = {'original': declared, 'predicted': best[0], 'confidence': best[1],
                                     'mismatch_rank': index + 1, 'method': 'raxtax_leaveout'}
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
    # original_label_exclusion, identical_seq_other_taxon and stem_only_placement are sativa-epang's;
    # raxtax has no equivalent, so NA keeps the schema identical for the merged final report.
    print('seq_name\toriginal_label\tpredicted_label\tlwr\toriginal_label_exclusion\tmismatch_rank\tmethod\t'
          'identical_seq_other_taxon\tstem_only_placement', file=fh)
    for name in sorted(flagged):
        info = flagged[name]
        print(f"{name}\t{';'.join(info['original'])}\t{';'.join(info['predicted'])}\t"
              f"{info['confidence']:.6f}\tNA\t{info['mismatch_rank']}\t{info['method']}\tNA\tNA", file=fh)
