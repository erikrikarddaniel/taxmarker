#!/usr/bin/env python3
# Written by Daniel Lundin and released under the MIT license, as part of nf-core/taxmarker.
"""Split a raxtax-formatted reference set into folds for a leave-group-out classification.

The sequences with the same taxon at --leave-out-rank are in the same fold, and each fold comes with a
database of the sequences of the other folds. A sequence the first raxtax pass doubts, with at least
--remove-confidence, at the filter rank or above, is in no database, but is still in a fold. The rank is
counted from the deepest rank of the taxonomy, so a lineage shortened at an unresolved rank is left out with
its taxon. A sequence whose lineage stops above the rank belongs to no fold (0): it is in every database
and is not queried.

Writes <prefix>.folds.tsv, <prefix>.warnings.txt (empty when there is nothing to warn about) and, for each fold with a non-empty database, <prefix>.fold<N>.query.fasta
and <prefix>.fold<N>.database.fasta.
"""
import argparse
import sys
from taxmarker_common import deal_folds, depth_outlier, doubted_by_first_pass, leave_out_group, rank_index, lineage_depth, read_raxtax, read_taxonomy, unresolved_matcher

parser = argparse.ArgumentParser()
parser.add_argument('raxtax_out')
parser.add_argument('taxonomy')
parser.add_argument('raxtax_fasta')
parser.add_argument('prefix')
parser.add_argument('--filter-rank', type=int, default=1,
                    help='Rank of the first pass, counted as for raxtaxfilter.py.')
parser.add_argument('--leave-out-rank', type=int, required=True,
                    help='Rank, counted from the deepest rank of the taxonomy (1 = most specific), whose taxa are left out together.')
parser.add_argument('--folds', type=int, default=10, help='Number of folds.')
parser.add_argument('--remove-confidence', type=float, default=0.5,
                    help='Confidence from which a sequence the first pass doubts leaves the databases.')
parser.add_argument('--min-confidence', type=float, default=None,
                    help='Confidence of the flags of the pipeline; when lower than --remove-confidence, it is the one used, '
                         'so that no flagged sequence stays in a database.')
parser.add_argument('--unresolved-pattern', default='', help='Regular expression for placeholder rank names, which are no evidence above the filter rank.')
opts = parser.parse_args()

tax = read_taxonomy(opts.taxonomy)
remove_confidence = opts.remove_confidence if opts.min_confidence is None else min(opts.remove_confidence, opts.min_confidence)
removed = doubted_by_first_pass(tax, read_raxtax(opts.raxtax_out), opts.filter_rank, opts.leave_out_rank,
                                remove_confidence, unresolved_matcher(opts.unresolved_pattern))

records = []
with open(opts.raxtax_fasta) as fh:
    for line in fh:
        if line.startswith('>'):
            records.append([line[1:].split(';', 1)[0], [line]])
        else:
            records[-1][1].append(line)

index = rank_index(tax, opts.leave_out_rank)
group = {name: leave_out_group(tax[name], index) if name in tax else None for name, _ in records}
fold_of_group = deal_folds([g for g in group.values() if g is not None], opts.folds)
fold = {name: fold_of_group[g] if g is not None else 0 for name, g in group.items()}
if not fold_of_group:
    sys.exit(f'no sequence has a taxon at rank {opts.leave_out_rank}: the deepest lineage has {lineage_depth(tax)} ranks')
with open(f'{opts.prefix}.warnings.txt', 'w') as out:
    if sum(1 for k in fold.values() if k == 0) * 2 > len(fold):
        print(f'Most sequences are in no fold, as their lineages stop above rank {opts.leave_out_rank} '
              f'of the deepest lineage ({lineage_depth(tax)} ranks), so the second pass checks few sequences.', file=out)
    outlier = depth_outlier(tax)
    if outlier:
        print(f'The deepest lineage has {outlier[0]} ranks, but most lineages have {outlier[1]}, '
              f'so rank {opts.leave_out_rank} is counted from a rank that most lineages lack.', file=out)

with open(f'{opts.prefix}.folds.tsv', 'w') as out:
    print('seq_name\tfold\tin_database', file=out)
    for name, _ in records:
        print(f'{name}\t{fold[name]}\t{int(name not in removed)}', file=out)

for k in sorted(set(fold.values()) - {0}):
    database = [text for name, text in records if name not in removed and fold[name] != k]
    if not database:
        continue
    with open(f'{opts.prefix}.fold{k}.query.fasta', 'w') as out:
        out.writelines(''.join(text) for name, text in records if fold[name] == k)
    with open(f'{opts.prefix}.fold{k}.database.fasta', 'w') as out:
        out.writelines(''.join(text) for text in database)
