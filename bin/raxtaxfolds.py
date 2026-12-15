#!/usr/bin/env python3
# Written by Daniel Lundin and released under the MIT license, as part of nf-core/taxmarker.
"""Split a raxtax-formatted reference set into folds for a leave-group-out classification.

The sequences with the same taxon at --leave-out-rank are in the same fold, and each fold comes with a
database of the sequences of the other folds. A sequence the first raxtax pass flagged with at least
--remove-confidence is in no database, but is still in a fold. A sequence whose lineage does not reach
the rank belongs to no fold (0): it is in every database and is not queried.

Writes <prefix>.folds.tsv and, for each fold with a non-empty database, <prefix>.fold<N>.query.fasta
and <prefix>.fold<N>.database.fasta.
"""
import argparse
from taxmarker_common import deal_folds, first_pass_flags, leave_out_group, read_raxtax, read_taxonomy

parser = argparse.ArgumentParser()
parser.add_argument('raxtax_out')
parser.add_argument('taxonomy')
parser.add_argument('raxtax_fasta')
parser.add_argument('prefix')
parser.add_argument('--filter-rank', type=int, default=1,
                    help='Leaf-counted rank of the first pass, as for raxtaxfilter.py.')
parser.add_argument('--leave-out-rank', type=int, required=True,
                    help='Leaf-counted rank (1 = most specific) whose taxa are left out together.')
parser.add_argument('--folds', type=int, default=10, help='Number of folds.')
parser.add_argument('--remove-confidence', type=float, default=0.5,
                    help='Confidence from which a sequence flagged by the first pass leaves the databases.')
opts = parser.parse_args()

tax = read_taxonomy(opts.taxonomy)
removed = set(first_pass_flags(tax, read_raxtax(opts.raxtax_out), opts.filter_rank, opts.remove_confidence))

records = []
with open(opts.raxtax_fasta) as fh:
    for line in fh:
        if line.startswith('>'):
            records.append([line[1:].split(';', 1)[0], [line]])
        else:
            records[-1][1].append(line)

group = {name: leave_out_group(tax[name], opts.leave_out_rank) if name in tax else None for name, _ in records}
fold_of_group = deal_folds([g for g in group.values() if g is not None], opts.folds)
fold = {name: fold_of_group[g] if g is not None else 0 for name, g in group.items()}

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
