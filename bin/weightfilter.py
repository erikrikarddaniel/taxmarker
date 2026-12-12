#!/usr/bin/env python3
# Written by Daniel Lundin, with contributions from stev004, and released under the MIT license, as part of nf-core/taxmarker.
import sys
from Bio import SeqIO
from Bio.Seq import Seq
from taxmarker_common import opener, sanitize, GAP_CHARS

taxonomy_in, sequences_in, weights_in, min_weight, out_taxonomy, out_sequences, out_ungapped, out_excluded = sys.argv[1:9]
min_weight = float(min_weight)

# Input may be aligned (ENSURE_ALIGNED runs later) but VSEARCH_CLUSTER needs plain sequences.
# Write a separate ungapped copy: degapping in place would make aligned input look unaligned to ENSURE_ALIGNED.
DEGAP = str.maketrans({c: None for c in GAP_CHARS})

weights = {}
if weights_in:
    with opener(weights_in) as fh:
        for line in fh:
            line = line.rstrip('\n')
            if not line:
                continue
            seq_id, weight = line.split('\t')
            weights[sanitize(seq_id)] = float(weight)

tax_rows = []
with open(taxonomy_in) as fh:
    for line in fh:
        line = line.rstrip('\n')
        if not line:
            continue
        name, _, rest = line.partition('\t')
        tax_rows.append((name, rest))

records = list(SeqIO.parse(sequences_in, 'fasta'))

kept, excluded = [], []
for record in records:
    weight = weights.get(record.id, 1.0)
    if weight >= min_weight:
        kept.append(record)
    else:
        excluded.append((record.id, weight))

if not kept:
    sys.exit(f"No sequence has a weight of at least --min_weight {min_weight}. Sequences without a weight from --sequence_weights or --upstream have weight 1.")

kept_names = {record.id for record in kept}

with open(out_taxonomy, 'w') as fh:
    for name, rest in tax_rows:
        if name in kept_names:
            print(f"{name}\t{rest}", file=fh)

SeqIO.write(kept, out_sequences, 'fasta')

def ungapped(record):
    # Seq.translate() is codon translation, so go through str. Copy the record: `kept` keeps its gaps.
    ungapped_record = record[:]
    ungapped_record.seq = Seq(str(record.seq).translate(DEGAP))
    return ungapped_record

SeqIO.write((ungapped(record) for record in kept), out_ungapped, 'fasta')

with open(out_excluded, 'w') as fh:
    print('seq_name\tweight\tmin_weight_threshold', file=fh)
    for name, weight in sorted(excluded):
        print(f"{name}\t{weight:.6f}\t{min_weight}", file=fh)
