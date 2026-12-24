#!/usr/bin/env python3
# Written by Daniel Lundin and released under the MIT license, as part of nf-core/taxmarker.
import sys
from Bio import SeqIO
from taxmarker_common import GAP_CHARS, raxtax_lineage

alignment, taxonomy, out_fasta = sys.argv[1:4]

# Strip gap characters; IUPAC codes such as N stay (an uncertain call, not a gap).
# U becomes T: raxtax's parser accepts only DNA and panics on 'U'.
SEQ_TRANSLATION = str.maketrans({c: None for c in GAP_CHARS} | {'U': 'T', 'u': 't'})

tax = {}
with open(taxonomy) as fh:
    for line in fh:
        line = line.rstrip('\n')
        if not line:
            continue
        name, _, lineage = line.partition('\t')
        tax[name] = lineage

with open(out_fasta, 'w') as out_fh:
    for record in SeqIO.parse(alignment, 'fasta'):
        lineage = tax.get(record.id, '')
        raxtax_tax = raxtax_lineage(part.strip() for part in lineage.split(';'))
        seq = str(record.seq).translate(SEQ_TRANSLATION)
        print(f'>{record.id};tax={raxtax_tax};', file=out_fh)
        print(seq, file=out_fh)
