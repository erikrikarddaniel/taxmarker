#!/usr/bin/env python3
# Written by Daniel Lundin, with contributions from stev004, and released under the MIT license, as part of nf-core/taxmarker.
import sys
from Bio import SeqIO
from taxmarker_common import opener, sanitize, GAP_CHARS

taxonomy_in, sequences_in, uc_in, weights_in, out_taxonomy, out_sequences, out_selection, out_excluded, out_warnings = sys.argv[1:10]

weights = {}
if weights_in:
    with opener(weights_in) as fh:
        for line in fh:
            line = line.rstrip('\n')
            if not line:
                continue
            seq_id, weight = line.split('\t')
            weights[sanitize(seq_id)] = float(weight)

taxonomy = {}
with open(taxonomy_in) as fh:
    for line in fh:
        line = line.rstrip('\n')
        if not line:
            continue
        name, _, lineage = line.partition('\t')
        taxonomy[name] = lineage

records = {record.id: record for record in SeqIO.parse(sequences_in, 'fasta')}

def nongap_length(record):
    return sum(1 for ch in str(record.seq) if ch not in GAP_CHARS)

# vsearch --uc: S (seed) and H (hit) rows give cluster id (col 2) and sequence label (col 9); C rows are redundant.
cluster_of = {}
with opener(uc_in) as fh:
    for line in fh:
        line = line.rstrip('\n')
        if not line:
            continue
        fields = line.split('\t')
        record_type, cluster_id, seq_label = fields[0], fields[1], fields[8]
        if record_type in ('S', 'H'):
            cluster_of[seq_label] = cluster_id

# vsearch leaves out sequences outside its length limits, and says so only in its own log.
limits = 'By default it takes sequences of 32 to 50,000 bases'
excluded = sorted(name for name in records if name not in cluster_of)
if excluded and not cluster_of:
    sys.exit(f"VSEARCH left out every sequence. {limits}: change the limits in a config file, or use --skip_clustering.")

with open(out_excluded, 'w') as fh:
    print('seq_name\tlength', file=fh)
    for name in excluded:
        print(f"{name}\t{nongap_length(records[name])}", file=fh)

with open(out_warnings, 'w') as fh:
    if excluded:
        print(f"VSEARCH left out {len(excluded)} sequence(s), which no later step sees. {limits}: {', '.join(excluded)}", file=fh)

# Score is length fraction x weight, not rank within the cluster, so cluster size cannot swamp the weights.
groups = {}  # (cluster_id, taxon) -> [(seq_id, length, weight, score), ...]
for seq_id, cluster_id in cluster_of.items():
    taxon = taxonomy.get(seq_id)
    if taxon is None:
        continue
    # Input may be aligned: score on non-gap length, since raw length is the same for every record.
    length = nongap_length(records[seq_id])
    weight = weights.get(seq_id, 1.0)
    groups.setdefault((cluster_id, taxon), []).append([seq_id, length, weight, None])

representative_ids = set()
selection_rows = []
for (cluster_id, taxon), members in groups.items():
    max_length = max(m[1] for m in members)
    for m in members:
        m[3] = (m[1] / max_length) * m[2]
    members.sort(key=lambda m: m[3], reverse=True)
    representative = members[0][0]
    representative_ids.add(representative)
    for seq_id, length, weight, score in members:
        selection_rows.append((cluster_id, taxon, seq_id, length, weight, score, seq_id == representative))

with open(out_taxonomy, 'w') as fh:
    for name in sorted(representative_ids):
        print(f"{name}\t{taxonomy[name]}", file=fh)

SeqIO.write((records[name] for name in sorted(representative_ids)), out_sequences, 'fasta')

with open(out_selection, 'w') as fh:
    print('cluster_id\ttaxon\tseq_name\tlength\tweight\tscore\tis_representative', file=fh)
    for cluster_id, taxon, seq_id, length, weight, score, is_rep in sorted(selection_rows):
        print(f"{cluster_id}\t{taxon}\t{seq_id}\t{length}\t{weight:.6f}\t{score:.6f}\t{is_rep}", file=fh)
