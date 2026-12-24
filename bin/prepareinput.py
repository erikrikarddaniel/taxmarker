#!/usr/bin/env python3
# Written by Daniel Lundin, with contributions from stev004 and Auguste Gardette, and released under the MIT license, as part of nf-core/taxmarker.
import re
import sys
from Bio import SeqIO
from Bio.Seq import Seq
from taxmarker_common import GAP_CHARS, opener, rank_name, sanitize

taxonomy_in, sequences_in, taxonomy_out, sequences_out, warnings_out, aligned_out, unresolved_pattern = sys.argv[1:8]
try:
    unresolved = re.compile(unresolved_pattern) if unresolved_pattern else None
except re.error as err:
    sys.exit('--unresolved_rank_pattern is not a valid Python regular expression (a (?i) flag must come first): ' + str(err))

def find_duplicates(names):
    seen, dups = set(), set()
    for name in names:
        if name in seen:
            dups.add(name)
        seen.add(name)
    return dups

# --sequences may be FASTA, Clustal or PHYLIP, sniffed from content.
with opener(sequences_in) as fh:
    first_line = next((l.strip() for l in fh if l.strip()), '')
if first_line.startswith('>'):
    sequences_format = 'fasta'
elif first_line.upper().startswith('CLUSTAL'):
    sequences_format = 'clustal'
else:
    sequences_format = 'phylip-relaxed'

with opener(sequences_in) as fh:
    records = list(SeqIO.parse(fh, sequences_format))
warnings = []
problems = []

def embedded_taxonomy(record):
    # GTDB puts the taxonomy after the id.
    # A trailing `[key=value]` block (locus_tag, contig_len, ...) is dropped: it varies per record and would give same-taxon records different taxonomies.
    text = record.description[len(record.id):].strip()
    # A name in brackets, such as [Clostridium] innocuum, has no `=`.
    return re.split(r' \[[^][=]*=', text, maxsplit=1)[0]

# SATIVA reads a trailing placeholder or empty rank as a real taxon name, so every
# lineage must end at its last named rank. A rank matching the pattern is never the
# only one left: an annotated sequence keeps its first rank.
# Later steps compare lineages as text, so spaces around a rank would make two taxa of one.
def trim_lineage(lineage):
    ranks = [rank.strip() for rank in lineage.split(';')]
    while ranks:
        name = rank_name(ranks[-1])
        if not name or (len(ranks) > 1 and unresolved is not None and unresolved.search(name)):
            ranks.pop()
        else:
            break
    return ';'.join(ranks)

# EMBOSS seqret wrote this FASTA before, and the results stay the same if it is written
# as seqret did: whitespace and digits inside a sequence are removed, '.' and '~' gaps
# become '-', and missing data '?' becomes N in nucleotide sequences, where X becomes
# N too, and X in protein sequences. Other characters are dropped, with a warning.
NUCLEOTIDE = set('ACGTUBDHKMNRSVWYX?-.~')
IGNORED = re.compile(r'[\s0-9]')
INVALID = re.compile(r'[^A-Za-z*?.~-]')

def normalise(sequence):
    sequence = sequence.replace('.', '-').replace('~', '-')
    if set(sequence.upper()) <= NUCLEOTIDE:
        return sequence.replace('?', 'N').replace('X', 'N').replace('x', 'n')
    return sequence.replace('?', 'X')

embedded = [embedded_taxonomy(record) for record in records]

# Names are compared after sanitisation, as all later steps see them: a --taxonomy
# row A_1 names the sequence >A~1. Headers are stripped down to the bare id, since
# tree tools such as RAxML-NG and EPA-ng can take the whole header line as the leaf name.
with_invalid = []
raw_length = {}
for record in records:
    record.id = sanitize(record.id)
    raw_length[record.id] = len(record.seq)
    record.name = record.id
    record.description = record.id
    sequence = IGNORED.sub('', str(record.seq))
    if INVALID.search(sequence):
        with_invalid.append(record.id)
        sequence = INVALID.sub('', sequence)
    record.seq = Seq(normalise(sequence))
if with_invalid:
    warnings.append(
        'Removed characters that are not sequence, gap or missing data from ' + str(len(with_invalid))
        + ' sequence(s): ' + ', '.join(with_invalid)
    )

def has_residues(record):
    return bool(str(record.seq).strip(GAP_CHARS))

# An empty record has nothing to test, and one would make an aligned input look unaligned.
empty = dict.fromkeys(record.id for record in records if not has_residues(record))
if empty:
    warnings.append('Dropped ' + str(len(empty)) + ' empty sequence(s): ' + ', '.join(empty))
    embedded = [text for record, text in zip(records, embedded) if has_residues(record)]
    records = [record for record in records if has_residues(record)]
    if not records:
        sys.exit('No sequence in --sequences has any residue.')
sequence_ids = [record.id for record in records]

seq_dups = find_duplicates(sequence_ids)
if seq_dups:
    problems.append('Duplicate names in alignment after rewriting problematic characters: ' + ', '.join(sorted(seq_dups)))

if taxonomy_in:
    # An explicit --taxonomy wins; warn if the headers also carry taxonomy text.
    if any(embedded):
        warnings.append(
            '--taxonomy was provided; ignoring embedded taxonomy text found in '
            '--sequences record headers.'
        )
    lineages = {}
    with opener(taxonomy_in) as fh_in:
        for line in fh_in:
            if not line.strip():
                continue
            name, _, lineage = line.rstrip('\n').partition('\t')
            lineages[name] = trim_lineage(lineage)
    # The rows of dropped empty sequences go with them, already reported.
    rows = [(sanitize(name), lineage) for name, lineage in lineages.items() if sanitize(name) not in empty]
    # --taxonomy may cover more than --sequences, e.g. after --seqgrep.
    known = set(sequence_ids)
    without_sequence = [name for name, _ in rows if name not in known]
    if without_sequence:
        warnings.append(
            'Ignored ' + str(len(without_sequence)) + ' --taxonomy row(s) whose sequence is not in --sequences.'
        )
        rows = [(name, lineage) for name, lineage in rows if name in known]
    tax_dups = find_duplicates(name for name, _ in rows)
    if tax_dups:
        problems.append('Duplicate names in taxonomy after rewriting problematic characters: ' + ', '.join(sorted(tax_dups)))
else:
    missing = [record.id for record, text in zip(records, embedded) if not text]
    if missing:
        sys.exit(
            'No --taxonomy file was provided, and these --sequences records have no '
            'embedded taxonomy in their header either: ' + ', '.join(missing)
        )
    rows = [(record.id, trim_lineage(text)) for record, text in zip(records, embedded)]

only_in_alignment = sorted(set(sequence_ids) - {name for name, _ in rows})
if only_in_alignment:
    problems.append('Names in alignment but not in taxonomy: ' + ', '.join(only_in_alignment))

if problems:
    sys.exit('\n'.join(problems))

# A sequence with no annotation cannot be mislabelled, and SATIVA fails on an empty lineage.
unannotated = sorted(name for name, lineage in rows if not lineage)
if unannotated:
    warnings.append(
        'Dropped ' + str(len(unannotated)) + ' sequence(s) without any taxonomic annotation: '
        + ', '.join(unannotated)
    )
    dropped = set(unannotated)
    records = [record for record in records if record.id not in dropped]
    if not records:
        sys.exit('No sequence has a taxonomic annotation.')

with open(taxonomy_out, 'w') as fh:
    for name, lineage in rows:
        if lineage:
            print(name + '\t' + lineage, file=fh)

SeqIO.write(records, sequences_out, 'fasta')

# A single distinct length across every record means the sequences are already
# aligned (or there's only one record, which is trivially "aligned").
aligned = len({len(record.seq) for record in records}) <= 1
# Removing characters can make an aligned input unaligned, and it is then aligned again.
if not aligned and len({raw_length[record.id] for record in records}) <= 1:
    warnings.append(
        'The sequences had one length before characters were removed, but not after: '
        'the input is taken as unaligned and will be aligned.'
    )
with open(aligned_out, 'w') as fh:
    print('true' if aligned else 'false', file=fh)

with open(warnings_out, 'w') as fh:
    for warning in warnings:
        print(warning, file=fh)
