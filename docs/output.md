# nf-core/taxmarker: Output

## Introduction

This document describes the output produced by the pipeline.

The directories listed below will be created in the results directory after the pipeline has finished.
All paths are relative to the top-level results directory.

The final products of a run are in two places: the table of putative mislabels in [`mislabels/`](#mislabels), and everything meant for use afterwards in [`export/`](#export).
The other directories hold intermediate results, one directory per pipeline step, in the order in which the steps run.
They are mostly useful to follow what happened to a sequence, and most users can skip them.

A directory is only created when its step runs: some steps depend on the input (for example, alignment only runs for unaligned sequences) and some are switched on or off by parameters.
Each section below says when its directory appears.

Most files are named after `user-alignment`, the name the pipeline gives to the input set.
Taxonomy files (`*.tax`) are tab-separated, without a header, with two columns: the sequence name and its lineage as a `;`-separated list of ranks, for example `Bacteria;Firmicutes;Clostridia`.

## Pipeline overview

The pipeline is built using [Nextflow](https://www.nextflow.io/) and processes data using the following steps:

- Final results
  - [Mislabels](#mislabels) - Putative mislabels found by sativa-epang and raxtax
  - [Export](#export) - Final products for use afterwards: a copy of the mislabels table, reference sequences and a reference phylogeny
- Input preparation
  - [Sequence selection](#sequence-selection) - Keep only the sequences whose header matches `--seqgrep`
  - [Taxonomy and names](#taxonomy-and-names) - Read the taxonomy from `--taxonomy` or from the sequence headers, make the names safe, check that sequences and taxonomy name the same sequences, and write the sequences as FASTA
  - [Taxonomy backbone](#taxonomy-backbone) - Check each lineage against the Catalogue of Life, and correct what it places elsewhere
- Weighted clustering
  - [GTDB weights](#gtdb-weights) - Sequence weights computed from GTDB genome metadata
  - [Weight filter](#weight-filter) - Drop sequences below `--min_weight` and make an ungapped copy for VSEARCH
  - [Clustering](#clustering) - Cluster identical or similar sequences with VSEARCH
  - [Cluster selection](#cluster-selection) - Keep one representative per cluster and taxon
- raxtax prefilter
  - [raxtax input](#raxtax-input) - Sequences in the format raxtax reads
  - [raxtax classification](#raxtax-classification) - Classify every sequence against all the others
  - [raxtax filter](#raxtax-filter) - Flag sequences that raxtax confidently places in another taxon
- Alignment
  - [Alignment](#alignment) - Align unaligned sequences with hmmalign or MAFFT
  - [HMM profile](#hmm-profile) - The profile picked from `--hmm` by `--hmm_name`
- Short-sequence filters
  - [Gap filter](#gap-filter) - Drop sequences with too many gaps (aligned input)
  - [Profile coverage filter](#profile-coverage-filter) - Drop sequences that cover too little of the HMM profile (hmmalign input)
- Reference tree and placement
  - [Taxonomy tree](#taxonomy-tree) - The taxonomy as a tree, used as a constraint for the tree search
  - [Reference tree](#reference-tree) - The reference phylogeny built by RAxML-NG
  - [Leave-one-out placement](#leave-one-out-placement) - sativa-epang's reference, placements and scores
  - [Species the marker cannot separate](#species-the-marker-cannot-separate) - Flagged sequences that are kept for export because the marker cannot separate their species from a neighbour
- Reporting
  - [MultiQC](#multiqc) - Aggregate report describing results and QC from the whole pipeline
  - [Pipeline information](#pipeline-information) - Report metrics generated during the workflow execution

## Final results

### Mislabels

<details markdown="1">
<summary>Output files</summary>

- `mislabels/`
  - `*.mislabels.tsv`: putative mislabels, one row per flagged sequence, from sativa-epang and from the raxtax prefilter.
- `export/`
  - `*.mislabels.tsv`: a copy of the same table, next to the other final products, with `--export_n_per_species` or `--run_reference`.

</details>

The table joins the rows of the two methods: the raxtax rows come from [`raxtaxfilter/`](#raxtax-filter) and the sativa rows from [`sativaepang/`](#leave-one-out-placement).
A sequence flagged by raxtax does not go on to the placement step, so it is never in both.

The table is tab-separated, with a header line and these columns:

| Column                      | Description                                                                                                                                                                                                                                                                                                           |
| --------------------------- | --------------------------------------------------------------------------------------------------------------------------------------------------------------------------------------------------------------------------------------------------------------------------------------------------------------------- |
| `seq_name`                  | Sequence name                                                                                                                                                                                                                                                                                                         |
| `original_label`            | Declared taxonomy, as a `;`-separated lineage: the whole lineage, as in the taxonomy the method was given                                                                                                                                                                                                             |
| `predicted_label`           | Taxonomy proposed by the method. For sativa, sativa-epang's `ProposedTaxonomyPath`, the whole proposed lineage, which can go deeper than the mismatching rank; with `--sativa_merge_identical` it can hold a merged taxon, `__TAXCLUSTER<n>__<first member>`, listed in [`merged_taxa.tsv`](#leave-one-out-placement) |
| `lwr`                       | Confidence at the mismatching rank: sativa-epang's `Confidence`, or the raxtax confidence                                                                                                                                                                                                                             |
| `original_label_exclusion`  | sativa-epang's `OriginalLabelExclusion`: the placement weight outside the declared taxon at the mislabelled rank. `NA` for raxtax rows                                                                                                                                                                                |
| `mismatch_rank`             | Rank where the lineages disagree, counted from the root (1 = first rank): for sativa the rank it tested, the first rank where its own declared and proposed paths differ (which can name a merged taxon), the checked rank for raxtax                                                                                 |
| `method`                    | `sativa`, `raxtax`, or `raxtax_leaveout` for a flag of the second raxtax pass                                                                                                                                                                                                                                         |
| `identical_seq_other_taxon` | sativa-epang's `IdenticalSeqOtherTaxon`: `1` when the alignment given to sativa-epang holds a sequence identical to this one under another lineage, `0` when not. `NA` for raxtax rows                                                                                                                                |
| `stem_only_placement`       | sativa-epang's `StemOnlyPlacement`: `1` when all the placement weight is on the stem of the proposed taxon, the branch to its parent, `0` when not. `NA` for raxtax rows                                                                                                                                              |

A sativa-epang row with `stem_only_placement` `1` is a stem placement: the sequence was placed on the branch between the proposed taxon and its parent.
Sativa splits the weight of such a placement 0.49/0.51 between the two (a hardcoded value), so its `lwr` is 0.51 whatever the data.
The sequence is confidently outside its declared taxon, but it is not clear which neighbouring taxon it belongs to.
`lwr` 0.51 alone does not identify these rows: on MislabelBench, 132 flags on correct labels and 10 on injected errors had a confidence of 0.510 without all their weight on a stem.
The column is the marker to use.

A sativa-epang row with `identical_seq_other_taxon` `1` has an identical sequence under another lineage, in the alignment given to sativa-epang: after the clustering, which keeps one representative per cluster and taxon, the raxtax prefilter and the gap or profile-coverage filter.
Identical means equal at every position of the alignment, upper and lower case told apart, with `?` and upper-case `N` counted as gaps.
The whole lineage is compared, so the column is also `1` when the other sequence has a less resolved lineage, for example one cut at the genus by `--unresolved_rank_pattern`, which is not a wrong label.
Otherwise one of the two labels is wrong, or the marker cannot tell the two taxa apart.
On MislabelBench (archaeal 16S, with sativa-epang alone, outside taxmarker) the column was set on two thirds of the injected errors found and on 11% of the flags on correct labels, so it says why a flag can be contested, not that it is wrong, and leaving these rows out loses most of what the pipeline finds.
Before sativa-epang 0.10.6, taxa that share identical sequences were merged before the test, which hid many of these flags; `--sativa_merge_identical` turns a merge back on (see [Taxa that share identical sequences](usage.md#taxa-that-share-identical-sequences)).

Every flagged sequence is left out of the exported sequence files (`*.n<N>.*`, `*.all.*`) and the reference phylogeny, stem placements included, and a flagged cluster representative takes the other members of its cluster with it, except, with `--run_unseparable`, for sequences flagged towards a neighbouring [species the marker cannot separate](#species-the-marker-cannot-separate) from their own.
The pipeline does not tell flags caused by long-branch attraction from reliable ones ([#32](https://github.com/nf-core/taxmarker/issues/32)): a sequence on a very long branch can attract flags, and a divergent but correctly labelled sequence can be flagged.
So the export errs towards leaving a correctly labelled sequence out, which can remove sparsely covered lineages.

### Export

<details markdown="1">
<summary>Output files</summary>

- `export/`
  - `*.mislabels.tsv`: a copy of the [mislabels table](#mislabels), with `--export_n_per_species` or `--run_reference`.
  - With `--export_n_per_species`, four files for each number N (`--run_reference` also writes them, for N = 1):
    - `*.n<N>.addSpecies.fna.gz`: reference for DADA2's `addSpecies()`, headers `>ID Genus species`.
    - `*.n<N>.assignTaxonomy.fna.gz`: reference for DADA2's `assignTaxonomy()`, headers `>rank1;rank2;...;species;`.
    - `*.n<N>.general.fna.gz`: the same sequences with their original headers.
    - `*.n<N>.names.txt`: the names of the exported sequences, one per line, as used in the other files of the run.
  - With `--run_reference`, a reference phylogeny for placing unknown sequences:
    - `*.raxml.bestTree`: the phylogeny, constrained by the taxonomy.
    - `*.raxml.bestModel`: the RAxML-NG model of the tree.
    - `*.reference.fasta`: the alignment the tree was built from.
    - `*.reference.tax`: the declared taxonomy of the same sequences.
    - `*.guide.nwk`: the taxonomy-only guide tree used as the constraint.

</details>

`export/` holds everything the pipeline produces for use after the run.
The exported sequences are the ones that passed every check that ran, and with `--run_unseparable` also the flagged ones kept because the marker cannot [separate their species](#species-the-marker-cannot-separate) from the neighbour, at most N per species, ranked by weight times length (length alone with `--skip_clustering`); with `all` instead of a number, the files are named `*.all.*` and hold every sequence that passed.
See [Reference export](usage.md#reference-export) and [Reference for phylogenetic placement](usage.md#reference-for-phylogenetic-placement) in the usage documentation for how the sequences are chosen and how the reference phylogeny is built.

## Input preparation

### Sequence selection

<details markdown="1">
<summary>Output files</summary>

- `seqkit/`
  - `*.fa`, `*.fa.gz`: the `--sequences` records whose header matches the `--seqgrep` pattern.

</details>

Only with `--seqgrep`.
[SeqKit](https://bioinf.shenwei.me/seqkit/) `grep` keeps the records whose whole header line matches the pattern, for example `d__Archaea` to keep only the archaea of a GTDB file.
All later steps see only these records.

### Taxonomy and names

<details markdown="1">
<summary>Output files</summary>

- `prepareinput/`
  - `*.prepared.tax`: the taxonomy of every sequence, with safe sequence names.
  - `*.prepared.fasta`: the sequences in FASTA format, with headers cut down to the same safe names.
  - `*.warnings.txt`: one line per warning, for example when taxonomy text in the headers was ignored because `--taxonomy` was given.
    Empty if there were none.

</details>

The taxonomy comes from the `--taxonomy` file when one is given.
Without it, it is read from the sequence headers, as in GTDB files (`>id taxonomy;string`).
Empty or placeholder ranks at the end of a lineage (such as `s__`, `;;` or a name matching `--unresolved_rank_pattern`) are removed, so a sequence annotated only to genus ends at the genus.
Sequences without any annotation are dropped, with a warning.
So are sequences that are empty or have only gaps.

Characters that some tools cannot handle (any character other than letters, digits, `_`, `.`, `-`, `|` and `/`) are replaced with `_` in the names of both the taxonomy and the sequences.
These are the names used in all later files, except the `*.general.fna.gz` files in [`export/`](#export), which keep the original headers.
The names are then compared: rows of `--taxonomy` without a sequence are ignored, with a warning, and the pipeline stops with a list of the names if a sequence has no taxonomy or if two names become the same.
In the FASTA file, `.` and `~` gaps are written as `-`, and `?` as `N` (`X` in protein sequences).
This step also finds out whether the sequences are already aligned, that is, whether they all have the same length, for the [alignment](#alignment) step.

### Taxonomy backbone

<details markdown="1">
<summary>Output files</summary>

- `taxonomybackbone/`
  - `*.backbone.tax`: the taxonomy with the corrected lineages, which all later steps use with `--taxonomy_backbone_apply`; same rows, names and order as `prepareinput/*.prepared.tax`.
  - `*.backbone_decisions.tsv`: one row per distinct lineage, with its genus, its kingdom and where it comes from (`lineage` or `backbone`), the anchor (the finest name found: rank, name, status, and `exact` or `stem` match), the backbone's kingdom and placement of it, the new lineage when it was rewritten, the decision (`kept`, `corrected`, `review`, `not_found` or `skipped`), the highest rank that differs, the reason, a near name suggested for a species or genus the backbone lacks, the other species of the taxonomy a renamed species merges with, the backbone usage id, the release, and the number of taxonomy rows.
  - `*.backbone_summary.txt`: the share of genera found and the decision counts, or why nothing needed checking. It is also shown in the log.
  - `*.backbone_warnings.txt`: why the check was skipped, when no backbone could be built or too few genera were found. It is also shown as a warning in the log.
  - `<id>.names.tsv.gz`, `<id>.info.tsv` and the downloaded archive (for example `col_2026-12-04.names.tsv.gz`, `col_2026-12-04.info.tsv` and `2026-12-04_txtree.zip`): the name table built from a Catalogue of Life release, and its provenance. They are written to `--taxonomy_backbone_cache` (by default here), where the next run finds them and downloads and builds nothing; the name table can also be given to `--taxonomy_backbone`.

</details>

Not with `--taxonomy_backbone none` or `--upstream GTDB`.
Names are read by gnparser, and each lineage is anchored on its finest name of `--taxonomy_backbone_ranks` (every rank from the species to the kingdom by default) that the backbone knows in its kingdom: the Catalogue of Life kingdom it names, or the one the backbone places at least two of its ranks in; a synonym is followed only when its accepted placement shares the lineage's family, order or class.
A lineage the backbone places elsewhere is `corrected`, and rewritten with `--taxonomy_backbone_apply`, in the taxonomy's own vocabulary: down to the finest taxon it also has above the disagreement, the taxonomy's own lineage of that taxon, and below it the backbone's names (UNITE's `p__Anthophyta` stays).
A species spelled with another gender of the same epithet takes the backbone's spelling; a species or genus one letter from a backbone name is only suggested.
A change confined to an unchecked rank, an unsupported synonym, an ambiguous name, a suggested spelling and an undetermined kingdom give `review`, and are not rewritten.
See [Taxonomy backbone](usage/taxonomy_backbone.md).

## Weighted clustering

The steps in this group reduce the input to one representative per cluster of similar sequences and per taxon before the slower steps run.
They are skipped with `--skip_clustering`.
See [Weighted clustering](usage/weighted_clustering.md) for the design.

### GTDB weights

<details markdown="1">
<summary>Output files</summary>

- `gtdbweighttranslate/`
  - `*.weights.tsv`: a weight for each sequence, tab-separated without a header (sequence name, weight), in the format of `--sequence_weights`.

</details>

Only with `--upstream GTDB`.
The weights are computed from the GTDB genome metadata (`--gtdb_bac120_metadata`, `--gtdb_ar53_metadata`): genome category, CheckM quality, type material, contig length and agreement with an independent SILVA classification.
Sequences that do not match a metadata row get no weight here and count as weight 1 later.
An explicit `--sequence_weights` file wins over these weights.

### Weight filter

<details markdown="1">
<summary>Output files</summary>

- `weightfilter/`
  - `*.weightfiltered.tax`: the taxonomy of the sequences that were kept.
  - `*.weightfiltered.fasta`: the sequences that were kept, unchanged.
  - `*.weightfiltered.ungapped.fasta`: the same sequences without gap characters, for VSEARCH.
  - `*.excluded.tsv`: the sequences dropped for a weight below `--min_weight`.

</details>

A sequence is dropped when its weight (`--sequence_weights` or `--upstream GTDB`; 1 for a sequence without a weight) is below `--min_weight`.
Without `--min_weight` every sequence is kept, and `*.excluded.tsv` has only its header.
`*.excluded.tsv` is tab-separated, with a header line and these columns:

| Column                 | Description                       |
| ---------------------- | --------------------------------- |
| `seq_name`             | Sequence name                     |
| `weight`               | Weight of the sequence            |
| `min_weight_threshold` | The `--min_weight` that it missed |

### Clustering

<details markdown="1">
<summary>Output files</summary>

- `vsearch/`
  - `*.uc.tsv.gz`: the clusters found by [VSEARCH](https://github.com/torognes/vsearch), in VSEARCH's UC format.

</details>

VSEARCH clusters the sequences at `--cluster_identity` (default 1.0, so only sequences that are identical over their overlap end up in the same cluster, see [Weighted clustering](usage/weighted_clustering.md)).
The UC file is tab-separated, without a header, one row per sequence plus one summary row per cluster.
The first column is the row type: `S` for the first sequence of a cluster (the seed), `H` for a sequence added to a cluster, and `C` for the cluster summary.
The second column is the cluster number, the third the sequence length, the fourth the identity to the seed in percent, the ninth the sequence name and the tenth the name of the seed.
See the [VSEARCH manual](https://github.com/torognes/vsearch) for all columns.

### Cluster selection

<details markdown="1">
<summary>Output files</summary>

- `clusterselect/`
  - `*.representatives.fasta`: one sequence per pair of cluster and taxon, the representatives.
  - `*.representatives.tax`: the taxonomy of the representatives.
  - `*.selection.tsv`: every sequence that was considered, its score and whether it was chosen.
  - `*.excluded.tsv`: the sequences that VSEARCH left out because of its [length limits](usage/weighted_clustering.md#sequence-length-limits), with their length without gaps (columns `seq_name` and `length`).
  - `*.warnings.txt`: the number and names of the sequences left out, which is also shown as a warning in the log; empty if there are none.

</details>

Within each cluster, the sequences are grouped by their declared taxonomy, and the sequence with the highest score in each group becomes the representative.
Only the representatives go on to the next steps.
The other members of the group get the same verdict as their representative in the [export](#export).
`*.selection.tsv` is tab-separated, with a header line and these columns:

| Column              | Description                                                                                        |
| ------------------- | -------------------------------------------------------------------------------------------------- |
| `cluster_id`        | VSEARCH cluster number                                                                             |
| `taxon`             | Declared taxonomy, as a `;`-separated lineage                                                      |
| `seq_name`          | Sequence name                                                                                      |
| `length`            | Sequence length, without gaps                                                                      |
| `weight`            | Weight of the sequence, 1 when it has none                                                         |
| `score`             | Length divided by the length of the longest sequence with the same cluster and taxon, times weight |
| `is_representative` | `True` for the sequence chosen as representative, `False` for the others                           |

## raxtax prefilter

The steps in this group classify the sequences with [raxtax](https://pubmed.ncbi.nlm.nih.gov/41259660/), a fast k-mer based classifier, and flag the clearly mislabelled ones before the slower placement step.
They are skipped with `--skip_raxtax`.

### raxtax input

<details markdown="1">
<summary>Output files</summary>

- `raxtaxformat/`
  - `*.raxtax.fasta`: the sequences without gaps, with headers in raxtax's format, `>id;tax=<lineage>;`. A comma inside a name is written `%2C`, and a `%` `%25`, here and in `raxtax.out`, because raxtax separates the ranks by commas.

</details>

The same file is used as both the database and the queries of the raxtax run.

### raxtax classification

<details markdown="1">
<summary>Output files</summary>

- `raxtax/user-alignment/`
  - `raxtax.out`: raxtax's classification of every sequence, with a confidence for each rank.
  - `raxtax.log`: the raxtax log.

</details>

Every sequence is classified against all the others.
raxtax runs with `--skip-exact-matches`, so that a sequence does not simply match itself and get its own, possibly wrong, label back (not in the second pass, where a sequence is not in its own database).

### raxtax filter

<details markdown="1">
<summary>Output files</summary>

- `raxtaxfilter/`
  - `*.mislabels.tsv`: the sequences flagged by raxtax, with the same columns as the [mislabels table](#mislabels).
  - `*.filtered.fasta`: the sequences that were not flagged.
  - `*.filtered.tax`: the taxonomy of the sequences that were not flagged.
  - `*.warnings.txt`: why the checks may be incomplete, for example when most lineages do not reach the checked rank, which is also shown as a warning in the log; empty if there is nothing to warn about.

</details>

A sequence is flagged when its best raxtax hit disagrees with its declared taxonomy at the checked rank with a confidence of at least `--raxtax_min_confidence` (default 0.9).
The checked rank is set by `--raxtax_filter_rank`, counted from the deepest rank of the taxonomy (default 2, the genus in a taxonomy that ends at species), so a lineage shortened at a placeholder is checked at the same rank as the others.
The deepest lineage sets that rank: a few lineages with extra ranks move it for every sequence, and the pipeline warns in the log when most lineages do not reach it, or when the deepest lineage is longer than the most common length.
A sequence is not checked if its lineage stops above that rank, or if no other sequence has the same declared taxon at that rank.
Flagged sequences are reported in the [mislabels table](#mislabels) and do not go on to the placement step.

With `--raxtax_leave_out_rank` (default 0, off), a second pass follows, which finds a wrong lineage that a whole taxon shares.
The sequences with the same taxon at that rank are dealt into ten groups, and each group is classified against the sequences of the others.
The rank is counted from the deepest rank of the taxonomy (2 is the genus in a taxonomy that ends at species), so a lineage shortened at a placeholder species is left out with the rest of its genus.
A sequence whose lineage stops above that rank is in every reference and is not classified.
A sequence the first pass doubts is left out of those references: its best hit in the first pass disagrees with its declared taxon, with a confidence of 0.5 or more (or `--raxtax_min_confidence` when that is lower), at the checked rank or above it, and at the rank just above the left-out one for a lineage that stops above the checked rank.
This way one wrong sequence does not flag its genus-mates, whichever rank of its lineage is wrong.
A sequence is flagged when its best hit in the second pass disagrees with its declared taxon at any rank above the left-out one, with a confidence of at least `--raxtax_min_confidence`.
A rank is not checked if the declared taxon has no member outside the group, or if the declared or the predicted name is a placeholder (`--unresolved_rank_pattern`).
Exact matches count in the second pass: a sequence identical to one of another taxon is the strongest evidence of a wrong label, and as the data cannot tell which of the two is wrong, both are flagged.
The flags of the two passes add up, so more sequences are flagged than with the first pass alone.
The finest rank the second pass flags at is the `mismatch_rank` of its rows, and their `method` is `raxtax_leaveout`.

## Alignment

Only unaligned sequences are aligned: sequences that all have the same length when the input is prepared are taken as aligned and go straight to the [gap filter](#gap-filter).
See [Aligning the sequences](usage/aligning_sequences.md) for the options.

### Alignment

<details markdown="1">
<summary>Output files</summary>

- `alignment/`
  - `user-alignment.afa`: the aligned sequences, in aligned FASTA format.

</details>

Only for unaligned input.
With `--hmm`, the sequences are aligned to the HMM profile with [HMMER](http://hmmer.org/) `hmmalign`, in chunks of `--align_chunk_size` sequences that are joined afterwards, and the alignment is cut down to the columns of the profile.
Without `--hmm`, all sequences are aligned in one job with [MAFFT](https://mafft.cbrc.jp/alignment/software/).

### HMM profile

<details markdown="1">
<summary>Output files</summary>

- `hmmer/`
  - `hmm.hmm`: the profile named by `--hmm_name`, taken from the `--hmm` file.

</details>

Only with `--hmm` and `--hmm_name`, also when the input is already aligned and the profile is not used.
HMMER `hmmfetch` picks the profile out of a file with several profiles.

## Short-sequence filters

Sequences that are too short or incomplete cannot be placed reliably, so one of these filters drops them before the placement step.
Which one runs depends on how the alignment was made.

### Gap filter

<details markdown="1">
<summary>Output files</summary>

- `gapfilter/`
  - `*.gapfiltered.fasta`: the alignment of the sequences that were kept.
  - `*.gapfiltered.tax`: the taxonomy of the sequences that were kept.
  - `*.excluded.tsv`: the sequences that were dropped.

</details>

For an alignment that was given as input or made with MAFFT.
Sequences whose share of non-gap positions is below `--min_nongap` (default 0.3) are dropped.
Skipped with `--skip_gapfilter`.
`*.excluded.tsv` is tab-separated, with a header line and these columns:

| Column                 | Description                                       |
| ---------------------- | ------------------------------------------------- |
| `seq_name`             | Sequence name                                     |
| `non_gap_proportion`   | Share of the alignment columns that are not a gap |
| `min_nongap_threshold` | The `--min_nongap` that it missed                 |

### Profile coverage filter

<details markdown="1">
<summary>Output files</summary>

- `profilecover/`
  - `*.covfiltered.fasta`: the alignment of the sequences that were kept, including rescued ones.
  - `*.covfiltered.tax`: the taxonomy of the sequences that were kept.
  - `*.cov_excluded.tsv`: every sequence below `--min_profile_cover`, dropped or rescued.

</details>

For an alignment made with `hmmalign`.
Sequences that cover less than `--min_profile_cover` (default 0.8) of the HMM profile are dropped, except that a taxon with no sequence above that value keeps its best-covered sequence, if it reaches `--min_profile_cover_rescue` (default 0.5).
Skipped with `--skip_profile_cover`.
See [Profile coverage and fragment rescue](usage/profile_coverage.md) for the reasons.
`*.cov_excluded.tsv` is tab-separated, with a header line and these columns:

| Column                   | Description                                                                                                |
| ------------------------ | ---------------------------------------------------------------------------------------------------------- |
| `seq_name`               | Sequence name                                                                                              |
| `profile_coverage`       | Share of the profile's columns that the sequence covers                                                    |
| `min_coverage_threshold` | The `--min_profile_cover` that it missed                                                                   |
| `status`                 | `excluded` if the sequence was dropped, `rescued` if it was kept as the best-covered sequence of its taxon |

## Reference tree and placement

The steps in this group build a reference tree and test every sequence against it with the SATIVA method: each sequence is taken out of the tree and placed back, and a sequence that lands outside its declared taxon is flagged.
They are skipped with `--skip_sativa`.

### Taxonomy tree

<details markdown="1">
<summary>Output files</summary>

- `taxonomytree/`
  - `*.guide.nwk`: the taxonomy written as a tree in Newick format, one branch per taxon.

</details>

This tree is the constraint of the RAxML-NG search: the reference tree must keep every taxon together.

### Reference tree

<details markdown="1">
<summary>Output files</summary>

- `raxmlng/`
  - `*.raxml.bestTree`: the reference tree, constrained by the taxonomy tree.
  - `*.raxml.bestModel`: the substitution model and its parameters.
  - `*.raxml.log`: the RAxML-NG log.
  - `*.raxml.mlTrees`, `*.raxml.startTree`: all trees found in the search, and the trees it started from.

</details>

The tree is built by [RAxML-NG](https://github.com/amkozlov/raxml-ng), with the model `--raxmlng_model` (model selection by default) and the options `--raxmlng_fast`, `--raxmlng_seed` and `--raxmlng_blopt`.
With `--run_divided_tree_search`, the tree is searched in parts that are joined into one tree, and the files are from the final RAxML-NG evaluation of that tree; there are no `*.mlTrees` and `*.startTree` files then.
See [Divided tree search](usage/divided_tree_search.md).

### Leave-one-out placement

<details markdown="1">
<summary>Output files</summary>

- `sativaepang/`
  - `*.refjson`: the SATIVA reference: the tree, the alignment and the taxonomy in one file.
  - `*.model`: the model used for the placements.
  - `*.merged_taxa.tsv`: with `--sativa_merge_identical`, the taxa merged because they share identical sequences.
  - `*.mis`: sativa-epang's own report of mislabelled sequences.
  - `*.mislabels.tsv`: the same mislabels with the columns of the [mislabels table](#mislabels).
  - `*.summary.txt`: run statistics: the number of sequences scored and of putative mislabels.

</details>

The placement uses the [sativa-epang](https://github.com/Aaramis/sativa-epang) fork of SATIVA, which places with EPA-ng.
The sequences are split into folds; for each fold, its sequences are removed from the reference tree and placed back, and the placements are scored against the declared taxonomy.
The folds and their placements are not published: each fold holds a near-complete copy of the alignment.

By default every sequence keeps its declared lineage.
With `--sativa_merge_identical`, taxa that share identical sequences are merged into one taxon under their common ancestor before the test, named `__TAXCLUSTER<n>__<first member>`; [Taxa that share identical sequences](usage.md#taxa-that-share-identical-sequences) gives the rule, and why with the clustering on it mostly merges taxa left with a single representative.
The `.mis` then reports the merged lineage for their sequences, and its `ProposedTaxonomyPath`, the `predicted_label` of the mislabels table, can name a merged taxon; `original_label` keeps the declared lineage.
`*.merged_taxa.tsv` lists the merged taxa, one row per member, with a header line, and is published only with `--sativa_merge_identical`:

| Column               | Description                                                                                   |
| -------------------- | --------------------------------------------------------------------------------------------- |
| `Marker`             | Name of the merged taxon, `__TAXCLUSTER<n>__<first member>`                                   |
| `MergedTaxonomyPath` | Its lineage, as `OriginalTaxonomyPath` in the `.mis` reports it                               |
| `MemberTaxonomyPath` | Declared lineage of one taxon that went into it                                               |
| `MemberSequences`    | Number of sequences of that taxon given to sativa-epang, after the clustering and the filters |

### Species the marker cannot separate

<details markdown="1">
<summary>Output files</summary>

- `unseparable/` (with `--run_unseparable`)
  - `*.pairs.tsv`: one row per pair of species with a flag at the species rank: the species, the neighbour it was placed in, the number of its placed sequences (`placed`), the number flagged towards the neighbour (`flagged`) and their share (`share`), the same three counted over all sequences the placed ones stand for (`sequences`, `flagged_sequences`, `sequence_share`), and the verdict: `not_separable` (the flagged sequences of the pair are kept for export) or `mislabel` (they are left out).
  - `*.flags.tsv`: the rows of the placement's mislabels table that the export still acts on: all rows except those of the pairs that are not separable. A representative listed here is left out together with its cluster members.

</details>

When at least half (by default) of a species' placed sequences are flagged towards the same other species, the pipeline takes this to mean that the marker does not tell the two apart, rather than that they are mislabelled.
Such a pair of species is called not separable, and the export does not treat its flagged sequences as flagged, i.e. they are kept for export.
The verdict is one-way: it covers the sequences of A flagged towards B, and the flagged sequences of B are judged on the numbers of B.
The [mislabels table](#mislabels) still lists them.

A pair is not separable when both of these hold:

- at least `--unseparable_min_share` (default 0.5) of the sequences of the species are flagged towards the neighbour;
- the species has at least `--unseparable_min_placed` (default 5) placed sequences.

Placed sequences are those that reach the placement: the cluster representatives that neither raxtax nor the length filters removed.
Both shares count only them and the sequences they stand for.
The share must be reached twice: over the placed sequences (`share`), and over all sequences they stand for (`sequence_share`).
With `--skip_clustering` every placed sequence stands only for itself, and the two shares are the same.

The examples below use the default values, for a species A with flags towards its neighbours B and C.
In the first six, each placed sequence stands only for itself, as with `--skip_clustering`.

| Placed sequences of A                       | Flagged at the species rank | Share                           | In the export                                       |
| ------------------------------------------- | --------------------------- | ------------------------------- | --------------------------------------------------- |
| 10                                          | 8 towards B                 | 0.8                             | All 10 are kept: the 8 are not treated as flagged.  |
| 10                                          | 3 towards B                 | 0.3                             | The 3 are left out. The other 7 are kept.           |
| 10                                          | 5 towards B, 5 towards C    | 0.5 for B, 0.5 for C            | All 10 are kept.                                    |
| 10                                          | 4 towards B, 4 towards C    | 0.4 for B, 0.4 for C            | The 8 are left out. The other 2 are kept.           |
| 10                                          | 6 towards B, 2 towards C    | 0.6 for B, 0.2 for C            | The 2 towards C are left out. The other 8 are kept. |
| 4                                           | 4 towards B                 | 1.0, but fewer than 5 placed    | All 4 are left out.                                 |
| 6, one standing for 200 identical sequences | the other 5, towards B      | 0.83 of placed, 0.02 of all 205 | The 5 are left out. The 200 are kept.               |
| 6, one standing for 200 identical sequences | that one, towards B         | 0.17 of placed, 0.98 of all 205 | The 200 are left out. The other 5 are kept.         |

Kept sequences can be exported like any other sequence of the species, up to the N of `--export_n_per_species`.
A lower `--unseparable_min_share` keeps more flagged sequences for export, a higher one keeps fewer: above 0.5, all 10 in the third example are left out.

Each neighbour is judged on its own, as in the fifth example.
Only flags at the species rank count: those where the lineages of the sequence and of the neighbour first differ at the last rank of the sequence's lineage.
A sequence whose flag differs higher up, at the genus or above, is left out of the export as usual.
The species is the lineage the sequence has in the taxonomy given to the placement, not the text of `original_label`.
For a lineage that stops above the species, the last rank of the lineage is the rank that counts, and the neighbour is named to that rank.
Only the placement's flags are looked at: a sequence that raxtax flagged stays out of the [export](#export), which with the default `--raxtax_filter_rank` concerns flags above the species.
With `--raxtax_filter_rank 1`, raxtax can flag sequences of such species before the placement, with a confidence of at least `--raxtax_min_confidence`, and those are not kept.
After the clustering, a species with many near-identical sequences may have fewer than `--unseparable_min_placed` placed sequences, and its flagged sequences are then left out.
A species with few sequences, but at least `--unseparable_min_placed` placed, that are all mislabelled towards the same species looks the same as a pair the marker cannot separate, and is kept for export as well.

## Reporting

### MultiQC

<details markdown="1">
<summary>Output files</summary>

- `multiqc/`
  - `multiqc_report.html`: a standalone HTML file that can be viewed in your web browser.
  - `multiqc_data/`: directory containing the data of the report.

</details>

[MultiQC](http://multiqc.info) is a visualization tool that generates a single HTML report summarising the run.
For this pipeline the report holds the software versions of every tool, for future traceability, a summary of the parameters and a description of the methods.
For more information about how to use MultiQC reports, see <http://multiqc.info>.

### Pipeline information

<details markdown="1">
<summary>Output files</summary>

- `pipeline_info/`
  - Reports generated by Nextflow: `execution_report_<date>.html`, `execution_timeline_<date>.html`, `execution_trace_<date>.txt` and `pipeline_dag_<date>.html`.
  - Reports generated by the pipeline: `pipeline_report.html`, `pipeline_report.txt` and `nf_core_taxmarker_software_mqc_versions.yml`. The `pipeline_report*` files will only be present if the `--email` / `--email_on_fail` parameters are used when running the pipeline.
  - Parameters used by the pipeline run: `params_<date>.json`.

</details>

[Nextflow](https://docs.seqera.io/platform-cloud/reports/overview) provides excellent functionality for generating various reports relevant to the running and execution of the pipeline. This will allow you to troubleshoot errors with the running of the pipeline, and also provide you with other information such as launch commands, run times and resource usage.
