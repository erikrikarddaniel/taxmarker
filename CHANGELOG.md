# nf-core/taxmarker: Changelog

The format is based on [Keep a Changelog](https://keepachangelog.com/en/1.0.0/)
and this project adheres to [Semantic Versioning](https://semver.org/spec/v2.0.0.html).

## v1.2.0dev - [date]

### `Added`

- [#162](https://github.com/nf-core/taxmarker/pull/162) A warning when weights or `--min_weight` are given with `--skip_clustering`, `--raxtax_leave_out_rank` with `--skip_raxtax`, or `--run_unseparable` with `--raxtax_filter_rank 1` (by @erikrikarddaniel)
- [#158](https://github.com/nf-core/taxmarker/pull/158) `--sativa_merge_identical` turns on sativa-epang's merge of taxa that share identical sequences before the leave-one-out test (`-merge-identical`, off since 0.10.6), and `--sativa_merge_min_seqs` leaves the smaller taxa out of it. It is not the merge of 0.10.5: the merged taxon sits under the common ancestor of its members, not under the lineage of the first one. With the clustering on, which keeps one representative per cluster and taxon, it mostly merges taxa left with a single representative. The merged taxa are listed in `sativaepang/*.merged_taxa.tsv`. `original_label` in the mislabels table is read from the taxonomy given to sativa-epang, so that a merged sequence keeps its declared lineage instead of the merged taxon, and an empty rank inside a lineage stays empty instead of a `parentN_` name. This changes the column without the merge too: sativa-epang's path often stops before the end of the declared lineage, so `original_label` is now longer, and its length no longer tells the rank of the flag, which `mismatch_rank` gives. The table has two more columns, after `method`: `identical_seq_other_taxon`, set when an identical sequence is declared under another lineage, and `stem_only_placement`, set when all the placement weight is on the stem of the proposed taxon, from sativa-epang's `IdenticalSeqOtherTaxon` and `StemOnlyPlacement`; both are `NA` for raxtax rows. Fixes [#149](https://github.com/nf-core/taxmarker/issues/149) (by @Aaramis)
- [#157](https://github.com/nf-core/taxmarker/pull/157) `--run_unseparable` keeps the sequences of species that the marker cannot separate from a neighbour in the export. When at least `--unseparable_min_share` (default 0.5) of the sequences of a species are flagged at the species rank towards the same other species, counted both over the placed sequences and over all sequences they stand for after the clustering, and the species has at least `--unseparable_min_placed` (default 5) placed sequences, the flags say that the marker does not tell the two apart, and the export no longer drops those sequences. `mislabels.tsv` still lists every flag, and `unseparable/*.pairs.tsv` lists the pairs with their share and verdict. Off by default. Part of [#156](https://github.com/nf-core/taxmarker/issues/156) (by @erikrikarddaniel)
- [#152](https://github.com/nf-core/taxmarker/pull/152) `--raxtax_leave_out_rank` adds a second raxtax pass to the prefilter, in which the sequences of each taxon at that rank (2 is the genus) are classified against the others, so that a wrong lineage shared by a whole genus is flagged; the rank is counted from the deepest rank of the taxonomy, the sequences the first pass doubts are left out of the references of the second, so that a single wrong sequence does not flag its genus-mates, and its rows have the method `raxtax_leaveout` (off by default). Part of [#140](https://github.com/nf-core/taxmarker/issues/140) (by @erikrikarddaniel, reviewed by @Aaramis)
- [#145](https://github.com/nf-core/taxmarker/pull/145) The lineages of the taxonomy are checked against the Catalogue of Life right after the input preparation, and what it places elsewhere is listed, and rewritten in the taxonomy's own vocabulary with `--taxonomy_backbone_apply` (`--taxonomy_backbone`, `auto` by default; `none` to disable). See [Taxonomy backbone](docs/usage/taxonomy_backbone.md). Fixes [#78](https://github.com/nf-core/taxmarker/issues/78) (by @Aaramis)

### `Changed`

- [#155](https://github.com/nf-core/taxmarker/pull/155) With sativa-epang 0.10.6, taxa that share identical sequences are no longer merged before the leave-one-out test, which finds more mislabels shared by several sequences: on MislabelBench (sativa-epang alone, outside taxmarker), the recall of wrong labels shared by several sequences goes from 38% to 52%, with 3% more flags on correct labels than 0.10.5. The merge hid the wrong labels whose sequences are identical to sequences of the taxon they came from. `--sativa_merge_identical` turns a merge back on ([#158](https://github.com/nf-core/taxmarker/pull/158)). The `sativa-epang` steps use the bioconda containers again, instead of the Seqera Containers image that 0.10.5 needed (by @Aaramis)
- [#154](https://github.com/nf-core/taxmarker/pull/154) `--raxtax_filter_rank` is counted from the deepest rank of the taxonomy, as `--raxtax_leave_out_rank` is, instead of from the end of each sequence's own lineage. A lineage the pipeline shortened at a placeholder rank was checked one rank higher than the others, and is now checked at the same rank (the genus by default); a lineage that stops above that rank is not checked. The deepest lineage sets the rank, so a few lineages with extra ranks move it for every sequence, and the pipeline warns when most lineages do not reach it or when the deepest lineage is longer than the most common length. The default run flags other sequences. Fixes [#153](https://github.com/nf-core/taxmarker/issues/153) (by @erikrikarddaniel)
- [#150](https://github.com/nf-core/taxmarker/pull/150) With `--taxonomy_backbone_ranks all`, the default, the taxonomy backbone check also checks the class, phylum and kingdom: they follow the Catalogue of Life's names in every lineage it places (`renamed` in the decisions, rewritten with `--taxonomy_backbone_apply`), so that one genus is never filed under two classes. `species,genus,family,order` keeps the taxonomy's names above the order (by @Aaramis)
- [#146](https://github.com/nf-core/taxmarker/pull/146) The `sativa-epang` steps need less memory on large references: sativa-epang 0.10.5 has EPA-ng read queries in chunks of 1000 instead of 5000, which lowers the peak of every step by about a quarter with the same mislabels. Confirming the suspects under `GTR+G` saves about 40% more on that step, at a possible loss of sensitivity; `docs/usage.md` shows how. Their container is a Seqera Containers image of the bioconda package, because the bioconda build of 0.10.5 has no regular Docker tag and no Singularity image. Part of [#137](https://github.com/nf-core/taxmarker/issues/137) (by @Aaramis)
- [#144](https://github.com/nf-core/taxmarker/pull/144) The `test_*` profiles include `conf/test.config` instead of repeating its resource limits and `raxmlng_blopt`, and three pipeline tests that repeated subworkflow tests are dropped: model selection on the root part, model selection with the model in lower case, and alignment in chunks. Each costs a full run in CI, and the subworkflow tests check the same. Fixes [#129](https://github.com/nf-core/taxmarker/issues/129) (by @Aaramis)
- [#143](https://github.com/nf-core/taxmarker/pull/143) The leave-one-out folds are no longer published: `sativaepang/lootasks/`, `sativaepang/looplace/` and `sativaepang/mergefolds/` are gone from the output directory. Each fold held a near-complete copy of the alignment. `SATIVAEPANG_LOOSCORE` now merges the placement jobs itself, which removes `SATIVAEPANG_MERGEFOLDS`; the mislabels do not change. Fixes [#126](https://github.com/nf-core/taxmarker/issues/126) (by @Aaramis)
- [#142](https://github.com/nf-core/taxmarker/pull/142) Taxonomy resolution, the name check and the conversion to FASTA are one step, `PREPAREINPUT`, that reads the input once. It also finds out whether the sequences are aligned, which the separate `CHECKALIGNED` step did after the clustering: an unaligned input whose sequences left after the clustering and the raxtax prefilter have one length is now aligned by hmmalign or MAFFT, instead of being taken as already aligned. As EMBOSS did, whitespace and digits inside the sequences are removed and empty sequences are dropped; other characters that are not sequence, gap or missing data are removed with a warning. Its files are in `prepareinput/`, instead of `resolvetaxonomy/`, `checknameconsistency/`, `emboss/` and `checkaligned/`, and EMBOSS is no longer used. Fixes [#125](https://github.com/nf-core/taxmarker/issues/125) (by @Aaramis)
- [#138](https://github.com/nf-core/taxmarker/pull/138) Taxonomy and sequences travel through the workflow and its subworkflows as one `[ meta, taxonomy, sequences ]` tuple, instead of two channels paired again before most steps, and `EXPORTREFERENCE` writes the one-per-species taxonomy and alignment for `--run_reference` itself, replacing the `KEEPNAMES` step. The `SATIVA` subworkflow no longer emits its tree and model, which nothing read. Results and file names do not change (by @Aaramis)

- [#147](https://github.com/nf-core/taxmarker/pull/147) `SATIVAEPANG_REFERENCE`, `SATIVAEPANG_LOOPLACE` and `SATIVAEPANG_LOOSCORE` request memory from the number of reference sequences, the alignment length and the reference model (DNA or protein), instead of the same amount for every input. Large references no longer run out of memory on every attempt, and small ones no longer request 36 or 72 GB. Fixes [#137](https://github.com/nf-core/taxmarker/issues/137) (by @Aaramis)

### `Fixed`

- [#161](https://github.com/nf-core/taxmarker/pull/161) Sequences that vsearch leaves out of the clustering, by default those shorter than 32 or longer than 50,000 bases, are now listed in `clusterselect/*.excluded.tsv` and give a warning: they used to disappear without a message. Sequences of only gaps are dropped at the input preparation with a warning, as empty ones are (by @erikrikarddaniel)
- [#160](https://github.com/nf-core/taxmarker/pull/160) Spaces around the ranks of a lineage (`d__Bacteria; p__Bacillota`) are removed; with them, the `addSpecies()` export was empty for lineages with rank prefixes, and `--taxonomy_backbone_apply` could split a species in two. A species written with underscores (`s__Amanita_muscaria`) is exported to `addSpecies()` as `Amanita muscaria`, not `Amanita Amanita_muscaria`. A comma in a rank name no longer shifts the ranks in the raxtax prefilter, which flagged correct sequences. A name in brackets (`; [Clostridium] innocuum`) no longer ends a taxonomy read from the sequence headers (by @erikrikarddaniel)

### `Dependencies`

| Dependency   | Old version | New version |
| ------------ | ----------- | ----------- |
| EMBOSS       | 6.6.0       |             |
| sativa-epang | 0.10.3      | 0.10.6      |

### `Deprecated`

## v1.1.0 - [2026-12-08]

### `Added`

- [#117](https://github.com/nf-core/taxmarker/pull/117) `--export_species_rank` gives the position of the species in a full lineage, for the `addSpecies()` export of taxonomies without rank prefixes (by @erikrikarddaniel, reviewed by @FelixKrueger)

### `Changed`

- [#132](https://github.com/nf-core/taxmarker/pull/132) The run warns when `--export_species_rank` is set without an export. When it is unset and no lineage has rank prefixes, the run warns which rank the `addSpecies()` export takes as the species (by @erikrikarddaniel, reviewed by @nictru)
- [#121](https://github.com/nf-core/taxmarker/pull/121) Final documentation and comment pass over the pipeline, and version bump to 1.1.0 (by @erikrikarddaniel, reviewed by @mashehu)
- [#111](https://github.com/nf-core/taxmarker/pull/111) The Python code of local modules moved from the process scripts to files in `bin/` (by @erikrikarddaniel, reviewed by @nictru)

### `Fixed`

- [#134](https://github.com/nf-core/taxmarker/pull/134) With sativa-epang 0.10.3, a SATIVA step whose EPA-ng is killed, typically for lack of memory, exits with 137 and is retried with more memory. Before, `SATIVAEPANG_REFERENCE` and `SATIVAEPANG_LOOPLACE` failed without a retry, and `SATIVAEPANG_LOOSCORE` succeeded without its final EPA-ng confirmation of the mislabels, logging only a warning in the task log. Fixes [#114](https://github.com/nf-core/taxmarker/issues/114) (by @Aaramis, reviewed by @erikrikarddaniel)
- [#120](https://github.com/nf-core/taxmarker/pull/120) A task that fails with an out-of-memory exit code after its last retry no longer ends the whole run and kills the tasks still running: the retry rule now stops retrying at `maxRetries`. The `sativa-epang` steps get two retries, so their memory request can grow to three times the first one. Fixes [#119](https://github.com/nf-core/taxmarker/issues/119) (by @erikrikarddaniel, reviewed by @FelixKrueger)
- [#118](https://github.com/nf-core/taxmarker/pull/118) With `--upstream GTDB`, genomes of a taxon without isolate genomes, such as phyla known only from MAGs, are no longer penalised for a SILVA classification that differs from their GTDB name, and a SILVA name identical to the GTDB name is never a mismatch. With `--min_weight 0` these taxa were removed entirely. Fixes [#116](https://github.com/nf-core/taxmarker/issues/116) (by @erikrikarddaniel, reviewed by @FelixKrueger)
- [#117](https://github.com/nf-core/taxmarker/pull/117) With `--export_species_rank` set, the `addSpecies()` export no longer writes the family and genus as a species name for lineages without rank prefixes whose deepest lineage stops at the genus; without the parameter the export is unchanged. Fixes [#104](https://github.com/nf-core/taxmarker/issues/104) (by @erikrikarddaniel, reviewed by @FelixKrueger)
- [#115](https://github.com/nf-core/taxmarker/pull/115), [#131](https://github.com/nf-core/taxmarker/pull/131) `--seqgrep` together with `--taxonomy` no longer stops with `Names in taxonomy but not in alignment`: rows of `--taxonomy` without a sequence in `--sequences` are now ignored, with a warning. Fixes [#103](https://github.com/nf-core/taxmarker/issues/103) (by @erikrikarddaniel, reviewed by @FelixKrueger, @Aaramis, @apeltzer, @piplus2)
- [#113](https://github.com/nf-core/taxmarker/pull/113) `--sequence_weights` IDs with characters that are replaced in sequence names, such as `~`, now match their sequences instead of silently getting the default weight of 1. Fixes [#102](https://github.com/nf-core/taxmarker/issues/102) (by @erikrikarddaniel, reviewed by @piplus2)
- [#110](https://github.com/nf-core/taxmarker/pull/110) RAxML-NG no longer aborts a tree search, tree evaluation or model selection on its start-up check for oversubscribed cores; before, only the divided tree search skipped that check (by @erikrikarddaniel, reviewed by @apeltzer)

### `Dependencies`

| Dependency   | Old version | New version |
| ------------ | ----------- | ----------- |
| sativa-epang | 0.10.2      | 0.10.3      |

## v1.0.0 - [2026-11-30]

Initial release of nf-core/taxmarker, created with the [nf-core](https://nf-co.re/) template.

### `Dependencies`

| Dependency   | Old version | New version |
| ------------ | ----------- | ----------- |
| biopython    |             | 1.84        |
| EMBOSS       |             | 6.6.0       |
| HMMER        |             | 3.4         |
| MAFFT        |             | 7.520       |
| MultiQC      |             | 1.35        |
| pigz         |             | 2.8         |
| Python       |             | 3.11        |
| RAxML-NG     |             | 2.0.3       |
| raxtax       |             | 1.6.0       |
| samtools     |             | 1.23.1      |
| sativa-epang |             | 0.10.2      |
| SeqKit       |             | 2.13.0      |
| VSEARCH      |             | 2.31.0      |
