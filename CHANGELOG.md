# nf-core/taxmarker: Changelog

The format is based on [Keep a Changelog](https://keepachangelog.com/en/1.0.0/)
and this project adheres to [Semantic Versioning](https://semver.org/spec/v2.0.0.html).

## v1.2.0dev - [date]

### `Added`

- [#NNN](https://github.com/nf-core/taxmarker/pull/NNN) The lineages of the taxonomy are checked against a taxonomic backbone, the Catalogue of Life by default, right after the input preparation (`--taxonomy_backbone`, on by default with `auto`). A pinned release from `conf/taxonomy_backbones.config` is downloaded (53 MB) and built into a name table once, and found again in `--taxonomy_backbone_cache` by later runs. Each lineage is anchored on its finest species, genus, family or order name the backbone knows in the declared kingdom (`--taxonomy_backbone_ranks`), a synonym followed only when its accepted placement shares the lineage's family, order or class, and what the backbone places elsewhere is rewritten in the input's own vocabulary, as UNITE's Leichhardtia (filed under Pinales/Cupressaceae, an Apocynaceae genus), Swartzia (filed as a moss, a legume) and Polygalaceae (under Polygalales, Fabales in the backbone); changes confined to an unchecked rank, unsupported synonyms, ambiguous names and undeclared kingdoms are listed for review, never rewritten, and a cross-kingdom homonym is never moved. GTDB input and prokaryote genera are skipped, and so is everything below `--taxonomy_backbone_min_coverage`; with `auto`, a failed download skips the check with a warning. Every decision is in `taxonomybackbone/`. Fixes [#78](https://github.com/nf-core/taxmarker/issues/78) (by @Aaramis)

### `Changed`

- [#144](https://github.com/nf-core/taxmarker/pull/144) The `test_*` profiles include `conf/test.config` instead of repeating its resource limits and `raxmlng_blopt`, and three pipeline tests that repeated subworkflow tests are dropped: model selection on the root part, model selection with the model in lower case, and alignment in chunks. Each costs a full run in CI, and the subworkflow tests check the same. Fixes [#129](https://github.com/nf-core/taxmarker/issues/129) (by @Aaramis)
- [#143](https://github.com/nf-core/taxmarker/pull/143) The leave-one-out folds are no longer published: `sativaepang/lootasks/`, `sativaepang/looplace/` and `sativaepang/mergefolds/` are gone from the output directory. Each fold held a near-complete copy of the alignment. `SATIVAEPANG_LOOSCORE` now merges the placement jobs itself, which removes `SATIVAEPANG_MERGEFOLDS`; the mislabels do not change. Fixes [#126](https://github.com/nf-core/taxmarker/issues/126) (by @Aaramis)
- [#142](https://github.com/nf-core/taxmarker/pull/142) Taxonomy resolution, the name check and the conversion to FASTA are one step, `PREPAREINPUT`, that reads the input once. It also finds out whether the sequences are aligned, which the separate `CHECKALIGNED` step did after the clustering: an unaligned input whose sequences left after the clustering and the raxtax prefilter have one length is now aligned by hmmalign or MAFFT, instead of being taken as already aligned. As EMBOSS did, whitespace and digits inside the sequences are removed and empty sequences are dropped; other characters that are not sequence, gap or missing data are removed with a warning. Its files are in `prepareinput/`, instead of `resolvetaxonomy/`, `checknameconsistency/`, `emboss/` and `checkaligned/`, and EMBOSS is no longer used. Fixes [#125](https://github.com/nf-core/taxmarker/issues/125) (by @Aaramis)
- [#138](https://github.com/nf-core/taxmarker/pull/138) Taxonomy and sequences travel through the workflow and its subworkflows as one `[ meta, taxonomy, sequences ]` tuple, instead of two channels paired again before most steps, and `EXPORTREFERENCE` writes the one-per-species taxonomy and alignment for `--run_reference` itself, replacing the `KEEPNAMES` step. The `SATIVA` subworkflow no longer emits its tree and model, which nothing read. Results and file names do not change (by @Aaramis)

### `Fixed`

### `Dependencies`

| Dependency | Old version | New version |
| ---------- | ----------- | ----------- |
| EMBOSS     | 6.6.0       |             |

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
