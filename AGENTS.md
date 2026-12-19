# AGENTS.md

This file provides guidance to coding agents (e.g. Claude Code) when working with code in this repository.

## Project Overview

**nf-core/taxmarker** is a Nextflow bioinformatics pipeline, a re-implementation of the Sativa algorithm (Kozlov et al. 2016), that identifies taxonomically mislabelled sequences by evolutionary placement: it builds a phylogeny from a declared taxonomy, places each sequence back into it after removing it (leave-one-out), and flags sequences whose phylogenetic signal doesn't agree with their declared taxonomy. It is built from the nf-core template (synced to the template of nf-core/tools 4.2.2) and uses Nextflow DSL2. It was first released as v1.0.0.

Requires Nextflow ≥ 26.04.0.

## Commands

**Run the pipeline (with Docker):**

```bash
nextflow run main.nf -profile docker --sequences sequences.fasta --taxonomy taxonomy.tsv --outdir results
```

**Run minimal test suite:**

```bash
nextflow run main.nf -profile test,docker --outdir results
```

**Run nf-test (unit/integration tests):**

```bash
nf-test test tests/default.nf.test
# Run all tests (respects nf-test.config ignore rules):
nf-test test
```

**Lint with nf-core tools:**

```bash
nf-core pipelines lint
```

**Format code (Prettier + Nextflow lint via prek/pre-commit):**

```bash
prek run -a
```

**Update nf-core modules:**

```bash
nf-core modules update <module-name>
```

## Architecture

### Execution flow

```
main.nf
  └── PIPELINE_INITIALISATION   (subworkflows/local/utils_nfcore_taxmarker_pipeline/main.nf)
        validates params, resolves --taxonomy/--sequences into channels
  └── NFCORE_TAXMARKER
        └── TAXMARKER            (workflows/taxmarker.nf)  ← main logic lives here
              ├── SEQKIT_GREP           (modules/nf-core/seqkit/grep/) -- optional, --seqgrep
              │     to enable; keeps only the --sequences records whose header matches, before
              │     anything else runs
              ├── PREPAREINPUT          (modules/local/prepareinput/) -- taxonomy from --taxonomy,
              │     or derived from --sequences record headers if omitted (GTDB-style);
              │     rewrites problematic characters, validates taxonomy/sequences names
              │     match, writes FASTA
              ├── TAXONOMY_BACKBONE     (subworkflows/local/taxonomy_backbone/) -- on by default,
              │     --taxonomy_backbone none to disable; TAXONOMYBACKBONE_BUILD turns a pinned
              │     Catalogue of Life release (conf/taxonomy_backbones.config) into a name table,
              │     once per --taxonomy_backbone_cache, and TAXONOMYBACKBONE_CHECK rewrites, in the
              │     input's own vocabulary, the lineages the backbone places elsewhere;
              │     skipped for GTDB input and prokaryotes
              ├── GTDBWEIGHTTRANSLATE   (modules/local/gtdbweighttranslate/) -- optional,
              │     --upstream 'GTDB' to enable; computes --sequence_weights automatically
              │     from GTDB genome metadata, runs on the pristine pre-PREPAREINPUT
              │     sequences (needs the raw accession/header, not yet sanitised/stripped)
              ├── WEIGHTED_CLUSTERING   (subworkflows/local/weighted_clustering/) -- optional,
              │     --skip_clustering to disable; reduce the input to one representative per
              │     (cluster, taxon) pair before raxtax/alignment/placement all see it
              ├── RAXTAX_PREFILTER      (subworkflows/local/raxtax_prefilter/) -- optional,
              │     --skip_raxtax to disable; fast raxtax self-classification triage on
              │     unaligned sequences that flags severely mislabeled sequences before
              │     alignment and the expensive placement step
              ├── ENSURE_ALIGNED        (subworkflows/local/ensure_aligned/) -- transparently
              │     aligns unaligned input via hmmalign (--hmm/--hmm_name), or with MAFFT
              │     when no --hmm is given; already-aligned input passes through unchanged
              ├── GAPFILTER / PROFILECOVER (modules/local/{gapfilter,profilecover}/) --
              │     drop sequences too short/incomplete to place reliably (whichever of
              │     ENSURE_ALIGNED's two branches ran: GAPFILTER for given or MAFFT-aligned
              │     input, PROFILECOVER for hmmalign-derived); each has its own skip flag
              ├── SATIVA (subworkflows/local/sativa/) -- optional, --skip_sativa to disable;
              │     builds the reference tree with RAxML-NG, delegates leave-one-out
              │     placement/scoring to Auguste Gardette's sativa-epang fork (EPA-ng-based);
              │     --run_divided_tree_search searches the tree in parts and grafts them
              │     (subworkflows/local/divided_tree_search/)
              ├── UNSEPARABLE           (modules/local/unseparable/) -- optional,
              │     --run_unseparable to enable; finds the species that the marker cannot separate
              │     from a neighbour among the placement's flags (most of a species flagged at the species
              │     rank towards one other species, over the placed sequences and over all they stand
              │     for) and takes their flags out of the set EXPORTREFERENCE drops; mislabels.tsv is
              │     unchanged
              ├── EXPORTREFERENCE       (modules/local/exportreference/) -- optional,
              │     --export_n_per_species to enable; exports the sequences that passed every
              │     check, N per species, for DADA2 and similar classifiers; with
              │     --run_reference it also writes the one-per-species taxonomy and alignment
              ├── TAXONOMY2PHYLOGENY_REFERENCE (subworkflows/local/taxonomy2phylogeny/) --
              │     optional, --run_reference to enable; builds a reference tree from the
              │     one-per-species export
              └── MULTIQC               (modules/nf-core/multiqc/)
  └── PIPELINE_COMPLETION        (subworkflows/local/utils_nfcore_taxmarker_pipeline/main.nf)
        sends email / completion summary
```

Skipping `--skip_sativa` turns the rest of the pipeline into a general-purpose
taxonomy-resolution/alignment/prefilter QC tool; the raxtax prefilter and gap/profile-cover
filters still run as configured. See `README.md` for the full parameter list.

### Key conventions

- **Module arguments**: Pass extra CLI flags to tools via `ext.args` in `conf/modules.config`, not in the module itself.
- **Output paths**: Default publish rule in `conf/modules.config` derives directory from the process name (e.g., `PREPAREINPUT` → `outdir/prepareinput/`). Override per-process with a `publishDir` block.
- **Input**: No samplesheet -- `--sequences` (phylip/clustal/fasta, aligned or not) and an optional `--taxonomy` (TSV; derived from `--sequences` headers if omitted, GTDB-style). Validated implicitly by `PREPAREINPUT`, not a JSON schema file.
- **Params flow in as values**: `main.nf` passes `params.*` into `workflows/taxmarker.nf` through `take:`, and nothing below reads `params.*` directly.
  The one exception is `conf/modules.config`, which reads tool-tuning params for `ext.args`.
- **Meta**: modules and subworkflows return their input meta unchanged. The workflow joins channels on it with `.join()`, so a module that changed it would make items disappear without an error.
- **Parameter schema**: `nextflow_schema.json` defines all pipeline parameters and is used for CLI validation (via nf-schema plugin) and help text generation.
- **Software versions**: Collected via a `channel.topic("versions")` stream and written to `pipeline_info/nf_core_taxmarker_software_mqc_versions.yml` for MultiQC.
- **nf-core modules**: Modules under `modules/nf-core/` and subworkflows under `subworkflows/nf-core/` are managed by nf-core tools — do not edit them directly. Custom/local code goes in `subworkflows/local/`.
- **Local module scripts**: a local module's Python lives in `bin/<module>.py`, called with plain arguments, not inline in `script:`: an inline block or a process template is a Groovy GString and needs every `$` and backslash escaped.
  Each script starts with an author and licence line.
  Constants more than one script needs (the name-character replacement, the gap characters) live once in `bin/taxmarker_common.py` and are imported.
- **Tool identity vs. pipeline identity**: `subworkflows/local/sativa/`, `modules/local/sativaepang/`, and `--skip_sativa` all name the wrapped SATIVA placement algorithm specifically (planned to be proposed upstream as its own nf-core subworkflow) — they are not renamed when the pipeline itself was renamed from `sativa` to `taxmarker`.

### Container registries

All container profiles (`docker`, `singularity`, `apptainer`, etc.) default to `quay.io` as the registry. The `wave` profile enables on-demand container building via Seqera Wave, required for ARM64.

### Test infrastructure

- `nf-test.config` defines test directories and triggers (files that force a full test run when changed).
- Tests run with `-profile test` by default; other pipeline-level profiles exercise specific input shapes: `test_fasta`, `test_clustal`, `test_gtdb`, `test_gtdb_unaligned`, `test_gtdb_embedded`, `test_taxonomy_backbone`, `test_taxonomy_backbone_cached`, `test_full`.
- The other `test_*` profiles, except `test_full`, include `conf/test.config` and set only what differs from it.
- `tests/bin/test_taxonomybackbone.py` is a plain Python test of the two taxonomy backbone scripts (`python3 tests/bin/test_taxonomybackbone.py`), with its small fixtures in `tests/bin/taxonomybackbone/`; no other script has one yet.
- Test fixtures are fetched remotely from the `taxmarker` branch of `nf-core/test-datasets` (`params.pipelines_testdata_base_path`) — no test data is committed to this repo.
- Snapshot files (`*.snap`) track expected outputs — update them with `nf-test test --update-snapshot` after intentional output changes.
