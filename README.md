<h1>
  <picture>
    <source media="(prefers-color-scheme: dark)" srcset="docs/images/nf-core-taxmarker_logo_dark.png">
    <img alt="nf-core/taxmarker" src="docs/images/nf-core-taxmarker_logo_light.png">
  </picture>
</h1>

[![Open in GitHub Codespaces](https://img.shields.io/badge/Open_In_GitHub_Codespaces-black?labelColor=grey&logo=github)](https://github.com/codespaces/new/nf-core/taxmarker)
[![GitHub Actions CI Status](https://github.com/nf-core/taxmarker/actions/workflows/nf-test.yml/badge.svg)](https://github.com/nf-core/taxmarker/actions/workflows/nf-test.yml)
[![GitHub Actions Linting Status](https://github.com/nf-core/taxmarker/actions/workflows/linting.yml/badge.svg)](https://github.com/nf-core/taxmarker/actions/workflows/linting.yml)[![AWS CI](https://img.shields.io/badge/CI%20tests-full%20size-FF9900?labelColor=000000&logo=Amazon%20AWS)](https://nf-co.re/taxmarker/results)[![Cite with Zenodo](http://img.shields.io/badge/DOI-10.5281/zenodo.24697299-1073c8?labelColor=000000)](https://doi.org/10.5281/zenodo.24697299)
[![nf-test](https://img.shields.io/badge/unit_tests-nf--test-337ab7.svg)](https://www.nf-test.com)

[![Nextflow](https://img.shields.io/badge/version-%E2%89%A526.04.0-green?style=flat&logo=nextflow&logoColor=white&color=%230DC09D&link=https%3A%2F%2Fnextflow.io)](https://www.nextflow.io/)
[![nf-core template version](https://img.shields.io/badge/nf--core_template-4.2.2-green?style=flat&logo=nfcore&logoColor=white&color=%2324B064&link=https%3A%2F%2Fnf-co.re)](https://github.com/nf-core/tools/releases/tag/4.2.2)
[![run with conda](http://img.shields.io/badge/run%20with-conda-3EB049?labelColor=000000&logo=anaconda)](https://docs.conda.io/en/latest/)
[![run with docker](https://img.shields.io/badge/run%20with-docker-0db7ed?labelColor=000000&logo=docker)](https://www.docker.com/)
[![run with singularity](https://img.shields.io/badge/run%20with-singularity-1d355c.svg?labelColor=000000)](https://sylabs.io/docs/)
[![Launch on Seqera Platform](https://img.shields.io/badge/Launch%20%F0%9F%9A%80-Seqera%20Platform-%234256e7)](https://cloud.seqera.io/launch?pipeline=https://github.com/nf-core/taxmarker)

[![Get help on Slack](http://img.shields.io/badge/slack-nf--core%20%23taxmarker-4A154B?labelColor=000000&logo=slack)](https://nfcore.slack.com/channels/taxmarker)[![Follow on Bluesky](https://img.shields.io/badge/bluesky-%40nf__core-1185fe?labelColor=000000&logo=bluesky)](https://bsky.app/profile/nf-co.re)[![Follow on Mastodon](https://img.shields.io/badge/mastodon-nf__core-6364ff?labelColor=FFFFFF&logo=mastodon)](https://mstdn.science/@nf_core)[![Watch on YouTube](http://img.shields.io/badge/youtube-nf--core-FF0000?labelColor=000000&logo=youtube)](https://www.youtube.com/c/nf-core)

## Introduction

**nf-core/taxmarker** is a re-implementation of the Sativa pipeline by Kozlov et al. [2016] that identifies taxonomically mislabelled sequences.
It takes as input a sequences file (aligned or unaligned) and a file describing the proposed taxonomy of each sequence.
Using evolutionary placement, it identifies sequences in the alignment that do not have a phylogenetic signal that corresponds to their taxonomies.

> [!NOTE]
> There are slight differences between this implementation and the original in how sequences are scored as having a correct taxonomy or not.
> More testing is needed to evaluate these differences.

<picture>
  <source media="(prefers-color-scheme: dark)" srcset="docs/images/nf-core-taxmarker_metro_map_dark.svg">
  <img alt="nf-core/taxmarker workflow metro map" src="docs/images/nf-core-taxmarker_metro_map_light.svg">
</picture>

1. Resolve taxonomy: from `--taxonomy` if given, otherwise derived from `--sequences` record headers instead (GTDB-style: `>id taxonomy;string`); if both are present, the file wins, with a warning rather than silently ignoring the header text
2. Check that names in the two are consistent and do not contain problematic characters
3. Check each lineage against a taxonomic backbone, the [Catalogue of Life](https://www.catalogueoflife.org) by default (`--taxonomy_backbone`; a pinned release is downloaded and built once per `--taxonomy_backbone_cache`), at the ranks of `--taxonomy_backbone_ranks` (every rank from the species to the kingdom by default): what the backbone places elsewhere is listed, and rewritten in the input's own vocabulary with `--taxonomy_backbone_apply`, a synonym followed only when the rest of the lineage supports it, and every other difference is listed for review; skipped for GTDB input and prokaryotes, and when too few genera are found (`--taxonomy_backbone_min_coverage`)
4. Reduce the input to one representative sequence per (cluster, taxon) pair before anything downstream sees it: an optional absolute weight cutoff (`--sequence_weights`, `--min_weight`), then [VSEARCH](https://github.com/torognes/vsearch) clustering (`--cluster_identity`, default `1.0` -- a safe no-op pure dereplication), then per-cluster/per-taxon selection by sequence length and weight (disable entirely with `--skip_clustering`). Sequences absent from `--sequence_weights` default to weight 1, degrading gracefully to "pick the longest sequence per taxon" with no weight table at all; `--upstream GTDB` (with `--gtdb_bac120_metadata`/`--gtdb_ar53_metadata`) computes `--sequence_weights` automatically from GTDB genome-quality/category/taxonomy-agreement metadata instead
5. Optionally flag likely mislabels with [raxtax](https://github.com/noahares/raxtax): quickly self-classify the reference set against its own taxonomy and report sequences it's already confident are mislabeled -- a fast mislabel-detection method in its own right, which also prefilters the much more expensive phylogenetic-placement step below by skipping sequences it has already flagged, so they never reach alignment or placement (disable with `--skip_raxtax`; tune sensitivity with `--raxtax_filter_rank` and `--raxtax_min_confidence`; `--raxtax_leave_out_rank` adds a second pass that leaves each genus out of its own references, which finds a wrong lineage that a whole genus shares)
6. If the sequences are unaligned, align them via [hmmalign](http://hmmer.org) against an HMM profile (`--hmm`, `--hmm_name`), or with [MAFFT](https://mafft.cbrc.jp/alignment/software/) when no HMM is given; already-aligned input passes straight through, detected automatically
7. Filter out sequences too short/incomplete to place reliably, reporting them separately rather than silently dropping them: by non-gap proportion for already-aligned and MAFFT-aligned input (disable with `--skip_gapfilter`; tune with `--min_nongap`), or by HMM profile coverage for hmmalign-derived input (disable with `--skip_profile_cover`; tune with `--min_profile_cover`; `--min_profile_cover_rescue` keeps the best fragment of a taxon that would otherwise be lost)
8. Optionally perform phylogenetic placement (disable entirely with `--skip_sativa`, turning the pipeline into a taxonomy-resolution/alignment/prefilter QC tool -- steps 1-7 above still run as configured), as the SATIVA subworkflow:
   1. Create a bifurcating phylogeny with branch-lengths corresponding to the alignment from the taxonomy tree induced by the taxonomy file ([RAxML-NG](https://github.com/amkozlov/raxml-ng)), searched in parallel parts for large inputs with `--run_divided_tree_search`
   2. Perform a leave-one-out test, placing each sequence back into the phylogeny after removing it, and score each sequence's placement against its declared taxonomy to flag likely mislabels ([sativa-epang](https://github.com/Aaramis/sativa-epang)); spread the placement over several jobs with `--folds_per_job` if you have the cluster for it (unset places every fold in one job); taxa that share identical sequences keep their own lineages unless `--sativa_merge_identical` merges them
9. Optionally export verified reference sequences for downstream classifiers (`--export_n_per_species`, e.g. `1,5,20` or `all`): for each number, at most that many sequences per species (`all` for no limit), ranked by weight times length, in DADA2's `addSpecies`/`assignTaxonomy` formats and with the original headers; for taxonomies without rank prefixes, `--export_species_rank` gives the position of the species
10. Optionally build a reference phylogeny, model, alignment and taxonomy for phylogenetic placement of unknown sequences, from the one-per-species export sequences (`--run_reference`)
11. Summarise the run ([MULTIQC](https://multiqc.info/))

## Usage

> [!NOTE]
> If you are new to Nextflow and nf-core, please refer to [this page](https://nf-co.re/docs/get_started/environment_setup/overview) on how to set-up Nextflow. Make sure to [test your setup](https://nf-co.re/docs/get_started/run-your-first-pipeline) with `-profile test` before running the workflow on actual data.

First, prepare a sequences file and a taxonomy file:

```
      5     50
UnpCCeti   ?????????? ?????????? ?????????? ?????????? G??AGAGUUU
UnpSomer   ?????????? ?????????? ?????????? ?????????? ??AAGAGUUU
UpbRectu   ?????????? ?????????? ?????????? ?????NNNNN N?GAGAGUUU
UxjAloci   ?????????? ?????????? ?????????? ?????????? ?????????U
UyvCanif   ?????????? ?????????? ?????????? ?????????? ?????????C
```

The sequences file can be `phylip`, `clustal` or `fasta` formatted, aligned or not.
Unaligned input is aligned automatically: via `hmmalign` if you pass `--hmm` (and `--hmm_name`, if that profile database holds more than one profile) to say which HMM profile to align against, otherwise with MAFFT.
The taxonomy file should contain the same sequence names as the sequences file, be tab-separated without a header:

```tsv
UnpCCeti        Bacteria;Fusobacteria;Fusobacteriia;Fusobacteriales;Fusobacteriaceae;Cetobacterium;Cetobacterium ceti
UnpSomer        Bacteria;Fusobacteria;Fusobacteriia;Fusobacteriales;Fusobacteriaceae;Cetobacterium;Cetobacterium somerae
UpbRectu        Bacteria;Firmicutes;Clostridia;Clostridiales;Clostridiaceae;Clostridium;Clostridium rectum
UxjAloci        Bacteria;Firmicutes;Clostridia;Clostridiales;Peptostreptococcaceae;Filifactor;Filifactor alocis
UyvCanif        Bacteria;Fusobacteria;Fusobacteriia;Fusobacteriales;Fusobacteriaceae;Fusobacterium;Fusobacterium canifelinum
```

`--taxonomy` is optional: if it's omitted, each `--sequences` FASTA record's header must instead carry the taxonomy directly after its id, GTDB's own single-file convention:

```
>UnpCCeti Bacteria;Fusobacteria;Fusobacteriia;Fusobacteriales;Fusobacteriaceae;Cetobacterium;Cetobacterium ceti
```

(Only possible for FASTA input, since `phylip`/`clustal` records have no room for it.)
If both `--taxonomy` and embedded header text are present, the file wins, and a warning is logged rather than the header text being silently ignored.

(Sequence name characters other than letters, digits, `_`, `.`, `-`, `|` and `/` will be replaced by underscores.)

Now, you can run the pipeline using:

```bash
nextflow run nf-core/taxmarker \
   -profile <docker/singularity/.../institute> \
   --sequences sequences.phy \
   --taxonomy taxonomy.tsv \
   --outdir <OUTDIR>
```

> [!WARNING]
> Please provide pipeline parameters via the CLI or Nextflow `-params-file` option. Custom config files including those provided by the `-c` Nextflow option can be used to provide any configuration _**except for parameters**_; see [docs](https://nf-co.re/docs/running/run-pipelines#using-parameter-files).

For more details and further functionality, please refer to the [usage documentation](https://nf-co.re/taxmarker/usage) and the [parameter documentation](https://nf-co.re/taxmarker/parameters).

## Pipeline output

To see the results of an example test run with a full size dataset refer to the [results](https://nf-co.re/taxmarker/results) tab on the nf-core website pipeline page.
For more details about the output files and reports, please refer to the
[output documentation](https://nf-co.re/taxmarker/output).

## Credits

The Sativa tool was originally written by Alexey Kozlov et al. (see citation below) and ported to Nextflow as nf-core/taxmarker by Daniel Lundin.

We thank the following people for their extensive assistance in the development of this pipeline:

- [Auguste Gardette](https://github.com/Aaramis)
- [Sofoklis Keisaris](https://github.com/Sofokli5)
- [@stev004](https://github.com/stev004)

## Contributions and Support

If you would like to contribute to this pipeline, please see the [contributing guidelines](docs/CONTRIBUTING.md).

For further information or help, don't hesitate to get in touch on the [Slack `#taxmarker` channel](https://nfcore.slack.com/channels/taxmarker) (you can join with [this invite](https://nf-co.re/join/slack)).

## Citations

If you use nf-core/taxmarker for your analysis, please cite it using the following doi: [10.5281/zenodo.24697299](https://doi.org/10.5281/zenodo.24697299)

Please also cite the original article for the algorithm:

> **Phylogeny-Aware Identification and Correction of Taxonomically Mislabeled Sequences.**
>
> Kozlov, Alexey M., Jiajie Zhang, Pelin Yilmaz, Frank Oliver Glöckner, and Alexandros Stamatakis.
>
> Nucleic Acids Research 44, no. 11 (2016): 5022–33. https://doi.org/10.1093/nar/gkw396.

An extensive list of references for the tools used by the pipeline can be found in the [`CITATIONS.md`](CITATIONS.md) file.

You can cite the `nf-core` publication as follows:

> **The nf-core framework for community-curated bioinformatics pipelines.**
>
> Philip Ewels, Alexander Peltzer, Sven Fillinger, Harshil Patel, Johannes Alneberg, Andreas Wilm, Maxime Ulysse Garcia, Paolo Di Tommaso & Sven Nahnsen.
>
> _Nat Biotechnol._ 2020 Feb 13. doi: [10.1038/s41587-020-0439-x](https://dx.doi.org/10.1038/s41587-020-0439-x).
