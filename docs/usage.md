# nf-core/taxmarker: Usage

## :warning: Please read this documentation on the nf-core website: [https://nf-co.re/taxmarker/usage](https://nf-co.re/taxmarker/usage)

> _Documentation of pipeline parameters is generated automatically from the pipeline schema and can no longer be found in markdown files._

## Introduction

nf-core/taxmarker identifies taxonomically mislabelled sequences by evolutionary placement: it builds a phylogeny from the declared taxonomy, places each sequence back into it after removing it (leave-one-out), and flags sequences whose phylogenetic signal doesn't agree with their declared taxonomy.
It takes two logical inputs: a set of sequences (`--sequences`) and their proposed taxonomy (`--taxonomy`, or embedded in the sequences themselves -- see below).

## Sequences and taxonomy input

### Sequences (`--sequences`)

Path to a sequences file, aligned or not: phylip (`.phy`, `.phylip`), Clustal (`.aln`), or FASTA (`.fa`, `.fasta`, `.fna`, `.faa`, `.afa`, `.mfa`, `.alnfaa`, `.alnfna`).
The file can be gzipped, e.g. `sequences.fna.gz`.
`--seqgrep <regex>` keeps only the FASTA records whose whole header line matches, for example `--seqgrep 'd__Archaea'` for GTDB's `ssu_all` file.
It needs FASTA input.
Aligned vs. unaligned is detected automatically.
Unaligned content is aligned before continuing through the rest of the pipeline as if it had arrived pre-aligned.
With `--hmm` (path to an HMM profile database) it is aligned via [hmmalign](http://hmmer.org) against that profile, and `--hmm_name` picks one profile if the database holds more than one.
Without `--hmm` it is aligned from scratch with [MAFFT](https://mafft.cbrc.jp/alignment/software/), in a single job.
See [Aligning the sequences](usage/aligning_sequences.md) for which to choose and what each costs.

```bash
--sequences sequences.fasta
```

### Taxonomy (`--taxonomy`)

Optional -- see [Taxonomy embedded in sequence headers](#taxonomy-embedded-in-sequence-headers) below if omitted.
A tab-separated file with two columns and no header: sequence name, and a semicolon-separated taxonomy string.
Spaces around the semicolons, as in `d__Bacteria; p__Bacillota`, are removed.
It must end in `.tax` or `.tsv`, and can be gzipped, e.g. `.tax.gz`.

```tsv title="taxonomy.tsv"
UnpCCeti        Bacteria;Fusobacteria;Fusobacteriia;Fusobacteriales;Fusobacteriaceae;Cetobacterium;Cetobacterium ceti
UnpSomer        Bacteria;Fusobacteria;Fusobacteriia;Fusobacteriales;Fusobacteriaceae;Cetobacterium;Cetobacterium somerae
UpbRectu        Bacteria;Firmicutes;Clostridia;Clostridiales;Clostridiaceae;Clostridium;Clostridium rectum
```

Sequence names in the taxonomy file must match those in `--sequences` (after the sanitisation described below).

Lineages may stop at any rank.
Trailing empty ranks and bare placeholders such as `g__` or `s__` are removed, so a sequence annotated only to genus ends at the genus.
Named placeholders are removed from the end too, as UNITE writes them (`g__Orchidaceae_gen_Incertae_sedis`, `s__Orchidaceae_sp`): a sequence whose genus and species are such placeholders ends at its last named rank, for example the family.
Without this, sequences that are only unresolved would be grouped and tested as one genus or species.
`--unresolved_rank_pattern` decides what counts as a placeholder.
It is a Python regular expression, searched in the rank name without its rank prefix (one to three letters and `__`, such as `g__`).
The default is `(?i)[ _]spp?[.]?$|Incertae[ _]sedis|^unidentified`: a rank ending in `sp`, `sp.`, `spp` or `spp.` after a space or underscore (`spp` is common in BOLD and NCBI-derived names), a rank containing `Incertae sedis` or `Incertae_sedis`, and a rank starting with `unidentified`, in any case.
GTDB's `Genus sp000001` names a real species cluster and stays.
Names such as `Genus_sp1`, `Genus_spp1` or `Genus_sp_nov` are not matched by the default, because `sp` or `spp` must end the name.
A bare `sp. nov.` can stand for several different undescribed species, so add it to the pattern if your database uses it, for example `(?i)[ _]spp?[.]?([ _]nov[.]?)?$`.
The pattern is case-sensitive unless it starts with `(?i)`, which must come first, and it must not contain a single quote.
Set it for databases that use other words, for example `--unresolved_rank_pattern '(?i)^uncultured|^unclassified'`.
To trim only empty ranks, give an empty string with an equals sign, `--unresolved_rank_pattern=''`; without the equals sign Nextflow drops the empty argument.

A lineage is never trimmed below its first rank: a sequence whose only rank is a placeholder keeps it.
Placeholders in the middle of a lineage, followed by a named rank, are kept like empty ranks there, so sequences with an unresolved genus but a named species still share that placeholder genus.
Sequences that end at the same rank after trimming share one taxon, so unresolved species of one genus count as one taxon, for example when clustering picks a representative per taxon.
The mislabel tables show the lineage as trimmed.
Sequences without any annotation, such as a lineage of only `;;;;;;`, are dropped from both the taxonomy and the sequences, with a warning, since they cannot be checked.

### Taxonomy embedded in sequence headers

If `--taxonomy` is omitted, taxonomy is instead derived from each `--sequences` FASTA record's own header, following [GTDB](https://gtdb.ecogenomic.org/)'s own single-file convention: the taxonomy string directly after the sequence id, space-separated.

```
>UnpCCeti Bacteria;Fusobacteria;Fusobacteriia;Fusobacteriales;Fusobacteriaceae;Cetobacterium;Cetobacterium ceti
```

This is only possible for FASTA input -- phylip and Clustal records have no room for embedded text, so those formats always require a separate `--taxonomy` file.

If both `--taxonomy` and embedded header text are present, the file always wins: a warning is logged (rather than the header text being silently ignored) so a mismatch between the two doesn't go unnoticed.

Whichever source is used, sequence headers are stripped down to a bare id before continuing through the rest of the pipeline -- leftover header text risks being mistaken for part of the sequence name by downstream tools.

### Sequence name sanitisation

Sequence name characters other than letters, digits, `_`, `.`, `-`, `|` and `/` are rewritten to underscores in both `--sequences` and `--taxonomy`, since tree tools such as RAxML-NG and EPA-ng can mangle them in leaf names, desyncing the alignment/taxonomy from the tree it builds.

## Taxonomy backbone

Before anything groups or compares sequences by taxon, the lineages of the taxonomy are checked against a taxonomic backbone, the [Catalogue of Life](https://www.catalogueoflife.org) by default, at every rank from the species to the kingdom (`--taxonomy_backbone_ranks`), and what the backbone places elsewhere is listed (`--taxonomy_backbone`, `auto` by default; `none` to disable).
With `--taxonomy_backbone_apply`, those lineages are also rewritten in the taxonomy's own vocabulary for the rest of the run.
A pinned release is downloaded (53 MB) and built into a name table once, and later runs find it in `--taxonomy_backbone_cache` (by default `<outdir>/taxonomybackbone`; set it to a shared directory to reuse it across output directories).
Nothing is downloaded for GTDB input or a taxonomy of prokaryotes.
See [Taxonomy backbone](usage/taxonomy_backbone.md) for the values of `--taxonomy_backbone`, the decision rules, the backbone table format and how to run without internet.

## Weighted clustering

Before alignment, raxtax and placement, the pipeline reduces the input to one representative sequence per (cluster, taxon) pair, collapsing near-duplicate sequences of the same taxon.
See [Weighted clustering](usage/weighted_clustering.md) for the `--sequence_weights`/`--min_weight`/`--cluster_identity` parameters, exactly how VSEARCH decides what counts as a duplicate, and `--upstream GTDB` for computing `--sequence_weights` automatically from GTDB genome metadata.
See [Choosing `--cluster_identity`](usage/choosing_cluster_identity.md) for what a lower value saves and what it costs in flags.

## Partial sequences

Sequences aligned to an HMM profile (`--hmm`) are dropped if they cover too little of it, except the best one of any taxon that would otherwise be lost.
See [Profile coverage and fragment rescue](usage/profile_coverage.md) for the `--min_profile_cover`/`--min_profile_cover_rescue` parameters and how well fragments place.

## Reference tree model

The reference tree is built with RAxML-NG under a topology constraint from the taxonomy.
By default RAxML-NG first selects a substitution model, which can take a quarter or more of the tree building time on large alignments.
Pass a model with `--raxmlng_model`, for example `--raxmlng_model GTR+FO+I+R10`, to skip the selection.
Any model string that RAxML-NG accepts for `--model` works.
`--raxmlng_model` applies to the tree the placement test scores against.
The tree of `--run_reference` takes `--raxmlng_reference_model` and, when that is not set, the same model as `--raxmlng_model`.
With `--run_divided_tree_search` the selection runs once, on the top part of the divided tree, and the other parts use the model it picks.

On large alignments the search itself dominates the run time.
By default the pipeline uses the RAxML-NG fast search (`--raxmlng_fast`): one parsimony starting tree and a simplified topology search that stops early.
The constraint still applies, and the tree is somewhat less optimal than the thorough search gives.
On 5,226 archaeal 16S sequences from GTDB with the same model, the fast search took 3,533 s against 34,657 s and its log-likelihood was 0.03% lower.
The sets of flagged sequences overlapped as much as the sets of two fast searches with different seeds do (Jaccard index 0.86 in both cases).
The fast search also builds the parts of `--run_divided_tree_search` and the tree of `--run_reference`.
Use `--raxmlng_fast false` for the thorough search.

For inputs of some thousands of sequences or more, set a model with `--raxmlng_model`: on archaeal 16S sequences the model selection took a quarter to a half of the run time.
No model suits every data set, so the table lists what has been tested.

| Data          | Model          | Note                                                                                                                                                                                                                         |
| ------------- | -------------- | ---------------------------------------------------------------------------------------------------------------------------------------------------------------------------------------------------------------------------- |
| GTDB 16S rRNA | `GTR+FO+I+R10` | Recommended for GTDB. Model selection chose it in all five archaeal runs tested, and `GTR+FO+R10` or `GTR+FO+I+R10` on bacterial subsets. `GTR+G4` was faster but lost about half of the strong flags on a bacterial subset. |

The suspects of the leave-one-out are confirmed under the same model, which sets the memory of `SATIVAEPANG_LOOSCORE`.
On large DNA references, confirming them under `GTR+G` needs about 40% less memory for that step, and found as many mislabels on MislabelBench (archaeal 16S), but it may confirm fewer suspects on other data.
To use it, add to a [custom configuration](#custom-configuration):

```groovy
process {
    withName: 'SATIVAEPANG_LOOSCORE' {
        ext.args = '-final-model GTR+G'
    }
}
```

For inputs of some thousands of sequences or more, `--run_divided_tree_search` searches parts of the taxonomy in parallel and grafts them together.
See [Divided tree search](usage/divided_tree_search.md) for when it pays off and why it needs a fixed model.

`--raxmlng_seed` sets the seed of the tree search (default 42).
A different seed can give a somewhat different tree and so somewhat different flags.
The published files do not carry the seed in their names, so run another seed with a new `--outdir`.

`--raxmlng_blopt` sets the branch length optimisation method (`nr_fast`, `nr_safe` or `nr_oldstyle`, RAxML-NG's `--blopt`).
Unset uses RAxML-NG's default.
If RAxML-NG stops with a branch length error (BRLEN out-of-bounds), for example on alignments with near-empty sequences, use `nr_safe`.

`--taxcode` (`bac`, `bot`, `zoo` or `vir`, default `bac`) is the taxonomic code passed to sativa-epang, which governs its nomenclature-revision suggestions.

## Taxa that share identical sequences

By default, the leave-one-out test keeps every sequence under its declared lineage, also when the input holds identical sequences under different taxa.
The `identical_seq_other_taxon` column of the [mislabels table](output.md#mislabels) marks the flagged sequences that have an identical sequence under another lineage.

`--sativa_merge_identical` turns on sativa-epang's merge of such taxa (`-merge-identical`) before the test.
sativa-epang looks at each group of sequences that are identical in the alignment it is given, with `?` and upper-case `N` counted as gaps, and counts, for each taxon in the group, its sequences in the group.
A taxon qualifies when that count is more than 60% of its sequences, and of at least `--sativa_merge_min_seqs` sequences when that is set; the taxa that qualify in the same group, if there are at least two, are merged into one.
A taxon here is a whole declared lineage, and its sequences are those that reach the placement step, after the clustering, the raxtax prefilter and the gap or profile-coverage filter.
The merged taxon, `__TAXCLUSTER<n>__<first member>`, sits under the common ancestor of its members, and all their sequences, not only the identical ones, are tested under it.
This is not the merge of sativa-epang 0.10.5 and earlier, which put the merged taxon under the lineage of its first member.
`sativaepang/*.merged_taxa.tsv` lists the merged taxa (see [Output](output.md#leave-one-out-placement)), and the mislabels table keeps the declared lineage in `original_label`.

With the clustering on (the default), the pipeline keeps one representative per cluster and taxon, and identical sequences fall in the same cluster, so each taxon of a group of identical sequences mostly counts one sequence in it.
The clustering compares the raw sequences without gaps, and sativa-epang the alignment, which with `--hmm` is trimmed to the profile and masked, so two representatives of one taxon that differ as raw sequences can still be identical in the alignment.
In practice the merge then mostly takes taxa left with a single representative, and `--sativa_merge_min_seqs` of 2 or more mostly turns it off.
With `--skip_clustering`, the counts are those of the input sequences, as in a direct sativa-epang run.

The merge also hides wrong labels: when several sequences copied from one taxon carry the label of another, they are identical to sequences of the taxon they came from, and the two taxa are merged.
On MislabelBench (GTDB archaeal 16S, with sativa-epang alone, outside taxmarker), the recall of wrong labels shared by several sequences was 38% with the merge of 0.10.5 and 52% without the merge, which flagged 3% more correct labels than 0.10.5 did (5,456 against 5,290 flags summed over 63 sets).
How these figures carry over to the pipeline, which clusters its input by default, has not been measured.

`--sativa_merge_min_seqs` only applies with `--sativa_merge_identical`, and is ignored with a warning without it.

The two parameters reach sativa-epang through `ext.args` of `SATIVAEPANG_REFERENCE` in `conf/modules.config`.
An `ext.args` of your own for that process, in a [custom configuration](#custom-configuration), replaces them, and `*.merged_taxa.tsv` is then published only if `--sativa_merge_identical` is also given, since the publication follows the parameter.

## Reference export

With `--export_n_per_species` or `--run_reference`, the final products of a run are in `export/`: the files below, the reference of `--run_reference` (next section) and a copy of the mislabels table (`*.mislabels.tsv`, see [Output](output.md#mislabels)).
Without them, the mislabels table is only in `mislabels/`.
The other output directories hold intermediate results, which most users can skip.

`--export_n_per_species` takes a comma-separated list of numbers, e.g. `1,5,20`, and writes four files to `export/` for each.
The word `all` can be used as a number, e.g. `1,5,all`, to export every sequence that passed (the files are then named `*.all.*` instead of `*.n<N>.*`).
The files are:

- `*.n<N>.addSpecies.fna.gz`: `>ID Genus species`, for DADA2's `addSpecies()`.
- `*.n<N>.assignTaxonomy.fna.gz`: `>rank1;rank2;...;species;`, rank prefixes such as `d__` removed, for DADA2's `assignTaxonomy()`.
- `*.n<N>.general.fna.gz`: the original headers, unchanged. A taxonomy in the headers stays as it was in the input, also with `--taxonomy_backbone_apply`.
- `*.n<N>.names.txt`: the names of the exported sequences, one per line.

`addSpecies()` needs a genus and a species for each sequence.
Lineages with rank prefixes (`g__`, `s__`) give them directly.
A species written with underscores, as in UNITE's `s__Amanita_muscaria`, is exported as `Amanita muscaria`.
Without prefixes, the species is the last rank of the deepest lineage, and the run warns which rank it took.
If the deepest lineage stops at the genus, set `--export_species_rank` to the position of the species in a full lineage, e.g. `7` for `Domain;Phylum;Class;Order;Family;Genus;Species`; shorter lineages then get no `addSpecies()` record.

Each file holds at most N sequences per species (all of them for `all`), ranked by weight (`--sequence_weights` or `--upstream GTDB`) times length, or by length alone with `--skip_clustering`, which leaves the weights out.
Only sequences that passed every check that ran are exported, except with `--run_unseparable` (below).
A cluster member inherits its representative's verdict, so identical copies from different genomes can fill a species' N slots.
Sequences dropped by a filter before the last check, such as short fragments, are left out.

With `--run_unseparable`, the export also keeps the sequences flagged towards a neighbouring species that the marker cannot separate from their own.
For example, with `--skip_clustering`, if 8 of the 10 sequences of species A are flagged at the species rank towards species B, the 8 are not treated as flagged, i.e. they are kept for export.
If only 3 of the 10 are, the 3 are left out as usual.
The mislabels table lists the flagged sequences in both cases.
The species has to have at least `--unseparable_min_placed` (default 5) placed sequences, and at least `--unseparable_min_share` (default 0.5) of its sequences have to be flagged towards the same neighbour, counted both over the placed sequences and over all sequences they stand for.
`unseparable/*.pairs.tsv` lists every pair with a flag at the species rank, with its share and verdict.
See [Output](output.md#species-the-marker-cannot-separate) for the whole rule and more examples.

## Reference for phylogenetic placement

`--run_reference` builds a reference phylogeny for placing unknown sequences, from one sequence per species, and writes it to `export/`, next to the other final products:

- `*.raxml.bestTree`: the phylogeny, constrained by the taxonomy.
- `*.raxml.bestModel`: the RAxML-NG model, selected for this alignment unless a model is given (see `--raxmlng_reference_model`).
- `*.reference.fasta`: the alignment the tree was built from.
- `*.reference.tax`: the declared taxonomy of the same sequences.
- `*.guide.nwk`: the taxonomy-only guide tree used as the constraint.

The sequences are the same as in the one-per-species reference export (`--export_n_per_species`, number 1), which `--run_reference` writes to `export/` even when that option is not given.
`export/*.n1.names.txt` lists them.
The names in the reference files and in `*.names.txt` are the sequence names the pipeline works with, in which characters other than letters, digits, `_`, `.`, `-`, `|` and `/` have been replaced by `_`; the headers in `export/*.fna.gz` keep the original ones.
A species with no sequence that passed every check has none in the reference.
The tree is a second RAxML-NG search, run with the settings of the first one (`--raxmlng_fast`, `--raxmlng_seed`, `--raxmlng_blopt`) and, unless `--raxmlng_reference_model` is set, its model.

## Running the pipeline

The typical command for running the pipeline is as follows:

```bash
nextflow run nf-core/taxmarker --sequences ./sequences.fasta --taxonomy ./taxonomy.tsv --outdir ./results -profile docker
```

This will launch the pipeline with the `docker` configuration profile. See below for more information about profiles.

Note that the pipeline will create the following files in your working directory:

```bash
work                # Directory containing the nextflow working files
<OUTDIR>            # Finished results in specified location (defined with --outdir)
.nextflow.log       # Log file from Nextflow
# Other nextflow hidden files, eg. history of pipeline runs and old logs.
```

If you wish to repeatedly use the same parameters for multiple runs, rather than specifying each flag in the command, you can specify these in a params file.

Pipeline settings can be provided in a `yaml` or `json` file via `-params-file <file>`.

> [!WARNING]
> Do not use `-c <file>` to specify parameters as this will result in errors. Custom config files specified with `-c` must only be used for [tuning process resource specifications](https://nf-co.re/docs/running/run-pipelines#configuring-pipelines), other infrastructural tweaks (such as output directories), or module arguments (args).

The above pipeline run specified with a params file in yaml format:

```bash
nextflow run nf-core/taxmarker -profile docker -params-file params.yaml
```

with:

```yaml title="params.yaml"
sequences: './sequences.fasta'
taxonomy: './taxonomy.tsv'
outdir: './results/'
<...>
```

You can also generate such `YAML`/`JSON` files via [nf-core/launch](https://nf-co.re/launch).

### Updating the pipeline

When you run the above command, Nextflow automatically pulls the pipeline code from GitHub and stores it as a cached version. When running the pipeline after this, it will always use the cached version if available - even if the pipeline has been updated since. To make sure that you're running the latest version of the pipeline, make sure that you regularly update the cached version of the pipeline:

```bash
nextflow pull nf-core/taxmarker
```

### Reproducibility

It is a good idea to specify the pipeline version when running the pipeline on your data. This ensures that a specific version of the pipeline code and software are used when you run your pipeline. If you keep using the same tag, you'll be running the same version of the pipeline, even if there have been changes to the code since.

First, go to the [nf-core/taxmarker releases page](https://github.com/nf-core/taxmarker/releases) and find the latest pipeline version - numeric only (eg. `1.3.1`). Then specify this when running the pipeline with `-r` (one hyphen) - eg. `-r 1.3.1`. Of course, you can switch to another version by changing the number after the `-r` flag.

This version number will be logged in reports when you run the pipeline, so that you'll know what you used when you look back in the future. For example, at the bottom of the MultiQC reports.

To further assist in reproducibility, you can use share and reuse [parameter files](#running-the-pipeline) to repeat pipeline runs with the same settings without having to write out a command with every single parameter.

> [!TIP]
> If you wish to share such profile (such as upload as supplementary material for academic publications), make sure to NOT include cluster specific paths to files, nor institutional specific profiles.

## Core Nextflow arguments

> [!NOTE]
> These options are part of Nextflow and use a _single_ hyphen (pipeline parameters use a double-hyphen)

### `-profile`

Use this parameter to choose a configuration profile. Profiles can give configuration presets for different compute environments.

Several generic profiles are bundled with the pipeline which instruct the pipeline to use software packaged using different methods (Docker, Singularity, Podman, Shifter, Charliecloud, Apptainer, Conda) - see below.

> [!IMPORTANT]
> We highly recommend the use of Docker or Singularity containers for full pipeline reproducibility, however when this is not possible, Conda is also supported.

The pipeline also dynamically loads configurations from [https://github.com/nf-core/configs](https://github.com/nf-core/configs) when it runs, making multiple config profiles for various institutional clusters available at run time. For more information and to check if your system is supported, please see the [nf-core/configs documentation](https://github.com/nf-core/configs#documentation).

Note that multiple profiles can be loaded, for example: `-profile test,docker` - the order of arguments is important!
They are loaded in sequence, so later profiles can overwrite earlier profiles.

If `-profile` is not specified, the pipeline will run locally and expect all software to be installed and available on the `PATH`. This is _not_ recommended, since it can lead to different results on different machines dependent on the computer environment.

- `test`
  - A profile with a complete configuration for automated testing
  - Includes links to test data so needs no other parameters
- `docker`
  - A generic configuration profile to be used with [Docker](https://docker.com/)
- `singularity`
  - A generic configuration profile to be used with [Singularity](https://sylabs.io/docs/)
- `podman`
  - A generic configuration profile to be used with [Podman](https://podman.io/)
- `shifter`
  - A generic configuration profile to be used with [Shifter](https://nersc.gitlab.io/development/shifter/how-to-use/)
- `charliecloud`
  - A generic configuration profile to be used with [Charliecloud](https://charliecloud.io/)
- `apptainer`
  - A generic configuration profile to be used with [Apptainer](https://apptainer.org/)
- `wave`
  - A generic configuration profile to enable [Wave](https://seqera.io/wave/) containers. Use together with one of the above.
- `conda`
  - A generic configuration profile to be used with [Conda](https://conda.io/docs/). Please only use Conda as a last resort i.e. when it's not possible to run the pipeline with Docker, Singularity, Podman, Shifter, Charliecloud, or Apptainer.

### `-resume`

Specify this when restarting a pipeline. Nextflow will use cached results from any pipeline steps where the inputs are the same, continuing from where it got to previously. For input to be considered the same, not only the names must be identical but the files' contents as well. For more info about this parameter, see [this blog post](https://www.nextflow.io/blog/2019/demystifying-nextflow-resume.html).

You can also supply a run name to resume a specific run: `-resume [run-name]`. Use the `nextflow log` command to show previous run names.

### `-c`

Specify the path to a specific config file (this is a core Nextflow command). See the [nf-core website documentation](https://nf-co.re/usage/configuration) for more information.

## Custom configuration

### Resource requests

Whilst the default requirements set within the pipeline will hopefully work for most people and with most input data, you may find that you want to customise the compute resources that the pipeline requests. Each step in the pipeline has a default set of requirements for number of CPUs, memory and time. For most of the pipeline steps, if the job exits with any of the error codes specified [here](https://github.com/nf-core/rnaseq/blob/4c27ef5610c87db00c3c5a3eed10b1d161abf575/conf/base.config#L18) it will automatically be resubmitted with a higher resources request (2 x original). If it still fails after that then the pipeline execution is stopped, once the tasks that are already running have finished.

The `sativa-epang` steps that run EPA-ng (`SATIVAEPANG_REFERENCE`, `SATIVAEPANG_LOOPLACE` and `SATIVAEPANG_LOOSCORE`) request memory from the size of the reference.
One EPA-ng run peaks at about

```
(2n - 3) x (54 x S x K x A / 4 + 128 x S + 48 x 1000) bytes
```

where `n` is the number of reference sequences, `S` the number of alignment columns, `K` the number of rate categories of the reference model (4 for `+G4`, 10 for `+R10`) and `A` its number of states (4 for DNA, 20 for proteins).
The terms are the likelihood vectors of the tree, a lookup table, and buffers for a chunk of 1000 queries, all per branch.
The pipeline requests 25% more than this, and at least 6 GB.
`SATIVAEPANG_LOOPLACE` runs up to four EPA-ng at once, so it requests that many times as much; `--folds_per_job` lowers this when it gives each job fewer than four folds.
For example, 100,000 16S sequences of 1,533 columns under `GTR+G` request about 134 GB for `SATIVAEPANG_REFERENCE` and 536 GB for `SATIVAEPANG_LOOPLACE`, and half of that at 50,000 sequences.
An alignment of a shorter marker, such as ITS, needs proportionally less.
To place one fold at a time instead, which needs a quarter of the memory and took 1.5 times as long at 16,000 sequences, pass `-fold-jobs 1` to `SATIVAEPANG_LOOPLACE`:

```groovy
process {
    withName: 'SATIVAEPANG_LOOPLACE' {
        ext.args = { (meta.nshards > 1 ? "-folds ${meta.shard} " : '') + '-fold-jobs 1' }
        memory   = { [meta.epang_memory ?: 6.GB, 6.GB].max() * task.attempt }
    }
}
```

These steps are resubmitted twice, with 2 x and then 3 x the original request, in case the estimate is short.
A setting for all processes, such as `process.maxRetries`, does not change them, as their value is set by process name.
Change it with `withName: 'SATIVAEPANG_.*' { maxRetries = N }` in your configuration.

To change the resource requests, please see the [max resources](https://nf-co.re/docs/running/configuration/nextflow-for-your-system#set-max-resources) and [customise process resources](https://nf-co.re/docs/running/configuration/nextflow-for-your-system#customize-process-resources) section of the nf-core website.

### Custom Containers

In some cases, you may wish to change the container or conda environment used by a pipeline steps for a particular tool. By default, nf-core pipelines use containers and software from the [biocontainers](https://biocontainers.pro/) or [bioconda](https://bioconda.github.io/) projects. However, in some cases the pipeline specified version maybe out of date.

To use a different container from the default container or conda environment specified in a pipeline, please see the [updating tool versions](https://nf-co.re/docs/running/configuration/nextflow-for-your-system#update-tool-versions) section of the nf-core website.

### Custom Tool Arguments

A pipeline might not always support every possible argument or option of a particular tool used in pipeline. Fortunately, nf-core pipelines provide some freedom to users to insert additional parameters that the pipeline does not include by default.

To learn how to provide additional arguments to a particular tool of the pipeline, please see the [customising tool arguments](https://nf-co.re/docs/running/configuration/nextflow-for-your-system#modifying-tool-arguments) section of the nf-core website.

### nf-core/configs

In most cases, you will only need to create a custom config as a one-off but if you and others within your organisation are likely to be running nf-core pipelines regularly and need to use the same settings regularly it may be a good idea to request that your custom config file is uploaded to the `nf-core/configs` git repository. Before you do this please can you test that the config file works with your pipeline of choice using the `-c` parameter. You can then create a pull request to the `nf-core/configs` repository with the addition of your config file, associated documentation file (see examples in [`nf-core/configs/docs`](https://github.com/nf-core/configs/tree/master/docs)), and amending [`nfcore_custom.config`](https://github.com/nf-core/configs/blob/master/nfcore_custom.config) to include your custom profile.

See the main [Nextflow documentation](https://www.nextflow.io/docs/latest/config.html) for more information about creating your own configuration files.

If you have any questions or issues please send us a message on [Slack](https://nf-co.re/join/slack) on the [`#configs` channel](https://nfcore.slack.com/channels/configs).

## Running in the background

Nextflow handles job submissions and supervises the running jobs. The Nextflow process must run until the pipeline is finished.

The Nextflow `-bg` flag launches Nextflow in the background, detached from your terminal so that the workflow does not stop if you log out of your session. The logs are saved to a file.

Alternatively, you can use `screen` / `tmux` or similar tool to create a detached session which you can log back into at a later time.
Some HPC setups also allow you to run nextflow within a cluster job submitted your job scheduler (from where it submits more jobs).

## Nextflow memory requirements

In some cases, the Nextflow Java virtual machines can start to request a large amount of memory.
We recommend adding the following line to your environment to limit this (typically in `~/.bashrc` or `~./bash_profile`):

```bash
NXF_OPTS='-Xms1g -Xmx4g'
```
