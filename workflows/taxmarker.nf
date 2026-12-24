/*
~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~
    IMPORT MODULES / SUBWORKFLOWS / FUNCTIONS
~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~
*/
include { MULTIQC                } from '../modules/nf-core/multiqc/main'
include { paramsSummaryMap       } from 'plugin/nf-schema'
include { paramsSummaryMultiqc   } from '../subworkflows/nf-core/utils_nfcore_pipeline'
include { softwareVersionsToYAML } from '../subworkflows/nf-core/utils_nfcore_pipeline'
include { methodsDescriptionText } from '../subworkflows/local/utils_nfcore_taxmarker_pipeline'
include { PREPAREINPUT           } from '../modules/local/prepareinput/main'
include { TAXONOMY_BACKBONE      } from '../subworkflows/local/taxonomy_backbone'
include { GTDBWEIGHTTRANSLATE    } from '../modules/local/gtdbweighttranslate/main'
include { SEQKIT_GREP            } from '../modules/nf-core/seqkit/grep/main'
include { WEIGHTED_CLUSTERING    } from '../subworkflows/local/weighted_clustering'
include { ENSURE_ALIGNED         } from '../subworkflows/local/ensure_aligned'
include { GAPFILTER              } from '../modules/local/gapfilter/main'
include { PROFILECOVER           } from '../modules/local/profilecover/main'
include { RAXTAX_PREFILTER       } from '../subworkflows/local/raxtax_prefilter'
include { SATIVA as SWF_SATIVA   } from '../subworkflows/local/sativa'
include { UNSEPARABLE            } from '../modules/local/unseparable/main'
include { EXPORTREFERENCE        } from '../modules/local/exportreference/main'
include { TAXONOMY2PHYLOGENY as TAXONOMY2PHYLOGENY_REFERENCE } from '../subworkflows/local/taxonomy2phylogeny/main'

/*
~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~
    RUN MAIN WORKFLOW
~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~
*/

workflow TAXMARKER {

    take:
    ch_taxonomy        // channel: taxonomy file, or [] if not provided (derived from --sequences headers instead)
    ch_sequences       // channel: sequences file, aligned or not
    seqgrep              // value: keep only --sequences records whose header matches this pattern, or null/empty to skip filtering
    unresolved_rank_pattern // value: regular expression for placeholder ranks to trim from the end of a lineage, or null/empty for none
    upstream             // value: name of an upstream data source ('GTDB'), or null/empty for none
    taxonomy_backbone    // value: auto, col, a catalogue key, none, or the path of a name table or a CoL archive
    taxonomy_backbones   // value: the catalogue of backbones (conf/taxonomy_backbones.config)
    taxonomy_backbone_cache // value: directory where built backbones are published and looked up
    taxonomy_backbone_apply // value: rewrite the lineages the backbone places elsewhere, or only list them?
    gtdb_bac120_metadata // value: path to GTDB bac120 metadata, or null/empty if not needed
    gtdb_ar53_metadata   // value: path to GTDB ar53 metadata, or null/empty if not needed
    skip_clustering      // value: skip WEIGHTED_CLUSTERING entirely?
    sequence_weights   // value:   path to a two-column weight table, or null/empty if not supplied
    min_weight         // value:   absolute weight cutoff, or null/empty to skip it
    skip_raxtax        // value:   skip the raxtax prefilter?
    raxtax_filter_rank // value:   rank, counted from the deepest rank of the taxonomy, that the first raxtax pass checks; only read for a warning here, conf/modules.config passes it on
    raxtax_leave_out_rank // value: rank, counted from the deepest rank of the taxonomy, whose taxa the raxtax prefilter leaves out in a second pass, or 0 for the first pass alone
    skip_gapfilter     // value:   skip the gap filter (already-aligned or MAFFT-aligned input)?
    skip_profile_cover // value:   skip the profile-coverage filter (hmmalign-derived input)?
    skip_sativa        // value:   skip the phylogenetic placement subworkflow entirely?
    taxcode            // value:   taxonomic code for sativa-epang (bac/bot/zoo/vir)
    raxmlng_model      // value:   RAxML-NG model for the reference tree, or DNA to select one
    raxmlng_reference_model // value: RAxML-NG model for the --run_reference tree, or null for raxmlng_model
    folds_per_job      // value:   folds each placement job places, or null for all in one
    sativa_merge_identical // value: merge the taxa that share identical sequences before the leave-one-out test? (passed on by conf/modules.config)
    sativa_merge_min_seqs  // value: smallest taxon the merge takes, or null for sativa-epang's default (passed on by conf/modules.config)
    run_unseparable    // value:   keep the sequences of species the marker cannot separate out of the export's flagged set?
    export_n_per_species // value: comma-separated sequences per species to export (a number or 'all'), or null to skip the export
    export_species_rank // value:  rank of the species in lineages without rank prefixes, or null for the depth of the deepest lineage
    run_reference      // value:   build the reference tree for phylogenetic placement from the sequences that pass every step?
    run_divided_tree_search // value: search the reference trees in parts and graft them, for large inputs?
    hmm                // value:   path to an HMM profile database, or null/empty to align unaligned input with MAFFT
    hmm_name           // value:   name of a specific profile within hmm, or null/empty
    align_chunk_size   // value:   sequences aligned per hmmalign job
    multiqc_config
    multiqc_logo
    multiqc_methods_description
    outdir

    main:

    def ch_versions = channel.empty()
    def ch_multiqc_files = channel.empty()

    //
    // Collate and save software versions
    //
    def topic_versions = channel.topic("versions")
        .distinct()
        .branch { entry ->
            versions_file: entry instanceof Path
            versions_tuple: true
        }

    def topic_versions_string = topic_versions.versions_tuple
        .map { process, tool, version ->
            [ process[process.lastIndexOf(':')+1..-1], "  ${tool}: ${version}" ]
        }
        .groupTuple(by:0)
        .map { process, tool_versions ->
            tool_versions.unique().sort()
            "${process}:\n${tool_versions.join('\n')}"
        }

    def ch_collated_versions = softwareVersionsToYAML(ch_versions.mix(topic_versions.versions_file))
        .mix(topic_versions_string)
        .collectFile(
            storeDir: "${outdir}/pipeline_info",
            name: 'nf_core_'  +  'taxmarker_software_'  + 'mqc_'  + 'versions.yml',
            sort: true,
            newLine: true
        )

    //
    // MODULE: SEQKIT_GREP (optional, --seqgrep to enable)
    //
    // Keep only matching --sequences records before anything else runs, e.g. to
    // restrict a combined multi-taxon reference set to the records wanted.
    //
    // The one meta every step carries; publish names and task hashes depend on it.
    def ch_sequences_for_resolve = ch_sequences.map { seq -> [ [ id: 'user-alignment' ], seq ] }
    if (seqgrep) {
        SEQKIT_GREP(ch_sequences_for_resolve, [], '')
        ch_sequences_for_resolve = SEQKIT_GREP.out.filter
    }

    //
    // MODULE: PREPAREINPUT
    //
    // Resolve taxonomy from an explicit --taxonomy file if given; otherwise derive it
    // from --sequences record headers instead (GTDB-style: >id taxonomy;string), no
    // separate mode-switch param needed. If both a file and embedded header text are
    // present, the file wins -- warned about, not silently ignored. Then rewrite
    // characters difficult for downstream tools (e.g. parens) in both, check that the
    // rewritten names agree, and write the sequences as FASTA with headers stripped
    // down to a bare id. While reading them, it also finds out whether they are
    // aligned (all one length), which ENSURE_ALIGNED goes by. A process, so a large
    // input doesn't inflate the head job.
    //
    PREPAREINPUT(
        // '' (no taxonomy given, see PIPELINE_INITIALISATION) becomes [] here, right
        // at the input tuple PREPAREINPUT itself receives -- the literal empty
        // list Nextflow recognises as "optional path input, absent" when it's one
        // element of a freshly-built tuple, as opposed to a channel item in its own
        // right (which .combine() would silently flatten away).
        ch_sequences_for_resolve.combine(ch_taxonomy).map { meta, seq, tax -> [ meta, tax ?: [], seq ] },
        unresolved_rank_pattern ?: ''
    )
    PREPAREINPUT.out.warnings.subscribe { _meta, warnings_file -> logText(warnings_file, true) }
    def ch_taxonomy_checked = PREPAREINPUT.out.taxonomy

    //
    // SUBWORKFLOW: TAXONOMY_BACKBONE (on by default, --taxonomy_backbone none to disable)
    //
    // Check each lineage against a taxonomic backbone (the Catalogue of Life by default),
    // before anything groups or compares sequences by taxon, and list what it places
    // elsewhere. With --taxonomy_backbone_apply, those lineages are rewritten for the rest
    // of the run; without it, the input's own are kept. Skipped for GTDB input, which is
    // its own backbone, so nothing is downloaded for it.
    //
    if (taxonomy_backbone != 'none' && upstream != 'GTDB') {
        TAXONOMY_BACKBONE(
            ch_taxonomy_checked,
            taxonomy_backbone,
            taxonomy_backbones,
            taxonomy_backbone_cache,
            unresolved_rank_pattern
        )
        TAXONOMY_BACKBONE.out.warnings.subscribe { _meta, warnings_file -> logText(warnings_file, true) }
        TAXONOMY_BACKBONE.out.summary.subscribe { _meta, summary_file -> logText(summary_file, false) }
        if (taxonomy_backbone_apply) {
            ch_taxonomy_checked = TAXONOMY_BACKBONE.out.taxonomy
        } else {
            log.info("Taxonomy backbone: the lineages are listed in taxonomybackbone/, not rewritten; --taxonomy_backbone_apply rewrites them.")
        }
    } else if (taxonomy_backbone != 'none') {
        log.info("Taxonomy backbone check skipped: with --upstream 'GTDB', the GTDB taxonomy is its own backbone.")
    }
    def ch_checked = ch_taxonomy_checked.join(PREPAREINPUT.out.sequences)
    def ch_aligned = PREPAREINPUT.out.aligned.map { meta, aligned -> [ meta, aligned == 'true' ] }

    //
    // MODULE: GTDBWEIGHTTRANSLATE (optional, --upstream 'GTDB' to enable)
    //
    // Translates GTDB genome metadata into the generic --sequence_weights table
    // WEIGHTED_CLUSTERING consumes below. Runs on the
    // pristine, pre-PREPAREINPUT sequences: it needs both the GTDB accession
    // (before PREPAREINPUT sanitises '~' away) and each record's own header
    // metadata (e.g. [contig_len=...]), neither of which survive past this point.
    //
    // Every branch below wraps its value in a 1-element list -- see WEIGHTED_CLUSTERING's
    // own comment on ch_sequence_weights for why: .combine() would otherwise flatten a
    // bare [] payload's own (zero) elements in, instead of one empty-list slot.
    def ch_sequence_weights
    if (upstream == 'GTDB') {
        if (!gtdb_bac120_metadata && !gtdb_ar53_metadata) {
            error("--upstream 'GTDB' needs --gtdb_bac120_metadata and/or --gtdb_ar53_metadata.")
        }
        if (sequence_weights) {
            // Same precedent as --taxonomy winning over embedded taxonomy text.
            log.warn("Both --upstream 'GTDB' and --sequence_weights were given; the explicit --sequence_weights file wins.")
            ch_sequence_weights = channel.value([ file(sequence_weights, checkIfExists: true) ])
        } else {
            GTDBWEIGHTTRANSLATE(
                ch_sequences_for_resolve,
                gtdb_bac120_metadata ? file(gtdb_bac120_metadata, checkIfExists: true) : [],
                gtdb_ar53_metadata   ? file(gtdb_ar53_metadata, checkIfExists: true)   : []
            )
            ch_sequence_weights = GTDBWEIGHTTRANSLATE.out.weights.map { _meta, weights -> [ weights ] }
        }
    } else {
        ch_sequence_weights = channel.value([ sequence_weights ? file(sequence_weights, checkIfExists: true) : [] ])
    }

    //
    // SUBWORKFLOW: WEIGHTED_CLUSTERING (optional, skip_clustering to disable)
    //
    // Reduce the input set to one representative per (cluster, taxon) pair before
    // raxtax, alignment and placement all see it.
    // --cluster_identity reaches VSEARCH_CLUSTER through ext.args in conf/modules.config.
    //
    def ch_clustered
    def ch_selection
    def run_clustering = !skip_clustering
    if (run_clustering) {
        WEIGHTED_CLUSTERING(ch_checked, ch_sequence_weights, min_weight)
        ch_clustered = WEIGHTED_CLUSTERING.out.representatives
        ch_selection = WEIGHTED_CLUSTERING.out.selection
        WEIGHTED_CLUSTERING.out.warnings.subscribe { _meta, warnings_file -> logText(warnings_file, true) }
    } else {
        if (min_weight != null || sequence_weights || upstream == 'GTDB') {
            log.warn("Sequence weights and --min_weight have no effect with --skip_clustering.")
        }
        ch_clustered = ch_checked
        ch_selection = ch_checked.map { meta, _tax, _seq -> [ meta, [] ] }
    }

    //
    // SUBWORKFLOW: RAXTAX_PREFILTER (optional, skip_raxtax to disable)
    //
    // Fast raxtax self-classification prefilter ahead of the expensive alignment and
    // EPA-ng-based placement below. Runs on unaligned sequences (raxtax classifies
    // plain sequences, never needs an alignment) so sequences it flags skip alignment
    // entirely instead of only skipping placement. They never reach SWF_SATIVA --
    // they're reported directly via ch_raxtax_mislabels instead.
    //
    def ch_for_alignment
    def ch_raxtax_mislabels
    def run_raxtax = !skip_raxtax
    if (run_raxtax) {
        RAXTAX_PREFILTER(ch_clustered, raxtax_leave_out_rank)
        ch_for_alignment    = RAXTAX_PREFILTER.out.kept
        ch_raxtax_mislabels = RAXTAX_PREFILTER.out.mislabels
        RAXTAX_PREFILTER.out.warnings.subscribe { _meta, warnings_file -> logText(warnings_file, true) }
    } else {
        if (raxtax_leave_out_rank > 0) {
            log.warn("--raxtax_leave_out_rank has no effect with --skip_raxtax.")
        }
        ch_for_alignment    = ch_clustered
        ch_raxtax_mislabels = channel.empty()
    }

    //
    // SUBWORKFLOW: ENSURE_ALIGNED
    //
    // Transparently accepts unaligned input too, with no separate mode-switch param:
    // already-aligned content passes straight through; unaligned content is aligned
    // via hmmalign against the hmm/hmm_name profile, or with MAFFT when no HMM is given,
    // before continuing. Only past this
    // point is the data actually guaranteed to be an alignment.
    //
    ENSURE_ALIGNED(ch_for_alignment.map { meta, _tax, seq -> [ meta, seq ] }, hmm, hmm_name, align_chunk_size, ch_aligned)
    // Only the branch that ran has an alignment to join to.
    def ch_taxonomy_for_alignment = ch_for_alignment.map { meta, tax, _seq -> [ meta, tax ] }
    def ch_aligned_native   = ch_taxonomy_for_alignment.join(ENSURE_ALIGNED.out.alignment_native)
    def ch_aligned_from_hmm = ch_taxonomy_for_alignment.join(ENSURE_ALIGNED.out.alignment_from_hmm)

    //
    // MODULE: GAPFILTER + PROFILECOVER (each optional, own skip flag)
    //
    // Both drop sequences too short/incomplete to place reliably, reporting them
    // separately rather than silently discarding them -- but applied to ENSURE_ALIGNED's
    // two branches independently, since they have structurally different non-gap
    // distributions (see ensure_aligned/main.nf): GAPFILTER (--min_nongap) for
    // already-aligned and MAFFT-aligned input, PROFILECOVER (--min_profile_cover) for hmmalign-
    // derived input, already masked down to the HMM's match-state columns.
    //
    def ch_gapfiltered
    def run_gapfilter = !skip_gapfilter
    if (run_gapfilter) {
        GAPFILTER(ch_aligned_native)
        ch_gapfiltered = GAPFILTER.out.taxonomy.join(GAPFILTER.out.alignment)
    } else {
        ch_gapfiltered = ch_aligned_native
    }

    def ch_covfiltered
    def run_profile_cover = !skip_profile_cover
    if (run_profile_cover) {
        PROFILECOVER(ch_aligned_from_hmm)
        ch_covfiltered = PROFILECOVER.out.taxonomy.join(PROFILECOVER.out.alignment)
    } else {
        ch_covfiltered = ch_aligned_from_hmm
    }

    // Exactly one of ENSURE_ALIGNED's two branches ever has content for a given run
    // (PREPAREINPUT classifies the whole input as aligned-or-not, never a mix), so
    // .mix() here just recombines whichever branch actually ran with the other's
    // always-empty channel.
    def ch_for_sativa = ch_gapfiltered.mix(ch_covfiltered)

    //
    // SUBWORKFLOW: SATIVA (optional, skip_sativa to disable)
    //
    // Skipping this leaves a taxonomy-resolution/alignment/prefilter QC run; the
    // cleaned alignment and taxonomy are published by whichever module made them last.
    //
    if (!raxmlng_model?.trim()) {
        error("--raxmlng_model must not be empty: name a RAxML-NG model, for example GTR+G4, or DNA to select one.")
    }
    def no_division_selection = ['AA', 'AUTO']
    if (run_divided_tree_search && ((!skip_sativa && raxmlng_model.toUpperCase() in no_division_selection) || (run_reference && (raxmlng_reference_model ?: raxmlng_model).toUpperCase() in no_division_selection))) {
        error("--run_divided_tree_search selects a model only for DNA: name a fixed model for AA or AUTO, for example --raxmlng_model GTR+G4 (and --raxmlng_reference_model for --run_reference).")
    }
    if (run_divided_tree_search && skip_sativa && !run_reference) {
        log.warn("--run_divided_tree_search has no effect with --skip_sativa unless --run_reference builds a tree.")
    }
    // sativa-epang stops on -merge-min-seqs without -merge-identical; conf/modules.config leaves it out instead.
    if (sativa_merge_min_seqs != null && !sativa_merge_identical) {
        log.warn("--sativa_merge_min_seqs has no effect without --sativa_merge_identical.")
    }
    def ch_sativa_mislabels
    def run_sativa = !skip_sativa
    if (run_sativa) {
        SWF_SATIVA(ch_for_sativa, taxcode, raxmlng_model, run_divided_tree_search, folds_per_job)
        ch_sativa_mislabels = SWF_SATIVA.out.mislabels
    } else {
        ch_sativa_mislabels = channel.empty()
    }

    //
    // MODULE: EXPORTREFERENCE (optional, --export_n_per_species to enable; --run_reference needs the one-per-species set)
    //
    // Exports only sequences whose representative reached the last step and was not
    // flagged there; raxtax-flagged representatives never reach it. With --run_reference
    // it also writes the one-per-species taxonomy and alignment for the reference tree.
    //
    def export_counts = export_n_per_species ? export_n_per_species.toString().tokenize(',').collect { n -> n.trim() == 'all' ? 'all' : n.trim() as int } : []
    if (run_reference && !export_counts.contains(1)) {
        export_counts += 1
    }
    if (export_species_rank && !export_counts) {
        log.warn("--export_species_rank has no effect without --export_n_per_species or --run_reference.")
    }
    // Species the marker cannot separate from a neighbour keep their flags in mislabels.tsv, but the export does not drop them.
    def ch_export_mislabels = ch_sativa_mislabels
    if (run_unseparable) {
        if (skip_sativa) {
            log.warn("--run_unseparable has no effect with --skip_sativa: there are no placement flags to judge.")
        }
        if (!export_counts) {
            log.warn("--run_unseparable only lists the pairs without --export_n_per_species or --run_reference: the export is where its verdicts apply.")
        }
        if (run_sativa) {
            if (!skip_raxtax && raxtax_filter_rank == 1) {
                log.warn("With --raxtax_filter_rank 1, raxtax can flag sequences of species that the marker cannot separate before the placement, and --run_unseparable does not keep those.")
            }
            // A lost match would otherwise end the run without an export and without an error.
            UNSEPARABLE(
                ch_sativa_mislabels
                    .join(ch_for_sativa.map { meta, tax, _aln -> [ meta, tax ] }, failOnMismatch: true)
                    .join(ch_selection, failOnMismatch: true)
            )
            ch_export_mislabels = UNSEPARABLE.out.flags
        }
    }
    if (export_counts) {
        EXPORTREFERENCE(
            ch_sequences_for_resolve
                .join(ch_taxonomy_checked)
                .join(ch_selection)
                .join(ch_for_sativa.map { meta, tax, aln -> [ meta, tax, run_reference ? aln : [] ] })
                .combine(run_sativa ? ch_export_mislabels.map { _meta, tsv -> [ tsv ] } : channel.value([[]])),
            export_counts,
            export_species_rank ?: ''
        )
        EXPORTREFERENCE.out.warnings.subscribe { _meta, warnings_file -> logText(warnings_file, true) }
    }

    //
    // SUBWORKFLOW: TAXONOMY2PHYLOGENY_REFERENCE (optional, --run_reference to enable)
    //
    // The reference tree holds the sequences of the one-per-species export, taken from the
    // alignment and built under the same taxonomy constraint as SATIVA's own tree.
    //
    if (run_reference) {
        TAXONOMY2PHYLOGENY_REFERENCE(
            EXPORTREFERENCE.out.reference.map { meta, tax, aln -> [ meta, tax, aln, raxmlng_reference_model ?: raxmlng_model ] },
            run_divided_tree_search
        )
    }

    //
    // Merge raxtax-flagged mislabels (skipped placement entirely) with SATIVAEPANG_MISREPORT's own
    // into one final report. Both share the same TSV schema (method column distinguishes
    // detection source), so collectFile with keepHeader can concatenate them directly --
    // no bridging process needed just to reshape/combine two files.
    //
    def ch_mislabels = ch_raxtax_mislabels
        .mix(ch_sativa_mislabels)
        .map { _meta, tsv -> tsv }
    ch_mislabels.collectFile(name: 'user-alignment.mislabels.tsv', storeDir: "${outdir}/mislabels", keepHeader: true, skip: 1)
    if (export_counts) {
        ch_mislabels.collectFile(name: 'user-alignment.mislabels.tsv', storeDir: "${outdir}/export", keepHeader: true, skip: 1)
    }

    //
    // MODULE: MultiQC
    //
    ch_multiqc_files = ch_multiqc_files.mix(ch_collated_versions)
    def ch_summary_params = paramsSummaryMap(workflow, parameters_schema: "nextflow_schema.json")
    def ch_workflow_summary = channel.value(paramsSummaryMultiqc(ch_summary_params))
    ch_multiqc_files = ch_multiqc_files.mix(ch_workflow_summary.collectFile(name: 'workflow_summary_mqc.yaml'))
    def ch_multiqc_custom_methods_description = multiqc_methods_description
        ? file(multiqc_methods_description, checkIfExists: true)
        : file("${projectDir}/assets/methods_description_template.yml", checkIfExists: true)
    def ch_methods_description = channel.value(methodsDescriptionText(ch_multiqc_custom_methods_description))
    ch_multiqc_files = ch_multiqc_files.mix(ch_methods_description.collectFile(name: 'methods_description_mqc.yaml', sort: true))
    MULTIQC(
        ch_multiqc_files.flatten().collect().map { files ->
            [
                [id: 'taxmarker'],
                files,
                multiqc_config
                    ? file(multiqc_config, checkIfExists: true)
                    : file("${projectDir}/assets/multiqc_config.yml", checkIfExists: true),
                multiqc_logo ? file(multiqc_logo, checkIfExists: true) : [],
                [],
                [],
            ]
        }
    )
    emit:multiqc_report = MULTIQC.out.report.map { _meta, report -> [report] }.toList() // channel: /path/to/multiqc_report.html
    versions       = ch_versions                 // channel: [ path(versions.yml) ]
}

// Show a step's report file in the log, as a warning or as information, unless it is empty.
def logText(report, warn) {
    def text = report.text.trim()
    if (text) {
        warn ? log.warn(text) : log.info(text)
    }
}

/*
~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~
    THE END
~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~
*/
