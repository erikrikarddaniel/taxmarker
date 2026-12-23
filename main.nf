#!/usr/bin/env nextflow
/*
~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~
    nf-core/taxmarker
~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~
    Github : https://github.com/nf-core/taxmarker
    Website: https://nf-co.re/taxmarker
    Slack  : https://nfcore.slack.com/channels/taxmarker
----------------------------------------------------------------------------------------
*/

/*
~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~
    IMPORT FUNCTIONS / MODULES / SUBWORKFLOWS / WORKFLOWS
~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~
*/

include { TAXMARKER               } from './workflows/taxmarker'
include { PIPELINE_INITIALISATION } from './subworkflows/local/utils_nfcore_taxmarker_pipeline'
include { PIPELINE_COMPLETION     } from './subworkflows/local/utils_nfcore_taxmarker_pipeline'
/*
~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~
    PARAMETER TYPES
~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~
*/

// Types only: the defaults live in nextflow.config
params {
    skip_clustering: Boolean
    skip_raxtax: Boolean
    skip_gapfilter: Boolean
    skip_profile_cover: Boolean
    skip_sativa: Boolean
    run_reference: Boolean
    run_divided_tree_search: Boolean
    run_unseparable: Boolean
    tree_part_max_tips: Integer
    tree_part_min_tips: Integer
    tree_part_reps: Integer
    tree_part_outgroups: Integer
    raxmlng_fast: Boolean
    raxmlng_seed: Integer
    raxmlng_blopt: String?
    raxmlng_reference_model: String?
    version: Boolean
    plaintext_email: Boolean
    monochrome_logs: Boolean
    validate_params: Boolean
    help_full: Boolean
    show_hidden: Boolean
    unresolved_rank_pattern: String?
    min_weight: Float?
    cluster_identity: Float
    raxtax_filter_rank: Integer
    raxtax_min_confidence: Float
    raxtax_leave_out_rank: Integer
    min_nongap: Float
    min_profile_cover: Float
    min_profile_cover_rescue: Float
    folds_per_job: Integer?
    sativa_merge_identical: Boolean
    sativa_merge_min_seqs: Integer?
    unseparable_min_share: Float
    unseparable_min_placed: Integer
    export_species_rank: Integer?
    align_chunk_size: Integer
    taxonomy_backbone: String
    taxonomy_backbone_ranks: String
    taxonomy_backbone_cache: String?
    taxonomy_backbone_min_coverage: Float
    taxonomy_backbone_apply: Boolean
}

/*
~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~
    NAMED WORKFLOWS FOR PIPELINE
~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~
*/

//
// WORKFLOW: Run main analysis pipeline depending on type of input
//
workflow NFCORE_TAXMARKER {

    take:
    taxonomy  // channel: taxonomy file
    sequences // channel: sequences file, aligned or not

    main:

    //
    // WORKFLOW: Run pipeline
    //
    TAXMARKER (
        taxonomy,
        sequences,
        params.seqgrep,
        params.unresolved_rank_pattern,
        params.upstream,
        params.taxonomy_backbone,
        params.taxonomy_backbones,
        // The same default as TAXONOMYBACKBONE_BUILD's publishDir in conf/modules.config, where
        // the build is published for this lookup to find.
        params.taxonomy_backbone_cache ?: "${params.outdir}/taxonomybackbone",
        params.taxonomy_backbone_apply,
        params.gtdb_bac120_metadata,
        params.gtdb_ar53_metadata,
        params.skip_clustering,
        params.sequence_weights,
        params.min_weight,
        params.skip_raxtax,
        params.raxtax_filter_rank,
        params.raxtax_leave_out_rank,
        params.skip_gapfilter,
        params.skip_profile_cover,
        params.skip_sativa,
        params.taxcode,
        params.raxmlng_model,
        params.raxmlng_reference_model,
        params.folds_per_job,
        params.sativa_merge_identical,
        params.sativa_merge_min_seqs,
        params.run_unseparable,
        params.export_n_per_species,
        params.export_species_rank,
        params.run_reference,
        params.run_divided_tree_search,
        params.hmm,
        params.hmm_name,
        params.align_chunk_size,
        params.multiqc_config,
        params.multiqc_logo,
        params.multiqc_methods_description,
        params.outdir,
    )
    emit:
    multiqc_report = TAXMARKER.out.multiqc_report // channel: /path/to/multiqc_report.html
}
/*
~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~
    RUN MAIN WORKFLOW
~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~
*/

workflow {

    main:
    //
    // SUBWORKFLOW: Run initialisation tasks
    //
    PIPELINE_INITIALISATION (
        params.version,
        params.validate_params,
        params.monochrome_logs,
        args,
        params.outdir,
        params.taxonomy,
        params.sequences,
        params.help,
        params.help_full,
        params.show_hidden
    )

    //
    // WORKFLOW: Run main workflow
    //
    NFCORE_TAXMARKER (
        PIPELINE_INITIALISATION.out.taxonomy,
        PIPELINE_INITIALISATION.out.sequences
    )

    //
    // SUBWORKFLOW: Run completion tasks
    //
    PIPELINE_COMPLETION (
        params.email,
        params.email_on_fail,
        params.plaintext_email,
        params.outdir,
        params.monochrome_logs,
        NFCORE_TAXMARKER.out.multiqc_report
    )
}

/*
~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~
    THE END
~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~
*/
