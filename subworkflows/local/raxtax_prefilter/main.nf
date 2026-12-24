/*
~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~
    RAXTAX_PREFILTER - optional fast prefilter ahead of alignment and the expensive
    EPA-ng-based SATIVA subworkflow, using raxtax (https://github.com/noahares/raxtax)
    to self-classify the reference set and catch severely mislabeled sequences early.

    Runs on unaligned sequences: raxtax classifies plain sequences and never needs an
    alignment, so running this before ENSURE_ALIGNED lets flagged sequences skip
    alignment entirely, not just placement.

    Workflow:
      1. Rewrite headers to raxtax's format (also strips any
         gap characters, a no-op on unaligned input)         (RAXTAXFORMAT)
      2. Self-classify (database == query)                   (RAXTAX)
      3. Keep the best hit per query, flag disagreements
         at params.raxtax_filter_rank                         (RAXTAXFILTER)

    With leave_out_rank above 0, a second pass follows step 2: the sequences sharing a taxon at that rank
    (counted from the deepest rank of the taxonomy, 2 is the genus) are dealt into folds (RAXTAXFOLDS), each fold
    is classified against a database of the other folds without the sequences the first pass doubts (RAXTAX_LEAVEOUT),
    and step 3 flags a sequence the second pass finds elsewhere at any rank above the left-out one. A taxon
    cannot support itself in the first pass, and a wrong label shared by a whole taxon is found in the second.

    Sequences must already be normalised to FASTA by the caller (workflows/taxmarker.nf).

    Sequences RAXTAXFILTER flags never reach alignment or EPA-ng placement: they're
    reported directly in the final mislabels output (see workflows/taxmarker.nf), tagged
    method=raxtax (raxtax_leaveout for the second pass) to distinguish them from SATIVAEPANG_MISREPORT's (method=sativa) rows.
~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~
*/

include { RAXTAXFORMAT  } from '../../../modules/local/raxtaxformat/main'
include { RAXTAX        } from '../../../modules/local/raxtax/main'
include { RAXTAX as RAXTAX_LEAVEOUT } from '../../../modules/local/raxtax/main'
include { RAXTAXFOLDS   } from '../../../modules/local/raxtaxfolds/main'
include { RAXTAXFILTER  } from '../../../modules/local/raxtaxfilter/main'

workflow RAXTAX_PREFILTER {

    take:
    ch_input       // channel: [ val(meta), path(taxonomy), path(sequences) ]; taxonomy is seq_name<TAB>rank1;rank2;..., sequences unaligned FASTA, already normalised by the caller
    leave_out_rank // value:   rank, counted from the deepest rank of the taxonomy, whose taxa a second pass leaves out; 0 for the first pass alone

    main:
    // Rewrite headers to raxtax's `>id;tax=<lineage>;` form.
    RAXTAXFORMAT(ch_input.map { meta, tax, seq -> [ meta, seq, tax ] })
    def ch_raxtax_fasta = RAXTAXFORMAT.out.fasta

    // Self-classification: database and query are the same file. --skip-exact-matches
    // (set via conf/modules.config) drops each query's own trivial self-hit, so the
    // classification reflects genuine similarity to the *other* reference sequences.
    RAXTAX(ch_raxtax_fasta.map { meta, fasta -> [ meta, fasta, fasta ] })

    def ch_second_pass = channel.empty()
    def ch_folds_table = channel.empty()
    def ch_folds_warnings = channel.empty()
    if (leave_out_rank > 0) {
        RAXTAXFOLDS(RAXTAX.out.out.join(ch_input).join(ch_raxtax_fasta).map { meta, raxtax_out, tax, _seq, fasta -> [ meta, raxtax_out, tax, fasta ] }, leave_out_rank)

        // One task per fold, each with its own database: query and database travel together under the
        // fold's own meta, and the results are grouped on the sample again by the number of folds.
        RAXTAX_LEAVEOUT(RAXTAXFOLDS.out.folds.flatMap { meta, queries, databases ->
            def query_files = [ queries ].flatten()
            query_files.collect { query ->
                def fold = (query.name =~ /\.fold(\d+)\.query\.fasta$/)[0][1]
                [ meta + [ fold: fold as int, folds: query_files.size() ], query, [ databases ].flatten().find { db -> db.name.endsWith(".fold${fold}.database.fasta") } ]
            }
        })
        ch_second_pass = RAXTAX_LEAVEOUT.out.out
            .map { meta, raxtax_out -> [ groupKey(meta.findAll { key, _value -> !(key in [ 'fold', 'folds' ]) }, meta.folds), raxtax_out ] }
            .groupTuple()
            // A groupKey left in the meta makes later joins lose the sample.
            .map { key, raxtax_outs -> [ key.target, raxtax_outs ] }
        ch_folds_table = RAXTAXFOLDS.out.table
        ch_folds_warnings = RAXTAXFOLDS.out.warnings
    }

    // A sample without a second pass (the option is off, or no fold had a database) has empty extras.
    RAXTAXFILTER(
        RAXTAX.out.out.join(ch_input)
            .join(ch_second_pass, remainder: true)
            .join(ch_folds_table, remainder: true)
            .map { meta, raxtax_out, tax, seq, second_pass_out, folds -> [ meta, raxtax_out, tax, seq, second_pass_out ?: [], folds ?: [] ] },
        leave_out_rank
    )

    emit:
    kept      = RAXTAXFILTER.out.taxonomy.join(RAXTAXFILTER.out.alignment) // channel: [ val(meta), path(taxonomy), path(sequences) ], sequences NOT flagged by raxtax
    mislabels = RAXTAXFILTER.out.mislabels                                 // channel: [ val(meta), path(tsv) ], raxtax-flagged sequences, method=raxtax or raxtax_leaveout
    warnings  = ch_folds_warnings.mix(RAXTAXFILTER.out.warnings)           // channel: [ val(meta), path(txt) ], one file per step that ran, empty when there is nothing to warn about
}
