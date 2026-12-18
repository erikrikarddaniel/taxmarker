/*
~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~
    SATIVA - Semi-Automatic Taxonomy Improvement and Validation Algorithm
    Algorithm originally from https://github.com/amkozlov/sativa. Builds a
    taxonomy-constrained ML reference tree with RAxML-NG, then delegates
    leave-one-out placement/scoring to Auguste Gardette's sativa-epang fork
    (https://github.com/Aaramis/sativa-epang), which places every held-out
    sequence via EPA-ng.

    Workflow:
      1. Build a taxonomy-constrained ML reference tree     (taxonomy2phylogeny)
      2. Build a sativa-epang reference from that tree      (sativaepang/reference)
      3. Deal the reference into leave-one-out folds        (sativaepang/lootasks)
      4. Place every fold via EPA-ng                        (sativaepang/looplace)
      5. Merge the placement jobs, score, report mismatches (sativaepang/looscore)
      6. Translate the .mis report into this pipeline's own
         mislabels.tsv/summary.txt schema                   (sativaepang/misreport)
~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~
*/

include { TAXONOMY2PHYLOGENY      } from '../taxonomy2phylogeny/main'
include { SATIVAEPANG_REFERENCE   } from '../../../modules/local/sativaepang/reference/main'
include { SATIVAEPANG_LOOTASKS    } from '../../../modules/local/sativaepang/lootasks/main'
include { SATIVAEPANG_LOOPLACE    } from '../../../modules/local/sativaepang/looplace/main'
include { SATIVAEPANG_LOOSCORE    } from '../../../modules/local/sativaepang/looscore/main'
include { SATIVAEPANG_MISREPORT   } from '../../../modules/local/sativaepang/misreport/main'

// ─── Subworkflow ──────────────────────────────────────────────────────────────

workflow SATIVA {

    take:
    ch_input      // channel: [ val(meta), path(taxonomy.tsv), path(alignment) ]
                  //   taxonomy: tab-separated, seq_name <TAB> Kingdom;Phylum;Class;...
                  //   The taxonomic code (BAC/BOT/ZOO/VIR) is the first token.
                  //   PREPAREINPUT (workflows/taxmarker.nf) has already verified
                  //   this names the same sequences as the alignment and rewritten any
                  //   problematic characters (e.g. parens) by the time it gets here.
                  //   alignment: aligned, labeled sequences in FASTA format -- normalised to
                  //   FASTA and, if it arrived unaligned, aligned via hmmalign or MAFFT, both
                  //   by the caller (workflows/taxmarker.nf; see PREPAREINPUT and
                  //   ENSURE_ALIGNED there) before this subworkflow ever sees it.

    taxcode       // value:   sativa-epang taxonomic code: bac/bot/zoo/vir

    raxmlng_model // value:   RAxML-NG model for the reference tree; DNA runs model selection

    divided_tree_search // value: search the reference tree in parts and graft them (a model of DNA is selected on the top part)

    folds_per_job // value:   folds each leave-one-out placement job places, or null for all in one

    main:
    // ── Phase 1: Reference tree construction ───────────────────────────────────
    //
    // Build a multifurcating guide tree from taxonomy strings, then run RAxML-NG
    // with that tree as a topology constraint, under raxmlng_model; "DNA" runs
    // RAxML-NG's own automatic model testing (MOOSE) first.

    TAXONOMY2PHYLOGENY(
        ch_input.map { meta, taxonomy, alignment -> [ meta, taxonomy, alignment, raxmlng_model ] },
        divided_tree_search
    )

    // ── Phase 2: sativa-epang reference + leave-one-out scatter ────────────────
    //
    // Hand the RAxML-NG tree+model to sativa-epang via -reftree/-refmodel, skipping
    // its own constrained RAxML search entirely. Joined by meta.id (not paired
    // positionally), since -reftree/-refmodel carry no meta of their own.
    def ch_reference_input = ch_input
        .map { meta, taxonomy, alignment -> [ meta, alignment, taxonomy, taxcode ] }
        .join(TAXONOMY2PHYLOGENY.out.tree)
        .join(TAXONOMY2PHYLOGENY.out.model)
        // The memory of the sativa-epang steps follows from the reference; conf/modules.config requests it.
        .map { meta, alignment, taxonomy, taxcode_item, reftree, refmodel ->
            [ meta + [ epang_memory: epangMemory(alignment, refmodel) ], alignment, taxonomy, taxcode_item, reftree, refmodel ]
        }
    // ch_reference_input: [ meta, alignment, taxonomy, taxcode, reftree, refmodel ]

    SATIVAEPANG_REFERENCE(
        ch_reference_input.map { meta, alignment, taxonomy, taxcode_item, _reftree, _refmodel -> [ meta, alignment, taxonomy, taxcode_item ] },
        ch_reference_input.map { meta, _alignment, _taxonomy, _taxcode, reftree, _refmodel -> reftree },
        ch_reference_input.map { meta, _alignment, _taxonomy, _taxcode, _reftree, refmodel -> refmodel }
    )

    // The model travels with the refjson: without it the placement falls back to GTR+G.
    def ch_reference = SATIVAEPANG_REFERENCE.out.refjson.join(SATIVAEPANG_REFERENCE.out.model)
    // ch_reference: [ meta, refjson, model ]

    SATIVAEPANG_LOOTASKS(ch_reference)

    // One job per folds_per_job folds, sliced from the fold count lootasks actually
    // wrote into its manifest: deriving the job count from the work means no job is
    // ever handed an empty range. shard and nshards reach the tool as -folds via
    // conf/modules.config, since modules may not read custom meta keys.
    def per_job = (folds_per_job as Integer) ?: 0

    SATIVAEPANG_LOOPLACE(
        SATIVAEPANG_LOOTASKS.out.taskdir
            .flatMap { meta, taskdir ->
                // 0 when the manifest is unreadable, which is what a stub run writes:
                // that falls through to one job below, same as not asking for a split.
                def manifest = taskdir.resolve('manifest.json')
                def n_folds = (manifest.exists() && manifest.size() > 0
                    ? new groovy.json.JsonSlurper().parseText(manifest.text).n_folds ?: 0
                    : 0) as Integer
                def n_shards = per_job > 0 && n_folds > per_job
                    ? (n_folds + per_job - 1).intdiv(per_job)
                    : 1
                // shard is only read at more than one job, so it stays empty below that.
                (0..<n_shards).collect { i ->
                    def shard = n_shards > 1 ? "${i * per_job}-${Math.min((i + 1) * per_job, n_folds) - 1}" : ''
                    [ meta + [ shard: shard, nshards: n_shards ], taskdir ]
                }
            }
    )

    // ── Phase 3: Score and report ───────────────────────────────────────────────
    //
    // groupKey releases each group as soon as its own shards arrive; looscore merges them.
    // refjson and the placed shards come from opposite ends of the chain, with no
    // other guaranteed correlation -- join explicitly rather than relying on
    // emission order.
    def ch_placed = SATIVAEPANG_LOOPLACE.out.taskdir
        .map { meta, taskdir -> [ groupKey(meta - meta.subMap('shard', 'nshards'), meta.nshards), taskdir ] }
        .groupTuple()
        .map { key, taskdirs -> [ key.target, taskdirs ] }

    SATIVAEPANG_LOOSCORE(
        ch_reference.join(ch_placed)
    )

    // Only the manifest is read, and loo-place leaves it as lootasks wrote it. The taxonomy gives the declared
    // lineages, which the .mis replaces with the merged taxon under -merge-identical.
    SATIVAEPANG_MISREPORT(
        SATIVAEPANG_LOOSCORE.out.mis
            .join(SATIVAEPANG_LOOTASKS.out.taskdir)
            .join(ch_reference_input.map { meta, _alignment, taxonomy, _taxcode, _reftree, _refmodel -> [ meta, taxonomy ] })
    )

    emit:
    // epang_memory is only for this subworkflow's own steps: the outputs carry the input meta.
    mislabels = SATIVAEPANG_MISREPORT.out.mislabels.map { meta, tsv -> [ meta - meta.subMap('epang_memory'), tsv ] } // [ meta, tsv ]  putative mislabels, ranked
    summary   = SATIVAEPANG_MISREPORT.out.summary.map   { meta, txt -> [ meta - meta.subMap('epang_memory'), txt ] } // [ meta, txt ]  run statistics
}

// ─── Memory ───────────────────────────────────────────────────────────────────

// Peak memory of one EPA-ng run on this reference, which sizes the sativa-epang steps.
// EPA-ng 0.3.8 allocates, for each of the 2n - 3 branches of the tree:
//   54 B per alignment column and rate category: the likelihood vectors and their scalers,
//                                                five times as much for the 20 states of a protein model
//   128 B per alignment column:                  the preplacement lookup table
//   48 B per query in a chunk:                   preplacement buffers, for chunks of 1000 queries
// This is within 3% of the peaks measured from 16,000 to 100,000 GTDB 16S sequences, and
// independent of the number of queries and threads (nf-core/taxmarker#137). The 25% on top
// leaves room for sativa-epang itself.
def epangMemory(alignment, model) {
    def branches   = Math.max(2 * alignment.countFasta() - 3, 1)
    def columns    = alignment.splitFasta(record: [seqString: true], limit: 1)[0].seqString.length()
    // +G4 or +R10, as RAxML-NG writes them; +G alone has 4 categories.
    def rates      = model.text =~ /\+([GR])(\d*)/
    def categories = rates.find() ? (rates.group(2) ? rates.group(2) as Integer : 4) : 1
    // 4 states for the DNA models, 20 for the protein ones.
    def states     = (model.text =~ /^(JC|K80|F81|HKY|TN93|K81|TPM|TIM|TVM|SYM|GTR)/).find() ? 4 : 20
    def bytes      = branches * (54L * columns * categories * states.intdiv(4) + 128L * columns + 48L * 1000) * 1.25
    return new nextflow.util.MemoryUnit(bytes as long)
}
