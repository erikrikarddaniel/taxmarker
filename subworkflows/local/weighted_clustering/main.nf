/*
~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~
    WEIGHTED_CLUSTERING - reduce a large input sequence set before alignment/placement

    A generic per-sequence weight (sequence_id<TAB>weight,
    defaulting to 1 for every sequence if --sequence_weights isn't given -- the
    multiplicative identity, degrading gracefully to "pick the longest sequence per
    taxon") plus VSEARCH clustering by similarity.

    Workflow:
      1. Strip gap characters (caller doesn't guarantee unaligned input --
         ENSURE_ALIGNED, which detects aligned-vs-not, runs later), then
         apply the min_weight cutoff -- absolute exclusion, before
         clustering (saves clustering compute on sequences that would be
         dropped anyway). Cutoff is a no-op if --min_weight isn't set. (WEIGHTFILTER)
      2. Cluster by similarity, at --cluster_identity (default 1.0,
         pure dereplication -- lower it for more aggressive reduction). (VSEARCH_CLUSTER)
      3. Per (cluster, taxon) pair, pick the representative that
         maximises (length / max-length-in-cluster) x weight.          (CLUSTERSELECT)

    Downstream (raxtax, alignment, placement) sees representatives only -- that's the
    actual point of clustering early. Runs before RAXTAX_PREFILTER, so the raxtax
    prefilter gets the same input-size reduction for free.
~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~
*/

include { WEIGHTFILTER    } from '../../../modules/local/weightfilter/main'
include { VSEARCH_CLUSTER } from '../../../modules/nf-core/vsearch/cluster/main'
include { CLUSTERSELECT   } from '../../../modules/local/clusterselect/main'

workflow WEIGHTED_CLUSTERING {

    take:
    ch_input            // channel: [ val(meta), path(taxonomy), path(sequences) ]; taxonomy is seq_name<TAB>rank1;rank2;..., sequences unaligned FASTA, already normalised by the caller
    ch_sequence_weights // channel: single item, itself a 1-element list wrapping the weight-table
                         //          path (or [] if not supplied) -- see the .combine() below for why
    min_weight          // value:   absolute weight cutoff, or null/empty to skip it

    main:
    // WEIGHTFILTER always runs -- it's also where gap characters get stripped, which
    // every sequence needs before VSEARCH_CLUSTER regardless of whether a cutoff is
    // active. -Infinity keeps a real weight >= it always, making the cutoff itself a
    // true no-op when --min_weight isn't set.
    def effective_min_weight = (min_weight != null && min_weight.toString() != '') ? min_weight : Double.NEGATIVE_INFINITY
    // ch_sequence_weights' items are wrapped in an outer 1-element list: .combine()
    // would otherwise splice a bare [] payload's own elements in (zero of them),
    // desyncing this tuple's cardinality instead of giving it one empty-list slot
    // (same pitfall as PREPAREINPUT's optional taxonomy). combine() unwraps the
    // outer list back to the plain value (path or []).
    WEIGHTFILTER(
        ch_input
            .combine(ch_sequence_weights)
            .map { meta, tax, seq, weights -> [ meta, tax, seq, weights, effective_min_weight ] }
    )

    // Cluster on the ungapped copy (VSEARCH needs plain sequences); CLUSTERSELECT
    // reads the original (still gapped, if it was) sequences, so already-aligned
    // input still looks aligned to ENSURE_ALIGNED once representatives are picked.
    VSEARCH_CLUSTER(WEIGHTFILTER.out.ungapped_sequences)

    CLUSTERSELECT(
        WEIGHTFILTER.out.taxonomy
            .join(WEIGHTFILTER.out.sequences)
            .join(VSEARCH_CLUSTER.out.uc)
            .combine(ch_sequence_weights)
            .map { meta, tax, seq, uc, weights -> [ meta, tax, seq, uc, weights ] }
    )

    emit:
    representatives = CLUSTERSELECT.out.taxonomy.join(CLUSTERSELECT.out.sequences) // channel: [ val(meta), path(taxonomy), path(sequences) ], representatives only
    selection       = CLUSTERSELECT.out.selection                                  // channel: [ val(meta), path(selection) ], per-sequence cluster, weight and representative table
    excluded        = CLUSTERSELECT.out.excluded                                   // channel: [ val(meta), path(excluded) ], the sequences VSEARCH left out
    warnings        = CLUSTERSELECT.out.warnings                                   // channel: [ val(meta), path(txt) ], empty when there is nothing to warn about
}
