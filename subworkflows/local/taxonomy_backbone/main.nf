//
// Check the lineages of the prepared taxonomy against a taxonomic backbone
// (nf-core/taxmarker#78), and correct the lineages the backbone places elsewhere.
//
// --taxonomy_backbone is a key of the catalogue (conf/taxonomy_backbones.config, as
// nf-core/ampliseq's conf/ref_databases.config), `auto` or `col` for its default entry, a
// name table, or a CoL archive. A release is downloaded and built at most once per
// cache directory: TAXONOMYBACKBONE_BUILD publishes its name table and info file into
// cache_dir, and the next run finds them there and runs neither the download nor the
// build. This is nf-core/funcscan's "use the database given, else download it, and
// publish what was downloaded" pattern, with the lookup done by the pipeline itself
// rather than by the user, and without the deprecated storeDir. The download is done
// inside the build task, as funcscan's AMP_DATABASE_DOWNLOAD does, so that a failure can
// be tolerated with --taxonomy_backbone auto.
//
include { TAXONOMYBACKBONE_BUILD } from '../../../modules/local/taxonomybackbone/build/main'
include { TAXONOMYBACKBONE_CHECK } from '../../../modules/local/taxonomybackbone/check/main'

workflow TAXONOMY_BACKBONE {

    take:
    ch_taxonomy        // channel: [ val(meta), path(taxonomy) ]
    backbone           // value:   auto, col, a catalogue key such as col=2026-12-04, a name table or a CoL archive
    catalogue          // value:   map of catalogue entries (id, file, title, version, citation)
    cache_dir          // value:   directory where built backbones are published and looked up
    unresolved_pattern // value:   placeholder names, as --unresolved_rank_pattern

    main:

    // What to build: a catalogue release, unless a previous run left it in cache_dir, or a
    // CoL archive given by path, always built, since its name need not change with its
    // content. A name table given by path is used as it is.
    def id        = null
    def source    = null
    def table     = null
    def key = backbone in ['auto', 'col'] ? 'col' : backbone
    if (catalogue.containsKey(key)) {
        id       = catalogue[key].id
        source   = catalogue[key].file
    } else if (key ==~ /^[a-z]+=.*/) {
        error("--taxonomy_backbone '${backbone}' is not in the catalogue. Known: auto, none, ${catalogue.keySet().join(', ')}, or the path of a name table or a CoL archive.")
    } else {
        source = file(backbone, checkIfExists: true)
        if (isNameTable(source)) {
            table = source
        } else {
            id = source.name.replaceAll(/(\.gz)?$/, '').replaceAll(/\.(zip|txtree|tsv|txt)$/, '')
        }
    }

    def ch_backbone // channel: [ path(table), path(info) ], or [ [], [] ] when none could be built
    def cached_table = id ? file("${cache_dir}/${id}.names.tsv.gz") : null
    def cached_info  = id ? file("${cache_dir}/${id}.info.tsv")      : null
    if (table) {
        ch_backbone = channel.value([ table, [] ])
    } else if (!(source instanceof Path) && isBuilt(cached_table, cached_info)) {
        log.info("Taxonomy backbone: reusing ${cached_table}, built by an earlier run; nothing is downloaded.")
        ch_backbone = channel.value([ cached_table, cached_info ])
    } else {
        // A URL is downloaded by the build itself, once: the archive is published next to
        // the name table, and used from there if only the table is missing. With auto, a
        // failed download or build leaves [ [], [] ] and the check is skipped with a
        // warning (TAXONOMYBACKBONE_BUILD's errorStrategy in conf/modules.config). The
        // build runs only when some genus can be checked at all: a taxonomy of
        // prokaryotes or of GTDB lineages needs no backbone and must not cost a download.
        // taxmarker passes one taxonomy: the build is named after the release, not the
        // taxonomy, so a second one would publish the same files again.
        def url = source instanceof Path ? null : source.toString()
        def cached_archive = url ? file("${cache_dir}/${url.tokenize('/')[-1]}") : null
        def build_input = url && !cached_archive.exists() ? [ [], url ] : [ url ? cached_archive : source, '' ]
        TAXONOMYBACKBONE_BUILD(
            ch_taxonomy
                .filter { _meta, taxonomy -> needsBackbone(taxonomy) }
                .map { _meta, _taxonomy -> [ [ id: id ] ] + build_input }
        )
        ch_backbone = TAXONOMYBACKBONE_BUILD.out.backbone
            .map { _meta, names, information -> [ names, information ] }
            .ifEmpty([ [], [] ])
    }

    TAXONOMYBACKBONE_CHECK(
        ch_taxonomy.combine(ch_backbone),
        unresolved_pattern ?: ''
    )

    emit:
    taxonomy  = TAXONOMYBACKBONE_CHECK.out.taxonomy  // channel: [ val(meta), path(taxonomy) ]
    decisions = TAXONOMYBACKBONE_CHECK.out.decisions // channel: [ val(meta), path(tsv) ]
    warnings  = TAXONOMYBACKBONE_CHECK.out.warnings  // channel: [ val(meta), path(txt) ]
    summary   = TAXONOMYBACKBONE_CHECK.out.summary   // channel: [ val(meta), path(txt) ]
}

// A name table (header `name<TAB>rank...`, plain or gzipped) is used as it is; any other
// file is taken as a CoL archive to build.
def isNameTable(given) {
    if (!(given.name ==~ /.*\.(tsv|txt)(\.gz)?$/)) {
        return false
    }
    return given.withInputStream { stream ->
        def input = given.name.endsWith('.gz') ? new java.util.zip.GZIPInputStream(stream) : stream
        def header = new BufferedReader(new InputStreamReader(input, 'UTF-8')).readLine() ?: ''
        header.startsWith('name\trank\t')
    }
}

// True when some lineage can be checked: the check skips a prokaryote's (GTDB's among
// them) and one whose ranks it cannot tell, so a taxonomy made only of them needs no
// backbone. A lineage is a prokaryote's when one of its ranks has a name of PROKARYOTES in
// bin/taxmarker_common.py; its ranks are told by their k__-style prefixes or, without any,
// by a trailing binomial, as the check does. Reading stops at the first other lineage.
def needsBackbone(taxonomy) {
    def prokaryotes = [ 'bacteria', 'archaea', 'prokaryota', 'bacillati', 'pseudomonadati', 'fusobacteriati', 'thermotogati',
                        'methanobacteriati', 'nanobdellati', 'promethearchaeati', 'thermoproteati' ]
    return taxonomy.withReader { reader ->
        reader.iterator().any { line ->
            def raw = (line.tokenize('\t')[1] ?: '').tokenize(';').collect { rank -> rank.trim() }
            def ranks = raw.collect { rank -> rank.replaceFirst(/^[A-Za-z]{1,3}__/, '') }
            def told = raw.any { rank -> rank ==~ /^[A-Za-z]{1,3}__.*/ } ||
                (ranks.size() >= 2 && ranks[-1].tokenize(' _')[0] == ranks[-2])
            told && !ranks.any { rank -> rank.toLowerCase() in prokaryotes }
        }
    }
}

// True when an earlier run left a name table and an info file that counts its name
// usages, of the current table version (TABLE_VERSION in bin/taxonomybackbonebuild.py; 1
// when the info file gives none): a stub run leaves an empty info file, and must not stand
// for a real build, and a table built by an older version of the build is built again.
def isBuilt(table, info) {
    if (!table.exists() || !info.exists()) {
        return false
    }
    def fields = info.readLines().collectEntries { line -> def f = line.tokenize('\t'); f.size() == 2 ? [ (f[0]): f[1] ] : [:] }
    return fields.usages?.isInteger() && fields.usages.toInteger() > 0 && (fields.table_version ?: '1') == '1'
}
