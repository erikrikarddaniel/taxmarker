process SATIVAEPANG_REFERENCE {
    tag "$meta.id"
    label 'process_medium'

    conda "${moduleDir}/environment.yml"
    container "${ workflow.containerEngine in ['singularity', 'apptainer'] && !task.ext.singularity_pull_docker_container ?
        'https://community-cr-prod.seqera.io/docker/registry/v2/blobs/sha256/d3/d3669a4028f96a262e4014ba20eb2c2ef150962795875fbdf50e00729a37f22a/data' :
        'community.wave.seqera.io/library/sativa-epang_findutils_procps-ng:cce65d878b92bfaf' }"

    input:
    tuple val(meta), path(alignment), path(taxonomy), val(taxcode)
    path(reftree)
    path(refmodel)

    output:
    tuple val(meta), path("*.refjson"), emit: refjson
    tuple val(meta), path("*.model")  , emit: model
    tuple val("${task.process}"), val('sativaepang'), eval("sativa-epang --version | cut -d' ' -f2"), topic: versions, emit: versions_sativaepang

    when:
    task.ext.when == null || task.ext.when

    script:
    def args = task.ext.args ?: ''
    def prefix = task.ext.prefix ?: "${meta.id}"
    def reftree_arg  = reftree  ? "-reftree ${reftree}"   : ''
    def refmodel_arg = refmodel ? "-refmodel ${refmodel}" : ''
    """
    sativa-epang \\
        -stage reference \\
        -s ${alignment} \\
        -t ${taxonomy} \\
        -x ${taxcode} \\
        ${reftree_arg} \\
        ${refmodel_arg} \\
        -n ${prefix} \\
        -o . \\
        -T ${task.cpus} \\
        ${args}
    """

    stub:
    def prefix = task.ext.prefix ?: "${meta.id}"
    """
    touch ${prefix}.refjson
    touch ${prefix}.model
    """
}
