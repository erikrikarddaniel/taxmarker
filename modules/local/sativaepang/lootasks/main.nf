process SATIVAEPANG_LOOTASKS {
    tag "$meta.id"
    label 'process_medium'

    conda "${moduleDir}/environment.yml"
    container "${ workflow.containerEngine in ['singularity', 'apptainer'] && !task.ext.singularity_pull_docker_container ?
        'https://community-cr-prod.seqera.io/docker/registry/v2/blobs/sha256/d3/d3669a4028f96a262e4014ba20eb2c2ef150962795875fbdf50e00729a37f22a/data' :
        'community.wave.seqera.io/library/sativa-epang_findutils_procps-ng:cce65d878b92bfaf' }"

    input:
    tuple val(meta), path(refjson), path(model)

    output:
    tuple val(meta), path("*.l1o_tasks"), emit: taskdir
    tuple val("${task.process}"), val('sativaepang'), eval("sativa-epang --version | cut -d' ' -f2"), topic: versions, emit: versions_sativaepang

    when:
    task.ext.when == null || task.ext.when

    script:
    def args = task.ext.args ?: ''
    def prefix = task.ext.prefix ?: "${meta.id}"
    """
    # sativa-epang reads <refjson name>.model from the work directory; without it EPA-ng places under GTR+G.

    sativa-epang \\
        -stage loo-tasks \\
        -r ${refjson} \\
        -n ${prefix} \\
        -o . \\
        ${args}
    """

    stub:
    def prefix = task.ext.prefix ?: "${meta.id}"
    """
    mkdir -p ${prefix}.l1o_tasks/fold_000
    touch ${prefix}.l1o_tasks/manifest.json
    touch ${prefix}.l1o_tasks/model
    touch ${prefix}.l1o_tasks/fold_000/ref.nwk
    touch ${prefix}.l1o_tasks/fold_000/ref.fasta
    touch ${prefix}.l1o_tasks/fold_000/query.fasta
    touch ${prefix}.l1o_tasks/fold_000/model
    """
}
