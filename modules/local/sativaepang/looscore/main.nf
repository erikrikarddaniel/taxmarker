process SATIVAEPANG_LOOSCORE {
    tag "$meta.id"
    label 'process_medium'

    conda "${moduleDir}/environment.yml"
    container "${ workflow.containerEngine in ['singularity', 'apptainer'] && !task.ext.singularity_pull_docker_container ?
        'https://community-cr-prod.seqera.io/docker/registry/v2/blobs/sha256/d3/d3669a4028f96a262e4014ba20eb2c2ef150962795875fbdf50e00729a37f22a/data' :
        'community.wave.seqera.io/library/sativa-epang_findutils_procps-ng:cce65d878b92bfaf' }"

    input:
    tuple val(meta), path(refjson), path(model), path(taskdirs, stageAs: "shard?/*")

    output:
    tuple val(meta), path("*.mis"), emit: mis
    tuple val("${task.process}"), val('sativaepang'), eval("sativa-epang --version | cut -d' ' -f2"), topic: versions, emit: versions_sativaepang

    when:
    task.ext.when == null || task.ext.when

    script:
    def args = task.ext.args ?: ''
    def prefix = task.ext.prefix ?: "${meta.id}"
    // Each job placed its own folds, but has a directory for every fold, so the union of the shards gives one jplace per fold.
    // loo-score reads only the manifest, the model and each fold's placements, so only those are gathered, not the folds'
    // alignment copies. They are copied rather than linked, so that no link points outside what a container mounts.
    """
    mkdir input
    cp -L shard1/*/manifest.json input/
    for f in shard1/*/model; do
        if [ -e "\$f" ]; then cp -L "\$f" input/; fi
    done
    for fold in shard*/*/fold_*; do
        d="input/\$(basename "\$fold")"
        mkdir -p "\$d"
        if [ -e "\$fold/epa_result.jplace" ]; then cp -L "\$fold/epa_result.jplace" "\$d/"; fi
    done

    # sativa-epang reads <refjson name>.model from the work directory; loo-place does not pass the copy in the task directory on.

    sativa-epang \\
        -stage loo-score \\
        -r ${refjson} \\
        -n ${prefix} \\
        -o . \\
        -taskdir input \\
        ${args}
    """

    stub:
    def prefix = task.ext.prefix ?: "${meta.id}"
    """
    touch ${prefix}.mis
    """
}
