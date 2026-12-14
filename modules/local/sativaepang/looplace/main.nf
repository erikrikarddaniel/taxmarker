process SATIVAEPANG_LOOPLACE {
    tag "$meta.id"
    label 'process_high'

    conda "${moduleDir}/environment.yml"
    container "${ workflow.containerEngine in ['singularity', 'apptainer'] && !task.ext.singularity_pull_docker_container ?
        'https://community-cr-prod.seqera.io/docker/registry/v2/blobs/sha256/d3/d3669a4028f96a262e4014ba20eb2c2ef150962795875fbdf50e00729a37f22a/data' :
        'community.wave.seqera.io/library/sativa-epang_findutils_procps-ng:cce65d878b92bfaf' }"

    input:
    tuple val(meta), path(taskdir, stageAs: "input")

    output:
    tuple val(meta), path("*.l1o_tasks"), emit: taskdir
    tuple val("${task.process}"), val('sativaepang'), eval("sativa-epang --version | cut -d' ' -f2"), topic: versions, emit: versions_sativaepang

    when:
    task.ext.when == null || task.ext.when

    script:
    def args = task.ext.args ?: ''
    def prefix = task.ext.prefix ?: "${meta.id}"
    // loo-place writes into every fold, so work in a private dir.
    // Fold inputs are symlinked (near-full alignments) and the links removed afterwards: a link into lootasks' work dir dangles when a container mounts only part of work/.
    """
    mkdir "${prefix}.l1o_tasks"
    cp "\$(readlink -f input/manifest.json)" "${prefix}.l1o_tasks/manifest.json"
    for fold in input/fold_*; do
        d="${prefix}.l1o_tasks/\$(basename "\$fold")"
        mkdir "\$d"
        ln -s "\$(readlink -f "\$fold")"/* "\$d/"
    done

    sativa-epang \\
        -stage loo-place \\
        -taskdir "${prefix}.l1o_tasks" \\
        -T ${task.cpus} \\
        ${args}

    find "${prefix}.l1o_tasks" -type l -exec rm -f {} +
    """

    stub:
    def prefix = task.ext.prefix ?: "${meta.id}"
    """
    mkdir "${prefix}.l1o_tasks"
    cp "\$(readlink -f input/manifest.json)" "${prefix}.l1o_tasks/manifest.json"
    for fold in input/fold_*; do
        d="${prefix}.l1o_tasks/\$(basename "\$fold")"
        mkdir "\$d"
        touch "\$d/epa_result.jplace"
    done
    """
}
