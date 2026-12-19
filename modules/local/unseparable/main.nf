process UNSEPARABLE {
    tag "$meta.id"
    label 'process_single'

    conda "${moduleDir}/environment.yml"
    container "${ workflow.containerEngine in ['singularity', 'apptainer'] && !task.ext.singularity_pull_docker_container ?
        'https://depot.galaxyproject.org/singularity/biopython:1.84' :
        'quay.io/biocontainers/biopython:1.84' }"

    input:
    tuple val(meta), path(mislabels), path(taxonomy), path(selection)

    output:
    tuple val(meta), path("*.pairs.tsv"),   emit: pairs
    tuple val(meta), path("*.flags.tsv"),   emit: flags
    tuple val("${task.process}"), val('python'), eval("python3 --version | sed 's/Python //'"), topic: versions, emit: versions_python

    when:
    task.ext.when == null || task.ext.when

    script:
    def args   = task.ext.args   ?: ''
    def selection_arg = selection ? "--selection ${selection}" : ''
    def prefix = task.ext.prefix ?: "${meta.id}"
    """
    unseparable.py "${mislabels}" "${taxonomy}" "${prefix}.pairs.tsv" "${prefix}.flags.tsv" ${selection_arg} ${args}
    """

    stub:
    def prefix = task.ext.prefix ?: "${meta.id}"
    """
    touch ${prefix}.pairs.tsv ${prefix}.flags.tsv
    """
}
