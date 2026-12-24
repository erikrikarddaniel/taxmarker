process CLUSTERSELECT {
    tag "$meta.id"
    label 'process_low'

    conda "${moduleDir}/environment.yml"
    container "${ workflow.containerEngine in ['singularity', 'apptainer'] && !task.ext.singularity_pull_docker_container ?
        'https://depot.galaxyproject.org/singularity/biopython:1.84' :
        'quay.io/biocontainers/biopython:1.84' }"

    input:
    tuple val(meta), path(taxonomy), path(sequences), path(uc), path(weights)

    output:
    tuple val(meta), path("*.representatives.tax"),   emit: taxonomy
    tuple val(meta), path("*.representatives.fasta"), emit: sequences
    tuple val(meta), path("*.selection.tsv"),         emit: selection
    tuple val(meta), path("*.excluded.tsv"),          emit: excluded
    tuple val(meta), path("*.warnings.txt"),          emit: warnings
    path "versions.yml",                              emit: versions, topic: versions

    when:
    task.ext.when == null || task.ext.when

    script:
    def prefix = task.ext.prefix ?: "${meta.id}"
    // An absent optional path stages as an empty list, which is falsy.
    def weights_in = weights ? "${weights}" : ''
    """
    clusterselect.py "${taxonomy}" "${sequences}" "${uc}" "${weights_in}" \\
        "${prefix}.representatives.tax" "${prefix}.representatives.fasta" "${prefix}.selection.tsv" \\
        "${prefix}.excluded.tsv" "${prefix}.warnings.txt"

    cat <<-END_VERSIONS > versions.yml
    "${task.process}":
        python: \$(python3 --version | sed 's/Python //')
    END_VERSIONS
    """

    stub:
    def prefix = task.ext.prefix ?: "${meta.id}"
    """
    touch ${prefix}.representatives.tax ${prefix}.representatives.fasta ${prefix}.selection.tsv ${prefix}.excluded.tsv ${prefix}.warnings.txt
    cat <<-END_VERSIONS > versions.yml
    "${task.process}":
        python: \$(python3 --version | sed 's/Python //')
    END_VERSIONS
    """
}
