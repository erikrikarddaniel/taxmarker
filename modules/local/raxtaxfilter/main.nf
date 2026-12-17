process RAXTAXFILTER {
    tag "$meta.id"
    label 'process_low'

    conda "${moduleDir}/environment.yml"
    container "${ workflow.containerEngine in ['singularity', 'apptainer'] && !task.ext.singularity_pull_docker_container ?
        'https://depot.galaxyproject.org/singularity/biopython:1.84' :
        'quay.io/biocontainers/biopython:1.84' }"

    input:
    tuple val(meta), path(raxtax_out), path(taxonomy), path(alignment), path(second_pass_out, stageAs: 'second?/*'), path(folds)
    val leave_out_rank

    output:
    tuple val(meta), path("*.filtered.tax"),   emit: taxonomy
    tuple val(meta), path("*.filtered.fasta"), emit: alignment
    tuple val(meta), path("*.mislabels.tsv"),  emit: mislabels
    tuple val(meta), path("*.warnings.txt"),   emit: warnings
    path "versions.yml",                       emit: versions, topic: versions

    when:
    task.ext.when == null || task.ext.when

    script:
    def prefix = task.ext.prefix ?: "${meta.id}"
    def args   = task.ext.args   ?: ''
    def second = folds ? "--folds ${folds} --leave-out-rank ${leave_out_rank} --second-pass-out ${second_pass_out ? 'second*/raxtax.out' : ''}" : ''
    """
    raxtaxfilter.py "${raxtax_out}" "${taxonomy}" "${alignment}" \\
        "${prefix}.filtered.tax" "${prefix}.filtered.fasta" "${prefix}.mislabels.tsv" "${prefix}.warnings.txt" \\
        ${args} ${second}

    cat <<-END_VERSIONS > versions.yml
    "${task.process}":
        python: \$(python3 --version | sed 's/Python //')
    END_VERSIONS
    """

    stub:
    def prefix = task.ext.prefix ?: "${meta.id}"
    """
    touch ${prefix}.filtered.tax ${prefix}.filtered.fasta ${prefix}.mislabels.tsv ${prefix}.warnings.txt
    cat <<-END_VERSIONS > versions.yml
    "${task.process}":
        python: \$(python3 --version | sed 's/Python //')
    END_VERSIONS
    """
}
