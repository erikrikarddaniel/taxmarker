process RAXTAXFOLDS {
    tag "$meta.id"
    label 'process_low'

    conda "${moduleDir}/environment.yml"
    container "${ workflow.containerEngine in ['singularity', 'apptainer'] && !task.ext.singularity_pull_docker_container ?
        'https://depot.galaxyproject.org/singularity/biopython:1.84' :
        'quay.io/biocontainers/biopython:1.84' }"

    input:
    tuple val(meta), path(raxtax_out), path(taxonomy), path(raxtax_fasta)
    val leave_out_rank

    output:
    tuple val(meta), path("*.folds.tsv"),                                                                emit: table
    tuple val(meta), path("*.warnings.txt"),                                                             emit: warnings
    tuple val(meta), path("*.query.fasta", arity: '0..*'), path("*.database.fasta", arity: '0..*'),     emit: folds
    path "versions.yml",                                                                                 emit: versions, topic: versions

    when:
    task.ext.when == null || task.ext.when

    script:
    def prefix = task.ext.prefix ?: "${meta.id}"
    def args   = task.ext.args   ?: ''
    """
    raxtaxfolds.py "${raxtax_out}" "${taxonomy}" "${raxtax_fasta}" "${prefix}" --leave-out-rank ${leave_out_rank} ${args}

    cat <<-END_VERSIONS > versions.yml
    "${task.process}":
        python: \$(python3 --version | sed 's/Python //')
    END_VERSIONS
    """

    stub:
    def prefix = task.ext.prefix ?: "${meta.id}"
    """
    touch ${prefix}.folds.tsv ${prefix}.warnings.txt ${prefix}.fold1.query.fasta ${prefix}.fold1.database.fasta

    cat <<-END_VERSIONS > versions.yml
    "${task.process}":
        python: \$(python3 --version | sed 's/Python //')
    END_VERSIONS
    """
}
