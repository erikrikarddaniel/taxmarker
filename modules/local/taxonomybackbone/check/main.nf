process TAXONOMYBACKBONE_CHECK {
    tag "$meta.id"
    label 'process_single'

    conda "${moduleDir}/environment.yml"
    container "${ workflow.containerEngine in ['singularity', 'apptainer'] && !task.ext.singularity_pull_docker_container ?
        'https://depot.galaxyproject.org/singularity/python:3.12.12' :
        'quay.io/biocontainers/python:3.12.12' }"

    input:
    tuple val(meta), path(taxonomy), path(backbone), path(info)
    val upstream
    val unresolved_pattern

    output:
    tuple val(meta), path("*.backbone.tax"),           emit: taxonomy
    tuple val(meta), path("*.backbone_decisions.tsv"), emit: decisions
    tuple val(meta), path("*.backbone_warnings.txt"),  emit: warnings
    tuple val(meta), path("*.backbone_summary.txt"),   emit: summary
    path "versions.yml",                               emit: versions, topic: versions

    when:
    task.ext.when == null || task.ext.when

    script:
    def prefix = task.ext.prefix ?: "${meta.id}"
    def args   = task.ext.args   ?: ''
    // An absent optional path stages as an empty list (falsy): no backbone could be built.
    def backbone_in = backbone ? "${backbone}" : ''
    def info_in     = info     ? "${info}"     : ''
    """
    taxonomybackbonecheck.py \\
        --taxonomy "${taxonomy}" \\
        --backbone "${backbone_in}" \\
        --info "${info_in}" \\
        --upstream '${upstream ?: ''}' \\
        --unresolved-pattern '${unresolved_pattern ?: ''}' \\
        --output "${prefix}.backbone.tax" \\
        --genus-table "${prefix}.backbone_decisions.tsv" \\
        --warnings "${prefix}.backbone_warnings.txt" \\
        --summary "${prefix}.backbone_summary.txt" \\
        ${args}

    cat <<-END_VERSIONS > versions.yml
    "${task.process}":
        python: \$(python3 --version | sed 's/Python //')
    END_VERSIONS
    """

    stub:
    def prefix = task.ext.prefix ?: "${meta.id}"
    """
    cp "${taxonomy}" ${prefix}.backbone.tax
    touch ${prefix}.backbone_decisions.tsv ${prefix}.backbone_warnings.txt ${prefix}.backbone_summary.txt
    cat <<-END_VERSIONS > versions.yml
    "${task.process}":
        python: \$(python3 --version | sed 's/Python //')
    END_VERSIONS
    """
}
