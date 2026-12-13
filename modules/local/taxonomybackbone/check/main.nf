process TAXONOMYBACKBONE_CHECK {
    tag "$meta.id"
    label 'process_single'

    conda "${moduleDir}/environment.yml"
    container "${ workflow.containerEngine in ['singularity', 'apptainer'] && !task.ext.singularity_pull_docker_container ?
        'https://community-cr-prod.seqera.io/docker/registry/v2/blobs/sha256/d2/d267812cd466d2e8c8fc64c6d2753567533c9afbd68143863ad2910d29d08341/data' :
        'community.wave.seqera.io/library/python_gnparser:67f178075163e11f' }"

    input:
    tuple val(meta), path(taxonomy), path(backbone), path(info)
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
        --unresolved-pattern '${unresolved_pattern ?: ''}' \\
        --output "${prefix}.backbone.tax" \\
        --genus-table "${prefix}.backbone_decisions.tsv" \\
        --warnings "${prefix}.backbone_warnings.txt" \\
        --summary "${prefix}.backbone_summary.txt" \\
        --jobs ${task.cpus} \\
        ${args}

    cat <<-END_VERSIONS > versions.yml
    "${task.process}":
        python: \$(python3 --version | sed 's/Python //')
        gnparser: \$(gnparser --version | sed -n 's/^version: *v//p')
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
        gnparser: \$(gnparser --version | sed -n 's/^version: *v//p')
    END_VERSIONS
    """
}
