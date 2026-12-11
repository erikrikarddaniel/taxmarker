process TAXONOMYBACKBONE_BUILD {
    tag "$meta.id"
    label 'process_single'

    conda "${moduleDir}/environment.yml"
    container "${ workflow.containerEngine in ['singularity', 'apptainer'] && !task.ext.singularity_pull_docker_container ?
        'https://depot.galaxyproject.org/singularity/python:3.12.12' :
        'quay.io/biocontainers/python:3.12.12' }"

    input:
    tuple val(meta), path(archive), val(url)
    val citation

    output:
    tuple val(meta), path("*.genera.tsv.gz"), path("*.info.tsv"), emit: backbone
    tuple val(meta), path("downloaded/*"),                        emit: archive, optional: true
    path "versions.yml",                                          emit: versions, topic: versions

    when:
    task.ext.when == null || task.ext.when

    script:
    def prefix = task.ext.prefix ?: "${meta.id}"
    // A URL is downloaded by the script, not staged by Nextflow: a failed staging stops the
    // pipeline whatever the errorStrategy, and --taxonomy_backbone auto must survive it.
    def source = url ?: "${archive}"
    """
    taxonomybackbonebuild.py "${source}" "${prefix}.genera.tsv.gz" "${prefix}.info.tsv" '${citation ?: ''}'

    cat <<-END_VERSIONS > versions.yml
    "${task.process}":
        python: \$(python3 --version | sed 's/Python //')
    END_VERSIONS
    """

    stub:
    def prefix = task.ext.prefix ?: "${meta.id}"
    """
    echo -e 'genus\\tkingdom\\tstatus\\taccepted_name\\tclassification\\tid' | gzip > ${prefix}.genera.tsv.gz
    touch ${prefix}.info.tsv
    cat <<-END_VERSIONS > versions.yml
    "${task.process}":
        python: \$(python3 --version | sed 's/Python //')
    END_VERSIONS
    """
}
