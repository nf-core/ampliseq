process COUNT_FASTQ {
    tag "$meta.id"
    label 'process_single'

    conda "${moduleDir}/environment.yml"
    container "${ workflow.containerEngine in ['singularity', 'apptainer'] && !task.ext.singularity_pull_docker_container ?
        'https://depot.galaxyproject.org/singularity/seqtk:1.4--he4a0461_1' :
        'quay.io/biocontainers/seqtk:1.4--he4a0461_1' }"

    input:
    tuple val(meta), path(reads)

    output:
    tuple val(meta), stdout, emit: counts

    script:
    """
    for fastq in $reads; do
        seqtk size \$fastq | cut -f1
    done
    """

    stub:
    """
    for fastq in $reads; do
        echo 0
    done
    """
}
