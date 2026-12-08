process COUNT_FASTQ {
    tag "$meta.id"

    input:
    tuple val(meta), path(reads)

    output:
    tuple val(meta), val(counts), emit: counts

    // native task: runs on the head node, cached on -resume
    exec:
    counts = [reads].flatten().collect { fastq -> fastq.countFastq() }
}
