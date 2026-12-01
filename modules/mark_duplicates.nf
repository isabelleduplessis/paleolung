process MARK_DUPLICATES {
    tag "$meta.sample"
    label 'demand_6'
    container 'community.wave.seqera.io/library/picard_samtools:d4cc55472e9db565'

    input:
    tuple val(meta), path(sorted_bam)

    output:
    tuple val(meta), path("${meta.sample}.dedup.bam"), path("${meta.sample}.dedup.bam.bai"), emit: dedup_bam
    tuple val(meta), path("${meta.sample}.metrics.txt"),                                      emit: dedup_metrics

    // still want to make a better way of making sure there is enough memory

    script:
    """
    mkdir -p picard_tmp
    export JAVA_TOOL_OPTIONS="-Djava.io.tmpdir=\$PWD/picard_tmp"
    picard -Xmx${(task.memory.toGiga() - 2)}g MarkDuplicates \
        -I ${sorted_bam} \
        -O ${meta.sample}.dedup.bam \
        -REMOVE_DUPLICATES true \
        -M ${meta.sample}.metrics.txt --TMP_DIR picard_tmp

    samtools index ${meta.sample}.dedup.bam
    """
}
