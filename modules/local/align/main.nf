process ALIGN {
    label 'process_high'

    input:
    tuple val(meta), path(r1), path(r2)
    tuple path(ref), path(index_files)

    output:
    tuple val(meta), path("${meta.id}.sorted.bam"), path("${meta.id}.sorted.bam.bai"), emit: bam
    path "${meta.id}.flagstat.txt"

    script:
    def args = task.ext.args ?: ''
    """
    # Do not let a failed command in the alignment pipeline be hidden by a
    # successful downstream command.
    set -euo pipefail

    bwa-mem2 mem -t ${task.cpus} \\
      ${args} \\
      -R '@RG\\tID:${meta.id}\\tSM:${meta.id}\\tPL:ILLUMINA' \\
      ${ref} ${r1} ${r2} \\
      | samtools sort -n -@ 1 -O BAM - \\
      | samtools fixmate -m - - \\
      | samtools sort -@ 1 -o ${meta.id}.sorted.bam -

    samtools quickcheck -v ${meta.id}.sorted.bam
    samtools index ${meta.id}.sorted.bam
    samtools flagstat ${meta.id}.sorted.bam > ${meta.id}.flagstat.txt
    """
}
