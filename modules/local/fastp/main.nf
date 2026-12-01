process FASTP {
    label 'process_high'
    publishDir "${params.outdir}/trimmed", mode: 'copy'

    input:
    tuple val(meta), path(reads)

    output:
    tuple val(meta), path("${meta.id}_R1.trim.fastq.gz"), path("${meta.id}_R2.trim.fastq.gz"), emit: reads
    path "${meta.id}.fastp.json", emit: json
    path "${meta.id}.fastp.html"

    script:
    def args = task.ext.args ?: ''
    """
    fastp \\
      --in1 ${reads[0]} --in2 ${reads[1]} \\
      --out1 ${meta.id}_R1.trim.fastq.gz --out2 ${meta.id}_R2.trim.fastq.gz \\
      ${args} \\
      --thread ${task.cpus} \\
      --json ${meta.id}.fastp.json --html ${meta.id}.fastp.html
    """
}
