process FAIDX {
    label 'process_single'

    input:
    path ref

    output:
    path "${ref}.fai", emit: fai

    script:
    """
    samtools faidx ${ref}
    """
}
