process FAIDX {
    label 'process_single'

    input:
    path ref
    path validation_marker

    output:
    path "${ref}.fai", emit: fai

    script:
    """
    samtools faidx ${ref}
    """
}
