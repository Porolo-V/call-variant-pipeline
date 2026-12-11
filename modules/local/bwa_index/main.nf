process BWA_INDEX {
    label 'process_single'
    input:
    path ref
    path validation_marker

    output:
    tuple path(ref), path("${ref}.*"), emit: index

    script:
    """
    bwa-mem2 index ${ref}
    """
}
