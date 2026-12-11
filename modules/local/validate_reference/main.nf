process VALIDATE_REFERENCE {
    label 'process_single'

    input:
    path ref
    path gbk
    path validator

    output:
    path 'reference_validation.ok', emit: validated

    script:
    """
    python3 ${validator} --fasta ${ref} --genbank ${gbk}
    touch reference_validation.ok
    """
}
