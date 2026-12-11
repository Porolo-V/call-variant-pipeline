process VALIDATE_REFERENCE {
    label 'process_single'

    input:
    path ref
    path gbk

    output:
    path 'reference_validation.ok', emit: validated

    script:
    """
    python3 ${projectDir}/bin/validate_reference.py --fasta ${ref} --genbank ${gbk}
    touch reference_validation.ok
    """
}
