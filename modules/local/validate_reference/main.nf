process VALIDATE_REFERENCE {
    tag "reference_vs_annotation"

    input:
    tuple path(fasta), path(gbk)

    output:
    tuple path(fasta), path(gbk), emit: validated

    script:
    """
    python3 ${projectDir}/bin/validate_reference.py "$fasta" "$gbk"
    """
}
