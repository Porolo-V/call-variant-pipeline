process ANNOTATE {
    label 'process_single'

    input:
    tuple val(meta), path(vcf), path(csi)
    path snpeff_data

    output:
    tuple val(meta), path("${meta.id}.annotated.vcf"), emit: vcf
    path "${meta.id}.snpEff_summary.html", emit: summary

    script:
    """
    printf 'data.dir = %s/snpeff_data\\n${params.snpeff_db}.genome : ${params.snpeff_db}\\n' "\$(pwd)" > snpeff.config

    snpEff -c snpeff.config -stats ${meta.id}.snpEff_summary.html ${params.snpeff_db} ${vcf} > ${meta.id}.annotated.vcf
    """
}
