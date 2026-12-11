process ANNOTATE {
    label 'process_single'

    input:
    tuple val(meta), path(vcf), path(csi)
    path snpeff_data

    output:
    path "${meta.id}.annotated.vcf"
    path "${meta.id}.variants_table.tsv"
    path "${meta.id}.snpEff_summary.html"

    script:
    """
    printf 'data.dir = %s/snpeff_data\\n${params.snpeff_db}.genome : ${params.snpeff_db}\\n' "\$(pwd)" > snpeff.config

    snpEff -c snpeff.config -stats ${meta.id}.snpEff_summary.html ${params.snpeff_db} ${vcf} > ${meta.id}.annotated.vcf

    # Keep every ANN consequence in one TSV row per VCF variant.
    bcftools query -f '%POS\\t%REF\\t%ALT\\t%QUAL\\t%INFO/DP\\t%INFO/MQ\\t%INFO/ANN\\n' ${meta.id}.annotated.vcf \\
    | awk -v flag_low_dp=${params.flag_low_dp} -f ${projectDir}/bin/ann_to_tsv.awk > ${meta.id}.variants_table.tsv
    """
}
