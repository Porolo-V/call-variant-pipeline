process ANNOTATE_TSV {
    label 'process_single'

    input:
    tuple val(meta), path(vcf)

    output:
    path "${meta.id}.variants_table.tsv"

    script:
    """
    bcftools query -f '%POS\\t%REF\\t%ALT\\t%QUAL\\t%INFO/DP\\t%INFO/MQ\\t%INFO/ANN\\n' ${vcf} \\
    | awk -v flag_low_dp=${params.flag_low_dp} -f ${projectDir}/bin/ann_to_tsv.awk > ${meta.id}.variants_table.tsv
    """
}
