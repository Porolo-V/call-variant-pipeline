process ANNOTATE {
    label 'process_single'

    input:
    tuple val(meta), path(vcf), path(csi)
    path gbk

    output:
    path "${meta.id}.annotated.vcf"
    path "${meta.id}.variants_table.tsv"
    path "${meta.id}.snpEff_summary.html"

    script:
    """
    mkdir -p snpeff_data/${params.snpeff_db}
    cp ${gbk} snpeff_data/${params.snpeff_db}/genes.gbk
    printf 'data.dir = %s/snpeff_data\\n${params.snpeff_db}.genome : ${params.snpeff_db}\\n' "\$(pwd)" > snpeff.config
    snpEff build -genbank -c snpeff.config ${params.snpeff_db}

    snpEff -c snpeff.config -stats ${meta.id}.snpEff_summary.html ${params.snpeff_db} ${vcf} > ${meta.id}.annotated.vcf

    bcftools query -f '%POS\\t%REF\\t%ALT\\t%QUAL\\t%INFO/DP\\t%INFO/MQ\\t%INFO/ANN\\n' ${meta.id}.annotated.vcf \\
    | awk -F'\\t' 'BEGIN{OFS="\\t"; print "POS","REF","ALT","QUAL","DP","MQ","EFFECT","IMPACT","GENE","PROTEIN_CHANGE","FLAG"}
      {
        split(\$7,e,","); split(e[1],a,"|");
        flag = (\$5 < ${params.flag_low_dp}) ? "low_depth" : "";
        print \$1,\$2,\$3,\$4,\$5,\$6,a[2],a[3],a[4],a[11],flag
      }' > ${meta.id}.variants_table.tsv
    """
}
