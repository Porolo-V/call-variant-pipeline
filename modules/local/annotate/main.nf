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

    # Keep every ANN consequence. A variant can affect multiple transcripts/genes;
    # the TSV stores those values as semicolon-separated lists in one variant row.
    bcftools query -f '%POS\\t%REF\\t%ALT\\t%QUAL\\t%INFO/DP\\t%INFO/MQ\\t%INFO/ANN\\n' ${meta.id}.annotated.vcf \\
    | awk -F'\\t' 'BEGIN{OFS="\\t"; print "POS","REF","ALT","QUAL","DP","MQ","EFFECT","IMPACT","GENE","PROTEIN_CHANGE","FLAG"}
      {
        n = split(\$7, ann, ",");
        effect = impact = gene = protein = "";
        for (i = 1; i <= n; i++) {
          split(ann[i], a, "|");
          if (i > 1) {
            effect = effect ";"; impact = impact ";";
            gene = gene ";"; protein = protein ";";
          }
          effect = effect a[2];
          impact = impact a[3];
          gene = gene a[4];
          protein = protein a[11];
        }
        flag = (\$5 < ${params.flag_low_dp}) ? "low_depth" : "";
        print \$1,\$2,\$3,\$4,\$5,\$6,effect,impact,gene,protein,flag
      }' > ${meta.id}.variants_table.tsv
    """
}
