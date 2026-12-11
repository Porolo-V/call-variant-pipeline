BEGIN {
    FS = "\t"
    OFS = "\t"
    print "POS","REF","ALT","QUAL","DP","MQ","EFFECT","IMPACT","GENE","PROTEIN_CHANGE","FLAG"
}
{
    n = split($7, ann, ",")
    effect = impact = gene = protein = ""

    for (i = 1; i <= n; i++) {
        split(ann[i], a, /\|/)
        if (i > 1) {
            effect = effect ";"
            impact = impact ";"
            gene = gene ";"
            protein = protein ";"
        }
        effect = effect a[2]
        impact = impact a[3]
        gene = gene a[4]
        protein = protein a[11]
    }

    flag = ($5 < flag_low_dp) ? "low_depth" : ""
    print $1,$2,$3,$4,$5,$6,effect,impact,gene,protein,flag
}
