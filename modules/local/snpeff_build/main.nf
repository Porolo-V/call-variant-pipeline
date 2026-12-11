process SNPEFF_BUILD {
    label 'process_single'

    input:
    path gbk
    path validation_marker

    output:
    path "snpeff_data", emit: db

    script:
    """
    mkdir -p snpeff_data/${params.snpeff_db}
    cp ${gbk} snpeff_data/${params.snpeff_db}/genes.gbk
    printf 'data.dir = %s/snpeff_data\\n${params.snpeff_db}.genome : ${params.snpeff_db}\\n' "\$(pwd)" > snpeff.config
    snpEff build -genbank -c snpeff.config ${params.snpeff_db}
    """
}
