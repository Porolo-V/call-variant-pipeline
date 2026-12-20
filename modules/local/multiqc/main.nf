process MULTIQC {
    label 'process_single'

    input:
    path reports

    output:
    path 'multiqc_report.html', emit: html
    path 'multiqc_data', emit: data
    path 'software_versions.txt', emit: versions

    script:
    """
    multiqc --force --filename multiqc_report.html --outdir . --data-dir multiqc_data --module fastp --module samtools --module bcftools ${reports}

    {
      echo "fastp: \$(fastp --version 2>&1 | head -n 1)"
      echo "bwa-mem2: \$(bwa-mem2 version 2>&1 | head -n 1)"
      echo "samtools: \$(samtools --version | head -n 1)"
      echo "bcftools: \$(bcftools --version | head -n 1)"
      echo "snpEff: \$(snpEff -version 2>&1 | head -n 1)"
      echo "MultiQC: \$(multiqc --version 2>&1 | head -n 1)"
    } > software_versions.txt
    """
}
