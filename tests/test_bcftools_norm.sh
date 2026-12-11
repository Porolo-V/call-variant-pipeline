#!/usr/bin/env bash
set -euo pipefail

tmp=$(mktemp -d)
trap 'rm -rf "$tmp"' EXIT
cd "$tmp"

cat > reference.fa <<'EOF'
>chr1
AAAAAAAAAACCCCCGGGGG
EOF
samtools faidx reference.fa

cat > multiallelic.vcf <<'EOF'
##fileformat=VCFv4.2
##contig=<ID=chr1,length=20>
##FORMAT=<ID=GT,Number=1,Type=String,Description="Genotype">
#CHROM\tPOS\tID\tREF\tALT\tQUAL\tFILTER\tINFO\tFORMAT\tSAMPLE
chr1\t2\t.\tA\tAA,AAA\t60\tPASS\t.\tGT\t1/2
EOF

bcftools norm -f reference.fa -c e -m -any -Oz -o normalized.vcf.gz multiallelic.vcf
bcftools index normalized.vcf.gz
bcftools view -H normalized.vcf.gz > normalized.tsv

# Two alternate alleles must become two biallelic records, both left-aligned to position 1.
awk -F '\t' 'BEGIN { n=0; ok=1 } { n++; if ($2 != 1 || index($5, ",") > 0) ok=0 } END { exit !(n == 2 && ok) }' normalized.tsv

cat > bad_ref.vcf <<'EOF'
##fileformat=VCFv4.2
##contig=<ID=chr1,length=20>
#CHROM\tPOS\tID\tREF\tALT\tQUAL\tFILTER\tINFO
chr1\t2\t.\tC\tT\t60\tPASS\t.
EOF
if bcftools norm -f reference.fa -c e -m -any -Ov bad_ref.vcf >/dev/null 2>&1; then
    echo 'ERROR: mismatching REF allele was not rejected' >&2
    exit 1
fi

echo 'OK: multiallelic splitting, left-alignment, and REF validation'
