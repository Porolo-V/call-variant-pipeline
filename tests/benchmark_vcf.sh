#!/usr/bin/env bash
# Compare one sample's calls against a VCF truth set inside confident BED regions.
set -euo pipefail

usage() {
  cat >&2 <<'EOF'
Usage:
  benchmark_vcf.sh --reference REF.fa --truth truth.vcf.gz --calls calls.vcf.gz \
    --regions confident.bed --sample SAMPLE --outdir benchmark_out

Inputs:
  REF.fa          Reference assembly used by both VCFs.
  truth.vcf.gz    Indexed, bgzip-compressed truth VCF.
  calls.vcf.gz    Indexed, bgzip-compressed callset VCF.
  confident.bed   BED intervals defining regions in which calls are evaluated.
  SAMPLE          Sample name present in both VCFs.
  benchmark_out   Output directory (created if absent).

Requires bcftools, bgzip/tabix-compatible indexed VCF inputs, Python 3.
EOF
  exit 2
}

ref="" truth="" calls="" regions="" sample="" outdir=""
while (($#)); do
  case "$1" in
    --reference) ref="${2:?}"; shift 2 ;;
    --truth) truth="${2:?}"; shift 2 ;;
    --calls) calls="${2:?}"; shift 2 ;;
    --regions) regions="${2:?}"; shift 2 ;;
    --sample) sample="${2:?}"; shift 2 ;;
    --outdir) outdir="${2:?}"; shift 2 ;;
    -h|--help) usage ;;
    *) echo "Unknown argument: $1" >&2; usage ;;
  esac
done

[[ -n "$ref" && -n "$truth" && -n "$calls" && -n "$regions" && -n "$sample" && -n "$outdir" ]] || usage
for input in "$ref" "$truth" "$calls" "$regions"; do
  [[ -s "$input" ]] || { echo "Missing or empty input: $input" >&2; exit 1; }
done
command -v bcftools >/dev/null
command -v python3 >/dev/null
command -v samtools >/dev/null
samtools faidx "$ref"
[[ -s "${truth}.tbi" || -s "${truth}.csi" ]] || { echo "Truth VCF must be indexed (.tbi/.csi)" >&2; exit 1; }
[[ -s "${calls}.tbi" || -s "${calls}.csi" ]] || { echo "Calls VCF must be indexed (.tbi/.csi)" >&2; exit 1; }

script_dir="$(cd "$(dirname "${BASH_SOURCE[0]}")" && pwd)"
mkdir -p "$outdir"
tmp="$(mktemp -d "$outdir/.benchmark.XXXXXX")"
trap 'rm -rf "$tmp"' EXIT

# Select the same sample and normalize against the exact reference before
# applying the confident-region BED, so left-shifted alleles are region-filtered
# using their final normalized coordinates.
for kind in truth calls; do
  input="${!kind}"
  bcftools view -s "$sample" -Ou "$input" \
    | bcftools norm -f "$ref" -c e -m -any -Ou \
    | bcftools view -T "$regions" -Oz -o "$tmp/$kind.normalized.vcf.gz"
  bcftools index -f "$tmp/$kind.normalized.vcf.gz"
done

printf 'sample\tchrom\tpos\tref\talt\tgenotype\n' > "$tmp/truth.tsv"
bcftools query -s "$sample" -f '%CHROM\t%POS\t%REF\t%ALT[\t%GT]\n' \
  "$tmp/truth.normalized.vcf.gz" \
  | awk -v sample="$sample" 'BEGIN { OFS="\t" } NF == 5 { print sample, $0 }' \
  >> "$tmp/truth.tsv"

python3 "$script_dir/variant_metrics.py" \
  --truth "$tmp/truth.tsv" \
  --vcf "$tmp/calls.normalized.vcf.gz" \
  --sample "$sample" \
  --json "$outdir/$sample.metrics.json"

cp "$tmp/truth.normalized.vcf.gz" "$outdir/$sample.truth.normalized.vcf.gz"
cp "$tmp/calls.normalized.vcf.gz" "$outdir/$sample.calls.normalized.vcf.gz"
echo "Benchmark complete: $outdir/$sample.metrics.json"
