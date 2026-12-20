# Variant truth-set validation

## Input contract

`tests/variant_metrics.py` compares a per-sample VCF with a tab-separated truth set containing:

```text
sample  chrom  pos  ref  alt  genotype
```

The file is tab-delimited. `alt` may contain comma-separated alleles; genotype allele indexes follow VCF conventions (`0` is REF, `1` is the first ALT, etc.). Genotype values may be phased or unphased.

**The VCF and truth set must use the same reference assembly and normalized allele representation.** Normalize calls before comparison, for example:

```bash
bcftools norm -f reference.fa -c e -m -any -Oz \
  -o sample.normalized.vcf.gz sample.vcf.gz
```

Truth-set coordinates and alleles must also be normalized against that same reference. The evaluator intentionally does not attempt reference-dependent left alignment itself.

## Metrics

The evaluator reports SNPs and INDELs separately:

- TP: called allele also present in truth.
- FP: called allele absent from truth.
- FN: truth allele not called.
- Precision = TP / (TP + FP).
- Recall = TP / (TP + FN).
- F1 = harmonic mean of precision and recall.

A multiallelic truth record is decomposed into individual ALT alleles for variant-level metrics. This makes the result comparable to either a multiallelic VCF record or records split by `bcftools norm -m -any`.

Genotype concordance is reported separately for alleles that are TP and have fully called genotypes. It compares per-ALT dosage, so a `1/2` genotype in a two-ALT truth record is compared correctly with the corresponding split `1/0` and `0/1` calls.

`OTHER` alleles (MNVs, symbolic alleles, breakends) are not included in SNP/INDEL metrics. Unsupported alleles in the truth set are rejected; unsupported alleles in the VCF are skipped.

If a denominator is zero, the corresponding rate is JSON `null` rather than a misleading zero or one.

## Run

```bash
python3 tests/variant_metrics.py \
  --truth tests/fixtures/variant_metrics/truth.tsv \
  --vcf tests/fixtures/variant_metrics/calls.vcf
```

For a multi-sample VCF, specify `--sample SAMPLE_ID`. The output is JSON and includes per-sample results, aggregate metrics, and explicit FP/FN allele lists.

Run the unit tests:

```bash
python3 -m unittest discover -s tests -p 'test_variant_metrics.py' -v
```

The CI test fixtures cover SNPs, insertions/deletions, a two-ALT site, split multiallelic records, false positives/negatives, and genotype discordance. They validate the metric implementation independently of read simulation; they do not claim to be an end-to-end INDEL calling benchmark.


## End-to-end yeast read simulation

The CI workflow regenerates the yeast paired-end FASTQ inputs deterministically before running nf-test. The simulator creates four SNPs and two one-base INDELs per sample:

- hap: haploid; all six alleles are present.
- dip: diploid; SNPs and INDELs include homozygous and heterozygous genotypes.

INDEL truth alleles use anchored VCF representation against the unmodified chromosome IV reference. Candidate sites are selected to avoid repeat contexts that would cause left-shifting, and the pipeline output is normalized with bcftools norm before comparison. The yeast nf-test runs the evaluator on each actual filtered VCF and asserts SNP and INDEL TP/FP/FN plus INDEL genotype concordance. This is a deterministic functional benchmark on simulated reads, not a substitute for validation on real sequencing datasets.


## MultiQC and software provenance

The workflow collects fastp JSON, samtools flagstat, bcftools stats, and snpEff summary reports and runs MultiQC once per pipeline execution. It publishes the HTML report and MultiQC data under the output directory's multiqc/ folder. The same directory contains software_versions.txt, recording the versions of the principal command-line tools in the pinned container.
