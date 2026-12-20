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


## Independent VCF truth-set benchmark

For external truth resources distributed as VCF, use `tests/benchmark_vcf.sh`. The runner accepts an independently produced truth VCF and restricts both truth and calls to the same confident-region BED before comparison.

Inputs must satisfy all of the following:

- The reference FASTA is the exact assembly used by both VCFs.
- Truth and calls are bgzip-compressed and indexed with `bcftools index` (TBI or CSI).
- Both VCFs contain the selected sample name.
- The BED file describes the benchmark's confident regions for the same assembly.
- Truth and calls use compatible variant representations; the runner normalizes both with `bcftools norm -f REF -c e -m -any`.

### Public bacterial example: E. coli FDAARGOS_536

A suitable external test dataset is the `FDAARGOS_536` triplet from the supplementary repository for **“Generalisable characteristics of false positive bacterial variant calls”**:

- [Reference FASTA](https://github.com/sjbush/FP_paper/blob/main/datasets/ref_genome_for_FDAARGOS_536.fa)
- [Truth VCF](https://github.com/sjbush/FP_paper/blob/main/datasets/truth_set_for_FDAARGOS_536.vcf)
- [Confident-region BED](https://github.com/sjbush/FP_paper/blob/main/datasets/confident_positions_for_FDAARGOS_536.bed)
- [Dataset and methods](https://github.com/sjbush/FP_paper)

The reference is *E. coli* K-12 MG1655, RefSeq accession `NC_000913.3` (assembly `GCF_000005845.2`, ASM584v2). The truth VCF sample name is `sample1`; the corresponding FDA-ARGOS Illumina read run is `SRR8180486`. The VCF and BED use `NC_000913.3` coordinates. The paper used 150-bp paired-end Illumina HiSeq 4000 reads and randomly down-sampled each run to 1,000,000 reads with `seqtk sample` v1.3 and seed 42. To reproduce that input preparation, download the run with SRA Toolkit (`prefetch SRR8180486` followed by `fasterq-dump --split-files SRR8180486`) and down-sample R1 and R2 with the same seed and target count, preserving paired files. Record the SRA Toolkit and seqtk versions and checksums of the resulting FASTQs. The VCF contains legacy header metadata (`##reference=hg19` and unused human contig declarations), so do not infer the assembly from that metadata: verify the actual variant contig names and use the matching supplied FASTA and BED.
The published truth VCF represents alternate bacterial alleles with diploid-style `1/1` genotypes. Allele-level SNP/INDEL metrics do not depend on ploidy, but genotype-concordance results are meaningful only when the calls use a compatible ploidy convention; report this explicitly if the caller emits haploid genotypes.

The paper constructs its truth calls by comparing closed-genome assemblies with pairwise whole-genome alignment and defines higher-confidence regions for evaluation. This is a published bacterial benchmark resource, but it is not a universally certified or error-free gold standard; report the provenance and this limitation with results.

After downloading the three files from the same repository revision, prepare the truth VCF for the runner:

```bash
bgzip -c truth_set_for_FDAARGOS_536.vcf > truth.vcf.gz
bcftools index -t truth.vcf.gz
```

Use the supplied FASTA and BED unchanged, and use reads from the matching FDA-ARGOS sample to generate the calls VCF. For example:

```bash
bash tests/benchmark_vcf.sh \
  --reference ref_genome_for_FDAARGOS_536.fa \
  --truth truth.vcf.gz \
  --calls sample.filtered.vcf.gz \
  --regions confident_positions_for_FDAARGOS_536.bed \
  --sample sample1 \
  --outdir results/fdaargos_536
```

The calls VCF must be from the same biological sample represented by `sample1`, aligned against `NC_000913.3`; a VCF from an unrelated *E. coli* isolate is not a valid comparison.

### Generic invocation

```bash
bash tests/benchmark_vcf.sh \
  --reference reference.fa \
  --truth truth.vcf.gz \
  --calls sample.filtered.vcf.gz \
  --regions confident_regions.bed \
  --sample SAMPLE_ID \
  --outdir results/benchmark
```

The runner writes a per-sample JSON report and the normalized truth/call VCFs to the output directory. It does not download benchmark datasets or infer assembly compatibility: obtain the truth VCF, confident-region BED, and reference from the same benchmark release. Record their source, release/version, checksums, and sample identifier with the results. Do not compare variants outside the confident regions, and do not interpret a benchmark as valid if reference identity or sample identity is uncertain.

This runner currently reports exact normalized allele-level SNP/INDEL precision, recall, F1, and per-ALT genotype dosage concordance. It is a transparent first-pass benchmark, not a replacement for benchmark-specific tools such as hap.py or RTG vcfeval, which account for complex variant equivalence and benchmark conventions more comprehensively.

### Automated FDAARGOS_536 real-data run

The repository includes `.github/workflows/fdaargos-benchmark.yml`, which runs on pushes to `feature/truth-set-metrics` when benchmark-relevant workflow or pipeline files change, and can also be started manually with GitHub Actions `workflow_dispatch`. It downloads the FDAARGOS_536 reference/truth/BED from a pinned revision of the supplementary repository, retrieves the matching `SRR8180486` reads, reproduces the paired 1,000,000-read subsample with seqtk seed 42, obtains the matching `NC_000913.3` GenBank annotation, runs this Nextflow pipeline, and evaluates its `sample1.filtered.vcf.gz` calls inside the confident BED regions.

The run uploads `fdaargos-536-benchmark` with the metrics JSON, normalized VCFs, input checksums, source revision, tool versions, and Nextflow execution reports. The benchmark job is restricted to the `feature/truth-set-metrics` branch. Its genotype-concordance metric must be interpreted cautiously: the published truth VCF uses diploid-style `1/1` genotypes, whereas this bacterial pipeline calls the sample as haploid; allele-level SNP/INDEL precision and recall are the primary comparison.
