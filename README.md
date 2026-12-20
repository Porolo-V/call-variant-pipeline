# Short-read variant calling pipeline

🇬🇧 English | [🇷🇺 Русский](README.ru.md) [![pipeline-test](https://github.com/Porolo-V/call-variant-pipeline/actions/workflows/ci.yml/badge.svg)](https://github.com/Porolo-V/call-variant-pipeline/actions/workflows/ci.yml)

A configurable, reproducible Nextflow DSL2 workflow for short-read variant calling. It processes paired-end FASTQ reads, performs read trimming and alignment, calls and filters variants, annotates them with snpEff, and produces a tabular annotation output.

The pipeline is designed to support different reference genomes and per-sample ploidy. The repository currently includes test configurations for *E. coli* (haploid) and *S. cerevisiae* (haploid and diploid).

## Workflow

```mermaid
flowchart LR
  R[FASTA + GenBank] --> V[Reference validation<br/>IDs + exact sequences]
  V --> I[Reference indexing / snpEff DB]
  A[Paired FASTQ] --> B[fastp<br/>trimming]
  B --> C[BWA-MEM2<br/>alignment]
  C --> D[samtools<br/>fixmate + markdup]
  D --> E[bcftools<br/>mpileup + call]
  E --> N[bcftools norm<br/>left-align + split alleles]
  N --> F[bcftools<br/>variant filtering]
  F --> G[snpEff<br/>annotation]
  G --> H[ANN-to-TSV<br/>all consequences]
```

## Features

- Nextflow DSL2 workflow with separate local processes.
- Paired-end Illumina FASTQ input.
- Per-sample ploidy setting (haploid or diploid: `1` or `2`).
- Reference indexing and alignment with BWA-MEM2.
- Duplicate handling with samtools.
- Variant calling with bcftools, followed by reference-aware left-alignment, REF validation, and multiallelic splitting with `bcftools norm` before filtering.
- Preflight validation that FASTA and GenBank contain the same records and identical nucleotide sequences.\n- snpEff database built from the supplied GenBank annotation.
- TSV conversion preserves all snpEff `ANN` consequences for each variant.
- MultiQC aggregation of fastp, samtools, bcftools, and snpEff quality-control reports, plus a software-version manifest.
- Docker-based execution and GitHub Actions CI.
- Input samplesheet validation with collected, line-specific error messages.

## Quick start

### Requirements

- Nextflow (the CI currently uses version 26.10.5).
- Docker, when using the `docker` profile.
- Paired-end FASTQ files, a reference FASTA, and the matching GenBank annotation.

### Run the bundled E. coli test

Build the tools image:

```bash
docker build -t ecoli-varcall:0.2 - < Dockerfile
```

Run the E. coli test profile:

```bash
nextflow run . -profile test,docker
```

The test profile uses the small bundled *E. coli* dataset. It is intended as a quick functional test, not as a benchmark of full-genome performance.

### Run the bundled yeast tests

```bash
nextflow run . -profile test_yeast,docker
```

This profile uses simulated reads from *S. cerevisiae* chromosome IV and includes haploid and diploid samples with a known truth set.

## Run with your own data

Create a CSV samplesheet with the following required columns:

| Column | Description |
|---|---|
| `sample` | Unique sample identifier. Use letters, digits, underscore, dot, or hyphen. |
| `fastq_1` | Path to the first paired-end FASTQ file. |
| `fastq_2` | Path to the second paired-end FASTQ file. |
| `ploidy` | Sample ploidy: `1` (haploid) or `2` (diploid). |

Example:

```csv
sample,fastq_1,fastq_2,ploidy
sample_A,reads/sample_A_R1.fastq.gz,reads/sample_A_R2.fastq.gz,1
sample_B,reads/sample_B_R1.fastq.gz,reads/sample_B_R2.fastq.gz,2
```

FASTQ paths are resolved relative to the samplesheet file. Absolute paths are also accepted.

Run the pipeline:

```bash
nextflow run . -profile docker \
  --samplesheet samplesheet.csv \
  --ref reference.fa \
  --gbk annotation.gbk \
  --snpeff_db reference_db \
  --outdir results
```

The pipeline validates FASTA/GenBank record identifiers, record counts, sequence lengths, and exact nucleotide sequences before indexing or building the snpEff database. FASTA record IDs (the first token in each header) must match a GenBank `VERSION`, `ACCESSION`, or `LOCUS` identifier. The `snpeff_db` value is the name used for the snpEff database built during the run; it is not a pre-installed database name.

Without Docker, omit `-profile docker` and make sure all required tools are available in the execution environment.

## Parameters

| Parameter | Required | Default | Description |
|---|---:|---:|---|
| `--samplesheet` | yes | — | CSV samplesheet with paired FASTQ files and per-sample ploidy. |
| `--ref` | yes | — | Reference genome in FASTA format. |
| `--gbk` | yes | — | Matching GenBank annotation used to build the snpEff database. |
| `--snpeff_db` | yes | — | snpEff database name to create for this run. |
| `--outdir` | no | `results_nf` | Output directory. |
| `--min_qual` | no | `30` | QUAL threshold used by variant filtering. |
| `--min_dp` | no | `10` | Minimum depth threshold used by variant filtering. |
| `--min_mq` | no | `40` | Mapping-quality threshold used by variant filtering. |
| `--flag_low_dp` | no | `30` | Depth below which a call is flagged as low depth. |
| `--max_depth` | no | `250` | Maximum reads per input file at a position in bcftools mpileup (`-d`). Increase for high-depth data when appropriate. |

Thresholds are starting defaults, not universal recommendations. Choose them according to the sequencing design, expected coverage, organism, and validation strategy. See [docs/presets.md](docs/presets.md) for the parameter register and rationale.

## Results

The pipeline publishes results under the directory specified by `--outdir`:

| Directory | Contents |
|---|---|
| `trimmed/` | Trimmed paired-end FASTQ files from fastp. |
| `aligned/` | Alignment and duplicate-handling outputs. |
| `variants/` | Raw and normalized VCFs, filtered and annotated VCF files, indexes, bcftools statistics, and the annotation TSV. |
| `multiqc/` | Aggregated QC report, MultiQC data directory, and software version manifest. |

The TSV contains the snpEff annotation fields and retains multiple `ANN` consequences rather than selecting only the first consequence.

## Tests and continuous integration

Run the test suite locally:

```bash
nf-test test
python3 tests/test_reference_validation.py\nbash tests/test_annotate_ann.sh
```

The bundled tests cover FASTA/GenBank identity validation (including both bundled references), bcftools normalization and REF checks, the E. coli workflow, haploid and diploid yeast test cases, samplesheet validation, and multi-consequence snpEff ANN-to-TSV conversion.

GitHub Actions runs on pushes and pull requests. The CI workflow builds the Docker image, runs the standalone multi-ANN parser test, and executes nf-test.

For execution provenance, keep the Nextflow report, timeline, trace, and DAG alongside the published outputs. The tools container pins fastp, BWA-MEM2, samtools, bcftools, snpEff, and MultiQC; the workflow also publishes the resolved tool versions in multiqc/software_versions.txt. See the reproducibility notes in docs/reproducibility.md.

## Documentation

- [Parameter register and filtering rationale](docs/presets.md)
- [Workflow source](main.nf)
- [CI workflow](.github/workflows/ci.yml)

## Scope and limitations

- The tested yeast dataset is simulated and covers chromosome IV, not a complete yeast genome.
- The E. coli test profile uses a bundled subset for a quick test; it is not a full production-scale benchmark.
- Ploidy values above 2 are not supported by the samplesheet validation.
- Long-read data and polyploid organisms have not been validated.
- Filtering thresholds are configurable but are not automatically calibrated to a dataset.
- Large genomes, high-depth datasets, and diverse real-world eukaryotic datasets require additional validation and resource tuning.
- Variant calls in repeats, homopolymers, and other difficult regions may be less reliable and should be interpreted with appropriate quality control.

## Repository layout

```
main.nf                       Nextflow DSL2 workflow
nextflow.config               Pipeline parameters and profiles
conf/                         Base, module, and test configuration
modules/local/                Individual workflow processes
bin/                          Helper scripts
tests/                        nf-test tests and test data
docs/presets.md               Parameter register and filtering rationale
Dockerfile                    Container image for workflow tools
.github/workflows/ci.yml      GitHub Actions CI
```
