# Parameter register

Every tool setting and threshold used by the pipeline, where it comes from, and how sure we are.

Status legend:

- **documented**: a default or recommendation stated in the tool's own documentation.
- **tested**: behaviour verified by this project's tests (`nf-test test`).
- **assumption**: a choice made by this project. No external recommendation was found; change it when your data call for it.

## Read trimming (fastp, `conf/modules.config`)

| Setting | Value | Tool default | Status | Note |
|---|---|---|---|---|
| `--detect_adapter_for_pe` | on | off | assumption | fastp trims paired-end adapters by read-overlap analysis by default; this adds sequence-based detection (README: slightly cleaner output, slightly slower). |
| `--cut_right` | on | off | assumption | Sliding-window trimming from the 5' to the 3' end. |
| `--cut_window_size` | 4 | 4 | documented | fastp default. |
| `--cut_mean_quality` | 20 | 20 | documented | fastp default. |
| `--qualified_quality_phred` | 20 | 15 | assumption | Stricter than the default. |
| `--length_required` | 50 | 15 | assumption | Stricter than the default. |

## Alignment (bwa-mem2, `conf/modules.config`)

| Setting | Value | Status | Note |
|---|---|---|---|
| `-K` | 100000000 | documented, tested | bwa manual: process a fixed number of input bases per batch regardless of thread count, for reproducibility. Test data gave identical results with and without it. |
| `-Y` | on | documented, tested | bwa manual: soft clipping for supplementary alignments. In the E. coli test only supplementary records changed; variants, flagstat and coverage were identical. |

## Duplicates (samtools, `modules/local/markdup`)

| Setting | Value | Status | Note |
|---|---|---|---|
| `fixmate -m` before `markdup` | on | documented, tested | samtools documentation: run `fixmate -m` right after alignment, `markdup` after coordinate sorting. Removing two redundant sorts gave identical results. |
| `markdup -r` | remove | assumption | Duplicates are removed rather than only flagged, so coverage figures exclude them. |

## Variant calling (bcftools, `modules/local/call_variants`)

| Setting | Value | Status | Note |
|---|---|---|---|
| `mpileup -Ou`, `call -mv` | as is | documented | The simplest calling command in the official bcftools variant-calling howto; `-m` is the recommended calling model. |
| `call --ploidy` | 1 or 2, per sample | documented, tested | bcftools accepts ploidy 0, 1 or 2 per sample. Values above 2 are not supported here and are rejected by the samplesheet check. Yeast test: all genotypes matched the truth set. A wrong ploidy silently loses heterozygous calls. |
| `mpileup --max-depth` | 250 (bcftools default) | documented | Only 250 reads per file are used at a position. The howto advises raising it for deep data. See open questions. |

## Filtering (`nextflow.config` params)

| Parameter | Value | Status | Note |
|---|---|---|---|
| `min_qual` (QUAL >) | 30 | assumption | The bcftools howto uses QUAL>=20 as an easy first filter and notes that QUAL ignores systematic biases. GATK training material uses similar values. |
| `min_dp` (INFO/DP >) | 10 | assumption | No source found. Depends on coverage: with ~5x data this would remove almost everything. |
| `min_mq` (INFO/MQ >) | 40 | assumption, tested | GATK's starting value is MQ < 40, but that is GATK's own annotation, not bcftools'. Tested: removes the E. coli repeat artefact at 263235 (MQ 37.2). |
| `flag_low_dp` (flag if DP <) | 30 | assumption | Depends on coverage, not on organism: with ~30x mean coverage about half of the sites fall below it by chance (seen in the yeast test). |

GATK's hard-filter values (QD, FS, MQRankSum, ...) are not used: those annotations are produced by GATK HaplotypeCaller, not by bcftools.

## Annotation (snpEff)

| Setting | Value | Status | Note |
|---|---|---|---|
| database built from GenBank (`snpEff build -genbank`) | once per run | tested | Works for E. coli (REL606) and yeast (chrIV). The database name (`snpeff_db`) is free-form. Prebuilt snpEff databases are not used. |

## Resources (`conf/base.config`)

| Label | CPUs | Status | Note |
|---|---|---|---|
| `process_single` | 1 | assumption | Sized for the test data. |
| `process_high` | 4 | assumption | Sized for the test data. Memory is not set. Not validated on large genomes. |

## Open questions

1. **Depth cap.** `mpileup` uses at most 250 reads per file per position by default. For deep sequencing this must be raised; it is a coverage-dependent setting that is not exposed yet.
2. **No upper depth bound.** The bcftools howto notes that depth far above the average points to problematic regions (collapsed repeats). We filter on a minimum depth only. The repeat artefact at 263235 was caught by `MQ` instead.
3. **Coverage, not organism, drives several thresholds** (`min_dp`, `flag_low_dp`, the depth cap).
4. **Which mean depth.** `samtools coverage` reports `meandepth` averaged over the whole sequence length, including bases without reads. In the E. coli test the reads cover only 7.7% of the genome, so it shows 4.6x while depth over the covered part is about 59x. Any rule based on an "average depth" (for example the twice-the-average hint in the bcftools howto) must say which average it uses; subsets, exomes and amplicon data make the whole-genome average misleading.
5. **Silent over-filtering.** With low-depth data (about 5x) `min_dp` would remove almost every call and the run would still succeed. The `raw` and `filtered` counts printed by `CALL_VARIANTS` are the only hint; an automatic warning is not implemented.
6. **Not yet tested:** large genomes, polyploids (ploidy above 2), long reads, real (non-simulated) eukaryote data.

## Sources

- fastp: OpenGene/fastp README and `fastp --help` (defaults for `-q`, `-l`, `--cut_window_size`, `--cut_mean_quality`, adapter detection for paired-end data).
- bcftools: official howto "Variant calling" (samtools.github.io/bcftools/howtos/variant-calling.html) and the bcftools manual (multiallelic model, ploidy 0/1/2 in the sample file).
- bwa: `bwa(1)` manual (`-K`, `-Y`). samtools: `samtools-markdup` manual (`fixmate -m`, `-r`).
- GATK hard filtering starting values: GATK workshop and training materials (SIB NGS variants training), for comparison only.
