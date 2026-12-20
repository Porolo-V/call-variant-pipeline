# Reproducible execution

## Pinned software

The Dockerfile pins the principal tools used by the workflow: fastp, BWA-MEM2, samtools, bcftools, snpEff, and MultiQC. The MultiQC step writes the versions observed inside the execution container to multiqc/software_versions.txt.

The base micromamba image is currently referenced by its upstream tag. For strict long-term reproducibility, resolve that tag to an immutable image digest and record the digest used for each release.

## Nextflow execution metadata

Use Nextflow's built-in report, timeline, trace, and DAG outputs when running a production analysis:

```bash
nextflow run . -profile docker \
  --samplesheet samplesheet.csv \
  --ref reference.fa \
  --gbk annotation.gbk \
  --snpeff_db reference_db \
  --outdir results \
  -with-report results/nextflow_report.html \
  -with-timeline results/nextflow_timeline.html \
  -with-trace results/nextflow_trace.tsv \
  -with-dag results/nextflow_dag.html
```

These files record task execution, resource use, timing, and workflow structure. Keep them with the input samplesheet, reference FASTA, GenBank annotation, and the published output directory.

## Reference and truth-set provenance

Record checksums for the exact reference and annotation inputs used in an analysis:

```bash
sha256sum reference.fa annotation.gbk samplesheet.csv > input_checksums.sha256
```

For validation runs, retain the truth TSV and the JSON emitted by tests/variant_metrics.py. The evaluator assumes truth and call alleles use the same reference assembly and normalized representation.

## Limits

Pinned package versions do not make a run fully bit-reproducible by themselves. Container base-image digests, input checksums, Nextflow version, execution profile, parameters, and reference/annotation files must also be retained. Real-data validation is still required before treating simulated benchmark metrics as a production accuracy estimate.
