include { FASTP } from './modules/local/fastp/main'
include { FAIDX } from './modules/local/faidx/main'
include { SNPEFF_BUILD } from './modules/local/snpeff_build/main'
include { VALIDATE_REFERENCE } from './modules/local/validate_reference/main'
include { BWA_INDEX } from './modules/local/bwa_index/main'
include { ALIGN } from './modules/local/align/main'
include { MARKDUP } from './modules/local/markdup/main'
include { CALL_VARIANTS } from './modules/local/call_variants/main'
include { ANNOTATE } from './modules/local/annotate/main'
include { ANNOTATE_TSV } from './modules/local/ann_to_tsv/main'
include { MULTIQC } from './modules/local/multiqc/main'

// Read and validate the samplesheet BEFORE any process starts.
// Every problem is collected and reported together, with its CSV line number, so one run
// is enough to fix them all. Returns a list of [ meta, [ fastq_1, fastq_2 ] ].
// Paths are resolved relative to the samplesheet itself (absolute paths also work).
def read_samplesheet(samplesheet) {
    def csv = file(samplesheet, checkIfExists: true)
    def rows = csv.splitCsv(header: true)

    if (!rows) {
        error "Samplesheet ${csv} has no data rows"
    }
    def missing = ['sample', 'fastq_1', 'fastq_2', 'ploidy'] - rows[0].keySet()
    if (missing) {
        error "Samplesheet ${csv} is missing required column(s): ${missing.join(', ')}"
    }

    def errors = []
    def seen = []
    rows.eachWithIndex { row, i ->
        def line = i + 2
        def id = row.sample?.trim() ?: ''
        if (!(id ==~ /[A-Za-z0-9_.-]+/)) {
            errors << "line ${line}: sample name '${id}' must be non-empty and use only letters, digits, '_', '.', '-'"
        }
        if (id in seen) {
            errors << "line ${line}: sample name '${id}' is used more than once"
        }
        seen << id
        def ploidy = row.ploidy?.trim() ?: ''
        if (!(ploidy in ['1', '2'])) {
            errors << "line ${line}: ploidy '${ploidy}' is not supported (allowed: 1 or 2)"
        }
        def fastq_1 = row.fastq_1?.trim() ?: ''
        def fastq_2 = row.fastq_2?.trim() ?: ''
        if (fastq_1 && fastq_1 == fastq_2) {
            errors << "line ${line}: fastq_1 and fastq_2 are the same file"
        }
        [fastq_1, fastq_2].each { f ->
            if (!f) {
                errors << "line ${line}: a FASTQ path is empty"
            } else if (!csv.parent.resolve(f).exists()) {
                errors << "line ${line}: file not found: ${f} (looked relative to ${csv.parent})"
            }
        }
    }
    if (errors) {
        error "Samplesheet ${csv} is not valid:\n  - ${errors.join('\n  - ')}"
    }

    return rows.collect { row ->
        tuple(
            [ id: row.sample.trim(), ploidy: row.ploidy.trim().toInteger() ],
            [ csv.parent.resolve(row.fastq_1.trim()), csv.parent.resolve(row.fastq_2.trim()) ]
        )
    }
}

workflow {
    def missing_params = ['samplesheet', 'ref', 'gbk', 'snpeff_db'].findAll { name -> !params[name] }
    if (missing_params) {
        error "Missing required parameter(s): ${missing_params.collect { name -> '--' + name }.join(', ')}. " +
              "To try the pipeline on bundled data run: nextflow run . -profile test,docker"
    }

    reads_ch = channel.fromList(read_samplesheet(params.samplesheet))
    ref_ch = channel.fromPath(params.ref, checkIfExists: true).first()
    gbk_ch = channel.fromPath(params.gbk, checkIfExists: true).first()

    // Validate sequence identity before either tool indexes/builds from the inputs.
    VALIDATE_REFERENCE(ref_ch, gbk_ch, file("${projectDir}/bin/validate_reference.py"))
    FAIDX(ref_ch, VALIDATE_REFERENCE.out.validated)
    SNPEFF_BUILD(gbk_ch, VALIDATE_REFERENCE.out.validated)
    BWA_INDEX(ref_ch, VALIDATE_REFERENCE.out.validated)
    index_ch = BWA_INDEX.out.index

    FASTP(reads_ch)
    ALIGN(FASTP.out.reads, index_ch)
    MARKDUP(ALIGN.out.bam)
    CALL_VARIANTS(MARKDUP.out.bam, index_ch, FAIDX.out.fai)
    ANNOTATE(CALL_VARIANTS.out.vcf, SNPEFF_BUILD.out.db)
    ANNOTATE_TSV(ANNOTATE.out.vcf)

    // Aggregate QC and variant statistics once all per-sample reports are available.
    qc_reports_ch = FASTP.out.json
        .mix(MARKDUP.out.flagstat)
        .mix(CALL_VARIANTS.out.stats)
        .mix(ANNOTATE.out.summary)
        .collect()
    MULTIQC(qc_reports_ch)
}
