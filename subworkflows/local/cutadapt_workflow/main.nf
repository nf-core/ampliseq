/*
 * Check input samplesheet or folder and get read channels
 */

include { CUTADAPT as CUTADAPT_BASIC                        } from '../../../modules/nf-core/cutadapt/main'
include { CUTADAPT as CUTADAPT_READTHROUGH                  } from '../../../modules/nf-core/cutadapt/main'
include { CUTADAPT as CUTADAPT_DOUBLEPRIMER                 } from '../../../modules/nf-core/cutadapt/main'
include { CUTADAPT_SUMMARY as CUTADAPT_SUMMARY_STD          } from '../../../modules/local/cutadapt_summary/main'
include { CUTADAPT_SUMMARY as CUTADAPT_SUMMARY_DOUBLEPRIMER } from '../../../modules/local/cutadapt_summary/main'
include { CUTADAPT_SUMMARY_MERGE                            } from '../../../modules/local/cutadapt_summary_merge/main'
include { SEQTK_SIZE                                        } from '../../../modules/nf-core/seqtk/size/main'

workflow CUTADAPT_WORKFLOW {
    take:
    ch_file
    illumina_pe_readthrough
    double_primer

    main:
    ch_trimmed_reads = CUTADAPT_BASIC ( ch_file ).reads
    ch_cutadapt_logs = CUTADAPT_BASIC.out.log
        .map {
            info, log ->
                def meta = [:]
                meta.single_end = info.single_end
                [ meta, log ] }
        .groupTuple(by: 0 )
    CUTADAPT_SUMMARY_STD ( "cutadapt_standard", ch_cutadapt_logs )

    if (illumina_pe_readthrough) {
        ch_trimmed_reads = CUTADAPT_READTHROUGH ( ch_trimmed_reads ).reads
    }

    if (double_primer) {
        ch_trimmed_reads = CUTADAPT_DOUBLEPRIMER ( ch_trimmed_reads ).reads
        ch_cutadapt_doubleprimer_logs =
            CUTADAPT_DOUBLEPRIMER.out.log
                .map {
                    info, log ->
                        def meta = [:]
                        meta.single_end = info.single_end
                        [ meta, log ] }
                .groupTuple(by: 0 )
        CUTADAPT_SUMMARY_DOUBLEPRIMER ( "cutadapt_doubleprimer", ch_cutadapt_doubleprimer_logs )
        ch_summaries = CUTADAPT_SUMMARY_STD.out.tsv.combine( CUTADAPT_SUMMARY_DOUBLEPRIMER.out.tsv )
        CUTADAPT_SUMMARY_MERGE ( "merge", ch_summaries )
    } else {
        CUTADAPT_SUMMARY_MERGE ( "copy", CUTADAPT_SUMMARY_STD.out.tsv )
    }

    //Filter empty files
    ch_trimmed_reads_result = ch_trimmed_reads
        .join( SEQTK_SIZE ( ch_trimmed_reads ).size )
        .branch { _meta, _reads, size ->
            failed: size.readLines()*.tokenize('\t')*.first()*.toLong().min() < params.min_read_counts
            passed: true
        }
    ch_trimmed_reads_passed = ch_trimmed_reads_result.passed.map { meta, reads, _size -> [ meta, reads ] }
    ch_trimmed_reads_result.failed
        .map { meta, _reads, _size -> [ meta.id ] }
        .collect()
        .subscribe { it ->
            def samples = it.join("\n")
            if (params.ignore_failed_trimming) {
                log.warn "The following samples had too few reads (<$params.min_read_counts) after trimming with cutadapt:\n$samples\nIgnoring failed samples and continue!\n"
            } else {
                error("The following samples had too few reads (<$params.min_read_counts) after trimming with cutadapt:\n$samples\nPlease check whether the correct primer sequences for trimming were supplied. Ignore that samples using `--ignore_failed_trimming` or adjust the threshold with `--min_read_counts`.")
            }
        }

    emit:
    reads    = ch_trimmed_reads_passed
    logs     = CUTADAPT_BASIC.out.log
    summary  = CUTADAPT_SUMMARY_MERGE.out.tsv
}
