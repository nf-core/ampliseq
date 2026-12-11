/*
 * Preprocessing with DADA2
 */

include { DADA2_QUALITY as DADA2_QUALITY1 } from '../../../modules/local/dada2_quality/main'
include { TRUNCLEN                        } from '../../../modules/local/trunclen/main'
include { DADA2_FILTNTRIM                 } from '../../../modules/local/dada2_filtntrim/main'
include { DADA2_QUALITY as DADA2_QUALITY2 } from '../../../modules/local/dada2_quality/main'
include { SEQTK_SIZE                      } from '../../../modules/nf-core/seqtk/size/main'

workflow DADA2_PREPROCESSING {
    take:
    ch_trimmed_reads
    single_end
    find_truncation_values
    trunclenf
    trunclenr

    main:
    //plot unprocessed, aggregated quality profile for forward and reverse reads separately
    if (single_end) {
        ch_all_trimmed_reads =
            ch_trimmed_reads
                .map { _meta, reads -> [ reads ] }
                .collect()
                .map { reads -> [ "single_end", reads ] }
    } else {
        ch_all_trimmed_fw =
            ch_trimmed_reads
                .map { _meta, reads -> [ reads[0] ] }
                .collect()
                .map { reads -> [ "FW", reads ] }
        ch_all_trimmed_rv =
            ch_trimmed_reads
                .map { _meta, reads -> [ reads[1] ] }
                .collect()
                .map { reads -> [ "RV", reads ] }
        ch_all_trimmed_reads =
            ch_all_trimmed_fw
                .mix ( ch_all_trimmed_rv )
    }

    ch_DADA2_QUALITY1_SVG = channel.empty()
    if ( !params.skip_dada_quality ) {
        DADA2_QUALITY1 ( ch_all_trimmed_reads.dump(tag: 'into_dada2_quality') )
        DADA2_QUALITY1.out.warning.subscribe { it -> if ( it.baseName.toString().startsWith("WARNING") ) log.warn it.baseName.toString().replace("WARNING ","DADA2_QUALITY1: ") }
        ch_DADA2_QUALITY1_SVG = DADA2_QUALITY1.out.svg

        // Warn based on the number of distinct quality scores
        DADA2_QUALITY1.out.unique_qscores
            .collectFile(name: 'all_numbers.txt', newLine: true)
            .map { file ->
                def uniqueNumbers = file.text
                    .split('\n')
                    .findAll { it.trim() }  // Remove empty lines
                    .collect { it.trim().toInteger() }
                    .unique()
                uniqueNumbers }
            .subscribe { it ->
                if ( !params.ignore_binned_quality && params.binned_quality && params.binned_quality.tokenize(',').size() < it.size() ) {
                    error("Over all samples, ${it.size()} $it distinct quality scores were found. Quality scores might not be binned?\nConsider adapting --binned_quality or skip this check with --ignore_binned_quality")
                } else if ( params.ignore_binned_quality && params.binned_quality && params.binned_quality.tokenize(',').size() < it.size() ) {
                    log.warn "Over all samples, ${it.size()} $it distinct quality scores were found. Quality scores might not be binned? The issue is ignored\n"
                } else if ( !params.ignore_binned_quality && !params.binned_quality && it.size() < 6 ) {
                    error("Over all samples, ${it.size()} $it distinct quality scores were found. Quality scores seem binned!\nConsider using --binned_quality or skip this check with --ignore_binned_quality")
                } else if ( params.ignore_binned_quality && !params.binned_quality && it.size() < 6 ) {
                    log.warn "Over all samples, ${it.size()} $it distinct quality scores were found. Quality scores seem binned!\nThe issue is ignored"
                }
            }
    }

    //find truncation values in case they are not supplied
    if ( find_truncation_values ) {
        TRUNCLEN ( DADA2_QUALITY1.out.tsv )
        ch_trunc = TRUNCLEN.out.trunc.toSortedList()
        //add one more warning or reminder that trunclenf and trunclenr were chosen automatically
        ch_trunc.subscribe { it ->
            if ( "${it[0][1]}".toInteger() + "${it[1][1]}".toInteger() <= 10 ) { log.warn "`--trunclenf` was set to ${it[0][1]} and `--trunclenr` to ${it[1][1]}, this is too low! Please either change `--trunc_qmin` (and `--trunc_rmin`), or set `--trunclenf` and `--trunclenr`." }
            else if ( "${it[0][1]}".toInteger() <= 10 ) { log.warn "`--trunclenf` was set to ${it[0][1]}, this is too low! Please either change `--trunc_qmin` (and `--trunc_rmin`), or set `--trunclenf` and `--trunclenr`." }
            else if ( "${it[1][1]}".toInteger() <= 10 ) { log.warn "`--trunclenr` was set to ${it[1][1]}, this is too low! Please either change `--trunc_qmin` (and `--trunc_rmin`), or set `--trunclenf` and `--trunclenr`." }
            else log.warn "Probably everything is fine, but this is a reminder that `--trunclenf` was set automatically to ${it[0][1]} and `--trunclenr` to ${it[1][1]}. If this doesnt seem reasonable, then please change `--trunc_qmin` (and `--trunc_rmin`), or set `--trunclenf` and `--trunclenr` directly."
        }
    } else {
        ch_trunc = channel.fromList( [['FW', trunclenf], ['RV', trunclenr]] ).toSortedList()
    }
    ch_trimmed_reads = ch_trimmed_reads.combine(ch_trunc)

    //filter reads
    DADA2_FILTNTRIM ( ch_trimmed_reads.dump(tag: 'into_filtntrim')  )

    //Filter empty files
    ch_dada2_filtntrim_results =
        DADA2_FILTNTRIM.out.reads_logs_args
            .join( SEQTK_SIZE ( DADA2_FILTNTRIM.out.reads_logs_args.map { meta, reads, _logs, _args -> [ meta, reads ] } ).size )
            .branch { _meta, _reads, _logs, _args, size ->
                failed: size.readLines()*.tokenize('\t')*.first()*.toLong().min() < params.min_read_counts
                passed: true
            }
    ch_dada2_filtntrim_results_passed = ch_dada2_filtntrim_results.passed.map { meta, reads, logs, args, _size -> [ meta, reads, logs, args ] }
    ch_dada2_filtntrim_results.failed
        .map { meta, _reads, _logs, _args, _size -> [ meta.id ] }
        .collect()
        .subscribe { it ->
            def samples = it.join("\n")
            if (params.ignore_failed_filtering) {
                log.warn "The following samples had too few reads (<$params.min_read_counts) after quality filtering with DADA2:\n$samples\nIgnoring failed samples and continue!\n"
            } else {
                error("The following samples had too few reads (<$params.min_read_counts) after quality filtering with DADA2:\n$samples\nPlease check settings related to quality filtering such as `--max_ee` (increase), `--trunc_qmin` (increase) or `--trunclenf`/`--trunclenr` (decrease). Ignore that samples using `--ignore_failed_filtering` or adjust the threshold with `--min_read_counts`.")
            }
        }

    // Break apart the reads and logs so that only the samples
    // which pass filtering are retained
    ch_dada2_filtntrim_reads_passed = ch_dada2_filtntrim_results_passed.map{ meta, reads, _logs, _args -> [meta, reads] }
    ch_dada2_filtntrim_logs_passed  = ch_dada2_filtntrim_results_passed.map{ meta, _reads, logs, _args -> [meta, logs] }
    ch_dada2_filtntrim_args_passed  = ch_dada2_filtntrim_results_passed.map{ _meta, _reads, _logs, args -> args }

    //plot post-processing, aggregated quality profile for forward and reverse reads separately
    if (single_end) {
        ch_all_preprocessed_reads =
            ch_dada2_filtntrim_reads_passed
                .map { _meta, reads -> [ reads ] }
                .collect()
                .map { reads -> [ "single_end", reads ] }
    } else {
        ch_all_preprocessed_fw =
            ch_dada2_filtntrim_reads_passed
                .map { _meta, reads -> [ reads[0] ] }
                .collect()
                .map { reads -> [ "FW", reads ] }
        ch_all_preprocessed_rv =
            ch_dada2_filtntrim_reads_passed
                .map { _meta, reads -> [ reads[1] ] }
                .collect()
                .map { reads -> [ "RV", reads ] }
        ch_all_preprocessed_reads = ch_all_preprocessed_fw.mix ( ch_all_preprocessed_rv )
    }

    ch_DADA2_QUALITY2_SVG = channel.empty()
    if ( !params.skip_dada_quality ) {
        DADA2_QUALITY2 ( ch_all_preprocessed_reads.dump(tag: 'into_dada2_quality2') )
        DADA2_QUALITY2.out.warning.subscribe { it -> if ( it.baseName.toString().startsWith("WARNING") ) log.warn it.baseName.toString().replace("WARNING ","DADA2_QUALITY2: ") }
        ch_DADA2_QUALITY2_SVG = DADA2_QUALITY2.out.svg
    }

    // group reads by sequencing run and region
    // 'groupTuple', 'size' or 'groupKey' should be used but to produce it we need to know how many elements to group but some can be lost here, so no way knowing before
    ch_filt_reads =
        ch_dada2_filtntrim_reads_passed
            .map {
                info, reads ->
                    def meta = info.subMap( info.keySet() - 'id' - 'sample' )
                    [ meta, reads, info.id, info.sample ] }
            .groupTuple(by: 0 )
            .map {
                info, reads, ids, samples ->
                    def meta = info + [id: ids.flatten().sort(), sample: samples.flatten().sort()]
                    [ meta, reads.flatten().sort() ] }

    //group logs by sequencing run and region
    //for 'groupTuple', 'size' or 'groupKey' should be used but to produce it we need to know how many elements to group but some can be lost here, so no way knowing before
    ch_filt_logs =
        ch_dada2_filtntrim_logs_passed
            .map {
                info, reads ->
                    def meta = info.subMap( info.keySet() - 'id' - 'sample' )
                    [ meta, reads, info.id, info.sample ] }
            .groupTuple(by: 0 )
            .map {
                info, reads, ids, samples ->
                    def meta = info + [id: ids.flatten().sort(), sample: samples.flatten().sort()]
                    [ meta, reads.flatten().sort() ] }

    emit:
    reads               = ch_filt_reads
    logs                = ch_filt_logs
    args                = ch_dada2_filtntrim_args_passed
    qc_svg              = ch_DADA2_QUALITY1_SVG.collect()
    qc_svg_preprocessed = ch_DADA2_QUALITY2_SVG.collect()
}
