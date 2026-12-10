//
// Subworkflow with functionality specific to the nf-core/ampliseq pipeline
//

/*
~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~
    IMPORT FUNCTIONS / MODULES / SUBWORKFLOWS
~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~
*/

include { UTILS_NFSCHEMA_PLUGIN     } from '../../nf-core/utils_nfschema_plugin'
include { paramsSummaryMap          } from 'plugin/nf-schema'
include { completionEmail           } from '../../nf-core/utils_nfcore_pipeline'
include { completionSummary         } from '../../nf-core/utils_nfcore_pipeline'
include { UTILS_NFCORE_PIPELINE     } from '../../nf-core/utils_nfcore_pipeline'
include { UTILS_NEXTFLOW_PIPELINE   } from '../../nf-core/utils_nextflow_pipeline'

/*
~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~
    SUBWORKFLOW TO INITIALISE PIPELINE
~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~
*/

workflow PIPELINE_INITIALISATION {

    take:
    version           // boolean: Display version and exit
    validate_params   // boolean: Boolean whether to validate parameters against the schema at runtime
    monochrome_logs   // boolean: Do not use coloured log outputs
    nextflow_cli_args //   array: List of positional nextflow CLI args
    outdir            //  string: The output directory where the results will be saved
    _input            //  string: Path to input samplesheet
    help              // boolean: Display help message and exit
    help_full         // boolean: Show the full help message
    show_hidden       // boolean: Show hidden parameters in the help message

    main:

    ch_versions = channel.empty()

    //
    // Build channels from self-contained parameters
    // (params only used to construct these channels; no other logic depends on how they're built)
    //
    if (params.metadata) {
        ch_metadata = channel.fromPath( params.metadata )
    } else { ch_metadata = channel.empty() }

    // report sources
    ch_report_template = channel.fromPath("${params.report_template}", checkIfExists: true)
    ch_report_css = channel.fromPath("${params.report_css}", checkIfExists: true)
    ch_report_logo = channel.fromPath("${params.report_logo}", checkIfExists: true)
    ch_report_abstract = params.report_abstract ? channel.fromPath(params.report_abstract) : []

    // Parse the --pplace_sheet file if present (may be overwritten later in AMPLISEQ based on --dada_ref_taxonomy)
    ch_pplace_sheet = channel.empty()
    if ( params.pplace_sheet ) {
        ch_pplace_sheet = channel.fromPath(params.pplace_sheet)
            .splitCsv(header: true)
            .map { it ->
                [
                    meta: [
                        id: it.target,
                        min_bitscore: it.min_bitscore
                    ],
                    data: [
                        alignmethod:    it.alignmethod  ?: 'clustalo',
                        hmm:            file(it.hmm,  checkIfExists: true),
                        extract_hmm:    it.extract_hmm,
                        refseqfile:     it.refseqfile   ? file(it.refseqfile,   checkIfExists: true) : [],
                        refphylogeny:   it.refphylogeny ? file(it.refphylogeny, checkIfExists: true) : [],
                        model:          it.model,
                        taxonomy:       it.taxonomy     ? file(it.taxonomy,     checkIfExists: true) : []
                    ]
                ]
            }
    }

    ch_expected_sequences = params.expected_sequences ? channel.fromPath( params.expected_sequences ) : channel.empty()
    ch_expected_abundances = params.expected_abundances ? channel.fromPath( params.expected_abundances ) : channel.empty()
    ch_expected_profile = params.expected_profile ? channel.fromPath( params.expected_profile ) : channel.empty()

    // Select metadata categories for diversity analysis & ancom, if explicitly specified
    if (params.metadata_category) {
        ch_metadata_category = channel.fromList(params.metadata_category.tokenize(','))
    } else { ch_metadata_category = channel.empty() }

    //
    // Print version and exit if required and dump pipeline parameters to JSON file
    //
    UTILS_NEXTFLOW_PIPELINE (
        version,
        true,
        outdir,
        workflow.profile.tokenize(',').intersect(['conda', 'mamba']).size() >= 1
    )

    //
    // Validate parameters and generate parameter summary to stdout
    //

    def before_text = ""
    def after_text = ""
    before_text = """
-\033[2m----------------------------------------------------\033[0m-
                                        \033[0;32m,--.\033[0;30m/\033[0;32m,-.\033[0m
\033[0;34m        ___     __   __   __   ___     \033[0;32m/,-._.--~\'\033[0m
\033[0;34m  |\\ | |__  __ /  ` /  \\ |__) |__         \033[0;33m}  {\033[0m
\033[0;34m  | \\| |       \\__, \\__/ |  \\ |___     \033[0;32m\\`-._,-`-,\033[0m
                                        \033[0;32m`._,._,\'\033[0m
\033[0;35m  nf-core/ampliseq ${workflow.manifest.version}\033[0m
-\033[2m----------------------------------------------------\033[0m-
"""
    after_text = """${workflow.manifest.doi ? "\n* The pipeline\n" : ""}${workflow.manifest.doi.tokenize(",").collect { doi -> "    https://doi.org/${doi.trim().replace('https://doi.org/','')}"}.join("\n")}${workflow.manifest.doi ? "\n" : ""}
* The nf-core framework
    https://doi.org/10.1038/s41587-020-0439-x

* Software dependencies
    https://github.com/nf-core/ampliseq/blob/master/CITATIONS.md
"""
    if (monochrome_logs) {
        before_text = before_text.replaceAll(/\033\[[0-9;]*m/, '')
    }

    command = "nextflow run ${workflow.manifest.name} -profile <docker/singularity/.../institute> --input samplesheet.csv --outdir <OUTDIR>"

    UTILS_NFSCHEMA_PLUGIN (
        workflow,
        validate_params,
        null,
        help,
        help_full,
        show_hidden,
        before_text,
        after_text,
        command,
        true
    )

    //
    // Check config provided to the pipeline
    //
    UTILS_NFCORE_PIPELINE (
        nextflow_cli_args
    )

    //
    // Custom validation for pipeline parameters
    //
    validateInputParameters()
    validateConsolidationRules()
    // Check that keys for reference databases are valid
    if ( params.dada_ref_taxonomy && !params.skip_taxonomy && !params.skip_dada_taxonomy ) {
        dadareftaxonomyExistsError()
    }
    if ( params.sintax_ref_taxonomy && !params.skip_taxonomy && !params.sintax_ref_tax_custom ) {
        sintaxreftaxonomyExistsError()
    }
    if ( params.vsearch_lca_ref_taxonomy && !params.skip_taxonomy && !params.vsearch_lca_ref_tax_custom ) {
        vsearchlcareftaxonomyExistsError()
    }
    if ( (params.qiime_ref_taxonomy || params.qiime_ref_tax_custom) && !params.skip_taxonomy && !params.qiime_classifier ) {
        qiimereftaxonomyExistsError()
    }
    if ( params.kraken2_ref_taxonomy  && !params.skip_taxonomy ) {
        kraken2reftaxonomyExistsError()
    }
    if ( params.sidle_ref_taxonomy && !params.skip_taxonomy ) {
        sidlereftaxonomyExistsError()
    }

    emit:
    versions             = ch_versions
    metadata             = ch_metadata             // channel: [ path(metadata) ] or empty
    report_template      = ch_report_template       // channel: [ path(report_template) ]
    report_css           = ch_report_css            // channel: [ path(report_css) ]
    report_logo          = ch_report_logo           // channel: [ path(report_logo) ]
    report_abstract      = ch_report_abstract       // channel: [ path(report_abstract) ] or []
    pplace_sheet         = ch_pplace_sheet          // channel: parsed pplace_sheet rows, or empty
    expected_sequences   = ch_expected_sequences    // channel: [ path(expected_sequences) ] or empty
    expected_abundances  = ch_expected_abundances   // channel: [ path(expected_abundances) ] or empty
    expected_profile     = ch_expected_profile      // channel: [ path(expected_profile) ] or empty
    metadata_category    = ch_metadata_category     // channel: tokenized metadata_category, or empty
}

/*
~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~
    SUBWORKFLOW FOR PIPELINE COMPLETION
~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~
*/

workflow PIPELINE_COMPLETION {

    take:
    email           //  string: email address
    email_on_fail   //  string: email address sent on pipeline failure
    plaintext_email // boolean: Send plain-text email instead of HTML
    outdir          //    path: Path to output directory where results will be published
    monochrome_logs // boolean: Disable ANSI colour codes in log output
    multiqc_report  //  string: Path to MultiQC report

    main:
    summary_params = paramsSummaryMap(workflow, parameters_schema: "nextflow_schema.json")
    def multiqc_reports = multiqc_report.toList()

    //
    // Completion email and summary
    //
    workflow.onComplete {
        if (email || email_on_fail) {
            completionEmail(
                summary_params,
                email,
                email_on_fail,
                plaintext_email,
                outdir,
                monochrome_logs,
                multiqc_reports.isBound() ? multiqc_reports.getVal() : [],
            )
        }

        completionSummary(monochrome_logs)
    }

    workflow.onError {
        log.error "Pipeline failed. Please refer to troubleshooting docs for common issues: https://nf-co.re/docs/running/troubleshooting"
    }
}

/*
~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~
    FUNCTIONS
~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~
*/
//
// Check and validate pipeline parameters
//
def validateInputParameters() {
    if ( !params.multiregion && !params.input_fasta && (!params.primer_fwd || !params.primer_rev) && !params.skip_cutadapt ) {
        error("Incompatible parameters: `--primer_fwd` and `--primer_rev` are required for primer trimming. If primer trimming is not needed, use `--skip_cutadapt`.")
    }

    if ( params.binned_quality && params.sequencing_type == "pacbio" ) {
        error("Incompatible parameters: `--binned_quality` and `--sequencing_type pacbio` are both used, but only one is allowed. When the data has binned quality scores, use `--binned_quality` instead of `--sequencing_type pacbio`.")
    }

    def use_savont = params.asv_calling == "savont" || ( params.asv_calling == "auto" && params.sequencing_type == "nanopore" )

    if ( params.sample_inference == "pseudo" && use_savont ) {
        error("Incompatible parameters: `--sample_inference pseudo` and Savont are incompatible. Use `--sample_inference independent` or `--sample_inference pooled` (default) with Savont (default for `--sequencing_type nanopore`).")
    }

    if ( use_savont && params.sequencing_type == "illumina_pe" ) {
        error("Incompatible parameters: Savont (`--asv_calling savont`) requires single end data, but `--sequencing_type illumina_pe` is used. Use `--asv_calling dada2` or `--asv_calling auto` for paired end data.")
    }

    if ( use_savont && params.multiregion ) {
        error("Incompatible parameters: Multiple region analysis with `--multiregion` requires DADA2, but Savont is used (default for `--sequencing_type nanopore`). Use `--asv_calling dada2`.")
    }

    if ( params.sequencing_type in ["nanopore","pacbio","iontorrent","illumina_se"] ) {
        if (params.trunclenr) { log.warn "Unused parameter: `--trunclenr` is ignored because the data is single end." }
    } else if (params.trunclenf && !params.trunclenr) {
        error("Invalid command: `--trunclenf` is set, but `--trunclenr` is not. Either both parameters `--trunclenf` and `--trunclenr` must be set or none.")
    } else if (!params.trunclenf && params.trunclenr) {
        error("Invalid command: `--trunclenr` is set, but `--trunclenf` is not. Either both parameters `--trunclenf` and `--trunclenr` must be set or none.")
    }

    if (params.double_primer && params.retain_untrimmed) {
        error("Incompatible parameters `--double_primer` and `--retain_untrimmed` cannot be set at the same time.")
    }

    if ( params.min_len_asv && params.max_len_asv && (params.min_len_asv > params.max_len_asv) ) {
        error("Incompatible parameters: `--min_len_asv` may not be greater than `--max_len_asv`.")
    }

    if ( params.skip_dada_quality && (params.trunclenf == null || params.trunclenr == null) ) {
        error("Incompatible parameters: `--skip_dada_quality` may not be used without setting `--trunclenf` and `--trunclenr`.")
    }

    if ( params.expected_abundances && !params.expected_sequences ) {
        error("Missing parameter: `--expected_abundances` requires `--expected_sequences`, to which the abundances refer.")
    }

    if ( params.expected_profile && ( params.skip_taxonomy || params.skip_qiime || params.skip_qiime_downstream || params.skip_abundance_tables ) ) {
        error("Incompatible parameters: `--expected_profile` is compared to the taxonomic abundance tables of QIIME2, which are not produced with `--skip_taxonomy`, `--skip_qiime`, `--skip_qiime_downstream` or `--skip_abundance_tables`.")
    }

    if (params.tax_agglom_min > params.tax_agglom_max) {
        error("Incompatible parameters: `--tax_agglom_min` may not be greater than `--tax_agglom_max`.")
    }

    if (!params.dada_ref_tax_custom && params.dada_ref_tax_custom_sp) {
        error("Incompatible parameters: `--dada_ref_tax_custom_sp` requires `--dada_ref_tax_custom`.")
    }

    if (params.dada_ref_tax_custom && !params.dada_ref_tax_custom_sp && !params.skip_dada_addspecies) {
        error("Incompatible parameters: Either `--skip_dada_addspecies` or `--dada_ref_tax_custom_sp` is additionally required to `--dada_ref_tax_custom`.")
    }

    // --dada_ref_tax_custom silently takes priority over every database in --dada_ref_taxonomy;
    // warn even when the latter is at its default, which would otherwise have to be hardcoded here
    if (params.dada_ref_tax_custom && params.dada_ref_taxonomy) {
        log.warn "`--dada_ref_taxonomy` was also given, but `--dada_ref_tax_custom` takes priority -- `--dada_ref_taxonomy` (including every database listed in it, if a comma-separated list) will be ignored entirely."
    }

    if (params.consolidate_taxonomies in ['most-specific', 'score']) {
        // --dada_ref_tax_custom always yields a single "user" database
        def n_dada_dbs = (params.skip_taxonomy || params.skip_dada_taxonomy) ? 0 :
                params.dada_ref_tax_custom ? 1 :
                        params.dada_ref_taxonomy ? params.dada_ref_taxonomy.tokenize(',').size() : 0
        def n_other_classifiers = [ params.sintax_ref_taxonomy || params.sintax_ref_tax_custom, params.vsearch_lca_ref_taxonomy || params.vsearch_lca_ref_tax_custom ].count { on -> on && !params.skip_taxonomy }
        def n_classifiers = (n_dada_dbs > 0 ? 1 : 0) + n_other_classifiers
        def consolidates_classifiers = params.consolidate_taxonomies == 'most-specific' && n_classifiers > 1
        if (n_dada_dbs <= 1 && !consolidates_classifiers) {
            def few_classifiers = params.consolidate_taxonomies == 'most-specific' ? " and fewer than two of DADA2, SINTAX and VSEARCH-LCA are run" : ""
            log.warn "`--consolidate_taxonomies` was given, but `--dada_ref_taxonomy` lists at most one database${few_classifiers} -- there is nothing to consolidate, this option has no effect."
        }
        if (params.consolidate_taxonomies == 'score' && n_other_classifiers > 0) {
            log.warn "`--consolidate_taxonomies score` only compares DADA2 databases, the SINTAX and VSEARCH-LCA results are not part of the consolidation. Use `most-specific` to consolidate across classifiers."
        }
        def unconsolidated = [
            (params.kraken2_ref_taxonomy || params.kraken2_ref_tax_custom) && !params.skip_taxonomy ? "Kraken2" : null,
            (params.qiime_ref_taxonomy || params.qiime_ref_tax_custom) && !params.skip_taxonomy && !params.skip_qiime ? "QIIME2" : null
        ].findAll { name -> name }
        if ((n_dada_dbs > 1 || consolidates_classifiers) && unconsolidated) {
            log.warn "${unconsolidated.join(' and ')} taxonomy is not part of the consolidation and is reported separately."
        }
    }

    if (params.pplace_tree) {
        if (!params.pplace_aln) {
            error("Missing parameter: Phylogenetic placement requires in addition to `--pplace_tree` also `--pplace_aln`.")
        }
        if (!params.pplace_model) {
            error("Missing parameter: Phylogenetic placement requires in addition to `--pplace_tree` also `--pplace_model`.")
        }
    }

    if ( (!params.primer_fwd || !params.primer_rev) && (params.qiime_ref_taxonomy || params.qiime_ref_tax_custom) && !params.skip_qiime && !params.skip_taxonomy ) {
        error("Incompatible parameters: `--primer_fwd` and `--primer_rev` are required for cutting the QIIME2 reference database to the amplicon sequences. Please specify primers or do not use `--qiime_ref_taxonomy`.")
    }

    if ( (!params.primer_fwd || !params.primer_rev) && params.cut_dada_ref_taxonomy && !params.skip_taxonomy ) {
        error("Incompatible parameters: `--primer_fwd` and `--primer_rev` are required for cutting the DADA2 reference database to the amplicon sequences. Please specify primers or do not use `--cut_dada_ref_taxonomy`.")
    }

    if ((params.qiime_ref_taxonomy || params.qiime_ref_tax_custom) && params.qiime_classifier) {
        error("Incompatible parameters: `--qiime_ref_taxonomy` and `--qiime_ref_tax_custom` will produce a classifier but `--qiime_classifier` points to a precomputed classifier, therefore, only use one of those.")
    }

    if (params.kraken2_ref_tax_custom && !params.kraken2_assign_taxlevels ) {
        error("Missing parameter: Taxonomic classification with a user provided database via `--kraken2_ref_tax_custom` requires `--kraken2_assign_taxlevels`")
    }

    if (params.sintax_ref_taxonomy && params.sintax_ref_tax_custom) {
        error("Incompatible parameters: `--sintax_ref_taxonomy` and `--sintax_ref_tax_custom` cannot be used together.")
    }

    if (params.vsearch_lca_ref_taxonomy && params.vsearch_lca_ref_tax_custom) {
        error("Incompatible parameters: `--vsearch_lca_ref_taxonomy` and `--vsearch_lca_ref_tax_custom` cannot be used together.")
    }

    if (params.sintax_ref_tax_custom && !params.skip_taxonomy && !params.sintax_assign_taxlevels) {
        error("Missing parameter: Taxonomic classification with `--sintax_ref_tax_custom` requires `--sintax_assign_taxlevels` (comma-separated taxonomic ranks matching the reference database labels).")
    }

    if (params.vsearch_lca_ref_tax_custom && !params.skip_taxonomy && !params.vsearch_lca_assign_taxlevels) {
        error("Missing parameter: Taxonomic classification with `--vsearch_lca_ref_tax_custom` requires `--vsearch_lca_assign_taxlevels` (comma-separated taxonomic ranks matching the reference database labels).")
    }

    if (params.filter_ssu && params.skip_barrnap) {
        error("Incompatible parameters: `--filter_ssu` cannot be used with `--skip_barrnap` because filtering for SSU's depends on barrnap.")
    }

    if (params.addsh && params.dada_ref_taxonomy) {
        // addsh runs once per listed database, so every one of them needs SH lookup files, not just the first
        def dadaDatabases = params.consolidate_taxonomies == 'driver' && params.consolidation_rules ?
            consolidationSources(parseConsolidationRules(params.consolidation_rules)).findAll { source -> source.classifier == 'DADA2' }*.database :
            params.dada_ref_taxonomy.tokenize(',')*.trim()
        def missingSh = dadaDatabases.findAll { db -> params.dada_ref_databases.containsKey(db) && !params.dada_ref_databases[db]["shfile"] }
        if ( missingSh ) {
            def validDBs = ""
            params.dada_ref_databases.keySet().each { db ->
                if (params.dada_ref_databases[db]["shfile"]) {
                    validDBs += " " + db
                }
            }
            error("Species hypothesis (SH) lookup files are not available for `--dada_ref_taxonomy` database(s): ${missingSh.join(', ')}. This currently includes `glosed`. The option `--addsh` can only be used with databases that provide precomputed SH lookup files (currently UNITE reference databases):\n" + validDBs + ".")
        }
    }

    if (params.addsh && params.cut_its == "none") {
        log.warn "Adding UNITE species hypothesis (SH) assignments is only feasible for ITS sequences. Please use option `--cut_its` to find ITS regions in the ASV sequences, unless the given sequences are already cut to the ITS region.\n"
    }

    // Error message for incompatible combination of --orf_start and --orf_end
    if ( params.orf_end && ( ( ( params.orf_end + 1 ) - params.orf_start ) % 3 != 0 ) ) {
        error("Incompatible parameters: The difference of  `--orf_end` and `--orf_start` must be a multiple of 3.")
    }

    // When multi-region analysis is used, some parameter combinations are required or not allowed:
    if ( params.multiregion ) {
        if ( !params.sidle_ref_taxonomy && !params.sidle_ref_tree_custom ) {
            log.warn "Missing parameter: Either use `--sidle_ref_taxonomy` or `--sidle_ref_tree_custom` to perform diversity analysis"
        }
        if ( !params.sidle_ref_taxonomy && !params.sidle_ref_aln_custom ) {
            log.warn "Missing parameter: Either use `--sidle_ref_taxonomy` or `--sidle_ref_aln_custom` to reconstruct sequences/fragments and with `--sidle_ref_tree_custom` the phylogenetic tree"
        }
        if ( !params.sidle_ref_taxonomy && ( !params.sidle_ref_tax_custom || !params.sidle_ref_seq_custom ) ) {
            error("Missing parameter: Either use `--sidle_ref_taxonomy` or `--sidle_ref_tax_custom` and `--sidle_ref_seq_custom`")
        }
        if ( (params.dada_ref_tax_custom || params.dada_ref_taxonomy) && !params.skip_dada_taxonomy ) {
            error("Incompatible parameters: Multiple region analysis with `--multiregion` does not work with `--dada_ref_tax_custom`, `--dada_ref_taxonomy`")
        }
        if ( params.cut_its != "none" ) {
            error("Incompatible parameters: Multiple region analysis with `--multiregion` does not work with `--cut_its`")
        }
        if ( params.vsearch_cluster || params.filter_ssu || params.min_len_asv || params.max_len_asv || params.filter_codons ) {
            log.warn "Incompatible parameters: Multiple region analysis with `--multiregion` ignores any of `--vsearch_cluster`, `--filter_ssu`, `--min_len_asv`, `--max_len_asv`, `--filter_codons`, `--cut_its`"
        }
    }

    //
    // Verify that all database files with identical dbversions are unique
    //

    // Verify that all database entries have "dbversion" fields
    def requiredFields = ['title', 'file', 'citation', 'fmtscript', 'dbversion']
    def errors = []

    // Iterate through all params entries
    params.each { key, value ->
        if (value instanceof Map) {
            // Iterate through each entry in the map
            value.each { dbKey, dbEntry ->
                if (dbEntry instanceof Map) {
                    // Check for missing required fields
                    def missingFields = requiredFields.findAll { field ->
                        !dbEntry.containsKey(field) || dbEntry[field] == null
                    }
                    if (missingFields) {
                        errors.add("   - params.${key}[${dbKey}]: Missing required fields: ${missingFields.join(', ')}")
                    }
                }
            }
        }
    }
    // Report errors
    if (errors) {
        log.error("Reference database validation failed:\n" + errors.join("\n"))
        error("Missing fields in reference database definitions.")
    }

    // Collect all files from all database sections
    def allFiles = [:]
    params.each { sectionName, sectionValue ->
        // Check if this section contains database configurations (nested maps with 'file' key)
        if (sectionValue instanceof Map && sectionValue.any { it -> it.value instanceof Map && it.value.containsKey('file') }) {
            sectionValue.each { dbKey, dbConfig ->
                if (dbConfig.containsKey('file')) {
                    dbConfig.file.each { fileUrl ->
                        def fileName = fileUrl.split('/')[-1]
                        if (!allFiles.containsKey(fileName)) {
                            allFiles[fileName] = []
                        }
                        allFiles[fileName] << [
                            "section": sectionName,
                            "key": dbKey,
                            "dbversion": dbConfig.dbversion
                        ]
                    }
                }
            }
        }
    }
    // Validate: files should be unique, unless they belong to the same database 'file'
    def validationPassed = true
    def failed_duplication = []
    def passed_duplication = []
    allFiles.each { fileName, occurrences ->
        if (occurrences.size() > 1) {
            // Check if all occurrences have the same dbversion
            def uniqueCateggory = occurrences.collect { it -> it.dbversion }.unique()

            if (uniqueCateggory.size() > 1) {
                validationPassed = false
                failed_duplication << "File '${fileName}' is used by different databases:\n" +
                    occurrences.collect { it -> "  - ${it.section}['${it.key}']: ${it.dbversion}" }.join("\n")
            } else {
                // This is allowed: same database 'file' under different keys
                passed_duplication << "  - File '${fileName}' with multiple keys: " +
                    occurrences.collect { it -> "${it.section}['${it.key}']" }.join(", ")
            }
        }
    }
    // Report in case the validation failed
    if (!validationPassed) {
        log.error( "Validation failed!\nDuplicated database files with same database dbversion:\n" + passed_duplication.join("\n") + "\nDuplicate database files across different database dbversions detected:\n" + failed_duplication.join("\n\n") )
        error("Duplicate files across different databases detected")
    }
}

//
// Prepare complement sequence - ultimately to make reverse complement primers
// Complement table taken from http://arep.med.harvard.edu/labgc/adnan/projects/Utilities/revcomp.html
def makeComplement(seq) {
    def complements = [ A:'T', T:'A', U:'A', G:'C', C:'G', Y:'R', R:'Y', S:'S', W:'W', K:'M', M:'K', B:'V', D:'H', H:'D', V:'B', N:'N' ]
    def comp = seq.toUpperCase().collect { base -> complements[ base ] ?: 'X' }.join()
    return comp
}

//
// Rules table of --consolidate_taxonomies driver: the name of a preset in assets/consolidation_rules/, or a path
//
def consolidationRulesFile(String rules) {
    def preset = file("${workflow.projectDir}/assets/consolidation_rules/${rules}.csv")
    return preset.exists() ? preset : file(rules, checkIfExists: true)
}

def consolidationRulesFields(String line) {
    return line.split(',', -1).collect { field -> field.trim().replaceAll(/^"|"$/, '').trim() }
}

//
// Rows [driver, rank, taxon, target] of the rules table, in file order
//
def parseConsolidationRules(String rules) {
    // a BOM or quotes around fields come from spreadsheet exports
    def lines = consolidationRulesFile(rules).readLines().collect { line -> line.replace('\uFEFF', '') }.findAll { line -> line.trim() }
    if (!lines || consolidationRulesFields(lines[0]) != ['driver', 'rank', 'taxon', 'target']) {
        error("Invalid rules table `--consolidation_rules ${rules}`: the first line must be the header `driver,rank,taxon,target`.")
    }
    return lines.drop(1).withIndex().collect { line, i ->
        def fields = consolidationRulesFields(line)
        if (fields.size() != 4) {
            error("Invalid rules table `--consolidation_rules ${rules}`: row ${i + 1} has ${fields.size()} columns, expected 4 (`driver,rank,taxon,target`).")
        }
        [driver: fields[0], rank: fields[1], taxon: fields[2], target: fields[3]]
    }
}

//
// A bare name is a DADA2 database, otherwise CLASSIFIER:database
//
def consolidationSource(String name) {
    def parts = name.contains(':') ? name.split(':', 2) as List : ['DADA2', name]
    return [classifier: parts[0], database: parts[1]]
}

//
// Every classifier and database of the table, the driver first
//
def consolidationSources(List rules) {
    return ([rules[0].driver] + rules*.target).collect { name -> consolidationSource(name) }.unique()
}

//
// Taxonomic levels of a classifier and database, as its taxonomy table has them
//
def consolidationTaxlevels(Map source) {
    def databases = [DADA2: params.dada_ref_databases, SINTAX: params.sintax_ref_databases, 'VSEARCH-LCA': params.vsearch_lca_ref_databases][source.classifier]
    def own = source.classifier == 'DADA2' && params.dada_assign_taxlevels ? params.dada_assign_taxlevels : databases[source.database]["taxlevels"]
    return own ?: "Kingdom,Phylum,Class,Order,Family,Genus,Species"
}

//
// Database keys of the DADA2, SINTAX and VSEARCH-LCA classifiers: the parameters, or the rules table if there is one
//
def referenceTaxonomies() {
    if (params.consolidate_taxonomies != 'driver') {
        return [dada: params.dada_ref_taxonomy, sintax: params.sintax_ref_taxonomy, vsearch_lca: params.vsearch_lca_ref_taxonomy]
    }
    def sources = consolidationSources(parseConsolidationRules(params.consolidation_rules))
    return [
        dada:        sources.findAll { source -> source.classifier == 'DADA2' }*.database.join(','),
        sintax:      sources.find { source -> source.classifier == 'SINTAX' }?.database,
        vsearch_lca: sources.find { source -> source.classifier == 'VSEARCH-LCA' }?.database
    ]
}

def consolidationRulesError(String message) {
    error("Invalid rules table `--consolidation_rules ${params.consolidation_rules}`: ${message}")
}

//
// Check --consolidation_rules and its combination with other parameters
//
def validateConsolidationRules() {
    if (params.consolidate_taxonomies != 'driver') {
        if (params.consolidation_rules) {
            log.warn "`--consolidation_rules` was given, but it is only used with `--consolidate_taxonomies driver` -- ignored."
        }
        return
    }
    if (!params.consolidation_rules) {
        error("Missing parameter: `--consolidate_taxonomies driver` requires `--consolidation_rules`, the name of a preset in `assets/consolidation_rules/` or the path to a rules table.")
    }
    def rules = parseConsolidationRules(params.consolidation_rules)
    if (!rules) {
        consolidationRulesError("it has no rows.")
    }
    if (rules.collect { rule -> consolidationSource(rule.driver) }.unique().size() > 1) {
        consolidationRulesError("it names more than one driver (${rules*.driver.unique().join(', ')}). Only one driver per table is supported.")
    }
    rules.eachWithIndex { rule, i ->
        if (!rule.driver || !rule.target) {
            consolidationRulesError("row ${i + 1} has an empty driver or target.")
        }
        if (!rule.rank != !rule.taxon) {
            consolidationRulesError("row ${i + 1} needs both rank and taxon, or neither to match every ASV.")
        }
    }

    def sources = consolidationSources(rules)
    def databases = [DADA2: params.dada_ref_databases, SINTAX: params.sintax_ref_databases, 'VSEARCH-LCA': params.vsearch_lca_ref_databases]
    sources.each { source ->
        if (!databases.containsKey(source.classifier)) {
            consolidationRulesError("`${source.classifier}:${source.database}` has an unsupported classifier. Use a bare database name for DADA2, `SINTAX:<database>` or `VSEARCH-LCA:<database>`.")
        }
        if (!databases[source.classifier].containsKey(source.database)) {
            consolidationRulesError("${source.classifier} reference database '${source.database}' not found in any config file provided to the pipeline.")
        }
    }
    ['SINTAX', 'VSEARCH-LCA'].each { classifier ->
        def used = sources.findAll { source -> source.classifier == classifier }*.database
        if (used.size() > 1) {
            consolidationRulesError("it uses more than one ${classifier} database (${used.join(', ')}). Only one is supported.")
        }
    }
    if (!sources.any { source -> source.classifier == 'DADA2' }) {
        consolidationRulesError("it uses no DADA2 database. At least one is required.")
    }

    def levels = consolidationTaxlevels(sources[0]).tokenize(',')*.trim()
    rules.findAll { rule -> rule.rank && !(rule.rank in levels) }.each { rule ->
        consolidationRulesError("rank '${rule.rank}' is not among the taxonomic levels of the driver ${rules[0].driver} (${levels.join(', ')}).")
    }

    if (params.skip_taxonomy || params.skip_dada_taxonomy) {
        error("Incompatible parameters: `--consolidate_taxonomies driver` needs DADA2 taxonomy, but `--skip_taxonomy` or `--skip_dada_taxonomy` is used.")
    }
    if (params.dada_ref_tax_custom || params.sintax_ref_tax_custom || params.vsearch_lca_ref_tax_custom) {
        error("Incompatible parameters: `--consolidate_taxonomies driver` does not work with `--dada_ref_tax_custom`, `--sintax_ref_tax_custom` or `--vsearch_lca_ref_tax_custom`, the databases are chosen by the rules table.")
    }

    // --dada_ref_taxonomy has a default, so only a value on the command line counts as given
    def tableDada = sources.findAll { source -> source.classifier == 'DADA2' }*.database as Set
    def givenDada = params.dada_ref_taxonomy && workflow.commandLine.contains('--dada_ref_taxonomy') ? params.dada_ref_taxonomy.tokenize(',')*.trim() as Set : tableDada
    if (givenDada != tableDada) {
        error("Incompatible parameters: `--dada_ref_taxonomy ${params.dada_ref_taxonomy}` contradicts the DADA2 databases of the rules table (${tableDada.join(', ')}). With `--consolidate_taxonomies driver` the table decides the databases: leave `--dada_ref_taxonomy` out.")
    }
    [['SINTAX', 'sintax_ref_taxonomy'], ['VSEARCH-LCA', 'vsearch_lca_ref_taxonomy']].each { classifier, param ->
        def tableDb = sources.find { source -> source.classifier == classifier }?.database
        if (params[param] && params[param] != tableDb) {
            error("Incompatible parameters: `--${param} ${params[param]}` contradicts the rules table, which uses ${tableDb ? "${classifier}:${tableDb}" : "no ${classifier} database"}. With `--consolidate_taxonomies driver` the table decides the databases: leave `--${param}` out.")
        }
    }
}

//
// Exit pipeline if incorrect --dada_ref_taxonomy key provided
//
def dadareftaxonomyExistsError() {
    if (params.dada_ref_databases && params.dada_ref_taxonomy) {
        // --dada_ref_taxonomy accepts a comma-separated list of databases; every listed one must exist
        def dbKeys = params.dada_ref_taxonomy.tokenize(',')*.trim()
        def invalidKeys = dbKeys.findAll { db -> !params.dada_ref_databases.containsKey(db) }
        if (invalidKeys) {
            def error_string = "=============================================================================\n" +
                "  DADA2 reference database(s) '${invalidKeys.join("', '")}' not found in any config file provided to the pipeline.\n" +
                "  Currently, the available reference taxonomy keys for `--dada_ref_taxonomy` are:\n" +
                "  ${params.dada_ref_databases.keySet().join(", ")}\n" +
                "==================================================================================="
            error(error_string)
        }

        // Two listed keys that resolve to the exact same underlying reference files (e.g. an alias
        // like `gtdb` and its pinned equivalent `gtdb=R11-RS232`) would otherwise silently drop one
        // of them downstream instead of failing -- reject this explicitly instead.
        def filesToKeys = [:]
        dbKeys.each { db ->
            def files = params.dada_ref_databases[db]["file"]
            filesToKeys[files] = (filesToKeys[files] ?: []) + db
        }
        def collisions = filesToKeys.values().findAll { it.size() > 1 }
        if (collisions) {
            error("Incompatible parameters: `--dada_ref_taxonomy` lists databases that resolve to the exact same reference files, which is redundant: " +
                collisions.collect { "'${it.join("', '")}'" }.join(", ") + ". List each database only once.")
        }
    }
}

//
// Exit pipeline if incorrect --sintax_ref_taxonomy key provided
//
def sintaxreftaxonomyExistsError() {
    if (params.sintax_ref_databases && params.sintax_ref_taxonomy && !params.sintax_ref_databases.containsKey(params.sintax_ref_taxonomy)) {
        def error_string = "=============================================================================\n" +
            "  SINTAX reference database '${params.sintax_ref_taxonomy}' not found in any config file provided to the pipeline.\n" +
            "  Currently, the available reference taxonomy keys for `--sintax_ref_taxonomy` are:\n" +
            "  ${params.sintax_ref_databases.keySet().join(", ")}\n" +
            "==================================================================================="
        error(error_string)
    }
}

//
// Exit pipeline if incorrect --vsearch_lca_ref_taxonomy key provided
//
def vsearchlcareftaxonomyExistsError() {
    if (params.vsearch_lca_ref_databases && params.vsearch_lca_ref_taxonomy && !params.vsearch_lca_ref_databases.containsKey(params.vsearch_lca_ref_taxonomy)) {
        def error_string = "=============================================================================\n" +
            "  VSEARCH LCA reference database '${params.vsearch_lca_ref_taxonomy}' not found in any config file provided to the pipeline.\n" +
            "  Currently, the available reference taxonomy keys for `--vsearch_lca_ref_taxonomy` are:\n" +
            "  ${params.vsearch_lca_ref_databases.keySet().join(", ")}\n" +
            "==================================================================================="
        error(error_string)
    }
}

//
// Exit pipeline if incorrect --qiime_ref_taxonomy key provided
//
def qiimereftaxonomyExistsError() {
    if (params.qiime_ref_databases && params.qiime_ref_taxonomy && !params.qiime_ref_databases.containsKey(params.qiime_ref_taxonomy)) {
        def error_string = "=============================================================================\n" +
            "  QIIME2 reference database '${params.qiime_ref_taxonomy}' not found in any config file provided to the pipeline.\n" +
            "  Currently, the available reference taxonomy keys for `--qiime_ref_taxonomy` are:\n" +
            "  ${params.qiime_ref_databases.keySet().join(", ")}\n" +
            "==================================================================================="
        error(error_string)
    }
}

//
// Exit pipeline if incorrect --kraken2_ref_taxonomy key provided
//
def kraken2reftaxonomyExistsError() {
    if (params.kraken2_ref_databases && params.kraken2_ref_taxonomy && !params.kraken2_ref_databases.containsKey(params.kraken2_ref_taxonomy)) {
        def error_string = "=============================================================================\n" +
            "  Kraken2 reference database '${params.kraken2_ref_taxonomy}' not found in any config file provided to the pipeline.\n" +
            "  Currently, the available reference taxonomy keys for `--kraken2_ref_taxonomy` are:\n" +
            "  ${params.kraken2_ref_databases.keySet().join(", ")}\n" +
            "==================================================================================="
        error(error_string)
    }
}

//
// Exit pipeline if incorrect --sidle_ref_taxonomy key provided
//
def sidlereftaxonomyExistsError() {
    if (params.sidle_ref_databases && params.sidle_ref_taxonomy && !params.sidle_ref_databases.containsKey(params.sidle_ref_taxonomy)) {
        def error_string = "=============================================================================\n" +
            "  Sidle reference database '${params.sidle_ref_taxonomy}' not found in any config file provided to the pipeline.\n" +
            "  Currently, the available reference taxonomy keys for `--sidle_ref_taxonomy` are:\n" +
            "  ${params.sidle_ref_databases.keySet().join(", ")}\n" +
            "==================================================================================="
        error(error_string)
    }
}
//
// Validate channels from input samplesheet
//
def validateInputSamplesheet(input) {
    def (metas, fastqs) = input[1..2]

    // Check that multiple runs of the same sample are of the same datatype i.e. single-end / paired-end
    def endedness_ok = metas.collect{ it -> it.single_end }.unique().size == 1
    if (!endedness_ok) {
        error("Please check input samplesheet -> Multiple runs of a sample must be of the same datatype i.e. single-end or paired-end: ${metas[0].id}")
    }

    return [ metas[0], fastqs ]
}

//
// Generate methods description for MultiQC
//
def toolCitationText() {
    // nf-core: Optionally add in-text citation tools to this list.
    // Can use ternary operators to dynamically construct based conditions, e.g. params["run_xyz"] ? "Tool (Foo et al. 2023)" : "",
    // Uncomment function in methodsDescriptionText to render in MultiQC report
    def citation_text = [
            "Tools used in the workflow included:",
            "FastQC (Andrews 2010),",
            "MultiQC (Ewels et al. 2016)",
            "."
        ].join(' ').trim()

    return citation_text
}

def toolBibliographyText() {
    // nf-core: Optionally add bibliographic entries to this list.
    // Can use ternary operators to dynamically construct based conditions, e.g. params["run_xyz"] ? "<li>Author (2023) Pub name, Journal, DOI</li>" : "",
    // Uncomment function in methodsDescriptionText to render in MultiQC report
    def reference_text = [
            "<li>Andrews S, (2010) FastQC, URL: https://www.bioinformatics.babraham.ac.uk/projects/fastqc/).</li>",
            "<li>Ewels, P., Magnusson, M., Lundin, S., & Käller, M. (2016). MultiQC: summarize analysis results for multiple tools and samples in a single report. Bioinformatics , 32(19), 3047–3048. doi: /10.1093/bioinformatics/btw354</li>"
        ].join(' ').trim()

    return reference_text
}

def methodsDescriptionText(mqc_methods_yaml) {
    // Convert  to a named map so can be used as with familiar NXF ${workflow} variable syntax in the MultiQC YML file
    def meta = [:]
    meta.workflow = workflow.toMap()
    meta["manifest_map"] = workflow.manifest.toMap()

    // Pipeline DOI
    if (meta.manifest_map.doi) {
        // Using a loop to handle multiple DOIs
        // Removing `https://doi.org/` to handle pipelines using DOIs vs DOI resolvers
        // Removing ` ` since the manifest.doi is a string and not a proper list
        def temp_doi_ref = ""
        def manifest_doi = meta.manifest_map.doi.tokenize(",")
        manifest_doi.each { doi_ref ->
            temp_doi_ref += "(doi: <a href=\'https://doi.org/${doi_ref.replace("https://doi.org/", "").replace(" ", "")}\'>${doi_ref.replace("https://doi.org/", "").replace(" ", "")}</a>), "
        }
        meta["doi_text"] = temp_doi_ref.substring(0, temp_doi_ref.length() - 2)
    } else meta["doi_text"] = ""
    meta["nodoi_text"] = meta.manifest_map.doi ? "" : "<li>If available, make sure to update the text to include the Zenodo DOI of version of the pipeline used. </li>"

    // Tool references
    meta["tool_citations"] = ""
    meta["tool_bibliography"] = ""

    // nf-core: Only uncomment below if logic in toolCitationText/toolBibliographyText has been filled!
    // meta["tool_citations"] = toolCitationText().replaceAll(", \\.", ".").replaceAll("\\. \\.", ".").replaceAll(", \\.", ".")
    // meta["tool_bibliography"] = toolBibliographyText()


    def methods_text = mqc_methods_yaml.text

    def engine =  new groovy.text.SimpleTemplateEngine()
    def description_html = engine.createTemplate(methods_text).make(meta)

    return description_html.toString()
}
