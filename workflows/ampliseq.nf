/*
~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~
    IMPORT MODULES / SUBWORKFLOWS / FUNCTIONS
~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~
*/

//
// MODULE & SUBWORKFLOW: Installed directly from nf-core/modules & nf-core/subworkflows
//

include { FASTQC                                        } from '../modules/nf-core/fastqc/main'
include { PORECHOP_ABI                                  } from '../modules/nf-core/porechop/abi/main'
include { CHOPPER                                       } from '../modules/nf-core/chopper/main'
include { MULTIQC                                       } from '../modules/nf-core/multiqc/main'
include { VSEARCH_CLUSTER                               } from '../modules/nf-core/vsearch/cluster/main'
include { FASTA_HMMSEARCH_RANK_FASTAS                   } from '../subworkflows/nf-core/fasta_hmmsearch_rank_fastas'
include { FASTA_NEWICK_EPANG_GAPPA as PPLACE_STANDARD   } from '../subworkflows/nf-core/fasta_newick_epang_gappa/main'
include { FASTA_NEWICK_EPANG_GAPPA as PPLACE_SHEET      } from '../subworkflows/nf-core/fasta_newick_epang_gappa/main'

//
// MODULE: Installed directly from nf-core/modules
//

include { DOWNLOAD_REFERENCE as DOWNLOAD_REFERENCE_DADA       } from '../modules/local/download_reference/main'
include { DOWNLOAD_REFERENCE as DOWNLOAD_REFERENCE_SINTAX     } from '../modules/local/download_reference/main'
include { DOWNLOAD_REFERENCE as DOWNLOAD_REFERENCE_VSEARCH_LCA } from '../modules/local/download_reference/main'
include { DOWNLOAD_REFERENCE as DOWNLOAD_REFERENCE_KRAKEN     } from '../modules/local/download_reference/main'
include { DOWNLOAD_REFERENCE as DOWNLOAD_REFERENCE_QIIME      } from '../modules/local/download_reference/main'
include { DOWNLOAD_REFERENCE as DOWNLOAD_REFERENCE_SIDLE      } from '../modules/local/download_reference/main'
include { DOWNLOAD_REFERENCE as DOWNLOAD_REFERENCE_SIDLE_TREE } from '../modules/local/download_reference/main'
include { RENAME_RAW_DATA_FILES         } from '../modules/local/rename_raw_data_files/main'
include { SEQTK_SIZE                       } from '../modules/nf-core/seqtk/size/main'
include { SEQTK_SIZE as SEQTK_SIZE_CHOPPER_IN   } from '../modules/nf-core/seqtk/size/main'
include { SEQTK_SIZE as SEQTK_SIZE_CHOPPER_OUT  } from '../modules/nf-core/seqtk/size/main'
include { MERGE_STATS as MERGE_STATS_CUTADAPT } from '../modules/local/merge_stats/main'
include { SAVONT_ASV                    } from '../modules/local/savont_asv/main'
include { SAVONT_EXPORT                 } from '../modules/local/savont_export/main'
include { MERGE_STATS as MERGE_STATS_SAVONT } from '../modules/local/merge_stats/main'
include { DADA2_ERR                     } from '../modules/local/dada2_err/main'
include { DADA2_DENOISING               } from '../modules/local/dada2_denoising/main'
include { DADA2_RMCHIMERA               } from '../modules/local/dada2_rmchimera/main'
include { DADA2_STATS                   } from '../modules/local/dada2_stats/main'
include { DADA2_MERGE                   } from '../modules/local/dada2_merge/main'
include { DADA2_SPLITREGIONS            } from '../modules/local/dada2_splitregions/main'
include { MERGE_STATS as MERGE_STATS_DADA } from '../modules/local/merge_stats/main'
include { SIDLE_WF                      } from '../subworkflows/local/sidle_wf/main'
include { DECONTAM                      } from '../modules/local/decontam/main'
include { MERGE_STATS as MERGE_STATS_DECONTAM     } from '../modules/local/merge_stats/main'
include { FILTER_SEQUENCES_ABUNDANCES   } from '../modules/local/filter_sequences_abundances/main'
include { BARRNAP                       } from '../modules/local/barrnap/main'
include { BARRNAPSUMMARY                } from '../modules/local/barrnapsummary/main'
include { FILTER_SSU                    } from '../modules/local/filter_ssu/main'
include { FILTER_LEN as FILTER_LEN_ASV  } from '../modules/local/filter_len/main'
include { FILTER_LEN as FILTER_LEN_ITSX } from '../modules/local/filter_len/main'
include { MERGE_STATS as MERGE_STATS_FILTERSSU    } from '../modules/local/merge_stats/main'
include { MERGE_STATS as MERGE_STATS_FILTERLENASV } from '../modules/local/merge_stats/main'
include { MERGE_STATS as MERGE_STATS_CODONS       } from '../modules/local/merge_stats/main'
include { FILTER_CODONS                 } from '../modules/local/filter_codons/main'
include { FORMAT_FASTAINPUT             } from '../modules/local/format_fastainput/main'
include { FORMAT_TAXONOMY               } from '../modules/local/format_taxonomy/main'
include { ITSX_CUTASV                   } from '../modules/local/itsx_cutasv/main'
include { ITSXRUST_CUTASV               } from '../modules/local/itsxrust_cutasv/main'
include { FILTER_SAMPLES                } from '../modules/local/filter_samples/main'
include { QIIME2_INSEQ                  } from '../modules/local/qiime2_inseq/main'
include { QIIME2_TABLEFILTERTAXA        } from '../modules/local/qiime2_tablefiltertaxa/main'
include { QIIME2_SEQFILTERTABLE         } from '../modules/local/qiime2_seqfiltertable/main'
include { QIIME2_INASV                  } from '../modules/local/qiime2_inasv/main'
include { QIIME2_INTREE                 } from '../modules/local/qiime2_intree/main'
include { FORMAT_PPLACETAX as PPLACEFORMATTAX_STANDARD  } from '../modules/local/format_pplacetax/main'
include { FORMAT_PPLACETAX as PPLACEFORMATTAX_SHEET     } from '../modules/local/format_pplacetax/main'
include { FILTER_STATS                  } from '../modules/local/filter_stats/main'
include { MERGE_STATS as MERGE_STATS_FILTERTAXA } from '../modules/local/merge_stats/main'
include { QIIME2_BARPLOT                } from '../modules/local/qiime2_barplot/main'
include { METADATA_ALL                  } from '../modules/local/metadata_all/main'
include { METADATA_PAIRWISE             } from '../modules/local/metadata_pairwise/main'
include { QIIME2_INTAX                  } from '../modules/local/qiime2_intax/main'
include { PICRUST                       } from '../modules/local/picrust/main'
include { SUMMARY_REPORT                } from '../modules/local/summary_report/main'
include { PHYLOSEQ_INTAX as PHYLOSEQ_INTAX_PPLACE } from '../modules/local/phyloseq_intax/main'
include { PHYLOSEQ_INTAX as PHYLOSEQ_INTAX_QIIME2 } from '../modules/local/phyloseq_intax/main'
include { FILTER_CLUSTERS               } from '../modules/local/filter_clusters/main'
include { HMMER_HMMEXTRACT              } from '../modules/local/hmmer/hmmextract'
include { SUMMARY_TABLE_COUNTS          } from '../modules/local/summary_table_counts'
include { BUILD_ASV_ANNOTATIONS         } from '../modules/local/build_asv_annotations'
include { SUMMARY_TABLE_TAXONOMY        } from '../modules/local/summary_table_taxonomy'
include { DUCKDB_TABLE2PARQUET          } from '../modules/nf-core/duckdb/table2parquet'

//
// SUBWORKFLOW: Consisting of a mix of local and nf-core/modules
//

include { DADA2_PREPROCESSING           } from '../subworkflows/local/dada2_preprocessing/main'
include { QIIME2_PREPTAX                } from '../subworkflows/local/qiime2_preptax/main'
include { QIIME2_TAXONOMY               } from '../subworkflows/local/qiime2_taxonomy/main'
include { CUTADAPT_WORKFLOW             } from '../subworkflows/local/cutadapt_workflow/main'
include { DADA2_TAXONOMY_WF             } from '../subworkflows/local/dada2_taxonomy_wf/main'
include { CONSOLIDATE_TAXONOMY                                } from '../modules/local/consolidate_taxonomy/main'
include { CONSOLIDATE_TAXONOMY as CONSOLIDATE_TAXONOMY_TOOLS  } from '../modules/local/consolidate_taxonomy/main'
include { SINTAX_TAXONOMY_WF            } from '../subworkflows/local/sintax_taxonomy_wf/main'
include { VSEARCH_LCA_TAXONOMY_WF       } from '../subworkflows/local/vsearch_lca_taxonomy_wf/main'
include { KRAKEN2_TAXONOMY_WF           } from '../subworkflows/local/kraken2_taxonomy_wf/main'
include { QIIME2_EXPORT                 } from '../subworkflows/local/qiime2_export/main'
include { QIIME2_BARPLOTAVG             } from '../subworkflows/local/qiime2_barplotavg/main'
include { QIIME2_DIVERSITY              } from '../subworkflows/local/qiime2_diversity/main'
include { QIIME2_ANCOM                  } from '../subworkflows/local/qiime2_ancom/main'
include { ROBJECT_WORKFLOW              } from '../subworkflows/local/robject_workflow/main'
include { COMPARISON_WF                 } from '../subworkflows/local/comparison_wf/main'

//
// FUNCTIONS
//
include { samplesheetToList      } from 'plugin/nf-schema'
include { paramsSummaryMap       } from 'plugin/nf-schema'
include { paramsSummaryMultiqc   } from '../subworkflows/nf-core/utils_nfcore_pipeline'
include { softwareVersionsToYAML } from '../subworkflows/nf-core/utils_nfcore_pipeline'
include { methodsDescriptionText } from '../subworkflows/local/utils_nfcore_ampliseq_pipeline'
include { makeComplement         } from '../subworkflows/local/utils_nfcore_ampliseq_pipeline'
include { parseConsolidationRules } from '../subworkflows/local/utils_nfcore_ampliseq_pipeline'
include { consolidationRulesFile  } from '../subworkflows/local/utils_nfcore_ampliseq_pipeline'
include { consolidationSources    } from '../subworkflows/local/utils_nfcore_ampliseq_pipeline'
include { consolidationTaxlevels  } from '../subworkflows/local/utils_nfcore_ampliseq_pipeline'

/*
~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~
    RUN MAIN WORKFLOW
~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~
*/

workflow AMPLISEQ {

    take:
    // ch_samplesheet // channel: samplesheet read in from --input
    multiqc_config
    multiqc_logo
    multiqc_methods_description
    outdir
    ch_metadata            // channel: [ path(metadata) ] or empty
    ch_report_template     // channel: [ path(report_template) ]
    ch_report_css          // channel: [ path(report_css) ]
    ch_report_logo         // channel: [ path(report_logo) ]
    ch_report_abstract     // channel: [ path(report_abstract) ] or []
    ch_pplace_sheet        // channel: initial value built in PIPELINE_INITIALISATION from --pplace_sheet, or empty; may be overwritten below based on --dada_ref_taxonomy database config (the "pplace" key)
    ch_expected_sequences  // channel: [ path(expected_sequences) ] or empty
    ch_expected_abundances // channel: [ path(expected_abundances) ] or empty
    ch_expected_profile    // channel: [ path(expected_profile) ] or empty
    ch_metadata_category   // channel: tokenized metadata_category, or empty
    dada_ref_taxonomy        // string: DADA2 database key(s), comma-separated
    sintax_ref_taxonomy      // string: SINTAX database key, or null
    vsearch_lca_ref_taxonomy // string: VSEARCH-LCA database key, or null

    main:
    // set empty channels
    ch_tax_for_robject   = channel.empty()
    ch_versions          = channel.empty()
    ch_multiqc_files     = channel.empty()
    ch_summary_tables    = channel.empty()

    //
    // INPUT AND VARIABLES
    //

    // Set non-params Variables

    single_end = params.sequencing_type == "illumina_pe" ? false : true
    asv_calling =
        params.asv_calling in ["dada2","savont"] ? params.asv_calling :
            params.sequencing_type in ["illumina_pe","illumina_se","pacbio","iontorrent"] ? "dada2" :
                "savont"

    trunclenf = params.trunclenf ?: 0
    trunclenr = params.trunclenr ?: 0

    val_consolidation_rules   = params.consolidate_taxonomies == 'driver' ? parseConsolidationRules(params.consolidation_rules) : []
    val_consolidation_sources = val_consolidation_rules ? consolidationSources(val_consolidation_rules) : []
    if ( !single_end && !params.illumina_pe_readthrough && (params.trunclenf == null || params.trunclenr == null) && !params.input_fasta ) {
        find_truncation_values = true
        log.warn "No DADA2 read truncation cutoffs were specified (`--trunclenf` & `--trunclenr`), therefore reads will be truncated where median quality drops below ${params.trunc_qmin} (defined by `--trunc_qmin`) but at least a fraction of ${params.trunc_rmin} (defined by `--trunc_rmin`) of the reads will be retained.\nThe chosen cutoffs do not account for required overlap for merging, therefore DADA2 might have poor merging efficiency or even fail.\nThe cutoffs are chosen before any quality score-based read truncation (using `--truncq`) is performed.\n"
    } else { find_truncation_values = false }

    // save params to values to be able to overwrite it
    tax_agglom_min = params.tax_agglom_min
    tax_agglom_max = params.tax_agglom_max

    // Only run QIIME2 taxonomy classification if needed parameters are passed and we are not skipping taxonomy or qiime steps.
    if ( !params.skip_taxonomy && !params.skip_qiime && (params.qiime_ref_taxonomy || params.qiime_ref_tax_custom || params.qiime_classifier) ) {
        run_qiime2_taxonomy = true
    } else {
        run_qiime2_taxonomy = false
    }

    //only run QIIME2 downstream analysis when taxonomy is actually calculated and all required data is available
    if ( !params.skip_taxonomy && !params.skip_qiime && !params.skip_qiime_downstream && (!params.skip_dada_taxonomy || sintax_ref_taxonomy || params.sintax_ref_tax_custom || vsearch_lca_ref_taxonomy || params.vsearch_lca_ref_tax_custom || params.qiime_ref_taxonomy || params.qiime_ref_tax_custom || params.qiime_classifier || params.kraken2_ref_taxonomy || params.kraken2_ref_tax_custom || params.multiregion) ) {
        run_qiime2 = true
    } else {
        run_qiime2 = false
    }

    //
    // Create input channels
    //
    ch_input_fasta = channel.empty()
    ch_input_reads = channel.empty()
    if ( params.input ) {
        // See the documentation https://nextflow-io.github.io/nf-schema/2.5.1/samplesheets/samplesheetToList/

        ch_input_reads = channel.fromList(samplesheetToList(params.input, "${projectDir}/assets/schema_input.json")) // meta: meta.sample, meta.run
            .map{ meta, fastq1, fastq2 ->
                meta.single_end = single_end.toBoolean()
                def reads = meta.single_end ? fastq1 : [fastq1, fastq2]
                if ( !meta.single_end && !fastq2 ) { error("Entry `reverseReads` / `fastq_2` is missing in $params.input for $meta.sample, either correct the samplesheet or choose the appropriate single-ended sequencing type for `--sequencing_type`.") } // make sure that reverse reads are present when single_end isn't specified
                if ( !meta.single_end && ( fastq1.getSimpleName() == meta.sample || fastq2.getSimpleName() == meta.sample ) ) { error("Entry `sampleID` / `sample` cannot be identical to simple name of `forwardReads` / `fastq_1` or `reverseReads` / `fastq_2`, please change the sample name in $params.input for sample $meta.sample") } // sample name and any file name without extensions aren't identical, because rename_raw_data_files.nf would forward 3 files (2 renamed +1 input) instead of 2 in that case
                if ( meta.single_end && ( fastq1.getSimpleName() == meta.sample+"_1" || fastq1.getSimpleName() == meta.sample+"_2" ) ) { error("Entry `sampleID` / `sample` + `_1` or `_2` cannot be identical to simple name of `forwardReads` / `fastq_1`, please change the sample name in $params.input for sample $meta.sample") } // sample name and file name without extensions aren't identical, because rename_raw_data_files.nf would forward 2 files (1 renamed +1 input) instead of 1 in that case
                    return [meta, reads] }

    } else if ( params.input_fasta ) {
        ch_input_fasta = channel.fromPath(params.input_fasta)
    } else {
        error("One of `--input`, `--input_fasta` must be provided!")
    }

    //
    // Add primer info to sequencing files
    //
    if ( params.multiregion ) {
        // is multiple region analysis
        ch_input_reads =
            ch_input_reads
                .combine( channel.fromList(samplesheetToList(params.multiregion, "${projectDir}/assets/schema_multiregion.json")) )
                .map{ info, reads, multi ->
                    def meta = info + multi
                    return [ meta, reads ] }
                .map{ info, reads ->
                    def meta = info +
                        [id: info.sample+"_"+info.primer_fwd+"_"+info.primer_rev] +
                        [primer_fwd_revcomp: makeComplement(info.primer_fwd.reverse())] +
                        [primer_rev_revcomp: makeComplement(info.primer_rev.reverse())]
                    return [ meta, reads ] }
    } else {
        // is single region
        ch_input_reads =
            ch_input_reads
                .map{ info, reads ->
                    def meta = info +
                        [region: null, region_length: null] +
                        [primer_fwd: params.primer_fwd, primer_rev: params.primer_rev] +
                        [id: info.sample] +
                        [primer_fwd_revcomp: params.primer_fwd ? makeComplement(params.primer_fwd.reverse()) : null] +
                        [primer_rev_revcomp: params.primer_rev ? makeComplement(params.primer_rev.reverse()) : null]
                    return [ meta, reads ] }
    }

    //Filter empty files
    ch_reads_result =
        ch_input_reads.dump(tag:'ch_input_reads')
            .join( SEQTK_SIZE ( ch_input_reads ).size )
            .branch { _meta, _reads, size ->
                failed: size.readLines()*.tokenize('\t')*.first()*.toLong().min() < params.min_read_counts
                passed: true }
    ch_reads = ch_reads_result.passed.map { meta, reads, _size -> [ meta, reads ] }
    ch_reads_result.failed
        .map { meta, _reads, _size -> [ meta.id ] }
        .collect()
        .subscribe { it ->
            def samples = it.join("\n")
            if (params.ignore_empty_input_files) {
                log.warn "At least one input file for the following sample(s) had too few reads (<$params.min_read_counts):\n$samples\nThe threshold can be adjusted with `--min_read_counts`. Ignoring failed samples and continue!\n"
            } else {
                error("At least one input file for the following sample(s) had too few reads (<$params.min_read_counts):\n$samples\nEither remove those samples, adjust the threshold with `--min_read_counts`, or ignore that samples using `--ignore_empty_input_files`.")
            }
        }
    ch_reads.dump(tag: 'ch_reads')

    // Extract decontamination information
    ch_decontam_metadata =
        ch_reads // dont use 'storeDir: "${params.outdir}/decontam"' that seems to mess with the cache!
            .collectFile(keepHeader: true, skip: 1, sort: true, cache: true){ meta, _reads ->
                meta.control && meta.quant_reading ? ["decontam_metadata.tsv", "sample\tcontrol\tquant_reading\trun\n${meta.sample}\t${meta.control}\t${meta.quant_reading}\t${meta.run}\n"] :
                meta.control ? ["decontam_metadata.tsv", "sample\tcontrol\trun\n${meta.sample}\t${meta.control}\t${meta.run}\n"] :
                meta.quant_reading ? ["decontam_metadata.tsv", "sample\tquant_reading\trun\n${meta.sample}\t${meta.quant_reading}\t${meta.run}\n"] :
                    ["decontam_metadata.tsv", "empty\n"] }
            .filter { it -> it.countLines() > 1 } // only output decontam metadata if thats actually present
    ch_reads =
        ch_reads
            .map { info, reads ->
                def meta = info.subMap( info.keySet() - 'control' - 'quant_reading' ) // remove decontam metadata because it isnt needed any more
                return [ meta, reads ] }

    //
    // REFERENCE TAXONOMY DATABASES
    //

    // SIDLE
    ch_sidle_ref_taxonomy      = channel.empty()
    ch_sidle_ref_taxonomy_tree = channel.empty()
    val_sidle_ref_taxonomy     = "none"

    if (params.sidle_ref_tax_custom) {
        //custom ref taxonomy input from params.sidle_ref_tax_custom & params.sidle_ref_seq_custom & [optionally] params.sidle_ref_aln_custom
        ch_sidle_ref_taxonomy =
            channel.fromPath(params.sidle_ref_tax_custom)
                .combine( channel.fromPath(params.sidle_ref_seq_custom) )
                .combine( params.sidle_ref_aln_custom ? channel.fromPath(params.sidle_ref_aln_custom) : channel.of("EMPTY") )
        ch_sidle_ref_taxonomy_tree = params.sidle_ref_tree_custom ? channel.fromPath(params.sidle_ref_tree_custom) : channel.empty()
        val_sidle_ref_taxonomy = "user"
    } else if (params.sidle_ref_taxonomy) {
        //standard ref taxonomy input from params.sidle_ref_taxonomy & conf/ref_databases.config
        ch_sidle_ref_taxonomy_url = channel.fromList(params.sidle_ref_databases[params.sidle_ref_taxonomy]["file"])
        ch_sidle_ref_taxonomy =
            params.ref_taxonomy_storage ? DOWNLOAD_REFERENCE_SIDLE( ch_sidle_ref_taxonomy_url ).db.collect() :
                ch_sidle_ref_taxonomy_url.map { it -> file(it) }
        ch_sidle_ref_taxonomy_tree =
            params.sidle_ref_tree_custom ? channel.fromPath(params.sidle_ref_tree_custom) :
                params.sidle_ref_databases[params.sidle_ref_taxonomy]["tree_qza"] && params.ref_taxonomy_storage ?
                    DOWNLOAD_REFERENCE_SIDLE_TREE( channel.fromList( params.sidle_ref_databases[params.sidle_ref_taxonomy]["tree_qza"] ) ).db :
                        params.sidle_ref_databases[params.sidle_ref_taxonomy]["tree_qza"] && !params.ref_taxonomy_storage ?
                            channel.fromList( params.sidle_ref_databases[params.sidle_ref_taxonomy]["tree_qza"] ).map { it -> file(it) } :
                                channel.empty()
        val_sidle_ref_taxonomy = params.sidle_ref_taxonomy.replace('=','_').replace('.','_')
    }

    // DADA2
    ch_dada_assigntax          = channel.empty()
    ch_dada_addspecies         = channel.empty()
    ch_dada_ref_taxonomy       = channel.empty()
    val_dada_ref_taxonomy_list = []
    val_dada_taxlevels         = ""

    if (params.dada_ref_tax_custom) {
        //custom ref taxonomy input from params.dada_ref_tax_custom & params.dada_ref_tax_custom_sp
        val_dada_ref_taxonomy_list = [ "user" ]
        ch_dada_assigntax = channel.fromPath(params.dada_ref_tax_custom).map { f -> [ "user", f ] }
        if (params.dada_ref_tax_custom_sp) {
            ch_dada_addspecies = channel.fromPath(params.dada_ref_tax_custom_sp).map { f -> [ "user", f ] }
        }
        ch_dada_ref_taxonomy = channel.empty()
        val_dada_taxlevels = params.dada_assign_taxlevels ? "${params.dada_assign_taxlevels}" : ""
    } else if (dada_ref_taxonomy && !params.skip_dada_taxonomy && !params.skip_taxonomy) {
        //standard ref taxonomy input from params.dada_ref_taxonomy & conf/ref_databases.config
        val_dada_ref_taxonomy_list = dada_ref_taxonomy.tokenize(',')*.trim()

        // database files, kept paired with the database they belong to. Looked up from static config,
        // not derived from channel emission order, so this is safe even though DOWNLOAD_REFERENCE_DADA's
        // own output doesn't carry the database key back.
        def dbKeyForUrl = [:]
        val_dada_ref_taxonomy_list.each { db_key ->
            params.dada_ref_databases[db_key]["file"].each { url -> dbKeyForUrl[ file(url).name ] = db_key }
        }
        ch_dada_ref_taxonomy_url = channel.fromList(
            val_dada_ref_taxonomy_list.collectMany { db_key -> params.dada_ref_databases[db_key]["file"] }
        )
        ch_dada_ref_taxonomy =
            params.ref_taxonomy_storage ?
                DOWNLOAD_REFERENCE_DADA( ch_dada_ref_taxonomy_url ).db
                    .map { f -> [ dbKeyForUrl[f.name], f ] }
                    .groupTuple(by: 0) :
                ch_dada_ref_taxonomy_url
                    .map { url -> [ dbKeyForUrl[file(url).name], file(url) ] }
                    .groupTuple(by: 0)

        // taxlevels (of the winner -- used only by the addSpecies-compatibility check below; every
        // listed database's own taxlevels are derived independently inside DADA2_TAXONOMY_WF)
        val_dada_taxlevels = params.dada_assign_taxlevels ? "${params.dada_assign_taxlevels}" :
            params.dada_ref_databases[val_dada_ref_taxonomy_list[0]]["taxlevels"] ?
                params.dada_ref_databases[val_dada_ref_taxonomy_list[0]]["taxlevels"] : ""

        if ( params.run_pplace && params.dada_ref_databases[val_dada_ref_taxonomy_list[0]]["pplace"] ) {
            ch_pplace_sheet = channel.fromList(params.dada_ref_databases[val_dada_ref_taxonomy_list[0]]["pplace"])
                .map { it ->
                    [
                        meta: [
                            id: it.target,
                            min_bitscore: it.min_bitscore ? it.min_bitscore : 0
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
    }

    //make sure that taxlevels adheres to requirements when mixed with addSpecies
    if ( dada_ref_taxonomy && !params.skip_dada_addspecies && !params.skip_dada_taxonomy && !params.skip_taxonomy && val_dada_taxlevels ) {
        if ( !val_dada_taxlevels.endsWith(",Genus,Species") && !val_dada_taxlevels.endsWith(",Genus") ) {
            error("Incompatible settings: To use exact species annotations, taxonomic levels must end with `,Genus,Species` or `,Genus` but are currently `${val_dada_taxlevels}`. Taxonomic levels can be set with `--dada_assign_taxlevels`. Skip exact species annotations with `--skip_dada_addspecies`.\n")
        }
    }

    // QIIME2
    ch_qiime_ref_taxonomy  = channel.empty()
    val_qiime_ref_taxonomy = "none"
    ch_qiime_classifier    = channel.empty()

    if (params.qiime_classifier) {
        ch_qiime_classifier = channel.fromPath(params.qiime_classifier)
    } else if (params.qiime_ref_tax_custom) {
        if ("${params.qiime_ref_tax_custom}".contains(",")) {
            qiime_ref_paths = "${params.qiime_ref_tax_custom}".split(",")
            if (qiime_ref_paths.length != 2) {
                error "--qiime_ref_tax_custom accepts a single filepath to a directory or tarball, or two filepaths separated by a comma. Please review input."
            }
            ch_qiime_ref_taxonomy = channel.fromPath(Arrays.asList(qiime_ref_paths), checkIfExists: true)
        } else {
            ch_qiime_ref_taxonomy = channel.fromPath("${params.qiime_ref_tax_custom}", checkIfExists: true)
        }
        val_qiime_ref_taxonomy = "user"
    } else if (params.qiime_ref_taxonomy && run_qiime2_taxonomy) {
        ch_qiime_ref_taxonomy_url = channel.fromList(params.qiime_ref_databases[params.qiime_ref_taxonomy]["file"])
        ch_qiime_ref_taxonomy =
            params.ref_taxonomy_storage ? DOWNLOAD_REFERENCE_QIIME( ch_qiime_ref_taxonomy_url ).db.collect() :
                ch_qiime_ref_taxonomy_url.map { it -> file(it) }
        val_qiime_ref_taxonomy = params.qiime_ref_taxonomy.replace('=','_').replace('.','_')
    }

    // SINTAX
    ch_sintax_ref_taxonomy  = channel.empty()
    val_sintax_ref_taxonomy = "none"
    val_sintax_taxlevels    = ""

    if (params.sintax_ref_tax_custom && !params.skip_taxonomy) {
        ch_sintax_ref_taxonomy = channel.fromPath(params.sintax_ref_tax_custom)
        val_sintax_ref_taxonomy = "user"
        val_sintax_taxlevels = params.sintax_assign_taxlevels ? "${params.sintax_assign_taxlevels}" : ""
    } else if (sintax_ref_taxonomy && !params.skip_taxonomy) {
        // database files
        ch_sintax_ref_taxonomy_url = channel.fromList(params.sintax_ref_databases[sintax_ref_taxonomy]["file"])
        ch_sintax_ref_taxonomy =
            params.ref_taxonomy_storage ? DOWNLOAD_REFERENCE_SINTAX( ch_sintax_ref_taxonomy_url ).db.collect() :
                ch_sintax_ref_taxonomy_url.map { it -> file(it) }
        // name
        val_sintax_ref_taxonomy = sintax_ref_taxonomy.replace('=','_').replace('.','_')
        // taxlevels
        val_sintax_taxlevels = params.sintax_ref_databases[sintax_ref_taxonomy]["taxlevels"] ?
            params.sintax_ref_databases[sintax_ref_taxonomy]["taxlevels"] : ""
    }

    // VSEARCH LCA
    ch_vsearch_lca_ref_taxonomy = channel.empty()
    val_vsearch_lca_ref_taxonomy = "none"
    val_vsearch_lca_taxlevels = params.vsearch_lca_assign_taxlevels ?: ""
    val_vsearch_lca_id = params.vsearch_lca_id
    if (params.vsearch_lca_ref_tax_custom && !params.skip_taxonomy) {
        ch_vsearch_lca_ref_taxonomy = channel.fromPath(params.vsearch_lca_ref_tax_custom)
        val_vsearch_lca_ref_taxonomy = "user"
    } else if (vsearch_lca_ref_taxonomy && !params.skip_taxonomy) {
        ch_vsearch_lca_ref_taxonomy_url = channel.fromList(params.vsearch_lca_ref_databases[vsearch_lca_ref_taxonomy]["file"])
        ch_vsearch_lca_ref_taxonomy =
            params.ref_taxonomy_storage ? DOWNLOAD_REFERENCE_VSEARCH_LCA( ch_vsearch_lca_ref_taxonomy_url ).db.collect() :
                ch_vsearch_lca_ref_taxonomy_url.map { it -> file(it) }
        val_vsearch_lca_ref_taxonomy = vsearch_lca_ref_taxonomy.replace('=','_').replace('.','_')
        val_vsearch_lca_taxlevels = params.vsearch_lca_ref_databases[vsearch_lca_ref_taxonomy]["taxlevels"] ?
            params.vsearch_lca_ref_databases[vsearch_lca_ref_taxonomy]["taxlevels"] : ""
    }

    // KRAKEN2
    ch_kraken2_ref_taxonomy  = channel.empty()
    val_kraken2_ref_taxonomy = "none"
    val_kraken2_taxlevels    = ""

    if (params.kraken2_ref_tax_custom) {
        //custom ref taxonomy input from params.kraken2_ref_tax_custom
        ch_kraken2_ref_taxonomy = channel.fromPath(params.kraken2_ref_tax_custom)
        val_kraken2_ref_taxonomy = "user"
        val_kraken2_taxlevels = params.kraken2_assign_taxlevels ? "${params.kraken2_assign_taxlevels}" : ""
    } else if (params.kraken2_ref_taxonomy && !params.skip_taxonomy) {
        //standard ref taxonomy input from params.dada_ref_taxonomy & conf/ref_databases.config
        // database files
        ch_kraken2_ref_taxonomy_url = channel.fromList(params.kraken2_ref_databases[params.kraken2_ref_taxonomy]["file"])
        ch_kraken2_ref_taxonomy =
            params.ref_taxonomy_storage ? DOWNLOAD_REFERENCE_KRAKEN( ch_kraken2_ref_taxonomy_url ).db :
                ch_kraken2_ref_taxonomy_url.map { it -> file(it) }
        // name
        val_kraken2_ref_taxonomy = params.kraken2_ref_taxonomy.replace('=','_').replace('.','_')
        // taxlevels
        val_kraken2_taxlevels = params.kraken2_assign_taxlevels ? "${params.kraken2_assign_taxlevels}" :
            params.kraken2_ref_databases[params.kraken2_ref_taxonomy]["taxlevels"] ?
                params.kraken2_ref_databases[params.kraken2_ref_taxonomy]["taxlevels"] : ""
    }

    // Consolidation across classifiers: DADA2, SINTAX and VSEARCH-LCA, in that priority order
    val_classifier_order = [ 'DADA2', 'SINTAX', 'VSEARCH-LCA' ]
    val_dada_on = !params.skip_taxonomy && !params.skip_dada_taxonomy && val_dada_ref_taxonomy_list.size() > 0
    val_sintax_on = val_sintax_ref_taxonomy != "none"
    val_vsearch_lca_on = val_vsearch_lca_ref_taxonomy != "none"
    val_consolidate_driver = val_consolidation_rules.size() > 0
    val_consolidate_tools = val_consolidate_driver || ( params.consolidate_taxonomies == 'most-specific' && [ val_dada_on, val_sintax_on, val_vsearch_lca_on ].count { on -> on } > 1 )
    val_consolidate_taxlevels = val_consolidate_driver ? consolidationTaxlevels(val_consolidation_sources[0]) :
        ( val_dada_on ? val_dada_taxlevels : ( val_sintax_on ? val_sintax_taxlevels : val_vsearch_lca_taxlevels ) )
    ch_tax_to_consolidate = channel.empty()

    //
    // MODULE: Rename files
    //
    RENAME_RAW_DATA_FILES ( ch_reads )
    ch_reads_trimming = RENAME_RAW_DATA_FILES.out.fastq

    //
    // MODULE: Run FastQC
    //
    if (!params.skip_fastqc) {
        FASTQC ( RENAME_RAW_DATA_FILES.out.fastq )
        ch_multiqc_files = ch_multiqc_files.mix(FASTQC.out.zip.collect{ it -> it[1] })
    }

    //
    // MODULE: porechop_ABI
    //
    if (params.sequencing_type == "nanopore" && !params.skip_porechop_abi) {
        PORECHOP_ABI ( ch_reads_trimming, [] )
        ch_reads_trimming = PORECHOP_ABI.out.reads
        ch_multiqc_files = ch_multiqc_files.mix(PORECHOP_ABI.out.log.collect{ it -> it[1] })
    }

    //
    // MODULE: chopper
    //
    if (params.sequencing_type == "nanopore" && !params.skip_chopper) {
        CHOPPER ( ch_reads_trimming, [] )

        // Count reads of input and output files
        SEQTK_SIZE_CHOPPER_IN ( ch_reads_trimming )
        SEQTK_SIZE_CHOPPER_OUT ( CHOPPER.out.fastq )
        ch_stats_chopper = SEQTK_SIZE_CHOPPER_IN.out.size
            .map { meta, size -> [meta.id, size.readLines()[0].tokenize('\t')[0]] }
            .join( SEQTK_SIZE_CHOPPER_OUT.out.size.map { meta, size -> [meta.id, size.readLines()[0].tokenize('\t')[0]] }, by: 0 )
            .collectFile(keepHeader: true, skip: 1, sort: true, cache: true) { sample, read_counts_in, read_counts_out ->
                ["chopper_readcounts.tsv", "sample\tchopper_input\tchopper_output\n${sample}\t${read_counts_in}\t${read_counts_out}\n"] }
        ch_stats = ch_stats_chopper

        // Filter samples for sufficient reads
        ch_reads_trimming_check =
            CHOPPER.out.fastq
                .join( SEQTK_SIZE_CHOPPER_OUT.out.size )
                .branch { _meta, _reads, size ->
                    failed: size.readLines()[0].tokenize('\t')[0].toLong() < params.min_read_counts
                    passed: true }
        ch_reads_trimming = ch_reads_trimming_check.passed
            .map { meta, reads, _size -> [ meta, reads ] }
            .ifEmpty { error("No sample has enough reads (>=$params.min_read_counts) after filtering with Chopper. This dataset may have too low read quality to be analysed properly. Adjust the threshold with `--min_read_counts` or the filtering with `--skip_chopper`.") }
        ch_reads_trimming_check.failed
            .map { meta, _reads, _size -> [ meta.id ] }
            .collect()
            .subscribe { it ->
                def samples = it.join("\n")
                if (params.ignore_failed_trimming) {
                    log.warn "The following samples had too few reads (<$params.min_read_counts) after filtering with Chopper:\n$samples\nIgnoring failed samples and continue!\n"
                } else {
                    error("The following samples had too few reads (<$params.min_read_counts) after filtering with Chopper:\n$samples\nThis dataset may have too low read quality to be analysed properly. Ignore that samples using `--ignore_failed_trimming` or adjust the threshold with `--min_read_counts`.")
                }
            }
    }

    //
    // MODULE: Cutadapt
    //
    if (!params.skip_cutadapt) {
        ch_reads_trimming =
            CUTADAPT_WORKFLOW (
                ch_reads_trimming,
                params.illumina_pe_readthrough,
                params.double_primer
            ).reads
        ch_multiqc_files = ch_multiqc_files.mix(CUTADAPT_WORKFLOW.out.logs.collect{ it -> it[1] })
        if (params.sequencing_type == "nanopore" && !params.skip_chopper) {
            MERGE_STATS_CUTADAPT (ch_stats, CUTADAPT_WORKFLOW.out.summary)
            ch_stats = MERGE_STATS_CUTADAPT.out.tsv
        } else {
            ch_stats = CUTADAPT_WORKFLOW.out.summary
        }
    }

    //
    // MODULES: ASV generation with Savont
    //
    if (asv_calling == "savont") {
        if (params.sample_inference == "pooled") {
            ch_reads_to_savont =
                ch_reads_trimming
                    .toSortedList { a, b -> a[0].id <=> b[0].id }
                    .map { list ->
                        def reads = list.collect { _meta, read -> read }
                        def ids = list.collect { meta, _reads -> meta.id }.join("\t")
                        def ids_for_export = list.collect { meta, _reads -> meta.id }.join(" ")
                        [ [id: 'pooled'], reads, "ID\t${ids}", ids_for_export, true ] }
            SAVONT_ASV (ch_reads_to_savont)
            SAVONT_EXPORT ( SAVONT_ASV.out.output_folder )
            ch_asv_fasta = SAVONT_EXPORT.out.fasta
            ch_asv_table = SAVONT_EXPORT.out.asv
            ch_stats_savont = SAVONT_ASV.out.stats
        } else if (params.sample_inference == "independent") {
            ch_reads_to_savont =
                ch_reads_trimming
                    .map { meta, reads ->
                        [ meta, reads, "ID\t${meta.id}", meta.id, false ] }
            SAVONT_ASV (ch_reads_to_savont)
            ch_reads_to_savont_export =
                SAVONT_ASV.out.output_folder
                    .toSortedList { a, b -> a[0].id <=> b[0].id }
                    .map { list ->
                        def folders = list.collect { _meta, folder, _sample -> folder }
                        def ids = list.collect { meta, _folder, _sample -> meta.id }.join(" ")
                        [ [id: 'independent'], folders, ids ] }
            SAVONT_EXPORT ( ch_reads_to_savont_export )
            ch_asv_fasta = SAVONT_EXPORT.out.fasta
            ch_asv_table = SAVONT_EXPORT.out.asv
            ch_stats_savont = SAVONT_ASV.out.stats
                .collectFile(name: 'savont_stats.tsv', keepHeader: true, sort: true, cache: true, newLine: true)
        }
        // merge stats
        if (!params.skip_cutadapt || (params.sequencing_type == "nanopore" && !params.skip_chopper)) {
            MERGE_STATS_SAVONT (ch_stats, ch_stats_savont)
            ch_stats = MERGE_STATS_SAVONT.out.tsv
        } else {
            ch_stats = ch_stats_savont
        }
    }

    //
    // SUBWORKFLOW: Read preprocessing & QC plotting with DADA2
    //
    if (asv_calling == "dada2") {
        ch_filt_reads =
            DADA2_PREPROCESSING (
                ch_reads_trimming,
                single_end,
                find_truncation_values,
                trunclenf,
                trunclenr
            ).reads
    }

    //
    // MODULES: ASV generation with DADA2
    //
    if (asv_calling == "dada2") {
        //run error model
        DADA2_ERR ( ch_filt_reads )
        ch_errormodel = DADA2_ERR.out.errormodel

        //group by meta
        ch_derep_errormodel = ch_filt_reads.join( ch_errormodel )
        DADA2_DENOISING ( ch_derep_errormodel.dump(tag: 'into_denoising')  )
        DADA2_RMCHIMERA ( DADA2_DENOISING.out.seqtab )

        //group by sequencing run & group by meta
        ch_track_numbers =
            DADA2_PREPROCESSING.out.logs
                .join( DADA2_DENOISING.out.denoised )
                .join( DADA2_DENOISING.out.mergers )
                .join( DADA2_RMCHIMERA.out.rds )
        DADA2_STATS ( ch_track_numbers )

        //merge if several runs, otherwise just publish
        DADA2_MERGE (
            single_end,
            DADA2_STATS.out.stats.map { _meta, stats -> stats }.collect(),
            DADA2_RMCHIMERA.out.rds.map { _meta, rds -> rds }.collect() )

        //merge cutadapt_summary and dada_stats files
        if (!params.skip_cutadapt) {
            MERGE_STATS_DADA (ch_stats, DADA2_MERGE.out.dada2stats)
            ch_stats = MERGE_STATS_DADA.out.tsv
        } else {
            ch_stats = DADA2_MERGE.out.dada2stats
        }
        ch_asv_fasta = DADA2_MERGE.out.fasta
        ch_asv_table = DADA2_MERGE.out.asv

        //
        // MODULE: Long-format ASV counts summary table
        //
        SUMMARY_TABLE_COUNTS ( DADA2_MERGE.out.asv )
        ch_summary_tables = ch_summary_tables.mix( SUMMARY_TABLE_COUNTS.out.tsv )
    }

    //
    // SUBWORKFLOW / MODULES : Taxonomic classification with DADA2, SINTAX and/or QIIME2
    //
    if ( asv_calling == "dada2" && params.multiregion ) {
        // separate sequences and abundances when several regions
        DADA2_SPLITREGIONS (
            //DADA2_DENOISING per run & region -> per run
            ch_reads
                .map {
                    info, _reads ->
                        def meta = info.subMap( info.keySet() - 'id' - 'sample' - 'run' ) // All of 'id', 'sample', 'run' must be removed to merge by region
                        def inf2 = info.subMap( 'id', 'sample' )// May not contain false,true,null; only 'id', 'sample' required
                        [ meta, inf2 ] }
                .groupTuple(by: 0 ).dump(tag:'DADA2_SPLITREGIONS:meta'),
            DADA2_MERGE.out.dada2asv )

        // run q2-sidle
        SIDLE_WF (
            DADA2_SPLITREGIONS.out.for_sidle,
            ch_sidle_ref_taxonomy.collect(),
            val_sidle_ref_taxonomy,
            ch_sidle_ref_taxonomy_tree
        )

        // forward results to downstream analysis if multi region
        ch_asv_table = SIDLE_WF.out.table_tsv
        ch_asv_fasta = channel.empty()
        // Any ASV postprocessing is not allowed:
        // - solved by '!params.multiregion' for vsearch_cluster, FILTER_SAMPLES, filter_ssu, min_len_asv, max_len_asv, filter_codons
        // - solved in 'subworkflows/local/utils_nfcore_ampliseq_pipeline/main.nf': cut_its
        // Must have params:
        // - solved by '!params.multiregion' for skip_report
        // - solved in 'subworkflows/local/utils_nfcore_ampliseq_pipeline/main.nf': skip_dada_taxonomy
    }

    //
    // MODULE : ASV post-clustering with VSEARCH
    //
    if (params.vsearch_cluster && !params.multiregion) {
        ch_fasta_for_clustering = ch_asv_fasta
            .map {
                fasta ->
                    def meta = [:]
                    meta.id = "ASV_post_clustering"
                    [ meta, fasta ] }
        VSEARCH_CLUSTER ( ch_fasta_for_clustering )
        FILTER_CLUSTERS ( VSEARCH_CLUSTER.out.clusters, ch_asv_table )
        ch_asv_fasta = FILTER_CLUSTERS.out.fasta
        ch_asv_table = FILTER_CLUSTERS.out.asv
    }

    //
    // ASV table before the filtering chain (decontam to ITSx-region length filter), diffed against
    // its state after the chain for the "ampliseq_accept" annotation in BUILD_ASV_ANNOTATIONS
    //
    ch_annot_accept_pre = ch_asv_table

    //
    // MODULE : ASV decontamination with "decontam"
    //
    DECONTAM (
        ch_asv_table,
        ch_decontam_metadata,
        params.decontam,
        params.decontam_decontaminate_method,
        params.decontam_decontaminate_threshold,
        params.decontam_notcontaminant_threshold
    )
    if (params.decontam == "decontaminate") {
        ch_asv_table = DECONTAM.out.decontaminated_abundances
            .filter { it -> it.countLines() > 1 }
            .ifEmpty{ error("\nDecontamination removed all features, please adjust settings.\n") }
        FILTER_SEQUENCES_ABUNDANCES ( ch_asv_fasta, ch_asv_table )
        ch_asv_fasta = FILTER_SEQUENCES_ABUNDANCES.out.seq
        ch_stats = MERGE_STATS_DECONTAM ( ch_stats, DECONTAM.out.decontaminated_counts ).tsv
    } else if (params.decontam == "notcontaminant") {
        ch_asv_table = DECONTAM.out.notcontaminant_abundances
            .ifEmpty{ error("\nNo non-contaminant features were identified, please check control samples (column 'control' in samplesheet).\n") }
        FILTER_SEQUENCES_ABUNDANCES ( ch_asv_fasta, ch_asv_table )
        ch_asv_fasta = FILTER_SEQUENCES_ABUNDANCES.out.seq
        ch_stats = MERGE_STATS_DECONTAM ( ch_stats, DECONTAM.out.notcontaminant_counts ).tsv
    }

    //
    // Entry for ASV fasta files via "--input_fasta"
    //
    if ( params.input_fasta ) {
        FORMAT_FASTAINPUT( ch_input_fasta )
        ch_unfiltered_fasta = FORMAT_FASTAINPUT.out.fasta
    } else {
        ch_unfiltered_fasta = ch_asv_fasta
    }

    //
    // Modules : Filter rRNA
    //
    ch_annot_ssu_pre  = channel.empty()
    ch_annot_ssu_post = channel.empty()
    if ( !params.skip_barrnap && params.filter_ssu && !params.multiregion ) {
        BARRNAP ( ch_unfiltered_fasta )
        BARRNAPSUMMARY ( BARRNAP.out.gff.collect() )
        BARRNAPSUMMARY.out.warning.subscribe { it ->
            if ( it.baseName.toString().startsWith("WARNING") ) {
                error("Barrnap could not identify any rRNA in the ASV sequences! This will result in all sequences being removed with SSU filtering.")
            }
        }
        ch_barrnapsummary = BARRNAPSUMMARY.out.summary
        ch_annot_ssu_pre = ch_asv_table
        FILTER_SSU ( ch_unfiltered_fasta, ch_asv_table.ifEmpty( [] ), BARRNAPSUMMARY.out.summary )
        MERGE_STATS_FILTERSSU ( ch_stats, FILTER_SSU.out.stats )
        ch_stats = MERGE_STATS_FILTERSSU.out.tsv
        ch_asv_fasta = FILTER_SSU.out.fasta
        ch_asv_table = FILTER_SSU.out.asv
        ch_annot_ssu_post = ch_asv_table
    } else if ( !params.skip_barrnap && !params.filter_ssu && !params.multiregion ) {
        BARRNAP ( ch_unfiltered_fasta )
        BARRNAPSUMMARY ( BARRNAP.out.gff.collect() )
        BARRNAPSUMMARY.out.warning.subscribe { it -> if ( it.baseName.toString().startsWith("WARNING") ) log.warn "Barrnap could not identify any rRNA in the ASV sequences. We recommended to use the --skip_barrnap option for these sequences." }
        ch_barrnapsummary = BARRNAPSUMMARY.out.summary
        ch_asv_fasta = ch_unfiltered_fasta
    } else {
        ch_barrnapsummary = channel.empty()
        ch_asv_fasta = ch_unfiltered_fasta
    }

    //
    // Modules : amplicon length filtering
    //
    ch_annot_len_asv_pre  = channel.empty()
    ch_annot_len_asv_post = channel.empty()
    if ( (params.min_len_asv || params.max_len_asv) && !params.multiregion ) {
        ch_annot_len_asv_pre = ch_asv_table
        FILTER_LEN_ASV ( ch_asv_fasta, ch_asv_table.ifEmpty( [] ) )
        MERGE_STATS_FILTERLENASV ( ch_stats, FILTER_LEN_ASV.out.stats )
        ch_stats = MERGE_STATS_FILTERLENASV.out.tsv
        ch_asv_fasta = FILTER_LEN_ASV.out.fasta
        ch_asv_table = FILTER_LEN_ASV.out.asv
        ch_annot_len_asv_post = ch_asv_table
        // Make sure that not all sequences were removed
        ch_asv_fasta.subscribe { it -> if (it.countLines() == 0) error("ASV length filtering activated by '--min_len_asv' or '--max_len_asv' removed all ASVs, please adjust settings.") }
    }

    //
    // Modules : Filtering based on codons in an open reading frame
    //
    ch_annot_codons_pre  = channel.empty()
    ch_annot_codons_post = channel.empty()
    if ( params.filter_codons && !params.multiregion ) {
        ch_annot_codons_pre = ch_asv_table
        FILTER_CODONS ( ch_asv_fasta, ch_asv_table.ifEmpty( [] ) )
        MERGE_STATS_CODONS( ch_stats, FILTER_CODONS.out.stats )
        ch_stats = MERGE_STATS_CODONS.out.tsv
        ch_asv_fasta = FILTER_CODONS.out.fasta
        ch_asv_table = FILTER_CODONS.out.asv
        ch_annot_codons_post = ch_asv_table
        // Make sure that not all sequences were removed
        ch_asv_fasta.subscribe { it -> if (it.countLines() == 0) error("ASV codon filtering activated by '--filter_codons' removed all ASVs, please adjust settings.") }
    }

    //
    // Modules : ITSx / ITSxRust - cut out ITS region if long ITS reads
    //
    ch_full_fasta = ch_asv_fasta
    ch_annot_len_itsx_pre  = channel.empty()
    ch_annot_len_itsx_post = channel.empty()
    if (params.cut_its == "none") {
        ch_fasta = ch_asv_fasta
    } else {
        if (params.cut_its == "full") {
            outfile = params.its_partial ? "ASV_ITS_seqs.full_and_partial.fasta" : "ASV_ITS_seqs.full.fasta"
        }
        else if (params.cut_its == "its1") {
            outfile =  params.its_partial ? "ASV_ITS_seqs.ITS1.full_and_partial.fasta" : "ASV_ITS_seqs.ITS1.fasta"
        }
        else if (params.cut_its == "its2") {
            outfile =  params.its_partial ? "ASV_ITS_seqs.ITS2.full_and_partial.fasta" : "ASV_ITS_seqs.ITS2.fasta"
        }

        if (params.its_extractor == "itsxrust") {
            ITSXRUST_CUTASV ( ch_full_fasta, outfile )
            ch_its_fasta = ITSXRUST_CUTASV.out.fasta
            ch_its_summary = ITSXRUST_CUTASV.out.summary
        } else {
            ITSX_CUTASV ( ch_full_fasta, outfile )
            ch_its_fasta = ITSX_CUTASV.out.fasta
            ch_its_summary = ITSX_CUTASV.out.summary
        }

        ch_annot_len_itsx_pre = ch_asv_table
        FILTER_LEN_ITSX ( ch_its_fasta, ch_asv_table.ifEmpty( [] ) )
        ch_fasta = FILTER_LEN_ITSX.out.fasta
        ch_asv_table = FILTER_LEN_ITSX.out.asv
        ch_annot_len_itsx_post = ch_asv_table
    }
    ch_annot_accept_post = ch_asv_table

    //
    // SUBWORKFLOW / MODULES : Taxonomic classification with DADA2, SINTAX and/or QIIME2
    //
    ch_tax_tsv = channel.empty()

    //DADA2
    if (!params.skip_taxonomy && !params.skip_dada_taxonomy) {
        if (!params.dada_ref_tax_custom) {
            //standard ref taxonomy input from conf/ref_databases.config
            FORMAT_TAXONOMY ( ch_dada_ref_taxonomy )
            ch_dada_assigntax = FORMAT_TAXONOMY.out.assigntax
            ch_dada_addspecies = FORMAT_TAXONOMY.out.addspecies
        }
        ch_dada2_taxonomy_wf =
            DADA2_TAXONOMY_WF (
                ch_dada_assigntax,
                ch_dada_addspecies,
                val_dada_ref_taxonomy_list,
                ch_fasta,
                ch_full_fasta,
                params.dada_assign_chunksize
            )
        // one entry per listed database -- feeds ch_tax_tsv (already tolerant of multiple entries per classifier)
        ch_tax_tsv = ch_tax_tsv.mix( ch_dada2_taxonomy_wf.tax.map { db_key, f -> [ [database: db_key.replace('=','_').replace('.','_'), classifier:"DADA2"], file(f) ] } )
        ch_tax_to_consolidate = ch_tax_to_consolidate.mix(
            ch_dada2_taxonomy_wf.tax.map { db_key, f -> [ classifier: "DADA2", database: db_key.replace('=','_').replace('.','_'), db_order: val_dada_ref_taxonomy_list.indexOf(db_key), file: f ] }
        )
        // single taxonomy for every other downstream consumer
        if (params.consolidate_taxonomies in ['most-specific', 'score'] && val_dada_ref_taxonomy_list.size() > 1) {
            CONSOLIDATE_TAXONOMY (
                ch_dada2_taxonomy_wf.tax.map { db_key, f -> [ db_order: val_dada_ref_taxonomy_list.indexOf(db_key), file: f ] }.toList()
                    .map { tables -> tables.sort(false) { table -> table.db_order }.collect { table -> table.file } },
                params.consolidate_taxonomies,
                val_dada_ref_taxonomy_list.collect { db_key -> "DADA2:" + db_key.replace('=','_').replace('.','_') }.join(','),
                val_dada_taxlevels,
                "ASV_tax.consolidated.${params.consolidate_taxonomies}.tsv",
                []
            )
            ch_dada2_tax = CONSOLIDATE_TAXONOMY.out.tsv
            ch_tax_tsv = ch_tax_tsv.mix( ch_dada2_tax.map { f -> [ [database: "consolidated_${params.consolidate_taxonomies}", classifier:"DADA2"], f ] } )
        } else {
            ch_dada2_tax = ch_dada2_taxonomy_wf.tax.filter { db_key, _f -> db_key == val_dada_ref_taxonomy_list[0] }.map { _db_key, f -> f }
        }
        ch_dada2_cut_tax = params.cut_dada_ref_taxonomy ?
            ch_dada2_taxonomy_wf.cut_tax
                .filter { meta, _log -> params.consolidate_taxonomies != 'first' || meta.db_key == val_dada_ref_taxonomy_list[0] }
                .map { _meta, log -> log }
                .collect()
                .map { logs -> [ [], logs ] } :
            ch_dada2_taxonomy_wf.cut_tax
        ch_tax_for_robject = ch_tax_for_robject.mix ( ch_dada2_tax.map { it -> [ "dada2", file(it) ] } )
    } else {
        ch_dada2_tax = channel.empty()
        ch_dada2_cut_tax = [[],[]]
    }

    //Kraken2
    if (!params.skip_taxonomy && (params.kraken2_ref_taxonomy || params.kraken2_ref_tax_custom) ) {
        ch_kraken2_tax =
            KRAKEN2_TAXONOMY_WF (
                ch_kraken2_ref_taxonomy,
                val_kraken2_ref_taxonomy,
                ch_fasta,
                val_kraken2_taxlevels
            ).qiime2_tsv
        ch_tax_tsv = ch_tax_tsv.mix( KRAKEN2_TAXONOMY_WF.out.tax_tsv.map { it = [ [database:val_kraken2_ref_taxonomy, classifier:"KRAKEN2"], file(it) ] } )
        ch_tax_for_robject = ch_tax_for_robject.mix ( ch_kraken2_tax.map { it -> [ "kraken2", file(it) ] } )
    } else {
        ch_kraken2_tax = channel.empty()
    }

    // SINTAX
    if (!params.skip_taxonomy && (sintax_ref_taxonomy || params.sintax_ref_tax_custom)) {
        ch_sintax_tax =
            SINTAX_TAXONOMY_WF (
                ch_sintax_ref_taxonomy.collect(),
                val_sintax_ref_taxonomy,
                sintax_ref_taxonomy ?: '',
                ch_fasta,
                ch_full_fasta,
                val_sintax_taxlevels
            ).tax
        ch_tax_tsv = ch_tax_tsv.mix( ch_sintax_tax.map { it = [ [database:val_sintax_ref_taxonomy, classifier:"SINTAX"], file(it) ] } )
        ch_tax_to_consolidate = ch_tax_to_consolidate.mix( ch_sintax_tax.map { f -> [ classifier: "SINTAX", database: val_sintax_ref_taxonomy, db_order: 0, file: f ] } )
        ch_tax_for_robject = ch_tax_for_robject.mix ( ch_sintax_tax.map { it -> [ "sintax", file(it) ] } )
    } else {
        ch_sintax_tax = channel.empty()
    }

    // VSEARCH LCA
    if (!params.skip_taxonomy && (params.vsearch_lca_ref_tax_custom || vsearch_lca_ref_taxonomy)) {
        VSEARCH_LCA_TAXONOMY_WF (
            ch_vsearch_lca_ref_taxonomy.collect(),
            val_vsearch_lca_ref_taxonomy,
            vsearch_lca_ref_taxonomy ?: '',
            ch_fasta,
            ch_full_fasta,
            val_vsearch_lca_taxlevels,
            val_vsearch_lca_id
        )
        ch_vsearch_lca_raw = VSEARCH_LCA_TAXONOMY_WF.out.raw_lca
        ch_vsearch_lca_tax = VSEARCH_LCA_TAXONOMY_WF.out.tax
        ch_tax_tsv = ch_tax_tsv.mix( ch_vsearch_lca_tax.map { it = [ [database:val_vsearch_lca_ref_taxonomy, classifier:"VSEARCH-LCA"], file(it) ] } )
        ch_tax_to_consolidate = ch_tax_to_consolidate.mix( ch_vsearch_lca_tax.map { f -> [ classifier: "VSEARCH-LCA", database: val_vsearch_lca_ref_taxonomy, db_order: 0, file: f ] } )
        ch_tax_for_robject = ch_tax_for_robject.mix ( ch_vsearch_lca_tax.map { it -> [ "vsearch_lca", file(it) ] } )
    } else {
        ch_vsearch_lca_raw = channel.empty()
        ch_vsearch_lca_tax = channel.empty()
    }

    // One table across classifiers; each classifier's own table is kept for its own outputs
    if (val_consolidate_tools) {
        ch_tax_to_consolidate_sorted = ch_tax_to_consolidate.toList().map { tables -> tables.sort(false) { table -> [ val_classifier_order.indexOf(table.classifier), table.db_order ] } }
        CONSOLIDATE_TAXONOMY_TOOLS (
            ch_tax_to_consolidate_sorted.map { tables -> tables.collect { table -> table.file } },
            params.consolidate_taxonomies,
            ch_tax_to_consolidate_sorted.map { tables -> tables.collect { table -> "${table.classifier}:${table.database}" }.join(',') },
            val_consolidate_taxlevels,
            "ASV_tax.consolidated_across_classifiers.${params.consolidate_taxonomies}.tsv",
            val_consolidate_driver ? consolidationRulesFile(params.consolidation_rules) : []
        )
        CONSOLIDATE_TAXONOMY_TOOLS.out.rule_counts.subscribe { counts ->
            def rows = counts.readLines().collect { line -> line.split('\t', -1) as List }
            def unused = rows.drop(1).findAll { row -> row[0] != 'no rule' && row[rows[0].indexOf('asvs')] == '0' }
            if (unused) {
                log.warn "Consolidation rule(s) that no ASV matched: " + unused.collect { row -> "${row[0]} (${row[1]}, ${row[2] ?: 'any rank'} ${row[3]} -> ${row[4]})" }.join('; ')
            }
        }
        ch_consolidated_tax = CONSOLIDATE_TAXONOMY_TOOLS.out.tsv
        ch_tax_tsv = ch_tax_tsv.mix( ch_consolidated_tax.map { f -> [ [database: params.consolidate_taxonomies, classifier:"CONSOLIDATED-ACROSS-CLASSIFIERS"], f ] } )
        ch_tax_for_robject = ch_tax_for_robject.mix( ch_consolidated_tax.map { f -> [ "consolidated_across_classifiers", file(f) ] } )
    } else {
        ch_consolidated_tax = channel.empty()
    }

    //
    // Phylogenetic placement
    //

    //
    // Single reference variant
    //

    if ( params.pplace_tree ) {
        ch_pp_data = ch_fasta.map { it ->
            [ meta: [ id: params.pplace_name ?: 'user_tree' ],
            data: [
                alignmethod:  params.pplace_alnmethod ?: 'clustalo',
                queryseqfile: it,
                refseqfile:   file( params.pplace_aln, checkIfExists: true ),
                hmmfile:      [],
                refphylogeny: file( params.pplace_tree, checkIfExists: true ),
                model:        params.pplace_model,
                taxonomy:     params.pplace_taxonomy ? file( params.pplace_taxonomy, checkIfExists: true ) : []
            ] ]
        }
        PPLACE_STANDARD ( ch_pp_data, false )
        ch_pplace_tax = PPLACEFORMATTAX_STANDARD ( PPLACE_STANDARD.out.taxonomy_per_query ).tsv
        ch_tax_tsv = ch_tax_tsv.mix( ch_pplace_tax.map { it = [ [database: params.pplace_name ?: 'user_tree', classifier:"PPLACE"], file(it) ] } )
        ch_tax_for_robject = ch_tax_for_robject.mix ( PHYLOSEQ_INTAX_PPLACE ( ch_pplace_tax ).tsv.map { it -> [ "pplace", file(it) ] } )
    } else {
        ch_pplace_tax = channel.empty()
    }

    //
    // Multiple references with hmms
    //
    if ( params.pplace_sheet || params.run_pplace ) {
        // For search entries with a named hmm to extract, call extraction
        ch_hmmextract =
            ch_pplace_sheet
                .filter { it -> it.data.extract_hmm }
                .map { it -> [ it.meta, it.data.hmm, it.data.extract_hmm ] }

        HMMER_HMMEXTRACT(ch_hmmextract)

        // Create an input channel for FASTA_HMMSEARCH_RANK_FASTAS by adding the non-keyed entries from the original channel to the output of the extracted
        ch_search_profiles = HMMER_HMMEXTRACT.out.hmm
            .mix(
                ch_pplace_sheet
                    .filter { it -> ! it.data.extract_hmm }
                    .map { it -> [ it.meta, it.data.hmm ] }
            )

        //
        // SUBWORKFLOW: Search the ASV fasta with the hmms for phyloplacement
        //
        FASTA_HMMSEARCH_RANK_FASTAS(ch_search_profiles, ch_fasta, false)

        ch_phyloplace_data = FASTA_HMMSEARCH_RANK_FASTAS.out.seqfastas
            .join(
                ch_pplace_sheet
                    .filter { it -> it.data.alignmethod && it.data.refseqfile && it.data.refphylogeny }
                    .map { it -> [ [ id: it.meta.id ], it ] }
            )
            .map { it -> [
                meta: it[2].meta,
                data: [
                    alignmethod: it[2].data.alignmethod,
                    queryseqfile: it[1],
                    refseqfile: it[2].data.refseqfile,
                    refphylogeny: it[2].data.refphylogeny,
                    model: it[2].data.model,
                    taxonomy: it[2].data.taxonomy
                ]
            ] }

        //
        // SUBWORKFLOW: Run phylogenetic placement
        //
        PPLACE_SHEET(ch_phyloplace_data, false)

        PPLACEFORMATTAX_SHEET(PPLACE_SHEET.out.taxonomy_per_query)

        // Currently, this channel used only for QIIME2_EXPORT and not QIIME2_INTAX since the call to the latter is wrapped in an if clause checking params.pplace_tree
        if ( ! params.pplace_tree ) {
            ch_pplace_tax = PPLACEFORMATTAX_SHEET.out.tsv
                .splitCsv(sep: '\t', header: true)
                .map { r -> "${r.ASV_ID}\t${r.taxonomy}\n" }
                .collectFile(name: 'concatenated_taxonomy.tsv', seed: "ASV_ID\ttaxonomy\n")
            ch_tax_tsv = ch_tax_tsv.mix( ch_pplace_tax.map { it = [ [database:"PPLACE", classifier:"PPLACE"], file(it) ] } )
        }
    }

    //QIIME2
    if ( run_qiime2_taxonomy ) {
        if ((params.qiime_ref_taxonomy || params.qiime_ref_tax_custom) && !params.qiime_classifier) {
            QIIME2_PREPTAX (
                ch_qiime_ref_taxonomy.collect(),
                val_qiime_ref_taxonomy,
                params.primer_fwd,
                params.primer_rev
            )
            ch_qiime_classifier = QIIME2_PREPTAX.out.classifier
        }
        QIIME2_TAXONOMY (
            ch_fasta,
            ch_qiime_classifier
        )
        ch_qiime2_tax = QIIME2_TAXONOMY.out.tsv
        ch_tax_tsv = ch_tax_tsv.mix( ch_qiime2_tax.map { it = [ [database:val_qiime_ref_taxonomy, classifier:"QIIME2"], file(it) ] } )
        ch_tax_for_robject = ch_tax_for_robject.mix ( PHYLOSEQ_INTAX_QIIME2 ( ch_qiime2_tax ).tsv.map { it -> [ "qiime2", file(it) ] } )
    } else {
        ch_qiime2_tax = channel.empty()
    }

    //
    // MODULE: Per-ASV annotations (barrnap domain call, decontam contaminant call, per-filter
    // pass/fail, and the whole-chain "ampliseq_accept") for the taxonomy summary tables below
    //
    // SUMMARY_TABLE_TAXONOMY is the only consumer; gating on its input channel avoids restating every
    // condition that fills ch_tax_tsv in a parameter expression
    ch_summary_tax = ch_tax_tsv.filter { meta, _tsv -> meta.classifier != "KRAKEN2" }
    ch_annot_barrnap = ch_summary_tax
        .map { _meta, _tsv -> true }
        .first()
        .combine( ch_barrnapsummary.ifEmpty( [[]] ) )
        .map { _gate, summary -> summary }

    BUILD_ASV_ANNOTATIONS (
        ch_annot_barrnap,
        DECONTAM.out.decontaminated_details.ifEmpty( [] ),
        DECONTAM.out.notcontaminant_details.ifEmpty( [] ),
        ch_annot_ssu_pre.ifEmpty( [] ),
        ch_annot_ssu_post.ifEmpty( [] ),
        ch_annot_len_asv_pre.ifEmpty( [] ),
        ch_annot_len_asv_post.ifEmpty( [] ),
        ch_annot_codons_pre.ifEmpty( [] ),
        ch_annot_codons_post.ifEmpty( [] ),
        ch_annot_len_itsx_pre.ifEmpty( [] ),
        ch_annot_len_itsx_post.ifEmpty( [] ),
        ch_annot_accept_pre.ifEmpty( [] ),
        ch_annot_accept_post.ifEmpty( [] )
    )

    //
    // MODULE: Slim, consistent-schema taxonomy summary table, one per classifier/database already
    // carried in ch_tax_tsv (KRAKEN2 excluded -- different/inconsistent shape, see docs/output.md)
    //
    SUMMARY_TABLE_TAXONOMY (
        ch_summary_tax.combine( BUILD_ASV_ANNOTATIONS.out.tsv )
    )
    ch_summary_tables = ch_summary_tables.mix( SUMMARY_TABLE_TAXONOMY.out.tsv )

    //
    // MODULE: Also write the summary tables as Parquet; must run after every summary table is in ch_summary_tables
    //
    if ( !params.skip_parquet_summary ) {
        DUCKDB_TABLE2PARQUET (
            ch_summary_tables.map { tsv -> [ [ id: tsv.name.replaceAll(/\.tsv(\.gz)?$/, '') ], tsv ] }
        )
    }

    //
    // SUBWORKFLOW / MODULES : Downstream analysis with QIIME2
    //
    if ( run_qiime2 ) {
        // Filter metadata and/or abundances so that they match: (1) samples lost during preprocessing, (2) intentional data subsetting for downstream analysis
        if ( params.metadata && !params.multiregion ) {
            FILTER_SAMPLES ( ch_metadata, ch_asv_table )
            ch_metadata = FILTER_SAMPLES.out.metadata
            ch_asv_table = FILTER_SAMPLES.out.abundances
            FILTER_SAMPLES.out.log.collect().subscribe{ it -> log.warn "${it.baseName.toString()}" }
        }

        // Import ASV abundance table and sequences into QIIME2
        QIIME2_INASV ( ch_asv_table )
        QIIME2_INSEQ ( ch_fasta )

        // Import phylogenetic tree into QIIME2
        if ( params.pplace_tree ) {
            ch_tree = QIIME2_INTREE ( PPLACE_STANDARD.out.grafted_phylogeny ).qza
        } else if (params.multiregion) {
            ch_tree = SIDLE_WF.out.tree_qza
        } else { ch_tree = [] }

        // Import taxonomic classification into QIIME2, if available
        if ( params.skip_taxonomy ) {
            log.info "Skip taxonomy classification"
            val_used_taxonomy = "skipped"
            ch_tax = channel.empty()
            tax_agglom_min = 1
            tax_agglom_max = 2
        } else if ( params.multiregion ) {
            log.info "Use multi-region SIDLE taxonomy classification"
            val_used_taxonomy = "SIDLE"
            ch_tax = SIDLE_WF.out.tax_qza
        } else if ( params.pplace_tree && params.pplace_taxonomy ) {
            log.info "Use EPA-NG / GAPPA taxonomy classification"
            val_used_taxonomy = "phylogenetic placement"
            ch_tax = QIIME2_INTAX ( ch_pplace_tax, "parse_dada2_taxonomy.r" ).qza
        } else if ( val_consolidate_tools ) {
            log.info "Use taxonomy classification consolidated across classifiers"
            val_used_taxonomy = "consolidated (" + [ val_dada_on ? "DADA2" : null, val_sintax_on ? "SINTAX" : null, val_vsearch_lca_on ? "VSEARCH LCA" : null ].findAll { name -> name }.join(", ") + ")"
            ch_tax = QIIME2_INTAX ( ch_consolidated_tax, "parse_dada2_taxonomy.r" ).qza
        } else if ( dada_ref_taxonomy && !params.skip_dada_taxonomy ) {
            log.info "Use DADA2 taxonomy classification"
            val_used_taxonomy = "DADA2"
            ch_tax = QIIME2_INTAX ( ch_dada2_tax, "parse_dada2_taxonomy.r" ).qza
        } else if ( sintax_ref_taxonomy || params.sintax_ref_tax_custom ) {
            log.info "Use SINTAX taxonomy classification"
            val_used_taxonomy = "SINTAX"
            ch_tax = QIIME2_INTAX ( ch_sintax_tax, "parse_dada2_taxonomy.r" ).qza
        } else if ( params.kraken2_ref_taxonomy || params.kraken2_ref_tax_custom ) {
            log.info "Use Kraken2 taxonomy classification"
            val_used_taxonomy = "Kraken2"
            ch_tax = QIIME2_INTAX ( ch_kraken2_tax, "" ).qza
        } else if ( params.qiime_ref_taxonomy || params.qiime_ref_tax_custom || params.qiime_classifier ) {
            log.info "Use QIIME2 taxonomy classification"
            val_used_taxonomy = "QIIME2"
            ch_tax = QIIME2_TAXONOMY.out.qza
        } else if ( params.vsearch_lca_ref_tax_custom || vsearch_lca_ref_taxonomy ) {
            log.info "Use VSEARCH LCA taxonomy classification"
            val_used_taxonomy = "VSEARCH LCA"
            ch_tax = QIIME2_INTAX ( ch_vsearch_lca_tax, "parse_dada2_taxonomy.r" ).qza
        } else {
            log.info "Use no taxonomy classification"
            val_used_taxonomy = "none"
            ch_tax = channel.empty()
            tax_agglom_min = 1
            tax_agglom_max = 2
        }

        // Filtering ASVs by taxonomy & prevalence & counts
        if (params.exclude_taxa != "none" || params.min_frequency != 1 || params.min_samples != 1) {
            QIIME2_TABLEFILTERTAXA (
                QIIME2_INASV.out.qza,
                ch_tax,
                params.min_frequency,
                params.min_samples,
                params.exclude_taxa
            )
            QIIME2_SEQFILTERTABLE ( QIIME2_TABLEFILTERTAXA.out.qza, QIIME2_INSEQ.out.qza )
            FILTER_STATS ( ch_asv_table, QIIME2_TABLEFILTERTAXA.out.tsv )
            MERGE_STATS_FILTERTAXA (ch_stats, FILTER_STATS.out.tsv)
            ch_asv = QIIME2_TABLEFILTERTAXA.out.qza
            ch_seq = QIIME2_SEQFILTERTABLE.out.qza
            ch_tsv = QIIME2_TABLEFILTERTAXA.out.tsv
        } else {
            ch_asv = QIIME2_INASV.out.qza
            ch_seq = QIIME2_INSEQ.out.qza
            ch_tsv = ch_asv_table
        }
        //Export various ASV tables
        if (!params.skip_abundance_tables) {
            QIIME2_EXPORT ( ch_asv, ch_seq, ch_tax, ch_tax_tsv, tax_agglom_min, tax_agglom_max )
        }

        if (!params.skip_barplot) {
            QIIME2_BARPLOT ( ch_metadata.ifEmpty([]), ch_asv, ch_tax, '' )
        }

        if (params.metadata_category_barplot) {
            QIIME2_BARPLOTAVG ( ch_metadata, QIIME2_EXPORT.out.rel_tsv, ch_tax, params.metadata_category_barplot )
        }

        //Select metadata categories for diversity analysis & ancom
        if (params.metadata_category) {
            ch_metacolumn_all = ch_metadata_category
            ch_metacolumn_pairwise = METADATA_PAIRWISE ( ch_metadata ).category.splitCsv().flatten()
            ch_metacolumn_pairwise = ch_metacolumn_all.join(ch_metacolumn_pairwise)
        } else if (params.ancom || params.ancombc || params.ancombc2 || !params.skip_diversity_indices) {
            ch_metacolumn_all = METADATA_ALL ( ch_metadata ).category
            //return empty channel if no appropriate column was found
            result = ch_metacolumn_all.branch { it -> passed: it != "" }
            ch_metacolumn_all = result.passed.splitCsv().flatten()
            ch_metacolumn_pairwise = METADATA_PAIRWISE ( ch_metadata ).category.splitCsv().flatten()
        } else {
            ch_metacolumn_all = channel.empty()
            ch_metacolumn_pairwise = channel.empty()
        }

        //Diversity indices
        if ( params.metadata && (!params.skip_alpha_rarefaction || !params.skip_diversity_indices) ) {
            QIIME2_DIVERSITY (
                ch_metadata,
                ch_asv,
                ch_seq,
                ch_tree,
                ch_tsv,
                ch_metacolumn_pairwise,
                ch_metacolumn_all,
                params.skip_alpha_rarefaction,
                params.skip_diversity_indices,
                params.diversity_rarefaction_depth,
                params.qiime_adonis_formula
            )
        }

        //Perform ANCOM and ANCOMBC tests
        if ( ( params.ancom || params.ancombc || params.ancombc_formula || params.ancombc2 || params.ancombc2_formula ) && params.metadata ) {
            QIIME2_ANCOM (
                ch_metadata,
                ch_asv,
                ch_metacolumn_all,
                ch_tax,
                tax_agglom_min,
                tax_agglom_max,
                params.ancom,
                params.ancombc,
                params.ancombc_formula,
                params.ancombc2,
                params.ancombc2_formula
            )
        }
    } else {
        ch_tsv = ch_asv_table
    }

    //
    // MODULE: Predict functional potential of a bacterial community from marker genes with Picrust2
    //
    if ( params.picrust ) {
        if ( run_qiime2 && !params.skip_abundance_tables && ( dada_ref_taxonomy || params.qiime_ref_taxonomy || params.qiime_ref_tax_custom || params.qiime_classifier || sintax_ref_taxonomy || params.sintax_ref_tax_custom || vsearch_lca_ref_taxonomy || params.vsearch_lca_ref_tax_custom || params.kraken2_ref_taxonomy || params.kraken2_ref_tax_custom ) && !params.skip_taxonomy ) {
            PICRUST ( QIIME2_EXPORT.out.abs_fasta, QIIME2_EXPORT.out.abs_tsv, "QIIME2", "This Picrust2 analysis is based on filtered reads from QIIME2" )
        } else {
            PICRUST ( ch_fasta, ch_asv_table, "DADA2", "This Picrust2 analysis is based on unfiltered reads from DADA2" )
        }
    }

    //
    // SUBWORKFLOW: Create R objects
    //
    if ( !params.skip_taxonomy && ( !params.skip_phyloseq || !params.skip_tse ) ) {
        if ( params.pplace_tree ) {
            ch_tree_for_robject = PPLACE_STANDARD.out.grafted_phylogeny.map { it -> it[1] }.first()
        } else if (params.multiregion) {
            ch_tree_for_robject = SIDLE_WF.out.tree_nwk
        } else if ( run_qiime2 && params.metadata && (!params.skip_alpha_rarefaction || !params.skip_diversity_indices) ) {
            ch_tree_for_robject = QIIME2_DIVERSITY.out.tree_nwk
        } else {
            ch_tree_for_robject = channel.empty()
        }

        ROBJECT_WORKFLOW (
            ch_tax_for_robject,
            ch_tsv,
            ch_metadata,
            ch_tree_for_robject,
            run_qiime2
        )
    }

    //
    // WORKFLOW: Comparison to expected
    //
    if ( params.expected_sequences || params.expected_profile ) {
        def val_params_string = params.findAll{ it.key != 'trace_report_suffix' }.toString()
        COMPARISON_WF (
            ( val_params_string.md5() + "_${workflow.manifest.version}" ),  // md5sum of params (without variable time stamp in "trace_report_suffix") appended by pipeline version
            val_params_string,
            params.trace_report_suffix, // record this as link to files in pipeline_info
            params.expected_sequences_region,
            run_qiime2 && !params.skip_abundance_tables ? QIIME2_EXPORT.out.abs_fasta : ch_asv_fasta,  // observed sequences (fasta)
            run_qiime2 && !params.skip_abundance_tables ? QIIME2_EXPORT.out.rel_tsv : ch_asv_table,      // observed sequences (abundance table)
            run_qiime2 && !params.skip_abundance_tables ? QIIME2_EXPORT.out.rel_tax : channel.empty(), // observed taxonomic profile
            ch_expected_sequences,  // expected sequences (fasta)
            ch_expected_abundances, // expected sequences (abundance table)
            ch_expected_profile     // expected taxonomic profile
        )
    }

    //
    // Collate and save software versions
    //
    def topic_versions = channel.topic("versions")
        .distinct()
        .branch { entry ->
            versions_file: entry instanceof Path
            versions_tuple: true
        }

    def topic_versions_string = topic_versions.versions_tuple
        .map { process, tool, version ->
            [ process[process.lastIndexOf(':')+1..-1], "  ${tool}: ${version}" ]
        }
        .groupTuple(by:0)
        .map { process, tool_versions ->
            tool_versions.unique().sort()
            "${process}:\n${tool_versions.join('\n')}"
        }

    def ch_collated_versions = softwareVersionsToYAML(ch_versions.mix(topic_versions.versions_file))
        .mix(topic_versions_string)
        .collectFile(
            storeDir: "${outdir}/pipeline_info",
            name: 'nf_core_'  +  'ampliseq_software_'  + 'mqc_'  + 'versions.yml',
            sort: true,
            newLine: true
        )

    //
    // MODULE: MultiQC
    //
    if (!params.skip_multiqc) {
        ch_multiqc_files = ch_multiqc_files.mix(ch_collated_versions)
        def ch_summary_params = paramsSummaryMap(workflow, parameters_schema: "nextflow_schema.json")
        def ch_workflow_summary = channel.value(paramsSummaryMultiqc(ch_summary_params))
        ch_multiqc_files = ch_multiqc_files.mix(ch_workflow_summary.collectFile(name: 'workflow_summary_mqc.yaml'))
        def ch_multiqc_custom_methods_description = multiqc_methods_description
            ? file(multiqc_methods_description, checkIfExists: true)
            : file("${projectDir}/assets/methods_description_template.yml", checkIfExists: true)
        def ch_methods_description = channel.value(methodsDescriptionText(ch_multiqc_custom_methods_description))
        ch_multiqc_files = ch_multiqc_files.mix(ch_methods_description.collectFile(name: 'methods_description_mqc.yaml', sort: true))
        MULTIQC(
            ch_multiqc_files.flatten().collect().map { files ->
                [
                    [id: 'ampliseq'],
                    files,
                    multiqc_config
                        ? file(multiqc_config, checkIfExists: true)
                        : file("${projectDir}/assets/multiqc_config.yml", checkIfExists: true),
                    multiqc_logo ? file(multiqc_logo, checkIfExists: true) : [],
                    [],
                    [],
                ]
            }
        )
        ch_multiqc_report_list = MULTIQC.out.report.map { _meta, report -> [report] }.toList() // channel: /path/to/multiqc_report.html
    } else {
        ch_multiqc_report_list = channel.empty()
    }

    //
    // MODULE: Summary Report
    //
    if (!params.skip_report && !params.multiregion) {
        SUMMARY_REPORT (
            ch_report_template,
            ch_report_css,
            ch_report_logo,
            ch_report_abstract,
            ch_metadata.ifEmpty( [] ),
            params.input ? file(params.input) : [], // samplesheet input
            ch_input_fasta.ifEmpty( [] ), // fasta input
            !params.input_fasta && !params.skip_fastqc && !params.skip_multiqc ? MULTIQC.out.plots : [[],[]],
            !params.skip_cutadapt ? CUTADAPT_WORKFLOW.out.summary.collect().ifEmpty( [] ) : [],
            params.sequencing_type == "nanopore" && !params.skip_porechop_abi ? PORECHOP_ABI.out.log.ifEmpty( [[],[]] )  : [[],[]],
            params.sequencing_type == "nanopore" && !params.skip_chopper ? ch_stats_chopper.ifEmpty( [] )  : [],
            asv_calling == "savont" && params.sample_inference == "independent" ? SAVONT_EXPORT.out.asv :
                asv_calling == "savont" && params.sample_inference == "pooled" ? SAVONT_ASV.out.asv : [],
            asv_calling == "savont" ? ch_stats_savont.ifEmpty( [] ) : [],
            find_truncation_values,
            asv_calling == "dada2" ? DADA2_PREPROCESSING.out.args.first().ifEmpty( [] ) : [],
            asv_calling == "dada2" && !params.skip_dada_quality ? DADA2_PREPROCESSING.out.qc_svg.ifEmpty( [] ) : [],
            asv_calling == "dada2" && !params.skip_dada_quality ? DADA2_PREPROCESSING.out.qc_svg_preprocessed.ifEmpty( [] ) : [],
            asv_calling == "dada2" ?
                DADA2_ERR.out.svg
                    .map {
                        meta_old, svgs ->
                        def meta = [:]
                        meta.single_end = meta_old.single_end
                        [ meta, svgs, meta_old.run ] }
                    .groupTuple(by: 0 )
                    .map {
                        meta_old, svgs, runs ->
                        def meta = [:]
                        meta.single_end = meta_old.single_end
                        meta.run = runs.flatten()
                        [ meta, svgs.flatten() ]
                    }.ifEmpty( [[],[]] )
                : [[],[]],
            asv_calling == "dada2" ? DADA2_MERGE.out.asv.ifEmpty( [] ) : [],
            ch_unfiltered_fasta.ifEmpty( [] ), // this is identical to DADA2_MERGE.out.fasta if !params.input_fasta
            asv_calling == "dada2" ? DADA2_MERGE.out.dada2asv.ifEmpty( [] ) : [],
            asv_calling == "dada2" ? DADA2_MERGE.out.dada2stats.ifEmpty( [] ) : [],
            params.mergepairs_strategy,
            params.vsearch_cluster ? FILTER_CLUSTERS.out.asv.ifEmpty( [] ) : [],
            params.decontam,
            DECONTAM.out.decontaminated_counts.ifEmpty( [] ),
            DECONTAM.out.notcontaminant_counts.ifEmpty( [] ),
            DECONTAM.out.decontaminated_details.ifEmpty( [] ),
            DECONTAM.out.notcontaminant_details.ifEmpty( [] ),
            !params.skip_barrnap ? BARRNAPSUMMARY.out.summary.ifEmpty( [] ) : [],
            params.filter_ssu ? FILTER_SSU.out.stats.ifEmpty( [] ) : [],
            params.filter_ssu ? FILTER_SSU.out.fasta.ifEmpty( [] ) : [],
            params.min_len_asv || params.max_len_asv ? FILTER_LEN_ASV.out.stats.ifEmpty( [] ) : [],
            params.min_len_asv || params.max_len_asv ? FILTER_LEN_ASV.out.len_orig.ifEmpty( [] ) : [],
            params.filter_codons ? FILTER_CODONS.out.fasta.ifEmpty( [] ) : [],
            params.filter_codons ? FILTER_CODONS.out.stats.ifEmpty( [] ) : [],
            params.cut_its != "none" ? ch_its_summary.ifEmpty( [] ) : [],
            !params.skip_taxonomy && dada_ref_taxonomy && !params.skip_dada_taxonomy ? ch_dada2_tax.ifEmpty( [] ) : [],
            !params.skip_taxonomy && dada_ref_taxonomy && !params.skip_dada_taxonomy ? ch_dada2_cut_tax.ifEmpty( [[],[]] ) : [[],[]],
            !params.skip_taxonomy && (sintax_ref_taxonomy || params.sintax_ref_tax_custom) ? ch_sintax_tax.ifEmpty( [] ) : [],
            !params.skip_taxonomy && (params.vsearch_lca_ref_tax_custom || vsearch_lca_ref_taxonomy) ? ch_vsearch_lca_tax.ifEmpty( [] ) : [],
            val_consolidate_tools ? ch_consolidated_tax.ifEmpty( [] ) : [],
            !params.skip_taxonomy && ( params.kraken2_ref_taxonomy || params.kraken2_ref_tax_custom ) ? KRAKEN2_TAXONOMY_WF.out.tax_tsv.ifEmpty( [] ) : [],
            !params.skip_taxonomy && params.pplace_tree ? ch_pplace_tax.ifEmpty( [] ) : [],
            !params.skip_taxonomy && params.pplace_tree ? PPLACE_STANDARD.out.heattree.ifEmpty( [[],[]] ) : [[],[]],
            !params.skip_taxonomy && ( params.qiime_ref_taxonomy || params.qiime_ref_tax_custom || params.qiime_classifier ) && run_qiime2_taxonomy ? QIIME2_TAXONOMY.out.tsv.ifEmpty( [] ) : [],
            run_qiime2,
            run_qiime2 ? val_used_taxonomy : "",
            dada_ref_taxonomy ?: '',
            sintax_ref_taxonomy ?: '',
            vsearch_lca_ref_taxonomy ?: '',
            run_qiime2 && ( params.exclude_taxa != "none" || params.min_frequency != 1 || params.min_samples != 1 ) ? ch_asv_table.countLines()+","+QIIME2_TABLEFILTERTAXA.out.tsv.countLines() : "",
            run_qiime2 && ( params.exclude_taxa != "none" || params.min_frequency != 1 || params.min_samples != 1 ) ? FILTER_STATS.out.tsv.ifEmpty( [] ) : [],
            run_qiime2 && !params.skip_barplot ? QIIME2_BARPLOT.out.folder.ifEmpty( [] ) : [],
            run_qiime2 && !params.skip_abundance_tables ? QIIME2_EXPORT.out.abs_tsv.ifEmpty( [] ) : [],
            run_qiime2 && !params.skip_alpha_rarefaction && params.metadata ? "done" : "",
            run_qiime2 && !params.skip_diversity_indices && params.metadata ? QIIME2_DIVERSITY.out.depth.ifEmpty( [] ) : [],
            run_qiime2 && !params.skip_diversity_indices && params.metadata ? QIIME2_DIVERSITY.out.alpha.collect().ifEmpty( [] ) : [],
            run_qiime2 && !params.skip_diversity_indices && params.metadata ? QIIME2_DIVERSITY.out.beta.collect().ifEmpty( [] ) : [],
            run_qiime2 && !params.skip_diversity_indices && params.metadata ? QIIME2_DIVERSITY.out.adonis.collect().ifEmpty( [] ) : [],
            run_qiime2 && params.ancom && params.metadata ? QIIME2_ANCOM.out.ancom.collect().ifEmpty( [] ) : [],
            run_qiime2 && params.ancombc && params.metadata ? QIIME2_ANCOM.out.ancombc.collect().ifEmpty( [] ) : [],
            run_qiime2 && params.ancombc_formula && params.metadata ? QIIME2_ANCOM.out.ancombc_formula.collect().ifEmpty( [] ) : [],
            run_qiime2 && params.ancombc2 && params.metadata ? QIIME2_ANCOM.out.ancombc2.collect().ifEmpty( [] ) : [],
            run_qiime2 && params.ancombc2_formula && params.metadata ? QIIME2_ANCOM.out.ancombc2_formula.collect().ifEmpty( [] ) : [],
            params.picrust ? PICRUST.out.pathways.ifEmpty( [] ) : [],
            !params.skip_taxonomy && !params.skip_phyloseq ? ROBJECT_WORKFLOW.out.phyloseq.map{_info,rds -> [rds]}.collect().ifEmpty( [] ) : [],
            !params.skip_taxonomy && !params.skip_tse ? ROBJECT_WORKFLOW.out.tse.map{_info,rds -> [rds]}.collect().ifEmpty( [] ) : []
        )
        ch_versions    = ch_versions.mix(SUMMARY_REPORT.out.versions)
    }

    //
    // Save input files in results folder
    //
    if ( params.input ) {
        file("${params.outdir}/input").mkdir()
        params.input.copyTo("${params.outdir}/input")
    }
    if ( params.input_fasta ) {
        file("${params.outdir}/input").mkdir()
        params.input_fasta.copyTo("${params.outdir}/input")
    }
    if ( params.multiregion ) {
        file("${params.outdir}/input").mkdir()
        params.multiregion.copyTo("${params.outdir}/input")
    }
    if ( params.metadata ) {
        file("${params.outdir}/input").mkdir()
        params.metadata.copyTo("${params.outdir}/input")
    }

    emit:
    multiqc_report = ch_multiqc_report_list      // MULTIQC.out.report.toList() // channel: /path/to/multiqc_report.html
    versions       = ch_versions                 // channel: [ path(versions.yml) ]
}

/*
~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~
    THE END
~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~
*/
