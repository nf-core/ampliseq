# nf-core/ampliseq: Changelog

The format is based on [Keep a Changelog](https://keepachangelog.com/en/1.0.0/)
and this project adheres to [Semantic Versioning](https://semver.org/spec/v2.0.0.html).

## nf-core/ampliseq version 3.3.0dev - [YYYY-MM-DD]

### `Added`

### `Changed`

- [#1167](https://github.com/nf-core/ampliseq/pull/1167) - The documentation of the `ssu_rrna` consolidation preset states what the preset was tested on, and that chloroplast ASVs have `Eukaryota:plas` in the consolidated `Domain` column (by @erikrikarddaniel)
- [#1168](https://github.com/nf-core/ampliseq/pull/1168) - Change version to 3.3.0dev (by @erikrikarddaniel)

### `Fixed`

### `Dependencies`

### `Removed`

## nf-core/ampliseq version 3.2.0 - [2026-12-15]

### `Added`

- [#1142](https://github.com/nf-core/ampliseq/pull/1142) - Added `stub:` sections to all local modules and stub tests for 13 test profiles, so `-stub-run` exercises the pipeline and its process set and output layout are verified without running any analysis (by @d4straub)
- [#1157](https://github.com/nf-core/ampliseq/pull/1157) - Add the SBDI-GTDB release R11-RS232-2 as `sbdi-gtdb=R11-RS232-2`, which is also what the unversioned `sbdi-gtdb` selects, for `--dada_ref_taxonomy` and `--sintax_ref_taxonomy`, and make it the default of `--dada_ref_taxonomy`. Its phylogenetic placement references use the model that RAxML-NG fitted to each tree (by @erikrikarddaniel)
- [#1160](https://github.com/nf-core/ampliseq/pull/1160) - Add `--consolidate_taxonomies driver` with `--consolidation_rules`, a rules table (a preset name or a CSV with the columns `driver,rank,taxon,target`) that hands ASVs to other databases or classifiers depending on the driver's own classification, and the preset `ssu_rrna`. The table also decides which DADA2, SINTAX and VSEARCH-LCA databases run, and the number of ASVs per rule is published as `consolidated_taxonomy/*.rule_counts.tsv`. Experimental (by @erikrikarddaniel)

### `Changed`

- [#1141](https://github.com/nf-core/ampliseq/pull/1141) - Change version to 3.2.0dev (by @d4straub)
- [#1153](https://github.com/nf-core/ampliseq/pull/1153) - `--consolidate_taxonomies most-specific` and `score` are now documented as experimental, since the methods have not been benchmarked (by @erikrikarddaniel)
- [#1157](https://github.com/nf-core/ampliseq/pull/1157) - `EPANG_PLACE` requests memory according to the size of the reference tree and the rate categories of the model, never less than 50 GB. The full-size test places only archaeal ASVs, since the new bacterial tree needs more memory than it has (by @erikrikarddaniel)
- [#1158](https://github.com/nf-core/ampliseq/pull/1158) - Count FASTQ reads with `seqtk size` instead of on the head node (by @maxulysse)
- [#1159](https://github.com/nf-core/ampliseq/pull/1159) - The workflow reads `--dada_ref_taxonomy`, `--sintax_ref_taxonomy` and `--vsearch_lca_ref_taxonomy` once and passes the database keys to `FORMAT_TAXONOMY_SINTAX`, `FORMAT_TAXONOMY_VSEARCH_LCA`, `FORMAT_TAXRESULTS_SINTAX` and `SUMMARY_REPORT` as inputs, in preparation for the consolidation rules table; no change in behaviour (by @erikrikarddaniel)
- [#1161](https://github.com/nf-core/ampliseq/pull/1161) - Bump version to 3.2.0 (by @d4straub)

### `Fixed`

- [#1143](https://github.com/nf-core/ampliseq/pull/1143) - SINTAX with UNITE 9.0 and 10.0 (`unite-fungi`, `unite-alleuk` and their `=9.0` and `=10.0` versions) no longer splits the species epithet off as the SH; the SH is only split off when the species label ends in one. Fixes [#1139](https://github.com/nf-core/ampliseq/issues/1139) (by @stev004)
- [#1149](https://github.com/nf-core/ampliseq/pull/1149) - Update the nf-core template to 4.2.2; this updates `fastqc` to 0.13.0, `nf-schema` to 2.7.3 and `nft-utils` to 1.2.1, and regenerates the container configs, and the RO-Crate metadata (by @d4straub)
- [#1150](https://github.com/nf-core/ampliseq/pull/1150) - Remove duplicate `Make a cache directory for the container images` and `count_initial` steps in `.github/workflows/download_pipeline.yml` that introduced a duplicate step id and kept the download workflow from running (by @d4straub)
- [#1151](https://github.com/nf-core/ampliseq/pull/1151) - DECONTAM no longer fails when control samples are missing from the abundance table (filtered out earlier in the pipeline), and stops with an actionable message when no usable decontamination input is left, when `--decontam notcontaminant` has no negative control sample, or when the selected method requires an input that is missing, instead of removing nothing silently; DADA2_MERGE no longer over-strips the `_1` suffix from single-end sample names ending in `_1` (e.g. `sampleID_1`), so abundance-table and metadata sample names match (reported by @johnne, fixed by @d4straub)
- [#1152](https://github.com/nf-core/ampliseq/pull/1152) - `--consolidate_taxonomies most-specific` and `score` no longer count PR2 placeholder names (`Genus_sp.`, `Order_X`, `Order_XX` etc.) as resolved ranks, which made PR2 win many bacterial ASVs over databases with real names at those ranks. Fixes [#1147](https://github.com/nf-core/ampliseq/issues/1147) (by @erikrikarddaniel)
- [#1154](https://github.com/nf-core/ampliseq/pull/1154) - DADA2 `assignTaxonomy` returns wrong taxa without an error for references with more than 65,535 distinct headers ([benjjneb/dada2#2222](https://github.com/benjjneb/dada2/issues/2222)). For pre-configured databases above that limit, `gtdb=R11-RS232`, `gtdb=R10-RS226`, `sbdi-gtdb=R11-RS232-2` (the default), `sbdi-gtdb=R11-RS232-1` and `coidb`, the `assignTaxonomy` headers now end at genus, and species come only from `addSpecies` (`Species_exact`). A `--dada_ref_tax_custom` file above the limit stops the pipeline. Reported in [#1148](https://github.com/nf-core/ampliseq/issues/1148) (by @erikrikarddaniel)
- [#1155](https://github.com/nf-core/ampliseq/pull/1155) - Correct the metadata of the `sbdi-gtdb=R11-RS232-1` entry in `--dada_ref_taxonomy` and `--sintax_ref_taxonomy`: the title said R10-RS232-1, and the citation and `dbversion` pointed to a different figshare version than the R11 files (now version 11, `doi: 10.17044/scilifelab.14869077.v11`). The title of `sbdi-gtdb=R06-RS202-3` said R06-RS202-1. Part of [#1148](https://github.com/nf-core/ampliseq/issues/1148) (reported by @pragermh)
- [#1160](https://github.com/nf-core/ampliseq/pull/1160) - The proposed methods section of the summary report names the VSEARCH-LCA database and its citation instead of "a user provided reference database" (by @erikrikarddaniel)
- [#1165](https://github.com/nf-core/ampliseq/pull/1165) - `DADA2_ADDSPECIES` no longer fails when a DADA2 taxonomy chunk holds exactly one ASV, that is when the number of ASVs is one more than a multiple of the chunk size, including a single ASV. Fixes [#1164](https://github.com/nf-core/ampliseq/issues/1164) (by @assemkadry)
- [#1166](https://github.com/nf-core/ampliseq/pull/1166) - With `--consolidate_taxonomies driver`, the pipeline warns about a differing `--dada_ref_taxonomy` when the value names a database that the rules table does not use (by @d4straub)

### `Dependencies`

| software | previously | now    |
| -------- | ---------- | ------ |
| fastqc   | 0.12.1     | 0.13.0 |

### `Removed`

## nf-core/ampliseq version 3.1.0 - [2026-10-28]

### `Added`

- [#1123](https://github.com/nf-core/ampliseq/pull/1123) - `--sintax_ref_taxonomy` now accepts all databases available for DADA2 (SILVA, GTDB, SBDI-GTDB, RDP, Greengenes2, PR2, GloSED, MIDORI2-CO1, Zehr-nifH), in addition to COIDB and UNITE; requested in [#618](https://github.com/nf-core/ampliseq/issues/618) (by @erikrikarddaniel)
- [#1133](https://github.com/nf-core/ampliseq/pull/1133) - `--consolidate_taxonomies most-specific` now also picks a winner per ASV across classifiers when DADA2, SINTAX and VSEARCH-LCA are run together; the result is published in `consolidated_taxonomy/`, reported in the summary report and available as `consolidated_across_classifiers_*` R objects; consolidated tables have a new `classifier` column next to `database` ([#1061](https://github.com/nf-core/ampliseq/issues/1061)) (by @erikrikarddaniel, reviewed by @d4straub)

### `Changed`

- [#1122](https://github.com/nf-core/ampliseq/pull/1122) - README lists what the metro map does not show and the optional steps missing from the pipeline summary; removed the citation and format script of the BOLD Plantae databases, which were removed in 2.15.0 (by @erikrikarddaniel)
- [#1124](https://github.com/nf-core/ampliseq/pull/1124) - The `--consolidate_taxonomies` help and usage documentation now state that DADA2 bootstrap values are not known to be comparable between databases, so `score` may favour one database for reasons unrelated to accuracy ([#1113](https://github.com/nf-core/ampliseq/issues/1113)) (by @erikrikarddaniel)
- [#1134](https://github.com/nf-core/ampliseq/pull/1134) - CI runs the conda tests on runners with 32 GB or more of memory: `-profile test_savont` with GTDB needs about 11 GB for DADA2 `assignTaxonomy` and was cancelled on 16 GB runners (by @erikrikarddaniel)
- [#1136](https://github.com/nf-core/ampliseq/pull/1136) - Launch the AWS tests with `seqeralabs/action-seqera-launch` and the v2 syntax parser, and stop uploading the debug log as an artifact (by @erikrikarddaniel)

### `Fixed`

- [#1119](https://github.com/nf-core/ampliseq/pull/1119) - DADA2 `addSpecies` no longer runs out of memory with the SILVA 144 database: SILVA 144 is classified in chunks of 2000 ASVs instead of 10000. A database can set its own chunk size with `chunksize` in `conf/ref_databases.config`; `--dada_assign_chunksize` overrides it (by @erikrikarddaniel)
- [#1126](https://github.com/nf-core/ampliseq/pull/1126) - Made params `config_profile_*` optional/nullable with nextflow v26.10.x (reported by @ebete, fix by @d4straub)
- [#1132](https://github.com/nf-core/ampliseq/pull/1132) - The MIDORI2 databases (`midori2-co1`) for `--sintax_ref_taxonomy` and `--vsearch_lca_ref_taxonomy` could not be downloaded because `reference-midori.info` no longer serves them; they are now downloaded from Zenodo, and the CO1 file is extracted from the archive. `midori2-co1` is now release GB273, `midori2-co1=gb270` is kept and `midori2-co1=gb273` added. `midori2-co1` and `midori2-co1=gb250` are removed from `--dada_ref_taxonomy`: GB250 is not on Zenodo, and DADA2 `assignTaxonomy` cannot use the newer files because they hold more distinct taxonomy strings than its limit of 65,535. Fixes [#1130](https://github.com/nf-core/ampliseq/issues/1130) (by @erikrikarddaniel)

### `Dependencies`

- [#1127](https://github.com/nf-core/ampliseq/pull/1127) - Update Savont (by @d4straub)

| software | previously | now   |
| -------- | ---------- | ----- |
| Savont   | 0.7.0      | 0.8.0 |

## nf-core/ampliseq version 3.0.0 - [2026-10-09]

### `Added`

- [#1021](https://github.com/nf-core/ampliseq/pull/1021),[#1023](https://github.com/nf-core/ampliseq/pull/1023),[#1025](https://github.com/nf-core/ampliseq/pull/1025),[#1048](https://github.com/nf-core/ampliseq/pull/1048),[#1054](https://github.com/nf-core/ampliseq/pull/1054),[#1094](https://github.com/nf-core/ampliseq/pull/1094),[#1102](https://github.com/nf-core/ampliseq/pull/1102),[#1104](https://github.com/nf-core/ampliseq/pull/1104) - Comparison of observed ASVs and taxonomic profiles against expected data is now available with `--expected_*` parameters (by @d4straub, reviewed by @erikrikarddaniel)
- [#1022](https://github.com/nf-core/ampliseq/issues/1022) - added new GloSED database for classification of Eukaryotic ITS. Not support for SH numbers as of yet. (by @tom-brekke)
- [#1026](https://github.com/nf-core/ampliseq/pull/1026),[#1046](https://github.com/nf-core/ampliseq/pull/1046),[#1049](https://github.com/nf-core/ampliseq/pull/1049),[#1079](https://github.com/nf-core/ampliseq/pull/1079),[#1103](https://github.com/nf-core/ampliseq/pull/1103) - Add support for Oxford Nanopore Technology (ONT) R10.4 sequencing (preferably with SUP basecalling) with Savont (by @d4straub & @erikrikarddaniel)
- [#1042](https://github.com/nf-core/ampliseq/pull/1042),[#1045](https://github.com/nf-core/ampliseq/pull/1045),[#1050](https://github.com/nf-core/ampliseq/pull/1050),[#1108](https://github.com/nf-core/ampliseq/pull/1108) - DADA2 taxonomy tables (`ASV_tax.*.tsv`, `ASV_tax_species.*.tsv`) now include one `<rank>_confidence` column per rank, in addition to the existing overall `confidence` column; they are left out of the phyloseq and TreeSummarizedExperiment objects (by @erikrikarddaniel)
- [#1042](https://github.com/nf-core/ampliseq/pull/1042) - Added CI test coverage for `--addsh`, which previously had none (`test_pacbio_its` now also runs DADA2 taxonomy against the UNITE database it already uses for SINTAX) (by @erikrikarddaniel)
- [#1052](https://github.com/nf-core/ampliseq/pull/1052),[#1094](https://github.com/nf-core/ampliseq/pull/1094),[#1116](https://github.com/nf-core/ampliseq/pull/1116) - Added `summary_tables/ampliseq.counts.tsv.gz`, ASV counts in long format with consistent, lower-case column names, ready for analysis in R, Python or similar without pipeline-specific parsing; also written as Parquet by default, skip with `--skip_parquet_summary` (by @erikrikarddaniel)
- [#1056](https://github.com/nf-core/ampliseq/pull/1056) - `--dada_ref_taxonomy` now accepts a comma-separated list of databases (e.g. `gtdb,silva`), running DADA2 taxonomic classification against each; one full set of output files is published per listed database, and the first-listed database feeds every downstream step that expects a single taxonomy (consolidating multiple databases into one is planned as a future addition) (by @erikrikarddaniel)
- [#1062](https://github.com/nf-core/ampliseq/pull/1062),[#1105](https://github.com/nf-core/ampliseq/pull/1105),[#1112](https://github.com/nf-core/ampliseq/pull/1112) - Added `--consolidate_taxonomies` (`first` by default, `most-specific` or `score`) to pick a per-ASV winning database across multiple `--dada_ref_taxonomy` databases, instead of always using the first-listed one; the winning result is published as `dada2/ASV_tax.consolidated.<method>.tsv` (by @erikrikarddaniel)
- [#1063](https://github.com/nf-core/ampliseq/pull/1063),[#1107](https://github.com/nf-core/ampliseq/pull/1107) - Added `summary_tables/ampliseq.taxonomy.<classifier>.<database>.tsv.gz`, one taxonomy table per classifier and database, with per-ASV barrnap, decontam and filter annotations ([documentation](docs/output.md#summary-tables)) (by @erikrikarddaniel)
- [#1065](https://github.com/nf-core/ampliseq/pull/1065) - New `--max_ee_r` overrides `--max_ee` for reverse reads only (paired-end Illumina data), for runs where read quality drops on the reverse read only (fixes [#1037](https://github.com/nf-core/ampliseq/issues/1037)) (by @erikrikarddaniel)
- [#1066](https://github.com/nf-core/ampliseq/pull/1066) - Added `--sintax_cutoff` parameter (maintaining the default: 0.8). (by @pieterprovoost)
- [#1070](https://github.com/nf-core/ampliseq/pull/1070) - VSEARCH LCA now also publishes the raw `--blast6out` hit table (`ASV_tax_vsearch_lca.*.txt` / `ASV_ITS_tax_vsearch_lca.*.txt`) alongside the existing LCA and taxonomy TSV outputs (by @pieterprovoost)
- [#1078](https://github.com/nf-core/ampliseq/pull/1078),[#1094](https://github.com/nf-core/ampliseq/pull/1094) - Added DADA2 reference taxonomic databases SILVA 144 (`silva` & `silva=144`) and Kraken2 from June 2026 (`standard` & `standard=20260626`) (by @d4straub)

### `Changed`

- [#1018](https://github.com/nf-core/ampliseq/pull/1018) - Change version to 2.19.0dev (by @d4straub)
- [#1027](https://github.com/nf-core/ampliseq/pull/1027),[#1094](https://github.com/nf-core/ampliseq/pull/1094),[#1114](https://github.com/nf-core/ampliseq/pull/1114) - Changed parameters, including the default of `--sample_inference` from `independent` to `pooled` and `--dada_taxonomy_rc` isnt enforced with IonTorrent and PacBio any more (by @d4straub)

| previously                 | now                           | comment                                    |
| -------------------------- | ----------------------------- | ------------------------------------------ |
| --nanopore                 | --sequencing_type nanopore    |                                            |
| --pacbio                   | --sequencing_type pacbio      |                                            |
| --iontorrent               | --sequencing_type iontorrent  |                                            |
| --single_end               | --sequencing_type illumina_se |                                            |
| default                    | --sequencing_type illumina_pe | default                                    |
|                            | --asv_calling auto            | default                                    |
| default                    | --asv_calling dada2           | new                                        |
|                            | --asv_calling savont          | new                                        |
| --illumina_pe_its          | --illumina_pe_readthrough     |                                            |
| --extension                |                               | removed                                    |
| --input_folder             |                               | removed, use `--input`                     |
| --multiple_sequencing_runs |                               | removed, use the `run` column of `--input` |
| --FW_primer                | --primer_fwd                  |                                            |
| --RV_primer                | --primer_rev                  |                                            |
| --classifier               | --qiime_classifier            |                                            |
| --sbdiexport               |                               | removed                                    |

- [#1028](https://github.com/nf-core/ampliseq/pull/1028) - Multi-region sample sheet via `--multiregion` had its header changed from `FW_primer` and `RV_primer` to `primer_fwd` and `primer_rev`, respectively. (by @d4straub)
- [#1032](https://github.com/nf-core/ampliseq/pull/1032) - Refactor the pipeline's parameter handling and initialization (by @erikrikarddaniel).
- [#1051](https://github.com/nf-core/ampliseq/pull/1051) - Continue #1032's parameter-handling refactor: `qiime2_ancom` and `qiime2_diversity` subworkflows now take all their flags (`ancom`, `ancombc`, `ancombc2`, `qiime_adonis_formula`) as explicit arguments instead of reading some directly from `params.*`; no behaviour change (by @erikrikarddaniel).
- [#1074](https://github.com/nf-core/ampliseq/pull/1074) - `--max_ee_r` is now covered by the existing `test_novaseq` profile instead of a dedicated test, removing the extra CI run added in [#1065](https://github.com/nf-core/ampliseq/pull/1065) (by @erikrikarddaniel)
- [#1084](https://github.com/nf-core/ampliseq/pull/1084) - The top taxonomic rank is now called `Domain` rather than `Kingdom` wherever the database holds a domain (Bacteria, Archaea, Eukaryota) there (fixes [#1059](https://github.com/nf-core/ampliseq/issues/1059)) (by @erikrikarddaniel)

| affects                                                                                  | previously                                   | now                                                                           |
| ---------------------------------------------------------------------------------------- | -------------------------------------------- | ----------------------------------------------------------------------------- |
| `--dada_ref_taxonomy` GTDB, SILVA 132/138/138.2, RDP, Greengenes2                        | `Kingdom`                                    | `Domain`                                                                      |
| `--dada_ref_taxonomy` SBDI-GTDB                                                          | `Domain`, `Kingdom` (domain repeated)        | `Domain`                                                                      |
| `--dada_ref_taxonomy` SILVA 144, PR2                                                     | `Domain`, `Kingdom`                          | unchanged                                                                     |
| UNITE, COIDB and the other SINTAX and VSEARCH-LCA databases                              | `Kingdom`                                    | unchanged, their top rank is a kingdom                                        |
| `--dada_ref_tax_custom` without `--dada_assign_taxlevels`                                | `Kingdom`                                    | unchanged                                                                     |
| DADA2 `ASV_tax*.tsv` and the phyloseq and TreeSummarizedExperiment objects built from it | `Kingdom` column                             | the database's own top rank, as above                                         |
| summary tables `ampliseq.taxonomy.*.tsv.gz`                                              | `kingdom` column for every database          | the database's own ranks in lower case; `domain` for QIIME2 and pplace        |
| `summary_report.html`, QIIME2 section                                                    | "classified at Kingdom level"                | "classified at Domain level"                                                  |
| `--consolidate_taxonomies`                                                               | output named after the first-listed database | unchanged, `Domain`/`Kingdom` still treated as one rank when matching columns |

- [#1087](https://github.com/nf-core/ampliseq/pull/1087) - Replaced the workflow overview figure with a simplified metro map. (by @d4straub)
- [#1088](https://github.com/nf-core/ampliseq/pull/1088),[#1094](https://github.com/nf-core/ampliseq/pull/1094) - Local modules and subworkflows moved from `<name>.nf` to `<name>/main.nf`, following the nf-core directory structure; every local module now has a `meta.yml` and an `environment.yml`, the latter a symlink for modules sharing an environment in `modules/local/envs/`; the unused QIIME2 2024.10 environment file is removed (by @erikrikarddaniel)
- [#1090](https://github.com/nf-core/ampliseq/pull/1090) - Change version to 3.0.0 (by @d4straub)
- [#1092](https://github.com/nf-core/ampliseq/pull/1092) - `RENAME_RAW_DATA_FILES` now runs in a Seqera container with bash and coreutils, so `-profile conda` and container profiles report the same bash version; trimmed code comments and corrected two typos in the documentation (by @erikrikarddaniel)

### `Fixed`

- [#1019](https://github.com/nf-core/ampliseq/pull/1019) - Improve channel assignment & improve some version reporting (by @d4straub)
- [#1034](https://github.com/nf-core/ampliseq/pull/1034) - Fix reading taxonomy tables when taxon names contain `#` (by @pieterprovoost)
- [#1038](https://github.com/nf-core/ampliseq/pull/1038) - Ensure that the ASV count matrix in exported R objects is consistently stored as integer regardless of the pipeline parameters (by @hindrek)
- [#1042](https://github.com/nf-core/ampliseq/pull/1042) - DADA2's `confidence` column was incorrectly included as an extra, spurious rank when building the taxonomy string imported into QIIME2; no longer included (by @erikrikarddaniel)
- [#1057](https://github.com/nf-core/ampliseq/pull/1057) - Fixed DADA2 read number tracking table sequence (reported by @Malytherin, fixed by @d4straub)
- [#1058](https://github.com/nf-core/ampliseq/pull/1058) - Fixed QIIME2 caching (reported by @luciazifcakova, fixed by @d4straub)
- [#1077](https://github.com/nf-core/ampliseq/pull/1077) - Template update for nf-core/tools version 4.1.0 (by @d4straub)
- [#1080](https://github.com/nf-core/ampliseq/pull/1080) - `SUMMARY_REPORT` no longer fails with "input file name collision" when `--report_abstract`, `--metadata`, `--input` or `--input_fasta` share a file name (fixes [#1073](https://github.com/nf-core/ampliseq/issues/1073)) (by @erikrikarddaniel)
- [#1082](https://github.com/nf-core/ampliseq/pull/1082) - Fixed two kinds of non-rank content in the taxonomy string imported into QIIME2: a rank that is empty for every ASV was rendered as the literal taxon `NA`, and the UNITE `SH` and COIDB `BOLD_bin` identifiers were treated as a taxonomic rank, adding a spurious extra level to the barplots and the rank-collapsed abundance tables (fixes [#1075](https://github.com/nf-core/ampliseq/issues/1075)) (by @erikrikarddaniel)
- [#1085](https://github.com/nf-core/ampliseq/pull/1085) - `QIIME2_EXPORT_RELTAX`, `QIIME2_FEATURETABLE_GROUP` and `QIIME2_INTREE` asked for 1 GB, less than QIIME2 needs to start, so their first attempt was killed for running out of memory; they now get 3 GB like the other QIIME2 processes (by @erikrikarddaniel)
- [#1086](https://github.com/nf-core/ampliseq/pull/1086) - The processes that reformat reference databases used a legacy Singularity image whose pull could hang indefinitely; they now use a Seqera container declaring every tool their scripts call (fixes [#1081](https://github.com/nf-core/ampliseq/issues/1081)) (by @erikrikarddaniel)
- [#1111](https://github.com/nf-core/ampliseq/pull/1111) - Pinned nf-schema 2.7.2 in AWS full-test launch config (by @d4straub)

### `Dependencies`

- [#1035](https://github.com/nf-core/ampliseq/pull/1035) - ITSxRust 0.2.2 to 0.3.0, reducing peak memory approximately six-fold on large inputs; extraction output is unchanged (by @ayobi)
- [#1077](https://github.com/nf-core/ampliseq/pull/1077) - MultiQC 1.34 to 1.35 (by @d4straub)
- [#1089](https://github.com/nf-core/ampliseq/pull/1089) - Updated nf-core modules and subworkflows, and removed the stale `mafft` pin from `.nf-core.yml` (by @erikrikarddaniel)

| software     | previously | now        |
| ------------ | ---------- | ---------- |
| ITSxRust     | 0.2.2      | 0.3.0      |
| Savont       |            | 0.7.0      |
| MultiQC      | 1.34       | 1.35       |
| gappa        | 0.8.0      | 0.9.0      |
| HMMER        | 3.3.2      | 3.4        |
| Nextflow     | 25.10.4    | 26.04.0    |
| Chopper      |            | 0.12.0b    |
| Porechop_ABI |            | 0.5.0post1 |
| DuckDB       |            | 1.5.5      |
| sed          | 4.7        | 4.10       |
| bash         | 5.0.17     | 5.2.37     |

### `Removed`

- [#1028](https://github.com/nf-core/ampliseq/pull/1028) - Removed support for the legacy sample sheet to simplify parsing (by @d4straub)
- [#1083](https://github.com/nf-core/ampliseq/pull/1083) - Removed `--sbdiexport` and the `SBDI/` output files; submission files for the Swedish Biodiversity Infrastructure will be produced by a separate pipeline instead. The SBDI-GTDB reference database is unaffected and remains the default for `--dada_ref_taxonomy` (closes [#1055](https://github.com/nf-core/ampliseq/issues/1055)) (by @erikrikarddaniel)
- [#1086](https://github.com/nf-core/ampliseq/pull/1086) - Removed the unused `taxref_reformat_phytoref.sh`; PhytoRef is included in PR2 (by @erikrikarddaniel)

## nf-core/ampliseq version 2.18.0 - 2026-06-18

### `Added`

- [#992](https://github.com/nf-core/ampliseq/pull/992) - Slack notification on status of AWS full test (by @d4straub)
- [#998](https://github.com/nf-core/ampliseq/pull/998) - Added taxonomic assignment with VSEARCH/LCA. This adds parameters `--vsearch_lca_ref_taxonomy` for built-in reference databases (supports `coidb`, `midori2-co1`, `unite-fungi`, `unite-alleuk`) and `--vsearch_lca_ref_tax_custom` for custom reference databases, as well as other VSEARCH/LCA related parameters. (by @pieterprovoost)
- [#1001](https://github.com/nf-core/ampliseq/pull/1001) - Add ANCOM-BC2 alongside ANCOM and ANCOM-BC (by @d4straub)
- [#1009](https://github.com/nf-core/ampliseq/pull/1009),[#1012](https://github.com/nf-core/ampliseq/pull/1012) - Add SBDI-GTDB and GTDB databases for release R11-RS232 (by @erikrikarddaniel)
- [#1011](https://github.com/nf-core/ampliseq/pull/1011) - Warn if read quality scores appear binned, but allow override with `--ignore_binned_quality` (by @d4straub)

### `Changed`

- [#1010](https://github.com/nf-core/ampliseq/pull/1010) - Profile `apptainer` uses now singularity container instead of converting docker containers (by @d4straub)
- [#1012](https://github.com/nf-core/ampliseq/pull/1012) - Changed default for `--dada_ref_taxonomy` from `silva=138.2` to `sbdi-gtdb=R11-RS232-1` (by @d4straub)
- [#1013](https://github.com/nf-core/ampliseq/pull/1013) - Bump pipeline version and add github handles to change documentation (by @d4straub)
- [#1016](https://github.com/nf-core/ampliseq/pull/1016) - Increase resources for several resource-limited processes (by @d4straub)

### `Fixed`

- [#993](https://github.com/nf-core/ampliseq/pull/993) - Rely on topics for software versions (by @d4straub)
- [#999](https://github.com/nf-core/ampliseq/pull/999) - Template update for nf-core/tools version 4.0.2 (by @d4straub)
- [#1009](https://github.com/nf-core/ampliseq/pull/1009) - Reintroduce phylogenetic placement in SBDI-GTDB trees (by @erikrikarddaniel)
- [#1009](https://github.com/nf-core/ampliseq/pull/1009) - Make sure clustalo is the default alignment program for phylogenetic placement, as the docs say (by @erikrikarddaniel)

### `Dependencies`

- [#998](https://github.com/nf-core/ampliseq/pull/998) - Added taxonomic assignment with VSEARCH/LCA. Updates samtools and vsearch. (by @pieterprovoost)
- [#999](https://github.com/nf-core/ampliseq/pull/999) - MultiQC 1.33 to 1.34 (by @d4straub)
- [#1000](https://github.com/nf-core/ampliseq/pull/1000) - QIIME2 2024.10.1 to 2026.04.0 (by @d4straub)
- [#1006](https://github.com/nf-core/ampliseq/pull/1006) - nf-schema from 2.5.1 to 2.7.2 (by @d4straub)

| software | previously | now       |
| -------- | ---------- | --------- |
| MultiQC  | 1.33       | 1.34      |
| QIIME2   | 2024.10.1  | 2026.04.0 |
| samtools | 1.16.1     | 1.21.1    |
| vsearch  | 2.21.1     | 2.31.0    |

### `Removed`

- [#992](https://github.com/nf-core/ampliseq/pull/992) - Remove hook_url from the pipeline configuration (by @d4straub)

## nf-core/ampliseq version 2.17.0 - 2026-04-13

### `Added`

- [#948](https://github.com/nf-core/ampliseq/pull/948),[#976](https://github.com/nf-core/ampliseq/pull/976) - Decontam as optional decontamination tool.
- [#949](https://github.com/nf-core/ampliseq/pull/949) - The dataset can be filtered for downstream analysis with the metadata sheet, for example to remove negative control samples meant for Decontam.
- [#959](https://github.com/nf-core/ampliseq/pull/959) - Add the possibility to place ASVs in the best matching tree through a spreadsheet with HMM profiles and corresponding reference trees (see [usage doc](https://github.com/nf-core/ampliseq/docs/usage.md#multiple-reference-phylogenetic-placement)).
- [#959](https://github.com/nf-core/ampliseq/pull/959) - Add archaeal and bacterial reference trees for phylogenetic placement to `sbdi-gtdb` reference database (see [usage doc](https://github.com/nf-core/ampliseq/docs/usage.md#placement-in-database-provided-phylogenies); only for the current release, i.e. R10-RS226-2).
- [#957](https://github.com/nf-core/ampliseq/pull/957),[#979](https://github.com/nf-core/ampliseq/pull/979) - Added ITSxRust as an optional alternative to ITSx for ITS region extraction via `--its_extractor itsxrust`.
- [#964](https://github.com/nf-core/ampliseq/pull/964),[#968](https://github.com/nf-core/ampliseq/pull/968) - Enabled local reference storage directory with `--ref_taxonomy_storage`.
- [#972](https://github.com/nf-core/ampliseq/pull/972) - Amended information about merging in the `overall_summary.tsv` and the summary report.
- [#978](https://github.com/nf-core/ampliseq/pull/978) - `--binned_quality` (string, comma separated quality bins) uses DADA2's built-in function to handle quality binned fastq data.
- [#981](https://github.com/nf-core/ampliseq/pull/981) - Standardized sample sheet column names to match nf-core conventions (legacy sample sheet is still valid)
- [#982](https://github.com/nf-core/ampliseq/pull/982) - Adds `--sintax_ref_tax_custom` and `--sintax_assign_taxlevels`.

### `Changed`

- [#960](https://github.com/nf-core/ampliseq/pull/960) - Export beta diversity distance matrix in tsv format.
- [#983](https://github.com/nf-core/ampliseq/pull/983),[#985](https://github.com/nf-core/ampliseq/pull/985) - Update documentation

### `Fixed`

- [#952](https://github.com/nf-core/ampliseq/pull/952) - Ensure paired FASTQ files stay aligned by generating reverse paths from forward files instead of sorting independently
- [#958](https://github.com/nf-core/ampliseq/pull/958),[#970](https://github.com/nf-core/ampliseq/pull/970),[#971](https://github.com/nf-core/ampliseq/pull/971) - Fix AWS tests
- [#966](https://github.com/nf-core/ampliseq/pull/966) - In multiregion analysis, omit samples with few reads across all regions
- [#969](https://github.com/nf-core/ampliseq/pull/969) - Fix checking for sbdiexport compatibility for newer nextflow versions
- [#984](https://github.com/nf-core/ampliseq/pull/984) - Adhere to strict syntax, incl. update to nf-core modules
- [#986](https://github.com/nf-core/ampliseq/pull/986) - Update database links from `https://scilifelab.figshare.com/ndownloader/files/` to `https://ndownloader.figshare.com/files/` to alleviate download issues.
- [#989](https://github.com/nf-core/ampliseq/pull/989) - Execute downstream analysis when using `--classifier`.

### `Dependencies`

- [#977](https://github.com/nf-core/ampliseq/pull/977) - Updated DADA2 1.34.0 to 1.38.0

| software | previously | now    |
| -------- | ---------- | ------ |
| decontam |            | 1.30.0 |
| DADA2    | 1.34.0     | 1.38.0 |

### `Removed`

- [#978](https://github.com/nf-core/ampliseq/pull/978) - `--illumina_novaseq` (boolean) was replaced by `--binned_quality` (string)

## nf-core/ampliseq version 2.16.1 - 2026-01-23

### `Added`

### `Changed`

### `Fixed`

- [#943](https://github.com/nf-core/ampliseq/pull/943) - Fix SciLifeLab Figshare urls for reference databases.
- [#942](https://github.com/nf-core/ampliseq/pull/942) - Nextflow strict syntax for non-nf-core-modules/workflows
- [#944](https://github.com/nf-core/ampliseq/pull/944) - Regions in multiple region analysis are now always properly sorted.

### `Dependencies`

### `Removed`

## nf-core/ampliseq version 2.16.0 - 2026-01-14

### `Added`

### `Changed`

- [#928](https://github.com/nf-core/ampliseq/pull/928) - Resource allocations were reduced for most smaller processes.
- [#931](https://github.com/nf-core/ampliseq/pull/931) - For `--dada_ref_taxonomy`, replace `sbdi-gtdb=R10-RS226-1` with updated database `sbdi-gtdb=R10-RS226-2` (see https://figshare.scilifelab.se/articles/dataset/SBDI_Sativa_curated_16S_GTDB_database/14869077/10)

### `Fixed`

- [#926](https://github.com/nf-core/ampliseq/pull/926),[932](https://github.com/nf-core/ampliseq/pull/932) - Template update for nf-core/tools version 3.5.1
- [#929](https://github.com/nf-core/ampliseq/pull/929),[#935](https://github.com/nf-core/ampliseq/pull/935) - A bug in a dependency of MultiQC can lead (rarely) to plot generation being omitted, without warning. In that case, the subsequent pipeline summary report failed previously, now it gracefully handles that issue.

### `Dependencies`

- [#936](https://github.com/nf-core/ampliseq/pull/936),[#940](https://github.com/nf-core/ampliseq/pull/940) - Updated some software versions

| software | previously | now       |
| -------- | ---------- | --------- |
| nextflow | >=25.04.0  | >=25.04.8 |
| Cutadapt | 4.6        | 5.2       |
| DADA2    | 1.30.0     | 1.34.0    |
| Phyloseq | 1.46.0     | 1.50.0    |
| MultiQC  | 1.29       | 1.33      |

### `Removed`

## nf-core/ampliseq version 2.15.0 - 2025-10-06

### `Added`

- [#909](https://github.com/nf-core/ampliseq/pull/909),[#914](https://github.com/nf-core/ampliseq/pull/914) - Parameter `--truncq` allows read truncation by quality score, where each read is truncated at the first instance of a quality score less than or equal to `truncq` (default value is 2). This quality score-based truncation occurs before read length truncation. If `--trunc_qmin` and `--trunc_rmin` are used to automatically calculate the values for `trunclenf` and `trunclenr` used for read length truncation, those calculations are based on the read metrics before quality score-based truncation (using `truncq`) is performed. `truncq` is passed directly as `truncQ` into DADA2's [filterAndTrim](https://rdrr.io/bioc/dada2/man/filterAndTrim.html) method.
- [#913](https://github.com/nf-core/ampliseq/pull/913) - Parameter `--dada_min_boot` allows the user to specify a minimum bootstrap confidence (out of 100 trials) for assigning a taxonomic level with DADA2's [assignTaxonomy](https://rdrr.io/bioc/dada2/man/assignTaxonomy.html) method.

### `Changed`

- [#903](https://github.com/nf-core/ampliseq/pull/903) - Corrects a broken link for _midori2-co1_ database.

### `Fixed`

- [#893](https://github.com/nf-core/ampliseq/pull/893),[#896](https://github.com/nf-core/ampliseq/pull/896),[#905](https://github.com/nf-core/ampliseq/pull/905),[#912](https://github.com/nf-core/ampliseq/pull/912) - Template update for nf-core/tools version 3.3.2 and reorganization of nf-test
- [#897](https://github.com/nf-core/ampliseq/pull/897) - Allow multiple region analysis with one sample.
- [#899](https://github.com/nf-core/ampliseq/pull/899) - With `--dada_ref_tax_custom` all chunks defined by `--dada_assign_chunksize` are now taxonomically annotated.
- [#904](https://github.com/nf-core/ampliseq/pull/904) - Update `untar` module.
- [#906](https://github.com/nf-core/ampliseq/pull/906) - Fix `--mergepairs_strategy "consensus"` causing an error in dada2_stats when analysing a run composed by only one sample.

### `Dependencies`

### `Removed`

- [#894](https://github.com/nf-core/ampliseq/pull/894) - Remove BOLD databases `plantae-bold-its1` & `plantae-bold-trnL`, for plant samples with markers ITS1 and trnL, versions 20240510. Database included low quality sequences.

## nf-core/ampliseq version 2.14.0 - 2025-05-23

### `Added`

- [#879](https://github.com/nf-core/ampliseq/pull/879) - Add `sbdi-gtdb=R10-RS226-1` as parameter to `--dada_ref_taxonomy` and make this version the default for `sbdi-gtdb`.
- [#882](https://github.com/nf-core/ampliseq/pull/882) - Add `gtdb=R10-RS226` as parameter to `--dada_ref_taxonomy` and make this version the default for `gtdb`.
- [#883](https://github.com/nf-core/ampliseq/pull/883) - Add BOLD databases `plantae-bold-its1` & `plantae-bold-trnL`, for plant samples with markers ITS1 and trnL, versions 20240510, for DADA2 as parameter to `--dada2_ref_taxonomy`.
- [#885](https://github.com/nf-core/ampliseq/pull/885) - Add `pr2=5.1.0` as parameter to `--dada_ref_taxonomy` and make this version the default for `pr2`.

### `Changed`

- [#871](https://github.com/nf-core/ampliseq/pull/871) - Multi-region analysis is now easier with custom databases. No alignment file of the reference sequences are needed.

| **Parameter**             | **Description**                                                                                         |
| ------------------------- | ------------------------------------------------------------------------------------------------------- |
| **sidle_ref_tax_custom**  | Changed: Previously three files, now one file: path to reference taxonomy strings                       |
| **sidle_ref_seq_custom**  | New: Path to reference taxonomy sequences in fasta format                                               |
| **sidle_ref_aln_custom**  | New: Path to multiple sequence alignment of reference taxonomy sequences in fasta format                |
| **sidle_ref_degenerates** | New: Only effective with `--sidle_ref_tax_custom`, filter reference sequences, default: 5               |
| **sidle_ref_cleaning**    | New: Arguments regarding ad-hoc cleaning, with `--sidle_ref_tax_custom` default is '--p-database silva' |

### `Fixed`

- [#872](https://github.com/nf-core/ampliseq/pull/872) - Follow nextflow's strict syntax
- [#876](https://github.com/nf-core/ampliseq/pull/876) - Pulled the updated vsearch/clusters module from nf-core to fix a bug where a wildcard expansion trigging an arguments-too-long error.
- [#878](https://github.com/nf-core/ampliseq/pull/878) - Downgraded nf-schema from 2.3.0 to 2.2.0 due to incompatibilities with nextflow stable versions 25.05 and newer
- [#881](https://github.com/nf-core/ampliseq/pull/881) - Template update for nf-core/tools version 3.2.1
- [#887](https://github.com/nf-core/ampliseq/pull/887) - Updated documentation to include all updates

### `Dependencies`

### `Removed`

## nf-core/ampliseq version 2.13.0 - 2025-04-04

### `Added`

- [#798](https://github.com/nf-core/ampliseq/pull/798) - Added SILVA version 138.2 of DADA2 taxonomy database: `silva=138.2` or `silva` as parameter to `--dada2_ref_taxonomy`
- [#801](https://github.com/nf-core/ampliseq/pull/801) - Parameter `--quality_type` allows specifying the type of quality scores in raw read data, by default `Auto` (i.e. default behavior did not change)
- [#804](https://github.com/nf-core/ampliseq/pull/804) - Added version 10 of Unite as parameter for `--dada_ref_taxonomy` (issue [#768](https://github.com/nf-core/ampliseq/issues/768))
- [#803](https://github.com/nf-core/ampliseq/pull/803),[#856](https://github.com/nf-core/ampliseq/pull/856) - New parameters introduced related to `--mergepairs_strategy`. These parameters would only be effective if `--mergepairs_strategy consensus` is set.
- [#807](https://github.com/nf-core/ampliseq/pull/807) - Export of TreeSummarizedExperiment R object by default, can be omitted with `--skip_tse`, also added ability to skip phyloseq R object generation with `--skip_phyloseq`
- [#833](https://github.com/nf-core/ampliseq/pull/833) - Add paths to updated version of SBDI-GTDB database.
- [#849](https://github.com/nf-core/ampliseq/pull/849) - Added Greengenes version 2024.09 of DADA2 taxonomy database: `greengenes2=2024.09` or `greengenes2` as parameter to `--dada2_ref_taxonomy`
- [#853](https://github.com/nf-core/ampliseq/pull/853) - Added Greengenes2 version 2024.09 for taxonomic classification with QIIME2: `greengenes2=2024.09` or `greengenes2` as parameter to `--qiime_ref_taxonomy`
- [#864](https://github.com/nf-core/ampliseq/pull/864) - Taxonomic assignment using DADA2 is done in chunks of 10,000 ASVs by default, the chunk size can be adjusted with `--dada_assign_chunksize`

| **New parameter**                          | **Description**                                                                           | **Default Value** |
| ------------------------------------------ | ----------------------------------------------------------------------------------------- | ----------------- |
| **quality_type**                           | Set the input data quality type for DADA2                                                 | "Auto"            |
| **mergepairs_strategy**                    | Choose the method of pair end merging strategy                                            | "merge"           |
| **mergepairs_consensus_match**             | The score assigned for each matching base pair during sequence alignment.                 | 1                 |
| **mergepairs_consensus_mismatch**          | The penalty score assigned for each mismatched base pair during sequence alignment.       | -2                |
| **mergepairs_consensus_gap**               | The penalty score assigned for each gap introduced during sequence alignment.             | -4                |
| **mergepairs_consensus_minoverlap**        | The minimum number of overlapping base pairs required to merge forward and reverse reads. | 12                |
| **mergepairs_consensus_maxmismatch**       | The maximum number of mismatches allowed within the overlapping region for merging reads. | 0                 |
| **mergepairs_consensus_percentile_cutoff** | The percentile cutoff determining the minimum observed overlap in the dataset.            | 0.001             |
| **skip_tse**                               | Skip generation of a TreeSummarizedExperiment R object                                    | false             |
| **skip_phyloseq**                          | Skip generation of a Phyloseq R object                                                    | false             |

### `Changed`

- [#803](https://github.com/nf-core/ampliseq/pull/803) - Changed DADA2_DENOISING : `--concatenate_reads` renaming to `--mergepairs_strategy` ; support new method named "consensus" by setting `--mergepairs_strategy consensus` ; changed options of `--mergepairs_strategy` from TRUE/FALSE (boolean) to ["merge", "concatenate", "consensus"].
- [#818](https://github.com/nf-core/ampliseq/pull/818) - Provide users the ability to not bump stack size in vsearch clustering.

### `Fixed`

- [#837](https://github.com/nf-core/ampliseq/pull/837) - Replaced zenodo.org/record to zenodo.org/records in ref_databases.config to reduce DB download failures
- [#800](https://github.com/nf-core/ampliseq/pull/800) - Fixed SH files for UNITE9.0, they were missing some entries due to a bug caused by API update in PlutoF
- [#808](https://github.com/nf-core/ampliseq/pull/808) - Add missing library declaration in R script.
- [#847](https://github.com/nf-core/ampliseq/pull/847) - update the `usage.md` about sample id format (no dashes allowed)
- [#832](https://github.com/nf-core/ampliseq/pull/832),[#848](https://github.com/nf-core/ampliseq/pull/848) - Add pattern to input fields
- [#845](https://github.com/nf-core/ampliseq/pull/845) - Template update for nf-core/tools version 3.2.0
- [#846](https://github.com/nf-core/ampliseq/pull/846) - Validation of sample sheet doesnt allow intergers for sampleID any more
- [#854](https://github.com/nf-core/ampliseq/pull/854),[#858](https://github.com/nf-core/ampliseq/pull/858) - QIIME2 and Sidle are now also available with conda/mamba
- [#862](https://github.com/nf-core/ampliseq/pull/862) - ITSx serves now as filter of the abundance table

### `Dependencies`

- [#797](https://github.com/nf-core/ampliseq/pull/797) - Update QIIME2
- [#845](https://github.com/nf-core/ampliseq/pull/845) - Update FASTQC module (no version change though) and MultiQC

| software | previously | now     |
| -------- | ---------- | ------- |
| QIIME2   | 2023.7     | 2024.10 |
| MultiQC  | 1.25.1     | 1.27    |

### `Removed`

- [#860](https://github.com/nf-core/ampliseq/pull/860) - Removed unused test profile `test_its_dada_taxonomy`.

## nf-core/ampliseq version 2.12.0 - 2024-11-14

### `Added`

- [#786](https://github.com/nf-core/ampliseq/pull/786) - Added version 20240904 of Kraken2 standard taxonomy database: `standard=20240904` or `standard` as parameter to `--kraken2_ref_taxonomy`

### `Changed`

- [#785](https://github.com/nf-core/ampliseq/pull/785) - replaced https://data.ace.uq.edu.au/public/gtdb/data by https://data.gtdb.ecogenomic.org for GTDB versions via `--dada_ref_taxonomy`

### `Fixed`

- [#785](https://github.com/nf-core/ampliseq/pull/785),[#795](https://github.com/nf-core/ampliseq/pull/795) - Template update for nf-core/tools version 3.0.2
- [#786](https://github.com/nf-core/ampliseq/pull/786) - Creation of the summary report was failing with `--dada_ref_taxonomy silva=132`
- [#792](https://github.com/nf-core/ampliseq/pull/792) - Remove white spaces in process tags to avoid errors on some systems

### `Dependencies`

- [#785](https://github.com/nf-core/ampliseq/pull/785) - Update MultiQC
- [#793](https://github.com/nf-core/ampliseq/pull/793) - Update Picrust2 and nf-core modules

| software | previously | now    |
| -------- | ---------- | ------ |
| MultiQC  | 1.21       | 1.25.1 |
| Kraken2  | 2.1.2      | 2.1.3  |
| Picrust2 | 2.5.2      | 2.5.3  |

### `Removed`

## nf-core/ampliseq version 2.11.0 - 2024-08-06

### `Added`

- [#765](https://github.com/nf-core/ampliseq/pull/765) - Added version R09-RS220 of curated GTDB 16S taxonomy: `sbdi-gtdb=R09-RS220-1` or `sbdi-gtdb` as parameter to `--dada_ref_taxonomy`
- [#766](https://github.com/nf-core/ampliseq/pull/766) - Added version 10 of Unite as parameter for `--sintax_ref_taxonomy`: `unite-fungi=10.0` and `unite-alleuk=10.0`

### `Changed`

- [#762](https://github.com/nf-core/ampliseq/pull/762) - Improved output documentation section "Optional ASV filtering" and parameter documentation
- [#766](https://github.com/nf-core/ampliseq/pull/766) - Modified warning filenames from `QIIME2_ANCOM` to avoid collisions
- [#766](https://github.com/nf-core/ampliseq/pull/766),[#769](https://github.com/nf-core/ampliseq/pull/769) - Disabled Unite databases from the `--qiime_ref_taxonomy` because of divergent results compared to the other classifiers

### `Fixed`

- [#761](https://github.com/nf-core/ampliseq/pull/761) - Some sample sheet checks were not applied due to changes in the metadata ["meta"] structure in version 2.9.0
- [#766](https://github.com/nf-core/ampliseq/pull/766) - Fixed broken urls for Unite databases (issue [#764](https://github.com/nf-core/ampliseq/issues/764))
- [#769](https://github.com/nf-core/ampliseq/pull/769) - Reference taxonomy database values were not properly validated in versions 2.9.0 and 2.10.0

### `Dependencies`

### `Removed`

## nf-core/ampliseq version 2.10.0 - 2024-06-27

### `Added`

- [#751](https://github.com/nf-core/ampliseq/pull/751) - Added version R08-RS214 of curated GTDB 16S taxonomy: `sbdi-gtdb=R08-RS214-1` or `sbdi-gtdb` as parameter to `--dada_ref_taxonomy`
- [#752](https://github.com/nf-core/ampliseq/pull/752) - Added version R09-RS220 of GTDB 16S taxonomy: `gtdb=R09-RS220` or `gtdb` as parameter to `--dada_ref_taxonomy`
- [#753](https://github.com/nf-core/ampliseq/pull/753), [#756](https://github.com/nf-core/ampliseq/pull/756), [#757](https://github.com/nf-core/ampliseq/pull/757) - ANCOM-BC via QIIME2 can be used with `--ancombc`, `--ancombc_formula`, and `--ancombc_formula_reflvl`, plotting can be modified with thresholds `--ancombc_effect_size` and `--ancombc_significance`

### `Changed`

- [#749](https://github.com/nf-core/ampliseq/pull/749) - Create barplot also when no metadata is given
- [#753](https://github.com/nf-core/ampliseq/pull/753) - ANCOM via QIIME2 is not run anymore by default but on request whith `--ancom`, therefore `--skip_ancom` was removed

### `Fixed`

- [#747](https://github.com/nf-core/ampliseq/pull/747) - Template update for nf-core/tools version 2.14.1
- [#748](https://github.com/nf-core/ampliseq/pull/748) - Updating misleading error message and documentation
- [#750](https://github.com/nf-core/ampliseq/pull/750) - Numbers in `overall_summary.tsv` were fixed (sometimes misleading in 2.9.0 for columns "denoised[F/R]", "merged", and "nochim")

### `Dependencies`

### `Removed`

- [#753](https://github.com/nf-core/ampliseq/pull/753) - `--skip_ancom` was removed

## nf-core/ampliseq version 2.9.0 - 2024-04-03

### `Added`

- [#700](https://github.com/nf-core/ampliseq/pull/700) - Optional `--save_intermediates` to publish QIIME2 data objects (.qza) and visualisation objects (.qzv)
- [#702](https://github.com/nf-core/ampliseq/pull/702),[#723](https://github.com/nf-core/ampliseq/pull/723),[#728](https://github.com/nf-core/ampliseq/pull/728),[#729](https://github.com/nf-core/ampliseq/pull/729) - Add multiple regions analysis (including 5R / SMURF / q2-sidle)

### `Changed`

- [#719](https://github.com/nf-core/ampliseq/pull/719) - Versions of all (instead of selected) processes are now exported to `pipeline_info/software_versions.yml`

### `Fixed`

- [#697](https://github.com/nf-core/ampliseq/pull/697),[#699](https://github.com/nf-core/ampliseq/pull/699),[#713](https://github.com/nf-core/ampliseq/pull/713) - Template update for nf-core/tools version 2.13.1
- [#711](https://github.com/nf-core/ampliseq/pull/711) - From r207 and onwards Archaea sequences were omitted when parsing GTDB databases. (This did not affect `sbdi-gtdb` databases, only `gtdb`.)
- [#715](https://github.com/nf-core/ampliseq/pull/715) - Fix filtering vsearch clusters for high number of clusters
- [#717](https://github.com/nf-core/ampliseq/pull/717) - Fix edge case for sorting file names by using radix method
- [#718](https://github.com/nf-core/ampliseq/pull/718) - Require a minimum sequence length of 50bp for taxonomic classifcation after using ITSx
- [#721](https://github.com/nf-core/ampliseq/pull/721) - Fix error `unknown recognition error type: groovyjarjarantlr4.v4.runtime.LexerNoViableAltException` caused by a missing `\` in nf-core module `pigz/uncompress` (which had no consequences but was confusing)
- [#722](https://github.com/nf-core/ampliseq/pull/722) - When barrnap detects several genes select the lowest e-value
- [#726](https://github.com/nf-core/ampliseq/pull/726) - Add fallback to `download_pipeline.yml` because the pipeline does not support stub runs ([#2846](https://github.com/nf-core/tools/pull/2846))

### `Dependencies`

- [#720](https://github.com/nf-core/ampliseq/pull/720) - Updated nf-core modules, DADA2, and Phyloseq

| software | previously | now    |
| -------- | ---------- | ------ |
| cutadapt | 3.4        | 4.6    |
| DADA2    | 1.28.0     | 1.30.0 |
| Phyloseq | 1.44.0     | 1.46.0 |

### `Removed`

- [#710](https://github.com/nf-core/ampliseq/pull/710) - Removed Phyloref from DADA2 reference option because it's part of PR2 5.0.0

## nf-core/ampliseq version 2.8.0 - 2024-01-16

### `Added`

- [#666](https://github.com/nf-core/ampliseq/pull/666) - Added Greengenes2 database, version 2022.10, support for QIIME2 taxonomic classification.
- [#667](https://github.com/nf-core/ampliseq/pull/667),[#691](https://github.com/nf-core/ampliseq/pull/691) - Added `--qiime_ref_tax_custom` to permit custom reference database for QIIME2 taxonomic classification
- [#674](https://github.com/nf-core/ampliseq/pull/674) - Add PhytoRef database for DADA2 taxonomy assignment using `--dada_ref_taxonomy phytoref`
- [#675](https://github.com/nf-core/ampliseq/pull/675) - Add the Zehr lab nifH database for DADA2 taxonomy assignment using `--dada_ref_taxonomy zehr-nifh`
- [#681](https://github.com/nf-core/ampliseq/pull/681) - For DADA2, with `--dada_addspecies_allowmultiple` multiple exact species matches are reported and with `--dada_taxonomy_rc` reverse-complement matches are also considered in taxonomic classification

### `Changed`

- [#677](https://github.com/nf-core/ampliseq/pull/677) - Added cut_its information to SDBI export

### `Fixed`

- [#672](https://github.com/nf-core/ampliseq/pull/672),[#688](https://github.com/nf-core/ampliseq/pull/688),[#691](https://github.com/nf-core/ampliseq/pull/691) - Updated documentation
- [#676](https://github.com/nf-core/ampliseq/pull/676) - Phyloseq sometimes only produced one of multiple output files
- [#679](https://github.com/nf-core/ampliseq/pull/679) - Prevent masking low complexity regions by VSEARCH with lower case letters
- [#680](https://github.com/nf-core/ampliseq/pull/680),[#673](https://github.com/nf-core/ampliseq/pull/673) - Improved pipeline summary report & error messages
- [#683](https://github.com/nf-core/ampliseq/pull/683) - Template update for nf-core/tools version 2.11
- [#687](https://github.com/nf-core/ampliseq/pull/687) - Correct conda package for ASV SSU filtering

### `Dependencies`

### `Removed`

## nf-core/ampliseq version 2.7.1 - 2023-11-14

### `Added`

### `Changed`

- [#657](https://github.com/nf-core/ampliseq/pull/657) - Improved parameter descriptions and sequence

### `Fixed`

- [#655](https://github.com/nf-core/ampliseq/pull/655) - Added `NUMBA_CACHE_DIR` to fix downstream analysis with QIIME2 that failed on some systems
- [#656](https://github.com/nf-core/ampliseq/pull/656) - Moved conda-check to script-section and replaced `exit 1` with `error()`
- [#657](https://github.com/nf-core/ampliseq/pull/657) - Corrected inaccurate reporting of QIIME2 taxonomic classifications and ASV length filtering

### `Dependencies`

### `Removed`

## nf-core/ampliseq version 2.7.0 - 2023-10-20

### `Added`

- [#558](https://github.com/nf-core/ampliseq/pull/558),[#619](https://github.com/nf-core/ampliseq/pull/619),[#625](https://github.com/nf-core/ampliseq/pull/625),[#632](https://github.com/nf-core/ampliseq/pull/632),[#644](https://github.com/nf-core/ampliseq/pull/644) - Pipeline summary report
- [#615](https://github.com/nf-core/ampliseq/pull/615) - Phyloseq R object creation
- [#622](https://github.com/nf-core/ampliseq/pull/622) - ASV post-clustering with Vsearch
- [#637](https://github.com/nf-core/ampliseq/pull/637) - Taxonomic classification with Kraken2, parameter `--kraken2_ref_taxonomy`, `--kraken2_ref_tax_custom`, `--kraken2_assign_taxlevels`, `--kraken2_confidence`
- [#639](https://github.com/nf-core/ampliseq/pull/639) - GTDB release 214.1 for taxonomic classification with DADA2, using `--dada_ref_taxonomy gtdb` or `--dada_ref_taxonomy gtdb=R08-RS214`
- [#641](https://github.com/nf-core/ampliseq/pull/641) - Continue analysis even when individual files fail the filtering threshold, added parameter `--ignore_failed_filtering`

### `Changed`

- [#616](https://github.com/nf-core/ampliseq/pull/616) - When using a sample sheet with `--input` containing forward and reverse reads, specifying `--single_end` will only extract forward reads and treat the data as single ended instead of extracting forward and reverse reads.
- [#616](https://github.com/nf-core/ampliseq/pull/616) - `--input` was split into three params: (1) `--input` for samplesheet, (2) `--input_fasta` for ASV/OTU fasta input, (3) `--input_folder` direct FASTQ input

| Param updated | Param old | Accepts                                  |
| ------------- | --------- | ---------------------------------------- |
| input         | input     | samplesheet, .tsv/.csv/.yml/.yaml        |
| input_fasta   | input     | ASV/OTU sequences, .fasta                |
| input_folder  | input     | Folder containing compressed fastq files |

- [#639](https://github.com/nf-core/ampliseq/pull/639) - `--dada_ref_taxonomy gtdb` points towards GTDB release 214.1 instead of GTDB release 207 for taxonomic classification with DADA2
- [#645](https://github.com/nf-core/ampliseq/pull/645) - Updated documentation, including workflow figure

### `Fixed`

- [#605](https://github.com/nf-core/ampliseq/pull/605) - Make `--sbdiexport` compatible with PR2 version 5.0.0
- [#614](https://github.com/nf-core/ampliseq/pull/614),[#620](https://github.com/nf-core/ampliseq/pull/620),[#642](https://github.com/nf-core/ampliseq/pull/642) - Template update for nf-core/tools version 2.10
- [#617](https://github.com/nf-core/ampliseq/pull/617) - Fix database compatibility check for `--sbdiexport`
- [#628](https://github.com/nf-core/ampliseq/pull/628) - Fix edge case for sample sheet input when using specific combinations of sampleID and forwardReads or reverseReads that will forward one file too much to cutadapt
- [#630](https://github.com/nf-core/ampliseq/pull/630) - ASV rRNA (barrnap), length, and codon filter now work with ASV fasta file input
- [#633](https://github.com/nf-core/ampliseq/pull/633) - UNIFRAC in QIIME2_DIVERSITY_CORE is now prevented from using a GPU to avoid errors
- [#643](https://github.com/nf-core/ampliseq/pull/643) - Fix using `--skip_dada_addspecies` without `--dada_ref_tax_custom_sp` which was broken in 2.6.0 & 2.6.1
- [#647](https://github.com/nf-core/ampliseq/pull/647) - Update of credits

### `Dependencies`

- [#646](https://github.com/nf-core/ampliseq/pull/646) - Updated dependencies, see below:

| software | previously | now    |
| -------- | ---------- | ------ |
| FASTQC   | 0.11.9     | 0.12.1 |
| DADA2    | 1.22.0     | 1.28.0 |
| PICRUSt2 | 2.5.0      | 2.5.2  |
| QIIME2   | 2022.11    | 2023.7 |

### `Removed`

## nf-core/ampliseq version 2.6.1 - 2023-06-28

### `Fixed`

- [#603](https://github.com/nf-core/ampliseq/pull/603) - Fix all containers registry

## nf-core/ampliseq version 2.6.0 - 2023-06-27

### `Added`

- [#580](https://github.com/nf-core/ampliseq/pull/580) - Add NF-TEST pipeline end-to-end tests for existing CI tests
- [#591](https://github.com/nf-core/ampliseq/pull/591) - New version of the Unite taxonomy databases: 9.0
- [#596](https://github.com/nf-core/ampliseq/pull/596) - New version of the PR2 taxonomy database: 5.0.0, only available with DADA2 (`--dada_ref_taxonomy`)
- [#564](https://github.com/nf-core/ampliseq/pull/564),[#567](https://github.com/nf-core/ampliseq/pull/567),[#582](https://github.com/nf-core/ampliseq/pull/582) - Added phylogenetic placement
- [#577](https://github.com/nf-core/ampliseq/pull/577) - Added SINTAX for taxonomic classification
- [#575](https://github.com/nf-core/ampliseq/pull/575), [#586](https://github.com/nf-core/ampliseq/pull/586) - Added filtering step for stop codons for ASVs that are of coding regions.
- [#597](https://github.com/nf-core/ampliseq/pull/597) - Samples with less reads than specified with `--min_read_counts` (default: 1) stop the pipeline, previously the threshold was 1KB in size.

### `Changed`

- [#580](https://github.com/nf-core/ampliseq/pull/580) - GitHub Actions CI - pull_request to `dev` tests with NXF_VER `latest-everything` & pull_request to `master` tests with NXF_VER `22.10.1` & `latest-everything`
- [#563](https://github.com/nf-core/ampliseq/pull/563) - Renamed DADA2 taxonomic classification files to include the chosen reference taxonomy abbreviation.
- [#567](https://github.com/nf-core/ampliseq/pull/567) - Renamed `--dada_tax_agglom_min` and `--qiime_tax_agglom_min` to `--tax_agglom_min` and `--dada_tax_agglom_max` and `--qiime_tax_agglom_max` to `--tax_agglom_max`
- [#598](https://github.com/nf-core/ampliseq/pull/598) - Updated Workflow figure with SINTAX and phylogenetic placement
- [#599](https://github.com/nf-core/ampliseq/pull/599) - For exact species assignment (DADA2's addSpecies) PR2 taxonomy database (e.g. `--dada_ref_taxonomy pr2`) now excludes any taxa that end with " sp.".

### `Fixed`

- [#553](https://github.com/nf-core/ampliseq/pull/553) - Handle empty barrnap results files
- [#554](https://github.com/nf-core/ampliseq/pull/554) - Accept taxonomy strings that contain `#`,`'`
- [#569](https://github.com/nf-core/ampliseq/pull/569) - Make header of overall_summary.tsv consistent between input data types
- [#573](https://github.com/nf-core/ampliseq/pull/573) - Avoid parser error for single-end data when an empty read file is detected
- [#578](https://github.com/nf-core/ampliseq/pull/578) - Template update for nf-core/tools version 2.8, including changing `System.exit(1)` to `Nextflow.error()`
- [#594](https://github.com/nf-core/ampliseq/pull/594) - Update metadata documentation
- [#595](https://github.com/nf-core/ampliseq/pull/595) - Closing gaps in rarefaction depth for diversity calculations (`mindepth` in QIIME2_DIVERSITY_CORE)

### `Dependencies`

### `Removed`

## nf-core/ampliseq version 2.5.0 - 2023-03-02

### `Added`

- [#518](https://github.com/nf-core/ampliseq/pull/518),[#534](https://github.com/nf-core/ampliseq/pull/534) - Add COIDB DADA2 reference taxonomy database
- [#521](https://github.com/nf-core/ampliseq/pull/521) - Export svg in addition to pdf files for quality plots from DADA2
- [#538](https://github.com/nf-core/ampliseq/pull/538) - Parameter `--diversity_rarefaction_depth` controls the minimum rarefaction depth for diversity analysis, this allows increasing the rarefaction depth at the cost of excluding low count samples. Parameter `--ancom_sample_min_count` sets the minimum sample counts to retain a sample for ANCOM analysis.

### `Changed`

- [#537](https://github.com/nf-core/ampliseq/pull/537) - Update output generated with option sbdi-export
- [#541](https://github.com/nf-core/ampliseq/pull/541) - Remove adjustments of taxonomic levels for RDP & SILVA & GTDB & UNITE database for DADA2 taxonomic classification, reduced default of `--dada_tax_agglom_max` from 7 to 6
- [#548](https://github.com/nf-core/ampliseq/pull/548) - `--filter_ssu` accepted any barrnap hit to a kingdom (domain) (any occurence in resulting gff) to choose an ASV, now only ASVs with the kingdom (domain) that has the lowest evalue are accepted.

### `Fixed`

- [#513](https://github.com/nf-core/ampliseq/pull/513) - Template update for nf-core/tools version 2.7.2
- [#519](https://github.com/nf-core/ampliseq/pull/519) - Adding the pipeline reference to the MultiQC report
- [#520](https://github.com/nf-core/ampliseq/pull/520),[#530](https://github.com/nf-core/ampliseq/pull/530) - Fix conda packages
- [#531](https://github.com/nf-core/ampliseq/pull/531),[#546](https://github.com/nf-core/ampliseq/pull/546) - Update documentation
- [#535](https://github.com/nf-core/ampliseq/pull/535) - Make sure barrnap runs with fasta input
- [#544](https://github.com/nf-core/ampliseq/pull/544) - Adding module to fix header in fasta input if needed

### `Dependencies`

- [#528](https://github.com/nf-core/ampliseq/pull/528) - Updated QIIME2

| Tool   | Previous version | New version |
| ------ | ---------------- | ----------- |
| QIIME2 | 2022.8           | 2022.11     |

### `Removed`

- [#513](https://github.com/nf-core/ampliseq/pull/513) - Removed parameter `--enable_conda`.

## nf-core/ampliseq version 2.4.1 - 2022-12-07

### `Added`

- [#494](https://github.com/nf-core/ampliseq/pull/494) - `--metadata_category_barplot` accepts a comma separated list of metadata categories and plots for each barplots with average relative abundance.

### `Changed`

- [#492](https://github.com/nf-core/ampliseq/pull/492) - `--qiime_adonis_formula` accepts a comma separated list of formulas.

### `Fixed`

- [#486](https://github.com/nf-core/ampliseq/pull/486) - Fixed typo in error message stating `--skip_classifer` instead of `--classifier`.
- [#487](https://github.com/nf-core/ampliseq/pull/487),[#488](https://github.com/nf-core/ampliseq/pull/488) - Update stale links in usage documentation.
- [#489](https://github.com/nf-core/ampliseq/pull/489) - Reduce linting warnings for nf-core tools version 2.5.1.
- [#491](https://github.com/nf-core/ampliseq/pull/491) - Make output from --addSH match UNITE format by replacing spaces with underscores.
- [#495](https://github.com/nf-core/ampliseq/pull/495) - Template update for nf-core/tools version 2.6
- [#501](https://github.com/nf-core/ampliseq/pull/501) - Check for empty fields in samplesheet column "run" and raise an appropriate error.
- [#503](https://github.com/nf-core/ampliseq/pull/503) - Changed environment for formatting databases.
- [#504](https://github.com/nf-core/ampliseq/pull/504) - Fixed warnings with nextflow 22.10 (and later) about processes that are defined more than once.

### `Dependencies`

| Tool   | Previous version | New version |
| ------ | ---------------- | ----------- |
| QIIME2 | 2021.8           | 2022.8      |

### `Removed`

## nf-core/ampliseq version 2.4.0 - 2022-09-07

### `Added`

- [#456](https://github.com/nf-core/ampliseq/pull/456) - An optional ASV length filter can be activated using `--min_len_asv <int>` and/or `--max_len_asv <int>`.
- [#458](https://github.com/nf-core/ampliseq/pull/458) - Samplesheet, ASV fasta file, and/or metadata sheet is now exported into `<results>/input/`
- [#459](https://github.com/nf-core/ampliseq/pull/459) - MIDORI2 CO1 database with keys `midori2-co1=gb250` and `midori2-co1` for `--dada_ref_taxonomy`
- [#460](https://github.com/nf-core/ampliseq/pull/460) - Taxonomic ranks for DADA2 taxonomic classification can be now adjusted using `--dada_assign_taxlevels <comma separated string>`.
- [#461](https://github.com/nf-core/ampliseq/pull/461) - A custom DADA2 reference taxonomy database can now be used with `--dada_ref_tax_custom` and `--dada_ref_tax_custom_sp`, typically accompanied by `--dada_assign_taxlevels`.
- [#446](https://github.com/nf-core/ampliseq/pull/446),[#467](https://github.com/nf-core/ampliseq/pull/467) - Binned quality scores from Illumina NovaSeq data can be now corrected with `--illumina_novaseq`.
- [#477](https://github.com/nf-core/ampliseq/pull/477) - QC plots of DADA2's plotQualityProfile are now also produced after preprocessing.
- [#478](https://github.com/nf-core/ampliseq/pull/478) - Added GTDB R07-RS207 DADA2 taxonomy reference databases

### `Changed`

- [#444](https://github.com/nf-core/ampliseq/pull/444),[#457](https://github.com/nf-core/ampliseq/pull/457),[#463](https://github.com/nf-core/ampliseq/pull/463),[#465](https://github.com/nf-core/ampliseq/pull/465),[#466](https://github.com/nf-core/ampliseq/pull/466),[#469](https://github.com/nf-core/ampliseq/pull/469) - Updated the documentation.
- [#445](https://github.com/nf-core/ampliseq/pull/445) - The minimum number of total bases to use for error rate learning by default is 1e8 (DADA2, learnErrors, nbases). Previously, samples were read in the provided order until enough reads were obtained (DADA2, learnErrors, randomize=FALSE). Now, samples are picked at random from those provided (DADA2, learnError, randomize=TRUE) and a seed is set.
- [#453](https://github.com/nf-core/ampliseq/pull/453) - Export a few more basic QIIME2 fragments (zipped files) that can be easily imported into the correct QIIME2 version for custom analysis.
- [#464](https://github.com/nf-core/ampliseq/pull/464) - Reported taxonomic classifications on species level based on DADA2's assignTaxonomy (approximations) is now listed in column "Species" while exact matches based on DADA2's addSpecies are now reported in column "Species_exact".

### `Fixed`

- [#448](https://github.com/nf-core/ampliseq/pull/448) - Updated SBDI export scripts to include Unite species hypothesis information if available.
- [#451](https://github.com/nf-core/ampliseq/pull/451) - Pairwise statistics will be now performed on a subset of metadata columns specified with `--metadata_category` instead of ignoring that setting.
- [#451](https://github.com/nf-core/ampliseq/pull/451) - Replace busybox with Ubuntu base image for GCP support.
- [#455](https://github.com/nf-core/ampliseq/pull/455) - Stop with descriptive error when only one of `--trunclenf` and `--trunclenr` is given, earlier it was silently ignored.
- [#474](https://github.com/nf-core/ampliseq/pull/474) - Template update for nf-core/tools version 2.5.1
- [#475](https://github.com/nf-core/ampliseq/pull/475) - Report software versions for DADA2_TAXONOMY

### `Dependencies`

- [#479](https://github.com/nf-core/ampliseq/pull/479) - Updated software

| Tool     | Previous version | New version |
| -------- | ---------------- | ----------- |
| PICRUSt2 | 2.4.2            | 2.5.0       |
| MultiQC  | 1.12             | 1.13a       |

### `Removed`

## nf-core/ampliseq version 2.3.2 - 2022-05-27

### `Added`

- [#429](https://github.com/nf-core/ampliseq/pull/429) - `--cutadapt_min_overlap` sets cutadapt's global minimum overlap (`-O`) and `--cutadapt_max_error_rate` sets cutadapt's global maximum error rate (`-e`) for trimming primer sequences.
- [#431](https://github.com/nf-core/ampliseq/pull/431) - `--skip_dada_quality` allows to skip quality check with DADA2. This is only allowed when `--trunclenf` and `--trunclenr` are set.
- [#434](https://github.com/nf-core/ampliseq/pull/434) - `--addsh` adds UNITE species hypothesis (SH) to the taxonomy. Only available for UNITE databases.

### `Changed`

- [#432](https://github.com/nf-core/ampliseq/pull/432) - The number of records to sample from a fastq file was decreased from 5e+06 to 5e+04 for plotQualityProfile (DADA2_QUALITY), therefore a smaller subset of reads is sampled for determining `--trunlenf` and `--trunclenr`. This should make the process more robust also from larger data sets.

### `Fixed`

- [#428](https://github.com/nf-core/ampliseq/pull/428) - Fixed samplesheet sampleID entries, now allows dashes.
- [#433](https://github.com/nf-core/ampliseq/pull/433) - Fixed typos and improved documentation layout.
- [#437](https://github.com/nf-core/ampliseq/pull/437) - Template update for nf-core/tools version 2.4
- [#439](https://github.com/nf-core/ampliseq/pull/439) - Fixed a bug in DADA2_QUALITY process with large number of nucleotides

### `Dependencies`

### `Removed`

## nf-core/ampliseq version 2.3.1 - 2022-04-05

### `Added`

### `Changed`

### `Fixed`

- [#415](https://github.com/nf-core/ampliseq/pull/415) - ADONIS test was running by default in version 2.2.0 and 2.3.0 on metadata columns that did not always have the required format, now specifying `--qiime_adonis_formula` is required to run that step.

### `Dependencies`

### `Removed`

## nf-core/ampliseq version 2.3.0 - 2022-04-04

### `Added`

- [#385](https://github.com/nf-core/ampliseq/pull/385) - `--skip_cutadapt` allows to skip primer trimmimg.
- [#390](https://github.com/nf-core/ampliseq/pull/390), [#408](https://github.com/nf-core/ampliseq/pull/408) - Add values to option `--cut_its`, specifying which ITS part to use. Also, add option `--its_partial <x>` to allow partial ITS sequences longer than given cutoff.
- [#395](https://github.com/nf-core/ampliseq/pull/395) - `--seed` specifies the random seed.
- [#396](https://github.com/nf-core/ampliseq/pull/396) - Barrnap annotates ASV sequences for SSU's, it can be skipped with `--skip_barrnap`. `--filter_ssu` takes a comma separated list of "bac,arc,mito,euk" and enables SSU filtering depending on Barrnap (default: off).
- [#397](https://github.com/nf-core/ampliseq/pull/397) - Complement README.md with links to the nf-core bytesize 25 (nf-core/ampliseq).

### `Changed`

- [#385](https://github.com/nf-core/ampliseq/pull/385) - `--FW_primer` and `--RV_primer` are not obligatory any more, however primer sequences are still required with cutadapt (i.e. without `--skip_cutadapt`), `--qiime_ref_taxonomy`, and `--cut_dada_ref_taxonomy` (cuts reference with primer sequences).

### `Fixed`

- [#384](https://github.com/nf-core/ampliseq/pull/384) - For QIIME2 beta diversity, make directory before execution.
- [#394](https://github.com/nf-core/ampliseq/pull/394) - Prevent simultaneous usage of `--qiime_ref_taxonomy` and `--classifier`.
- [#402](https://github.com/nf-core/ampliseq/pull/402), [#410](https://github.com/nf-core/ampliseq/pull/410) - Template update for nf-core/tools version 2.3.2
- [#403](https://github.com/nf-core/ampliseq/pull/403) - Limit number of files for DADA2_QUALITY (plotQualityProfile) by read numbers.
- [#405](https://github.com/nf-core/ampliseq/pull/405) - Fix omitting taxonomic filtering (QIIME2_FILTERTAXA).
- [#404](https://github.com/nf-core/ampliseq/pull/404) - Rephrase error message for empty input files and empty files after trimming with cutadapt.
- [#407](https://github.com/nf-core/ampliseq/pull/407) - Fix reformatting script for Unite.

### `Dependencies`

| Tool    | Previous version | New version |
| ------- | ---------------- | ----------- |
| MultiQC | 1.11             | 1.12        |

### `Removed`

## nf-core/ampliseq version 2.2.0 - 2022-01-31

### `Added`

- [#352](https://github.com/nf-core/ampliseq/pull/352), [#372](https://github.com/nf-core/ampliseq/pull/372) - `--skip_dada_addspecies` allows to skip species level classification to reduce memory requirements, incompatible with `--sbdiexport` that expect species annotation.
- [#364](https://github.com/nf-core/ampliseq/pull/364) - Adonis in QIIME2 for testing feature importance in beta diversity distances, `--qiime_adonis_formula` can be set to provide a custom formula.
- [#366](https://github.com/nf-core/ampliseq/pull/366) - New version of the SBDI-GTDB taxonomy database: v. 3. (Fixes problem with `Reverse_` added to some domain strings.)

### `Changed`

- [#354](https://github.com/nf-core/ampliseq/pull/354) - Input files and files after primer trimming with cutadapt are required to be >1KB (i.e. not empty) and either the pipeline will stop if at least one sample file fails or the failing samples will be ignored when using `--ignore_empty_input_files` or `--ignore_failed_trimming`, respectively.
- [#376](https://github.com/nf-core/ampliseq/pull/376) - Forbid sampleIDs starting with a number when also `--metadata` is used, because such strings are unintentionally modified and the metadata will not match any more.

### `Fixed`

- [#377](https://github.com/nf-core/ampliseq/pull/377)- An error message will occur when `--sbdiexport` is used with `--skip_taxonomy` or `--skip_dada_addspecies`
- [#375](https://github.com/nf-core/ampliseq/pull/375)- Updated documentation regarding not using curly brackets in `--extension` with `--single_end`
- [#362](https://github.com/nf-core/ampliseq/pull/362)- Template update for nf-core/tools version 2.2, now requires nextflow version `>= 21.10.3`
- [#374](https://github.com/nf-core/ampliseq/pull/374)- Cutadapt results can be now also viwed in the MultiQC report

### `Dependencies`

| Tool     | Previous version | New version |
| -------- | ---------------- | ----------- |
| Cutadapt | 3.2              | 3.4         |
| DADA2    | 1.20.0           | 1.22.0      |
| QIIME2   | 2021.2           | 2021.8      |
| PICRUSt2 | 2.4.1            | 2.4.2       |
| MultiQC  | 1.10.1           | 1.11        |

### `Removed`

- [#350](https://github.com/nf-core/ampliseq/pull/350) - Remove redundant derepFastq step (has no impact on results)

## nf-core/ampliseq version 2.1.1 - 2021-10-28

### `Added`

- [#336](https://github.com/nf-core/ampliseq/pull/336) - Taxa agglomeration levels with `--dada_tax_agglom_min`, `--dada_tax_agglom_max`, `--qiime_tax_agglom_min`, `--qiime_tax_agglom_max`, with defaults that go to genus level for abundance tables and ANCOM analysis

### `Changed`

- [338](https://github.com/nf-core/ampliseq/pull/338) - Write empty space instead of `NA` for missing values in output files.
- [342](https://github.com/nf-core/ampliseq/pull/342) - Added PICRUSt2 to summary figure.

### `Fixed`

- [#329](https://github.com/nf-core/ampliseq/issues/329) - Improve error message when no data files are found
- [#330](https://github.com/nf-core/ampliseq/issues/330) - Make `--skip_fastqc` usable again
- [#339](https://github.com/nf-core/ampliseq/issues/339) - Fix sample names when using `--double_primer` or `--illumina_pe_its`

### `Dependencies`

### `Removed`

## nf-core/ampliseq version 2.1.0 "Gray Steel Boa" - 2021-09-14

### `Added`

- [#322](https://github.com/nf-core/ampliseq/pull/322) - Export to the Swedish Biodiversity Infrastructure (SBDI)
- [#294](https://github.com/nf-core/ampliseq/pull/294) - New version of the PR2 taxonomy database: 4.14.0, contains also some Bacteria, see [PR2 release 4.14.0 notes](https://github.com/pr2database/pr2database/releases/tag/v4.14.0)
- [#294](https://github.com/nf-core/ampliseq/pull/294) - New version of the Unite taxonomy databases: 8.3
- [#302](https://github.com/nf-core/ampliseq/pull/302) - Pipeline workflow figure in README.md
- [#307](https://github.com/nf-core/ampliseq/pull/307) - Functional predictions with PICRUSt2, on demand with `--picrust`
- [#310](https://github.com/nf-core/ampliseq/pull/310) - Workflow figure in usage.md when using `--multiple_sequencing_runs`
- [#312](https://github.com/nf-core/ampliseq/pull/312) - Added curated GTDB 16S taxonomy: `sbdi-gtdb` as parameter to `--dada_ref_taxonomy`
- [#318](https://github.com/nf-core/ampliseq/pull/318) - Output information about the used reference taxonomy in a separate file in results folder `dada2/` or `qiime2/taxonomy`

### `Changed`

- [#313](https://github.com/nf-core/ampliseq/pull/313) - Relative abundance tables in `qiime2/rel_abundance_tables/` on ASV level were renamed and with either DADA2 (`rel-table-ASV_with-DADA2-tax.tsv`) or QIIME2 classifications (`rel-table-ASV_with-QIIME2-tax.tsv`), if available.

### `Fixed`

- [#306](https://github.com/nf-core/ampliseq/pull/306) - Sample names can now be identical to basenames of read files
- [#299](https://github.com/nf-core/ampliseq/pull/299), [#301](https://github.com/nf-core/ampliseq/pull/301)- Template update for nf-core/tools version 2.1
- [#303](https://github.com/nf-core/ampliseq/pull/303) - Reverse primer of PacBio and IonTorrent reads should be now given to `--RV_primer` in usual direction (before: reverse complement)
- [#305](https://github.com/nf-core/ampliseq/pull/305) - `--max_len` now accepts integers as expected
- [#314](https://github.com/nf-core/ampliseq/pull/314), [#315](https://github.com/nf-core/ampliseq/pull/315) - ASV fasta input via --input fixed (was broken in 2.0.0) and a test profile was added.

### `Dependencies`

- [#299](https://github.com/nf-core/ampliseq/pull/299) - Updated MultiQC to v1.10
- [#319](https://github.com/nf-core/ampliseq/pull/319) - Updated DADA2 from 1.18.0 to 1.20.0

### `Removed`

## nf-core/ampliseq version 2.0.0 "Blue Copper Kangaroo" - 2021-06-29

Re-wrote whole pipeline in nextflow [DSL2](https://www.nextflow.io/docs/latest/dsl2.html) instead of DSL1

### `Added`

- [#229](https://github.com/nf-core/ampliseq/pull/229) - `--single_end` for single-ended Illumina data
- [#229](https://github.com/nf-core/ampliseq/pull/229), [#245](https://github.com/nf-core/ampliseq/pull/245), [#267](https://github.com/nf-core/ampliseq/pull/267) - Taxonomic classification with DADA2
- [#229](https://github.com/nf-core/ampliseq/pull/229) - `--dada_ref_taxonomy` for taxonomic classification with DADA2's assignTaxonomy and addSpecies functions
- [#278](https://github.com/nf-core/ampliseq/pull/278) - `--qiime_ref_taxonomy` for taxonomic classification with QIIME2
- [#239](https://github.com/nf-core/ampliseq/pull/239) - Support of RDP database for DADA2 classification
- [#237](https://github.com/nf-core/ampliseq/pull/237) - Support of UNITE database for DADA2 classification
- [#229](https://github.com/nf-core/ampliseq/pull/229) - `--input` may point (1) at a fasta file ending with `.fasta`/`.fna`/`.fa` that will be taxonomically classified, (2) at a samples sheet ending with `.tsv` that allows analysis of multiple sequencing runs by reading the optional column `run`, or (3) at a folder input
- [#229](https://github.com/nf-core/ampliseq/pull/229) - `--sample_inference`, `--concatenate_reads`, `--illumina_pe_its`; please check the documentation for their function
- [#275](https://github.com/nf-core/ampliseq/pull/275) - Read count summary
- [#274](https://github.com/nf-core/ampliseq/pull/274) - `--skip_qiime` to prevent any steps that are executed with QIIME2
- [#272](https://github.com/nf-core/ampliseq/pull/272) - `--cut_its` to cut ASV sequence to ITS region before performing taxonomic classification with DADA2
- [#280](https://github.com/nf-core/ampliseq/pull/280) - Added support for IonTorrent data
- [#283](https://github.com/nf-core/ampliseq/pull/283) - `--cut_dada_ref_taxonomy` allows extracting expected amplicons from DADA2 reference taxonomy database

### `Changed`

- [#254](https://github.com/nf-core/ampliseq/pull/254) - Updated CamelCase parameters to be lower_case_snake_case:
  - `multipleSequencingRuns` to `multiple_sequencing_runs`
  - `minLen` to `min_len`
  - `maxLen` to `max_len`
  - `maxEE` to `max_ee`
- [#277](https://github.com/nf-core/ampliseq/pull/277) - Requires nextflow version `>= 21.04.0`

### `Fixed`

- [#273](https://github.com/nf-core/ampliseq/pull/273) - Template update for nf-core/tools version 1.14

### `Dependencies`

- [#272](https://github.com/nf-core/ampliseq/pull/272) - New dependency ITSx v1.1.3
- [#229](https://github.com/nf-core/ampliseq/pull/229) - Updated from cutadapt v2.8 to v3.2
- [#229](https://github.com/nf-core/ampliseq/pull/229) - Updated DADA2 from v1.10 to v1.18.0, now not using QIIME2 for ASV generation any more
- [#229](https://github.com/nf-core/ampliseq/pull/229) - Updated QIIME2 to v2021.2

### `Removed`

- [#229](https://github.com/nf-core/ampliseq/pull/229) - `--manifest` is superseeded by `--input` that can now also handle a sample sheet file input (required extension: `.tsv`)
- [#229](https://github.com/nf-core/ampliseq/pull/229) - `--Q2imported` and `untilQ2import` are removed because pausing at that point is not neccessary
- [#229](https://github.com/nf-core/ampliseq/pull/229) - `--split` is no longer supported, therefore all sample IDs have to be unique
- [#229](https://github.com/nf-core/ampliseq/pull/229) - `--classifier_removeHash` and `--qiime_timezone` became unnecessary
- [#229](https://github.com/nf-core/ampliseq/pull/229) - `--onlyDenoising` is deprecated in favour of `--skip_taxonomy` (which does the exact same thing)
- `--taxon_reference` became unnecessary
- [#229](https://github.com/nf-core/ampliseq/pull/229) - `--reference_database` and `--dereplication` are not supported any more. `--qiime_ref_taxonomy` allows now choosing a taxonomic reference

## nf-core/ampliseq version 1.2.0 "Teal Bronze Lion" - 2021-02-04

### `Added`

- [#106](https://github.com/nf-core/ampliseq/issues/106) - Added support for PacBio data
- Added `--taxon_reference` to be able to support both 'silva' and 'unite'
- [#157](https://github.com/nf-core/ampliseq/issues/157) - Added possibility to run double cutadapt steps, `--double_primer`
- [#211](https://github.com/nf-core/ampliseq/issues/211) - Added quality filter option `--maxEE`

### `Fixed`

- [#182](https://github.com/nf-core/ampliseq/issues/182) - Fix input in case there are no underscores in sample IDs
- [#186](https://github.com/nf-core/ampliseq/issues/186) - Update github actions
- [#187](https://github.com/nf-core/ampliseq/issues/187) - Sample ids are in incorrect order in feature-table from PacBio data
- [#201](https://github.com/nf-core/ampliseq/pull/201) - Template update for nf-core/tools version 1.12.1
- [#147](https://github.com/nf-core/ampliseq/issues/147) - Split `make_classifier` in two different processes that can be allocated different resources
- [#183](https://github.com/nf-core/ampliseq/issues/183) - Don't fetch taxonomy/create classifier when run with `--skip_taxonomy`
- [#180](https://github.com/nf-core/ampliseq/issues/180) - MultiQC, cutadapt and fastQC now work with `--multipleSequencingRuns`

### `Dependencies`

- Updated from cutadapt v2.6 to v2.8

### `Deprecated`

## nf-core/ampliseq version 1.1.3 - 2020-11-02

### `Added`

- [#170](https://github.com/nf-core/ampliseq/issues/170) - Cite paper for initial release
- [#111](https://github.com/nf-core/ampliseq/issues/111) - Added parameter for user specified manifest file
- [#118](https://github.com/nf-core/ampliseq/issues/118) - Added social preview images
- [#135](https://github.com/nf-core/ampliseq/issues/135) - Added `--trunc_rmin` to make sure that auto trunc cutoff retaines a certain fraction of reads

### `Fixed`

- [#172](https://github.com/nf-core/ampliseq/pull/172) - Template update for nf-core/tools v1.11
- [#163](https://github.com/nf-core/ampliseq/pull/163) - Template update for nf-core/tools v1.10.2
- [#136](https://github.com/nf-core/ampliseq/issues/136) - Pipeline fails with remote working directory
- [#152](https://github.com/nf-core/ampliseq/issues/152) - Don't fetch taxonomy/create classifier when run with `--onlyDenoising`

### `Dependencies`

- Updated from MultiQC v1.6 to v1.9

### `Deprecated`

- `--reads` is replaced by `--input` due to nf-core/tools v1.10.2

## nf-core/ampliseq version 1.1.2 - 2019-12-19

- No further changes, except a bugfix for the [timezone](https://github.com/nf-core/ampliseq/issues/114) issue found by @marchoeppner
- Specification of `--qiime_timezone` might be required to run the analysis appropriately

## nf-core/ampliseq version 1.1.1 - 2019-12-09

### Pipeline Updates

- Update from QIIME2 v2018.6 to v2019.10, including DADA2 v1.6 to DADA2 v1.10
- Export absolute abundance files into 'results/abundance-table/filtered/' for optional external secondary analysis

### Bugfixes

- [#78](https://github.com/nf-core/ampliseq/issues/78) - All sequenced classifed to the same species

## nf-core/ampliseq version 1.1.0 "Silver Lime Bee" - 2019-07-15

### Pipeline updates

- [#40](https://github.com/nf-core/ampliseq/issues/40) - Added support for data originating from multiple sequencing runs
- [#53](https://github.com/nf-core/ampliseq/issues/53) - DADA2 report is always exported
- [#49](https://github.com/nf-core/ampliseq/issues/49) - Allowed more filtering options
- [#5](https://github.com/nf-core/ampliseq/issues/5) - Introduced check for existence of input files
- Extended parameter sanity check, including [#15](https://github.com/nf-core/ampliseq/issues/15)
- [#61](https://github.com/nf-core/ampliseq/issues/61) - Improved documentation
- [#62](https://github.com/nf-core/ampliseq/pull/62) - Utilize nf-core/configs centrally for this pipeline
- [#63](https://github.com/nf-core/ampliseq/issues/63) - QIIME imports files by using a manifest, giving more freedom with input file names
- [#84](https://github.com/nf-core/ampliseq/issues/84) - Add proper nf-core logo

### Bug fixes

- [#57](https://github.com/nf-core/ampliseq/issues/57) - Indicate exact regex for sequencing file names
- [#60](https://github.com/nf-core/ampliseq/issues/60) - publish demux.qza when --untilQ2import

## nf-core/ampliseq version 1.0.0 "Olive Steel Panda" - 2018-11-23

Initial release of nf-core/ampliseq, created with the [nf-core](http://nf-co.re/) template.
