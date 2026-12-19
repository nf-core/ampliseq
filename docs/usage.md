# nf-core/ampliseq: Usage

## :warning: Please read this documentation on the nf-core website: [https://nf-co.re/ampliseq/usage](https://nf-co.re/ampliseq/usage)

> _Documentation of pipeline parameters is generated automatically from the pipeline schema and can no longer be found in markdown files._

## Introduction

The nf-core/ampliseq pipeline is a Nextflow-based workflow for amplicon sequencing analysis, supporting denoising (via DADA2 for Illumina, IonTorrent, and PacBio HiFi data, or Savont for Oxford Nanopore data) and taxonomic assignment for 16S, ITS, 18S, and other amplicons. Defaults are optimized for Illumina paired-end 16S rRNA data.

By default, the pipeline performs quality filtering, denoising, chimera removal, taxonomic classification, and generates diversity metrics, count tables, and interactive visualizations. This makes it ready to use out-of-the-box for standard microbial community analyses.

For most users, the main sections of interest will be the [Input specifications](#input-specifications), [Sequencing data types](#sequencing-data-types), [Taxonomic classification](#taxonomic-classification), and [Metadata](#metadata), as these define how to tailor the pipeline to a project and interpret the results. Each parameter is listed in the [nf-core/ampliseq website parameter documentation](https://nf-co.re/ampliseq/parameters/).

Users can customize also compute resources to match their data or infrastructure. The pipeline also allows overriding default containers or adding custom parameters for specific tools, which is useful for keeping up with rapidly updated databases or specialized analyses.

## Running the pipeline

### Quick start

The typical command for running the pipeline is as follows:

```bash
nextflow run nf-core/ampliseq \
    -profile singularity \
    --input "samplesheet.tsv" \
    --primer_fwd GTGYCAGCMGCCGCGGTAA \
    --primer_rev GGACTACNVGGGTWTCTAAT \
    --metadata "data/Metadata.tsv" \
    --outdir "./results"
```

In this example, `--input` is the [Sample sheet input](#sample-sheet-input), the other option is [ASV/OTU fasta input](#asvotu-fasta-input). For more details on metadata, see [Metadata](#metadata). It is possible to not provide primer sequences (`--primer_fwd` & `--primer_rev`) and skip primer trimming using `--skip_cutadapt`, but this is only for data that indeed does not contain any PCR primers in their sequences. Also, metadata (`--metadata`) isnt required, but aids downstream analysis.

This will launch the pipeline with the `singularity` configuration profile. See below [`-profile`](#profile) for more information about profiles.

Note that the pipeline will create the following files in your working directory:

```bash
work                # Directory containing the nextflow working files
<OUTDIR>            # Finished results in specified location (defined with --outdir)
.nextflow_log       # Log file from Nextflow
# Other nextflow hidden files, eg. history of pipeline runs and old logs.
```

> [!TIP]
> For [Reproducibility](#reproducibility), specify the version to run using `-r` (= release, e.g. 2.17.0, please use the most recent release). See the [nf-core/ampliseq website documentation](https://nf-co.re/ampliseq/parameters) for more information about pipeline specific parameters.

> [!NOTE]
> If the data originates from multiple sequencing runs, the error profile of each of those sequencing runs needs to be considered separately. Using the `run` column in the sample sheet input will separate certain processes by the sequencing run. Please see the following example:

<p align="center">
    <img src="images/ampliseq_workflow_multiplesequencingruns.png" alt="nf-core/ampliseq workflow overview with --multiple_sequencing_runs" width="40%">
</p>

### Setting parameters in a file

If you wish to repeatedly use the same parameters for multiple runs, rather than specifying each flag in the command, you can specify these in a params file.

Pipeline settings can be provided in a `yaml` or `json` file via `-params-file <file>`.

> [!WARNING]
> Do not use `-c <file>` to specify parameters as this will result in errors. Custom config files specified with `-c` must only be used for [tuning process resource specifications](https://nf-co.re/docs/running/run-pipelines#configuring-pipelines), other infrastructural tweaks (such as output directories), or module arguments (args).

The above pipeline run specified with a params file in yaml format:

```bash
nextflow run nf-core/ampliseq -profile docker -params-file params.yaml
```

with:

```yaml title="params.yaml"
input: "samplesheet.tsv"
primer_fwd: "GTGYCAGCMGCCGCGGTAA"
primer_rev: "GGACTACNVGGGTWTCTAAT"
metadata: "data/Metadata.tsv"
outdir: "./results"
<...>
```

You can also generate such `YAML`/`JSON` files via [nf-core/launch](https://nf-co.re/launch).

### Input specifications

The input data can be passed to nf-core/ampliseq in two possible ways using the parameters `--input` or `--input_fasta`.
The two parameters and input types are mutually exclusive.

- [Sample sheet input](#sample-sheet-input) using `--input`: Sample sheet tab-separated, comma-separated, or in YAML format
- [ASV/OTU fasta input](#asvotu-fasta-input) using `--input_fasta`: Fasta file with sequences to be taxonomically classified

Optionally, a metadata sheet can be specified for downstream analysis.

#### Sample sheet input

The sample sheet file can be tab-separated (.tsv), comma-separated (.csv), or in YAML format (.yml/.yaml).

| Column        | Necessity | Description                                                                   |
| ------------- | --------- | ----------------------------------------------------------------------------- |
| sample        | required  | Unique sample identifiers (see below for requirements)                        |
| fastq_1       | required  | Paths to (forward) reads zipped FastQ files                                   |
| fastq_2       | optional  | Paths to reverse reads zipped FastQ files, required if the data is paired-end |
| run           | optional  | If the data was produced by multiple sequencing runs, any string              |
| control       | optional  | "control" or "sample" to allow decontamination with negative controls         |
| quant_reading | optional  | Quantification reading to allow decontamination based on abundances           |

The sample sheet can be specified with

```bash
--input 'path/to/samplesheet.tsv'
```

For example, the tab-separated sample sheet may contain:

| sample  | fastq_1                   | fastq_2                   | run | control | quant_reading |
| ------- | ------------------------- | ------------------------- | --- | ------- | ------------- |
| sample1 | ./data/S1_R1_001.fastq.gz | ./data/S1_R2_001.fastq.gz | A   | control | 1000          |
| sample2 | ./data/S2_fw.fastq.gz     | ./data/S2_rv.fastq.gz     | A   | sample  | 10000         |
| sample3 | ./S4x.fastq.gz            | ./S4y.fastq.gz            | B   | control | 1100          |
| sample4 | ./a.fastq.gz              | ./b.fastq.gz              | B   | sample  | 11000         |

| Required columns    | Optional columns                             |
| ------------------- | -------------------------------------------- |
| `sample`, `fastq_1` | `fastq_2`, `run`, `control`, `quant_reading` |

Please note the following requirements:

- 2 to 6 columns/entries
- File extensions `.tsv`,`.csv`,`.yml`,`.yaml` specify the file type, otherwise file type will be derived from content, if possible
- Must contain either `sample` and `fastq_1`
- May contain `fastq_2`, `run`, `control`, and `quant_reading`
- Sample IDs must be unique
- Sample IDs must start with a letter
- Sample IDs can only contain letters, numbers or underscores
- FastQ files must be compressed (`.fastq.gz`, `.fq.gz`)
- Within one samplesheet, only one type of raw data should be specified (same amplicon & sequencing method)

Examples for the layout is provided within the pipeline code in folder `assets` as `samplesheet.tsv`.

#### ASV/OTU fasta input

To taxonomically classify pre-computed sequence files, a fasta format file with sequences may be provided.
Most of the steps of the pipeline will be skipped, but ITSx & Barrnap & length filtering can be applied before taxonomic classification.
The sequence header line may contain a description, that will be kept as part of the sequence name. However, tabs will be changed into spaces.

```bash
--input_fasta 'path/to/amplicon_sequences.fasta'
```

### Sequencing data types

The pipeline supports the analysis of multiple sequencing data types: Illumina (paired-end or single-end), IonTorrent, PacBio HiFi, and Oxford Nanopore (ONT).

By default, Illumina paired-end reads are preprocessed with [Cutadapt](https://journal.embnet.org/index.php/embnetjournal/article/view/200/479) and Amplicon Sequence Variants (ASVs) are generated with [DADA2](https://pubmed.ncbi.nlm.nih.gov/27214047/). For single-end Illumina data, use `--sequencing_type illumina_se`.

IonTorrent and PacBio HiFi data are analyzed similarly to Illumina data, but `--sequencing_type iontorrent` and `--sequencing_type pacbio` adjust Cutadapt and DADA2 settings accordingly.

ASVs for PacBio HiFi data can be generated with [Savont](https://doi.org/10.64898/2026.05.26.727271) instead of DADA2 when choosing `--asv_calling savont`.

To analyze Oxford Nanopore (ONT) R10.4 sequencing reads (preferably with SUP basecalling), use the `--sequencing_type nanopore` parameter. This enables a dedicated workflow, including preprocessing with [Porechop_ABI](https://pubmed.ncbi.nlm.nih.gov/36698762/), [Chopper](https://pubmed.ncbi.nlm.nih.gov/37171891/), and [Cutadapt](https://journal.embnet.org/index.php/embnetjournal/article/view/200/479), followed by ASV generation with [Savont](https://doi.org/10.64898/2026.05.26.727271).

### Regions of variable length (e.g. ITS)

Special considerations should be made when pre-processing reads for regions of variable length, e.g. ITS for fungal barcoding. For ITS regions e.g. ITS1 or ITS2, it is recommended to use the `--illumina_pe_readthrough` parameter for paired-end Illumina reads, which disables fixed-length read truncation. Also consider adjusting `--truncq` to a value higher than the default value of 2 if you find that a high proportion of reads is excluded by DADA2 filtering.

#### ITS extraction tool

By default, [ITSx](https://microbiology.se/software/itsx/) is used for ITS region extraction (`--its_extractor itsx`). As an alternative, [ITSxRust](https://github.com/ayobi/ITSxRust) can be used, which is optimized for long-read amplicon data from Oxford Nanopore and PacBio HiFi platforms:

```bash
--its_extractor itsxrust
```

ITSxRust automatically selects platform-appropriate presets: `--preset ont` when `--sequencing_type nanopore` is set, or `--preset hifi` when `--sequencing_type pacbio` is set. The required HMM profile is bundled in the container and Bioconda package, so no additional files need to be provided.

ITSxRust produces the same output files as ITSx and is fully compatible with all downstream steps including `--cut_its` and `--its_partial`.

#### Decontamination

[Decontam](https://doi.org/10.1186/s40168-018-0605-2) performs simple statistical identification and removal of contaminant sequences. Decontam is most useful with low biomass samples, where contamination removal is particularly impactful. The limitations and applications of Decontam have been extensively described in its [publication](https://doi.org/10.1186/s40168-018-0605-2) and [R package description](https://benjjneb.github.io/decontam/vignettes/decontam_intro.html). [Fierer et al. 2025](https://doi.org/10.1038/s41564-025-02035-2) compare concepts and methods for decontamination including Decontam. Next, a brief explanation on how to use Decontam in the context of nf-core/ampliseq.

Decontam is applied to the abundance table with information from the sample sheet after ASV generation (or OTU clustering, if chosen), before ASV filtering by barrnap, length, and such. Required for using Decontam is at least one of DNA quantitation data and negative controls, that can be added in the sample sheet in optional columns `quant_reading` and `control`. Whenever at least one of those two columns is supplied, Decontam is applied to the data and the results are stored, however without further consequences. Filtering for downstream analysis is only applied when additionally specifying `--decontam decotaminate` or `--decontam notcontaminant`.

Decontam has two methods, the "frequency" method based on the distribution of the frequency of each sequence feature as a function of the input DNA concentration (sample sheet column `quant_reading`) and the "prevalence" method based on the prevalence (presence/absence across samples) of each sequence feature in true positive samples compared to the prevalence in negative controls (sample sheet column `control`). DNA quantitation data for the "frequency" method refers to DNA extraction concentration or to sequencing library input, optimally as standardized fluorescent intensities. The model requires a gradient of concentrations to detect contaminants that are more frequent in samples with low concentration reading than in samples with high quantification reading. The "frequency" method model assumptions are violated if microbial biomass systematically differs between sample groups. For the "prevalence" method, at least 3 negative controls are required, a minimum of 5 is recommended. The "prevalence" method has reduced sensitivity to detect contaminants present only in very few samples or with fewer negative controls.

Furthermore, Decontam tests two hypothesis, whether features [_are_ contaminants](https://rdrr.io/bioc/decontam/man/isContaminant.html) or are [_not_ contaminants](https://rdrr.io/bioc/decontam/man/isNotContaminant.html) (called "non-contaminants"). The former assumes all features are not contaminants and requires sufficient positive proof a feature is a "contaminant" before calling it so. The latter assumes that features are contaminants and requires sufficient proof a feature is not a contaminant before calling it "non-contaminant". Contaminants are identified based on the "frequency" method (sample sheet column `quant_reading`) or the "prevalence" method (sample sheet column `control`), or a combination of both, adjustable with `--decontam_decontaminate_method` (default: `auto` that chooses `frequency`, `prevalence` or `combined` based on the input). Non-contaminants are identified solely based on the "prevalence" method (sample sheet column `control`). The p-value thresholds can be adjusted with `--decontam_decontaminate_threshold` and `--decontam_notcontaminant_threshold`.

By default, the information of contaminants or non-contaminants are not further used. However, contaminants are removed with `--decontam decotaminate` from subsequent analysis or only non-contaminants are retained with `--decontam notcontaminant`.

Decontamination requires usable input.
The sample sheet must supply at least one negative control sample (column `control` with value `control`) or at least one DNA quantitation value (column `quant_reading`). Samples removed before decontamination, for example by `--min_read_counts`, no longer count.
Decontamination stops with an error when neither input is available, including with `--decontam none`. When a `control` column is present but no sample is marked `control`, it also stops for methods that can use controls (`auto`, `prevalence`, `combined`, `minimum`, `either`, `both`); `frequency` ignores controls and remains valid.
The selected method also determines the required input: `frequency` requires `quant_reading` values, `prevalence` requires control samples, and `combined`, `minimum`, `either` and `both` require both. `--decontam notcontaminant` requires control samples.

### Taxonomic classification

Taxonomic classification of ASVs can be performed with tools DADA2, SINTAX, Kraken2, QIIME2, or VSEARCH. Multiple taxonomic reference databases are pre-configured for those tools, but user supplied databases are also supported for some tools. Alternatively (or in addition), phylogenetic placement can be used to extract taxonomic classifications.

In case multiple tools for taxonomic classification are executed in one pipeline run, only the taxonomic classification result of one tool is forwarded to downstream analysis with QIIME2. The priority is `SIDLE` (multi-region) > `phylogenetic placement` > `DADA2` > `SINTAX` > `Kraken2` > `QIIME2` > `VSEARCH`, that is by no means a recommendation for a specific tool but a technical limitation.

Default setting for taxonomic classification is DADA2 with the SBDI-GTDB reference taxonomy database.

Pre-configured reference taxonomy databases are:

| Database key | DADA2 | SINTAX | Kraken2 | QIIME2 | VSEARCH | Phyloplace | Target genes                                  |
| ------------ | ----- | ------ | ------- | ------ | ------- | ---------- | --------------------------------------------- |
| silva        | +¹    | +      | +       | +      | -       | -          | 16S rRNA                                      |
| gtdb         | +²    | +      | -       | -      | -       | -          | 16S rRNA                                      |
| sbdi-gtdb    | +     | +      | -       | -      | -       | +          | 16S rRNA                                      |
| rdp          | +     | +      | +       | -      | -       | -          | 16S rRNA                                      |
| greengenes   | -     | -      | +       | (+)³   | -       | -          | 16S rRNA                                      |
| greengenes2  | +     | +      | -       | +      | -       | -          | 16S rRNA                                      |
| pr2          | +     | +      | -       | -      | -       | -          | 18S rRNA, also plastid/chloroplast 16S rRNA   |
| GloSED       | +     | +      | -       | -      | -       | -          | eukaryotic nuclear ribosomal ITS region       |
| unite-fungi  | +     | +      | -       | -      | +       | -          | eukaryotic nuclear ribosomal ITS region       |
| unite-alleuk | +     | +      | -       | -      | +       | -          | eukaryotic nuclear ribosomal ITS region       |
| coidb        | +     | +      | -       | -      | +       | -          | eukaryotic Cytochrome Oxidase I (COI)         |
| midori2-co1  | -⁵    | +      | -       | -      | +       | -          | eukaryotic Cytochrome Oxidase I (COI)         |
| zehr-nifh    | +     | +      | -       | -      | -       | -          | Nitrogenase iron protein NifH                 |
| standard     | -     | -      | +       | -      | -       | -          | any in genomes of archaea, bacteria, viruses⁴ |

¹: As of Silva version 138 optimized for classification of Bacteria and Archaea, not suitable for Eukaryotes; ²[`--dada_taxonomy_rc`](https://nf-co.re/ampliseq/parameters#dada_taxonomy_rc) is recommended; ³: de-replicated at 85%, only for testing purposes; ⁴: quality of results might vary; ⁵: DADA2 `assignTaxonomy` cannot use the MIDORI2 files, which hold more distinct taxonomy strings than its limit of 65,535

For the exact versioned key of each database (e.g. `gtdb=R11-RS232`), see [`conf/ref_databases.config`](https://github.com/nf-core/ampliseq/blob/master/conf/ref_databases.config).

Special features of taxonomic classification tools:

- DADA2's reference taxonomy databases **can** have regions matching the amplicon extracted with primer sequences.
- Kraken2 is very fast and can use large databases containing complete genomes.
- QIIME2's reference taxonomy databases will have regions matching the amplicon extracted with primer sequences.
- DADA2, Kraken2, QIIME2, SINTAX, and VSEARCH have specific parameters to accept custom databases (but theoretically possible with all classifiers).
- Phyloplace assigns taxonomy by placement on reference phylogenies provided with the database, see [Placement in database provided phylogenies](#placement-in-database-provided-phylogenies).

Rank names follow what a database holds at its top level: `Domain` for the databases rooted at Bacteria, Archaea and Eukaryota (GTDB, SBDI-GTDB, SILVA, RDP, Greengenes2), `Kingdom` for those rooted at a kingdom (UNITE, COIDB, GloSED).
SILVA 144 has both, having adopted the prokaryotic kingdoms (`Bacillati`, `Pseudomonadati` and the rest) that sit between domain and phylum.
A database supplied with `--dada_ref_tax_custom` and no [`--dada_assign_taxlevels`](https://nf-co.re/ampliseq/parameters#dada_assign_taxlevels) still defaults to `Kingdom,Phylum,Class,Order,Family,Genus,Species`.

Parameter guidance is given in [nf-core/ampliseq website parameter documentation](https://nf-co.re/ampliseq/parameters/#taxonomic-assignment). Citations are listed in [`CITATIONS.md`](CITATIONS.md).

> [!TIP]
> Taxonomic reference databases can be stored and shared locally with [`--ref_taxonomy_storage`](https://nf-co.re/ampliseq/parameters/#ref_taxonomy_storage). That way, remote files will be downloaded only if they are not available in the storage directory.
> The MIDORI2 databases (`midori2-co1`) are downloaded as zip archives of 0.4 to 0.6 GB that hold the files for all genes, from which the CO1 file is extracted.
> Using `--ref_taxonomy_storage` avoids downloading them for every run.

#### Species in large DADA2 reference databases

DADA2's `assignTaxonomy` returns wrong taxa without an error for a reference with more than 65,535 distinct headers ([benjjneb/dada2#2222](https://github.com/benjjneb/dada2/issues/2222)).
A database with the species in every header has one distinct header per species.
For a pre-configured database above that limit, the pipeline ends the `assignTaxonomy` headers at genus and records this in `dada2/ref_taxonomy.*.txt`.
This currently applies to `gtdb` (`gtdb=R11-RS232`, `gtdb=R10-RS226`), `sbdi-gtdb` (`sbdi-gtdb=R11-RS232-2`, `sbdi-gtdb=R11-RS232-1`) and `coidb`.
Species are then assigned only by exact matches with `addSpecies`, in the column `Species_exact`, and there is no `Species` column from `assignTaxonomy`.
With `--skip_dada_addspecies`, these databases assign no species.
A database given with `--dada_ref_tax_custom` that has more than 65,535 distinct headers stops the pipeline with an error.
End its headers at genus and give the species with `--dada_ref_tax_custom_sp`.

The limit is specific to DADA2.
To get species without exact matches from these databases, classify with SINTAX instead (`--sintax_ref_taxonomy`).

With `--cut_dada_ref_taxonomy`, the headers are cut at genus before the reference is trimmed to the amplicon.
If you expect the trimmed reference to be below the limit, you can keep the species with a custom config that raises the limit for `FORMAT_TAXONOMY` only:

```groovy
process {
    withName: FORMAT_TAXONOMY {
        ext.max_taxonomy_strings = 1000000
    }
}
```

`DADA2_TAXONOMY` still counts the headers of the trimmed reference and stops the pipeline if they are above the limit.

#### Multiple DADA2 reference databases

[`--dada_ref_taxonomy`](https://nf-co.re/ampliseq/parameters#dada_ref_taxonomy) accepts a comma-separated list of database keys (e.g. `gtdb,silva`) to run DADA2 classification against several databases at once.
By default, only the first-listed database feeds downstream QIIME2 analysis (filtering, diversity, barplots, ANCOM) and R objects.
Use [`--consolidate_taxonomies most-specific` or `score`](https://nf-co.re/ampliseq/parameters#consolidate_taxonomies) to instead pick a winning database per ASV.
`most-specific` picks the database that resolved the most ranks and does not use bootstrap values.
It also compares across classification methods, see [Consolidation across classifiers](#consolidation-across-classifiers).
`score` compares DADA2 bootstrap values between databases, which are not known to be comparable: they depend on how many close relatives a database holds at a rank.
Bootstrap values of 1 in several databases give `score` no basis for choosing, and it then falls back to the order in `--dada_ref_taxonomy`.
A database that lacks a group can still give high bootstrap values for it, e.g. a bacterial database classifying chloroplast 16S sequences.
`score` compares DADA2 results only.

> [!WARNING]
> Consolidation with `--consolidate_taxonomies most-specific` or `score` is experimental, also across classifiers.
> The same goes for [consolidation with a rules table](#consolidation-with-a-rules-table).
> The methods have not been benchmarked, and a consolidated taxonomy is not necessarily more accurate than that of a single database.
> Check the result against the tables of the individual databases and classifiers, which are always published.

Databases whose `assignTaxonomy` headers were cut at genus (see [Species in large DADA2 reference databases](#species-in-large-dada2-reference-databases)) never reach species in `assignTaxonomy`, and species from `addSpecies` (`Species_exact`) are not counted in the comparison.
`most-specific` therefore favours databases that still assign species with `assignTaxonomy`, e.g. SILVA over GTDB, whatever the order in `--dada_ref_taxonomy`.

**Rank vocabulary across databases**

- Most databases use `Domain` or `Kingdom` followed by `Phylum,Class,Order,Family,Genus,Species`.
- PR2 uses `Domain,Supergroup,Division,Subdivision,Class,Order,Family,Genus,Species` instead.
- The consolidated table uses the **first-listed** database's levels throughout, whichever database won a given ASV, so that everything reading it downstream (QIIME2 import, phyloseq/TSE objects) sees one consistent set of ranks.
- `Domain` and `Kingdom` fill the same slot, as do `Division` and `Phylum`. A value arriving under one is written into whichever of the pair the first-listed database uses.
- `Supergroup`/`Subdivision` have no counterpart in the standard levels and are dropped from the consolidated table. Each database's own unmodified table is still published under `dada2/`, so nothing is lost.
- `most-specific` scores a database by how many of these levels it resolved, so a database with more intermediate rank names doesn't win purely by having more columns. A `Domain`/`Kingdom` pair counts once, as does a `Division`/`Phylum` pair.
- This mapping isn't perfect everywhere in PR2 -- e.g. Metazoa's phylum-level names sit in `Class`, one level below `Division` -- but matches PR2's primary use case (protists, whose phylum-equivalent groups are in `Division`).
- PR2 fills ranks it has no taxon for with the parent's name plus `_X`, `_XX` etc. (e.g. `Proteobacteria_X`), and many species with `Genus_sp.`.
  Such placeholder names do not count as resolved ranks in `most-specific` or `score`, but are kept in the consolidated table.
- Both methods compare how deep each database resolved an ASV, not the names it used.
  Databases with different nomenclatures, e.g. PR2's `Proteobacteria` and GTDB's `Pseudomonadota`, can therefore split one group over two names in the consolidated table.

#### Consolidation across classifiers

With `--consolidate_taxonomies most-specific`, DADA2, SINTAX and VSEARCH-LCA can be run together (e.g. `--dada_ref_taxonomy silva --sintax_ref_taxonomy coidb`), and the consolidated result for each ASV is taken from whichever classifier and database resolved the deepest rank.
Ties go to the DADA2 databases in `--dada_ref_taxonomy` order, then SINTAX, then VSEARCH-LCA.
The consolidated table has `classifier` and `database` columns that record the winner for each ASV, and both are empty for an ASV that no classifier resolved to any rank.
Rank names are harmonised as described for multiple DADA2 databases above, using the levels of the highest-priority classifier.
The other classifiers need to use the same rank names, e.g. through `--sintax_assign_taxlevels` or `--vsearch_lca_assign_taxlevels` with a custom reference database.
The pipeline stops if a table has none of them.
Kraken2, QIIME2 and phylogenetic placement are not part of the consolidation: Kraken2 and QIIME2 output has a different shape, and placement gives an unranked taxonomy string.
The pipeline prints a warning when Kraken2 or QIIME2 is run alongside a consolidation.

How many ranks a classifier resolves depends on its method and cutoffs, e.g. `--sintax_cutoff` for SINTAX and the minimum bootstrap for DADA2.
A deeper result from one classifier is therefore not necessarily more trustworthy than a shallower one from another.
For DADA2, the comparison is between the `assignTaxonomy` result, which includes species when the reference database has them, and the other methods.
Exact species matches from `addSpecies` (the `Species_exact` column) are not counted as a rank.
The `confidence` column of the table consolidated across classifiers is empty, because DADA2 bootstraps (0-100) and SINTAX probabilities (0-1) are not comparable.
The per-rank `*_confidence` columns are DADA2 bootstraps and are empty for ASVs won by another classifier.
`score` is not available across classifiers, because confidence values are not comparable between methods and VSEARCH-LCA reports none.
With `score`, SINTAX and VSEARCH-LCA results are left out of the consolidation, and the pipeline prints a warning.

##### Consolidation with a rules table

A reference database can give a confident result for a group it does not cover, e.g. a bacterial database classifying a chloroplast sequence, and each database is classified on its own, with its own minimum bootstrap or cutoff.
With `--consolidate_taxonomies driver`, one database or classifier, the driver, classifies every ASV, and a rules table says which other database or classifier takes over for which taxa of the driver.
That way each ASV is classified by a database that suits it, e.g. SILVA finds the chloroplast sequences and passes them to PR2, and SBDI-GTDB classifies the bacteria and archaea that are not organelles.
The table is given with [`--consolidation_rules`](https://nf-co.re/ampliseq/parameters#consolidation_rules), the name of a preset or the path to a CSV file with the header `driver,rank,taxon,target`.
The table also decides which databases and classifiers run, so do not set `--dada_ref_taxonomy`, `--sintax_ref_taxonomy` and `--vsearch_lca_ref_taxonomy`.
The default `--dada_ref_taxonomy` (SBDI-GTDB) is ignored in this mode and does not need to be changed.
The pipeline stops if one of the three parameters is given and names other databases than the table, e.g. `--dada_ref_taxonomy` on the command line with a database that the table does not use.
`--dada_ref_taxonomy` has a default, so only a value on the command line is checked against the table and can stop the pipeline.
A `--dada_ref_taxonomy` value from a profile, parameter file or configuration file does not stop the pipeline; the pipeline warns when it differs from the default and names a database that the table does not use.

> [!WARNING]
> Consolidation with `--consolidate_taxonomies driver` is experimental.
> It has not been benchmarked, and a consolidated taxonomy is not necessarily more accurate than that of a single database.
> Check the result against the tables of the individual databases and classifiers, which are always published.

###### Presets

`--consolidation_rules ssu_rrna` is the only preset (`assets/consolidation_rules/ssu_rrna.csv`).
It uses SILVA 138.2 as the driver, and its databases cover the small subunit rRNA gene of bacteria and archaea (16S) and of eukaryotes (18S).
It was run on paired-end V3-V4 16S data with many chloroplast sequences and on the 515Y/926R 16S and 18S mock communities of [Yeh et al. 2021](https://doi.org/10.1111/1462-2920.15553), which showed that every rule applies and that the ASVs reach the intended database.
It was not tested for accuracy, because the true composition is not known.
Chloroplast sequences go to PR2 5.1.0, and mitochondrial sequences stay with SILVA, which has them as a bacterial family.
PR2 names plastid sequences with a suffix on every rank, e.g. `Eukaryota:plas`, so the `Domain` column of the consolidated table holds `Eukaryota:plas` for chloroplast ASVs.
PR2 gave few mitochondrial sequences a classification beyond the domain, which is why they stay with SILVA.
PR2 holds partial-length sequences, so it can classify some regions less well than SILVA does.
Sequences that SILVA classifies as Bacteria or Archaea, and that are not organelles, go to SBDI-GTDB R11-RS232-2, and eukaryotes go to PR2 5.1.0.
The database versions are pinned, so the result does not change with the default database.
The taxa of the preset exist at those ranks in SILVA 138.2, where `Chloroplast` is an order and `Mitochondria` a family.
If you have a table that worked well for your amplicons, please share it in an issue or a pull request, so that it can become a preset.

###### Your own table

This example shows the notation for the three classifiers:

```csv
driver,rank,taxon,target
unite-fungi=8.3,Phylum,Ascomycota,DADA2:unite-fungi=8.2
unite-fungi=8.3,Phylum,Basidiomycota,SINTAX:unite-fungi=8.2
unite-fungi=8.3,,,VSEARCH-LCA:unite-fungi=8.2
```

In this table, ASVs that `unite-fungi=8.3` classifies in the phylum Ascomycota get the taxonomy of the DADA2 `unite-fungi=8.2` classification.
ASVs classified in the phylum Basidiomycota get the taxonomy of the SINTAX `unite-fungi=8.2` classification.
All remaining ASVs get the taxonomy of the VSEARCH-LCA `unite-fungi=8.2` classification, because the last row has no `rank` and `taxon`.

- The driver and each target is `CLASSIFIER:database` with the classifier `DADA2`, `SINTAX` or `VSEARCH-LCA`, e.g. `SINTAX:unite-fungi=8.2`.
  Only DADA2 can be used with several databases, so a bare name, e.g. `unite-fungi=8.3`, is a DADA2 `assignTaxonomy` database.
- Every row has the same driver, and at least one database is a DADA2 database. Only one SINTAX and one VSEARCH-LCA database can be used.
- For each ASV the rows are tried from the top, and the first row whose `rank` in the driver's result equals `taxon` applies. The ASV then takes the classification of `target`.
- A row with an empty `rank` and `taxon` applies to every ASV that no earlier row matched, so it goes last.
- A row whose target is the driver keeps the driver's classification, which stops later rows from applying to those ASVs.
- An ASV that the target leaves unclassified, or that no row matches, keeps the driver's classification.
  Unclassified means no rank at all, not counting placeholder names such as `Genus_sp.`.
- `rank` is one of the taxonomic levels of the driver's database, and `rank` and `taxon` must be spelled exactly as in that database.
- The pipeline prints a warning for rows that no ASV matched, which often means a misspelled taxon.

### Multiple region analysis with Sidle

Instead of relying on one short amplicon, scaffolding multiple regions along a reference can improve resolution over a single region. This method applies [Sidle (SMURF Implementation Done to acceLerate Efficiency)](https://github.com/jwdebelius/q2-sidle) within [QIIME2](https://qiime2.org/) with [Silva](https://www.arb-silva.de/) (see [licence](https://www.arb-silva.de/silva-license-information/)) or [Greengenes](http://greengenes.microbio.me/greengenes_release/) database.

For example, multiple variable regions of the 16S rRNA gene were sequenced with various primers and need to be unified. This leads to one unified abundance and taxonomy profile over all variable regions. However, ASV sequences are only available separately, there is no reconstruction of complete de-novo sequences feasible.

Information about sequencing data via [`--input`](#sample-sheet-input), region primers length information via [`--multiregion`](https://nf-co.re/ampliseq/parameters#multiregion), and a taxonomic database via [`--sidle_ref_taxonomy`](https://nf-co.re/ampliseq/parameters#sidle_ref_taxonomy) or [`--sidle_ref_tax_custom`](https://nf-co.re/ampliseq/parameters#sidle_ref_tax_custom) with [`--sidle_ref_seq_custom`](https://nf-co.re/ampliseq/parameters#sidle_ref_seq_custom) is required.

```bash
--input "samplesheet_multiregion_v3.tsv"  --multiregion "regions_multiregion_v3.tsv" --sidle_ref_taxonomy "silva=128"
```

The region information file can be tab-separated (.tsv), comma-separated (.csv), or in YAML format (.yml/.yaml) and can have two to four columns/entries with the following headers:

| Column        | Description                                                               |
| ------------- | ------------------------------------------------------------------------- |
| region        | Unique region identifier                                                  |
| region_length | Minimum region length, sequences are trimmed and shorter ones are omitted |
| primer_fwd    | Forward primer sequence                                                   |
| primer_rev    | Reverse primer sequence                                                   |

For example, the tab-separated `regions_multiregion_v3.tsv` may contain:

| region  | primer_fwd            | primer_rev           | region_length |
| ------- | --------------------- | -------------------- | ------------- |
| region1 | TGGCGAACGGGTGAGTAA    | CCGTGTCTCAGTCCCARTG  | 145           |
| region2 | ACTCCTACGGGAGGCAGC    | GTATTACCGCGGCTGCTG   | 135           |
| region3 | GTGTAGCGGTGRAATGCG    | CCCGTCAATTCMTTTGAGTT | 200           |
| region4 | GGAGCATGTGGWTTAATTCGA | CGTTGCGGGACTTAACCC   | 115           |
| region5 | GGAGGAAGGTGGGGATGAC   | AAGGCCCGGGAACGTATT   | 150           |

> [!WARNING]
> Several downstream filtering options are not allowed or disabled when analysing multi region data. Disabled functions are any ASV postprocessing/filtering options that require sequences and also no sample subsetting using the metadata sheet is available (i.e. if provided, the metadata sheet has to include all samples that pass preprocessing).

### Metadata

Metadata is optional, but for performing downstream analysis such as barplots, diversity indices or differential abundance testing, a metadata file is essential.

> [!TIP]
> The metadata defines what samples are entering downstream analysis. For example, when having negative controls in the sample sheet, those can be omitted in the metadata sheet and will not enter downstream analysis with QIIME2.

```bash
--metadata "path/to/metadata.tsv"
```

For example:

| ID      | condition |
| ------- | --------- |
| sample1 | control   |
| sample2 | treatment |
| sample3 | control   |
| sample4 | treatment |

Please note the following requirements:

- The path must be enclosed in quotes
- The metadata file has to follow the QIIME2 specifications (https://docs.qiime2.org/2021.2/tutorials/metadata/)

The metadata file must be tab-separated with a header line. The first column in the tab-separated metadata file is the sample identifier column (required header: ID) and defines the sample or feature IDs associated with the dataset. In addition to the sample identifier column, the metadata file is required to have at least one column with multiple different non-numeric values but not all unique.

Sample identifiers should be 36 characters long or less, and also contain only ASCII alphanumeric characters (i.e. in the range of [a-z], [A-Z], or [0-9]), or the underscore (\_) character. For downstream analysis, by default all numeric columns, blanks or NA are removed, and only columns with multiple different values but not all unique are selected.

The columns which are to be assessed can be specified by `--metadata_category`. If `--metadata_category` isn't specified than all columns that fit the specification are automatically chosen.

### Comparison to expected outcomes

To investigate the quality of data generation and/or data analysis, analysis outcome is compared to expected results. Comparison steps are implemented in the pipeline and can be used with `--expected_*` parameters, details in the [parameter documentation](https://nf-co.re/ampliseq/parameters/#comparison).

The observed sequences will be aligned globally (using `VSEARCH --usearch_global`) to the expected sequences (`--expected_sequences`).
Depending on the region to analyse (`--expected_sequences_region`) the mismatches and gaps within the alignment will be summarized with or without terminal gaps.
The nucleotide differences will be evaluated for each observed sequence to its best match.

Observed sequences will be accepted as "match" to an expected sequence (i.e. true positive) if there are no mismatches or gaps in the region (adjustable with `--expected_sequences_mismatches`).
Both strands are searched, so an observed sequence that is the reverse complement of an expected sequence also counts as a match.
Expected abundances per sequence (`--expected_abundances`) enable sample specific presence/absence metrics and abundance-based comparisons.

Observed and expected sequences can form one-to-many, many-to-one, and many-to-many matches, depending on `--expected_sequences_region` and `--expected_sequences_mismatches` settings.
The parameter `--expected_sequences_merge` determines how observed and expected sequences will be aggregated by their analysed region. By default, when one observed sequence matches to several expected sequences, the expected sequence IDs will be concatenated and vice versa.
That means, for example, if observed sequences are shorter than expected sequences and the analysed region is "observed", each expected sequence (ID) that matches the same observed sequence will be aggregated.
This allows to compare unique comparable sequenced regions and their abundances.

Here an example of the aggregation of observed and expected IDs and abundances, assuming the table represents accepted matches.

| obsID | expID | exp_abund | obs_abund |
| ----- | ----- | --------- | --------- |
| a     | 1     | 6         | 2         |
| a     | 2     | 4         | 2         |
| c     | 3     | 9         | 4         |
| d     | 3     | 9         | 3         |
|       | 4     | 1         | 0         |
| e     | 5     | 4         | 5         |
| f     | 6     | 5         | 1         |
| f     | 7     | 1         | 1         |
| g     | 6     | 5         | 2         |
| g     | 7     | 1         | 2         |
| h     |       | 0         | 1         |

will be transformed to:

| obsID | expID | exp_abund | obs_abund |
| ----- | ----- | --------- | --------- |
| a     | 1-2   | 10        | 2         |
| c-d   | 3     | 9         | 7         |
| e     | 5     | 4         | 5         |
| g-f   | 6-7   | 6         | 3         |
| h     |       | 0         | 1         |
|       | 4     | 1         | 0         |

This aggregation will not work properly when many sequences are not observed, e.g. in the above example observed ID "a" links expected IDs "1" and "2", which would not have been aggregated if "a" would not have been observed.
This would inflate expected sequences.
Therefore, optimal sequence and abundance input are tailored towards the actual sequenced region and de-duplicated.

The mode of aggregation can be changed with `--expected_sequences_merge`.
For example, when the aim is to retain expected sequence numbers while comparing short observed sequences (i.e. V4 region of the 16S rRNA) to long expected sequences (i.e. full length 16S rRNA sequences), `--expected_sequences_merge observed` will aggregate observed IDs and abundances but not expected sequences.
However, observed and expected abundances are then not comparable any more, because multiple observed abundances were aggregated and might be multiplicated, i.e. the sum of all abundances can be >1.
Optimal results are obtained when sequence and abundance input are tailored towards the actual sequenced region and de-duplicated.

### Differential abundance analysis

Differential abundance analysis for relative abundance from microbial community analysis are plagued by multiple issues that aren't fully solved yet. But some approaches seem promising, for example Analysis of Composition of Microbiomes with Bias Correction ([ANCOM-BC](https://pubmed.ncbi.nlm.nih.gov/32665548/)). [ANCOM](https://pubmed.ncbi.nlm.nih.gov/26028277/), ANCOM-BC, and [ANCOM-BC2](https://pubmed.ncbi.nlm.nih.gov/38158428/) are integrated into the pipeline, but only executed on request via `--ancom`, `--ancombc` or `--ancombc2`, more details in the [nf-core/ampliseq website parameter documentation](https://nf-co.re/ampliseq/parameters/#differential-abundance-analysis).

### Phylogenetic placement

The pipeline can perform phylogenetic placement of ASV sequences in reference trees using [EPA-NG](https://github.com/pierrebarbera/epa-ng) using the same code as [nf-core/phyloplace](https://nf-co.re/phyloplace).
This can be done either a single reference for all ASV sequences, or multiple references, see below.

#### Single reference phylogenetic placement

Adding the parameters `--pplace_tree`, `--pplace_aln`, `--pplace_alnmethod`, `--pplace_model`, `--pplace_taxonomy` and `--pplace_name` will perform phylogenetic placement of ASV sequences in the specified reference phylogeny.
See the [nf-core/ampliseq parameter documentation](https://nf-co.re/ampliseq/parameters) for more information about the parameters.

#### Multiple reference phylogenetic placement

The pipeline can select reference trees for placement from a set by first running [HMMER](http://hmmer.org/).
The set is provided with a spreadsheet passed to the [`--pplace_sheet`](https://nf-co.re/ampliseq/parameters#pplace_sheet), see example below.
Each row in the spreadsheet needs to specify at least `target` and `hmm`.
For each ASV sequence, the best matching hmm profile decides which reference phylogeny, if any, will be used for placement.
When there's a `refseqfile`, `refphylogeny`, `model` and `taxonomy`, best matching ASV sequences will be placed in the specified phylogeny.
If there is no reference tree information, ASV sequences matching these hmm profiles best will not be placed.
The latter can be used to attract false positive sequences away from being placed in any of the trees.
For hmm files with multiple profiles, the `extract_hmm` specifies which profile to use.
Finally, you can specify `min_bitscore` to set a minimum score for a sequence to be included in further processing.

> [!NOTE]
> For different reasons, taxonomies created by phylogenetic placement in multiple reference trees are currently not used as taxonomy for downstream analyses such as QIIME2.

```csv title="pplace_sheet.csv"
target,alignmethod,hmm,extract_hmm,refseqfile,refphylogeny,model,taxonomy
archaea16s,clustalo,https://raw.githubusercontent.com/tseemann/barrnap/master/db/arc.hmm,16S_rRNA,archaea.newick,archaea.alnfna,GTR+F+I+G4,archaea.taxonomy.tsv
bacteria16s,clustalo,https://raw.githubusercontent.com/tseemann/barrnap/master/db/bac.hmm,16S_rRNA,bacteria.newick,bacteria.alnfna,GTR+F+I+G4,bacteria.taxonomy.tsv
euk18s,clustalo,https://raw.githubusercontent.com/tseemann/barrnap/master/db/euk.hmm,18S_rRNA,,,,
```

#### Placement in database-provided phylogenies

Reference databases for taxonomy can provide reference phylogenies for placement (currently only SBDI-GTDB from release R10-RS226-2).
This is not run by default since it takes quite a lot of resources.
If you want to enable this, set `--run_pplace`.

> [!NOTE]
> Phylogenetic placement requires a lot of memory when the reference phylogeny is large.
> `EPANG_PLACE` requests memory according to the size of the reference tree and the number of rate categories in the model, and never less than 50 GB.
> The bacterial tree of the default `sbdi-gtdb=R11-RS232-2` makes it request about 175 GB.
> If your machines have less memory, `--dada_ref_taxonomy sbdi-gtdb=R11-RS232-1` requests about 65 GB.
> The calculation is calibrated on 16S rRNA gene alignments, so protein or much longer alignments may need more than is requested.
> Requests can be changed, see [resource requests](#resource-requests) below.

### Updating the pipeline

When you run the below command, Nextflow automatically pulls the pipeline code from GitHub and stores it as a cached version. When running the pipeline after this, it will always use the cached version if available - even if the pipeline has been updated since. To make sure that you're running the latest version of the pipeline, make sure that you regularly update the cached version of the pipeline:

```bash
nextflow pull nf-core/ampliseq
```

### Reproducibility

It is a good idea to specify the pipeline version when running the pipeline on your data. This ensures that a specific version of the pipeline code and software are used when you run your pipeline. If you keep using the same tag, you'll be running the same version of the pipeline, even if there have been changes to the code since.

First, go to the [nf-core/ampliseq releases page](https://github.com/nf-core/ampliseq/releases) and find the latest pipeline version - numeric only (eg. `2.17.0`). Then specify this when running the pipeline with `-r` (one hyphen) - eg. `-r 2.17.0`. Of course, you can switch to another version by changing the number after the `-r` flag.

This version number will be logged in reports when you run the pipeline, so that you'll know what you used when you look back in the future. For example, at the bottom of the MultiQC reports.

To further assist in reproducibility, you can use share and reuse [parameter files](#running-the-pipeline) to repeat pipeline runs with the same settings without having to write out a command with every single parameter.

> [!TIP]
> If you wish to share such profile (such as upload as supplementary material for academic publications), make sure to NOT include cluster specific paths to files, nor institutional specific profiles.

## Core Nextflow arguments

> [!NOTE]
> These options are part of Nextflow and use a _single_ hyphen (pipeline parameters use a double-hyphen)

### `-profile`

Use this parameter to choose a configuration profile. Profiles can give configuration presets for different compute environments.

Several generic profiles are bundled with the pipeline which instruct the pipeline to use software packaged using different methods (Docker, Singularity, Podman, Shifter, Charliecloud, Apptainer, Conda) - see below.

> [!IMPORTANT]
> We highly recommend the use of Docker or Singularity containers for full pipeline reproducibility, however when this is not possible, Conda is also supported.

The pipeline also dynamically loads configurations from [https://github.com/nf-core/configs](https://github.com/nf-core/configs) when it runs, making multiple config profiles for various institutional clusters available at run time. For more information and to check if your system is supported, please see the [nf-core/configs documentation](https://github.com/nf-core/configs#documentation).

Note that multiple profiles can be loaded, for example: `-profile test,docker` - the order of arguments is important!
They are loaded in sequence, so later profiles can overwrite earlier profiles.

If `-profile` is not specified, the pipeline will run locally and expect all software to be installed and available on the `PATH`. This is _not_ recommended, since it can lead to different results on different machines dependent on the computer environment.

- `test`
  - A profile with a complete configuration for automated testing
  - Includes links to test data so needs no other parameters
- `docker`
  - A generic configuration profile to be used with [Docker](https://docker.com/)
- `singularity`
  - A generic configuration profile to be used with [Singularity](https://sylabs.io/docs/)
- `podman`
  - A generic configuration profile to be used with [Podman](https://podman.io/)
- `shifter`
  - A generic configuration profile to be used with [Shifter](https://nersc.gitlab.io/development/shifter/how-to-use/)
- `charliecloud`
  - A generic configuration profile to be used with [Charliecloud](https://charliecloud.io/)
- `apptainer`
  - A generic configuration profile to be used with [Apptainer](https://apptainer.org/)
- `wave`
  - A generic configuration profile to enable [Wave](https://seqera.io/wave/) containers. Use together with one of the above (requires Nextflow `24.03.0-edge` or later).
- `conda`
  - A generic configuration profile to be used with [Conda](https://conda.io/docs/). Please only use Conda as a last resort i.e. when it's not possible to run the pipeline with Docker, Singularity, Podman, Shifter, Charliecloud, or Apptainer.

### `-resume`

Specify this when restarting a pipeline. Nextflow will use cached results from any pipeline steps where the inputs are the same, continuing from where it got to previously. For input to be considered the same, not only the names must be identical but the files' contents as well. For more info about this parameter, see [this blog post](https://www.nextflow.io/blog/2019/demystifying-nextflow-resume.html).

You can also supply a run name to resume a specific run: `-resume [run-name]`. Use the `nextflow log` command to show previous run names.

### `-c`

Specify the path to a specific config file (this is a core Nextflow command). See the [nf-core website documentation](https://nf-co.re/usage/configuration) for more information.

## Custom configuration

### Resource requests

Whilst the default requirements set within the pipeline will hopefully work for most people and with most input data, you may find that you want to customise the compute resources that the pipeline requests. Each step in the pipeline has a default set of requirements for number of CPUs, memory and time. For most of the pipeline steps, if the job exits with any of the error codes specified [here](https://github.com/nf-core/rnaseq/blob/4c27ef5610c87db00c3c5a3eed10b1d161abf575/conf/base.config#L18) it will automatically be resubmitted with higher resources request (2 x original, then 3 x original). If it still fails after the third attempt then the pipeline execution is stopped.

To change the resource requests, please see the [max resources](https://nf-co.re/docs/running/configuration/nextflow-for-your-system#set-max-resources) and [customise process resources](https://nf-co.re/docs/running/configuration/nextflow-for-your-system#customize-process-resources) section of the nf-core website.

### Custom Containers

In some cases, you may wish to change the container or conda environment used by a pipeline steps for a particular tool. By default, nf-core pipelines use containers and software from the [biocontainers](https://biocontainers.pro/) or [bioconda](https://bioconda.github.io/) projects. However, in some cases the pipeline specified version maybe out of date.

To use a different container from the default container or conda environment specified in a pipeline, please see the [updating tool versions](https://nf-co.re/docs/running/configuration/nextflow-for-your-system#update-tool-versions) section of the nf-core website.

### Custom Tool Arguments

A pipeline might not always support every possible argument or option of a particular tool used in pipeline. Fortunately, nf-core pipelines provide some freedom to users to insert additional parameters that the pipeline does not include by default.

To learn how to provide additional arguments to a particular tool of the pipeline, please see the [customising tool arguments](https://nf-co.re/docs/running/configuration/nextflow-for-your-system#modifying-tool-arguments) section of the nf-core website.

### nf-core/configs

In most cases, you will only need to create a custom config as a one-off but if you and others within your organisation are likely to be running nf-core pipelines regularly and need to use the same settings regularly it may be a good idea to request that your custom config file is uploaded to the `nf-core/configs` git repository. Before you do this please can you test that the config file works with your pipeline of choice using the `-c` parameter. You can then create a pull request to the `nf-core/configs` repository with the addition of your config file, associated documentation file (see examples in [`nf-core/configs/docs`](https://github.com/nf-core/configs/tree/master/docs)), and amending [`nfcore_custom.config`](https://github.com/nf-core/configs/blob/master/nfcore_custom.config) to include your custom profile.

See the main [Nextflow documentation](https://www.nextflow.io/docs/latest/config.html) for more information about creating your own configuration files.

If you have any questions or issues please send us a message on [Slack](https://nf-co.re/join/slack) on the [`#configs` channel](https://nfcore.slack.com/channels/configs).

## Running in the background

Nextflow handles job submissions and supervises the running jobs. The Nextflow process must run until the pipeline is finished.

The Nextflow `-bg` flag launches Nextflow in the background, detached from your terminal so that the workflow does not stop if you log out of your session. The logs are saved to a file.

Alternatively, you can use `screen` / `tmux` or similar tool to create a detached session which you can log back into at a later time.
Some HPC setups also allow you to run nextflow within a cluster job submitted your job scheduler (from where it submits more jobs).

## Nextflow memory requirements

In some cases, the Nextflow Java virtual machines can start to request a large amount of memory.
We recommend adding the following line to your environment to limit this (typically in `~/.bashrc` or `~./bash_profile`):

```bash
NXF_OPTS='-Xms1g -Xmx4g'
```
