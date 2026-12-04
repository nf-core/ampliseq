process DADA2_TAXONOMY {
    tag "${fasta},${database}"
    label 'process_high'

    conda "${moduleDir}/environment.yml"
    container "${ workflow.containerEngine in ['singularity', 'apptainer'] && !task.ext.singularity_pull_docker_container ?
        'https://community-cr-prod.seqera.io/docker/registry/v2/blobs/sha256/81/81153df5d53322e6d91b2c4c9bc4da50774fb1d101ead002fe75bb75fc6f036c/data' :
        'community.wave.seqera.io/library/bioconductor-dada2_r-base_r-digest_tbb:38acac09bac46f36' }"

    input:
    tuple val(db_key), path(fasta), path(database), val(outfile), val(taxlevels_input)

    output:
    tuple val(db_key), path("*${outfile}.tsv") , emit: tsv
    tuple val(db_key), path("*${outfile}.rds") , emit: rds
    path "versions.yml"      , emit: versions_dada2_taxonomy, topic: versions
    path "*.args.txt"        , emit: args

    script:
    def args = task.ext.args ?: ''
    def taxlevels = taxlevels_input ?
        'c("' + taxlevels_input.split(",").join('","') + '")' :
        'c("Kingdom", "Phylum", "Class", "Order", "Family", "Genus", "Species")'
    def seed = task.ext.seed ?: '100'
    def max_strings = task.ext.max_taxonomy_strings ?: 65535
    """
    #!/usr/bin/env Rscript
    suppressPackageStartupMessages(library(dada2))
    set.seed($seed) # Initialize random number generator for reproducibility

    # Counted as assignTaxonomy() does: in UNITE (fungi/eukaryote) headers, only the fifth |-separated field is the taxonomy
    ref_tax <- trimws(Biostrings::fasta.index(\"$database\")\$desc)
    if (all(grepl("FU\\\\|re[pf]s", ref_tax[1:10]))) ref_tax <- sapply(strsplit(ref_tax, "\\\\|"), function(x) x[5])
    n_strings <- length(unique(ref_tax))
    if (n_strings > $max_strings) {
        stop(paste0("The reference $database has ", n_strings, " distinct headers. ",
            "DADA2 assignTaxonomy returns wrong taxa without an error for more than $max_strings (https://github.com/benjjneb/dada2/issues/2222). ",
            "End the headers at genus, and assign species with addSpecies (for --dada_ref_tax_custom, give them with --dada_ref_tax_custom_sp)."))
    }

    taxlevels <- $taxlevels

    seq <- getSequences(\"$fasta\", collapse = TRUE, silence = FALSE)
    taxa <- assignTaxonomy(seq, \"$database\", taxLevels = taxlevels, $args, multithread = $task.cpus, verbose=TRUE, outputBootstraps = TRUE)

    # (1) Make a data frame, add ASV_ID from seq
    tx <- data.frame(ASV_ID = names(seq), taxa, sequence = row.names(taxa\$tax), row.names = names(seq))

    # (2) Set confidence to the bootstrap for the most specific taxon, and expose
    # the per-rank bootstrap too (as a fractional confidence, one column per rank)
    # extract columns with taxonomic values
    tax <- tx[ , grepl( "tax." , names( tx ) ) ]
    # find first occurrence of NA
    res <- max.col(is.na(tax), ties = "first")
    # correct if no NA is present in column to NA
    if(any(res == 1)) is.na(res) <- (res == 1) & !is.na(tax[[1]])
    # find index of last entry before NA, which is the bootstrap value
    res <- res-1
    # if NA choose last entry
    res[is.na(res)] <- ncol(tax)
    # extract bootstrap values (0-100) and expose them per rank as fractional confidence (0-1)
    boot <- tx[ , grepl( "boot." , names( tx ) ) ]
    rank_confidence <- boot / 100
    colnames(rank_confidence) <- paste0(tolower(sub("boot.", "", colnames(boot))), "_confidence")
    tx <- cbind(tx, rank_confidence)
    boot\$last_tax <- res
    valid_boot <- apply(boot,1,function(x) x[x[length(x)]][1]/100 )
    # replace missing bootstrap values (NA) with 0
    valid_boot[is.na(valid_boot)] <- 0
    # add bootstrap values to column confidence
    tx\$confidence <- valid_boot

    # (3) Reorder columns before writing to file
    expected_order <- c("ASV_ID",paste0("tax.",taxlevels),"confidence",colnames(rank_confidence),"sequence")
    expected_order <- intersect(expected_order,colnames(tx))
    taxa_export <- subset(tx, select = expected_order)
    colnames(taxa_export) <- sub("tax.", "", colnames(taxa_export))
    rownames(taxa_export) <- names(seq)

    write.table(taxa_export, file = \"${fasta.baseName}${outfile}.tsv\", sep = "\\t", row.names = FALSE, col.names = TRUE, quote = FALSE, na = '')

    # Save a version with rownames for addSpecies. Keep this a matrix: ASVs can share a sequence
    # (e.g. after ITS trimming), and a data.frame would rewrite the duplicate row name, which addSpecies() rejects as non-ACGT.
    taxa_export <- cbind( ASV_ID = tx\$ASV_ID, taxa\$tax, confidence = tx\$confidence, as.matrix(rank_confidence))
    saveRDS(taxa_export, "${fasta.baseName}${outfile}.rds")

    write.table('assignTaxonomy\t$args\ntaxlevels\t$taxlevels\nseed\t$seed', file = "assignTaxonomy${outfile}.args.txt", row.names = FALSE, col.names = FALSE, quote = FALSE, na = '')
    writeLines(c("\\"${task.process}\\":", paste0("    R: ", paste0(R.Version()[c("major","minor")], collapse = ".")),paste0("    dada2: ", packageVersion("dada2")) ), "versions.yml")
    """

    stub:
    """
    echo -e "ASV_ID\tKingdom\tPhylum\tClass\tOrder\tFamily\tGenus\tconfidence\tsequence" > ${fasta.baseName}${outfile}.tsv
    touch ${fasta.baseName}${outfile}.rds
    echo -e "assignTaxonomy\tstub" > assignTaxonomy${outfile}.args.txt

    cat <<-END_VERSIONS > versions.yml
    "${task.process}":
        dada2: stub
    END_VERSIONS
    """
}
