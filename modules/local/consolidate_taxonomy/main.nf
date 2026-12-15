process CONSOLIDATE_TAXONOMY {
    tag "${method}"
    label 'process_low'

    conda "${moduleDir}/environment.yml"
    container "${ workflow.containerEngine in ['singularity', 'apptainer'] && !task.ext.singularity_pull_docker_container ?
        'https://community-cr-prod.seqera.io/docker/registry/v2/blobs/sha256/81/81153df5d53322e6d91b2c4c9bc4da50774fb1d101ead002fe75bb75fc6f036c/data' :
        'community.wave.seqera.io/library/bioconductor-dada2_r-base_r-digest_tbb:38acac09bac46f36' }"

    input:
    path(tax_files, stageAs: 'tax_*.tsv')
    val(method)
    val(sources)
    val(taxlevels_input)
    val(outfile)
    path(rules)

    output:
    path(outfile)        , emit: tsv
    path "*.rule_counts.tsv", emit: rule_counts, optional: true
    path "versions.yml"  , emit: versions_consolidate_taxonomy, topic: versions

    script:
    def taxlevels = taxlevels_input ?
        'c("' + taxlevels_input.split(",").join('","') + '")' :
        'c("Kingdom", "Phylum", "Class", "Order", "Family", "Genus", "Species")'
    """
    #!/usr/bin/env Rscript

    method <- "$method"
    files <- strsplit("${tax_files.join(',')}", ",", fixed = TRUE)[[1]]
    # one "CLASSIFIER:database" per file, in file order; the position breaks ties
    sources <- strsplit("$sources", ",", fixed = TRUE)[[1]]
    source_classifier <- sub(":.*\$", "", sources)
    source_database <- sub("^[^:]*:", "", sources)
    stopifnot(length(sources) == length(files))

    # the consolidated table feeds every downstream consumer that expects one taxonomy per ASV
    # (QIIME2 import, phyloseq/TSE), all of which read ranks positionally or by name -- so the
    # output carries exactly these ranks, whichever database won a given ASV.
    target_ranks <- $taxlevels

    # everything that isn't one of these occupies a rank position. SH and BOLD_bin are
    # identifiers rather than ranks, the same distinction bin/parse_dada2_taxonomy.r makes.
    is_meta <- function(cols) cols %in% c("ASV_ID", "confidence", "sequence", "classifier", "database", "SH", "BOLD_bin") | grepl("_confidence\$|_exact\$", cols)

    # rank vocabulary differs by database: a database roots at Domain or at Kingdom depending on
    # what it holds, and PR2 puts Supergroup,Division,Subdivision ahead of Class where the others
    # have Phylum. Domain fills the same slot as Kingdom and Division the same slot as Phylum, so
    # those are renamed into whichever of the pair target_ranks uses; Supergroup and Subdivision
    # have no counterpart and are dropped. See docs/usage.md for the full rationale.
    rank_synonyms <- c(Domain = "Kingdom", Kingdom = "Domain", Division = "Phylum", Phylum = "Division")

    harmonize <- function(df) {
        cols <- colnames(df)
        ranks <- cols[!is_meta(cols)]
        mapped <- ifelse(ranks %in% target_ranks, ranks, rank_synonyms[ranks])
        names(mapped) <- ranks
        # a synonym fills its slot only when no column of that name exists, so a database
        # holding both Domain and Kingdom keeps the one the target uses and drops the other
        mapped[!(ranks %in% target_ranks) & mapped %in% ranks] <- NA
        mapped <- mapped[!is.na(mapped) & mapped %in% target_ranks]
        # a rank without a slot in target_ranks takes its bootstrap column with it
        dropped <- setdiff(ranks, names(mapped))
        from <- setdiff(cols, c(dropped, paste0(tolower(dropped), "_confidence")))
        to <- from
        to[match(names(mapped), from)] <- unname(mapped)
        conf_from <- paste0(tolower(names(mapped)), "_confidence")
        renamed_conf <- conf_from %in% from
        to[match(conf_from[renamed_conf], from)] <- paste0(tolower(unname(mapped)), "_confidence")[renamed_conf]
        df <- df[, from, drop = FALSE]
        colnames(df) <- to
        df
    }

    tables <- lapply(seq_along(files), function(i) {
        f <- files[i]
        # character, so a rank that happens to be only "F" or "T" is not read as logical
        df <- read.delim(f, sep = "\\t", header = TRUE, na.strings = "", colClasses = "character", check.names = FALSE)
        conf_cols <- grep("^confidence\$|_confidence\$", colnames(df), value = TRUE)
        df[conf_cols] <- lapply(df[conf_cols], as.numeric)
        own_ranks <- colnames(df)[!is_meta(colnames(df))]
        df <- harmonize(df)
        if (!any(colnames(df) %in% target_ranks)) {
            stop(paste0("None of the ranks of ", sources[i], " (", paste(own_ranks, collapse = ","), ") are among the taxonomic levels used for consolidation (", paste(target_ranks, collapse = ","), "). All consolidated tables need the same rank names."))
        }
        df\$classifier <- source_classifier[i]
        df\$database <- source_database[i]
        df\$source_index <- i
        df
    })

    # a database whose reference taxonomy never reaches species level for this data won't have a
    # "Species"/"species_confidence" column at all -- align every table to the union of columns
    # seen across all of them before binding, so rbind() doesn't choke on a column-count mismatch.
    all_cols <- Reduce(union, lapply(tables, colnames))
    tables <- lapply(tables, function(df) {
        missing_cols <- setdiff(all_cols, colnames(df))
        df[missing_cols] <- NA
        df[, all_cols]
    })
    combined <- do.call(rbind, tables)

    rank_cols <- intersect(target_ranks, colnames(combined))

    if (!(method %in% c("most-specific", "score", "driver"))) {
        stop(paste0("Unknown consolidation method: ", method))
    }

    # Domain/Kingdom and Division/Phylum are two names for one slot (see rank_synonyms), and
    # target_ranks can carry both, so a pair counts as one rank.
    # SH and BOLD_bin are identifiers, not ranks.
    score_cols <- setdiff(rank_cols, c("SH", "BOLD_bin"))
    slots <- unique(lapply(score_cols, function(r) sort(intersect(c(r, rank_synonyms[r]), score_cols))))
    assigned <- matrix(FALSE, nrow = nrow(combined), ncol = length(slots))
    slot_conf <- matrix(NA_real_, nrow = nrow(combined), ncol = length(slots))
    # PR2 names a missing taxon after its parent (Genus_sp., Order_X, Order_XX); such names add no depth
    is_placeholder <- function(x) grepl("_X+\$|_sp[.]\$", x)
    for (i in seq_along(slots)) {
        rank_values <- as.matrix(combined[, slots[[i]], drop = FALSE])
        rank_values[is_placeholder(rank_values)] <- NA
        assigned[, i] <- rowSums(!is.na(rank_values)) > 0
        conf_cols <- intersect(paste0(tolower(slots[[i]]), "_confidence"), colnames(combined))
        if (length(conf_cols) > 0) {
            slot_conf[, i] <- suppressWarnings(apply(combined[, conf_cols, drop = FALSE], 1, max, na.rm = TRUE))
        }
    }
    # DADA2 reports a bootstrap for unassigned ranks too; only assigned ranks are compared
    slot_conf[!assigned | is.infinite(slot_conf)] <- NA
    comparable <- assigned & !is.na(slot_conf)
    depth <- apply(assigned, 1, function(x) if (any(x)) max(which(x)) else 0)
    tiebreak <- combined\$source_index
    combined\$source_index <- NULL

    # bootstraps only fall with depth, so each database's own deepest rank would favour shallow
    # assignments; compare at the deepest rank that all remaining candidates assigned instead
    pick_by_score <- function(rows) {
        cand <- rows[depth[rows] > 0]
        if (length(cand) == 0) cand <- rows
        previous <- 0
        while (length(cand) > 1) {
            shared <- which(colSums(!comparable[cand, , drop = FALSE]) == 0)
            if (length(shared) == 0 || max(shared) <= previous) break
            previous <- max(shared)
            conf <- slot_conf[cand, previous]
            cand <- cand[conf == max(conf)]
            deeper <- cand[depth[cand] > previous]
            if (length(deeper) == 0) break
            cand <- deeper
        }
        cand <- cand[depth[cand] == max(depth[cand])]
        cand[which.min(tiebreak[cand])]
    }

    rows_by_asv <- split(seq_len(nrow(combined)), combined\$ASV_ID)
    rule_counts <- NULL
    if (method == "driver") {
        # a bare name is DADA2, as in the source labels; "=" and "." are replaced there too
        as_source <- function(x) gsub("[=.]", "_", ifelse(grepl(":", x, fixed = TRUE), x, paste0("DADA2:", x)))
        source_key <- paste0(source_classifier, ":", source_database)
        rules <- read.csv("$rules", fileEncoding = "UTF-8-BOM", colClasses = "character", na.strings = "", strip.white = TRUE, check.names = FALSE)
        driver_index <- match(unique(as_source(rules\$driver)), source_key)
        target_index <- match(as_source(rules\$target), source_key)
        stopifnot(length(driver_index) == 1, !is.na(driver_index), !anyNA(target_index))
        # a rank named Domain in the table is Kingdom in the output ranks, and the other way round
        rule_rank <- ifelse(is.na(rules\$rank) | rules\$rank %in% rank_cols, rules\$rank, rank_synonyms[rules\$rank])
        if (any(!is.na(rules\$rank) & !(rule_rank %in% rank_cols))) {
            stop(paste0("Rank(s) ", paste(unique(rules\$rank[!is.na(rules\$rank) & !(rule_rank %in% rank_cols)]), collapse = ","), " of the rules are not among the taxonomic levels used for consolidation (", paste(rank_cols, collapse = ","), ")"))
        }
        # first matching rule wins; an empty rank and taxon matches every ASV
        pick_by_rule <- function(rows) {
            driver_row <- rows[tiebreak[rows] == driver_index]
            if (length(driver_row) != 1) return(c(rows[which.min(tiebreak[rows])], NA, 0))
            for (k in seq_len(nrow(rules))) {
                if (!is.na(rule_rank[k]) && !isTRUE(combined[[rule_rank[k]]][driver_row] == rules\$taxon[k])) next
                if (target_index[k] == driver_index) return(c(driver_row, k, 1))
                target_row <- rows[tiebreak[rows] == target_index[k]]
                # an ASV the target leaves unclassified keeps the driver's classification
                if (length(target_row) == 1 && any(assigned[target_row, ])) return(c(target_row, k, 1))
                return(c(driver_row, k, 0))
            }
            c(driver_row, NA, 0)
        }
        picks <- vapply(rows_by_asv, pick_by_rule, numeric(3))
        winner_rows <- picks[1, ]
        matched_rule <- picks[2, ]
        used_target <- picks[3, ] == 1
        rule_counts <- data.frame(
            rule = c(seq_len(nrow(rules)), NA),
            driver = c(rules\$driver, NA), rank = c(rules\$rank, NA), taxon = c(rules\$taxon, NA), target = c(rules\$target, NA),
            asvs = c(vapply(seq_len(nrow(rules)), function(k) sum(matched_rule == k, na.rm = TRUE), numeric(1)), sum(is.na(matched_rule))),
            asvs_from_target = c(vapply(seq_len(nrow(rules)), function(k) sum(matched_rule == k & used_target, na.rm = TRUE), numeric(1)), NA),
            stringsAsFactors = FALSE
        )
        rule_counts\$rule[nrow(rule_counts)] <- "no rule"
    } else if (method == "score") {
        winner_rows <- vapply(rows_by_asv, pick_by_score, integer(1))
    } else {
        # most slots filled first, tie broken by earliest source (priority order)
        winner_rows <- vapply(rows_by_asv, function(rows) rows[order(-rowSums(assigned[rows, , drop = FALSE]), tiebreak[rows])][1], integer(1))
    }
    winners <- combined[winner_rows, ]
    # an ASV without any rank was classified by nobody, whichever source came first
    winners[rowSums(assigned[winner_rows, , drop = FALSE]) == 0, c("classifier", "database")] <- NA
    # DADA2 bootstraps (0-100) and SINTAX probabilities (0-1) must not share one column
    if (length(unique(source_classifier)) > 1 && "confidence" %in% colnames(winners)) winners\$confidence <- NA

    # same column order as a single-database dada2_taxonomy.nf table, with any identifier column
    # (SH, BOLD_bin, Species_exact) kept after the ranks and the new provenance column last
    tail_cols <- c("confidence", paste0(tolower(rank_cols), "_confidence"), "sequence", "classifier", "database")
    extras <- setdiff(colnames(winners), c("ASV_ID", rank_cols, tail_cols))
    winners <- winners[ , c("ASV_ID", rank_cols, extras, intersect(tail_cols, colnames(winners))) ]

    write.table(winners, file = "$outfile", sep = "\\t", row.names = FALSE, col.names = TRUE, quote = FALSE, na = '')
    if (!is.null(rule_counts)) {
        write.table(rule_counts, file = sub("[.]tsv\$", ".rule_counts.tsv", "$outfile"), sep = "\\t", row.names = FALSE, col.names = TRUE, quote = FALSE, na = '')
    }

    writeLines(c("\\"${task.process}\\":", paste0("    R: ", paste0(R.Version()[c("major","minor")], collapse = "."))), "versions.yml")
    """

    stub:
    def rule_counts = outfile.replaceFirst(/\.tsv$/, '.rule_counts.tsv')
    """
    echo -e "ASV_ID\tKingdom\tPhylum\tClass\tOrder\tFamily\tGenus" > ${outfile}
    if [ "${method}" = "driver" ]; then
        echo -e "rule\tdriver\trank\ttaxon\ttarget\tasvs\tasvs_from_target" > ${rule_counts}
    fi

    cat <<-END_VERSIONS > versions.yml
    "${task.process}":
        R: stub
    END_VERSIONS
    """
}
