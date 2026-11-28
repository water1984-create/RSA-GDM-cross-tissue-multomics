#!/usr/bin/env Rscript

suppressPackageStartupMessages({
    library(digest)
})

options(stringsAsFactors = FALSE)

project_root <- normalizePath(getwd(), winslash = "/", mustWork = TRUE)
if (!file.exists(file.path(project_root, "data_manifest.csv"))) {
    stop("Run this script from the RSA_GDM_project root.", call. = FALSE)
}

lock_id <- "LOCK-20261115-01"
week9_signature_id <- "W9-ACC-20261115-212250"
analysis_date <- "2026-11-15"
results_dir <- file.path("results", "tables")

input_paths <- c(
    lock_candidates = "results/tables/lock_v1/rpl_candidate_genes.csv",
    lock_modules = "results/tables/lock_v1/rpl_candidate_modules.csv",
    lock_module_genes = "results/tables/lock_v1/rpl_candidate_module_genes.csv",
    lock_pathways = "results/tables/lock_v1/rpl_candidate_pathways.csv",
    week9_signature = "results/tables/lock_v1/week9_signature_manifest.csv",
    sample_map = "data/metadata/rpl_sample_map.csv",
    gse183555_matrix = paste0(
        "data/processed/qc/",
        "GSE183555_gene_filtered_qc_matrix.tsv.gz"
    ),
    gse65099_matrix = paste0(
        "data/processed/qc/",
        "GSE65099_gene_filtered_qc_matrix.tsv.gz"
    ),
    pathway_source = "results/tables/rpl_pathways_significant.csv",
    hgnc_mapping = paste0(
        "data/raw/reference/hgnc/",
        "hgnc_complete_set_2026-11-13.txt"
    ),
    analysis_script = "analysis/03_replication/14_rpl_external_replication.R"
)

missing_inputs <- input_paths[!file.exists(input_paths)]
if (length(missing_inputs) > 0L) {
    stop(
        "Missing required inputs: ",
        paste(unname(missing_inputs), collapse = ", "),
        call. = FALSE
    )
}

assert_true <- function(condition, message) {
    if (!isTRUE(condition)) {
        stop(message, call. = FALSE)
    }
}

read_utf8_csv <- function(path, ...) {
    lines <- readLines(path, warn = FALSE, encoding = "UTF-8")
    utils::read.csv(
        text = paste(lines, collapse = "\n"),
        check.names = FALSE,
        stringsAsFactors = FALSE,
        quote = "\"",
        ...
    )
}

write_table <- function(data, path) {
    utils::write.table(
        data,
        file = path,
        sep = ",",
        row.names = FALSE,
        col.names = TRUE,
        na = "",
        qmethod = "double",
        fileEncoding = "UTF-8"
    )
}

hash_sha256 <- function(path) {
    toupper(digest::digest(file = path, algo = "sha256", serialize = FALSE))
}

strip_ensembl_version <- function(x) {
    sub("\\..*$", "", as.character(x))
}

normalize_group <- function(x) {
    factor(x, levels = c("Control", "RPL"))
}

effect_metrics <- function(control_values, rpl_values) {
    control_values <- as.numeric(control_values)
    rpl_values <- as.numeric(rpl_values)
    n_control <- length(control_values)
    n_rpl <- length(rpl_values)
    assert_true(
        n_control >= 1L && n_rpl >= 1L,
        "Both groups must contain at least one sample."
    )

    mean_control <- mean(control_values)
    mean_rpl <- mean(rpl_values)
    difference <- mean_rpl - mean_control
    result <- list(
        control_mean = mean_control,
        rpl_mean = mean_rpl,
        log2FC = difference,
        se = NA_real_,
        t = NA_real_,
        df = NA_real_,
        p_value = NA_real_,
        ci95_low = NA_real_,
        ci95_high = NA_real_,
        hedges_g = NA_real_,
        hedges_g_se = NA_real_,
        hedges_g_ci95_low = NA_real_,
        hedges_g_ci95_high = NA_real_,
        inference_status = "descriptive_only_insufficient_replication"
    )

    if (n_control >= 2L && n_rpl >= 2L) {
        test <- tryCatch(
            stats::t.test(rpl_values, control_values, var.equal = FALSE),
            error = function(error) NULL
        )
        if (!is.null(test)) {
            result$se <- unname(test$stderr)
            result$t <- unname(test$statistic)
            result$df <- unname(test$parameter)
            result$p_value <- test$p.value
            critical <- stats::qt(0.975, df = result$df)
            result$ci95_low <- difference - critical * result$se
            result$ci95_high <- difference + critical * result$se
        }

        pooled_denominator <- n_control + n_rpl - 2L
        pooled_variance <- (
            (n_control - 1L) * stats::var(control_values) +
                (n_rpl - 1L) * stats::var(rpl_values)
        ) / pooled_denominator
        pooled_sd <- sqrt(pooled_variance)
        if (is.finite(pooled_sd) && pooled_sd > 0) {
            cohen_d <- difference / pooled_sd
            correction <- 1 - 3 / (4 * (n_control + n_rpl) - 9)
            hedges_g <- cohen_d * correction
            hedges_se <- sqrt(
                (n_control + n_rpl) / (n_control * n_rpl) +
                    (hedges_g^2) / (2 * pooled_denominator)
            )
            critical_g <- stats::qt(0.975, df = pooled_denominator)
            result$hedges_g <- hedges_g
            result$hedges_g_se <- hedges_se
            result$hedges_g_ci95_low <- hedges_g - critical_g * hedges_se
            result$hedges_g_ci95_high <- hedges_g + critical_g * hedges_se
        }
        result$inference_status <- "inferential_welch"
    }

    result
}

expected_sign <- function(direction) {
    ifelse(
        direction == "up_in_RPL",
        1,
        ifelse(direction == "down_in_RPL", -1, NA_real_)
    )
}

support_call <- function(fraction, p_greater, inference_status) {
    if (is.na(fraction)) {
        return("not_evaluable")
    }
    if (!identical(inference_status, "inferential_welch")) {
        return("descriptive_only_no_inference")
    }
    if (fraction >= 0.70 && !is.na(p_greater) && p_greater < 0.05) {
        return("exploratory_directional_support_signal")
    }
    if (fraction >= 0.55) {
        return("weak_or_mixed_directional_signal")
    }
    "no_clear_directional_signal"
}

message("Validating the Week 9 signature before opening external disease contrasts...")
signature_manifest <- read_utf8_csv(input_paths[["week9_signature"]])
assert_true(nrow(signature_manifest) == 23L, "Expected 23 signed Week 9 artifacts.")
signature_hash_failures <- character()
signature_size_failures <- character()
for (index in seq_len(nrow(signature_manifest))) {
    relative_path <- signature_manifest$path[[index]]
    if (!file.exists(relative_path)) {
        signature_hash_failures <- c(signature_hash_failures, relative_path)
        next
    }
    if (
        as.numeric(file.info(relative_path)$size) !=
            as.numeric(signature_manifest$bytes[[index]])
    ) {
        signature_size_failures <- c(signature_size_failures, relative_path)
    }
    if (hash_sha256(relative_path) != signature_manifest$sha256[[index]]) {
        signature_hash_failures <- c(signature_hash_failures, relative_path)
    }
}
assert_true(
    length(signature_size_failures) == 0L,
    paste(
        "Week 9 signed artifact size mismatch:",
        paste(signature_size_failures, collapse = ", ")
    )
)
assert_true(
    length(signature_hash_failures) == 0L,
    paste(
        "Week 9 signed artifact SHA256 mismatch:",
        paste(signature_hash_failures, collapse = ", ")
    )
)

message("Reading and validating frozen candidates and external metadata...")
candidates <- read_utf8_csv(input_paths[["lock_candidates"]])
modules <- read_utf8_csv(input_paths[["lock_modules"]])
module_genes <- read_utf8_csv(input_paths[["lock_module_genes"]])
locked_pathways <- read_utf8_csv(input_paths[["lock_pathways"]])
pathway_source <- read_utf8_csv(input_paths[["pathway_source"]])
sample_map <- read_utf8_csv(input_paths[["sample_map"]])

assert_true(nrow(candidates) == 950L, "Expected 950 frozen RPL candidate genes.")
assert_true(
    sum(candidates$candidate_tier == "strict_core") == 80L,
    "Expected 80 strict-core RPL candidates."
)
assert_true(!anyDuplicated(candidates$gene_symbol), "Candidate symbols are not unique.")
assert_true(nrow(modules) == 2L, "Expected exactly two frozen RPL modules.")
assert_true(setequal(modules$module, c("ME8", "ME11")), "Unexpected frozen modules.")
assert_true(nrow(module_genes) == 127L, "Expected 127 frozen module-gene rows.")
assert_true(
    length(unique(module_genes$gene_symbol)) == 127L,
    "Frozen module genes are not unique."
)
assert_true(nrow(locked_pathways) == 42L, "Expected 42 frozen RPL pathways.")
assert_true(nrow(pathway_source) == 42L, "Expected 42 frozen pathway source rows.")

pathway_key <- paste(pathway_source$collection, pathway_source$pathway, sep = "::")
locked_pathway_key <- paste(
    locked_pathways$collection,
    locked_pathways$pathway,
    sep = "::"
)
assert_true(
    setequal(pathway_key, locked_pathway_key),
    "Frozen pathway labels do not match the locked pathway table."
)
pathway_source <- pathway_source[match(locked_pathway_key, pathway_key), , drop = FALSE]
assert_true(
    all(!is.na(pathway_source$leading_edge_genes)) &&
        all(nzchar(pathway_source$leading_edge_genes)),
    "A frozen pathway lacks leading-edge genes."
)
assert_true(
    all(locked_pathways$direction == "suppressed_in_RPL"),
    "This Week 10 pathway rule expected only suppressed_in_RPL pathways."
)

candidates$gene_symbol <- toupper(trimws(candidates$gene_symbol))
module_genes$gene_symbol <- toupper(trimws(module_genes$gene_symbol))
pathway_leading_edge <- strsplit(
    pathway_source$leading_edge_genes,
    ";",
    fixed = TRUE
)
pathway_leading_edge <- lapply(
    pathway_leading_edge,
    function(genes) unique(toupper(trimws(genes[nzchar(trimws(genes))])))
)

analysis_symbols <- sort(unique(c(
    candidates$gene_symbol,
    module_genes$gene_symbol,
    unlist(pathway_leading_edge, use.names = FALSE)
)))
assert_true(length(analysis_symbols) > 0L, "No analysis symbols were assembled.")

expected_external <- list(
    GSE183555 = c(Control = 5L, RPL = 5L),
    GSE65099 = c(Control = 10L, RPL = 10L)
)
for (accession in names(expected_external)) {
    dataset_map <- sample_map[
        sample_map$dataset_accession == accession &
            sample_map$analysis_group %in% c("Control", "RPL"),
        ,
        drop = FALSE
    ]
    counts <- table(normalize_group(dataset_map$analysis_group))
    assert_true(
        identical(as.integer(counts), as.integer(expected_external[[accession]])),
        paste("Unexpected Control/RPL sample counts for", accession)
    )
}

message("Reading external expression matrices...")
gse183555 <- read.delim(
    gzfile(input_paths[["gse183555_matrix"]]),
    check.names = FALSE,
    row.names = 1,
    stringsAsFactors = FALSE
)
gse65099 <- read.delim(
    gzfile(input_paths[["gse65099_matrix"]]),
    check.names = FALSE,
    row.names = 1,
    stringsAsFactors = FALSE
)
gse183555 <- as.matrix(gse183555)
gse65099 <- as.matrix(gse65099)
storage.mode(gse183555) <- "double"
storage.mode(gse65099) <- "double"
assert_true(all(is.finite(gse183555)), "GSE183555 contains non-finite expression values.")
assert_true(all(is.finite(gse65099)), "GSE65099 contains non-finite expression values.")
assert_true(!anyDuplicated(rownames(gse183555)), "GSE183555 row IDs are not unique.")
assert_true(
    !anyDuplicated(toupper(trimws(rownames(gse65099)))),
    "GSE65099 symbols are not unique."
)

message("Mapping frozen symbols to independent external features...")
hgnc <- read.delim(
    input_paths[["hgnc_mapping"]],
    check.names = FALSE,
    quote = "",
    comment.char = "",
    stringsAsFactors = FALSE
)
required_hgnc_columns <- c("status", "symbol", "ensembl_gene_id")
assert_true(
    all(required_hgnc_columns %in% names(hgnc)),
    "HGNC mapping lacks required columns."
)
hgnc <- hgnc[
    hgnc$status == "Approved" &
        !is.na(hgnc$ensembl_gene_id) &
        nzchar(hgnc$ensembl_gene_id),
    required_hgnc_columns,
    drop = FALSE
]
hgnc$symbol <- toupper(trimws(hgnc$symbol))
hgnc$ensembl_gene_id <- strip_ensembl_version(hgnc$ensembl_gene_id)
hgnc <- hgnc[!duplicated(hgnc[, c("symbol", "ensembl_gene_id")]), , drop = FALSE]

map_symbols_to_features <- function(dataset_accession, expression_matrix, symbols) {
    symbols <- toupper(trimws(symbols))
    if (dataset_accession == "GSE65099") {
        feature_symbols <- toupper(trimws(rownames(expression_matrix)))
        feature_index <- match(symbols, feature_symbols)
        return(data.frame(
            gene_symbol = symbols,
            external_feature_id = rownames(expression_matrix)[feature_index],
            mapping_status = ifelse(
                is.na(feature_index),
                "missing_in_external_matrix",
                "mapped_unique"
            ),
            mapping_source = ifelse(
                is.na(feature_index),
                "external_symbol",
                "external_symbol_exact"
            ),
            n_annotation_features = ifelse(is.na(feature_index), 0L, 1L),
            feature_mean_expression = ifelse(
                is.na(feature_index),
                NA_real_,
                rowMeans(expression_matrix)[feature_index]
            ),
            stringsAsFactors = FALSE,
            check.names = FALSE
        ))
    }

    if (dataset_accession == "GSE183555") {
        matrix_ids <- strip_ensembl_version(rownames(expression_matrix))
        annotation <- hgnc[
            hgnc$ensembl_gene_id %in% matrix_ids,
            c("symbol", "ensembl_gene_id"),
            drop = FALSE
        ]
        feature_mean <- rowMeans(expression_matrix)
        names(feature_mean) <- matrix_ids
        rows <- lapply(symbols, function(symbol) {
            ensembl_ids <- unique(annotation$ensembl_gene_id[
                annotation$symbol == symbol
            ])
            ensembl_ids <- ensembl_ids[
                match(ensembl_ids, matrix_ids, nomatch = 0L) > 0L
            ]
            if (length(ensembl_ids) == 0L) {
                return(data.frame(
                    gene_symbol = symbol,
                    external_feature_id = NA_character_,
                    mapping_status = "missing_in_external_matrix",
                    mapping_source = "hgnc_exact_symbol",
                    n_annotation_features = 0L,
                    feature_mean_expression = NA_real_,
                    stringsAsFactors = FALSE
                ))
            }
            means <- feature_mean[ensembl_ids]
            selected_id <- ensembl_ids[order(-means, ensembl_ids)][[1L]]
            data.frame(
                gene_symbol = symbol,
                external_feature_id = selected_id,
                mapping_status = if (length(ensembl_ids) == 1L) {
                    "mapped_unique"
                } else {
                    "mapped_multiple_collapsed"
                },
                mapping_source = "hgnc_exact_symbol",
                n_annotation_features = length(ensembl_ids),
                feature_mean_expression = feature_mean[[selected_id]],
                stringsAsFactors = FALSE
            )
        })
        return(do.call(rbind, rows))
    }

    stop("Unsupported dataset accession.", call. = FALSE)
}

comparison_definitions <- list(
    list(
        accession = "GSE183555",
        comparison = "GSE183555_primary_cross_tissue",
        comparison_role = "primary_cross_tissue",
        tissue = "endometrial_gland"
    ),
    list(
        accession = "GSE65099",
        comparison = "GSE65099_include_C8",
        comparison_role = "primary",
        tissue = "whole_endometrium_pipelle"
    ),
    list(
        accession = "GSE65099",
        comparison = "GSE65099_exclude_C8",
        comparison_role = "sensitivity",
        tissue = "whole_endometrium_pipelle"
    ),
    list(
        accession = "GSE65099",
        comparison = "GSE65099_only_C8",
        comparison_role = "sensitivity_single_control",
        tissue = "whole_endometrium_pipelle"
    )
)

select_comparison_map <- function(definition) {
    dataset_map <- sample_map[
        sample_map$dataset_accession == definition$accession &
            sample_map$inclusion_status %in%
                c("eligible", "eligible_with_sensitivity"),
        ,
        drop = FALSE
    ]
    if (definition$comparison == "GSE65099_exclude_C8") {
        dataset_map <- dataset_map[dataset_map$source_subject_id != "C8", , drop = FALSE]
    }
    if (definition$comparison == "GSE65099_only_C8") {
        dataset_map <- dataset_map[
            dataset_map$source_subject_id == "C8" |
                dataset_map$analysis_group == "RPL",
            ,
            drop = FALSE
        ]
    }
    dataset_map
}

gene_effect_tables <- list()
candidate_effect_tables <- list()
module_score_tables <- list()
module_summary_tables <- list()
pathway_score_tables <- list()
pathway_summary_tables <- list()
audit_rows <- list()

add_audit <- function(check, expected, observed, status, detail) {
    audit_rows[[length(audit_rows) + 1L]] <<- data.frame(
        check = check,
        expected = as.character(expected),
        observed = as.character(observed),
        status = status,
        detail = detail,
        stringsAsFactors = FALSE,
        check.names = FALSE
    )
}

add_audit(
    "week9_signed_artifacts_verified",
    23L,
    nrow(signature_manifest),
    "pass",
    paste("signature_id", week9_signature_id)
)
add_audit(
    "frozen_candidate_genes",
    950L,
    nrow(candidates),
    "pass",
    "All rows retained; no external-result filtering."
)
add_audit(
    "frozen_strict_core_genes",
    80L,
    sum(candidates$candidate_tier == "strict_core"),
    "pass",
    "Strict core is a frozen tier."
)
add_audit(
    "frozen_modules",
    "ME8;ME11",
    paste(modules$module, collapse = ";"),
    "pass",
    "No external-result module reselection."
)
add_audit(
    "frozen_pathways",
    42L,
    nrow(locked_pathways),
    "pass",
    "Frozen leading edges used only for descriptive pathway scores."
)
add_audit(
    "gdm_data_analyzed",
    "FALSE",
    "FALSE",
    "pass",
    "Week 10 is restricted to RPL external replication."
)
add_audit(
    "cross_dataset_expression_pooling",
    "FALSE",
    "FALSE",
    "pass",
    "Each accession is normalized, mapped and modeled independently."
)
add_audit(
    "meta_analysis_executed",
    "FALSE",
    "FALSE",
    "pass",
    "Reserved for Week 12."
)
add_audit(
    "leave_one_cohort_out_executed",
    "FALSE",
    "FALSE",
    "pass",
    "Reserved for Week 12."
)

for (definition_index in seq_along(comparison_definitions)) {
    definition <- comparison_definitions[[definition_index]]
    message(
        "Analyzing ",
        definition$comparison,
        " in ",
        definition$accession,
        "..."
    )
    comparison_map <- select_comparison_map(definition)
    assert_true(
        !anyDuplicated(comparison_map$gsm_id),
        paste("Duplicated GSM in", definition$comparison)
    )
    assert_true(
        setequal(
            names(table(normalize_group(comparison_map$analysis_group))),
            c("Control", "RPL")
        ),
        paste("Both groups are required in", definition$comparison)
    )
    assert_true(
        all(comparison_map$gsm_id %in% colnames(
            if (definition$accession == "GSE183555") gse183555 else gse65099
        )),
        paste("Sample-map GSMs are missing from", definition$accession)
    )

    expression_matrix <- if (definition$accession == "GSE183555") {
        gse183555
    } else {
        gse65099
    }
    selected_samples <- comparison_map$gsm_id
    selected_expression <- expression_matrix[, selected_samples, drop = FALSE]
    groups <- normalize_group(comparison_map$analysis_group)
    control_samples <- comparison_map$gsm_id[groups == "Control"]
    rpl_samples <- comparison_map$gsm_id[groups == "RPL"]
    comparison_inference <- if (
        length(control_samples) >= 2L && length(rpl_samples) >= 2L
    ) {
        "inferential_welch"
    } else {
        "descriptive_only_single_control"
    }

    feature_map <- map_symbols_to_features(
        definition$accession,
        selected_expression,
        analysis_symbols
    )
    mapped_feature_map <- feature_map[
        !is.na(feature_map$external_feature_id),
        ,
        drop = FALSE
    ]
    assert_true(nrow(mapped_feature_map) > 0L, "No features mapped in a comparison.")

    mapped_expression <- selected_expression[
        mapped_feature_map$external_feature_id,
        ,
        drop = FALSE
    ]
    rownames(mapped_expression) <- mapped_feature_map$gene_symbol
    effect_rows <- vector("list", nrow(mapped_expression))
    for (gene_index in seq_len(nrow(mapped_expression))) {
        gene_values <- mapped_expression[gene_index, ]
        metrics <- effect_metrics(
            gene_values[control_samples],
            gene_values[rpl_samples]
        )
        effect_rows[[gene_index]] <- data.frame(
            gene_symbol = rownames(mapped_expression)[[gene_index]],
            control_n = length(control_samples),
            rpl_n = length(rpl_samples),
            control_mean = metrics$control_mean,
            rpl_mean = metrics$rpl_mean,
            external_log2FC = metrics$log2FC,
            external_se = metrics$se,
            external_t = metrics$t,
            external_df = metrics$df,
            external_p = metrics$p_value,
            ci95_low = metrics$ci95_low,
            ci95_high = metrics$ci95_high,
            hedges_g = metrics$hedges_g,
            hedges_g_se = metrics$hedges_g_se,
            hedges_g_ci95_low = metrics$hedges_g_ci95_low,
            hedges_g_ci95_high = metrics$hedges_g_ci95_high,
            stringsAsFactors = FALSE,
            check.names = FALSE
        )
    }
    gene_effects <- do.call(rbind, effect_rows)
    gene_effects$external_fdr <- stats::p.adjust(
        gene_effects$external_p,
        method = "BH"
    )
    gene_effects$inference_status <- comparison_inference
    gene_effects <- data.frame(
        dataset_accession = definition$accession,
        comparison = definition$comparison,
        comparison_role = definition$comparison_role,
        tissue = definition$tissue,
        sample_unit = "donor_tissue_library",
        gene_effects,
        model = "Welch t-test; Hedges g",
        stringsAsFactors = FALSE,
        check.names = FALSE
    )
    gene_effect_tables[[definition$comparison]] <- gene_effects

    candidate_effect <- data.frame(
        dataset_accession = definition$accession,
        comparison = definition$comparison,
        comparison_role = definition$comparison_role,
        tissue = definition$tissue,
        sample_unit = "donor_tissue_library",
        candidate_order = candidates$candidate_order,
        gene_symbol = candidates$gene_symbol,
        discovery_tier = candidates$candidate_tier,
        discovery_direction = candidates$direction,
        discovery_log2FC = candidates$log2FC,
        discovery_FDR = candidates$FDR,
        stringsAsFactors = FALSE,
        check.names = FALSE
    )
    map_index <- match(candidate_effect$gene_symbol, feature_map$gene_symbol)
    effect_index <- match(candidate_effect$gene_symbol, gene_effects$gene_symbol)
    candidate_effect$external_feature_id <- feature_map$external_feature_id[map_index]
    candidate_effect$mapping_status <- feature_map$mapping_status[map_index]
    candidate_effect$mapping_source <- feature_map$mapping_source[map_index]
    candidate_effect$n_annotation_features <- feature_map$n_annotation_features[map_index]
    external_columns <- c(
        "external_log2FC",
        "external_se",
        "external_t",
        "external_df",
        "external_p",
        "external_fdr",
        "ci95_low",
        "ci95_high",
        "hedges_g",
        "hedges_g_se",
        "hedges_g_ci95_low",
        "hedges_g_ci95_high"
    )
    for (column in external_columns) {
        candidate_effect[[column]] <- gene_effects[[column]][effect_index]
    }
    candidate_effect$direction_consistent <- ifelse(
        is.na(candidate_effect$external_log2FC),
        NA,
        sign(candidate_effect$external_log2FC) ==
            expected_sign(candidate_effect$discovery_direction)
    )
    candidate_effect$inference_status <- comparison_inference
    candidate_effect$evidence_level <- "week10_single_comparison_not_stable_replication"
    candidate_effect_tables[[definition$comparison]] <- candidate_effect

    module_score_rows <- list()
    module_summary_rows <- list()
    for (module_index in seq_len(nrow(modules))) {
        module_name <- modules$module[[module_index]]
        frozen_module_symbols <- unique(module_genes$gene_symbol[
            module_genes$module == module_name
        ])
        module_map <- feature_map[
            feature_map$gene_symbol %in% frozen_module_symbols &
                !is.na(feature_map$external_feature_id),
            ,
            drop = FALSE
        ]
        module_map <- module_map[
            !duplicated(module_map$gene_symbol),
            ,
            drop = FALSE
        ]
        module_expression <- selected_expression[
            module_map$external_feature_id,
            ,
            drop = FALSE
        ]
        gene_mean <- rowMeans(module_expression)
        gene_sd <- apply(module_expression, 1L, stats::sd)
        usable_gene <- is.finite(gene_sd) & gene_sd > 0
        module_map <- module_map[usable_gene, , drop = FALSE]
        module_expression <- module_expression[usable_gene, , drop = FALSE]
        gene_mean <- gene_mean[usable_gene]
        gene_sd <- gene_sd[usable_gene]
        assert_true(
            nrow(module_expression) > 0L,
            paste("No usable genes for", module_name, definition$comparison)
        )
        z_expression <- (module_expression - gene_mean) / gene_sd
        sample_scores <- colMeans(z_expression)
        module_score_rows[[module_name]] <- data.frame(
            dataset_accession = definition$accession,
            comparison = definition$comparison,
            comparison_role = definition$comparison_role,
            tissue = definition$tissue,
            module = module_name,
            gsm_id = names(sample_scores),
            analysis_group = as.character(groups),
            mapped_module_genes = nrow(module_expression),
            frozen_module_genes = modules$module_size[[module_index]],
            module_score = as.numeric(sample_scores),
            stringsAsFactors = FALSE,
            check.names = FALSE
        )

        metrics <- effect_metrics(
            sample_scores[groups == "Control"],
            sample_scores[groups == "RPL"]
        )
        expected_module_sign <- sign(modules$rpl_eigengene_r[[module_index]])
        module_summary_rows[[module_name]] <- data.frame(
            dataset_accession = definition$accession,
            comparison = definition$comparison,
            comparison_role = definition$comparison_role,
            tissue = definition$tissue,
            module = module_name,
            control_n = length(control_samples),
            rpl_n = length(rpl_samples),
            frozen_module_genes = modules$module_size[[module_index]],
            mapped_module_genes = nrow(module_expression),
            module_gene_coverage = nrow(module_expression) /
                modules$module_size[[module_index]],
            discovery_eigengene_r = modules$rpl_eigengene_r[[module_index]],
            expected_direction = if (expected_module_sign < 0) {
                "lower_in_RPL"
            } else {
                "higher_in_RPL"
            },
            score_difference_RPL_minus_Control = metrics$log2FC,
            score_se = metrics$se,
            score_t = metrics$t,
            score_p = metrics$p_value,
            score_ci95_low = metrics$ci95_low,
            score_ci95_high = metrics$ci95_high,
            hedges_g = metrics$hedges_g,
            hedges_g_se = metrics$hedges_g_se,
            hedges_g_ci95_low = metrics$hedges_g_ci95_low,
            hedges_g_ci95_high = metrics$hedges_g_ci95_high,
            direction_consistent = (
                !is.na(metrics$log2FC) &&
                    sign(metrics$log2FC) == expected_module_sign
            ),
            inference_status = metrics$inference_status,
            score_definition = "mean within-sample z-score of frozen module genes",
            evidence_level = "week10_single_comparison_exploratory_score",
            stringsAsFactors = FALSE,
            check.names = FALSE
        )
    }
    module_scores <- do.call(rbind, module_score_rows)
    module_summary <- do.call(rbind, module_summary_rows)
    module_summary$score_fdr <- stats::p.adjust(module_summary$score_p, method = "BH")
    module_summary$score_support <- ifelse(
        module_summary$inference_status != "inferential_welch",
        "descriptive_only_no_inference",
        ifelse(
            module_summary$direction_consistent &
                module_summary$score_p < 0.05,
            "nominal_single_comparison_score_signal",
            "weak_or_no_score_signal"
        )
    )
    module_score_tables[[definition$comparison]] <- module_scores
    module_summary_tables[[definition$comparison]] <- module_summary

    pathway_score_rows <- vector("list", nrow(locked_pathways))
    for (pathway_index in seq_len(nrow(locked_pathways))) {
        leading_edge <- pathway_leading_edge[[pathway_index]]
        external_gene <- match(leading_edge, gene_effects$gene_symbol)
        mapped_leading_edge <- leading_edge[!is.na(external_gene)]
        mapped_gene_effect <- gene_effects$external_log2FC[
            external_gene[!is.na(external_gene)]
        ]
        mapped_gene_effect <- mapped_gene_effect[!is.na(mapped_gene_effect)]
        expected_pathway_sign <- -1
        pathway_score <- if (length(mapped_gene_effect) > 0L) {
            mean(mapped_gene_effect)
        } else {
            NA_real_
        }
        direction_consistent_gene_n <- if (length(mapped_gene_effect) > 0L) {
            sum(sign(mapped_gene_effect) == expected_pathway_sign)
        } else {
            NA_integer_
        }
        pathway_score_rows[[pathway_index]] <- data.frame(
            dataset_accession = definition$accession,
            comparison = definition$comparison,
            comparison_role = definition$comparison_role,
            tissue = definition$tissue,
            collection = locked_pathways$collection[[pathway_index]],
            pathway = locked_pathways$pathway[[pathway_index]],
            frozen_direction = locked_pathways$direction[[pathway_index]],
            frozen_NES = locked_pathways$NES[[pathway_index]],
            leading_edge_total = length(leading_edge),
            mapped_leading_edge_genes = length(mapped_gene_effect),
            leading_edge_coverage = length(mapped_gene_effect) / length(leading_edge),
            direction_consistent_genes = direction_consistent_gene_n,
            direction_consistent_gene_fraction = if (
                length(mapped_gene_effect) > 0L
            ) {
                direction_consistent_gene_n / length(mapped_gene_effect)
            } else {
                NA_real_
            },
            pathway_direction_score = pathway_score,
            pathway_direction_consistent = (
                length(mapped_gene_effect) > 0L &&
                    sign(pathway_score) == expected_pathway_sign
            ),
            inference_status = if (length(mapped_gene_effect) >= 5L) {
                "descriptive_leading_edge_direction"
            } else {
                "insufficient_leading_edge_overlap"
            },
            stringsAsFactors = FALSE,
            check.names = FALSE
        )
    }
    pathway_scores <- do.call(rbind, pathway_score_rows)
    eligible_pathway <- pathway_scores$inference_status ==
        "descriptive_leading_edge_direction"
    n_eligible <- sum(eligible_pathway)
    n_consistent <- sum(pathway_scores$pathway_direction_consistent[eligible_pathway])
    pathway_binomial <- if (
        comparison_inference == "inferential_welch" &&
            n_eligible > 0L
    ) {
        stats::binom.test(n_consistent, n_eligible, p = 0.5)
    } else {
        NULL
    }
    pathway_summary <- data.frame(
        dataset_accession = definition$accession,
        comparison = definition$comparison,
        comparison_role = definition$comparison_role,
        tissue = definition$tissue,
        frozen_pathways = nrow(locked_pathways),
        eligible_pathways = n_eligible,
        direction_consistent_pathways = n_consistent,
        direction_consistency_fraction = if (n_eligible > 0L) {
            n_consistent / n_eligible
        } else {
            NA_real_
        },
        exact_binomial_p_two_sided = if (!is.null(pathway_binomial)) {
            pathway_binomial$p.value
        } else {
            NA_real_
        },
        exact_binomial_p_greater = if (!is.null(pathway_binomial)) {
            stats::binom.test(
                n_consistent,
                n_eligible,
                p = 0.5,
                alternative = "greater"
            )$p.value
        } else {
            NA_real_
        },
        score_definition = paste(
            "mean external log2FC across frozen leading-edge genes;",
            "minimum 5 mapped genes"
        ),
        evidence_level = "week10_single_comparison_descriptive",
        stringsAsFactors = FALSE,
        check.names = FALSE
    )
    pathway_score_tables[[definition$comparison]] <- pathway_scores
    pathway_summary_tables[[definition$comparison]] <- pathway_summary

    expected_control_n <- if (
        definition$comparison == "GSE65099_only_C8"
    ) {
        1L
    } else if (definition$comparison == "GSE65099_exclude_C8") {
        9L
    } else if (definition$accession == "GSE183555") {
        5L
    } else {
        10L
    }
    add_audit(
        paste(definition$comparison, "control_n"),
        expected_control_n,
        length(control_samples),
        if (length(control_samples) == expected_control_n) "pass" else "fail",
        "Control sample count from the approved sample map."
    )
    add_audit(
        paste(definition$comparison, "rpl_n"),
        if (definition$accession == "GSE183555") 5L else 10L,
        length(rpl_samples),
        if (
            length(rpl_samples) ==
                if (definition$accession == "GSE183555") 5L else 10L
        ) {
            "pass"
        } else {
            "fail"
        },
        "RPL sample count from the approved sample map."
    )
    add_audit(
        paste(definition$comparison, "candidate_mapped_any"),
        NA,
        sum(
            candidate_effect$mapping_status %in% c(
                "mapped_unique",
                "mapped_multiple_collapsed"
            )
        ),
        "recorded",
        "Independent annotation or external symbol mapping."
    )
    add_audit(
        paste(definition$comparison, "candidate_missing"),
        NA,
        sum(candidate_effect$mapping_status == "missing_in_external_matrix"),
        "recorded",
        "Missing candidates retained in the gene-effect audit table."
    )
    add_audit(
        paste(definition$comparison, "inference_status"),
        "inferential_welch",
        comparison_inference,
        if (comparison_inference == "inferential_welch") "pass" else "recorded",
        if (comparison_inference == "inferential_welch") {
            "Group comparison supports Welch inference."
        } else {
            "Only one control sample; P values and inferential support suppressed."
        }
    )

    if (definition$comparison == "GSE65099_exclude_C8") {
        assert_true(
            !"C8" %in% comparison_map$source_subject_id,
            "C8 was not excluded from the exclude-C8 sensitivity analysis."
        )
    }
    if (definition$comparison == "GSE65099_only_C8") {
        assert_true(
            sum(comparison_map$source_subject_id == "C8") == 1L &&
                length(rpl_samples) == 10L,
            "The only-C8 sensitivity analysis has an unexpected sample set."
        )
    }
}

message("Assembling gene direction summaries...")
gene_effects_all <- do.call(rbind, gene_effect_tables)
candidate_effects_all <- do.call(rbind, candidate_effect_tables)
module_scores_all <- do.call(rbind, module_score_tables)
module_summary_all <- do.call(rbind, module_summary_tables)
pathway_scores_all <- do.call(rbind, pathway_score_tables)
pathway_summary_all <- do.call(rbind, pathway_summary_tables)

direction_summary_rows <- list()
for (comparison_name in names(candidate_effect_tables)) {
    table_data <- candidate_effect_tables[[comparison_name]]
    candidate_sets <- list(
        all_950 = rep(TRUE, nrow(table_data)),
        strict_core_80 = table_data$discovery_tier == "strict_core"
    )
    for (candidate_set_name in names(candidate_sets)) {
        selected <- candidate_sets[[candidate_set_name]]
        subset_data <- table_data[selected, , drop = FALSE]
        testable <- !is.na(subset_data$external_log2FC) &
            !is.na(subset_data$direction_consistent)
        consistent <- sum(subset_data$direction_consistent[testable])
        n_testable <- sum(testable)
        perform_binomial <- (
            subset_data$inference_status[[1L]] == "inferential_welch" &&
                n_testable > 0L
        )
        binomial_two <- if (perform_binomial) {
            stats::binom.test(consistent, n_testable, p = 0.5)
        } else {
            NULL
        }
        binomial_greater <- if (perform_binomial) {
            stats::binom.test(
                consistent,
                n_testable,
                p = 0.5,
                alternative = "greater"
            )
        } else {
            NULL
        }
        fraction <- if (n_testable > 0L) consistent / n_testable else NA_real_
        up_selected <- subset_data$discovery_direction == "up_in_RPL"
        down_selected <- subset_data$discovery_direction == "down_in_RPL"
        up_testable <- up_selected & testable
        down_testable <- down_selected & testable
        direction_summary_rows[[paste(comparison_name, candidate_set_name)]] <-
            data.frame(
                dataset_accession = subset_data$dataset_accession[[1L]],
                comparison = comparison_name,
                comparison_role = subset_data$comparison_role[[1L]],
                tissue = subset_data$tissue[[1L]],
                candidate_set = candidate_set_name,
                frozen_candidates = nrow(subset_data),
                mapped_testable = n_testable,
                missing_or_unmapped = sum(!testable),
                direction_consistent = consistent,
                direction_discordant = n_testable - consistent,
                direction_consistency_fraction = fraction,
                mean_external_log2FC = if (n_testable > 0L) {
                    mean(subset_data$external_log2FC[testable])
                } else {
                    NA_real_
                },
                median_external_log2FC = if (n_testable > 0L) {
                    stats::median(subset_data$external_log2FC[testable])
                } else {
                    NA_real_
                },
                up_frozen = sum(up_selected),
                up_testable = sum(up_testable),
                up_direction_consistent = sum(
                    subset_data$direction_consistent[up_testable]
                ),
                down_frozen = sum(down_selected),
                down_testable = sum(down_testable),
                down_direction_consistent = sum(
                    subset_data$direction_consistent[down_testable]
                ),
                exact_binomial_p_two_sided = if (!is.null(binomial_two)) {
                    binomial_two$p.value
                } else {
                    NA_real_
                },
                exact_binomial_p_greater = if (!is.null(binomial_greater)) {
                    binomial_greater$p.value
                } else {
                    NA_real_
                },
                support_call = support_call(
                    fraction,
                    if (!is.null(binomial_greater)) {
                        binomial_greater$p.value
                    } else {
                        NA_real_
                    },
                    subset_data$inference_status[[1L]]
                ),
                evidence_level = "week10_single_comparison_not_stable_replication",
                stringsAsFactors = FALSE,
                check.names = FALSE
            )
    }
}
direction_summary <- do.call(rbind, direction_summary_rows)

audit <- do.call(rbind, audit_rows)
assert_true(any(audit$status == "fail") == FALSE, "An internal audit check failed.")

output_paths <- c(
    gene_effects = "results/tables/rpl_replication_gene_effects.csv",
    analysis_gene_effects = paste0(
        "results/tables/",
        "rpl_replication_analysis_gene_effects.csv"
    ),
    direction_summary = "results/tables/rpl_replication_direction_summary.csv",
    module_scores = "results/tables/rpl_replication_module_scores.csv",
    module_summary = "results/tables/rpl_replication_module_summary.csv",
    pathway_scores = "results/tables/rpl_replication_pathway_scores.csv",
    pathway_summary = "results/tables/rpl_replication_pathway_summary.csv",
    audit = "results/tables/rpl_replication_audit.csv"
)

message("Writing Week 10 result tables...")
write_table(candidate_effects_all, output_paths[["gene_effects"]])
write_table(gene_effects_all, output_paths[["analysis_gene_effects"]])
write_table(direction_summary, output_paths[["direction_summary"]])
write_table(module_scores_all, output_paths[["module_scores"]])
write_table(module_summary_all, output_paths[["module_summary"]])
write_table(pathway_scores_all, output_paths[["pathway_scores"]])
write_table(pathway_summary_all, output_paths[["pathway_summary"]])
write_table(audit, output_paths[["audit"]])

manifest_rows <- list()
for (input_name in names(input_paths)) {
    input_path <- input_paths[[input_name]]
    manifest_rows[[length(manifest_rows) + 1L]] <- data.frame(
        entry_type = "input",
        name = input_name,
        value = input_path,
        bytes = as.numeric(file.info(input_path)$size),
        sha256 = hash_sha256(input_path),
        role = "read_only",
        stringsAsFactors = FALSE,
        check.names = FALSE
    )
}
for (output_name in names(output_paths)) {
    output_path <- output_paths[[output_name]]
    manifest_rows[[length(manifest_rows) + 1L]] <- data.frame(
        entry_type = "output",
        name = output_name,
        value = output_path,
        bytes = as.numeric(file.info(output_path)$size),
        sha256 = hash_sha256(output_path),
        role = "week10_technical_result",
        stringsAsFactors = FALSE,
        check.names = FALSE
    )
}
software_entries <- c(
    R = R.version.string,
    digest = as.character(utils::packageVersion("digest")),
    stats = as.character(utils::packageVersion("stats")),
    base = as.character(utils::packageVersion("base"))
)
for (software_name in names(software_entries)) {
    manifest_rows[[length(manifest_rows) + 1L]] <- data.frame(
        entry_type = "software",
        name = software_name,
        value = software_entries[[software_name]],
        bytes = NA_real_,
        sha256 = NA_character_,
        role = "execution_environment",
        stringsAsFactors = FALSE,
        check.names = FALSE
    )
}
parameter_entries <- c(
    lock_id = lock_id,
    week9_signature_id = week9_signature_id,
    analysis_date = analysis_date,
    candidate_endpoint = "external direction versus frozen discovery direction",
    gene_model = "Welch t-test; Hedges g; no cross-dataset pooling",
    module_score = "mean z-score across frozen module genes",
    pathway_score = "mean external log2FC across frozen leading-edge genes",
    pathway_minimum_mapped_genes = "5",
    only_C8_inference = "descriptive only; one control",
    meta_analysis = "not executed",
    leave_one_cohort_out = "not executed",
    gdm_analysis = "not executed"
)
for (parameter_name in names(parameter_entries)) {
    manifest_rows[[length(manifest_rows) + 1L]] <- data.frame(
        entry_type = "parameter",
        name = parameter_name,
        value = parameter_entries[[parameter_name]],
        bytes = NA_real_,
        sha256 = NA_character_,
        role = "predeclared_week10_execution",
        stringsAsFactors = FALSE,
        check.names = FALSE
    )
}
run_manifest <- do.call(rbind, manifest_rows)
write_table(
    run_manifest,
    "results/tables/rpl_replication_run_manifest.csv"
)

assert_true(nrow(gene_effects_all) > 0L, "Gene-effect output is empty.")
assert_true(
    nrow(candidate_effects_all) == 3800L,
    "Expected 950 frozen candidates x 4 comparisons."
)
assert_true(nrow(direction_summary) == 8L, "Expected eight direction-summary rows.")
assert_true(nrow(module_scores_all) > 0L, "Module-score output is empty.")
assert_true(nrow(module_summary_all) == 8L, "Expected eight module-summary rows.")
assert_true(nrow(pathway_scores_all) == 168L, "Expected 42 pathways x 4 comparisons.")
assert_true(nrow(pathway_summary_all) == 4L, "Expected four pathway summaries.")
assert_true(nrow(audit) >= 20L, "Audit table is unexpectedly short.")

cat("Week 10 RPL external replication completed\n")
cat("candidate_effects: ", nrow(candidate_effects_all), "\n", sep = "")
cat("direction_summary: ", nrow(direction_summary), "\n", sep = "")
cat("module_summaries: ", nrow(module_summary_all), "\n", sep = "")
cat("pathway_scores: ", nrow(pathway_scores_all), "\n", sep = "")
cat("audit_rows: ", nrow(audit), "\n", sep = "")
cat("status: completed_pending_human_review\n")
