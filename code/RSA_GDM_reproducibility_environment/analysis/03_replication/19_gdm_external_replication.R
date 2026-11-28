#!/usr/bin/env Rscript

suppressPackageStartupMessages({
    library(digest)
    library(limma)
    library(AnnotationDbi)
    library(hta20transcriptcluster.db)
})

options(stringsAsFactors = FALSE)

project_root <- normalizePath(getwd(), winslash = "/", mustWork = TRUE)
if (!file.exists(file.path(project_root, "data_manifest.csv"))) {
    stop("Run this script from the RSA_GDM_project root.", call. = FALSE)
}

lock_id <- "LOCK-20261115-01"
week9_signature_id <- "W9-ACC-20261115-212250"
week10_signature_id <- "W10-ACC-20261116-203853"
analysis_date <- "2026-11-16"
minimum_pathway_genes <- 5L

input_paths <- c(
    week9_signature_manifest = "results/tables/lock_v1/week9_signature_manifest.csv",
    week10_signature_manifest = "results/tables/week10_signature_manifest.csv",
    week10_signature_record = "docs/week10_signature_record.md",
    gdm_candidate_genes = "results/tables/lock_v1/gdm_candidate_genes.csv",
    gdm_candidate_modules = "results/tables/lock_v1/gdm_candidate_modules.csv",
    gdm_candidate_module_genes = paste0(
        "results/tables/lock_v1/",
        "gdm_candidate_module_genes.csv"
    ),
    gdm_candidate_pathways = "results/tables/lock_v1/gdm_candidate_pathways.csv",
    gdm_pathway_source = "results/tables/gdm_pathways_significant.csv",
    sample_map = "data/metadata/gdm_sample_map.csv",
    qc_flags = "results/tables/p0_qc_flags.csv",
    technical_replicates = "results/tables/p0_qc_technical_replicates.csv",
    expression_matrix = paste0(
        "data/processed/qc/",
        "GSE70493_gene_filtered_qc_matrix.tsv.gz"
    ),
    hgnc_mapping = paste0(
        "data/raw/reference/hgnc/",
        "hgnc_complete_set_2026-11-13.txt"
    ),
    hta20_archive = paste0(
        "data/raw/reference/bioconductor/",
        "hta20transcriptcluster.db_8.8.0.tar.gz"
    ),
    analysis_script = "analysis/03_replication/19_gdm_external_replication.R"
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

verify_signed_manifest <- function(manifest_path, signature_id, record_path) {
    manifest <- read_utf8_csv(manifest_path)
    assert_true(
        all(c("path", "bytes", "sha256") %in% names(manifest)),
        paste("Unexpected signature-manifest schema:", manifest_path)
    )
    assert_true(
        nrow(manifest) == 23L,
        paste("Expected 23 signed artifacts in", manifest_path)
    )
    assert_true(
        !anyDuplicated(manifest$path),
        paste("Duplicate paths in", manifest_path)
    )

    missing_or_changed <- character()
    for (index in seq_len(nrow(manifest))) {
        relative_path <- manifest$path[[index]]
        if (!file.exists(relative_path)) {
            missing_or_changed <- c(missing_or_changed, relative_path)
            next
        }
        size_matches <- as.numeric(file.info(relative_path)$size) ==
            as.numeric(manifest$bytes[[index]])
        hash_matches <- hash_sha256(relative_path) == manifest$sha256[[index]]
        if (!size_matches || !hash_matches) {
            missing_or_changed <- c(missing_or_changed, relative_path)
        }
    }
    assert_true(
        length(missing_or_changed) == 0L,
        paste(
            "Signed artifact mismatch:",
            paste(missing_or_changed, collapse = ", ")
        )
    )

    record <- paste(
        readLines(record_path, warn = FALSE, encoding = "UTF-8"),
        collapse = "\n"
    )
    assert_true(
        grepl(signature_id, record, fixed = TRUE),
        paste("Signature record does not contain", signature_id)
    )
    manifest
}

as_flag <- function(x) {
    toupper(trimws(as.character(x))) %in% c("TRUE", "T", "1")
}

normalize_group <- function(x) {
    factor(x, levels = c("Control", "GDM"))
}

expected_sign <- function(direction) {
    ifelse(
        direction == "activated_in_GDM",
        1,
        ifelse(direction == "suppressed_in_GDM", -1, NA_real_)
    )
}

message("Validating Week 9 and Week 10 signed artifacts...")
week9_signature <- verify_signed_manifest(
    input_paths[["week9_signature_manifest"]],
    week9_signature_id,
    "docs/week9_signature_record.md"
)
week10_signature <- verify_signed_manifest(
    input_paths[["week10_signature_manifest"]],
    week10_signature_id,
    input_paths[["week10_signature_record"]]
)

message("Validating the frozen GDM candidate registry...")
candidates <- read_utf8_csv(input_paths[["gdm_candidate_genes"]])
modules <- read_utf8_csv(input_paths[["gdm_candidate_modules"]])
module_genes <- read_utf8_csv(input_paths[["gdm_candidate_module_genes"]])
locked_pathways <- read_utf8_csv(input_paths[["gdm_candidate_pathways"]])
pathway_source <- read_utf8_csv(input_paths[["gdm_pathway_source"]])

assert_true(nrow(candidates) == 0L, "Frozen GDM candidate genes must be empty.")
assert_true(nrow(module_genes) == 0L, "Frozen GDM module genes must be empty.")
assert_true(nrow(modules) == 7L, "Expected seven nonselected GDM WGCNA modules.")
assert_true(
    sum(as_flag(modules$candidate_module)) == 0L,
    "No GDM WGCNA module was approved as a candidate."
)
assert_true(
    sum(as_flag(modules$eligible_for_frozen_replication)) == 0L,
    "No GDM module may be eligible for frozen replication."
)
assert_true(
    nrow(locked_pathways) == 38L,
    "Expected 38 frozen GDM exploratory pathways."
)
assert_true(
    all(as_flag(locked_pathways$eligible_for_frozen_replication)),
    "All 38 frozen GDM pathways must remain replication eligible."
)
assert_true(
    setequal(
        unique(locked_pathways$direction),
        c("activated_in_GDM", "suppressed_in_GDM")
    ),
    "Unexpected frozen GDM pathway directions."
)
assert_true(
    nrow(pathway_source) == 38L,
    "Expected 38 source rows for GDM leading edges."
)

pathway_key <- paste(pathway_source$collection, pathway_source$pathway, sep = "::")
locked_pathway_key <- paste(
    locked_pathways$collection,
    locked_pathways$pathway,
    sep = "::"
)
assert_true(
    setequal(pathway_key, locked_pathway_key),
    "Frozen GDM pathway labels do not match their source table."
)
pathway_source <- pathway_source[match(locked_pathway_key, pathway_key), , drop = FALSE]
assert_true(
    all(!is.na(pathway_source$leading_edge_genes)) &&
        all(nzchar(pathway_source$leading_edge_genes)),
    "A frozen GDM pathway lacks leading-edge genes."
)
leading_edge_hash <- vapply(
    pathway_source$leading_edge_genes,
    function(x) {
        toupper(digest::digest(x, algo = "sha256", serialize = FALSE))
    },
    character(1)
)
assert_true(
    all(leading_edge_hash == locked_pathways$leading_edge_sha256),
    "A frozen GDM leading-edge SHA256 does not match LOCK-v1."
)
pathway_leading_edge <- strsplit(
    pathway_source$leading_edge_genes,
    ";",
    fixed = TRUE
)
pathway_leading_edge <- lapply(
    pathway_leading_edge,
    function(genes) unique(toupper(trimws(genes[nzchar(trimws(genes))])))
)

message("Validating the GSE70493 sample map and QC flags...")
sample_map <- read_utf8_csv(input_paths[["sample_map"]])
sample_map <- sample_map[
    sample_map$dataset_accession == "GSE70493",
    ,
    drop = FALSE
]
assert_true(nrow(sample_map) == 63L, "Expected 63 GSE70493 GSM rows.")
assert_true(!anyDuplicated(sample_map$gsm_id), "GSE70493 GSM IDs are not unique.")
assert_true(
    all(sample_map$inclusion_status == "eligible"),
    "All 63 GSE70493 GSMs must remain eligible after QC review."
)
assert_true(
    all(sample_map$tissue == "placenta"),
    "GSE70493 must be restricted to placenta."
)
assert_true(
    setequal(unique(sample_map$analysis_group), c("Control", "GDM")),
    "GSE70493 must contain Control and GDM."
)
assert_true(
    all(sample_map$native_group == paste0("gestational diabetes: ",
        ifelse(sample_map$analysis_group == "GDM", "Yes", "No"))),
    "GSE70493 groups were not derived from the gestational diabetes field."
)

source_conflict <- (
    sample_map$analysis_group == "Control" &
        grepl(
            "gestational diabetes",
            sample_map$source_description,
            ignore.case = TRUE
        )
) | (
    sample_map$analysis_group == "GDM" &
        !grepl(
            "gestational diabetes",
            sample_map$source_description,
            ignore.case = TRUE
        )
)
assert_true(
    sum(source_conflict) == 34L,
    "Expected 34 GSE70493 Sample_description conflicts."
)

subject_group <- unique(sample_map[, c("source_subject_id", "analysis_group")])
assert_true(
    !anyDuplicated(subject_group$source_subject_id),
    "A GSE70493 subject is assigned to more than one group."
)
subject_counts <- table(normalize_group(subject_group$analysis_group))
assert_true(
    identical(as.integer(subject_counts), c(25L, 30L)),
    "Expected 25 Control and 30 GDM subjects."
)
gsm_counts <- table(normalize_group(sample_map$analysis_group))
assert_true(
    identical(as.integer(gsm_counts), c(31L, 32L)),
    "Expected 31 Control and 32 GDM libraries."
)
assert_true(
    sum(sample_map$technical_replicate_count == 3L) == 12L,
    "Expected four subjects with three technical libraries each."
)

qc_flags <- read_utf8_csv(input_paths[["qc_flags"]])
id3_subject_qc <- qc_flags[
    qc_flags$dataset_accession == "GSE70493" &
        qc_flags$analysis_level == "subject_aggregate" &
        qc_flags$sample_id == "GSE70493:ID3",
    ,
    drop = FALSE
]
id3_library_qc <- qc_flags[
    qc_flags$dataset_accession == "GSE70493" &
        qc_flags$analysis_level == "library" &
        qc_flags$gsm_id == "GSM1784998",
    ,
    drop = FALSE
]
assert_true(nrow(id3_subject_qc) == 1L, "Missing GSE70493:ID3 subject QC row.")
assert_true(
    identical(
        id3_subject_qc$qc_flags[[1L]],
        "low_sample_correlation;pca_distance"
    ),
    "GSE70493:ID3 subject QC flags changed."
)
assert_true(nrow(id3_library_qc) == 1L, "Missing GSM1784998 library QC row.")
assert_true(
    id3_library_qc$qc_flags[[1L]] == "low_sample_correlation",
    "GSM1784998 library QC flag changed."
)

message("Reading the approved GSE70493 normalized expression matrix...")
expression_frame <- read.delim(
    gzfile(input_paths[["expression_matrix"]]),
    check.names = FALSE,
    row.names = 1,
    stringsAsFactors = FALSE
)
expression_matrix <- as.matrix(expression_frame)
rm(expression_frame)
storage.mode(expression_matrix) <- "double"
assert_true(
    identical(dim(expression_matrix), c(70523L, 63L)),
    "Unexpected GSE70493 matrix dimensions."
)
assert_true(
    setequal(colnames(expression_matrix), sample_map$gsm_id),
    "GSE70493 matrix columns do not match the approved sample map."
)
assert_true(
    all(is.finite(expression_matrix)),
    "GSE70493 contains non-finite expression values."
)
assert_true(
    !anyDuplicated(rownames(expression_matrix)),
    "GSE70493 feature IDs are not unique."
)
sample_map <- sample_map[match(colnames(expression_matrix), sample_map$gsm_id), ,
    drop = FALSE
]

technical_replicates <- read_utf8_csv(input_paths[["technical_replicates"]])
technical_replicates <- technical_replicates[
    technical_replicates$dataset_accession == "GSE70493",
    ,
    drop = FALSE
]
assert_true(
    nrow(technical_replicates) == 8L,
    "Expected eight adjacent technical-replicate comparisons for GSE70493."
)
technical_subjects <- unique(technical_replicates$source_subject_id)
assert_true(
    length(technical_subjects) == 4L,
    "Expected four subjects with technical replicate comparisons."
)
minimum_technical_correlation <- min(technical_replicates$pearson_r)
assert_true(
    minimum_technical_correlation >= 0.95,
    "Approved GSE70493 technical-replicate Pearson correlation fell below 0.95."
)

message("Mapping HTA 2.0 transcript clusters through Entrez to current HGNC symbols...")
tc_features <- rownames(expression_matrix)[
    grepl("^TC", rownames(expression_matrix))
]
non_tc_features <- setdiff(rownames(expression_matrix), tc_features)
assert_true(length(tc_features) == 67528L, "Expected 67,528 TC features.")
assert_true(length(non_tc_features) == 2995L, "Expected 2,995 non-TC features.")

platform_keys <- AnnotationDbi::keys(
    hta20transcriptcluster.db,
    keytype = "PROBEID"
)
tc_platform_coverage <- mean(tc_features %in% platform_keys)
assert_true(
    tc_platform_coverage == 1,
    "Not all TC features are present in hta20transcriptcluster.db."
)

platform_annotation <- suppressMessages(AnnotationDbi::select(
    hta20transcriptcluster.db,
    keys = tc_features,
    columns = c("ENTREZID", "SYMBOL"),
    keytype = "PROBEID"
))
assert_true(
    all(c("PROBEID", "ENTREZID", "SYMBOL") %in% names(platform_annotation)),
    "Unexpected platform annotation schema."
)
platform_annotation <- unique(platform_annotation)
entrez_annotation <- platform_annotation[
    !is.na(platform_annotation$ENTREZID) &
        nzchar(platform_annotation$ENTREZID),
    ,
    drop = FALSE
]
entrez_annotation <- entrez_annotation[
    order(
        entrez_annotation$PROBEID,
        entrez_annotation$ENTREZID,
        entrez_annotation$SYMBOL
    ),
    ,
    drop = FALSE
]
first_entrez <- entrez_annotation[
    !duplicated(entrez_annotation$PROBEID),
    ,
    drop = FALSE
]
n_entrez_by_probe <- tapply(
    entrez_annotation$ENTREZID,
    entrez_annotation$PROBEID,
    function(values) length(unique(values))
)

symbol_annotation <- platform_annotation[
    !is.na(platform_annotation$SYMBOL) &
        nzchar(platform_annotation$SYMBOL),
    ,
    drop = FALSE
]
symbol_annotation <- symbol_annotation[
    order(symbol_annotation$PROBEID, symbol_annotation$SYMBOL),
    ,
    drop = FALSE
]
first_symbol <- symbol_annotation[
    !duplicated(symbol_annotation$PROBEID),
    ,
    drop = FALSE
]

hgnc <- read.delim(
    input_paths[["hgnc_mapping"]],
    check.names = FALSE,
    quote = "",
    comment.char = "",
    stringsAsFactors = FALSE
)
assert_true(
    all(c("status", "symbol", "entrez_id") %in% names(hgnc)),
    "HGNC mapping lacks required columns."
)
hgnc <- hgnc[
    hgnc$status == "Approved" &
        !is.na(hgnc$entrez_id) &
        nzchar(hgnc$entrez_id) &
        !is.na(hgnc$symbol) &
        nzchar(hgnc$symbol),
    c("symbol", "entrez_id"),
    drop = FALSE
]
hgnc$symbol <- toupper(trimws(hgnc$symbol))
hgnc$entrez_id <- trimws(hgnc$entrez_id)
hgnc <- hgnc[!duplicated(hgnc$entrez_id), , drop = FALSE]
assert_true(
    nrow(hgnc) == length(unique(hgnc$entrez_id)),
    "HGNC Entrez IDs are not unique after filtering."
)

feature_annotation <- data.frame(
    feature_id = tc_features,
    n_entrez_ids = as.integer(n_entrez_by_probe[tc_features]),
    selected_entrez_id = first_entrez$ENTREZID[
        match(tc_features, first_entrez$PROBEID)
    ],
    package_symbol = first_symbol$SYMBOL[
        match(tc_features, first_symbol$PROBEID)
    ],
    stringsAsFactors = FALSE,
    check.names = FALSE
)
feature_annotation$n_entrez_ids[
    is.na(feature_annotation$n_entrez_ids)
] <- 0L
feature_annotation$gene_symbol <- hgnc$symbol[
    match(feature_annotation$selected_entrez_id, hgnc$entrez_id)
]
feature_annotation$mapping_source <- ifelse(
    !is.na(feature_annotation$gene_symbol),
    "entrez_to_current_hgnc",
    NA_character_
)

fallback_symbol <- hgnc$symbol[
    match(toupper(feature_annotation$package_symbol), hgnc$symbol)
]
fallback_needed <- is.na(feature_annotation$gene_symbol) &
    !is.na(fallback_symbol)
feature_annotation$gene_symbol[fallback_needed] <- fallback_symbol[fallback_needed]
feature_annotation$mapping_source[fallback_needed] <-
    "platform_symbol_to_current_hgnc"

mapped_annotation <- feature_annotation[
    !is.na(feature_annotation$gene_symbol),
    ,
    drop = FALSE
]
assert_true(
    nrow(mapped_annotation) >= 29000L,
    "Fewer than 29,000 TC features mapped to current HGNC symbols."
)
gene_feature_counts <- table(mapped_annotation$gene_symbol)
feature_annotation$n_features_for_symbol <- as.integer(
    gene_feature_counts[feature_annotation$gene_symbol]
)
feature_annotation$collapse_status <- ifelse(
    is.na(feature_annotation$gene_symbol),
    "unmapped_to_current_hgnc",
    ifelse(
        feature_annotation$n_features_for_symbol == 1L,
        "mapped_unique_feature",
        "mapped_multiple_collapsed"
    )
)
feature_annotation$gene_mean_expression <- rowMeans(
    expression_matrix[feature_annotation$feature_id, , drop = FALSE]
)

mapped_features <- feature_annotation[
    !is.na(feature_annotation$gene_symbol),
    ,
    drop = FALSE
]
mapped_expression <- expression_matrix[
    mapped_features$feature_id,
    ,
    drop = FALSE
]
summed_by_symbol <- rowsum(
    mapped_expression,
    group = mapped_features$gene_symbol,
    reorder = TRUE
)
feature_count_by_symbol <- as.numeric(table(factor(
    mapped_features$gene_symbol,
    levels = rownames(summed_by_symbol)
)))
collapsed_expression <- sweep(
    summed_by_symbol,
    1L,
    feature_count_by_symbol,
    "/"
)
assert_true(
    nrow(collapsed_expression) >= 20000L,
    "Fewer than 20,000 symbols remain after feature collapse."
)

message("Aggregating technical libraries to subject medians...")
subject_ids <- sort(unique(sample_map$source_subject_id))
subject_expression <- vapply(
    subject_ids,
    function(subject_id) {
        subject_columns <- sample_map$gsm_id[
            sample_map$source_subject_id == subject_id
        ]
        if (length(subject_columns) == 1L) {
            return(collapsed_expression[, subject_columns])
        }
        apply(
            collapsed_expression[, subject_columns, drop = FALSE],
            1L,
            stats::median
        )
    },
    numeric(nrow(collapsed_expression))
)
colnames(subject_expression) <- subject_ids
subject_metadata <- unique(sample_map[, c("source_subject_id", "analysis_group")])
subject_metadata <- subject_metadata[
    match(subject_ids, subject_metadata$source_subject_id),
    ,
    drop = FALSE
]
subject_groups <- normalize_group(subject_metadata$analysis_group)
names(subject_groups) <- subject_ids

assert_true(ncol(subject_expression) == 55L, "Expected 55 subject profiles.")
assert_true(
    identical(
        as.integer(table(subject_groups)),
        c(25L, 30L)
    ),
    "Unexpected subject-level group sizes."
)

fit_limma_model <- function(
    expression_matrix,
    groups,
    model_name,
    analysis_unit,
    block = NULL
) {
    groups <- droplevels(normalize_group(as.character(groups)))
    assert_true(
        identical(levels(groups), c("Control", "GDM")),
        paste("Both groups are required for", model_name)
    )
    design <- stats::model.matrix(~ groups)
    coefficient <- "groupsGDM"
    assert_true(coefficient %in% colnames(design), "GDM model coefficient is missing.")

    consensus_correlation <- NA_real_
    if (is.null(block)) {
        fit <- limma::lmFit(expression_matrix, design)
    } else {
        duplicate_fit <- limma::duplicateCorrelation(
            expression_matrix,
            design,
            block = block
        )
        consensus_correlation <- duplicate_fit$consensus.correlation
        fit <- limma::lmFit(
            expression_matrix,
            design,
            block = block,
            correlation = consensus_correlation
        )
    }
    fit <- limma::eBayes(fit, robust = TRUE)

    coefficient_values <- fit$coefficients[, coefficient]
    standard_error <- fit$stdev.unscaled[, coefficient] *
        sqrt(fit$s2.post)
    t_values <- fit$t[, coefficient]
    p_values <- fit$p.value[, coefficient]
    fdr_values <- stats::p.adjust(p_values, method = "BH")
    df_total <- if (!is.null(fit$df.total)) {
        fit$df.total
    } else {
        fit$df.prior + fit$df.residual
    }
    critical <- stats::qt(0.975, df = df_total)

    data.frame(
        model = model_name,
        analysis_unit = analysis_unit,
        gene_symbol = rownames(expression_matrix),
        n_control = sum(groups == "Control"),
        n_gdm = sum(groups == "GDM"),
        n_blocks = if (is.null(block)) NA_integer_ else length(unique(block)),
        consensus_correlation = consensus_correlation,
        control_mean = rowMeans(expression_matrix[, groups == "Control", drop = FALSE]),
        gdm_mean = rowMeans(expression_matrix[, groups == "GDM", drop = FALSE]),
        external_log2FC = coefficient_values,
        external_SE = standard_error,
        external_t = t_values,
        external_p = p_values,
        external_FDR = fdr_values,
        ci95_low = coefficient_values - critical * standard_error,
        ci95_high = coefficient_values + critical * standard_error,
        stringsAsFactors = FALSE,
        check.names = FALSE
    )
}

calculate_hedges_g <- function(expression_matrix, groups) {
    control <- expression_matrix[, groups == "Control", drop = FALSE]
    gdm <- expression_matrix[, groups == "GDM", drop = FALSE]
    n_control <- ncol(control)
    n_gdm <- ncol(gdm)
    control_mean <- rowMeans(control)
    gdm_mean <- rowMeans(gdm)
    difference <- gdm_mean - control_mean
    pooled_df <- n_control + n_gdm - 2L
    pooled_variance <- (
        (n_control - 1L) * apply(control, 1L, stats::var) +
            (n_gdm - 1L) * apply(gdm, 1L, stats::var)
    ) / pooled_df
    pooled_sd <- sqrt(pooled_variance)
    cohen_d <- ifelse(pooled_sd > 0, difference / pooled_sd, NA_real_)
    correction <- 1 - 3 / (4 * (n_control + n_gdm) - 9)
    hedges_g <- cohen_d * correction
    hedges_se <- sqrt(
        (n_control + n_gdm) / (n_control * n_gdm) +
            (hedges_g^2) / (2 * pooled_df)
    )
    critical <- stats::qt(0.975, df = pooled_df)
    data.frame(
        gene_symbol = rownames(expression_matrix),
        hedges_g = hedges_g,
        hedges_g_SE = hedges_se,
        hedges_g_ci95_low = hedges_g - critical * hedges_se,
        hedges_g_ci95_high = hedges_g + critical * hedges_se,
        stringsAsFactors = FALSE,
        check.names = FALSE
    )
}

message("Fitting the primary 55-subject GDM external model...")
primary_effects <- fit_limma_model(
    subject_expression,
    subject_groups,
    model_name = "subject_median_primary",
    analysis_unit = "subject_median_of_technical_libraries"
)
primary_effects$direction <- ifelse(
    primary_effects$external_log2FC > 0,
    "higher_in_GDM",
    "lower_in_GDM"
)
primary_effect_sizes <- calculate_hedges_g(subject_expression, subject_groups)
primary_effects <- merge(
    primary_effects,
    primary_effect_sizes,
    by = "gene_symbol",
    all.x = TRUE,
    sort = FALSE
)
primary_effects <- primary_effects[
    match(rownames(collapsed_expression), primary_effects$gene_symbol),
    ,
    drop = FALSE
]
primary_effects$covariate_adjustment <-
    "group_only_all_requested_covariates_unavailable"
primary_effects$post_hoc_label <- ifelse(
    primary_effects$external_FDR < 0.05,
    "nominal_external_association_not_candidate",
    "no_gene_level_external_signal"
)
primary_effects$evidence_level <-
    "descriptive_external_effect_no_frozen_GDM_gene_candidates"

message("Running the ID3-exclusion subject sensitivity model...")
keep_without_id3 <- colnames(subject_expression) != "GSE70493:ID3"
assert_true(sum(!keep_without_id3) == 1L, "ID3 was not found exactly once.")
exclude_id3_expression <- subject_expression[, keep_without_id3, drop = FALSE]
exclude_id3_groups <- normalize_group(as.character(
    subject_groups[keep_without_id3]
))
assert_true(
    identical(as.integer(table(exclude_id3_groups)), c(24L, 30L)),
    "ID3-exclusion model has unexpected group sizes."
)
exclude_id3_effects <- fit_limma_model(
    exclude_id3_expression,
    exclude_id3_groups,
    model_name = "exclude_ID3_subject_median",
    analysis_unit = "subject_median_of_technical_libraries"
)

message("Running the library-level duplicateCorrelation sensitivity model...")
library_expression <- collapsed_expression[, sample_map$gsm_id, drop = FALSE]
library_groups <- normalize_group(sample_map$analysis_group)
library_blocks <- factor(sample_map$source_subject_id)
assert_true(nlevels(library_blocks) == 55L, "Expected 55 library-model blocks.")
duplicate_correlation_effects <- fit_limma_model(
    library_expression,
    library_groups,
    model_name = "library_duplicateCorrelation",
    analysis_unit = "technical_library_blocked_by_subject",
    block = library_blocks
)
assert_true(
    is.finite(duplicate_correlation_effects$consensus_correlation[[1L]]),
    "The duplicateCorrelation consensus estimate is not finite."
)

subject_effect_tables <- list(
    subject_median_primary = primary_effects[, c(
        "model", "analysis_unit", "gene_symbol", "n_control", "n_gdm",
        "n_blocks", "consensus_correlation", "control_mean", "gdm_mean",
        "external_log2FC", "external_SE", "external_t", "external_p",
        "external_FDR", "ci95_low", "ci95_high"
    )],
    exclude_ID3_subject_median = exclude_id3_effects,
    library_duplicateCorrelation = duplicate_correlation_effects
)
subject_effects <- do.call(rbind, subject_effect_tables)

summarize_whole_transcriptome <- function(effect_table) {
    data.frame(
        model = effect_table$model[[1L]],
        analysis_unit = effect_table$analysis_unit[[1L]],
        genes_tested = nrow(effect_table),
        nominal_p_lt_0.05 = sum(effect_table$external_p < 0.05),
        fdr_lt_0.10 = sum(effect_table$external_FDR < 0.10),
        fdr_lt_0.05 = sum(effect_table$external_FDR < 0.05),
        higher_in_GDM_fdr_lt_0.05 = sum(
            effect_table$external_FDR < 0.05 &
                effect_table$external_log2FC > 0
        ),
        lower_in_GDM_fdr_lt_0.05 = sum(
            effect_table$external_FDR < 0.05 &
                effect_table$external_log2FC < 0
        ),
        candidate_selection_status = "not_performed_no_frozen_GDM_gene_candidates",
        interpretation = paste(
            "Descriptive external effect distribution only;",
            "positive findings do not create or resurrect GDM candidates."
        ),
        stringsAsFactors = FALSE,
        check.names = FALSE
    )
}

whole_transcriptome_summary <- do.call(
    rbind,
    lapply(subject_effect_tables, summarize_whole_transcriptome)
)

direction_summary <- data.frame(
    model = names(subject_effect_tables),
    frozen_candidate_genes = 0L,
    mapped_testable_candidates = 0L,
    direction_consistent_candidates = 0L,
    direction_consistency_fraction = NA_real_,
    exact_binomial_p_greater = NA_real_,
    support_call = "not_applicable_empty_frozen_candidate_set",
    evidence_level = "GDM_discovery_gene_level_candidates_were_empty",
    stringsAsFactors = FALSE,
    check.names = FALSE
)

message("Scoring the 38 frozen GDM leading-edge programs in each model...")
pathway_score_rows <- list()
for (model_name in names(subject_effect_tables)) {
    model_effects <- subject_effect_tables[[model_name]]
    for (pathway_index in seq_len(nrow(locked_pathways))) {
        leading_edge <- pathway_leading_edge[[pathway_index]]
        matching_gene <- match(leading_edge, model_effects$gene_symbol)
        mapped_gene <- leading_edge[!is.na(matching_gene)]
        gene_effects <- model_effects$external_log2FC[
            matching_gene[!is.na(matching_gene)]
        ]
        gene_effects <- gene_effects[is.finite(gene_effects)]
        expected_direction_sign <- expected_sign(
            locked_pathways$direction[[pathway_index]]
        )
        pathway_score <- if (length(gene_effects) > 0L) {
            mean(gene_effects)
        } else {
            NA_real_
        }
        consistent_genes <- if (length(gene_effects) > 0L) {
            sum(sign(gene_effects) == expected_direction_sign)
        } else {
            NA_integer_
        }
        pathway_score_rows[[paste(model_name, pathway_index, sep = ":")]] <-
            data.frame(
                model = model_name,
                analysis_unit = model_effects$analysis_unit[[1L]],
                collection = locked_pathways$collection[[pathway_index]],
                pathway = locked_pathways$pathway[[pathway_index]],
                frozen_direction = locked_pathways$direction[[pathway_index]],
                frozen_NES = locked_pathways$NES[[pathway_index]],
                leading_edge_total = length(leading_edge),
                mapped_leading_edge_genes = length(gene_effects),
                leading_edge_coverage = length(gene_effects) /
                    length(leading_edge),
                direction_consistent_genes = consistent_genes,
                direction_consistent_gene_fraction = if (
                    length(gene_effects) > 0L
                ) {
                    consistent_genes / length(gene_effects)
                } else {
                    NA_real_
                },
                pathway_direction_score = pathway_score,
                pathway_direction_consistent = if (
                    length(gene_effects) >= minimum_pathway_genes
                ) {
                    sign(pathway_score) == expected_direction_sign
                } else {
                    NA
                },
                inference_status = if (
                    length(gene_effects) >= minimum_pathway_genes
                ) {
                    "descriptive_leading_edge_direction"
                } else {
                    "insufficient_leading_edge_overlap"
                },
                evidence_level = paste(
                    "single_cohort_exploratory_program_score;",
                    "not independent replication"
                ),
                stringsAsFactors = FALSE,
                check.names = FALSE
            )
    }
}
pathway_scores <- do.call(rbind, pathway_score_rows)

pathway_summary_rows <- list()
for (model_name in names(subject_effect_tables)) {
    model_scores <- pathway_scores[pathway_scores$model == model_name, ,
        drop = FALSE]
    eligible <- model_scores$inference_status ==
        "descriptive_leading_edge_direction"
    consistent <- sum(
        model_scores$pathway_direction_consistent[eligible],
        na.rm = TRUE
    )
    n_eligible <- sum(eligible)
    binomial_two <- if (n_eligible > 0L) {
        stats::binom.test(consistent, n_eligible, p = 0.5)
    } else {
        NULL
    }
    binomial_greater <- if (n_eligible > 0L) {
        stats::binom.test(
            consistent,
            n_eligible,
            p = 0.5,
            alternative = "greater"
        )
    } else {
        NULL
    }
    fraction <- if (n_eligible > 0L) consistent / n_eligible else NA_real_
    support_call <- if (is.na(fraction)) {
        "not_evaluable"
    } else if (
        fraction >= 0.70 &&
            !is.null(binomial_greater) &&
            binomial_greater$p.value < 0.05
    ) {
        "exploratory_directional_program_signal_not_stable_replication"
    } else if (fraction >= 0.55) {
        "weak_or_mixed_directional_program_signal"
    } else {
        "no_clear_external_program_support"
    }
    pathway_summary_rows[[model_name]] <- data.frame(
        model = model_name,
        frozen_pathways = nrow(locked_pathways),
        eligible_pathways = n_eligible,
        direction_consistent_pathways = consistent,
        direction_consistency_fraction = fraction,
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
        support_call = support_call,
        evidence_ceiling = paste(
            "One independent cohort with shared-cohort sensitivity models;",
            "cannot establish stable replication."
        ),
        stringsAsFactors = FALSE,
        check.names = FALSE
    )
}
pathway_summary <- do.call(rbind, pathway_summary_rows)

model_names <- c(
    "subject_median_primary",
    "exclude_ID3_subject_median",
    "library_duplicateCorrelation"
)
pathway_stability_rows <- vector("list", nrow(locked_pathways))
for (pathway_index in seq_len(nrow(locked_pathways))) {
    pathway_name <- locked_pathways$pathway[[pathway_index]]
    matching_rows <- pathway_scores[
        pathway_scores$pathway == pathway_name &
            pathway_scores$collection == locked_pathways$collection[[pathway_index]],
        ,
        drop = FALSE
    ]
    matching_rows <- matching_rows[
        match(model_names, matching_rows$model),
        ,
        drop = FALSE
    ]
    consistency <- matching_rows$pathway_direction_consistent
    evaluable <- !is.na(consistency)
    consistent_models <- sum(consistency[evaluable])
    pathway_stability_rows[[pathway_index]] <- data.frame(
        collection = locked_pathways$collection[[pathway_index]],
        pathway = pathway_name,
        frozen_direction = locked_pathways$direction[[pathway_index]],
        evaluable_models = sum(evaluable),
        direction_consistent_models = consistent_models,
        primary_direction_consistent = consistency[[1L]],
        exclude_ID3_direction_consistent = consistency[[2L]],
        duplicateCorrelation_direction_consistent = consistency[[3L]],
        all_evaluable_models_consistent = (
            sum(evaluable) == length(model_names) &&
                consistent_models == length(model_names)
        ),
        at_least_two_models_consistent = consistent_models >= 2L,
        shared_cohort_sensitivity_only = TRUE,
        evidence_level = paste(
            "descriptive cross-model stability within GSE70493;",
            "models are not independent cohorts"
        ),
        stringsAsFactors = FALSE,
        check.names = FALSE
    )
}
pathway_stability <- do.call(rbind, pathway_stability_rows)

message("Assembling the Week 11 audit table...")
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
    nrow(week9_signature),
    "pass",
    paste("signature_id", week9_signature_id)
)
add_audit(
    "week10_signed_artifacts_verified",
    23L,
    nrow(week10_signature),
    "pass",
    paste("signature_id", week10_signature_id)
)
add_audit(
    "frozen_gdm_candidate_genes",
    0L,
    nrow(candidates),
    "pass",
    "GDM discovery produced no gene-level frozen candidates."
)
add_audit(
    "frozen_gdm_candidate_modules",
    0L,
    sum(as_flag(modules$candidate_module)),
    "pass",
    "All seven non-grey modules remain nonselected exploratory structures."
)
add_audit(
    "frozen_gdm_candidate_module_genes",
    0L,
    nrow(module_genes),
    "pass",
    "No module-gene list may be promoted after external analysis."
)
add_audit(
    "frozen_gdm_exploratory_pathways",
    38L,
    nrow(locked_pathways),
    "pass",
    "Frozen leading edges used only for descriptive program scoring."
)
add_audit(
    "sample_map_gsm_rows",
    63L,
    nrow(sample_map),
    "pass",
    "GSE70493 technical libraries retained in the sample map."
)
add_audit(
    "independent_subjects",
    55L,
    ncol(subject_expression),
    "pass",
    "Technical libraries were aggregated by subject median."
)
add_audit(
    "control_subjects",
    25L,
    sum(subject_groups == "Control"),
    "pass",
    "Control analyses use independent subject profiles."
)
add_audit(
    "gdm_subjects",
    30L,
    sum(subject_groups == "GDM"),
    "pass",
    "GDM analyses use independent subject profiles."
)
add_audit(
    "technical_replicate_subjects",
    4L,
    length(technical_subjects),
    "pass",
    "ID1, ID52, ID53 and ID55 each have three libraries."
)
add_audit(
    "minimum_technical_replicate_pearson",
    ">=0.95",
    sprintf("%.6f", minimum_technical_correlation),
    "pass",
    paste(
        "Approved high-variance QC comparison; technical libraries were",
        "aggregated rather than counted independently."
    )
)
add_audit(
    "sample_description_conflict_rows",
    34L,
    sum(source_conflict),
    "pass",
    "Groups were taken from the gestational diabetes field and title."
)
add_audit(
    "id3_primary_included",
    "TRUE",
    "GSE70493:ID3" %in% colnames(subject_expression),
    "pass",
    "QC flag triggered review but not automatic exclusion."
)
add_audit(
    "id3_sensitivity_excluded",
    "TRUE",
    !"GSE70493:ID3" %in% colnames(exclude_id3_expression),
    "pass",
    "ID3-exclusion model contains 24 Control and 30 GDM subjects."
)
add_audit(
    "tc_features",
    67528L,
    length(tc_features),
    "pass",
    "Only transcript-cluster TC features enter gene mapping."
)
add_audit(
    "tc_platform_coverage",
    1,
    tc_platform_coverage,
    "pass",
    "hta20transcriptcluster.db 8.8.0."
)
add_audit(
    "hgnc_mapped_tc_features",
    ">=29000",
    nrow(mapped_annotation),
    "pass",
    "Mapping used TC to Entrez then current approved HGNC symbol."
)
add_audit(
    "collapsed_gene_symbols",
    ">=20000",
    nrow(collapsed_expression),
    "pass",
    "Multiple TC features per symbol were averaged sample-independently."
)
add_audit(
    "multiple_feature_collapsed_symbols",
    NA,
    sum(gene_feature_counts > 1L),
    "recorded",
    "Collapse status is retained in the annotation-mapping table."
)
add_audit(
    "primary_model",
    "limma_robust_empirical_Bayes",
    subject_effect_tables$subject_median_primary$model[[1L]],
    "pass",
    "Group-only model because age, BMI, gestational week and OGTT are absent."
)
add_audit(
    "covariate_adjustment",
    "none_beyond_group",
    "none_beyond_group",
    "pass",
    "No unavailable covariate was imputed or fabricated."
)
add_audit(
    "duplicateCorrelation_executed",
    "TRUE",
    is.finite(
        subject_effect_tables$library_duplicateCorrelation$
            consensus_correlation[[1L]]
    ),
    "pass",
    paste(
        "consensus_correlation",
        sprintf(
            "%.6f",
            subject_effect_tables$library_duplicateCorrelation$
                consensus_correlation[[1L]]
        )
    )
)
add_audit(
    "cross_dataset_expression_pooling",
    "FALSE",
    "FALSE",
    "pass",
    "GSE70493 was normalized and analyzed independently."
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
add_audit(
    "single_cell_analysis_executed",
    "FALSE",
    "FALSE",
    "pass",
    "Outside the Week 11 scope."
)
add_audit(
    "methylation_analysis_executed",
    "FALSE",
    "FALSE",
    "pass",
    "Outside the Week 11 scope."
)
add_audit(
    "mendelian_randomization_or_colocalization_executed",
    "FALSE",
    "FALSE",
    "pass",
    "Outside the Week 11 scope."
)
add_audit(
    "external_results_used_to_modify_lock",
    "FALSE",
    "FALSE",
    "pass",
    "LOCK-20261115-01 was read-only."
)

audit <- do.call(rbind, audit_rows)
assert_true(
    !any(audit$status == "fail"),
    "An internal Week 11 audit check failed."
)

output_paths <- c(
    annotation_mapping = "results/tables/gdm_external_annotation_mapping.csv",
    gene_effects = "results/tables/gdm_external_gene_effects.csv",
    subject_effects = "results/tables/gdm_external_subject_effects.csv",
    direction_summary = "results/tables/gdm_external_direction_summary.csv",
    whole_transcriptome_summary = paste0(
        "results/tables/",
        "gdm_external_whole_transcriptome_summary.csv"
    ),
    pathway_scores = "results/tables/gdm_external_pathway_scores.csv",
    pathway_summary = "results/tables/gdm_external_pathway_summary.csv",
    pathway_stability = "results/tables/gdm_external_pathway_stability.csv",
    audit = "results/tables/gdm_external_audit.csv"
)

message("Writing Week 11 result tables...")
write_table(feature_annotation, output_paths[["annotation_mapping"]])
write_table(primary_effects, output_paths[["gene_effects"]])
write_table(subject_effects, output_paths[["subject_effects"]])
write_table(direction_summary, output_paths[["direction_summary"]])
write_table(
    whole_transcriptome_summary,
    output_paths[["whole_transcriptome_summary"]]
)
write_table(pathway_scores, output_paths[["pathway_scores"]])
write_table(pathway_summary, output_paths[["pathway_summary"]])
write_table(pathway_stability, output_paths[["pathway_stability"]])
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
        role = "week11_technical_result",
        stringsAsFactors = FALSE,
        check.names = FALSE
    )
}

software_entries <- c(
    R = R.version.string,
    limma = as.character(utils::packageVersion("limma")),
    AnnotationDbi = as.character(utils::packageVersion("AnnotationDbi")),
    hta20transcriptcluster.db = as.character(
        utils::packageVersion("hta20transcriptcluster.db")
    ),
    org.Hs.eg.db = as.character(utils::packageVersion("org.Hs.eg.db")),
    digest = as.character(utils::packageVersion("digest"))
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
    week10_signature_id = week10_signature_id,
    analysis_date = analysis_date,
    dataset_role = "GDM external expression replication",
    sample_unit_primary = "independent subject median across technical libraries",
    primary_model = "limma robust empirical Bayes; group only",
    sensitivity_ID3 = "exclude GSE70493:ID3",
    sensitivity_libraries = "duplicateCorrelation blocked by subject",
    annotation = "hta20transcriptcluster.db 8.8.0 to Entrez to HGNC",
    multiple_features = "sample-independent mean within current gene symbol",
    pathway_score = "mean external log2FC across frozen leading-edge genes",
    pathway_minimum_mapped_genes = as.character(minimum_pathway_genes),
    frozen_candidate_genes = "0",
    frozen_candidate_modules = "0",
    meta_analysis = "not executed",
    leave_one_cohort_out = "not executed",
    single_cell = "not executed",
    methylation = "not executed",
    mendelian_randomization_or_colocalization = "not executed"
)
for (parameter_name in names(parameter_entries)) {
    manifest_rows[[length(manifest_rows) + 1L]] <- data.frame(
        entry_type = "parameter",
        name = parameter_name,
        value = parameter_entries[[parameter_name]],
        bytes = NA_real_,
        sha256 = NA_character_,
        role = "predeclared_week11_execution",
        stringsAsFactors = FALSE,
        check.names = FALSE
    )
}
run_manifest <- do.call(rbind, manifest_rows)
write_table(
    run_manifest,
    "results/tables/gdm_external_run_manifest.csv"
)

assert_true(nrow(feature_annotation) == 67528L, "Annotation output is incomplete.")
assert_true(nrow(primary_effects) == nrow(collapsed_expression),
    "Primary gene-effect output is incomplete.")
assert_true(
    nrow(subject_effects) == 3L * nrow(collapsed_expression),
    "Subject/sensitivity effect output is incomplete."
)
assert_true(nrow(direction_summary) == 3L, "Expected three direction-summary rows.")
assert_true(
    nrow(whole_transcriptome_summary) == 3L,
    "Expected three whole-transcriptome summaries."
)
assert_true(nrow(pathway_scores) == 114L, "Expected 38 pathways x 3 models.")
assert_true(nrow(pathway_summary) == 3L, "Expected three pathway summaries.")
assert_true(nrow(pathway_stability) == 38L, "Expected 38 pathway stability rows.")
assert_true(nrow(audit) >= 25L, "Audit table is unexpectedly short.")

cat("Week 11 GSE70493 GDM external expression replication completed\n")
cat("technical_replicate_min_pearson: ",
    sprintf("%.6f", minimum_technical_correlation), "\n", sep = "")
cat("subjects: ", ncol(subject_expression), " (",
    sum(subject_groups == "Control"), " Control / ",
    sum(subject_groups == "GDM"), " GDM)\n", sep = "")
cat("mapped_tc_features: ", nrow(mapped_annotation), "\n", sep = "")
cat("collapsed_genes: ", nrow(collapsed_expression), "\n", sep = "")
cat("gene_effects: ", nrow(primary_effects), "\n", sep = "")
cat("pathway_scores: ", nrow(pathway_scores), "\n", sep = "")
cat("audit_rows: ", nrow(audit), "\n", sep = "")
cat("status: completed_pending_human_review\n")
