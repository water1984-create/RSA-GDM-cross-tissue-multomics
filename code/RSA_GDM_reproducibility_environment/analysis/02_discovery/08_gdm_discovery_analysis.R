#!/usr/bin/env Rscript

suppressPackageStartupMessages({
    library(limma)
    library(fgsea)
    library(WGCNA)
    library(ggplot2)
    library(ggrepel)
    library(matrixStats)
})

options(stringsAsFactors = FALSE)

project_root <- normalizePath(getwd(), mustWork = TRUE)
if (!file.exists(file.path(project_root, "data_manifest.csv"))) {
    stop("Run this script from the RSA_GDM_project root directory.")
}

seed <- 20261115L
set.seed(seed)

input_matrix <- file.path(
    "data", "processed", "qc", "GSE203346_gene_filtered_qc_matrix.tsv.gz"
)
raw_matrix <- file.path(
    "data", "raw", "GSE203346", "GSE203346_Normalized_log2TPM_matrix.txt.gz"
)
sample_map_file <- file.path("data", "metadata", "gdm_sample_map.csv")
qc_flags_file <- file.path("results", "tables", "p0_qc_flags.csv")
msigdb_dir <- file.path(
    "data", "raw", "reference", "msigdb", "2023.2.Hs"
)
gmt_files <- c(
    Hallmark = file.path(msigdb_dir, "h.all.v2023.2.Hs.symbols.gmt"),
    KEGG_legacy = file.path(
        msigdb_dir, "c2.cp.kegg_legacy.v2023.2.Hs.symbols.gmt"
    ),
    GO_BP = file.path(msigdb_dir, "c5.go.bp.v2023.2.Hs.symbols.gmt")
)

results_dir <- file.path("results", "tables")
figures_dir <- "figures"
processed_dir <- file.path("data", "processed", "discovery")
for (directory in c(results_dir, figures_dir, processed_dir)) {
    if (!dir.exists(directory)) {
        dir.create(directory, recursive = TRUE)
    }
}

required_inputs <- c(
    input_matrix, raw_matrix, sample_map_file, qc_flags_file, unname(gmt_files)
)
missing_inputs <- required_inputs[!file.exists(required_inputs)]
if (length(missing_inputs) > 0L) {
    stop("Missing required inputs: ", paste(missing_inputs, collapse = ", "))
}

assert_true <- function(condition, message) {
    if (!isTRUE(condition)) {
        stop(message, call. = FALSE)
    }
}

write_table <- function(data, path, row.names = FALSE) {
    write.csv(
        data,
        file = path,
        row.names = row.names,
        na = "",
        fileEncoding = "UTF-8"
    )
}

read_gmt <- function(path) {
    lines <- readLines(path, warn = FALSE)
    lines <- lines[nzchar(lines)]
    gene_sets <- lapply(lines, function(line) {
        fields <- strsplit(line, "\t", fixed = TRUE)[[1]]
        unique(fields[-1][nzchar(fields[-1])])
    })
    names(gene_sets) <- vapply(
        strsplit(lines, "\t", fixed = TRUE),
        function(fields) fields[[1]],
        character(1)
    )
    gene_sets
}

hash_sha256 <- function(path) {
    digest::digest(file = path, algo = "sha256")
}

package_version_or_na <- function(package) {
    if (requireNamespace(package, quietly = TRUE)) {
        as.character(packageVersion(package))
    } else {
        NA_character_
    }
}

fit_limma_model <- function(expression_matrix, metadata, formula, model_name) {
    design <- model.matrix(formula, data = metadata)
    coefficient <- grep("^groupGDM$", colnames(design), value = TRUE)
    assert_true(
        length(coefficient) == 1L,
        paste(model_name, "does not contain exactly one groupGDM coefficient.")
    )
    assert_true(
        qr(design)$rank == ncol(design),
        paste(model_name, "design matrix is rank deficient.")
    )
    fit <- lmFit(expression_matrix, design)
    fit <- eBayes(fit, trend = TRUE, robust = TRUE)
    table <- topTable(
        fit,
        coef = coefficient,
        number = Inf,
        sort.by = "none",
        adjust.method = "BH",
        confint = FALSE
    )
    posterior_se <- fit$stdev.unscaled[, coefficient] * sqrt(fit$s2.post)
    df_total <- fit$df.prior + fit$df.residual
    if (length(df_total) == 1L) {
        df_total <- rep(df_total, nrow(expression_matrix))
    }
    ci_half_width <- qt(0.975, df = df_total) * posterior_se
    de <- data.frame(
        gene_symbol = rownames(table),
        base_mean = table$AveExpr,
        log2FC = table$logFC,
        SE = posterior_se,
        t = table$t,
        p_value = table$P.Value,
        FDR = table$adj.P.Val,
        ci95_low = table$logFC - ci_half_width,
        ci95_high = table$logFC + ci_half_width,
        B = table$B,
        df_total = df_total,
        stringsAsFactors = FALSE,
        check.names = FALSE
    )
    de$significant_main <- (
        is.finite(de$FDR) &
            de$FDR < 0.05 &
            abs(de$log2FC) >= 0.5
    )
    de$significant_sensitivity <- (
        is.finite(de$FDR) &
            de$FDR < 0.05 &
            abs(de$log2FC) >= 1.0
    )
    de <- de[order(de$FDR, -abs(de$log2FC), de$gene_symbol), , drop = FALSE]
    rownames(de) <- NULL
    list(
        model_name = model_name,
        design = design,
        fit = fit,
        de = de,
        design_rank = qr(design)$rank,
        design_columns = ncol(design)
    )
}

model_comparison <- function(primary_de, sensitivity_de) {
    primary_effect <- setNames(primary_de$log2FC, primary_de$gene_symbol)
    sensitivity_effect <- setNames(
        sensitivity_de$log2FC,
        sensitivity_de$gene_symbol
    )
    common <- intersect(names(primary_effect), names(sensitivity_effect))
    primary_main <- primary_de$significant_main[
        match(common, primary_de$gene_symbol)
    ]
    sensitivity_main <- sensitivity_de$significant_main[
        match(common, sensitivity_de$gene_symbol)
    ]
    primary_effect <- primary_effect[common]
    sensitivity_effect <- sensitivity_effect[common]
    data.frame(
        genes_compared = length(common),
        pearson_log2FC = cor(primary_effect, sensitivity_effect),
        spearman_log2FC = cor(
            primary_effect,
            sensitivity_effect,
            method = "spearman"
        ),
        same_direction_fraction = mean(
            sign(primary_effect) == sign(sensitivity_effect)
        ),
        primary_main_significant = sum(primary_main),
        sensitivity_main_significant = sum(sensitivity_main),
        shared_main_significant = sum(primary_main & sensitivity_main),
        primary_only_main_significant = sum(primary_main & !sensitivity_main),
        sensitivity_only_main_significant = sum(
            !primary_main & sensitivity_main
        ),
        stringsAsFactors = FALSE
    )
}

message("Reading GSE203346 metadata and validating the locked placental subset...")
sample_map <- read.csv(
    sample_map_file,
    check.names = FALSE,
    stringsAsFactors = FALSE
)
gdm_map <- sample_map[sample_map$dataset_accession == "GSE203346", , drop = FALSE]
placenta_map <- gdm_map[gdm_map$tissue == "placenta", , drop = FALSE]
assert_true(nrow(gdm_map) == 84L, "Expected 84 GSE203346 GSMs.")
assert_true(nrow(placenta_map) == 43L, "Expected 43 placental libraries.")
assert_true(
    length(unique(placenta_map$source_subject_id)) == 41L,
    "Expected 41 placental donors."
)

strategy_a_omitted <- c("GSM6167371", "GSM6167388")
assert_true(
    all(strategy_a_omitted %in% placenta_map$gsm_id),
    "The approved strategy-A omitted libraries are missing."
)
primary_map <- placenta_map[
    !placenta_map$gsm_id %in% strategy_a_omitted,
    ,
    drop = FALSE
]
assert_true(nrow(primary_map) == 41L, "Primary map should contain 41 libraries.")
assert_true(
    !anyDuplicated(primary_map$source_subject_id),
    "Primary map should contain one selected library per donor."
)
primary_map$group <- factor(
    primary_map$analysis_group,
    levels = c("Control", "GDM")
)
primary_map$batch <- factor(primary_map$library_or_array_batch)
primary_map$age <- as.numeric(primary_map$age_years)
primary_map$bmi <- as.numeric(primary_map$bmi)
primary_map$gestational_week <- as.numeric(primary_map$gestational_week)
assert_true(
    identical(as.integer(table(primary_map$group)[c("Control", "GDM")]), c(20L, 21L)),
    "Expected 20 Control and 21 GDM donors."
)
assert_true(
    all(is.finite(primary_map$age)),
    "Maternal age is incomplete in the primary placental subset."
)
assert_true(
    all(is.finite(primary_map$bmi)),
    "Maternal BMI is incomplete in the primary placental subset."
)
assert_true(
    all(is.finite(primary_map$gestational_week)),
    "Gestational week is incomplete in the primary placental subset."
)
assert_true(
    all(is.na(primary_map$fetal_sex) | !nzchar(trimws(primary_map$fetal_sex))),
    "Fetal sex unexpectedly has values; update the prespecified model."
)
assert_true(
    !"delivery_mode" %in% colnames(primary_map),
    "Delivery mode is unexpectedly available; update the prespecified model."
)

message("Reading the QC-filtered matrix and the author-provided gene annotation...")
feature_matrix <- read.delim(
    gzfile(input_matrix),
    check.names = FALSE,
    row.names = 1,
    stringsAsFactors = FALSE
)
assert_true(
    ncol(feature_matrix) == 84L,
    "The QC matrix should contain 84 GSE203346 GSM columns."
)
assert_true(
    all(gdm_map$gsm_id %in% colnames(feature_matrix)),
    "Some mapped GSE203346 GSMs are absent from the QC matrix."
)
assert_true(
    all(primary_map$gsm_id %in% colnames(feature_matrix)),
    "Some selected placental GSMs are absent from the QC matrix."
)

raw_tbl <- read.table(
    gzfile(raw_matrix),
    header = TRUE,
    check.names = FALSE,
    stringsAsFactors = FALSE,
    comment.char = "",
    quote = ""
)
assert_true(
    "gene" %in% colnames(raw_tbl),
    "The raw GSE203346 matrix lacks the author-provided gene symbol column."
)
assert_true(
    ncol(raw_tbl) == 85L,
    "The raw matrix should contain one symbol column and 84 GSMs."
)
feature_ids <- rownames(feature_matrix)
assert_true(
    all(feature_ids %in% rownames(raw_tbl)),
    "QC-filtered feature IDs are not all present in the raw matrix."
)
raw_tbl <- raw_tbl[match(feature_ids, rownames(raw_tbl)), , drop = FALSE]

library_expr <- as.matrix(feature_matrix[, primary_map$gsm_id, drop = FALSE])
storage.mode(library_expr) <- "double"
assert_true(all(is.finite(library_expr)), "Expression matrix has non-finite values.")
assert_true(min(library_expr) >= 0, "Expression values should be non-negative.")

subject_order <- primary_map$source_subject_id
assert_true(
    length(subject_order) == 41L && !anyDuplicated(subject_order),
    "Primary subject order is not one row per donor."
)
subject_expr <- vapply(
    subject_order,
    function(subject_id) {
        rowMeans(
            library_expr[
                ,
                primary_map$source_subject_id == subject_id,
                drop = FALSE
            ]
        )
    },
    numeric(nrow(library_expr))
)
rownames(subject_expr) <- rownames(library_expr)
colnames(subject_expr) <- subject_order

symbol <- toupper(trimws(raw_tbl$gene))
valid_symbol <- !is.na(symbol) &
    nzchar(symbol) &
    !symbol %in% c("---", "NA", "NULL", "N/A")
assert_true(
    sum(valid_symbol) >= 15000L,
    "Too few GSE203346 genes have valid author-provided symbols."
)
feature_stats <- data.frame(
    feature_id = feature_ids,
    gene_symbol = symbol,
    mean_expression = rowMeans(subject_expr),
    sd_expression = rowSds(subject_expr),
    iqr_expression = apply(subject_expr, 1L, IQR),
    usable_feature = valid_symbol,
    stringsAsFactors = FALSE,
    check.names = FALSE
)
selected_pool <- feature_stats[valid_symbol, , drop = FALSE]
selected_pool <- selected_pool[order(
    selected_pool$gene_symbol,
    -selected_pool$iqr_expression,
    -selected_pool$mean_expression,
    selected_pool$feature_id,
    method = "radix"
), , drop = FALSE]
selected_pool <- selected_pool[
    !duplicated(selected_pool$gene_symbol),
    ,
    drop = FALSE
]
assert_true(
    !anyDuplicated(selected_pool$gene_symbol),
    "Gene collapse did not produce unique symbols."
)

annotated_feature_counts <- table(feature_stats$gene_symbol[valid_symbol])
collapse_audit <- data.frame(
    gene_symbol = selected_pool$gene_symbol,
    selected_feature = selected_pool$feature_id,
    n_annotated_features = as.integer(
        annotated_feature_counts[selected_pool$gene_symbol]
    ),
    selected_mean_expression = selected_pool$mean_expression,
    selected_sd_expression = selected_pool$sd_expression,
    selected_iqr_expression = selected_pool$iqr_expression,
    stringsAsFactors = FALSE,
    check.names = FALSE
)
write_table(
    collapse_audit,
    file.path(results_dir, "gdm_gene_collapse_audit.csv")
)

gene_expr <- subject_expr[selected_pool$feature_id, , drop = FALSE]
rownames(gene_expr) <- selected_pool$gene_symbol
assert_true(
    !anyDuplicated(rownames(gene_expr)),
    "Gene-level expression matrix has duplicated row names."
)
assert_true(
    all(is.finite(gene_expr)),
    "Gene-level expression matrix has non-finite values."
)

gene_matrix_path <- file.path(
    processed_dir, "GSE203346_gdm_primary_gene_matrix.tsv.gz"
)
gene_matrix_output <- data.frame(
    gene_symbol = rownames(gene_expr),
    gene_expr,
    check.names = FALSE
)
con <- gzfile(gene_matrix_path, "w")
write.table(
    gene_matrix_output,
    file = con,
    sep = "\t",
    quote = FALSE,
    row.names = FALSE,
    col.names = TRUE
)
close(con)

mapping_summary <- data.frame(
    metric = c(
        "author_features",
        "valid_symbol_features",
        "unique_gene_symbols",
        "multi_feature_gene_symbols",
        "features_removed_by_collapse",
        "raw_gsms",
        "placental_libraries",
        "placental_donors",
        "control_donors",
        "gdm_donors",
        "strategy_a_omitted_libraries"
    ),
    value = c(
        nrow(feature_stats),
        sum(valid_symbol),
        nrow(gene_expr),
        sum(annotated_feature_counts > 1L),
        sum(valid_symbol) - nrow(gene_expr),
        nrow(gdm_map),
        nrow(placenta_map),
        nrow(primary_map),
        sum(primary_map$group == "Control"),
        sum(primary_map$group == "GDM"),
        length(strategy_a_omitted)
    ),
    stringsAsFactors = FALSE
)
write_table(
    mapping_summary,
    file.path(results_dir, "gdm_gene_mapping_summary.csv")
)

qc_flags <- read.csv(
    qc_flags_file,
    check.names = FALSE,
    stringsAsFactors = FALSE
)
placental_subject_flags <- qc_flags[
    qc_flags$dataset_accession == "GSE203346" &
        qc_flags$tissue == "placenta" &
        qc_flags$analysis_level == "subject_aggregate",
    ,
    drop = FALSE
]
assert_true(
    nrow(placental_subject_flags) <= 41L,
    "Too many placental subject-level QC flags."
)
flag_index <- match(
    primary_map$source_subject_id,
    placental_subject_flags$sample_id
)
primary_manifest <- data.frame(
    source_subject_id = primary_map$source_subject_id,
    retained_gsm_id = primary_map$gsm_id,
    omitted_gsm_id = vapply(
        primary_map$source_subject_id,
        function(subject_id) {
            omitted <- placenta_map$gsm_id[
                placenta_map$source_subject_id == subject_id &
                    placenta_map$gsm_id %in% strategy_a_omitted
            ]
            if (length(omitted) == 0L) "" else paste(omitted, collapse = ";")
        },
        character(1)
    ),
    analysis_group = as.character(primary_map$group),
    tissue = "placenta",
    age_years = primary_map$age,
    bmi = primary_map$bmi,
    gestational_week = primary_map$gestational_week,
    library_batch = as.character(primary_map$batch),
    strategy_A_applied = primary_map$source_subject_id %in% c(
        "GSE203346:17A020366", "GSE203346:17A031043"
    ),
    qc_review_status = ifelse(
        is.na(flag_index),
        "pass",
        placental_subject_flags$quality_review_status[flag_index]
    ),
    qc_flags = ifelse(
        is.na(flag_index),
        "",
        placental_subject_flags$qc_flags[flag_index]
    ),
    model_role = "GDM discovery",
    included_in_primary_model = TRUE,
    stringsAsFactors = FALSE,
    check.names = FALSE
)
assert_true(
    !anyNA(primary_manifest$qc_review_status),
    "Some primary donors lack subject-level QC status."
)
write_table(
    primary_manifest,
    file.path(results_dir, "gdm_primary_sample_manifest.csv")
)

batch_table <- table(primary_map$group, primary_map$batch)
batch_chi <- suppressWarnings(chisq.test(batch_table))
m1_audit <- data.frame(
    metric = c(
        "raw_gsms",
        "placental_libraries_before_strategy_A",
        "placental_donors",
        "control_donors",
        "gdm_donors",
        "strategy_A_omitted_libraries",
        "batch_L001",
        "batch_L004",
        "batch_L3",
        "qc_pass_subjects",
        "qc_review_subjects",
        "age_missing",
        "bmi_missing",
        "gestational_week_missing",
        "fetal_sex_available",
        "delivery_mode_available",
        "batch_group_chisq_p"
    ),
    value = c(
        nrow(gdm_map),
        nrow(placenta_map),
        nrow(primary_map),
        sum(primary_map$group == "Control"),
        sum(primary_map$group == "GDM"),
        length(strategy_a_omitted),
        sum(primary_map$batch == "L001"),
        sum(primary_map$batch == "L004"),
        sum(primary_map$batch == "L3"),
        sum(primary_manifest$qc_review_status == "pass"),
        sum(primary_manifest$qc_review_status == "review"),
        sum(!is.finite(primary_map$age)),
        sum(!is.finite(primary_map$bmi)),
        sum(!is.finite(primary_map$gestational_week)),
        0L,
        0L,
        batch_chi$p.value
    ),
    stringsAsFactors = FALSE
)
write_table(
    m1_audit,
    file.path(results_dir, "gdm_m1_input_audit.csv")
)

message("Fitting the prespecified primary GDM model...")
primary_model <- fit_limma_model(
    gene_expr,
    primary_map,
    ~ group + age + bmi + batch,
    "primary_group_age_bmi_batch"
)
primary_de <- primary_model$de
primary_de$gene_name <- NA_character_
primary_de$ensembl_id <- selected_pool$feature_id[
    match(primary_de$gene_symbol, selected_pool$gene_symbol)
]
primary_de$direction <- ifelse(
    primary_de$log2FC > 0,
    "up_in_GDM",
    ifelse(primary_de$log2FC < 0, "down_in_GDM", "no_direction")
)
write_table(
    primary_de,
    file.path(results_dir, "gdm_de_results.csv")
)

de_summary <- data.frame(
    metric = c(
        "primary_donors",
        "control_donors",
        "gdm_donors",
        "strategy_A_omitted_libraries",
        "genes_tested",
        "input_scale",
        "model",
        "moderation",
        "primary_covariates",
        "missing_prespecified_covariates",
        "main_FDR_threshold",
        "main_abs_log2FC_threshold",
        "sensitivity_abs_log2FC_threshold",
        "main_significant_total",
        "main_significant_up_in_GDM",
        "main_significant_down_in_GDM",
        "sensitivity_significant_total",
        "sensitivity_significant_up_in_GDM",
        "sensitivity_significant_down_in_GDM"
    ),
    value = c(
        nrow(primary_map),
        sum(primary_map$group == "Control"),
        sum(primary_map$group == "GDM"),
        length(strategy_a_omitted),
        nrow(primary_de),
        "author-provided log2(TPM+1)",
        "limma lmFit; GDM - Control",
        "robust empirical Bayes with intensity trend",
        "maternal age; pre-pregnancy BMI; library batch",
        "fetal sex; delivery mode",
        "0.05",
        "0.5",
        "1.0",
        sum(primary_de$significant_main),
        sum(primary_de$significant_main & primary_de$log2FC > 0),
        sum(primary_de$significant_main & primary_de$log2FC < 0),
        sum(primary_de$significant_sensitivity),
        sum(primary_de$significant_sensitivity & primary_de$log2FC > 0),
        sum(primary_de$significant_sensitivity & primary_de$log2FC < 0)
    ),
    stringsAsFactors = FALSE
)
write_table(
    de_summary,
    file.path(results_dir, "gdm_de_summary.csv")
)

message("Running prespecified sensitivity models...")
extended_model <- fit_limma_model(
    gene_expr,
    primary_map,
    ~ group + age + bmi + batch + gestational_week,
    "extended_group_age_bmi_batch_gestational_week"
)
strict_subjects <- primary_manifest$source_subject_id[
    primary_manifest$qc_review_status == "pass"
]
strict_map <- primary_map[
    primary_map$source_subject_id %in% strict_subjects,
    ,
    drop = FALSE
]
strict_map$batch <- droplevels(strict_map$batch)
strict_expr <- gene_expr[, strict_map$source_subject_id, drop = FALSE]
strict_model <- fit_limma_model(
    strict_expr,
    strict_map,
    ~ group + age + bmi + batch,
    "strict_qc_subset"
)
no_batch_model <- fit_limma_model(
    gene_expr,
    primary_map,
    ~ group + age + bmi,
    "primary_without_batch"
)

all_library_expr <- as.matrix(
    feature_matrix[
        selected_pool$feature_id,
        placenta_map$gsm_id,
        drop = FALSE
    ]
)
storage.mode(all_library_expr) <- "double"
rownames(all_library_expr) <- selected_pool$gene_symbol
duplicate_map <- placenta_map
duplicate_map$group <- factor(
    duplicate_map$analysis_group,
    levels = c("Control", "GDM")
)
duplicate_map$batch <- factor(duplicate_map$library_or_array_batch)
duplicate_map$age <- as.numeric(duplicate_map$age_years)
duplicate_map$bmi <- as.numeric(duplicate_map$bmi)
duplicate_design <- model.matrix(
    ~ group + age + bmi + batch,
    data = duplicate_map
)
assert_true(
    qr(duplicate_design)$rank == ncol(duplicate_design),
    "Duplicate-correlation design matrix is rank deficient."
)
duplicate_correlation <- duplicateCorrelation(
    all_library_expr,
    duplicate_design,
    block = duplicate_map$source_subject_id
)
consensus_correlation <- duplicate_correlation$consensus.correlation
if (!is.finite(consensus_correlation)) {
    consensus_correlation <- 0
}
duplicate_fit <- lmFit(
    all_library_expr,
    duplicate_design,
    block = duplicate_map$source_subject_id,
    correlation = consensus_correlation
)
duplicate_fit <- eBayes(duplicate_fit, trend = TRUE, robust = TRUE)
duplicate_coef <- grep("^groupGDM$", colnames(duplicate_design), value = TRUE)
duplicate_table <- topTable(
    duplicate_fit,
    coef = duplicate_coef,
    number = Inf,
    sort.by = "none",
    adjust.method = "BH",
    confint = FALSE
)
duplicate_de <- data.frame(
    gene_symbol = rownames(duplicate_table),
    log2FC = duplicate_table$logFC,
    t = duplicate_table$t,
    p_value = duplicate_table$P.Value,
    FDR = duplicate_table$adj.P.Val,
    significant_main = (
        is.finite(duplicate_table$adj.P.Val) &
            duplicate_table$adj.P.Val < 0.05 &
            abs(duplicate_table$logFC) >= 0.5
    ),
    stringsAsFactors = FALSE,
    check.names = FALSE
)

model_specs <- list(
    list(
        model = "extended_available_covariates",
        n = nrow(primary_map),
        covariates = "age; BMI; batch; gestational week",
        formula = "~ group + age + bmi + batch + gestational_week",
        de = extended_model$de
    ),
    list(
        model = "strict_qc_pass_subjects",
        n = nrow(strict_map),
        covariates = "age; BMI; batch",
        formula = "~ group + age + bmi + batch",
        de = strict_model$de
    ),
    list(
        model = "duplicateCorrelation_43_libraries",
        n = nrow(duplicate_map),
        covariates = "age; BMI; batch; donor-blocked duplicateCorrelation",
        formula = "~ group + age + bmi + batch",
        de = duplicate_de
    ),
    list(
        model = "primary_without_batch",
        n = nrow(primary_map),
        covariates = "age; BMI",
        formula = "~ group + age + bmi",
        de = no_batch_model$de
    )
)

model_sensitivity_rows <- list()
model_comparison_rows <- list()
primary_model_row <- data.frame(
    model = "primary_donor_aggregate",
    n = nrow(primary_map),
    covariates = "age; BMI; batch",
    formula = "~ group + age + bmi + batch",
    genes_tested = nrow(primary_de),
    main_significant = sum(primary_de$significant_main),
    main_up_in_GDM = sum(
        primary_de$significant_main & primary_de$log2FC > 0
    ),
    main_down_in_GDM = sum(
        primary_de$significant_main & primary_de$log2FC < 0
    ),
    pearson_log2FC_vs_primary = 1,
    spearman_log2FC_vs_primary = 1,
    same_direction_fraction_vs_primary = 1,
    shared_main_significant = sum(primary_de$significant_main),
    stringsAsFactors = FALSE,
    check.names = FALSE
)
model_sensitivity_rows[[1L]] <- primary_model_row
model_comparison_rows[[1L]] <- data.frame(
    gene_symbol = primary_de$gene_symbol,
    primary_log2FC = primary_de$log2FC,
    primary_FDR = primary_de$FDR,
    stringsAsFactors = FALSE
)

for (index in seq_along(model_specs)) {
    spec <- model_specs[[index]]
    comparison <- model_comparison(primary_de, spec$de)
    model_sensitivity_rows[[index + 1L]] <- data.frame(
        model = spec$model,
        n = spec$n,
        covariates = spec$covariates,
        formula = spec$formula,
        genes_tested = nrow(spec$de),
        main_significant = sum(spec$de$significant_main),
        main_up_in_GDM = sum(spec$de$significant_main & spec$de$log2FC > 0),
        main_down_in_GDM = sum(spec$de$significant_main & spec$de$log2FC < 0),
        pearson_log2FC_vs_primary = comparison$pearson_log2FC,
        spearman_log2FC_vs_primary = comparison$spearman_log2FC,
        same_direction_fraction_vs_primary = comparison$same_direction_fraction,
        shared_main_significant = comparison$shared_main_significant,
        stringsAsFactors = FALSE,
        check.names = FALSE
    )
    matched <- match(primary_de$gene_symbol, spec$de$gene_symbol)
    model_comparison_rows[[index + 1L]] <- data.frame(
        gene_symbol = primary_de$gene_symbol,
        sensitivity_model = spec$model,
        sensitivity_log2FC = spec$de$log2FC[matched],
        sensitivity_t = spec$de$t[matched],
        sensitivity_FDR = spec$de$FDR[matched],
        stringsAsFactors = FALSE
    )
}

model_sensitivity <- do.call(rbind, model_sensitivity_rows)
model_sensitivity$consensus_duplicate_correlation <- c(
    NA_real_, NA_real_, NA_real_, consensus_correlation, NA_real_
)
write_table(
    model_sensitivity,
    file.path(results_dir, "gdm_de_model_sensitivity.csv")
)

model_comparison_wide <- Reduce(
    function(x, y) merge(x, y, by = "gene_symbol", all = TRUE, sort = FALSE),
    lapply(model_comparison_rows, function(x) {
        if ("sensitivity_model" %in% colnames(x)) {
            model <- unique(x$sensitivity_model)
            x$sensitivity_model <- NULL
            colnames(x) <- c(
                "gene_symbol",
                paste0(model, "_log2FC"),
                paste0(model, "_t"),
                paste0(model, "_FDR")
            )
        }
        x
    })
)
model_comparison_wide <- model_comparison_wide[
    match(primary_de$gene_symbol, model_comparison_wide$gene_symbol),
    ,
    drop = FALSE
]
write_table(
    model_comparison_wide,
    file.path(results_dir, "gdm_de_model_comparison.csv")
)

message("Creating differential-expression figures...")
volcano_df <- primary_de
volcano_df$status <- ifelse(
    volcano_df$significant_sensitivity,
    "FDR<0.05 and |log2FC|>=1",
    ifelse(
        volcano_df$significant_main,
        "FDR<0.05 and |log2FC|>=0.5",
        "Not main-significant"
    )
)
volcano_df$minus_log10_fdr <- -log10(
    pmax(volcano_df$FDR, .Machine$double.xmin)
)
label_candidates <- volcano_df[volcano_df$significant_main, , drop = FALSE]
if (nrow(label_candidates) > 0L) {
    label_candidates <- head(
        label_candidates[order(
            label_candidates$FDR,
            -abs(label_candidates$log2FC)
        ), , drop = FALSE],
        15L
    )
} else {
    label_candidates <- head(
        volcano_df[order(volcano_df$FDR, -abs(volcano_df$log2FC)), ],
        10L
    )
}
volcano_plot <- ggplot(
    volcano_df,
    aes(x = log2FC, y = minus_log10_fdr, color = status)
) +
    geom_point(alpha = 0.55, size = 1.1) +
    geom_vline(xintercept = c(-0.5, 0.5), linetype = "dashed", color = "grey45") +
    geom_hline(yintercept = -log10(0.05), linetype = "dashed", color = "grey45") +
    geom_text_repel(
        data = label_candidates,
        aes(label = gene_symbol),
        size = 2.8,
        max.overlaps = Inf,
        min.segment.length = 0,
        seed = seed
    ) +
    scale_color_manual(values = c(
        "FDR<0.05 and |log2FC|>=1" = "#B2182B",
        "FDR<0.05 and |log2FC|>=0.5" = "#EF8A62",
        "Not main-significant" = "grey70"
    )) +
    labs(
        x = "log2 fold change (GDM - Control)",
        y = "-log10(FDR)",
        color = NULL,
        title = "GDM placental differential expression",
        subtitle = "GSE203346; 20 Control and 21 GDM donors"
    ) +
    theme_classic(base_size = 10) +
    theme(
        legend.position = "bottom",
        legend.text = element_text(size = 8),
        plot.title = element_text(face = "bold")
    )
ggsave(
    file.path(figures_dir, "gdm_de_volcano.png"),
    volcano_plot,
    width = 7.2,
    height = 5.8,
    dpi = 300,
    device = grDevices::png,
    bg = "white"
)

ma_plot <- ggplot(primary_de, aes(x = base_mean, y = log2FC)) +
    geom_point(aes(color = significant_main), alpha = 0.45, size = 0.9) +
    geom_hline(yintercept = 0, color = "black", linewidth = 0.4) +
    scale_color_manual(
        values = c("TRUE" = "#B2182B", "FALSE" = "grey70"),
        labels = c("TRUE" = "Main significant", "FALSE" = "Other")
    ) +
    labs(
        x = "Mean log2 expression",
        y = "log2 fold change (GDM - Control)",
        color = NULL,
        title = "GDM placental MA plot"
    ) +
    theme_classic(base_size = 10) +
    theme(legend.position = "bottom")
ggsave(
    file.path(figures_dir, "gdm_de_ma.png"),
    ma_plot,
    width = 6.4,
    height = 5.2,
    dpi = 300,
    device = grDevices::png,
    bg = "white"
)

message("Running collection-specific GSEA...")
gene_sets <- lapply(gmt_files, read_gmt)
names(gene_sets) <- names(gmt_files)
rank_stats <- primary_de$t
names(rank_stats) <- primary_de$gene_symbol
rank_stats <- rank_stats[is.finite(rank_stats)]
rank_stats <- sort(rank_stats, decreasing = TRUE)

gsea_results <- vector("list", length(gene_sets))
names(gsea_results) <- names(gene_sets)
for (collection in names(gene_sets)) {
    message("  GSEA collection: ", collection)
    set.seed(seed)
    result <- as.data.frame(fgsea(
        pathways = gene_sets[[collection]],
        stats = rank_stats,
        minSize = 15L,
        maxSize = 500L,
        eps = 0,
        nPermSimple = 10000L,
        nproc = 1L
    ))
    if (nrow(result) == 0L) {
        result <- data.frame(
            pathway = character(),
            pval = numeric(),
            padj = numeric(),
            log2err = numeric(),
            ES = numeric(),
            NES = numeric(),
            size = integer(),
            leadingEdge = I(list())
        )
    }
    result$collection <- collection
    result$padj_collection <- p.adjust(result$pval, method = "BH")
    result$significant_collection <- is.finite(result$padj_collection) &
        result$padj_collection < 0.05
    result$direction <- ifelse(
        result$NES > 0,
        "activated_in_GDM",
        "suppressed_in_GDM"
    )
    if ("leadingEdge" %in% colnames(result)) {
        result$leading_edge_genes <- vapply(
            result$leadingEdge,
            function(x) paste(x, collapse = ";"),
            character(1)
        )
        result$leadingEdge <- NULL
    } else {
        result$leading_edge_genes <- ""
    }
    result <- result[order(
        result$padj_collection,
        -abs(result$NES),
        result$pathway
    ), , drop = FALSE]
    gsea_results[[collection]] <- result
}
pathway_results <- do.call(rbind, gsea_results)
rownames(pathway_results) <- NULL
write_table(
    pathway_results,
    file.path(results_dir, "gdm_pathways.csv")
)
write_table(
    pathway_results[pathway_results$significant_collection, , drop = FALSE],
    file.path(results_dir, "gdm_pathways_significant.csv")
)

pathway_plot_df <- do.call(rbind, lapply(gsea_results, function(result) {
    significant_result <- result[result$significant_collection, , drop = FALSE]
    if (nrow(significant_result) > 0L) {
        head(significant_result[order(
            significant_result$padj_collection,
            -abs(significant_result$NES)
        ), ], 6L)
    } else {
        head(result[order(result$padj_collection, -abs(result$NES)), ], 6L)
    }
}))
if (nrow(pathway_plot_df) > 0L) {
    pathway_plot_df$label <- paste0(
        pathway_plot_df$collection,
        ": ",
        pathway_plot_df$pathway
    )
    pathway_plot_df$label <- ifelse(
        nchar(pathway_plot_df$label) > 85L,
        paste0(substr(pathway_plot_df$label, 1L, 82L), "..."),
        pathway_plot_df$label
    )
    pathway_plot_df$minus_log10_padj <- -log10(
        pmax(pathway_plot_df$padj_collection, .Machine$double.xmin)
    )
    pathway_plot <- ggplot(
        pathway_plot_df,
        aes(
            x = NES,
            y = reorder(label, NES),
            color = NES,
            size = minus_log10_padj
        )
    ) +
        geom_point(alpha = 0.9) +
        scale_color_gradient2(
            low = "#2166AC",
            mid = "grey75",
            high = "#B2182B",
            midpoint = 0
        ) +
        scale_size_continuous(range = c(1.8, 5.2)) +
        labs(
            x = "Normalized enrichment score (GDM vs Control)",
            y = NULL,
            color = "NES",
            size = "-log10(FDR)",
            title = "GDM placental pathway enrichment",
            subtitle = "Collection-specific BH correction; top six terms per collection"
        ) +
        theme_classic(base_size = 9) +
        theme(
            plot.title = element_text(face = "bold"),
            axis.text.y = element_text(size = 7.5)
        )
    ggsave(
        file.path(figures_dir, "gdm_pathways.png"),
        pathway_plot,
        width = 9.8,
        height = 7.2,
        dpi = 300,
        device = grDevices::png,
        bg = "white"
    )
}

message("Running exploratory signed WGCNA...")
wgcna_status <- "not_started"
wgcna_error <- NA_character_
module_table <- data.frame()
module_gene_table <- data.frame()
module_pathway_table <- data.frame()
soft_threshold_table <- data.frame()
wgcna_parameters <- data.frame(
    parameter = c(
        "top_variable_genes",
        "network_type",
        "tom_type",
        "min_module_size",
        "deep_split",
        "merge_cut_height",
        "max_block_size",
        "trait_permutations",
        "stability_bootstrap_iterations",
        "scale_free_r2_target"
    ),
    value = c(
        "8000",
        "signed",
        "signed",
        "30",
        "2",
        "0.25",
        "5000",
        "10000",
        "200",
        "0.80"
    ),
    stringsAsFactors = FALSE
)

tryCatch({
    gene_variance <- rowVars(gene_expr)
    names(gene_variance) <- rownames(gene_expr)
    top_genes <- names(sort(gene_variance, decreasing = TRUE))[
        seq_len(min(8000L, length(gene_variance)))
    ]
    dat_expr <- t(gene_expr[top_genes, , drop = FALSE])
    gsg <- goodSamplesGenes(dat_expr, verbose = 0)
    assert_true(all(gsg$goodSamples), "WGCNA flagged a primary donor.")
    if (!gsg$allOK) {
        dat_expr <- dat_expr[, gsg$goodGenes, drop = FALSE]
    }
    assert_true(nrow(dat_expr) == 41L, "WGCNA sample filtering changed the design.")

    powers <- c(1:10, seq(12, 20, by = 2))
    sft <- pickSoftThreshold(
        dat_expr,
        powerVector = powers,
        networkType = "signed",
        verbose = 0
    )
    soft_threshold_table <- as.data.frame(sft$fitIndices)
    soft_threshold_table$scale_free_target <- 0.80
    eligible <- soft_threshold_table[
        soft_threshold_table$SFT.R.sq >= 0.80 &
            soft_threshold_table$mean.k. <= 100,
        ,
        drop = FALSE
    ]
    if (nrow(eligible) > 0L) {
        soft_power <- min(eligible$Power)
        scale_free_criterion_met <- TRUE
        soft_power_reason <- "minimum power with R2>=0.80 and mean connectivity<=100"
    } else {
        soft_power <- max(soft_threshold_table$Power)
        scale_free_criterion_met <- FALSE
        soft_power_reason <- paste0(
            "fallback to highest tested power ",
            soft_power,
            "; no tested power met R2>=0.80; exploratory only"
        )
    }
    soft_threshold_table$selected_power <- soft_threshold_table$Power == soft_power
    soft_threshold_table$scale_free_criterion_met <- scale_free_criterion_met
    write_table(
        soft_threshold_table,
        file.path(results_dir, "gdm_wgcna_soft_thresholds.csv")
    )

    png(
        file.path(figures_dir, "gdm_wgcna_soft_threshold.png"),
        width = 2400,
        height = 1200,
        res = 300
    )
    par(mfrow = c(1, 2), mar = c(4.2, 4.2, 2.5, 1))
    plot(
        soft_threshold_table$Power,
        soft_threshold_table$SFT.R.sq,
        type = "n",
        xlab = "Soft-threshold power",
        ylab = "Scale-free topology R^2",
        main = "Scale-free topology fit"
    )
    abline(h = 0.80, col = "#B2182B", lty = 2)
    points(
        soft_threshold_table$Power,
        soft_threshold_table$SFT.R.sq,
        pch = 19,
        col = "#2166AC"
    )
    abline(v = soft_power, col = "#B2182B", lty = 3)
    plot(
        soft_threshold_table$Power,
        soft_threshold_table$mean.k.,
        type = "n",
        xlab = "Soft-threshold power",
        ylab = "Mean connectivity",
        main = "Network connectivity"
    )
    points(
        soft_threshold_table$Power,
        soft_threshold_table$mean.k.,
        pch = 19,
        col = "#2166AC"
    )
    abline(v = soft_power, col = "#B2182B", lty = 3)
    dev.off()

    network <- blockwiseModules(
        dat_expr,
        power = soft_power,
        networkType = "signed",
        TOMType = "signed",
        corType = "pearson",
        minModuleSize = 30L,
        deepSplit = 2L,
        pamRespectsDendro = FALSE,
        mergeCutHeight = 0.25,
        numericLabels = TRUE,
        saveTOMs = FALSE,
        maxBlockSize = 5000L,
        randomSeed = seed,
        verbose = 2
    )
    module_labels <- network$colors
    names(module_labels) <- colnames(dat_expr)
    module_colors <- labels2colors(module_labels)
    names(module_colors) <- names(module_labels)

    module_eigengenes <- moduleEigengenes(dat_expr, module_labels)$eigengenes
    module_eigengenes <- orderMEs(module_eigengenes)
    gdm_status <- as.numeric(primary_map$group == "GDM")
    non_grey_labels <- sort(unique(module_labels[module_labels != 0L]))
    if (length(non_grey_labels) > 0L) {
        me_names <- paste0("ME", non_grey_labels)
        me_names <- me_names[me_names %in% colnames(module_eigengenes)]
        module_sizes <- table(module_labels)
        observed_r <- as.numeric(cor(
            module_eigengenes[, me_names, drop = FALSE],
            gdm_status,
            use = "pairwise.complete.obs"
        ))
        pearson_p <- as.numeric(corPvalueStudent(
            observed_r,
            nSamples = nrow(dat_expr)
        ))

        n_permutations <- 10000L
        set.seed(seed)
        permutation_r <- matrix(
            NA_real_,
            nrow = length(me_names),
            ncol = n_permutations
        )
        for (permutation_index in seq_len(n_permutations)) {
            permutation_r[, permutation_index] <- as.numeric(cor(
                module_eigengenes[, me_names, drop = FALSE],
                sample(gdm_status),
                use = "pairwise.complete.obs"
            ))
        }
        permutation_p <- vapply(seq_along(me_names), function(index) {
            (sum(
                abs(permutation_r[index, ]) >=
                    abs(observed_r[index]) - 1e-12
            ) + 1) / (n_permutations + 1)
        }, numeric(1))

        n_bootstrap <- 200L
        set.seed(seed + 1L)
        control_indices <- which(primary_map$group == "Control")
        gdm_indices <- which(primary_map$group == "GDM")
        stability_cor <- matrix(
            NA_real_,
            nrow = n_bootstrap,
            ncol = length(me_names)
        )
        for (bootstrap_index in seq_len(n_bootstrap)) {
            sampled_indices <- c(
                sample(control_indices, length(control_indices), replace = TRUE),
                sample(gdm_indices, length(gdm_indices), replace = TRUE)
            )
            boot_me <- moduleEigengenes(
                dat_expr[sampled_indices, , drop = FALSE],
                module_labels
            )$eigengenes
            common_me <- intersect(me_names, colnames(boot_me))
            for (me in common_me) {
                stability_cor[bootstrap_index, match(me, me_names)] <- cor(
                    module_eigengenes[sampled_indices, me],
                    boot_me[, me],
                    use = "pairwise.complete.obs"
                )
            }
        }

        module_table <- data.frame(
            module = me_names,
            numeric_label = non_grey_labels,
            module_color = labels2colors(non_grey_labels),
            module_size = as.integer(module_sizes[as.character(non_grey_labels)]),
            gdm_eigengene_r = observed_r,
            pearson_p = pearson_p,
            pearson_fdr = p.adjust(pearson_p, method = "BH"),
            permutation_p = permutation_p,
            permutation_fdr = p.adjust(permutation_p, method = "BH"),
            stability_median_r = apply(
                stability_cor, 2L, median, na.rm = TRUE
            ),
            stability_q05_r = apply(
                stability_cor, 2L, quantile, probs = 0.05, na.rm = TRUE
            ),
            stability_fraction_r_ge_0.8 = colMeans(
                stability_cor >= 0.80,
                na.rm = TRUE
            ),
            stringsAsFactors = FALSE,
            check.names = FALSE
        )
        module_table$stable_eigengene <- (
            module_table$stability_q05_r >= 0.80 &
                module_table$stability_fraction_r_ge_0.8 >= 0.90
        )
        module_table$candidate_module <- (
            module_table$pearson_fdr < 0.10 &
                module_table$permutation_fdr < 0.10 &
                abs(module_table$gdm_eigengene_r) >= 0.30 &
                module_table$module_size >= 30L
        )
        module_table <- module_table[order(
            module_table$pearson_fdr,
            -abs(module_table$gdm_eigengene_r)
        ), , drop = FALSE]
        write_table(
            module_table,
            file.path(results_dir, "gdm_wgcna_modules.csv")
        )

        adjacency_matrix <- adjacency(
            dat_expr,
            power = soft_power,
            type = "signed"
        )
        connectivity <- intramodularConnectivity(
            adjacency_matrix,
            module_labels
        )
        rm(adjacency_matrix)
        invisible(gc())
        kme_result <- corAndPvalue(dat_expr, module_eigengenes)
        kme <- kme_result$cor
        gene_me_names <- paste0("ME", module_labels)
        me_column_index <- match(gene_me_names, colnames(kme))
        gene_kme <- kme[cbind(seq_len(nrow(kme)), me_column_index)]
        module_gene_table <- data.frame(
            gene_symbol = colnames(dat_expr),
            module = gene_me_names,
            module_numeric_label = module_labels,
            module_color = module_colors[colnames(dat_expr)],
            k_total = connectivity$kTotal,
            k_within = connectivity$kWithin,
            k_out = connectivity$kOut,
            kME = gene_kme,
            stringsAsFactors = FALSE,
            check.names = FALSE
        )
        module_gene_table$hub_score <- (
            pmax(module_gene_table$k_within, 0) *
                abs(module_gene_table$kME)
        )
        module_gene_table$hub_rank_within_module <- NA_integer_
        for (module in unique(module_gene_table$module)) {
            rows <- which(module_gene_table$module == module)
            ordered_rows <- rows[order(
                -module_gene_table$hub_score[rows],
                -module_gene_table$k_within[rows]
            )]
            module_gene_table$hub_rank_within_module[ordered_rows] <- seq_along(
                ordered_rows
            )
        }
        module_gene_table <- module_gene_table[order(
            module_gene_table$module_numeric_label,
            module_gene_table$hub_rank_within_module
        ), , drop = FALSE]
        write_table(
            module_gene_table,
            file.path(results_dir, "gdm_wgcna_module_genes.csv")
        )

        png(
            file.path(figures_dir, "gdm_wgcna_dendrogram.png"),
            width = 2400,
            height = max(1200, 550 * length(network$dendrograms)),
            res = 300
        )
        par(mfrow = c(length(network$dendrograms), 1), mar = c(3.5, 4, 2, 1))
        for (block_index in seq_along(network$dendrograms)) {
            block_genes <- network$blockGenes[[block_index]]
            plotDendroAndColors(
                network$dendrograms[[block_index]],
                module_colors[block_genes],
                groupLabels = "Module",
                dendroLabels = FALSE,
                hang = 0.03,
                addGuide = TRUE,
                guideHang = 0.05,
                main = paste0("Gene dendrogram, block ", block_index)
            )
        }
        dev.off()

        trait_heatmap_df <- data.frame(
            module = module_table$module,
            module_size = module_table$module_size,
            r = module_table$gdm_eigengene_r,
            label = paste0(
                module_table$module,
                " (",
                module_table$module_color,
                ", n=",
                module_table$module_size,
                ")"
            )
        )
        module_trait_plot <- ggplot(
            trait_heatmap_df,
            aes(x = "GDM status", y = reorder(label, r), fill = r)
        ) +
            geom_tile(color = "white", linewidth = 0.8) +
            geom_text(aes(label = sprintf("%.2f", r)), size = 3) +
            scale_fill_gradient2(
                low = "#2166AC",
                mid = "white",
                high = "#B2182B",
                midpoint = 0,
                limits = c(-1, 1)
            ) +
            labs(
                x = NULL,
                y = NULL,
                fill = "Pearson r",
                title = "Module eigengene association with GDM"
            ) +
            theme_minimal(base_size = 9) +
            theme(
                panel.grid = element_blank(),
                plot.title = element_text(face = "bold")
            )
        ggsave(
            file.path(figures_dir, "gdm_wgcna_module_trait.png"),
            module_trait_plot,
            width = 5.8,
            height = max(4.0, 0.34 * nrow(module_table) + 1.6),
            dpi = 300,
            device = grDevices::png,
            bg = "white"
        )

        module_pathway_list <- list()
        universe <- colnames(dat_expr)
        for (module in module_table$module) {
            module_genes <- module_gene_table$gene_symbol[
                module_gene_table$module == module
            ]
            for (collection in names(gene_sets)) {
                ora_result <- tryCatch(
                    fora(
                        pathways = gene_sets[[collection]],
                        genes = module_genes,
                        universe = universe,
                        minSize = 10L,
                        maxSize = 500L
                    ),
                    error = function(e) data.frame()
                )
                if (nrow(ora_result) == 0L) {
                    next
                }
                ora_result <- as.data.frame(ora_result)
                ora_result <- ora_result[
                    !is.na(ora_result$overlap) & ora_result$overlap >= 3L,
                    ,
                    drop = FALSE
                ]
                if (nrow(ora_result) == 0L) {
                    next
                }
                ora_result$module <- module
                ora_result$collection <- collection
                ora_result$module_size <- length(module_genes)
                ora_result$padj_module_collection <- p.adjust(
                    ora_result$pval,
                    method = "BH"
                )
                if ("overlapGenes" %in% colnames(ora_result)) {
                    ora_result$overlap_genes <- vapply(
                        ora_result$overlapGenes,
                        function(x) paste(x, collapse = ";"),
                        character(1)
                    )
                    ora_result$overlapGenes <- NULL
                } else {
                    ora_result$overlap_genes <- ""
                }
                module_pathway_list[[paste(module, collection)]] <- ora_result
            }
        }
        if (length(module_pathway_list) > 0L) {
            module_pathway_table <- do.call(rbind, module_pathway_list)
            module_pathway_table <- module_pathway_table[order(
                module_pathway_table$module,
                module_pathway_table$collection,
                module_pathway_table$pval
            ), , drop = FALSE]
            rownames(module_pathway_table) <- NULL
            write_table(
                module_pathway_table,
                file.path(results_dir, "gdm_modules_pathways.csv")
            )
            write_table(
                module_pathway_table[
                    module_pathway_table$padj_module_collection < 0.10,
                    ,
                    drop = FALSE
                ],
                file.path(
                    results_dir, "gdm_modules_pathways_significant.csv"
                )
            )

            plot_rows <- list()
            for (module in unique(module_pathway_table$module)) {
                module_rows <- module_pathway_table[
                    module_pathway_table$module == module,
                    ,
                    drop = FALSE
                ]
                module_rows <- module_rows[order(
                    module_rows$padj_module_collection,
                    module_rows$pval
                ), , drop = FALSE]
                plot_rows[[module]] <- head(module_rows, 3L)
            }
            plot_df <- do.call(rbind, plot_rows)
            if (nrow(plot_df) > 0L) {
                plot_df$label <- paste0(
                    plot_df$module, ": ", plot_df$pathway
                )
                plot_df$label <- ifelse(
                    nchar(plot_df$label) > 80L,
                    paste0(substr(plot_df$label, 1L, 77L), "..."),
                    plot_df$label
                )
                plot_df$minus_log10_padj <- -log10(
                    pmax(plot_df$padj_module_collection, .Machine$double.xmin)
                )
                module_pathway_plot <- ggplot(
                    plot_df,
                    aes(
                        x = minus_log10_padj,
                        y = reorder(label, minus_log10_padj),
                        size = overlap,
                        color = collection
                    )
                ) +
                    geom_point(alpha = 0.9) +
                    labs(
                        x = "-log10(module and collection-specific BH FDR)",
                        y = NULL,
                        size = "Overlap genes",
                        color = "Collection",
                        title = "Pathway overlap of GDM placental modules"
                    ) +
                    theme_classic(base_size = 9) +
                    theme(
                        axis.text.y = element_text(size = 7.5),
                        plot.title = element_text(face = "bold")
                    )
                ggsave(
                    file.path(figures_dir, "gdm_modules_pathways.png"),
                    module_pathway_plot,
                    width = 9.4,
                    height = max(5.0, 0.26 * nrow(plot_df) + 2.0),
                    dpi = 300,
                    device = grDevices::png,
                    bg = "white"
                )
            }
        }
    }
    wgcna_status <- "completed"
}, error = function(error) {
    wgcna_status <<- "failed"
    wgcna_error <<- conditionMessage(error)
    message("WGCNA failed: ", wgcna_error)
})

if (!nrow(module_gene_table)) {
    module_gene_table <- data.frame(
        gene_symbol = character(),
        module = character(),
        module_numeric_label = integer(),
        module_color = character(),
        k_total = numeric(),
        k_within = numeric(),
        k_out = numeric(),
        kME = numeric(),
        hub_score = numeric(),
        hub_rank_within_module = integer()
    )
}
if (!nrow(module_table)) {
    module_table <- data.frame(
        module = character(),
        numeric_label = integer(),
        module_color = character(),
        module_size = integer(),
        gdm_eigengene_r = numeric(),
        pearson_p = numeric(),
        pearson_fdr = numeric(),
        permutation_p = numeric(),
        permutation_fdr = numeric(),
        stability_median_r = numeric(),
        stability_q05_r = numeric(),
        stability_fraction_r_ge_0.8 = numeric(),
        stable_eigengene = logical(),
        candidate_module = logical()
    )
}
if (!nrow(module_pathway_table)) {
    module_pathway_table <- data.frame(
        pathway = character(),
        pval = numeric(),
        padj = numeric(),
        overlap = integer(),
        size = integer(),
        overlap_genes = character(),
        module = character(),
        collection = character(),
        module_size = integer(),
        padj_module_collection = numeric()
    )
    write_table(
        module_pathway_table,
        file.path(results_dir, "gdm_modules_pathways.csv")
    )
    write_table(
        module_pathway_table,
        file.path(results_dir, "gdm_modules_pathways_significant.csv")
    )
}

primary_de$wgcna_module <- module_gene_table$module[
    match(primary_de$gene_symbol, module_gene_table$gene_symbol)
]
primary_de$wgcna_module_color <- module_gene_table$module_color[
    match(primary_de$gene_symbol, module_gene_table$gene_symbol)
]
candidate_module_names <- if (nrow(module_table) > 0L) {
    module_table$module[module_table$candidate_module]
} else {
    character()
}
primary_de$in_candidate_module <- (
    !is.na(primary_de$wgcna_module) &
        primary_de$wgcna_module %in% candidate_module_names
)
primary_de <- primary_de[order(
    primary_de$FDR,
    -abs(primary_de$log2FC),
    primary_de$gene_symbol
), , drop = FALSE]
write_table(
    primary_de,
    file.path(results_dir, "gdm_de_results.csv")
)
write_table(
    primary_de[primary_de$significant_main, , drop = FALSE],
    file.path(results_dir, "gdm_de_main_significant.csv")
)
write_table(
    primary_de[primary_de$significant_sensitivity, , drop = FALSE],
    file.path(results_dir, "gdm_de_sensitivity_significant.csv")
)

shortlist <- primary_de[primary_de$significant_main, , drop = FALSE]
shortlist$evidence_stage <- rep(
    "discovery_only_not_external_locked",
    nrow(shortlist)
)
shortlist <- shortlist[order(shortlist$FDR, -abs(shortlist$log2FC)), ]
write_table(
    shortlist,
    file.path(results_dir, "gdm_discovery_candidate_shortlist.csv")
)

wgcna_summary <- data.frame(
    metric = c(
        "wgcna_status",
        "wgcna_error",
        "genes_entered_wgcna",
        "soft_power",
        "soft_power_reason",
        "scale_free_criterion_met",
        "scale_free_r2_at_selected_power",
        "modules_non_grey",
        "candidate_modules",
        "stable_eigengene_modules"
    ),
    value = c(
        wgcna_status,
        ifelse(is.na(wgcna_error), "", wgcna_error),
        if (exists("dat_expr")) ncol(dat_expr) else 0,
        if (exists("soft_power")) soft_power else NA,
        if (exists("soft_power_reason")) soft_power_reason else "",
        if (exists("scale_free_criterion_met")) {
            scale_free_criterion_met
        } else {
            NA
        },
        if (nrow(soft_threshold_table) > 0L) {
            soft_threshold_table$SFT.R.sq[
                soft_threshold_table$selected_power
            ][1L]
        } else {
            NA_real_
        },
        nrow(module_table),
        sum(module_table$candidate_module),
        sum(module_table$stable_eigengene)
    ),
    stringsAsFactors = FALSE
)
write_table(
    wgcna_summary,
    file.path(results_dir, "gdm_wgcna_summary.csv")
)

message("Writing the reproducible run manifest...")
manifest_rows <- list()
add_manifest_row <- function(category, item, path = "", value = "", hash = "") {
    manifest_rows[[length(manifest_rows) + 1L]] <<- data.frame(
        category = category,
        item = item,
        path = path,
        value = as.character(value),
        sha256 = hash,
        stringsAsFactors = FALSE
    )
}
for (input_path in required_inputs) {
    add_manifest_row(
        "input",
        basename(input_path),
        input_path,
        file.info(input_path)$size,
        hash_sha256(input_path)
    )
}
add_manifest_row("software", "R", value = R.version.string)
for (package in c(
    "limma", "fgsea", "WGCNA", "ggplot2", "ggrepel",
    "matrixStats", "digest"
)) {
    add_manifest_row(
        "software",
        package,
        value = package_version_or_na(package)
    )
}
add_manifest_row("parameter", "seed", value = seed)
add_manifest_row("parameter", "contrast", value = "GDM - Control")
add_manifest_row("parameter", "primary_model", value = "~ group + age + bmi + batch")
add_manifest_row("parameter", "extended_model", value = "~ group + age + bmi + batch + gestational_week")
add_manifest_row("parameter", "main_FDR", value = "0.05")
add_manifest_row("parameter", "main_abs_log2FC", value = "0.5")
add_manifest_row("parameter", "sensitivity_abs_log2FC", value = "1.0")
add_manifest_row("parameter", "fgsea_minSize", value = "15")
add_manifest_row("parameter", "fgsea_maxSize", value = "500")
add_manifest_row("parameter", "fgsea_nPermSimple", value = "10000")
add_manifest_row(
    "parameter",
    "consensus_duplicate_correlation",
    value = consensus_correlation
)
for (row_index in seq_len(nrow(wgcna_parameters))) {
    add_manifest_row(
        "parameter",
        wgcna_parameters$parameter[row_index],
        value = wgcna_parameters$value[row_index]
    )
}

output_paths <- c(
    file.path(results_dir, "gdm_m1_input_audit.csv"),
    file.path(results_dir, "gdm_primary_sample_manifest.csv"),
    file.path(results_dir, "gdm_gene_mapping_summary.csv"),
    file.path(results_dir, "gdm_gene_collapse_audit.csv"),
    file.path(results_dir, "gdm_de_results.csv"),
    file.path(results_dir, "gdm_de_main_significant.csv"),
    file.path(results_dir, "gdm_de_sensitivity_significant.csv"),
    file.path(results_dir, "gdm_de_summary.csv"),
    file.path(results_dir, "gdm_de_model_sensitivity.csv"),
    file.path(results_dir, "gdm_de_model_comparison.csv"),
    file.path(results_dir, "gdm_pathways.csv"),
    file.path(results_dir, "gdm_pathways_significant.csv"),
    file.path(results_dir, "gdm_wgcna_soft_thresholds.csv"),
    file.path(results_dir, "gdm_wgcna_modules.csv"),
    file.path(results_dir, "gdm_wgcna_module_genes.csv"),
    file.path(results_dir, "gdm_modules_pathways.csv"),
    file.path(results_dir, "gdm_modules_pathways_significant.csv"),
    file.path(results_dir, "gdm_wgcna_summary.csv"),
    file.path(results_dir, "gdm_discovery_candidate_shortlist.csv"),
    file.path(figures_dir, "gdm_de_volcano.png"),
    file.path(figures_dir, "gdm_de_ma.png"),
    file.path(figures_dir, "gdm_pathways.png"),
    file.path(figures_dir, "gdm_wgcna_soft_threshold.png"),
    file.path(figures_dir, "gdm_wgcna_dendrogram.png"),
    file.path(figures_dir, "gdm_wgcna_module_trait.png"),
    file.path(figures_dir, "gdm_modules_pathways.png"),
    gene_matrix_path
)
for (output_path in output_paths[file.exists(output_paths)]) {
    add_manifest_row(
        "output",
        basename(output_path),
        output_path,
        file.info(output_path)$size,
        hash_sha256(output_path)
    )
}
run_manifest <- do.call(rbind, manifest_rows)
write_table(
    run_manifest,
    file.path(results_dir, "week8_run_manifest.csv")
)

message("Week 8 GDM discovery analysis completed.")
message("DE genes at main threshold: ", sum(primary_de$significant_main))
message(
    "DE genes at sensitivity threshold: ",
    sum(primary_de$significant_sensitivity)
)
message("WGCNA status: ", wgcna_status)
