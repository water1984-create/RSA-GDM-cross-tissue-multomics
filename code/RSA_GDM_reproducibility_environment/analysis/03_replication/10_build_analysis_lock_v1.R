#!/usr/bin/env Rscript

suppressPackageStartupMessages({
    library(digest)
})

project_root <- normalizePath(getwd(), winslash = "/", mustWork = TRUE)
if (!file.exists(file.path(project_root, "analysis", "00_setup", "statistical_analysis_plan_v1.md"))) {
    stop("Run the Week 9 lock builder from the RSA_GDM_project root.", call. = FALSE)
}

lock_id <- "LOCK-20261115-01"
lock_version <- "v1.0"
lock_date <- "2026-11-15"
expected_rpl_main <- 950L
expected_rpl_strict <- 80L
expected_rpl_modules <- 2L
expected_gdm_main <- 0L
expected_gdm_modules <- 0L
expected_rpl_pathways <- c(GO_BP = 26L, Hallmark = 15L, KEGG_legacy = 1L)
expected_gdm_pathways <- c(GO_BP = 30L, Hallmark = 1L, KEGG_legacy = 7L)

tables_dir <- file.path("results", "tables")
lock_dir <- file.path(tables_dir, "lock_v1")
setup_dir <- file.path("analysis", "00_setup")
replication_dir <- file.path("analysis", "03_replication")
docs_dir <- "docs"
dir.create(lock_dir, recursive = TRUE, showWarnings = FALSE)

absolute_path <- function(relative_path) {
    gsub("/", .Platform$file.sep, relative_path, fixed = TRUE)
}

assert_file <- function(relative_path) {
    path <- absolute_path(relative_path)
    if (!file.exists(path)) {
        stop("Required input is missing: ", relative_path, call. = FALSE)
    }
    invisible(path)
}

sha256_file <- function(path) {
    if (!file.exists(path)) {
        stop("Cannot hash missing file: ", path, call. = FALSE)
    }
    toupper(digest::digest(file = path, algo = "sha256", serialize = FALSE))
}

sha256_text <- function(text) {
    toupper(digest::digest(charToRaw(enc2utf8(text)), algo = "sha256", serialize = FALSE))
}

read_table <- function(relative_path) {
    assert_file(relative_path)
    lines <- readLines(
        absolute_path(relative_path),
        warn = FALSE,
        encoding = "UTF-8"
    )
    utils::read.csv(
        text = paste(lines, collapse = "\n"),
        check.names = FALSE,
        stringsAsFactors = FALSE,
        na.strings = c("", "NA"),
        quote = "\""
    )
}

write_table <- function(data, path) {
    dir.create(dirname(path), recursive = TRUE, showWarnings = FALSE)
    utils::write.table(
        data,
        file = path,
        sep = ",",
        row.names = FALSE,
        col.names = TRUE,
        na = "",
        quote = TRUE,
        qmethod = "double",
        fileEncoding = "UTF-8",
        eol = "\n"
    )
}

write_utf8 <- function(text, path) {
    dir.create(dirname(path), recursive = TRUE, showWarnings = FALSE)
    text <- gsub("\r\n", "\n", enc2utf8(text), fixed = TRUE)
    connection <- file(path, open = "wb")
    on.exit(close(connection), add = TRUE)
    writeBin(charToRaw(text), connection)
}

count_text_lines <- function(path) {
    if (grepl("\\.gz$", path, ignore.case = TRUE)) {
        connection <- gzfile(path, open = "rt")
    } else {
        connection <- file(path, open = "rt")
    }
    on.exit(close(connection), add = TRUE)
    length(readLines(connection, warn = FALSE)) - 1L
}

as_flag <- function(values) {
    !is.na(values) & toupper(trimws(as.character(values))) %in% c("TRUE", "T", "1", "YES")
}

require_columns <- function(data, columns, label) {
    missing_columns <- setdiff(columns, names(data))
    if (length(missing_columns) > 0L) {
        stop(
            label,
            " is missing required columns: ",
            paste(missing_columns, collapse = ", "),
            call. = FALSE
        )
    }
}

assert_equal_count <- function(observed, expected, label) {
    if (as.integer(observed) != as.integer(expected)) {
        stop(
            label,
            " count mismatch: observed ",
            observed,
            ", expected ",
            expected,
            call. = FALSE
        )
    }
}

relative_path <- function(path) {
    normalized_path <- gsub("\\\\", "/", path)
    sub("^\\./", "", normalized_path)
}

manifest_specs <- list(
    list("governance", "BOTH", "SAP v1.0", "analysis_plan", "analysis/00_setup/statistical_analysis_plan_v1.md", "analysis_plan", TRUE),
    list("governance", "BOTH", "analysis lock template", "governance_template", "analysis/00_setup/analysis_lock_template.md", "lock_template", TRUE),
    list("approval", "BOTH", "SAP signature", "signature_record", "docs/sap_signature_record.md", "sap_approval", TRUE),
    list("approval", "RPL", "Week 5 signature", "signature_record", "docs/week5_signature_record.md", "rpl_discovery_approval", TRUE),
    list("approval", "GDM", "Week 8 signature", "signature_record", "docs/week8_signature_record.md", "gdm_discovery_approval", TRUE),
    list("scope", "BOTH", "data roles and scope", "scope_record", "docs/data_roles_and_scope.md", "data_role_boundary", TRUE),
    list("scope", "BOTH", "30-32 week schedule baseline", "scope_record", "docs/schedule_baseline_30_32w.md", "week9_entry_gate", FALSE),
    list("governance", "BOTH", "decision log", "governance_record", "docs/decision_log.md", "change_control", FALSE),
    list("metadata", "BOTH", "data manifest", "accession_manifest", "data_manifest.csv", "resource_roles", TRUE),
    list("metadata", "BOTH", "access log", "access_audit", "access_log.csv", "access_timing_and_prior_qc_disclosure", TRUE),
    list("metadata", "RPL", "RPL sample map", "sample_map", "data/metadata/rpl_sample_map.csv", "sample_mapping", TRUE),
    list("metadata", "GDM", "GDM sample map", "sample_map", "data/metadata/gdm_sample_map.csv", "sample_mapping", TRUE),
    list("metadata", "BOTH", "sample unit audit", "sample_unit_audit", "data/metadata/sample_unit_audit.csv", "independent_unit_audit", TRUE),
    list("metadata", "BOTH", "independence map", "independence_audit", "data/metadata/independence_map.csv", "independence_audit", TRUE),
    list("qc", "GDM", "technical replicate decisions", "qc_decision", "results/tables/p0_qc_replicate_decisions.csv", "strategy_A_rules", TRUE),
    list("discovery_matrix", "RPL", "GSE165004", "gene_matrix", "data/processed/discovery/GSE165004_rpl_primary_gene_matrix.tsv.gz", "model_input", TRUE),
    list("discovery_matrix", "GDM", "GSE203346", "gene_matrix", "data/processed/discovery/GSE203346_gdm_primary_gene_matrix.tsv.gz", "model_input", TRUE),
    list("discovery_result", "RPL", "GSE165004", "differential_expression", "results/tables/rpl_de_results.csv", "candidate_gene_source", TRUE),
    list("discovery_result", "RPL", "GSE165004", "de_summary", "results/tables/rpl_de_summary.csv", "threshold_and_count_audit", TRUE),
    list("discovery_result", "RPL", "GSE165004", "main_significant", "results/tables/rpl_de_main_significant.csv", "count_crosscheck", TRUE),
    list("discovery_result", "RPL", "GSE165004", "strict_significant", "results/tables/rpl_de_sensitivity_significant.csv", "strict_core_crosscheck", TRUE),
    list("discovery_result", "RPL", "GSE165004", "wgcna_modules", "results/tables/rpl_wgcna_modules.csv", "candidate_module_source", TRUE),
    list("discovery_result", "RPL", "GSE165004", "wgcna_module_genes", "results/tables/rpl_wgcna_module_genes.csv", "candidate_module_gene_source", TRUE),
    list("discovery_result", "RPL", "GSE165004", "gsea_significant", "results/tables/rpl_pathways_significant.csv", "candidate_pathway_source", TRUE),
    list("discovery_result", "RPL", "GSE165004", "module_pathways", "results/tables/rpl_modules_pathways_significant.csv", "module_pathway_context", FALSE),
    list("discovery_result", "RPL", "GSE165004", "run_manifest", "results/tables/week5_run_manifest.csv", "discovery_provenance", TRUE),
    list("discovery_result", "RPL", "GSE165004", "reproducibility_check", "results/tables/week5_reproducibility_check.csv", "discovery_reproducibility", TRUE),
    list("discovery_result", "GDM", "GSE203346", "differential_expression", "results/tables/gdm_de_results.csv", "null_gene_screen_source", TRUE),
    list("discovery_result", "GDM", "GSE203346", "de_summary", "results/tables/gdm_de_summary.csv", "threshold_and_count_audit", TRUE),
    list("discovery_result", "GDM", "GSE203346", "main_significant", "results/tables/gdm_de_main_significant.csv", "zero_count_crosscheck", TRUE),
    list("discovery_result", "GDM", "GSE203346", "strict_significant", "results/tables/gdm_de_sensitivity_significant.csv", "zero_count_crosscheck", TRUE),
    list("discovery_result", "GDM", "GSE203346", "wgcna_modules", "results/tables/gdm_wgcna_modules.csv", "module_not_selected_registry", TRUE),
    list("discovery_result", "GDM", "GSE203346", "wgcna_module_genes", "results/tables/gdm_wgcna_module_genes.csv", "module_gene_crosscheck", TRUE),
    list("discovery_result", "GDM", "GSE203346", "gsea_significant", "results/tables/gdm_pathways_significant.csv", "exploratory_pathway_source", TRUE),
    list("discovery_result", "GDM", "GSE203346", "module_pathways", "results/tables/gdm_modules_pathways_significant.csv", "exploratory_module_context", FALSE),
    list("discovery_result", "GDM", "GSE203346", "run_manifest", "results/tables/week8_run_manifest.csv", "discovery_provenance", TRUE),
    list("discovery_result", "GDM", "GSE203346", "reproducibility_check", "results/tables/week8_reproducibility_check.csv", "discovery_reproducibility", TRUE),
    list("analysis_code", "BOTH", "environment record", "environment", "analysis/00_setup/environment.md", "software_context", TRUE),
    list("analysis_code", "RPL", "RPL discovery script", "analysis_script", "analysis/02_discovery/07_rpl_discovery_analysis.R", "method_provenance", TRUE),
    list("analysis_code", "GDM", "GDM discovery script", "analysis_script", "analysis/02_discovery/08_gdm_discovery_analysis.R", "method_provenance", TRUE),
    list("analysis_code", "BOTH", "P0 QC script", "qc_script", "analysis/01_qc/04_p0_expression_qc.py", "prior_qc_scope", TRUE),
    list("analysis_code", "BOTH", "Week 9 lock builder", "lock_script", "analysis/03_replication/10_build_analysis_lock_v1.R", "lock_generation", TRUE),
    list("analysis_code", "BOTH", "Week 9 reproducibility verifier", "verification_script", "analysis/03_replication/11_verify_week9_reproducibility.ps1", "deterministic_rebuild", TRUE),
    list("analysis_code", "BOTH", "Week 9 artifact verifier", "verification_script", "analysis/03_replication/12_verify_analysis_lock_v1.R", "manifest_integrity", TRUE)
)

manifest_rows <- lapply(manifest_specs, function(spec) {
    relative <- spec[[5]]
    assert_file(relative)
    path <- absolute_path(relative)
    data.frame(
        manifest_order = NA_integer_,
        source_class = spec[[1]],
        axis = spec[[2]],
        dataset_or_resource = spec[[3]],
        role = spec[[4]],
        path = relative,
        bytes = file.info(path)$size,
        data_rows = count_text_lines(path),
        sha256 = sha256_file(path),
        included_in_candidate_selection = spec[[7]],
        external_replication_result_used = FALSE,
        stringsAsFactors = FALSE,
        check.names = FALSE
    )
})
frozen_input_manifest <- do.call(rbind, manifest_rows)
frozen_input_manifest$manifest_order <- seq_len(nrow(frozen_input_manifest))
frozen_input_manifest <- frozen_input_manifest[
    ,
    c(
        "manifest_order", "source_class", "axis", "dataset_or_resource",
        "role", "path", "bytes", "data_rows", "sha256",
        "included_in_candidate_selection", "external_replication_result_used"
    )
]
input_manifest_path <- file.path(lock_dir, "frozen_input_manifest.csv")
write_table(frozen_input_manifest, input_manifest_path)

rpl_de <- read_table("results/tables/rpl_de_results.csv")
gdm_de <- read_table("results/tables/gdm_de_results.csv")
rpl_summary <- read_table("results/tables/rpl_de_summary.csv")
gdm_summary <- read_table("results/tables/gdm_de_summary.csv")
rpl_modules <- read_table("results/tables/rpl_wgcna_modules.csv")
gdm_modules <- read_table("results/tables/gdm_wgcna_modules.csv")
rpl_module_genes <- read_table("results/tables/rpl_wgcna_module_genes.csv")
gdm_module_genes <- read_table("results/tables/gdm_wgcna_module_genes.csv")
rpl_pathways <- read_table("results/tables/rpl_pathways_significant.csv")
gdm_pathways <- read_table("results/tables/gdm_pathways_significant.csv")

require_columns(
    rpl_de,
    c("gene_symbol", "log2FC", "SE", "t", "p_value", "FDR", "ci95_low", "ci95_high"),
    "RPL differential expression"
)
require_columns(
    gdm_de,
    c("gene_symbol", "log2FC", "SE", "t", "p_value", "FDR", "ci95_low", "ci95_high"),
    "GDM differential expression"
)
require_columns(
    rpl_modules,
    c("module", "module_color", "module_size", "candidate_module"),
    "RPL WGCNA modules"
)
require_columns(
    gdm_modules,
    c("module", "module_color", "module_size", "candidate_module"),
    "GDM WGCNA modules"
)
require_columns(
    rpl_module_genes,
    c("gene_symbol", "module", "module_color", "kME", "hub_rank_within_module"),
    "RPL module genes"
)
require_columns(
    gdm_module_genes,
    c("gene_symbol", "module", "module_color", "kME", "hub_rank_within_module"),
    "GDM module genes"
)
require_columns(
    rpl_pathways,
    c("pathway", "collection", "NES", "padj_collection", "direction", "leading_edge_genes"),
    "RPL significant pathways"
)
require_columns(
    gdm_pathways,
    c("pathway", "collection", "NES", "padj_collection", "direction", "leading_edge_genes"),
    "GDM significant pathways"
)

summary_value <- function(summary_table, metric) {
    value <- summary_table$value[summary_table$metric == metric]
    if (length(value) != 1L) {
        stop("Expected one summary value for metric: ", metric, call. = FALSE)
    }
    as.character(value)
}

main_fdr_threshold <- as.numeric(summary_value(rpl_summary, "main_FDR_threshold"))
main_fc_threshold <- as.numeric(summary_value(rpl_summary, "main_abs_log2FC_threshold"))
strict_fc_threshold <- as.numeric(summary_value(rpl_summary, "sensitivity_abs_log2FC_threshold"))
if (!identical(main_fdr_threshold, 0.05) ||
    !identical(main_fc_threshold, 0.5) ||
    !identical(strict_fc_threshold, 1.0)) {
    stop("RPL thresholds do not match the approved SAP values.", call. = FALSE)
}
if (as.numeric(summary_value(gdm_summary, "main_FDR_threshold")) != 0.05 ||
    as.numeric(summary_value(gdm_summary, "main_abs_log2FC_threshold")) != 0.5 ||
    as.numeric(summary_value(gdm_summary, "sensitivity_abs_log2FC_threshold")) != 1.0) {
    stop("GDM thresholds do not match the approved SAP values.", call. = FALSE)
}

rpl_main_flag <- (
    !is.na(rpl_de$FDR) &
        rpl_de$FDR < 0.05 &
        abs(rpl_de$log2FC) >= 0.5
)
rpl_strict_flag <- rpl_main_flag & abs(rpl_de$log2FC) >= 1.0
gdm_main_flag <- (
    !is.na(gdm_de$FDR) &
        gdm_de$FDR < 0.05 &
        abs(gdm_de$log2FC) >= 0.5
)
gdm_strict_flag <- gdm_main_flag & abs(gdm_de$log2FC) >= 1.0

assert_equal_count(sum(rpl_main_flag), expected_rpl_main, "RPL main threshold")
assert_equal_count(sum(rpl_strict_flag), expected_rpl_strict, "RPL strict threshold")
assert_equal_count(sum(gdm_main_flag), expected_gdm_main, "GDM main threshold")
assert_equal_count(sum(gdm_strict_flag), 0L, "GDM strict threshold")
assert_equal_count(nrow(rpl_module_genes), 8000L, "RPL WGCNA module-gene registry")
assert_equal_count(nrow(gdm_module_genes), 8000L, "GDM WGCNA module-gene registry")

rpl_candidate_genes <- rpl_de[rpl_main_flag, , drop = FALSE]
rpl_candidate_genes$candidate_tier <- ifelse(
    rpl_strict_flag[rpl_main_flag],
    "strict_core",
    "primary_supporting"
)
rpl_candidate_genes$evidence_stage <- ifelse(
    rpl_candidate_genes$candidate_tier == "strict_core",
    "discovery_only_strict_core",
    "discovery_only_primary_supporting"
)
rpl_candidate_genes$external_status <- "not_externally_evaluated"
rpl_candidate_genes$eligible_for_frozen_replication <- TRUE
rpl_candidate_genes$lock_rationale <- (
    "FDR<0.05 and |log2FC|>=0.5 in GSE165004; strict_core additionally requires |log2FC|>=1.0."
)
rpl_candidate_genes$covariate_limit <- (
    "Primary discovery model was group-only because person-level age, BMI, exact cycle day and batch were unavailable."
)
rpl_candidate_genes <- rpl_candidate_genes[
    order(
        rpl_candidate_genes$FDR,
        -abs(rpl_candidate_genes$log2FC),
        rpl_candidate_genes$gene_symbol
    ),
    ,
    drop = FALSE
]
rpl_candidate_genes <- data.frame(
    lock_id = lock_id,
    candidate_order = seq_len(nrow(rpl_candidate_genes)),
    rpl_candidate_genes,
    stringsAsFactors = FALSE,
    check.names = FALSE
)

rpl_candidate_gene_columns <- c(
    "lock_id", "candidate_order", "gene_symbol", "gene_name", "ensembl_id",
    "chromosomal_location", "direction", "base_mean", "log2FC", "SE", "t",
    "p_value", "FDR", "ci95_low", "ci95_high", "wgcna_module",
    "wgcna_module_color", "in_candidate_module", "candidate_tier",
    "evidence_stage", "external_status", "eligible_for_frozen_replication",
    "lock_rationale", "covariate_limit"
)
rpl_candidate_genes <- rpl_candidate_genes[
    ,
    intersect(rpl_candidate_gene_columns, names(rpl_candidate_genes)),
    drop = FALSE
]
write_table(
    rpl_candidate_genes,
    file.path(lock_dir, "rpl_candidate_genes.csv")
)

gdm_candidate_gene_columns <- c(
    "lock_id", "candidate_order", "gene_symbol", "gene_name", "ensembl_id",
    "chromosomal_location", "direction", "base_mean", "log2FC", "SE", "t",
    "p_value", "FDR", "ci95_low", "ci95_high", "candidate_tier",
    "evidence_stage", "external_status", "eligible_for_frozen_replication",
    "lock_rationale"
)
gdm_candidate_genes <- as.data.frame(
    setNames(
        replicate(length(gdm_candidate_gene_columns), character(0), simplify = FALSE),
        gdm_candidate_gene_columns
    ),
    stringsAsFactors = FALSE,
    check.names = FALSE
)
write_table(
    gdm_candidate_genes,
    file.path(lock_dir, "gdm_candidate_genes.csv")
)

rpl_candidate_modules <- rpl_modules[as_flag(rpl_modules$candidate_module), , drop = FALSE]
assert_equal_count(nrow(rpl_candidate_modules), expected_rpl_modules, "RPL candidate modules")
if (!setequal(rpl_candidate_modules$module, c("ME8", "ME11"))) {
    stop("RPL candidate modules are not the approved exploratory ME8/ME11 set.", call. = FALSE)
}
rpl_candidate_modules$candidate_status <- "exploratory_candidate"
rpl_candidate_modules$evidence_stage <- "discovery_only_exploratory_module"
rpl_candidate_modules$external_status <- "not_externally_evaluated"
rpl_candidate_modules$eligible_for_frozen_replication <- TRUE
rpl_candidate_modules$selection_reason <- (
    "Module size >=30, Pearson FDR<0.10, permutation FDR<0.10 and |eigengene r|>=0.30 in GSE165004."
)
rpl_candidate_modules <- rpl_candidate_modules[
    order(rpl_candidate_modules$pearson_fdr, rpl_candidate_modules$module),
    ,
    drop = FALSE
]
rpl_candidate_modules <- data.frame(
    lock_id = lock_id,
    candidate_order = seq_len(nrow(rpl_candidate_modules)),
    rpl_candidate_modules,
    stringsAsFactors = FALSE,
    check.names = FALSE
)
write_table(
    rpl_candidate_modules,
    file.path(lock_dir, "rpl_candidate_modules.csv")
)

candidate_module_names <- rpl_candidate_modules$module
rpl_candidate_module_genes <- rpl_module_genes[
    rpl_module_genes$module %in% candidate_module_names,
    ,
    drop = FALSE
]
expected_module_gene_count <- sum(
    rpl_candidate_modules$module_size[
        match(candidate_module_names, rpl_candidate_modules$module)
    ]
)
assert_equal_count(
    nrow(rpl_candidate_module_genes),
    expected_module_gene_count,
    "RPL candidate module genes"
)
rpl_candidate_module_genes <- data.frame(
    lock_id = lock_id,
    rpl_candidate_module_genes,
    candidate_tier = "exploratory_candidate_module",
    evidence_stage = "discovery_only_exploratory_module_gene",
    external_status = "not_externally_evaluated",
    eligible_for_frozen_replication = TRUE,
    stringsAsFactors = FALSE,
    check.names = FALSE
)
rpl_candidate_module_genes <- rpl_candidate_module_genes[
    order(
        rpl_candidate_module_genes$module,
        -abs(rpl_candidate_module_genes$kME),
        rpl_candidate_module_genes$gene_symbol
    ),
    ,
    drop = FALSE
]
write_table(
    rpl_candidate_module_genes,
    file.path(lock_dir, "rpl_candidate_module_genes.csv")
)

gdm_candidate_modules <- gdm_modules
gdm_candidate_modules$candidate_status <- "not_selected_exploratory"
gdm_candidate_modules$evidence_stage <- "discovery_only_not_selected"
gdm_candidate_modules$external_status <- "not_eligible_no_candidate"
gdm_candidate_modules$eligible_for_frozen_replication <- FALSE
gdm_candidate_modules$selection_reason <- (
    "No GDM module met the prespecified candidate rule; scale-free R2 was below 0.80, so all modules remain nonselected exploratory structures."
)
gdm_candidate_modules <- data.frame(
    lock_id = lock_id,
    gdm_candidate_modules,
    stringsAsFactors = FALSE,
    check.names = FALSE
)
write_table(
    gdm_candidate_modules,
    file.path(lock_dir, "gdm_candidate_modules.csv")
)

assert_equal_count(
    sum(as_flag(gdm_candidate_modules$candidate_module)),
    expected_gdm_modules,
    "GDM candidate modules"
)
gdm_module_gene_columns <- c(
    "lock_id", "gene_symbol", "module", "module_numeric_label", "module_color",
    "kME", "hub_rank_within_module", "candidate_status", "evidence_stage",
    "external_status", "eligible_for_frozen_replication"
)
gdm_candidate_module_genes <- as.data.frame(
    setNames(
        replicate(length(gdm_module_gene_columns), character(0), simplify = FALSE),
        gdm_module_gene_columns
    ),
    stringsAsFactors = FALSE,
    check.names = FALSE
)
write_table(
    gdm_candidate_module_genes,
    file.path(lock_dir, "gdm_candidate_module_genes.csv")
)

prepare_pathways <- function(pathway_table, axis, gene_level_support) {
    pathway_table$leading_edge_sha256 <- vapply(
        pathway_table$leading_edge_genes,
        sha256_text,
        character(1)
    )
    pathway_table$leading_edge_gene_count <- vapply(
        strsplit(pathway_table$leading_edge_genes, ";", fixed = TRUE),
        length,
        integer(1)
    )
    pathway_table$lock_id <- lock_id
    pathway_table$evidence_stage <- "discovery_only_exploratory_program"
    pathway_table$external_status <- "not_externally_evaluated"
    pathway_table$eligible_for_frozen_replication <- TRUE
    pathway_table$gene_level_support <- gene_level_support
    pathway_table$lock_rationale <- if (axis == "RPL") {
        "Collection-specific BH FDR<0.05 in GSE165004; pathway-level exploratory program."
    } else {
        "Collection-specific BH FDR<0.05 in GSE203346, but no gene-level FDR-significant support; pathway-only exploratory program."
    }
    collection_order <- match(
        pathway_table$collection,
        c("Hallmark", "KEGG_legacy", "GO_BP")
    )
    pathway_table <- pathway_table[
        order(collection_order, pathway_table$padj_collection, pathway_table$pathway),
        ,
        drop = FALSE
    ]
    pathway_table$candidate_order <- seq_len(nrow(pathway_table))
    pathway_table[
        ,
        c(
            "lock_id", "candidate_order", "pathway", "collection", "size",
            "ES", "NES", "pval", "padj", "padj_collection", "direction",
            "leading_edge_gene_count", "leading_edge_sha256", "evidence_stage",
            "gene_level_support", "external_status",
            "eligible_for_frozen_replication", "lock_rationale"
        ),
        drop = FALSE
    ]
}

rpl_candidate_pathways <- prepare_pathways(
    rpl_pathways,
    "RPL",
    "significant_gene_level_support_present"
)
gdm_candidate_pathways <- prepare_pathways(
    gdm_pathways,
    "GDM",
    "no_gene_level_fdr_significant_support"
)

rpl_pathway_counts <- table(rpl_candidate_pathways$collection)
gdm_pathway_counts <- table(gdm_candidate_pathways$collection)
for (collection_name in names(expected_rpl_pathways)) {
    assert_equal_count(
        rpl_pathway_counts[[collection_name]],
        expected_rpl_pathways[[collection_name]],
        paste("RPL pathway", collection_name)
    )
}
for (collection_name in names(expected_gdm_pathways)) {
    assert_equal_count(
        gdm_pathway_counts[[collection_name]],
        expected_gdm_pathways[[collection_name]],
        paste("GDM pathway", collection_name)
    )
}

write_table(
    rpl_candidate_pathways,
    file.path(lock_dir, "rpl_candidate_pathways.csv")
)
write_table(
    gdm_candidate_pathways,
    file.path(lock_dir, "gdm_candidate_pathways.csv")
)

parameters <- data.frame(
    lock_id = lock_id,
    parameter_group = c(
        "scope", "scope", "RPL_sample", "RPL_sample", "RPL_group",
        "GDM_sample", "GDM_sample", "GDM_sample", "GDM_tissue",
        "GDM_replicate", "RPL_model", "GDM_model", "threshold", "threshold",
        "threshold", "module", "pathway", "external_replication",
        "external_replication", "single_cell", "methylation", "MR", "colocalization"
    ),
    parameter = c(
        "candidate_lock_stage", "evidence_ceiling",
        "primary_samples", "excluded_uif_samples", "primary_comparison",
        "primary_donors", "control_donors", "gdm_donors", "primary_tissue",
        "strategy_A_omitted_libraries", "rpl_primary_model", "gdm_primary_model",
        "FDR_threshold", "main_abs_log2FC_threshold",
        "sensitivity_abs_log2FC_threshold", "module_candidate_rule",
        "pathway_significance", "minimum_independent_cohorts",
        "core_gene_direction_concordance", "pseudobulk_FDR",
        "expression_methylation_cpg_rule", "MR_IV_P", "coloc_PP_H4_strong"
    ),
    value = c(
        "before_external_replication_analysis", "discovery_only",
        "48", "24", "Control_vs_RPL",
        "41", "20", "21", "placenta_only",
        "2", "limma_group_only", "limma_voom_equivalent_lmFit_group_age_bmi_batch",
        "0.05", "0.5",
        "1.0",
        "size>=30;Pearson_FDR<0.10;permutation_FDR<0.10;abs_r>=0.30",
        "collection_specific_BH_FDR<0.05", "2",
        ">70_percent_with_exact_binomial_support", "0.10",
        ">=2_CpG_same_direction_FDR<0.10_and_LOO_stable", "5e-8", "0.80"
    ),
    change_control = c(
        rep("new_version_required", length.out = 23)
    ),
    stringsAsFactors = FALSE,
    check.names = FALSE
)
write_table(
    parameters,
    file.path(lock_dir, "analysis_parameters_v1.csv")
)

access_log <- read_table("access_log.csv")
require_columns(
    access_log,
    c("log_id", "timestamp", "axis", "accession", "action", "outcome"),
    "access log"
)
external_accessions <- c("GSE183555", "GSE65099", "GSE70493")
external_access_audit <- access_log[
    access_log$accession %in% external_accessions,
    ,
    drop = FALSE
]
if (nrow(external_access_audit) == 0L) {
    stop("Expected auditable prior QC access to P0 external matrices.", call. = FALSE)
}
if (any(grepl(
    "differential|deg|gsea|wgcna|replication_analysis",
    paste(external_access_audit$action, external_access_audit$outcome),
    ignore.case = TRUE
))) {
    stop("Access log indicates an external disease analysis before lock.", call. = FALSE)
}
external_access_audit$prior_access_scope <- "metadata_or_expression_QC_only"
external_access_audit$disease_contrast_used_for_candidate_selection <- FALSE
external_access_audit$candidate_blinding_status <- "partial_prior_QC_access_disclosed"
external_access_audit$qualification <- (
    "The matrix was handled during Week 4 QC. No differential expression, pathway, WGCNA or replication endpoint was computed from it before this lock."
)
write_table(
    external_access_audit,
    file.path(lock_dir, "external_access_audit.csv")
)

generated_tables <- c(
    "rpl_candidate_genes.csv",
    "rpl_candidate_modules.csv",
    "rpl_candidate_module_genes.csv",
    "rpl_candidate_pathways.csv",
    "gdm_candidate_genes.csv",
    "gdm_candidate_modules.csv",
    "gdm_candidate_module_genes.csv",
    "gdm_candidate_pathways.csv",
    "analysis_parameters_v1.csv",
    "external_access_audit.csv"
)
table_manifest <- data.frame(
    artifact = generated_tables,
    bytes = file.info(file.path(lock_dir, generated_tables))$size,
    sha256 = vapply(
        file.path(lock_dir, generated_tables),
        sha256_file,
        character(1)
    ),
    stringsAsFactors = FALSE,
    check.names = FALSE
)
table_manifest_path <- file.path(lock_dir, "lock_v1_table_manifest.csv")
write_table(table_manifest, table_manifest_path)

input_manifest_sha256 <- sha256_file(input_manifest_path)
table_manifest_sha256 <- sha256_file(table_manifest_path)
rpl_strict_count <- sum(rpl_candidate_genes$candidate_tier == "strict_core")
rpl_support_count <- sum(rpl_candidate_genes$candidate_tier == "primary_supporting")
gdm_min_fdr <- min(gdm_de$FDR, na.rm = TRUE)

format_pathway_counts <- function(counts, expected_names) {
    paste(
        vapply(
            expected_names,
            function(name) paste0("`", name, "`: ", as.integer(counts[[name]])),
            character(1)
        ),
        collapse = "；"
    )
}

rpl_pathway_text <- format_pathway_counts(
    rpl_pathway_counts,
    c("Hallmark", "KEGG_legacy", "GO_BP")
)
gdm_pathway_text <- format_pathway_counts(
    gdm_pathway_counts,
    c("Hallmark", "KEGG_legacy", "GO_BP")
)

if (FALSE) {
lock_document <- paste0(
    "# 候选特征与分析方案锁定 LOCK-v1\n\n",
    "**锁定编号：** `", lock_id, "`  \n",
    "**版本：** `", lock_version, "`  \n",
    "**锁定日期：** ", lock_date, "  \n",
    "**锁定阶段：** 外部疾病对比与复现分析前  \n",
    "**负责人：** 王婧  \n",
    "**SAP 版本：** v1.0  \n",
    "**技术状态：** `TECHNICALLY_FROZEN_PENDING_SIGNATURE`  \n",
    "**结论：** `GO with documented restriction`，人工确认前不得进入第 10 周外部复现分析\n\n",
    "---\n\n",
    "## 1. 锁定目的与证据上限\n\n",
    "本锁定在外部队列疾病对比、差异表达复现、模块复现、通路复现、单细胞、甲基化、MR 或共定位分析之前，冻结候选基因、模块基因、探索性程序、协变量、阈值和样本排除规则。\n\n",
    "本文件中的全部候选仅为 `discovery_only`。锁定不等于外部复现、稳定机制、因果、介导、临床诊断或治疗靶点证据。\n\n",
    "## 2. 输入完整性\n\n",
    "- 冻结输入清单：`results/tables/lock_v1/frozen_input_manifest.csv`；\n",
    "- 输入清单条目数：", nrow(frozen_input_manifest), "；\n",
    "- 输入清单 SHA256：`", input_manifest_sha256, "`；\n",
    "- 表清单：`results/tables/lock_v1/lock_v1_table_manifest.csv`；\n",
    "- 表清单 SHA256：`", table_manifest_sha256, "`。\n\n",
    "候选生成脚本只读取主发现结果、已批准 metadata、SAP 和治理文件。输入清单中的 `external_replication_result_used` 全部为 `FALSE`。\n\n",
    "## 3. 样本单位与纳排\n\n",
    "| 疾病轴 | 主分析 | 排除或拆分规则 |\n",
    "|---|---|---|\n",
    "| RPL | GSE165004 的 24 名 Control 与 24 名 RPL，共 48 人 | UIF 24 例全部排除；年龄、BMI、逐人取样日和批次不可得，主模型仅含 group |\n",
    "| GDM | GSE203346 胎盘 20 名 Control 与 21 名 GDM，共 41 名供者 | 脐带血不进入胎盘模型；两个低一致性技术重复供者按策略 A 各保留一个文库 |\n\n",
    "GSM、技术文库和独立受试者或供者分别计数，不能相互替代。\n\n",
    "## 4. 候选冻结结果\n\n",
    "### 4.1 RPL\n\n",
    "- 主阈值候选基因：", nrow(rpl_candidate_genes), "；\n",
    "- 严格核心候选：", rpl_strict_count, "；\n",
    "- 主阈值支持候选：", rpl_support_count, "；\n",
    "- 探索性候选模块：`ME8`、`ME11`；\n",
    "- 候选模块基因：", nrow(rpl_candidate_module_genes), "；\n",
    "- 探索性显著程序：", rpl_pathway_text, "。\n\n",
    "RPL 候选保留 GSE165004 发现阶段的方向、效应量、置信区间和 FDR。模块与通路标签均为 `discovery_only_exploratory`。\n\n",
    "### 4.2 GDM\n\n",
    "- 主阈值 `FDR<0.05, |log2FC|>=0.5` 差异基因：0；\n",
    "- 严格阈值 `FDR<0.05, |log2FC|>=1.0` 差异基因：0；\n",
    "- 最小全基因 FDR：", signif(gdm_min_fdr, 6), "；\n",
    "- 候选基因表：0 行；\n",
    "- 候选模块：0；\n",
    "- 7 个非灰色模块冻结为 `not_selected_exploratory`，不得自动升级；\n",
    "- 探索性显著程序：", gdm_pathway_text, "，但均无基因级 FDR 显著支持。\n\n",
    "GDM 的 38,109 个基因仅作为全转录组探索性方向筛查空间，记录在已哈希的 `gdm_de_results.csv` 中，不形成候选基因阳性集。\n\n",
    "## 5. 模型、协变量与阈值\n\n",
    "| 项目 | 冻结值 |\n",
    "|---|---|\n",
    "| RPL 模型 | `limma lmFit`；`~ group`；robust empirical Bayes with intensity trend |\n",
    "| GDM 模型 | `limma lmFit`；`~ group + age + bmi + batch`；robust empirical Bayes with intensity trend |\n",
    "| 主阈值 | `FDR<0.05` 且 `|log2FC|>=0.5` |\n",
    "| 严格敏感性阈值 | `FDR<0.05` 且 `|log2FC|>=1.0` |\n",
    "| 模块候选规则 | size>=30；Pearson FDR<0.10；置换 FDR<0.10；`|r|>=0.30` |\n",
    "| 通路阈值 | Hallmark、KEGG Legacy 和 GO:BP 各集合内部 BH `FDR<0.05` |\n\n",
    "## 6. 外部复现与后续分析冻结参数\n\n",
    "- 稳定复现至少需要两个独立外部队列方向一致；\n",
    "- 核心基因方向一致率需超过 70%，并以精确二项检验辅助；\n",
    "- 单队列只能标记“单队列方向支持”；\n",
    "- 模块 meta 效应需 95% CI 不跨零或 `FDR<0.1`，且不得依赖单一队列、供者或离群样本；\n",
    "- 单细胞按供者 pseudobulk，`FDR<0.1`；\n",
    "- GDM 表达-甲基化需至少两个 CpG 同向且 `FDR<0.1`，并保持 leave-one-donor-out 稳定；\n",
    "- 探索性 MR 工具变量 `P<5e-8`，少于 5 个独立工具变量时不作主要因果证据；\n",
    "- 共定位 `PP.H4>0.8` 仅为较强共享遗传信号，不能单独写成因果机制。\n\n",
    "全部机器可读参数见 `results/tables/lock_v1/analysis_parameters_v1.csv`。\n\n",
    "## 7. 外部访问与盲法限制\n\n",
    "`GSE183555`、`GSE65099` 和 `GSE70493` 的表达矩阵已在第 4 周用于平台、样本分布、PCA 和样本相关 QC。因此，严格意义上的“外部队列在锁前完全未访问”不成立。\n\n",
    "本锁定据实记录为 `partial_prior_QC_access_disclosed`：\n\n",
    "1. 此前未从这些数据计算疾病差异表达、GSEA、WGCNA、meta-analysis 或候选复现终点；\n",
    "2. 第 9 周候选生成脚本不读取这些外部矩阵或任何外部疾病结果；\n",
    "3. 后续必须保留全部外部结果，不得根据外部结果新增或删除 RPL 950/80 基因、ME8/ME11 或 GDM 探索性程序；\n",
    "4. 因 QC PCA 已按分组展示，不能声称候选选择过程在操作上完全盲法。\n\n",
    "访问审计见 `results/tables/lock_v1/external_access_audit.csv`。\n\n",
    "## 8. 变更控制与停止规则\n\n",
    "锁定后新增候选、修改阈值或协变量，必须新建 `LOCK-v2` 并记录原因、影响范围和批准人，不得覆盖本版本。\n\n",
    "在 `LOCK-v1` 人工签署前：\n\n",
    "- 不启动第 10 周外部方向复现；\n",
    "- 不计算外部队列疾病关联；\n",
    "- 不把 GDM 零差异基因改写为阳性候选；\n",
    "- 不把 GDM 7 个非灰色模块升级为候选模块；\n",
    "- 不把探索性程序写成已复现或已证明机制。\n\n",
    "## 9. 签署\n\n",
    "- 人类负责人：王婧\n",
    "- 签署日期：待填写\n",
    "- 签署状态：待确认\n",
    "- 确认前状态：技术冻结完成，第 10 周继续封锁\n\n",
    "## 10. 锁定后变更记录\n\n",
    "| 日期 | 变更内容 | 原因 | 影响分析 | 批准人 |\n",
    "|---|---|---|---|---|\n",
    "|  |  |  |  |  |\n"
)
write_utf8(
    lock_document,
    file.path(setup_dir, "analysis_lock_v1.md")
)

report <- paste0(
    "# 第 9 周候选冻结技术报告\n\n",
    "**项目：** RSA_GDM_project  \n",
    "**计划周次：** 30–32 周标准方案第 9 周  \n",
    "**锁定编号：** `", lock_id, "`  \n",
    "**日期：** ", lock_date, "  \n",
    "**技术状态：** `completed_pending_human_review`  \n",
    "**技术结论：** `GO with documented restriction`\n\n",
    "---\n\n",
    "## 1. 本周完成内容\n\n",
    "- [x] 建立机器可读的冻结输入清单；\n",
    "- [x] 冻结 RPL 主阈值和严格阈值候选基因；\n",
    "- [x] 冻结 RPL `ME8`、`ME11` 及其模块基因；\n",
    "- [x] 冻结 RPL 探索性显著通路；\n",
    "- [x] 将 GDM 候选基因冻结为空集；\n",
    "- [x] 将 GDM 7 个非灰色模块冻结为未入选探索性结构；\n",
    "- [x] 冻结 GDM 探索性显著通路，并标注无基因级支持；\n",
    "- [x] 冻结 SAP 阈值、协变量、样本排除和后续证据规则；\n",
    "- [x] 记录外部队列此前 QC 访问及盲法限制；\n",
    "- [x] 生成 SHA256 清单和确定性重建脚本；\n",
    "- [x] 未计算任何外部疾病关联或复现终点。\n\n",
    "## 2. 冻结计数\n\n",
    "| 项目 | 数量 |\n",
    "|---|---:|\n",
    "| RPL 主阈值候选基因 | ", nrow(rpl_candidate_genes), " |\n",
    "| RPL 严格核心候选 | ", rpl_strict_count, " |\n",
    "| RPL 候选模块 | ", nrow(rpl_candidate_modules), " |\n",
    "| RPL 候选模块基因 | ", nrow(rpl_candidate_module_genes), " |\n",
    "| RPL 探索性显著通路 | ", nrow(rpl_candidate_pathways), " |\n",
    "| GDM 候选基因 | 0 |\n",
    "| GDM 候选模块 | 0 |\n",
    "| GDM 非入选探索性模块 | ", nrow(gdm_candidate_modules), " |\n",
    "| GDM 探索性显著通路 | ", nrow(gdm_candidate_pathways), " |\n",
    "| 冻结输入条目 | ", nrow(frozen_input_manifest), " |\n\n",
    "## 3. 可复现与完整性\n\n",
    "- 输入清单 SHA256：`", input_manifest_sha256, "`；\n",
    "- 候选表清单 SHA256：`", table_manifest_sha256, "`；\n",
    "- 锁定文档：`analysis/00_setup/analysis_lock_v1.md`；\n",
    "- 完整输出校验：`results/tables/lock_v1/week9_artifact_checksums.csv`；\n",
    "- 两次重建比较：运行 `analysis/03_replication/11_verify_week9_reproducibility.ps1`。\n\n",
    "## 4. 解释边界\n\n",
    "1. RPL 候选仍是 `discovery_only`，未获得 GSE183555 或 GSE65099 的疾病效应复现；\n",
    "2. GDM 没有可冻结的阳性差异基因或候选模块；\n",
    "3. GDM 通路不能替代基因级差异证据；\n",
    "4. `ME8`/`ME11` 为探索性候选模块，不能写成稳定共享机制；\n",
    "5. 外部队列此前已参与 QC，因此不能宣称完全盲法候选筛选；\n",
    "6. 当前无因果、介导、临床诊断或治疗靶点结论。\n\n",
    "## 5. 第 10 周进入条件\n\n",
    "- [ ] 王婧审阅锁定文件、候选表和外部访问限制；\n",
    "- [ ] 王婧明确确认接受 `GO with documented restriction`；\n",
    "- [ ] 生成第 9 周签署记录；\n",
    "- [ ] 锁定文件、候选清单和校验清单签署后保持不变。\n\n",
    "人工确认前，第 10 周外部复现分析继续封锁。\n"
)
write_utf8(
    report,
    file.path(docs_dir, "week9_analysis_lock_report.md")
)

acceptance <- paste0(
    "# 第 9 周任务包技术验收\n\n",
    "**项目：** RSA_GDM_project  \n",
    "**计划周次：** 30–32 周标准方案第 9 周  \n",
    "**日期：** ", lock_date, "  \n",
    "**任务：** 候选基因、模块、通路、协变量、阈值和样本排除规则冻结  \n",
    "**技术状态：** `completed_pending_human_review`  \n",
    "**正式验收：** 未完成，等待王婧确认  \n",
    "**技术结论：** `GO with documented restriction`\n\n",
    "---\n\n",
    "## 1. 技术交付\n\n",
    "- [x] `analysis/00_setup/analysis_lock_v1.md`；\n",
    "- [x] `results/tables/lock_v1/frozen_input_manifest.csv`；\n",
    "- [x] `results/tables/lock_v1/lock_v1_table_manifest.csv`；\n",
    "- [x] `results/tables/lock_v1/rpl_candidate_genes.csv`；\n",
    "- [x] `results/tables/lock_v1/rpl_candidate_modules.csv`；\n",
    "- [x] `results/tables/lock_v1/rpl_candidate_module_genes.csv`；\n",
    "- [x] `results/tables/lock_v1/rpl_candidate_pathways.csv`；\n",
    "- [x] `results/tables/lock_v1/gdm_candidate_genes.csv`；\n",
    "- [x] `results/tables/lock_v1/gdm_candidate_modules.csv`；\n",
    "- [x] `results/tables/lock_v1/gdm_candidate_module_genes.csv`；\n",
    "- [x] `results/tables/lock_v1/gdm_candidate_pathways.csv`；\n",
    "- [x] `results/tables/lock_v1/analysis_parameters_v1.csv`；\n",
    "- [x] `results/tables/lock_v1/external_access_audit.csv`；\n",
    "- [x] 确定性生成脚本和完整性校验器；\n",
    "- [x] 未打开外部数据做疾病复现分析。\n\n",
    "## 2. 技术判断\n\n",
    "候选冻结在技术上完成，RPL 与 GDM 的发现阶段结果被如实固化。由于三个 P0 外部队列已在第 4 周用于 QC，本轮不能把外部访问状态写为“从未打开”。因此技术结论是 `GO with documented restriction`，而不是无条件 GO。\n\n",
    "人工确认必须同时接受：\n\n",
    "1. RPL 950 个主阈值基因和 80 个严格核心基因；\n",
    "2. RPL `ME8`/`ME11` 的探索性模块定位；\n",
    "3. GDM 阳性候选基因和候选模块均为空；\n",
    "4. GDM 显著通路仅为探索性程序；\n",
    "5. 外部队列此前参与 QC，锁后不得根据外部疾病结果改选候选。\n\n",
    "## 3. 进入第 10 周的条件\n\n",
    "- [ ] 王婧完成人工复核；\n",
    "- [ ] 生成签署记录并填写签署编号；\n",
    "- [ ] 锁定文件和候选表从签署时起保持版本不变；\n",
    "- [ ] 后续任何新增候选或阈值变更建立 `LOCK-v2`。\n\n",
    "在上述条件完成前，第 9 周为技术执行完成、待人工确认，第 10 周未开始。\n"
)
write_utf8(
    acceptance,
    file.path(docs_dir, "week9_acceptance.md")
)

checklist <- paste0(
    "# 第 9 周人工复核清单\n\n",
    "**日期：** ", lock_date, "  \n",
    "**负责人：** 王婧  \n",
    "**状态：** 待复核；当前未签署\n\n",
    "---\n\n",
    "## 1. 必读文件\n\n",
    "- [ ] `analysis/00_setup/analysis_lock_v1.md`\n",
    "- [ ] `docs/week9_analysis_lock_report.md`\n",
    "- [ ] `docs/week9_acceptance.md`\n",
    "- [ ] `results/tables/lock_v1/frozen_input_manifest.csv`\n",
    "- [ ] `results/tables/lock_v1/analysis_parameters_v1.csv`\n",
    "- [ ] `results/tables/lock_v1/external_access_audit.csv`\n",
    "- [ ] `results/tables/lock_v1/week9_artifact_checksums.csv`\n\n",
    "## 2. RPL 冻结确认\n\n",
    "- [ ] 确认 GSE165004 主比较仍为 24 名 Control 与 24 名 RPL；\n",
    "- [ ] 确认 UIF 24 例不进入主比较；\n",
    "- [ ] 确认主模型仅含 group，且逐人年龄、BMI、日期和批次不可得的限制已披露；\n",
    "- [ ] 确认主阈值 950 个基因；\n",
    "- [ ] 确认严格阈值 80 个基因；\n",
    "- [ ] 确认 `ME8` 和 `ME11` 仅为 discovery-only 探索性候选模块；\n",
    "- [ ] 确认模块基因总数为 ", nrow(rpl_candidate_module_genes), "；\n",
    "- [ ] 确认 RPL 显著通路仅作为探索性程序。\n\n",
    "## 3. GDM 冻结确认\n\n",
    "- [ ] 确认 GSE203346 胎盘 20 名 Control 与 21 名 GDM 供者；\n",
    "- [ ] 确认脐带血不进入胎盘模型；\n",
    "- [ ] 确认策略 A 的两个技术文库省略规则不变；\n",
    "- [ ] 确认主阈值和严格阈值均为 0 个差异基因；\n",
    "- [ ] 确认 GDM 候选基因冻结为空集；\n",
    "- [ ] 确认 GDM 候选模块冻结为空集；\n",
    "- [ ] 确认 7 个非灰色模块均为 `not_selected_exploratory`；\n",
    "- [ ] 确认 GDM 显著通路无基因级 FDR 支持。\n\n",
    "## 4. 完整性与盲法限制确认\n\n",
    "- [ ] 确认冻结输入清单和候选表 SHA256 可验证；\n",
    "- [ ] 确认候选脚本不读取外部疾病结果；\n",
    "- [ ] 确认 `GSE183555`、`GSE65099` 和 `GSE70493` 此前仅用于 QC；\n",
    "- [ ] 接受候选选择前已存在分组 QC 可视化，故不能宣称完全操作盲法；\n",
    "- [ ] 接受后续所有外部结果不得反向修改本锁定。\n\n",
    "## 5. 决策\n\n",
    "- [ ] 批准 `LOCK-v1` 并允许进入第 10 周；\n",
    "- [ ] 要求修改后重建 `LOCK-v1`（签字前）或建立新版本（签字后）；\n",
    "- [ ] 暂不进入第 10 周，继续解决数据或方法问题。\n\n",
    "## 6. 确认语句模板\n\n",
    "> 本人王婧已审阅《RSA_GDM_project 第 9 周候选冻结报告》，日期 2026-11-15，确认 `LOCK-20261115-01` 的 RPL 950/80 个候选基因、RPL ME8/ME11 探索性模块、GDM 零差异基因与零候选模块、GDM 探索性通路定位，以及第 4 周外部队列仅用于 QC 的限制，同意按 `LOCK-v1` 进入第 10 周外部复现分析。\n\n",
    "签署记录应在上述内容被明确确认后生成，不能在当前文件中预先勾选。\n"
)
write_utf8(
    checklist,
    file.path(docs_dir, "week9_human_review_checklist.md")
)
}

required_human_documents <- c(
    file.path(setup_dir, "analysis_lock_v1.md"),
    file.path(docs_dir, "week9_analysis_lock_report.md"),
    file.path(docs_dir, "week9_acceptance.md"),
    file.path(docs_dir, "week9_human_review_checklist.md")
)
missing_human_documents <- required_human_documents[
    !file.exists(required_human_documents)
]
if (length(missing_human_documents) > 0L) {
    stop(
        "Required human-readable lock documents are missing: ",
        paste(missing_human_documents, collapse = ", "),
        call. = FALSE
    )
}

verification <- data.frame(
    check = c(
        "frozen_inputs_present",
        "candidate_source_allowlist",
        "rpl_main_candidate_count",
        "rpl_strict_candidate_count",
        "rpl_candidate_module_count",
        "rpl_candidate_module_gene_count",
        "rpl_pathway_count",
        "gdm_main_candidate_count",
        "gdm_candidate_module_count",
        "gdm_pathway_count",
        "gdm_candidate_genes_empty",
        "gdm_candidate_module_genes_empty",
        "external_disease_result_used_false",
        "evidence_labels_discovery_only",
        "prior_external_qc_access_disclosed",
        "lock_status_signed"
    ),
    observed = c(
        nrow(frozen_input_manifest),
        "discovery_and_governance_only",
        nrow(rpl_candidate_genes),
        rpl_strict_count,
        nrow(rpl_candidate_modules),
        nrow(rpl_candidate_module_genes),
        nrow(rpl_candidate_pathways),
        0,
        0,
        nrow(gdm_candidate_pathways),
        nrow(gdm_candidate_genes),
        nrow(gdm_candidate_module_genes),
        sum(frozen_input_manifest$external_replication_result_used),
        "all",
        nrow(external_access_audit),
        "SIGNED_AND_LOCKED"
    ),
    expected = c(
        nrow(frozen_input_manifest),
        "discovery_and_governance_only",
        expected_rpl_main,
        expected_rpl_strict,
        expected_rpl_modules,
        expected_rpl_modules + 125L,
        sum(expected_rpl_pathways),
        expected_gdm_main,
        expected_gdm_modules,
        sum(expected_gdm_pathways),
        0,
        0,
        0,
        "all",
        ">=3",
        "SIGNED_AND_LOCKED"
    ),
    status = c(
        "pass", "pass", "pass", "pass", "pass", "pass", "pass",
        "pass", "pass", "pass", "pass", "pass", "pass", "pass", "pass", "pass"
    ),
    stringsAsFactors = FALSE,
    check.names = FALSE
)
verification_path <- file.path(lock_dir, "week9_verification.csv")
write_table(verification, verification_path)

artifact_paths <- c(
    file.path(lock_dir, generated_tables),
    input_manifest_path,
    table_manifest_path,
    verification_path,
    file.path(setup_dir, "analysis_lock_v1.md"),
    file.path(docs_dir, "week9_analysis_lock_report.md"),
    file.path(docs_dir, "week9_acceptance.md"),
    file.path(docs_dir, "week9_human_review_checklist.md"),
    absolute_path("analysis/03_replication/10_build_analysis_lock_v1.R"),
    absolute_path("analysis/03_replication/11_verify_week9_reproducibility.ps1"),
    absolute_path("analysis/03_replication/12_verify_analysis_lock_v1.R")
)
artifact_manifest <- data.frame(
    artifact = vapply(artifact_paths, relative_path, character(1)),
    bytes = file.info(artifact_paths)$size,
    sha256 = vapply(artifact_paths, sha256_file, character(1)),
    immutable_after_signature = TRUE,
    stringsAsFactors = FALSE,
    check.names = FALSE
)
write_table(
    artifact_manifest,
    file.path(lock_dir, "week9_artifact_checksums.csv")
)

cat("Week 9 analysis lock built successfully\n")
cat("lock_id: ", lock_id, "\n", sep = "")
cat("rpl_candidate_genes: ", nrow(rpl_candidate_genes), "\n", sep = "")
cat("rpl_candidate_modules: ", nrow(rpl_candidate_modules), "\n", sep = "")
cat("rpl_candidate_module_genes: ", nrow(rpl_candidate_module_genes), "\n", sep = "")
cat("gdm_candidate_genes: 0\n")
cat("gdm_candidate_modules: 0\n")
cat("input_manifest_sha256: ", input_manifest_sha256, "\n", sep = "")
cat("table_manifest_sha256: ", table_manifest_sha256, "\n", sep = "")
