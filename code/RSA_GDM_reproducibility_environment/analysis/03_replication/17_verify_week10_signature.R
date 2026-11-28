#!/usr/bin/env Rscript

suppressPackageStartupMessages({
    library(digest)
})

project_root <- normalizePath(getwd(), winslash = "/", mustWork = TRUE)
required_marker <- file.path(
    project_root,
    "analysis",
    "00_setup",
    "statistical_analysis_plan_v1.md"
)
if (!file.exists(required_marker)) {
    stop("Run the Week 10 signature verifier from the RSA_GDM_project root.", call. = FALSE)
}

manifest_path <- "results/tables/week10_signature_manifest.csv"
signature_record <- "docs/week10_signature_record.md"
signature_id <- "W10-ACC-20261116-203853"

read_csv_utf8 <- function(path) {
    lines <- readLines(path, warn = FALSE, encoding = "UTF-8")
    utils::read.csv(
        text = paste(lines, collapse = "\n"),
        check.names = FALSE,
        stringsAsFactors = FALSE,
        quote = "\""
    )
}

sha256_file <- function(path) {
    toupper(digest::digest(file = path, algo = "sha256", serialize = FALSE))
}

if (!file.exists(manifest_path)) {
    stop("Week 10 signature manifest is missing.", call. = FALSE)
}
if (!file.exists(signature_record)) {
    stop("Week 10 signature record is missing.", call. = FALSE)
}

manifest <- read_csv_utf8(manifest_path)
required_columns <- c("path", "bytes", "sha256")
if (!all(required_columns %in% names(manifest))) {
    stop("Week 10 signature manifest has an unexpected schema.", call. = FALSE)
}
if (nrow(manifest) != 23L) {
    stop("Week 10 signature manifest must contain 23 artifacts.", call. = FALSE)
}
if (anyDuplicated(manifest$path) != 0L) {
    stop("Week 10 signature manifest contains duplicate paths.", call. = FALSE)
}

size_failures <- character()
hash_failures <- character()
for (index in seq_len(nrow(manifest))) {
    relative_path <- manifest$path[[index]]
    if (!file.exists(relative_path)) {
        hash_failures <- c(hash_failures, relative_path)
        next
    }
    if (
        as.numeric(file.info(relative_path)$size) !=
            as.numeric(manifest$bytes[[index]])
    ) {
        size_failures <- c(size_failures, relative_path)
    }
    if (sha256_file(relative_path) != manifest$sha256[[index]]) {
        hash_failures <- c(hash_failures, relative_path)
    }
}

if (length(size_failures) > 0L) {
    stop(
        "Signed Week 10 artifact size mismatch: ",
        paste(size_failures, collapse = ", "),
        call. = FALSE
    )
}
if (length(hash_failures) > 0L) {
    stop(
        "Signed Week 10 artifact SHA256 mismatch: ",
        paste(hash_failures, collapse = ", "),
        call. = FALSE
    )
}

signature <- paste(
    readLines(signature_record, warn = FALSE, encoding = "UTF-8"),
    collapse = "\n"
)
acceptance <- paste(
    readLines("docs/week10_acceptance.md", warn = FALSE, encoding = "UTF-8"),
    collapse = "\n"
)
report <- paste(
    readLines("docs/week10_rpl_replication_report.md", warn = FALSE, encoding = "UTF-8"),
    collapse = "\n"
)

required_signature_phrases <- c(
    signature_id,
    "SIGNED_AND_ACCEPTED",
    "2026-11-16T20:38:53+08:00",
    "> \u786e\u8ba4",
    "completed_formally_accepted"
)
for (phrase in required_signature_phrases) {
    if (!grepl(phrase, signature, fixed = TRUE)) {
        stop("Week 10 signature record is missing: ", phrase, call. = FALSE)
    }
}
for (phrase in c(signature_id, "completed_formally_accepted")) {
    if (!grepl(phrase, acceptance, fixed = TRUE)) {
        stop("Week 10 acceptance record is missing: ", phrase, call. = FALSE)
    }
}
for (phrase in c(signature_id, "completed_formally_accepted")) {
    if (!grepl(phrase, report, fixed = TRUE)) {
        stop("Week 10 report is missing: ", phrase, call. = FALSE)
    }
}

manifest_sha256 <- sha256_file(manifest_path)
if (!grepl(manifest_sha256, signature, fixed = TRUE)) {
    stop("Signature record does not bind the current manifest SHA256.", call. = FALSE)
}

candidate_effects <- read_csv_utf8("results/tables/rpl_replication_gene_effects.csv")
analysis_effects <- read_csv_utf8(
    "results/tables/rpl_replication_analysis_gene_effects.csv"
)
direction_summary <- read_csv_utf8(
    "results/tables/rpl_replication_direction_summary.csv"
)
module_summary <- read_csv_utf8(
    "results/tables/rpl_replication_module_summary.csv"
)
pathway_scores <- read_csv_utf8(
    "results/tables/rpl_replication_pathway_scores.csv"
)
pathway_summary <- read_csv_utf8(
    "results/tables/rpl_replication_pathway_summary.csv"
)
audit <- read_csv_utf8("results/tables/rpl_replication_audit.csv")

expected_rows <- c(
    candidate_effects = nrow(candidate_effects),
    analysis_effects = nrow(analysis_effects),
    direction_summary = nrow(direction_summary),
    module_summary = nrow(module_summary),
    pathway_scores = nrow(pathway_scores),
    pathway_summary = nrow(pathway_summary)
)
required_rows <- c(
    candidate_effects = 3800L,
    analysis_effects = 7062L,
    direction_summary = 8L,
    module_summary = 8L,
    pathway_scores = 168L,
    pathway_summary = 4L
)
if (!identical(unname(expected_rows), unname(required_rows))) {
    stop("Week 10 signed result row counts changed.", call. = FALSE)
}

only_c8_effects <- candidate_effects[
    candidate_effects$comparison == "GSE65099_only_C8",
    ,
    drop = FALSE
]
if (nrow(only_c8_effects) != 950L) {
    stop("Only-C8 signed effect rows changed.", call. = FALSE)
}
if (!all(is.na(only_c8_effects$external_p) | only_c8_effects$external_p == "")) {
    stop("Only-C8 inference values are not suppressed.", call. = FALSE)
}
if (any(
    direction_summary$support_call[
        direction_summary$comparison %in%
            c(
                "GSE183555_primary_cross_tissue",
                "GSE65099_include_C8",
                "GSE65099_exclude_C8"
            )
    ] != "no_clear_directional_signal"
)) {
    stop("A signed inferential comparison was promoted beyond its evidence.", call. = FALSE)
}
if (!any(
    audit$check == "gdm_data_analyzed" & audit$observed == "FALSE"
)) {
    stop("Week 10 GDM isolation audit is missing.", call. = FALSE)
}

cat("Week 10 signature validation passed\n")
cat("signed_artifacts: ", nrow(manifest), "\n", sep = "")
cat("signature_id: ", signature_id, "\n", sep = "")
cat("manifest_sha256: ", manifest_sha256, "\n", sep = "")
cat("formal_acceptance: completed_formally_accepted\n")
