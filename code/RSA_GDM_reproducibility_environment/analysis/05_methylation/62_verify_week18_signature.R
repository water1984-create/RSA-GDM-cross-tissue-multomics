#!/usr/bin/env Rscript

suppressPackageStartupMessages({
    library(digest)
})

project_root <- normalizePath(getwd(), winslash = "/", mustWork = TRUE)
required_marker <- file.path(
    project_root,
    "analysis",
    "00_setup",
    "analysis_lock_v1.md"
)
if (!file.exists(required_marker)) {
    stop("Run the Week 18 signature verifier from the RSA_GDM_project root.")
}

manifest_path <- "results/tables/week18_signature_manifest.csv"
signature_record <- "docs/week18_signature_record.md"
verification_path <- "results/tables/week18_signature_verification.csv"

read_csv_utf8 <- function(path) {
    lines <- readLines(path, warn = FALSE, encoding = "UTF-8")
    if (length(lines) > 0L) {
        lines[[1L]] <- sub("^\ufeff", "", lines[[1L]])
    }
    utils::read.csv(
        text = paste(lines, collapse = "\n"),
        check.names = FALSE,
        stringsAsFactors = FALSE,
        quote = "\""
    )
}

read_text <- function(path) {
    paste(readLines(path, warn = FALSE, encoding = "UTF-8"), collapse = "\n")
}

sha256_file <- function(path) {
    toupper(digest::digest(file = path, algo = "sha256", serialize = FALSE))
}

metric_value <- function(table, key) {
    rows <- table[table$metric == key, , drop = FALSE]
    if (nrow(rows) != 1L) {
        return(NA_character_)
    }
    as.character(rows$value[[1L]])
}

check_value <- function(table, key) {
    rows <- table[table$check == key, , drop = FALSE]
    if (nrow(rows) != 1L) {
        return(NA_character_)
    }
    as.character(rows$value[[1L]])
}

if (!file.exists(manifest_path)) {
    stop("Week 18 signature manifest is missing.")
}
if (!file.exists(signature_record)) {
    stop("Week 18 signature record is missing.")
}

manifest <- read_csv_utf8(manifest_path)
if (!all(c("path", "bytes", "sha256") %in% names(manifest))) {
    stop("Week 18 signature manifest has an unexpected schema.")
}
if (nrow(manifest) != 47L) {
    stop("Week 18 signature manifest must contain 47 artifacts.")
}
if (anyDuplicated(manifest$path) != 0L) {
    stop("Week 18 signature manifest contains duplicate paths.")
}

missing_failures <- character()
size_failures <- character()
hash_failures <- character()
for (index in seq_len(nrow(manifest))) {
    relative_path <- manifest$path[[index]]
    if (!file.exists(relative_path)) {
        missing_failures <- c(missing_failures, relative_path)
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

if (length(missing_failures) > 0L) {
    stop("Signed Week 18 artifact missing: ", paste(missing_failures, collapse = ", "))
}
if (length(size_failures) > 0L) {
    stop("Signed Week 18 artifact size mismatch: ", paste(size_failures, collapse = ", "))
}
if (length(hash_failures) > 0L) {
    stop("Signed Week 18 artifact SHA256 mismatch: ", paste(hash_failures, collapse = ", "))
}

documents <- c(
    signature = read_text("docs/week18_signature_record.md"),
    acceptance = read_text("docs/week18_acceptance.md"),
    checklist = read_text("docs/week18_human_review_checklist.md"),
    report = read_text("docs/week18_rpl_methylation_report.md"),
    decision = read_text("docs/week18_decision_record.md")
)

signature_id <- "W18-ACC-20261120-152748"
for (document_name in names(documents)) {
    if (!grepl(signature_id, documents[[document_name]], fixed = TRUE)) {
        stop("Week 18 document is missing the signature ID: ", document_name)
    }
}

required_phrases <- c(
    "SIGNED_AND_ACCEPTED",
    "completed_formally_accepted",
    "2026-11-20T15:27:48+08:00",
    "> \u786e\u8ba4",
    "M3 = not_met",
    "M4 = not_met"
)
for (phrase in required_phrases) {
    if (!grepl(phrase, documents[["signature"]], fixed = TRUE)) {
        stop("Week 18 signature record is missing: ", phrase)
    }
}

download_audit <- read_csv_utf8("results/tables/week18_download_audit.csv")
sample_audit_198700 <- read_csv_utf8(
    "results/tables/week18_gse198700_sample_map_audit.csv"
)
sample_audit_43256 <- read_csv_utf8(
    "results/tables/week18_gse43256_sample_map_audit.csv"
)
sample_audit_113600 <- read_csv_utf8(
    "results/tables/week18_gse113600_sample_map_audit.csv"
)
sample_audit <- rbind(
    sample_audit_198700,
    sample_audit_43256,
    sample_audit_113600
)
annotation_audit <- read_csv_utf8(
    "results/tables/week18_platform_annotation_audit.csv"
)
validation <- read_csv_utf8("results/tables/week18_validation.csv")
reproducibility <- read_csv_utf8(
    "results/tables/week18_rpl_methylation_reproducibility_check.csv"
)
evidence <- read_csv_utf8(
    "results/tables/week18_rpl_methylation_evidence_summary.csv"
)

checks <- c(
    "signed_artifacts",
    "duplicate_paths",
    "missing_files",
    "size_mismatches",
    "sha256_mismatches",
    "signature_id_documents",
    "download_audit_pass",
    "sample_map_audit_pass",
    "annotation_audit_pass",
    "technical_validation_pass",
    "reproducibility_artifacts_pass",
    "manual_checklist_unchecked",
    "primary_subjects",
    "primary_tissues",
    "primary_tissue_pairs",
    "villi_main_dmps",
    "villi_sensitivity_dmps",
    "decidua_main_dmps",
    "decidua_sensitivity_dmps",
    "paired_tissue_main_dmps",
    "paired_tissue_sensitivity_dmps",
    "external_matched_primary_dmps",
    "external_cpg_direction_support",
    "external_rule_status",
    "gse113600_descriptive_matched",
    "gse113600_evidence_role",
    "stable_external_dmps",
    "M4_status"
)

values <- c(
    nrow(manifest),
    anyDuplicated(manifest$path),
    length(missing_failures),
    length(size_failures),
    length(hash_failures),
    length(documents),
    sum(download_audit$status == "pass"),
    sum(sample_audit$status == "pass"),
    sum(annotation_audit$status == "pass"),
    sum(validation$status == "pass"),
    sum(reproducibility$exact_match == "pass"),
    lengths(regmatches(
        documents[["checklist"]],
        gregexpr("- [ ]", documents[["checklist"]], fixed = TRUE)
    )),
    metric_value(evidence, "gse198700_subjects"),
    metric_value(evidence, "gse198700_tissues"),
    check_value(sample_audit_198700, "subjects_with_two_tissues"),
    metric_value(evidence, "villi_main_dmps"),
    metric_value(evidence, "villi_sensitivity_dmps"),
    metric_value(evidence, "decidua_main_dmps"),
    metric_value(evidence, "decidua_sensitivity_dmps"),
    metric_value(evidence, "paired_tissue_main_dmps"),
    metric_value(evidence, "paired_tissue_sensitivity_dmps"),
    metric_value(evidence, "external_matched_primary_dmps"),
    metric_value(evidence, "external_cpg_direction_support"),
    metric_value(evidence, "external_rule_status"),
    metric_value(evidence, "gse113600_descriptive_matched"),
    metric_value(evidence, "gse113600_evidence_role"),
    metric_value(evidence, "stable_external_dmps"),
    metric_value(evidence, "M4_status")
)

expected <- c(
    "47", "0", "0", "0", "0", "5",
    "10", "21", "6", "14", "35", "0",
    "10", "20", "10",
    "0", "0", "0", "0", "0", "0",
    "0", "not_met", "not_evaluable_zero_eligible_primary_dmps",
    "0", "descriptive_only", "0", "not_met"
)

verification_rows <- data.frame(
    check = checks,
    value = as.character(values),
    expected = expected,
    status = ifelse(as.character(values) == expected, "pass", "fail"),
    stringsAsFactors = FALSE,
    check.names = FALSE
)

utils::write.csv(
    verification_rows,
    file = verification_path,
    row.names = FALSE,
    quote = TRUE,
    na = ""
)

if (any(verification_rows$status == "fail")) {
    stop("Week 18 signature verification failed.")
}

cat("Week 18 signature verification passed\n")
cat("signed_artifacts: ", nrow(manifest), "\n", sep = "")
cat("signature_id: ", signature_id, "\n", sep = "")
