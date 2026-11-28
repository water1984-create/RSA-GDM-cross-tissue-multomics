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
    stop("Run the Week 17 signature verifier from the RSA_GDM_project root.")
}

manifest_path <- "results/tables/week17_signature_manifest.csv"
signature_record <- "docs/week17_signature_record.md"
verification_path <- "results/tables/week17_signature_verification.csv"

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

if (!file.exists(manifest_path)) {
    stop("Week 17 signature manifest is missing.")
}
if (!file.exists(signature_record)) {
    stop("Week 17 signature record is missing.")
}

manifest <- read_csv_utf8(manifest_path)
if (!all(c("path", "bytes", "sha256") %in% names(manifest))) {
    stop("Week 17 signature manifest has an unexpected schema.")
}
if (nrow(manifest) != 40L) {
    stop("Week 17 signature manifest must contain 40 artifacts.")
}
if (anyDuplicated(manifest$path) != 0L) {
    stop("Week 17 signature manifest contains duplicate paths.")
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
    stop("Signed Week 17 artifact missing: ", paste(missing_failures, collapse = ", "))
}
if (length(size_failures) > 0L) {
    stop("Signed Week 17 artifact size mismatch: ", paste(size_failures, collapse = ", "))
}
if (length(hash_failures) > 0L) {
    stop("Signed Week 17 artifact SHA256 mismatch: ", paste(hash_failures, collapse = ", "))
}

documents <- c(
    signature = read_text("docs/week17_signature_record.md"),
    acceptance = read_text("docs/week17_acceptance.md"),
    checklist = read_text("docs/week17_human_review_checklist.md"),
    report = read_text("docs/week17_gdm_external_methylation_report.md"),
    decision = read_text("docs/week17_decision_record.md")
)

signature_id <- "W17-ACC-20261120-145407"
for (document_name in names(documents)) {
    if (!grepl(signature_id, documents[[document_name]], fixed = TRUE)) {
        stop("Week 17 document is missing the signature ID: ", document_name)
    }
}

required_phrases <- c(
    "SIGNED_AND_ACCEPTED",
    "completed_formally_accepted",
    "2026-11-20T14:54:07+08:00",
    "> \u786e\u8ba4",
    "M3 = not_met",
    "M4 = not_met"
)
for (phrase in required_phrases) {
    if (!grepl(phrase, documents[["signature"]], fixed = TRUE)) {
        stop("Week 17 signature record is missing: ", phrase)
    }
}

download_audit <- read_csv_utf8("results/tables/week17_gse200659_download_audit.csv")
sample_audit <- read_csv_utf8("results/tables/week17_gse200659_sample_map_audit.csv")
annotation_audit <- read_csv_utf8("results/tables/week17_gse200659_probe_annotation_audit.csv")
validation <- read_csv_utf8("results/tables/week17_gse200659_validation.csv")
reproducibility <- read_csv_utf8("results/tables/week17_gse200659_reproducibility_check.csv")
evidence <- read_csv_utf8("results/tables/week17_epigenetic_evidence_summary.csv")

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
    "external_samples",
    "external_gdm_samples",
    "external_control_samples",
    "analysis_probes",
    "main_dmps",
    "sensitivity_dmps",
    "stable_external_dmps",
    "coverage10_direction_support",
    "coverage5_direction_support",
    "eqtm_direction_support",
    "formal_stable_coupling_genes",
    "frozen_gdm_programs",
    "programs_any_external_overlap",
    "program_overlap_fdr_0_05",
    "M3_status",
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
    metric_value(evidence, "external_samples"),
    metric_value(evidence, "external_gdm_samples"),
    metric_value(evidence, "external_control_samples"),
    metric_value(evidence, "analysis_probes"),
    metric_value(evidence, "main_dmps"),
    metric_value(evidence, "sensitivity_dmps_fdr_only"),
    metric_value(evidence, "stable_external_dmps_both_models"),
    metric_value(evidence, "coverage10_direction_support"),
    metric_value(evidence, "coverage5_direction_support"),
    metric_value(evidence, "direct_cis_eqtm_direction_support"),
    metric_value(evidence, "formal_stable_coupling_genes"),
    metric_value(evidence, "frozen_gdm_programs"),
    metric_value(evidence, "programs_with_any_external_dmp_overlap"),
    metric_value(evidence, "programs_descriptive_overlap_fdr_lt_0_05"),
    metric_value(evidence, "M3"),
    metric_value(evidence, "M4")
)

expected <- c(
    "40", "0", "0", "0", "0", "5",
    "4", "9", "5", "12", "17", "0",
    "60", "30", "30", "498110",
    "3", "1", "0",
    "not_met", "met", "not_met", "0", "38", "0", "0",
    "not_met", "not_met"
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
    stop("Week 17 signature verification failed.")
}

cat("Week 17 signature verification passed\n")
cat("signed_artifacts: ", nrow(manifest), "\n", sep = "")
cat("signature_id: ", signature_id, "\n", sep = "")
