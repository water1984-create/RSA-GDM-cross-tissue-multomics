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
    stop("Run the Week 16 signature verifier from the RSA_GDM_project root.", call. = FALSE)
}

manifest_path <- "results/tables/week16_signature_manifest.csv"
signature_record <- "docs/week16_signature_record.md"
verification_path <- "results/tables/week16_signature_verification.csv"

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

audit_value <- function(table, key) {
    rows <- table[table$check == key, , drop = FALSE]
    if (nrow(rows) != 1L) {
        return(NA_character_)
    }
    as.character(rows$value[[1L]])
}

if (!file.exists(manifest_path)) {
    stop("Week 16 signature manifest is missing.", call. = FALSE)
}
if (!file.exists(signature_record)) {
    stop("Week 16 signature record is missing.", call. = FALSE)
}

manifest <- read_csv_utf8(manifest_path)
if (!all(c("path", "bytes", "sha256") %in% names(manifest))) {
    stop("Week 16 signature manifest has an unexpected schema.", call. = FALSE)
}
if (nrow(manifest) != 55L) {
    stop("Week 16 signature manifest must contain 55 artifacts.", call. = FALSE)
}
if (anyDuplicated(manifest$path) != 0L) {
    stop("Week 16 signature manifest contains duplicate paths.", call. = FALSE)
}

size_failures <- character()
hash_failures <- character()
missing_failures <- character()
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
    stop(
        "Signed Week 16 artifact missing: ",
        paste(missing_failures, collapse = ", "),
        call. = FALSE
    )
}
if (length(size_failures) > 0L) {
    stop(
        "Signed Week 16 artifact size mismatch: ",
        paste(size_failures, collapse = ", "),
        call. = FALSE
    )
}
if (length(hash_failures) > 0L) {
    stop(
        "Signed Week 16 artifact SHA256 mismatch: ",
        paste(hash_failures, collapse = ", "),
        call. = FALSE
    )
}

documents <- c(
    signature = read_text("docs/week16_signature_record.md"),
    acceptance = read_text("docs/week16_acceptance.md"),
    checklist = read_text("docs/week16_human_review_checklist.md"),
    report = read_text("docs/week16_gdm_expression_methylation_report.md"),
    decision = read_text("docs/week16_decision_record.md")
)

signature_id <- "W16-ACC-20261120-130121"
required_phrases <- c(
    "SIGNED_AND_ACCEPTED",
    "completed_formally_accepted",
    "2026-11-20T13:01:21+08:00",
    "> \u786e\u8ba4",
    "M3 = not_met",
    "M4 = not_met"
)
for (document_name in names(documents)) {
    if (!grepl(signature_id, documents[[document_name]], fixed = TRUE)) {
        stop(
            "Week 16 document is missing the signature ID: ",
            document_name,
            call. = FALSE
        )
    }
}
for (phrase in required_phrases) {
    if (!grepl(phrase, documents[["signature"]], fixed = TRUE)) {
        stop("Week 16 signature record is missing: ", phrase, call. = FALSE)
    }
}

dmp_summary <- read_csv_utf8("results/tables/week16_gdm_dmp_summary.csv")
eqtm_summary <- read_csv_utf8("results/tables/week16_eqtm_summary.csv")
sample_map_audit <- read_csv_utf8(
    "results/tables/week16_gdm_eqtm_sample_map_audit.csv"
)
download_audit <- read_csv_utf8(
    "results/tables/week16_gse203169_download_audit.csv"
)
reproducibility <- read_csv_utf8(
    "results/tables/week16_multimodal_reproducibility_check.csv"
)
methylation_validation <- read_csv_utf8(
    "results/tables/week16_methylation_validation.csv"
)

repro_value <- function(key) {
    rows <- reproducibility[reproducibility$check == key, , drop = FALSE]
    if (nrow(rows) != 1L) {
        return(NA_character_)
    }
    as.character(rows$value[[1L]])
}

checks <- c(
    "signed_artifacts",
    "duplicate_paths",
    "missing_files",
    "size_mismatches",
    "sha256_mismatches",
    "signature_id_documents",
    "donors",
    "control_donors",
    "gdm_donors",
    "complete_expression_placenta_pairs",
    "download_exact_length_files",
    "primary_cpgs",
    "coverage5_sensitivity_cpgs",
    "primary_dmp_fdr_0_05",
    "primary_dmp_fdr_0_10",
    "direct_cis_pairs",
    "direct_cis_fdr_0_10",
    "two_cpg_same_direction_genes",
    "exploratory_lodo_stable_genes",
    "formal_stable_coupling_genes",
    "frozen_gdm_candidate_genes",
    "reproducibility_files_compared",
    "reproducibility_sha256_differences",
    "reproducibility_technical_status",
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
    audit_value(sample_map_audit, "methylation_donors"),
    audit_value(methylation_validation, "control_donors"),
    audit_value(methylation_validation, "gdm_donors"),
    audit_value(sample_map_audit, "complete_expression_placenta_pairs"),
    audit_value(download_audit, "exact_file_lengths"),
    metric_value(dmp_summary, "cpgs_primary"),
    metric_value(dmp_summary, "cpgs_coverage5_sensitivity"),
    metric_value(dmp_summary, "dmp_fdr_0_05"),
    metric_value(dmp_summary, "dmp_fdr_0_10"),
    metric_value(eqtm_summary, "direct_cis_pairs"),
    metric_value(eqtm_summary, "direct_pairs_fdr_0_1"),
    metric_value(eqtm_summary, "two_cpg_same_direction_genes"),
    metric_value(eqtm_summary, "exploratory_lodo_stable_genes"),
    metric_value(eqtm_summary, "formal_stable_coupling_genes"),
    metric_value(eqtm_summary, "frozen_gdm_candidate_genes"),
    repro_value("week16_files_compared"),
    repro_value("sha256_differences"),
    repro_value("technical_status"),
    repro_value("M3_status"),
    repro_value("M4_status")
)

expected <- c(
    "55", "0", "0", "0", "0", "5",
    "41", "20", "21", "41", "41",
    "3444", "44299", "0", "0",
    "1092", "0", "0", "0", "0", "0",
    "31", "0", "completed_formally_accepted",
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
    stop("Week 16 signature verification failed.", call. = FALSE)
}

cat("Week 16 signature verification passed\n")
cat("signed_artifacts: ", nrow(manifest), "\n", sep = "")
cat("direct_cis_pairs: ",
    metric_value(eqtm_summary, "direct_cis_pairs"),
    "\n",
    sep = ""
)
cat("signature_id: ", signature_id, "\n", sep = "")
