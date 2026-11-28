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
    stop("Run the Week 21 signature verifier from the RSA_GDM_project root.")
}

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
    toupper(digest::digest(
        file = path,
        algo = "sha256",
        serialize = FALSE
    ))
}

manifest_path <- "results/tables/week21_signature_manifest.csv"
signature_record <- "docs/week21_signature_record.md"
verification_path <- "results/tables/week21_signature_verification.csv"

if (!file.exists(manifest_path)) {
    stop("Week 21 signature manifest is missing.")
}
if (!file.exists(signature_record)) {
    stop("Week 21 signature record is missing.")
}

manifest <- read_csv_utf8(manifest_path)
if (!all(c("path", "bytes", "sha256") %in% names(manifest))) {
    stop("Week 21 signature manifest has an unexpected schema.")
}
if (nrow(manifest) != 23L) {
    stop("Week 21 signature manifest must contain 23 artifacts.")
}
if (anyDuplicated(manifest$path) != 0L) {
    stop("Week 21 signature manifest contains duplicate paths.")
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
    stop(
        "Signed Week 21 artifact missing: ",
        paste(missing_failures, collapse = ", ")
    )
}
if (length(size_failures) > 0L) {
    stop(
        "Signed Week 21 artifact size mismatch: ",
        paste(size_failures, collapse = ", ")
    )
}
if (length(hash_failures) > 0L) {
    stop(
        "Signed Week 21 artifact SHA256 mismatch: ",
        paste(hash_failures, collapse = ", ")
    )
}

documents <- c(
    signature = read_text("docs/week21_signature_record.md"),
    acceptance = read_text("docs/week21_acceptance.md"),
    checklist = read_text("docs/week21_human_review_checklist.md"),
    report = read_text("docs/week21_program_permutation_report.md"),
    decision = read_text("docs/week21_decision_record.md"),
    governance = read_text("docs/decision_log.md"),
    schedule = read_text("docs/schedule_baseline_30_32w.md")
)

signature_id <- "W21-ACC-20261120-162843"
for (document_name in names(documents)) {
    if (!grepl(signature_id, documents[[document_name]], fixed = TRUE)) {
        stop(
            "Week 21 document is missing the signature ID: ",
            document_name
        )
    }
}

required_phrases <- c(
    "SIGNED_AND_ACCEPTED",
    "completed_formally_accepted",
    "2026-11-20T16:28:43+08:00",
    "> \u5f00\u59cb\u7b2c22\u5468\u4efb\u52a1",
    "M3 = not_met",
    "M4 = not_met",
    "M5 = not_met_no_program_passed_permutation_and_FDR",
    "not_established",
    "parallel_tissue_programs"
)
for (phrase in required_phrases) {
    if (!grepl(phrase, documents[["signature"]], fixed = TRUE)) {
        stop("Week 21 signature record is missing: ", phrase)
    }
}

validation <- read_csv_utf8("results/tables/week21_validation.csv")
input_integrity <- read_csv_utf8(
    "results/tables/week21_input_integrity_audit.csv"
)
permutation <- read_csv_utf8(
    "results/tables/week21_program_permutation_results.csv"
)
candidate_evidence <- read_csv_utf8(
    "results/tables/week21_candidate_axis_evidence.csv"
)
m5_audit <- read_csv_utf8(
    "results/tables/week21_m5_criterion_audit.csv"
)
reproducibility <- read_csv_utf8(
    "results/tables/week21_reproducibility_check.csv"
)

metric_value <- function(table, key, key_column, value_column = "value") {
    rows <- table[table[[key_column]] == key, , drop = FALSE]
    if (nrow(rows) != 1L) {
        return(NA_character_)
    }
    as.character(rows[[value_column]][[1L]])
}

checks <- c(
    "signed_artifacts",
    "duplicate_paths",
    "missing_files",
    "size_mismatches",
    "sha256_mismatches",
    "signature_id_documents",
    "technical_validation_pass",
    "technical_validation_fail",
    "frozen_inputs",
    "frozen_input_failures",
    "exact_shared_programs",
    "permutations_per_program",
    "statistical_candidates",
    "final_candidates",
    "m5_audit_rows",
    "reproducibility_artifacts",
    "reproducibility_exact_matches",
    "manual_checklist_unchecked",
    "M5_status",
    "shared_axis_status",
    "paper_program_language",
    "week22_unlocked",
    "signature_status"
)

values <- c(
    nrow(manifest),
    anyDuplicated(manifest$path),
    length(missing_failures),
    length(size_failures),
    length(hash_failures),
    length(documents),
    sum(validation$status == "pass"),
    sum(validation$status != "pass"),
    nrow(input_integrity),
    sum(input_integrity$status != "pass"),
    nrow(permutation),
    unique(permutation$permutation_replicates)[[1L]],
    sum(permutation$passes_permutation_and_fdr),
    sum(candidate_evidence$final_candidate),
    nrow(m5_audit),
    nrow(reproducibility),
    sum(reproducibility$exact_match == "pass"),
    lengths(regmatches(
        documents[["checklist"]],
        gregexpr("- [ ]", documents[["checklist"]], fixed = TRUE)
    )),
    metric_value(m5_audit, "m5_status", "criterion_id", "observed_value"),
    metric_value(
        m5_audit,
        "shared_axis_status",
        "criterion_id",
        "observed_value"
    ),
    metric_value(
        m5_audit,
        "paper_program_language",
        "criterion_id",
        "observed_value"
    ),
    grepl(
        "\u7b2c 22 \u5468\u5165\u53e3\u5df2\u89e3\u9501",
        documents[["schedule"]],
        fixed = TRUE
    ),
    "completed_formally_accepted"
)

expected <- c(
    "23", "0", "0", "0", "0", "7",
    "20", "0", "13", "0", "2", "10000", "0", "0", "15",
    "15", "15", "0",
    "not_met_no_program_passed_permutation_and_FDR",
    "not_established",
    "parallel_tissue_programs",
    "TRUE",
    "completed_formally_accepted"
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
    na = "",
    fileEncoding = "UTF-8"
)

if (any(verification_rows$status == "fail")) {
    stop("Week 21 signature verification failed.")
}

cat("Week 21 signature verification passed\n")
cat("signed_artifacts: ", nrow(manifest), "\n", sep = "")
cat("signature_id: ", signature_id, "\n", sep = "")
cat("M5: not_met_no_program_passed_permutation_and_FDR\n")
cat("week22: unlocked_and_started\n")
