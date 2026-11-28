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
    stop("Run the Week 22 signature verifier from the RSA_GDM_project root.")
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

manifest_path <- "results/tables/week22_signature_manifest.csv"
signature_record <- "docs/week22_signature_record.md"
verification_path <- "results/tables/week22_signature_verification.csv"

if (!file.exists(manifest_path)) {
    stop("Week 22 signature manifest is missing.")
}
if (!file.exists(signature_record)) {
    stop("Week 22 signature record is missing.")
}

manifest <- read_csv_utf8(manifest_path)
if (!all(c("path", "bytes", "sha256") %in% names(manifest))) {
    stop("Week 22 signature manifest has an unexpected schema.")
}
if (nrow(manifest) != 36L) {
    stop("Week 22 signature manifest must contain 36 artifacts.")
}
if (anyDuplicated(manifest$path) != 0L) {
    stop("Week 22 signature manifest contains duplicate paths.")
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
        "Signed Week 22 artifact missing: ",
        paste(missing_failures, collapse = ", ")
    )
}
if (length(size_failures) > 0L) {
    stop(
        "Signed Week 22 artifact size mismatch: ",
        paste(size_failures, collapse = ", ")
    )
}
if (length(hash_failures) > 0L) {
    stop(
        "Signed Week 22 artifact SHA256 mismatch: ",
        paste(hash_failures, collapse = ", ")
    )
}

documents <- c(
    signature = read_text("docs/week22_signature_record.md"),
    acceptance = read_text("docs/week22_acceptance.md"),
    checklist = read_text("docs/week22_human_review_checklist.md"),
    report = read_text("docs/week22_gwas_mr_readiness_report.md"),
    decision = read_text("docs/week22_decision_record.md"),
    governance = read_text("docs/decision_log.md"),
    schedule = read_text("docs/schedule_baseline_30_32w.md")
)

signature_id <- "W22-ACC-20261120-204715"
for (document_name in names(documents)) {
    if (!grepl(signature_id, documents[[document_name]], fixed = TRUE)) {
        stop(
            "Week 22 document is missing the signature ID: ",
            document_name
        )
    }
}

required_phrases <- c(
    "SIGNED_AND_ACCEPTED",
    "completed_formally_accepted",
    "2026-11-20T20:47:15+08:00",
    "> \u786e\u8ba4",
    "trans-East-Asian exploratory MR",
    "blocked_data_integrity",
    "descriptive_only_insufficient_instruments",
    "hold_primary_outcome_dependent_work_until_full_hum0197_audit",
    "M6 = not_evaluated_week22",
    "causal_claim = not_established"
)
for (phrase in required_phrases) {
    if (!grepl(phrase, documents[["signature"]], fixed = TRUE)) {
        stop("Week 22 signature record is missing: ", phrase)
    }
}

validation <- read_csv_utf8("results/tables/week22_validation.csv")
feasibility <- read_csv_utf8(
    "results/tables/week22_feasibility_decision.csv"
)
reproducibility <- read_csv_utf8(
    "results/tables/week22_reproducibility_check.csv"
)

decision_value <- function(column) {
    as.character(feasibility[[column]][[1L]])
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
    "independent_clumps",
    "harmonised_clumps",
    "minimum_instruments",
    "primary_ivw_run",
    "outcome_integrity_status",
    "instrument_status",
    "feasibility_status",
    "week23_gate",
    "M6_status",
    "causal_claim",
    "reproducibility_artifacts",
    "reproducibility_exact_matches",
    "manual_checklist_unchecked",
    "week23_unlocked",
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
    decision_value("independent_clumps"),
    decision_value("harmonised_clumps"),
    decision_value("minimum_instruments"),
    decision_value("primary_ivw_run"),
    decision_value("outcome_integrity_status"),
    decision_value("instrument_status"),
    decision_value("feasibility_status"),
    decision_value("week23_gate"),
    decision_value("m6_status"),
    decision_value("causal_claim"),
    nrow(reproducibility),
    sum(reproducibility$exact_match == "pass"),
    lengths(regmatches(
        documents[["checklist"]],
        gregexpr("- [ ]", documents[["checklist"]], fixed = TRUE)
    )),
    grepl(
        "\u7b2c 23 \u5468\u5165\u53e3\u5df2\u89e3\u9501",
        documents[["schedule"]],
        fixed = TRUE
    ),
    "completed_formally_accepted"
)

expected <- c(
    "36", "0", "0", "0", "0", "7",
    "19", "0", "3", "3", "5", "FALSE",
    "blocked_data_integrity",
    "insufficient_independent_instruments",
    "descriptive_only_insufficient_instruments",
    "hold_primary_outcome_dependent_work_until_full_hum0197_audit",
    "not_evaluated_week22",
    "not_established",
    "26", "26", "0", "TRUE",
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
    stop("Week 22 signature verification failed.")
}

cat("Week 22 signature verification passed\n")
cat("signed_artifacts: ", nrow(manifest), "\n", sep = "")
cat("signature_id: ", signature_id, "\n", sep = "")
cat("M6: not_evaluated_week22\n")
cat("week23: unlocked_not_started\n")
