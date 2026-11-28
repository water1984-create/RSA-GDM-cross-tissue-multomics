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
    stop("Run the Week 20 signature verifier from the RSA_GDM_project root.")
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

metric_value <- function(table, key, column = "check") {
    rows <- table[table[[column]] == key, , drop = FALSE]
    if (nrow(rows) != 1L) {
        return(NA_character_)
    }
    as.character(rows$value[[1L]])
}

manifest_path <- "results/tables/week20_signature_manifest.csv"
signature_record <- "docs/week20_signature_record.md"
verification_path <- "results/tables/week20_signature_verification.csv"

if (!file.exists(manifest_path)) {
    stop("Week 20 signature manifest is missing.")
}
if (!file.exists(signature_record)) {
    stop("Week 20 signature record is missing.")
}

manifest <- read_csv_utf8(manifest_path)
if (!all(c("path", "bytes", "sha256") %in% names(manifest))) {
    stop("Week 20 signature manifest has an unexpected schema.")
}
if (nrow(manifest) != 24L) {
    stop("Week 20 signature manifest must contain 24 artifacts.")
}
if (anyDuplicated(manifest$path) != 0L) {
    stop("Week 20 signature manifest contains duplicate paths.")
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
        "Signed Week 20 artifact missing: ",
        paste(missing_failures, collapse = ", ")
    )
}
if (length(size_failures) > 0L) {
    stop(
        "Signed Week 20 artifact size mismatch: ",
        paste(size_failures, collapse = ", ")
    )
}
if (length(hash_failures) > 0L) {
    stop(
        "Signed Week 20 artifact SHA256 mismatch: ",
        paste(hash_failures, collapse = ", ")
    )
}

documents <- c(
    signature = read_text("docs/week20_signature_record.md"),
    acceptance = read_text("docs/week20_acceptance.md"),
    checklist = read_text("docs/week20_human_review_checklist.md"),
    report = read_text("docs/week20_shared_program_report.md"),
    decision = read_text("docs/week20_decision_record.md"),
    governance = read_text("docs/decision_log.md"),
    schedule = read_text("docs/schedule_baseline_30_32w.md")
)

signature_id <- "W20-ACC-20261120-160138"
for (document_name in names(documents)) {
    if (!grepl(signature_id, documents[[document_name]], fixed = TRUE)) {
        stop(
            "Week 20 document is missing the signature ID: ",
            document_name
        )
    }
}

required_phrases <- c(
    "SIGNED_AND_ACCEPTED",
    "completed_formally_accepted",
    "2026-11-20T16:01:38+08:00",
    "> \u786e\u8ba4",
    "M3 = not_met",
    "M4 = not_met",
    "M5 = not_evaluated_week20",
    "descriptive_program_overlap_only_pending_week21"
)
for (phrase in required_phrases) {
    if (!grepl(phrase, documents[["signature"]], fixed = TRUE)) {
        stop("Week 20 signature record is missing: ", phrase)
    }
}

validation <- read_csv_utf8("results/tables/week20_validation.csv")
shared <- read_csv_utf8("results/tables/week20_shared_program_table.csv")
collection <- read_csv_utf8(
    "results/tables/week20_collection_overlap_summary.csv"
)
input_integrity <- read_csv_utf8(
    "results/tables/week20_input_integrity_audit.csv"
)
week19_audit <- read_csv_utf8(
    "results/tables/week20_week19_signature_snapshot_audit.csv"
)
reproducibility <- read_csv_utf8(
    "results/tables/week20_reproducibility_check.csv"
)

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
    "shared_program_rows",
    "shared_same_direction",
    "shared_opposite_direction",
    "collection_summary_rows",
    "week19_signed_manifest_rows",
    "week19_snapshot_substitutions",
    "week19_direct_artifacts",
    "week19_snapshot_audit_pass",
    "reproducibility_artifacts",
    "reproducibility_exact_matches",
    "manual_checklist_unchecked",
    "M5_status",
    "shared_axis_status",
    "week21_unlocked",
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
    nrow(shared),
    sum(shared$direction_class == "same_direction"),
    sum(shared$direction_class == "opposite_direction"),
    nrow(collection),
    nrow(week19_audit),
    sum(week19_audit$audit_mode == "snapshot_substitution"),
    sum(week19_audit$audit_mode == "direct_live_artifact"),
    sum(week19_audit$status == "pass"),
    nrow(reproducibility),
    sum(reproducibility$exact_match == "pass"),
    lengths(regmatches(
        documents[["checklist"]],
        gregexpr("- [ ]", documents[["checklist"]], fixed = TRUE)
    )),
    metric_value(validation, "M5_status"),
    metric_value(validation, "shared_axis_status"),
    grepl(
        "\u7b2c 21 \u5468\u5165\u53e3\u5df2\u89e3\u9501",
        documents[["schedule"]],
        fixed = TRUE
    ),
    "completed_formally_accepted"
)

expected <- c(
    "24", "0", "0", "0", "0", "7",
    "28", "0", "6", "0", "2", "1", "1", "3",
    "28", "2", "26", "28", "16", "16", "0",
    "not_evaluated_week20",
    "descriptive_program_overlap_only_pending_week21",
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
    na = ""
)

if (any(verification_rows$status == "fail")) {
    stop("Week 20 signature verification failed.")
}

cat("Week 20 signature verification passed\n")
cat("signed_artifacts: ", nrow(manifest), "\n", sep = "")
cat("signature_id: ", signature_id, "\n", sep = "")
cat("M5: not_evaluated_week20\n")
cat("week21: unlocked_not_started\n")
