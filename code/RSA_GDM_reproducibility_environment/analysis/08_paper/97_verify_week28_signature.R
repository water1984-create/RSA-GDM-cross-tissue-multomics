#!/usr/bin/env Rscript

suppressPackageStartupMessages({
    library(digest)
    library(jsonlite)
})

project_root <- normalizePath(getwd(), winslash = "/", mustWork = TRUE)
required_marker <- file.path(
    project_root,
    "analysis",
    "00_setup",
    "analysis_lock_v1.md"
)
if (!file.exists(required_marker)) {
    stop("Run the Week 28 signature verifier from the RSA_GDM_project root.")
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

manifest_path <- "results/tables/week28_signature_manifest.csv"
signature_record <- "docs/week28_signature_record.md"
verification_path <- "results/tables/week28_signature_verification.csv"

if (!file.exists(manifest_path)) {
    stop("Week 28 signature manifest is missing.")
}
if (!file.exists(signature_record)) {
    stop("Week 28 signature record is missing.")
}

manifest <- read_csv_utf8(manifest_path)
if (!all(c("path", "bytes", "sha256") %in% names(manifest))) {
    stop("Week 28 signature manifest has an unexpected schema.")
}
if (nrow(manifest) != 33L) {
    stop("Week 28 signature manifest must contain 33 artifacts.")
}
if (anyDuplicated(manifest$path) != 0L) {
    stop("Week 28 signature manifest contains duplicate paths.")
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
        "Signed Week 28 artifact missing: ",
        paste(missing_failures, collapse = ", ")
    )
}
if (length(size_failures) > 0L) {
    stop(
        "Signed Week 28 artifact size mismatch: ",
        paste(size_failures, collapse = ", ")
    )
}
if (length(hash_failures) > 0L) {
    stop(
        "Signed Week 28 artifact SHA256 mismatch: ",
        paste(hash_failures, collapse = ", ")
    )
}

documents <- c(
    signature = read_text("docs/week28_signature_record.md"),
    acceptance = read_text("docs/week28_acceptance.md"),
    checklist = read_text("docs/week28_human_review_checklist.md"),
    report = read_text("docs/week28_manuscript_report.md"),
    decision = read_text("docs/week28_decision_record.md"),
    plan = read_text("docs/week28_analysis_plan.md"),
    governance = read_text("docs/decision_log.md"),
    schedule = read_text("docs/schedule_baseline_30_32w.md"),
    readme = read_text("README.md")
)

signature_id <- "W28-ACC-20261121-154548"
for (document_name in names(documents)) {
    if (!grepl(signature_id, documents[[document_name]], fixed = TRUE)) {
        stop("Week 28 document is missing the signature ID: ", document_name)
    }
}

required_phrases <- c(
    "SIGNED_AND_ACCEPTED",
    "completed_formally_accepted",
    "2026-11-21T15:45:48+08:00",
    "> \u786e\u8ba4",
    "M3 = not_met",
    "M4 = not_met",
    "M5 = not_met_no_program_passed_permutation_and_FDR",
    "M6 = not_met_no_robust_colocalization",
    "causal_claim = not_established",
    "shared_axis_status = not_established",
    "parallel_tissue_programs",
    "evidence_graded_descriptive_cross_tissue_study_not_mechanistic_discovery",
    "week29 = unlocked_after_week28_acceptance"
)
for (phrase in required_phrases) {
    if (!grepl(phrase, documents[["signature"]], fixed = TRUE)) {
        stop("Week 28 signature record is missing: ", phrase)
    }
}

validation <- read_csv_utf8("results/tables/week28_validation.csv")
reproducibility <- read_csv_utf8(
    "results/tables/week28_reproducibility_check.csv"
)
input_integrity <- read_csv_utf8(
    "results/tables/week28_input_integrity.csv"
)
claims <- read_csv_utf8("manuscript/week28_claim_evidence_map.csv")
references <- read_csv_utf8(
    "manuscript/week28_reference_placeholders.csv"
)
figure_index <- read_csv_utf8("manuscript/week28_figure_index.csv")
settings <- jsonlite::fromJSON(
    "results/logs/week28/week28_manuscript_settings.json",
    simplifyVector = TRUE
)

manuscript <- read_text("manuscript/week28_manuscript_v0.1.md")
abstract_match <- regmatches(
    manuscript,
    regexpr(
        "(?s)(?<=## Abstract).*?(?=## Introduction)",
        manuscript,
        perl = TRUE
    )
)
abstract_plain <- gsub("\\*\\*", "", abstract_match)
abstract_words <- length(strsplit(
    trimws(gsub("\\s+", " ", abstract_plain)),
    " ",
    fixed = TRUE
)[[1L]])

checks <- c(
    "signed_artifacts",
    "duplicate_paths",
    "missing_files",
    "size_mismatches",
    "sha256_mismatches",
    "signature_id_documents",
    "technical_validation_pass",
    "technical_validation_fail",
    "reproducibility_artifacts",
    "reproducibility_passed",
    "input_files",
    "claim_map_rows",
    "claim_allowed",
    "claim_conditional",
    "claim_prohibited",
    "reference_placeholders",
    "reference_unresolved",
    "main_figures",
    "supplementary_figures",
    "abstract_words",
    "checklist_unchecked",
    "m3_status",
    "m4_status",
    "m5_status",
    "m6_status",
    "causal_claim",
    "shared_axis_status",
    "paper_program_language",
    "evidence_ceiling",
    "generation_snapshot_status",
    "generation_snapshot_gate",
    "week29_record_absent",
    "signature_status",
    "technical_status"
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
    nrow(reproducibility),
    sum(reproducibility$exact_match == "pass"),
    nrow(input_integrity),
    nrow(claims),
    sum(claims$claim_status == "allowed"),
    sum(claims$claim_status == "conditional"),
    sum(claims$claim_status == "prohibited"),
    nrow(references),
    sum(references$status == "placeholder_unresolved"),
    sum(figure_index$placement == "main"),
    sum(figure_index$placement == "supplement"),
    abstract_words,
    lengths(regmatches(
        documents[["checklist"]],
        gregexpr("- [ ]", documents[["checklist"]], fixed = TRUE)
    )),
    settings$m3_status,
    settings$m4_status,
    settings$m5_status,
    settings$m6_status,
    settings$causal_claim,
    settings$shared_axis_status,
    settings$paper_program_language,
    settings$evidence_ceiling,
    settings$status,
    settings$week29_gate,
    !any(file.exists(c(
        "docs/week29_signature_record.md",
        "docs/week29_acceptance.md"
    ))),
    if (grepl(
        "SIGNED_AND_ACCEPTED",
        documents[["signature"]],
        fixed = TRUE
    )) {
        "SIGNED_AND_ACCEPTED"
    } else {
        "fail"
    },
    if (grepl(
        "completed_formally_accepted",
        documents[["signature"]],
        fixed = TRUE
    )) {
        "completed_formally_accepted"
    } else {
        "fail"
    }
)

expected <- c(
    "33", "0", "0", "0", "0", "9",
    "78", "0", "4", "4", "25",
    "29", "19", "7", "3", "20", "20", "6", "3", "407", "0",
    "not_met", "not_met",
    "not_met_no_program_passed_permutation_and_FDR",
    "not_met_no_robust_colocalization",
    "not_established", "not_established", "parallel_tissue_programs",
    "evidence_graded_descriptive_cross_tissue_study_not_mechanistic_discovery",
    "completed_pending_human_review",
    "hold_until_week28_human_confirmation",
    "TRUE",
    "SIGNED_AND_ACCEPTED",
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
    stop("Week 28 signature verification failed.")
}

cat("Week 28 signature verification passed\n")
cat("signed_artifacts: ", nrow(manifest), "\n", sep = "")
cat("signature_id: ", signature_id, "\n", sep = "")
cat("week29: unlocked_after_week28_acceptance\n")
