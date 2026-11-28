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
    stop("Run the Week 24 signature verifier from the RSA_GDM_project root.")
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

manifest_path <- "results/tables/week24_signature_manifest.csv"
signature_record <- "docs/week24_signature_record.md"
verification_path <- "results/tables/week24_signature_verification.csv"

if (!file.exists(manifest_path)) {
    stop("Week 24 signature manifest is missing.")
}
if (!file.exists(signature_record)) {
    stop("Week 24 signature record is missing.")
}

manifest <- read_csv_utf8(manifest_path)
if (!all(c("path", "bytes", "sha256") %in% names(manifest))) {
    stop("Week 24 signature manifest has an unexpected schema.")
}
if (nrow(manifest) != 36L) {
    stop("Week 24 signature manifest must contain 36 artifacts.")
}
if (anyDuplicated(manifest$path) != 0L) {
    stop("Week 24 signature manifest contains duplicate paths.")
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
        "Signed Week 24 artifact missing: ",
        paste(missing_failures, collapse = ", ")
    )
}
if (length(size_failures) > 0L) {
    stop(
        "Signed Week 24 artifact size mismatch: ",
        paste(size_failures, collapse = ", ")
    )
}
if (length(hash_failures) > 0L) {
    stop(
        "Signed Week 24 artifact SHA256 mismatch: ",
        paste(hash_failures, collapse = ", ")
    )
}

documents <- c(
    signature = read_text("docs/week24_signature_record.md"),
    acceptance = read_text("docs/week24_acceptance.md"),
    checklist = read_text("docs/week24_human_review_checklist.md"),
    report = read_text("docs/week24_coloc_m6_report.md"),
    decision = read_text("docs/week24_decision_record.md"),
    plan = read_text("docs/week24_analysis_plan.md"),
    governance = read_text("docs/decision_log.md"),
    schedule = read_text("docs/schedule_baseline_30_32w.md"),
    readme = read_text("README.md")
)

signature_id <- "W24-ACC-20261121-074902"
for (document_name in names(documents)) {
    if (!grepl(signature_id, documents[[document_name]], fixed = TRUE)) {
        stop(
            "Week 24 document is missing the signature ID: ",
            document_name
        )
    }
}

required_phrases <- c(
    "SIGNED_AND_ACCEPTED",
    "completed_formally_accepted",
    "2026-11-21T07:49:02+08:00",
    "> \u786e\u8ba4",
    "M6 = not_met_no_robust_colocalization",
    "causal_claim = not_established",
    "restricted_exploratory_ancestry_and_tissue_mismatch",
    "week25 = unlocked_after_week24_acceptance"
)
for (phrase in required_phrases) {
    if (!grepl(phrase, documents[["signature"]], fixed = TRUE)) {
        stop("Week 24 signature record is missing: ", phrase)
    }
}

validation <- read_csv_utf8("results/tables/week24_validation.csv")
reproducibility <- read_csv_utf8(
    "results/tables/week24_reproducibility_check.csv"
)
m6 <- read_csv_utf8("results/tables/week24_m6_decision.csv")
primary <- read_csv_utf8("results/tables/week24_coloc_primary.csv")
week23_verification <- read_csv_utf8(
    "results/tables/week23_signature_verification.csv"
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
    "reproducibility_artifacts",
    "reproducibility_exact_matches",
    "candidate_rows",
    "evaluable_primary_candidates",
    "strong_primary_candidates",
    "suggestive_primary_candidates",
    "m6_decision_rows",
    "m6_status",
    "causal_claim",
    "week23_verification_pass",
    "week23_verification_fail",
    "manual_checklist_unchecked",
    "week25_unlocked",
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
    nrow(reproducibility),
    sum(reproducibility$exact_match == "pass"),
    nrow(primary),
    m6$primary_evaluable_candidates[[1L]],
    m6$strong_primary_candidates[[1L]],
    m6$suggestive_primary_candidates[[1L]],
    nrow(m6),
    m6$m6_status[[1L]],
    m6$causal_claim[[1L]],
    sum(week23_verification$status == "pass"),
    sum(week23_verification$status != "pass"),
    lengths(regmatches(
        documents[["checklist"]],
        gregexpr("- [ ]", documents[["checklist"]], fixed = TRUE)
    )),
    grepl(
        "week25 = unlocked_after_week24_acceptance",
        documents[["signature"]],
        fixed = TRUE
    ),
    "completed_formally_accepted"
)

expected <- c(
    "36", "0", "0", "0", "0", "9",
    "22", "0", "28", "28", "80", "45", "0", "0", "1",
    "not_met_no_robust_colocalization", "not_established",
    "21", "0", "0", "TRUE", "completed_formally_accepted"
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
    stop("Week 24 signature verification failed.")
}

cat("Week 24 signature verification passed\n")
cat("signed_artifacts: ", nrow(manifest), "\n", sep = "")
cat("signature_id: ", signature_id, "\n", sep = "")
cat("M6: not_met_no_robust_colocalization\n")
cat("week25: unlocked_after_week24_acceptance\n")
