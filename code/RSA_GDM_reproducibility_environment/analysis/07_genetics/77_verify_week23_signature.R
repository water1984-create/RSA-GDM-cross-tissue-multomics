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
    stop("Run the Week 23 signature verifier from the RSA_GDM_project root.")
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

manifest_path <- "results/tables/week23_signature_manifest.csv"
signature_record <- "docs/week23_signature_record.md"
verification_path <- "results/tables/week23_signature_verification.csv"

if (!file.exists(manifest_path)) {
    stop("Week 23 signature manifest is missing.")
}
if (!file.exists(signature_record)) {
    stop("Week 23 signature record is missing.")
}

manifest <- read_csv_utf8(manifest_path)
if (!all(c("path", "bytes", "sha256") %in% names(manifest))) {
    stop("Week 23 signature manifest has an unexpected schema.")
}
if (nrow(manifest) != 30L) {
    stop("Week 23 signature manifest must contain 30 artifacts.")
}
if (anyDuplicated(manifest$path) != 0L) {
    stop("Week 23 signature manifest contains duplicate paths.")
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
        "Signed Week 23 artifact missing: ",
        paste(missing_failures, collapse = ", ")
    )
}
if (length(size_failures) > 0L) {
    stop(
        "Signed Week 23 artifact size mismatch: ",
        paste(size_failures, collapse = ", ")
    )
}
if (length(hash_failures) > 0L) {
    stop(
        "Signed Week 23 artifact SHA256 mismatch: ",
        paste(hash_failures, collapse = ", ")
    )
}

documents <- c(
    signature = read_text("docs/week23_signature_record.md"),
    acceptance = read_text("docs/week23_acceptance.md"),
    checklist = read_text("docs/week23_human_review_checklist.md"),
    report = read_text("docs/week23_coloc_readiness_report.md"),
    decision = read_text("docs/week23_decision_record.md"),
    plan = read_text("docs/week23_analysis_plan.md"),
    governance = read_text("docs/decision_log.md"),
    schedule = read_text("docs/schedule_baseline_30_32w.md"),
    readme = read_text("README.md")
)

signature_id <- "W23-ACC-20261120-220005"
for (document_name in names(documents)) {
    if (!grepl(signature_id, documents[[document_name]], fixed = TRUE)) {
        stop(
            "Week 23 document is missing the signature ID: ",
            document_name
        )
    }
}

required_phrases <- c(
    "SIGNED_AND_ACCEPTED",
    "completed_formally_accepted",
    "2026-11-20T22:00:05+08:00",
    "> \u786e\u8ba4",
    "GCST011887",
    "QTD000346",
    "not_run_outcome_region_statistics_not_staged",
    "conditional_preparation_only_until_outcome_region_statistics_validated",
    "M6 = not_evaluated_week23",
    "causal_claim = not_established"
)
for (phrase in required_phrases) {
    if (!grepl(phrase, documents[["signature"]], fixed = TRUE)) {
        stop("Week 23 signature record is missing: ", phrase)
    }
}

validation <- read_csv_utf8("results/tables/week23_validation.csv")
reproducibility <- read_csv_utf8(
    "results/tables/week23_reproducibility_check.csv"
)
candidate_map <- read_csv_utf8(
    "data/metadata/week23_candidate_gene_grch38.csv"
)
availability <- read_csv_utf8(
    "results/tables/week23_eqtl_candidate_availability.csv"
)
coloc <- read_csv_utf8("results/tables/week23_coloc_results.csv")
week22_verification <- read_csv_utf8(
    "results/tables/week22_signature_verification.csv"
)

pp_columns <- c("PP.H0", "PP.H1", "PP.H2", "PP.H3", "PP.H4")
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
    "mapped_grch38",
    "top_cis_association_available",
    "no_permuted_record",
    "real_coloc_not_run",
    "coloc_pp_values_absent",
    "week22_verification_pass",
    "week22_verification_fail",
    "manual_checklist_unchecked",
    "week24_unlocked",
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
    nrow(candidate_map),
    sum(candidate_map$mapping_status == "mapped_grch38"),
    sum(
        availability$eqtl_status ==
            "permuted_top_cis_association_available"
    ),
    sum(availability$eqtl_status == "no_permuted_cis_eqtl_record"),
    sum(
        coloc$coloc_status ==
            "not_run_outcome_region_statistics_not_staged"
    ),
    sum(is.na(coloc[, pp_columns, drop = FALSE])),
    sum(week22_verification$status == "pass"),
    sum(week22_verification$status != "pass"),
    lengths(regmatches(
        documents[["checklist"]],
        gregexpr("- [ ]", documents[["checklist"]], fixed = TRUE)
    )),
    grepl(
        "\u7b2c 24 \u5468\u6761\u4ef6\u6027\u5171\u5b9a\u4f4d\u51c6\u5907\u5df2\u89e3\u9501",
        documents[["schedule"]],
        fixed = TRUE
    ),
    "completed_formally_accepted"
)

expected <- c(
    "30", "0", "0", "0", "0", "9",
    "18", "0", "26", "26", "80", "57", "48", "9", "80", "400",
    "23", "0", "0", "TRUE", "completed_formally_accepted"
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
    stop("Week 23 signature verification failed.")
}

cat("Week 23 signature verification passed\n")
cat("signed_artifacts: ", nrow(manifest), "\n", sep = "")
cat("signature_id: ", signature_id, "\n", sep = "")
cat("M6: not_evaluated_week23\n")
cat("week24: conditional_preparation_unlocked\n")
