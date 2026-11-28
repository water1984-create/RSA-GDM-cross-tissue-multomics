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
    stop("Run the Week 13 signature verifier from the RSA_GDM_project root.", call. = FALSE)
}

manifest_path <- "results/tables/week13_signature_manifest.csv"
signature_record <- "docs/week13_signature_record.md"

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

sha256_file <- function(path) {
    toupper(digest::digest(file = path, algo = "sha256", serialize = FALSE))
}

read_text <- function(path) {
    paste(readLines(path, warn = FALSE, encoding = "UTF-8"), collapse = "\n")
}

if (!file.exists(manifest_path)) {
    stop("Week 13 signature manifest is missing.", call. = FALSE)
}
if (!file.exists(signature_record)) {
    stop("Week 13 signature record is missing.", call. = FALSE)
}

manifest <- read_csv_utf8(manifest_path)
if (!all(c("path", "bytes", "sha256") %in% names(manifest))) {
    stop("Week 13 signature manifest has an unexpected schema.", call. = FALSE)
}
if (nrow(manifest) != 33L) {
    stop("Week 13 signature manifest must contain 33 artifacts.", call. = FALSE)
}
if (anyDuplicated(manifest$path) != 0L) {
    stop("Week 13 signature manifest contains duplicate paths.", call. = FALSE)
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
        "Signed Week 13 artifact size mismatch: ",
        paste(size_failures, collapse = ", "),
        call. = FALSE
    )
}
if (length(hash_failures) > 0L) {
    stop(
        "Signed Week 13 artifact SHA256 mismatch: ",
        paste(hash_failures, collapse = ", "),
        call. = FALSE
    )
}

signature <- read_text(signature_record)
acceptance <- read_text("docs/week13_acceptance.md")
report <- read_text("docs/week13_singlecell_qc_annotation_report.md")
checklist <- read_text("docs/week13_human_review_checklist.md")
decision <- read_text("docs/week13_decision_record.md")

signature_match <- regmatches(
    signature,
    regexpr("W13-ACC-[0-9]{8}-[0-9]{6}", signature)
)
if (length(signature_match) == 0L || identical(signature_match, "")) {
    stop("Week 13 signature record does not contain a signature ID.", call. = FALSE)
}
signature_id <- signature_match[[1L]]

required_signature_phrases <- c(
    signature_id,
    "SIGNED_AND_ACCEPTED",
    "+08:00",
    "> \u786e\u8ba4",
    "completed_formally_accepted",
    "M3 = not_met"
)
for (phrase in required_signature_phrases) {
    if (!grepl(phrase, signature, fixed = TRUE)) {
        stop("Week 13 signature record is missing: ", phrase, call. = FALSE)
    }
}
for (document_name in c("acceptance", "report", "checklist", "decision")) {
    document_text <- get(document_name)
    if (!grepl(signature_id, document_text, fixed = TRUE)) {
        stop(
            "Week 13 ",
            document_name,
            " record is missing the signature ID.",
            call. = FALSE
        )
    }
    if (!grepl("completed_formally_accepted", document_text, fixed = TRUE)) {
        stop(
            "Week 13 ",
            document_name,
            " record is missing formal acceptance status.",
            call. = FALSE
        )
    }
}

manifest_sha256 <- sha256_file(manifest_path)
if (!grepl(manifest_sha256, signature, fixed = TRUE)) {
    stop("Signature record does not bind the current manifest SHA256.", call. = FALSE)
}

strata <- read_csv_utf8("results/tables/week13_singlecell_stratum_summary.csv")
library_qc <- read_csv_utf8("results/tables/week13_singlecell_library_qc.csv")
donor_qc <- read_csv_utf8("results/tables/week13_singlecell_donor_qc.csv")
annotations <- read_csv_utf8("results/tables/week13_singlecell_cluster_annotation.csv")
markers <- read_csv_utf8("results/tables/week13_singlecell_cluster_markers.csv")
download_audit <- read_csv_utf8(
    "results/tables/week13_singlecell_download_audit.csv"
)
validation <- read_csv_utf8("results/tables/week13_singlecell_validation.csv")
reproducibility <- read_csv_utf8(
    "results/tables/week13_singlecell_reproducibility_check.csv"
)

expected_rows <- c(
    strata = nrow(strata),
    library_qc = nrow(library_qc),
    annotations = nrow(annotations),
    download_audit = nrow(download_audit),
    validation = nrow(validation),
    reproducibility = nrow(reproducibility)
)
required_minimums <- c(
    strata = 3L,
    library_qc = 20L,
    annotations = 3L,
    download_audit = 60L,
    validation = 30L,
    reproducibility = 18L
)
if (any(expected_rows < required_minimums)) {
    stop("A Week 13 signed result table has fewer rows than required.", call. = FALSE)
}
cluster_count <- sum(as.integer(strata$primary_clusters))
if (nrow(markers) != cluster_count * 100L) {
    stop("Week 13 cluster-marker row count changed.", call. = FALSE)
}
if (any(library_qc$qc_status == "fail")) {
    stop("Week 13 signed library QC contains failures.", call. = FALSE)
}
if (any(startsWith(download_audit$download_status, "failed:"))) {
    stop("Week 13 signed download audit contains failures.", call. = FALSE)
}
if (any(validation$status == "fail")) {
    stop("Week 13 signed technical validation contains failures.", call. = FALSE)
}
if (any(reproducibility$status == "fail")) {
    stop("Week 13 signed reproducibility check contains failures.", call. = FALSE)
}

gdm_donors <- donor_qc[donor_qc$accession == "GSE173193", , drop = FALSE]
if (sum(gdm_donors$group == "Control") != 2L) {
    stop("Week 13 signed GDM Control donor count is not 2.", call. = FALSE)
}
if (sum(gdm_donors$group == "GDM") != 2L) {
    stop("Week 13 signed GDM case donor count is not 2.", call. = FALSE)
}
if (!any(
    reproducibility$check == "M3_status" &
        reproducibility$value == "not_met"
)) {
    stop("Week 13 signed M3 status is not not_met.", call. = FALSE)
}

cat("Week 13 signature validation passed\n")
cat("signed_artifacts: ", nrow(manifest), "\n", sep = "")
cat("signature_id: ", signature_id, "\n", sep = "")
cat("manifest_sha256: ", manifest_sha256, "\n", sep = "")
cat("M3_overall_status: not_met\n")
cat("formal_acceptance: completed_formally_accepted\n")
