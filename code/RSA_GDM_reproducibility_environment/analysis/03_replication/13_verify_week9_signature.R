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
    stop("Run the Week 9 signature verifier from the RSA_GDM_project root.", call. = FALSE)
}

lock_dir <- file.path("results", "tables", "lock_v1")
manifest_path <- file.path(lock_dir, "week9_signature_manifest.csv")
signature_record <- "docs/week9_signature_record.md"

read_csv_utf8 <- function(path) {
    lines <- readLines(path, warn = FALSE, encoding = "UTF-8")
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

if (!file.exists(manifest_path)) {
    stop("Signature manifest is missing.", call. = FALSE)
}
if (!file.exists(signature_record)) {
    stop("Signature record is missing.", call. = FALSE)
}

manifest <- read_csv_utf8(manifest_path)
required_columns <- c("path", "bytes", "sha256")
if (!all(required_columns %in% names(manifest))) {
    stop("Signature manifest has an unexpected schema.", call. = FALSE)
}

size_failures <- character()
hash_failures <- character()
for (index in seq_len(nrow(manifest))) {
    relative_path <- manifest$path[[index]]
    if (!file.exists(relative_path)) {
        hash_failures <- c(hash_failures, relative_path)
        next
    }
    if (as.numeric(file.info(relative_path)$size) != as.numeric(manifest$bytes[[index]])) {
        size_failures <- c(size_failures, relative_path)
    }
    if (sha256_file(relative_path) != manifest$sha256[[index]]) {
        hash_failures <- c(hash_failures, relative_path)
    }
}

if (length(size_failures) > 0L) {
    stop(
        "Signed artifact size mismatch: ",
        paste(size_failures, collapse = ", "),
        call. = FALSE
    )
}
if (length(hash_failures) > 0L) {
    stop(
        "Signed artifact SHA256 mismatch: ",
        paste(hash_failures, collapse = ", "),
        call. = FALSE
    )
}

lock_document <- paste(
    readLines("analysis/00_setup/analysis_lock_v1.md", warn = FALSE, encoding = "UTF-8"),
    collapse = "\n"
)
acceptance <- paste(
    readLines("docs/week9_acceptance.md", warn = FALSE, encoding = "UTF-8"),
    collapse = "\n"
)
signature <- paste(
    readLines(signature_record, warn = FALSE, encoding = "UTF-8"),
    collapse = "\n"
)

required_phrases <- c(
    "SIGNED_AND_LOCKED",
    "W9-ACC-20261115-212250",
    "GO with documented restriction"
)
for (phrase in required_phrases) {
    if (!grepl(phrase, lock_document, fixed = TRUE)) {
        stop("Lock document is missing required phrase: ", phrase, call. = FALSE)
    }
}
if (!grepl("W9-ACC-20261115-212250", acceptance, fixed = TRUE)) {
    stop("Acceptance document is missing the Week 9 signature ID.", call. = FALSE)
}
if (!grepl("2026-11-15T21:22:50\\+08:00", signature)) {
    stop("Signature record time is missing.", call. = FALSE)
}
if (!grepl("\u786e\u8ba4", signature, fixed = TRUE)) {
    stop("Signature record does not preserve the confirmation text.", call. = FALSE)
}

rpl_genes <- read_csv_utf8(file.path(lock_dir, "rpl_candidate_genes.csv"))
gdm_genes <- read_csv_utf8(file.path(lock_dir, "gdm_candidate_genes.csv"))
gdm_modules <- read_csv_utf8(file.path(lock_dir, "gdm_candidate_modules.csv"))

if (nrow(rpl_genes) != 950L) {
    stop("Signed RPL candidate count is not 950.", call. = FALSE)
}
if (sum(toupper(as.character(rpl_genes$candidate_tier)) == "STRICT_CORE") != 80L) {
    stop("Signed RPL strict-core count is not 80.", call. = FALSE)
}
if (nrow(gdm_genes) != 0L) {
    stop("Signed GDM candidate genes must remain empty.", call. = FALSE)
}
if (any(toupper(as.character(gdm_modules$candidate_status)) != "NOT_SELECTED_EXPLORATORY")) {
    stop("A GDM nonselected exploratory module was promoted.", call. = FALSE)
}

cat("Week 9 signature validation passed\n")
cat("signed_artifacts: ", nrow(manifest), "\n", sep = "")
cat("rpl_candidate_genes: 950\n")
cat("rpl_strict_core: 80\n")
cat("gdm_candidate_genes: 0\n")
cat("signature_id: W9-ACC-20261115-212250\n")
