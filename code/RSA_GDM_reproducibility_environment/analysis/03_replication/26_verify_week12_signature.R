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
    stop("Run the Week 12 signature verifier from the RSA_GDM_project root.", call. = FALSE)
}

manifest_path <- "results/tables/week12_signature_manifest.csv"
signature_record <- "docs/week12_signature_record.md"
signature_id <- "W12-ACC-20261116-215537"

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
    stop("Week 12 signature manifest is missing.", call. = FALSE)
}
if (!file.exists(signature_record)) {
    stop("Week 12 signature record is missing.", call. = FALSE)
}

manifest <- read_csv_utf8(manifest_path)
if (!all(c("path", "bytes", "sha256") %in% names(manifest))) {
    stop("Week 12 signature manifest has an unexpected schema.", call. = FALSE)
}
if (nrow(manifest) != 26L) {
    stop("Week 12 signature manifest must contain 26 artifacts.", call. = FALSE)
}
if (anyDuplicated(manifest$path) != 0L) {
    stop("Week 12 signature manifest contains duplicate paths.", call. = FALSE)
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
        "Signed Week 12 artifact size mismatch: ",
        paste(size_failures, collapse = ", "),
        call. = FALSE
    )
}
if (length(hash_failures) > 0L) {
    stop(
        "Signed Week 12 artifact SHA256 mismatch: ",
        paste(hash_failures, collapse = ", "),
        call. = FALSE
    )
}

signature <- read_text(signature_record)
acceptance <- read_text("docs/week12_acceptance.md")
report <- read_text("docs/week12_meta_evidence_report.md")
checklist <- read_text("docs/week12_human_review_checklist.md")
decision <- read_text("docs/week12_decision_record.md")

required_signature_phrases <- c(
    signature_id,
    "SIGNED_AND_ACCEPTED",
    "2026-11-16T21:55:37+08:00",
    "> \u786e\u8ba4",
    "completed_formally_accepted",
    "7bf0d50",
    "721e558",
    "M3 = not_met"
)
for (phrase in required_signature_phrases) {
    if (!grepl(phrase, signature, fixed = TRUE)) {
        stop("Week 12 signature record is missing: ", phrase, call. = FALSE)
    }
}
for (document_name in c("acceptance", "report", "checklist", "decision")) {
    document_text <- get(document_name)
    if (!grepl(signature_id, document_text, fixed = TRUE)) {
        stop(
            "Week 12 ",
            document_name,
            " record is missing the signature ID.",
            call. = FALSE
        )
    }
    if (!grepl("completed_formally_accepted", document_text, fixed = TRUE)) {
        stop(
            "Week 12 ",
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

candidate_meta <- read_csv_utf8("results/tables/week12_rpl_candidate_gene_meta.csv")
gene_studies <- read_csv_utf8("results/tables/week12_rpl_candidate_gene_studies.csv")
gene_loo <- read_csv_utf8("results/tables/week12_rpl_candidate_gene_loo.csv")
sensitivity_loo <- read_csv_utf8(
    "results/tables/week12_rpl_candidate_gene_sensitivity_includeC8_loo.csv"
)
candidate_grades <- read_csv_utf8("results/tables/week12_candidate_replication_grades.csv")
module_meta <- read_csv_utf8("results/tables/week12_rpl_module_meta.csv")
module_loo <- read_csv_utf8("results/tables/week12_rpl_module_loo.csv")
program_evidence <- read_csv_utf8("results/tables/week12_program_evidence.csv")
gdm_meta <- read_csv_utf8("results/tables/week12_gdm_posthoc_gene_meta.csv")
evidence <- read_csv_utf8("results/tables/week12_replication_evidence.csv")
audit <- read_csv_utf8("results/tables/week12_audit.csv")
validation <- read_csv_utf8("results/tables/week12_validation.csv")
reproducibility <- read_csv_utf8(
    "results/tables/week12_reproducibility_check.csv"
)
run_manifest <- read_csv_utf8("results/tables/week12_run_manifest.csv")

expected_rows <- c(
    candidate_meta = nrow(candidate_meta),
    gene_studies = nrow(gene_studies),
    gene_loo = nrow(gene_loo),
    sensitivity_loo = nrow(sensitivity_loo),
    candidate_grades = nrow(candidate_grades),
    module_meta = nrow(module_meta),
    module_loo = nrow(module_loo),
    program_evidence = nrow(program_evidence),
    gdm_meta = nrow(gdm_meta),
    evidence = nrow(evidence),
    audit = nrow(audit),
    validation = nrow(validation),
    reproducibility = nrow(reproducibility),
    run_manifest = nrow(run_manifest)
)
required_rows <- c(
    candidate_meta = 950L,
    gene_studies = 4750L,
    gene_loo = 1503L,
    sensitivity_loo = 1503L,
    candidate_grades = 950L,
    module_meta = 2L,
    module_loo = 4L,
    program_evidence = 80L,
    gdm_meta = 18968L,
    evidence = 3L,
    audit = 25L,
    validation = 14L,
    reproducibility = 21L,
    run_manifest = 46L
)
if (!identical(unname(expected_rows), unname(required_rows))) {
    stop("Week 12 signed result row counts changed.", call. = FALSE)
}

stable_genes <- sum(candidate_grades$stable_replication)
if (stable_genes != 9L) {
    stop("Signed stable RPL gene count is not 9.", call. = FALSE)
}
stable_modules <- sum(module_meta$stable_module_replication)
if (stable_modules != 0L) {
    stop("Signed stable RPL module count is not 0.", call. = FALSE)
}
if (sum(program_evidence$direction_supported) != 35L) {
    stop("Signed program-direction support count changed.", call. = FALSE)
}
if (any(gdm_meta$frozen_candidate_eligible)) {
    stop("A post-hoc GDM background signal was promoted to frozen candidate.", call. = FALSE)
}
rpl_evidence <- evidence[evidence$axis == "RPL", , drop = FALSE]
gdm_evidence <- evidence[evidence$axis == "GDM", , drop = FALSE]
overall_evidence <- evidence[evidence$axis == "M3_overall", , drop = FALSE]
if (rpl_evidence$m3_component_status != "not_met") {
    stop("Signed RPL M3 component is not not_met.", call. = FALSE)
}
if (gdm_evidence$m3_component_status != "not_met") {
    stop("Signed GDM M3 component is not not_met.", call. = FALSE)
}
if (overall_evidence$m3_component_status != "not_met") {
    stop("Signed overall M3 status is not not_met.", call. = FALSE)
}
if (abs(rpl_evidence$core_two_cohort_fraction - 0.195652173913043) > 1e-12) {
    stop("Signed RPL strict-core concordance changed.", call. = FALSE)
}
if (any(audit$status == "fail")) {
    stop("Week 12 signed audit contains failures.", call. = FALSE)
}
if (any(validation$status == "fail")) {
    stop("Week 12 signed technical validation contains failures.", call. = FALSE)
}
if (any(reproducibility$status == "fail")) {
    stop("Week 12 signed reproducibility check contains failures.", call. = FALSE)
}
if (!any(
    reproducibility$check == "formal_acceptance_status" &
        reproducibility$value == "completed_formally_accepted"
)) {
    stop("Week 12 signed reproducibility status is not formally accepted.", call. = FALSE)
}

cat("Week 12 signature validation passed\n")
cat("signed_artifacts: ", nrow(manifest), "\n", sep = "")
cat("signature_id: ", signature_id, "\n", sep = "")
cat("manifest_sha256: ", manifest_sha256, "\n", sep = "")
cat("stable_rpl_genes: ", stable_genes, "\n", sep = "")
cat("M3_overall_status: not_met\n")
cat("formal_acceptance: completed_formally_accepted\n")
