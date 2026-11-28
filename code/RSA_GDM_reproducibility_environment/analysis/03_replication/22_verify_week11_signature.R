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
    stop("Run the Week 11 signature verifier from the RSA_GDM_project root.", call. = FALSE)
}

manifest_path <- "results/tables/week11_signature_manifest.csv"
signature_record <- "docs/week11_signature_record.md"
signature_id <- "W11-ACC-20261116-212951"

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

read_text <- function(path) {
    paste(readLines(path, warn = FALSE, encoding = "UTF-8"), collapse = "\n")
}

if (!file.exists(manifest_path)) {
    stop("Week 11 signature manifest is missing.", call. = FALSE)
}
if (!file.exists(signature_record)) {
    stop("Week 11 signature record is missing.", call. = FALSE)
}

manifest <- read_csv_utf8(manifest_path)
required_columns <- c("path", "bytes", "sha256")
if (!all(required_columns %in% names(manifest))) {
    stop("Week 11 signature manifest has an unexpected schema.", call. = FALSE)
}
if (nrow(manifest) != 27L) {
    stop("Week 11 signature manifest must contain 27 artifacts.", call. = FALSE)
}
if (anyDuplicated(manifest$path) != 0L) {
    stop("Week 11 signature manifest contains duplicate paths.", call. = FALSE)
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
        "Signed Week 11 artifact size mismatch: ",
        paste(size_failures, collapse = ", "),
        call. = FALSE
    )
}
if (length(hash_failures) > 0L) {
    stop(
        "Signed Week 11 artifact SHA256 mismatch: ",
        paste(hash_failures, collapse = ", "),
        call. = FALSE
    )
}

signature <- read_text(signature_record)
acceptance <- read_text("docs/week11_acceptance.md")
report <- read_text("docs/week11_gdm_external_replication_report.md")
checklist <- read_text("docs/week11_human_review_checklist.md")
decision <- read_text("docs/week11_decision_record.md")

required_signature_phrases <- c(
    signature_id,
    "SIGNED_AND_ACCEPTED",
    "2026-11-16T21:29:51+08:00",
    "> \u786e\u8ba4",
    "completed_formally_accepted",
    "7bf0d50"
)
for (phrase in required_signature_phrases) {
    if (!grepl(phrase, signature, fixed = TRUE)) {
        stop("Week 11 signature record is missing: ", phrase, call. = FALSE)
    }
}
for (document_name in c("acceptance", "report", "checklist", "decision")) {
    document_text <- get(document_name)
    if (!grepl(signature_id, document_text, fixed = TRUE)) {
        stop(
            "Week 11 ",
            document_name,
            " record is missing the signature ID.",
            call. = FALSE
        )
    }
    if (!grepl("completed_formally_accepted", document_text, fixed = TRUE)) {
        stop(
            "Week 11 ",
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

annotation <- read_csv_utf8("results/tables/gdm_external_annotation_mapping.csv")
genes <- read_csv_utf8("results/tables/gdm_external_gene_effects.csv")
subjects <- read_csv_utf8("results/tables/gdm_external_subject_effects.csv")
direction <- read_csv_utf8("results/tables/gdm_external_direction_summary.csv")
whole_transcriptome <- read_csv_utf8(
    "results/tables/gdm_external_whole_transcriptome_summary.csv"
)
pathway_scores <- read_csv_utf8("results/tables/gdm_external_pathway_scores.csv")
pathway_summary <- read_csv_utf8("results/tables/gdm_external_pathway_summary.csv")
pathway_stability <- read_csv_utf8(
    "results/tables/gdm_external_pathway_stability.csv"
)
audit <- read_csv_utf8("results/tables/gdm_external_audit.csv")
run_manifest <- read_csv_utf8("results/tables/gdm_external_run_manifest.csv")
validation <- read_csv_utf8("results/tables/gdm_external_validation.csv")
reproducibility <- read_csv_utf8(
    "results/tables/gdm_external_reproducibility_check.csv"
)

expected_rows <- c(
    annotation = nrow(annotation),
    genes = nrow(genes),
    subjects = nrow(subjects),
    direction = nrow(direction),
    whole_transcriptome = nrow(whole_transcriptome),
    pathway_scores = nrow(pathway_scores),
    pathway_summary = nrow(pathway_summary),
    pathway_stability = nrow(pathway_stability),
    audit = nrow(audit),
    run_manifest = nrow(run_manifest),
    validation = nrow(validation),
    reproducibility = nrow(reproducibility)
)
required_rows <- c(
    annotation = 67528L,
    genes = 23248L,
    subjects = 69744L,
    direction = 3L,
    whole_transcriptome = 3L,
    pathway_scores = 114L,
    pathway_summary = 3L,
    pathway_stability = 38L,
    audit = 30L,
    run_manifest = 50L,
    validation = 23L,
    reproducibility = 7L
)
if (!identical(unname(expected_rows), unname(required_rows))) {
    stop("Week 11 signed result row counts changed.", call. = FALSE)
}

if (nrow(direction) != 3L || any(direction$frozen_candidate_genes != 0)) {
    stop("The signed GDM frozen candidate set is no longer empty.", call. = FALSE)
}
if (any(direction$support_call != "not_applicable_empty_frozen_candidate_set")) {
    stop("A frozen GDM candidate was promoted after external analysis.", call. = FALSE)
}
if (nrow(pathway_summary) != 3L || any(
    pathway_summary$support_call !=
        "exploratory_directional_program_signal_not_stable_replication"
)) {
    stop("Week 11 pathway evidence was promoted beyond its ceiling.", call. = FALSE)
}
if (sum(pathway_stability$all_evaluable_models_consistent) != 32L) {
    stop("The signed cross-model program-consistency count changed.", call. = FALSE)
}
if (sum(whole_transcriptome$fdr_lt_0.10) != 0L) {
    stop("A signed GDM gene-level FDR result was promoted.", call. = FALSE)
}
if (nrow(audit) != 30L || any(audit$status == "fail")) {
    stop("Week 11 signed audit contains failures.", call. = FALSE)
}
if (any(validation$status == "fail")) {
    stop("Week 11 signed technical validation contains failures.", call. = FALSE)
}
if (any(reproducibility$status == "fail")) {
    stop("Week 11 signed reproducibility check contains failures.", call. = FALSE)
}
if (!any(
    audit$check == "external_results_used_to_modify_lock" &
        audit$observed == "FALSE"
)) {
    stop("Week 11 lock-integrity audit is missing.", call. = FALSE)
}

cat("Week 11 signature validation passed\n")
cat("signed_artifacts: ", nrow(manifest), "\n", sep = "")
cat("signature_id: ", signature_id, "\n", sep = "")
cat("manifest_sha256: ", manifest_sha256, "\n", sep = "")
cat("formal_acceptance: completed_formally_accepted\n")
