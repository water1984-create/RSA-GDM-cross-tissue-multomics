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
    stop("Run the Week 15 signature verifier from the RSA_GDM_project root.", call. = FALSE)
}

manifest_path <- "results/tables/week15_signature_manifest.csv"
signature_record <- "docs/week15_signature_record.md"
verification_path <- "results/tables/week15_signature_verification.csv"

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
    toupper(digest::digest(file = path, algo = "sha256", serialize = FALSE))
}

if (!file.exists(manifest_path)) {
    stop("Week 15 signature manifest is missing.", call. = FALSE)
}
if (!file.exists(signature_record)) {
    stop("Week 15 signature record is missing.", call. = FALSE)
}

manifest <- read_csv_utf8(manifest_path)
if (!all(c("path", "bytes", "sha256") %in% names(manifest))) {
    stop("Week 15 signature manifest has an unexpected schema.", call. = FALSE)
}
if (nrow(manifest) != 40L) {
    stop("Week 15 signature manifest must contain 40 artifacts.", call. = FALSE)
}
if (anyDuplicated(manifest$path) != 0L) {
    stop("Week 15 signature manifest contains duplicate paths.", call. = FALSE)
}

size_failures <- character()
hash_failures <- character()
missing_failures <- character()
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
        "Signed Week 15 artifact missing: ",
        paste(missing_failures, collapse = ", "),
        call. = FALSE
    )
}
if (length(size_failures) > 0L) {
    stop(
        "Signed Week 15 artifact size mismatch: ",
        paste(size_failures, collapse = ", "),
        call. = FALSE
    )
}
if (length(hash_failures) > 0L) {
    stop(
        "Signed Week 15 artifact SHA256 mismatch: ",
        paste(hash_failures, collapse = ", "),
        call. = FALSE
    )
}

documents <- c(
    signature = read_text("docs/week15_signature_record.md"),
    acceptance = read_text("docs/week15_acceptance.md"),
    checklist = read_text("docs/week15_human_review_checklist.md"),
    report = read_text("docs/week15_gdm_singlecell_localization_report.md"),
    decision = read_text("docs/week15_decision_record.md")
)

signature_id <- "W15-ACC-20261119-213538"
required_phrases <- c(
    "SIGNED_AND_ACCEPTED",
    "completed_formally_accepted",
    "2026-11-19T21:35:38+08:00",
    "> \u786e\u8ba4",
    "M3 = not_met",
    "M4 = not_met"
)
for (document_name in names(documents)) {
    if (!grepl(signature_id, documents[[document_name]], fixed = TRUE)) {
        stop(
            "Week 15 document is missing the signature ID: ",
            document_name,
            call. = FALSE
        )
    }
}
for (phrase in required_phrases) {
    if (!grepl(phrase, documents[["signature"]], fixed = TRUE)) {
        stop("Week 15 signature record is missing: ", phrase, call. = FALSE)
    }
}

localization <- read_csv_utf8(
    "results/tables/week15_gdm_celltype_localization.csv"
)
pathway_localization <- read_csv_utf8(
    "results/tables/week15_gdm_pathway_localization.csv"
)
candidates <- read_csv_utf8("results/tables/lock_v1/gdm_candidate_genes.csv")
pathways <- read_csv_utf8("results/tables/lock_v1/gdm_candidate_pathways.csv")
matrix_manifest <- read_csv_utf8(
    "results/tables/week15_gdm_pseudobulk_matrix_manifest.csv"
)
reproducibility <- read_csv_utf8(
    "results/tables/week15_gdm_singlecell_reproducibility_check.csv"
)

sha_difference_row <- reproducibility[
    reproducibility$check == "sha256_differences",
    ,
    drop = FALSE
]
formal_status_row <- reproducibility[
    reproducibility$check == "technical_status",
    ,
    drop = FALSE
]
files_compared_row <- reproducibility[
    reproducibility$check == "week15_files_compared",
    ,
    drop = FALSE
]

verification_rows <- data.frame(
    check = c(
        "signed_artifacts",
        "duplicate_paths",
        "missing_files",
        "size_mismatches",
        "sha256_mismatches",
        "signature_id_documents",
        "localization_models",
        "primary_models",
        "sensitivity_models",
        "pathway_model_combinations",
        "testable_pathway_models",
        "not_testable_pathway_models",
        "candidate_genes",
        "frozen_pathways",
        "pseudobulk_matrices",
        "reproducibility_files_compared",
        "reproducibility_sha256_differences",
        "reproducibility_technical_status",
        "M3_status",
        "M4_status"
    ),
    value = c(
        nrow(manifest),
        anyDuplicated(manifest$path),
        length(missing_failures),
        length(size_failures),
        length(hash_failures),
        length(documents),
        nrow(localization),
        sum(localization$tier == "marker_supported"),
        sum(localization$tier == "marker_plus_provisional"),
        nrow(pathway_localization),
        sum(!is.na(pathway_localization$PValue)),
        sum(is.na(pathway_localization$PValue)),
        nrow(candidates),
        nrow(pathways),
        nrow(matrix_manifest),
        if (nrow(files_compared_row) == 1L) {
            files_compared_row$value[[1L]]
        } else {
            "missing"
        },
        if (nrow(sha_difference_row) == 1L) {
            sha_difference_row$value[[1L]]
        } else {
            "missing"
        },
        if (nrow(formal_status_row) == 1L) {
            formal_status_row$value[[1L]]
        } else {
            "missing"
        },
        "not_met",
        "not_met"
    ),
    status = c(
        if (nrow(manifest) == 40L) "pass" else "fail",
        if (anyDuplicated(manifest$path) == 0L) "pass" else "fail",
        if (length(missing_failures) == 0L) "pass" else "fail",
        if (length(size_failures) == 0L) "pass" else "fail",
        if (length(hash_failures) == 0L) "pass" else "fail",
        if (length(documents) == 5L) "pass" else "fail",
        if (nrow(localization) == 10L) "pass" else "fail",
        if (sum(localization$tier == "marker_supported") == 5L) "pass" else "fail",
        if (
            sum(localization$tier == "marker_plus_provisional") == 5L
        ) {
            "pass"
        } else {
            "fail"
        },
        if (nrow(pathway_localization) == 380L) "pass" else "fail",
        if (sum(!is.na(pathway_localization$PValue)) == 370L) "pass" else "fail",
        if (sum(is.na(pathway_localization$PValue)) == 10L) "pass" else "fail",
        if (nrow(candidates) == 0L) "pass" else "fail",
        if (nrow(pathways) == 38L) "pass" else "fail",
        if (nrow(matrix_manifest) == 2L) "pass" else "fail",
        if (
            nrow(files_compared_row) == 1L &&
                files_compared_row$value[[1L]] == "14"
        ) {
            "pass"
        } else {
            "fail"
        },
        if (
            nrow(sha_difference_row) == 1L &&
                sha_difference_row$value[[1L]] == "0"
        ) {
            "pass"
        } else {
            "fail"
        },
        if (
            nrow(formal_status_row) == 1L &&
                formal_status_row$value[[1L]] == "completed_formally_accepted"
        ) {
            "pass"
        } else {
            "fail"
        },
        "pass",
        "pass"
    ),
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
    stop("Week 15 signature verification failed.", call. = FALSE)
}

cat("Week 15 signature verification passed\n")
cat("signed_artifacts: ", nrow(manifest), "\n", sep = "")
cat("localization_models: ", nrow(localization), "\n", sep = "")
cat("signature_id: ", signature_id, "\n", sep = "")
