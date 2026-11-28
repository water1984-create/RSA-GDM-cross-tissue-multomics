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
    stop("Run the Week 19 signature verifier from the RSA_GDM_project root.")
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

manifest_path <- "results/tables/week19_signature_manifest.csv"
signature_record <- "docs/week19_signature_record.md"
verification_path <- "results/tables/week19_signature_verification.csv"

if (!file.exists(manifest_path)) {
    stop("Week 19 signature manifest is missing.")
}
if (!file.exists(signature_record)) {
    stop("Week 19 signature record is missing.")
}

manifest <- read_csv_utf8(manifest_path)
if (!all(c("path", "bytes", "sha256") %in% names(manifest))) {
    stop("Week 19 signature manifest has an unexpected schema.")
}
if (nrow(manifest) != 28L) {
    stop("Week 19 signature manifest must contain 28 artifacts.")
}
if (anyDuplicated(manifest$path) != 0L) {
    stop("Week 19 signature manifest contains duplicate paths.")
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
        "Signed Week 19 artifact missing: ",
        paste(missing_failures, collapse = ", ")
    )
}
if (length(size_failures) > 0L) {
    stop(
        "Signed Week 19 artifact size mismatch: ",
        paste(size_failures, collapse = ", ")
    )
}
if (length(hash_failures) > 0L) {
    stop(
        "Signed Week 19 artifact SHA256 mismatch: ",
        paste(hash_failures, collapse = ", ")
    )
}

documents <- c(
    signature = read_text("docs/week19_signature_record.md"),
    acceptance = read_text("docs/week19_acceptance.md"),
    checklist = read_text("docs/week19_human_review_checklist.md"),
    report = read_text("docs/week19_multimodal_evidence_report.md"),
    decision = read_text("docs/week19_decision_record.md"),
    governance = read_text("docs/decision_log.md"),
    schedule = read_text("docs/schedule_baseline_30_32w.md")
)

signature_id <- "W19-ACC-20261120-155205"
for (document_name in names(documents)) {
    if (!grepl(signature_id, documents[[document_name]], fixed = TRUE)) {
        stop(
            "Week 19 document is missing the signature ID: ",
            document_name
        )
    }
}

required_phrases <- c(
    "SIGNED_AND_ACCEPTED",
    "completed_formally_accepted",
    "2026-11-20T15:52:05+08:00",
    "> \u786e\u4efb",
    "\u6309\u4e0a\u4e0b\u6587\u548c\u540c\u97f3\u5f55\u5165\u8bef\u5dee\u89c6\u4e3a\u201c\u786e\u8ba4\u201d",
    "M3 = not_met",
    "M4 = not_met"
)
for (phrase in required_phrases) {
    if (!grepl(phrase, documents[["signature"]], fixed = TRUE)) {
        stop("Week 19 signature record is missing: ", phrase)
    }
}

validation <- read_csv_utf8("results/tables/week19_validation.csv")
candidate_axes <- read_csv_utf8(
    "results/tables/week19_candidate_axis_evidence.csv"
)
evidence_matrix <- read_csv_utf8(
    "results/tables/week19_multimodal_evidence_matrix.csv"
)
m4_audit <- read_csv_utf8(
    "results/tables/week19_m4_criterion_audit.csv"
)
week17_audit <- read_csv_utf8(
    "results/tables/week19_week17_signature_snapshot_audit.csv"
)
live_audit <- read_csv_utf8(
    "results/tables/week19_live_document_snapshot_audit.csv"
)
reproducibility <- read_csv_utf8(
    "results/tables/week19_reproducibility_check.csv"
)

audit_value <- function(table, key) {
    rows <- table[table$check == key, , drop = FALSE]
    if (nrow(rows) != 1L) {
        return(NA_character_)
    }
    as.character(rows$value[[1L]])
}

disease_axes <- candidate_axes[
    candidate_axes$disease_scope %in% c("RPL", "GDM"),
    ,
    drop = FALSE
]
disease_reliable_layers <- sum(
    as.logical(disease_axes$reliable_cell_layer) |
        as.logical(disease_axes$reliable_epigenetic_layer),
    na.rm = TRUE
)
overall_m4 <- m4_audit$status[
    m4_audit$criterion_id == "M4-OVERALL-01"
]

checks <- c(
    "signed_artifacts",
    "duplicate_paths",
    "missing_files",
    "size_mismatches",
    "sha256_mismatches",
    "signature_id_documents",
    "validation_pass",
    "validation_fail",
    "candidate_axis_rows",
    "multimodal_evidence_rows",
    "shared_axis_deferred",
    "disease_reliable_layers",
    "rpl_cell_layer",
    "rpl_epigenetic_layer",
    "gdm_cell_layer",
    "gdm_epigenetic_layer",
    "M4_overall",
    "reproducibility_artifacts",
    "reproducibility_exact_matches",
    "reproducibility_differences",
    "upstream_manifest_rows",
    "upstream_manifest_failures",
    "week17_snapshot_status",
    "week17_substantive_direct_artifacts"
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
    nrow(candidate_axes),
    nrow(evidence_matrix),
    sum(candidate_axes$shared_axis_status == "deferred_to_week20"),
    disease_reliable_layers,
    disease_axes$reliable_cell_layer[
        disease_axes$disease_scope == "RPL"
    ][[1L]],
    disease_axes$reliable_epigenetic_layer[
        disease_axes$disease_scope == "RPL"
    ][[1L]],
    disease_axes$reliable_cell_layer[
        disease_axes$disease_scope == "GDM"
    ][[1L]],
    disease_axes$reliable_epigenetic_layer[
        disease_axes$disease_scope == "GDM"
    ][[1L]],
    overall_m4,
    nrow(reproducibility),
    sum(reproducibility$exact_match == "pass"),
    sum(reproducibility$exact_match != "pass"),
    nrow(live_audit),
    sum(live_audit$status != "pass"),
    audit_value(week17_audit, "audit_status"),
    audit_value(week17_audit, "substantive_signed_artifacts_direct")
)

expected <- c(
    "28", "0", "0", "0", "0", "7",
    "21", "0", "3", "15", "1", "0",
    "FALSE", "FALSE", "FALSE", "FALSE",
    "not_met", "18", "18", "0", "8", "0",
    "pass_with_snapshot_control", "39"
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
    stop("Week 19 signature verification failed.")
}

cat("Week 19 signature verification passed\n")
cat("signed_artifacts: ", nrow(manifest), "\n", sep = "")
cat("signature_id: ", signature_id, "\n", sep = "")
cat("M4: not_met\n")
