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
    stop("Run the Week 25 signature verifier from the RSA_GDM_project root.")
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

manifest_path <- "results/tables/week25_signature_manifest.csv"
signature_record <- "docs/week25_signature_record.md"
verification_path <- "results/tables/week25_signature_verification.csv"

if (!file.exists(manifest_path)) {
    stop("Week 25 signature manifest is missing.")
}
if (!file.exists(signature_record)) {
    stop("Week 25 signature record is missing.")
}

manifest <- read_csv_utf8(manifest_path)
if (!all(c("path", "bytes", "sha256") %in% names(manifest))) {
    stop("Week 25 signature manifest has an unexpected schema.")
}
if (nrow(manifest) != 24L) {
    stop("Week 25 signature manifest must contain 24 artifacts.")
}
if (anyDuplicated(manifest$path) != 0L) {
    stop("Week 25 signature manifest contains duplicate paths.")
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
        "Signed Week 25 artifact missing: ",
        paste(missing_failures, collapse = ", ")
    )
}
if (length(size_failures) > 0L) {
    stop(
        "Signed Week 25 artifact size mismatch: ",
        paste(size_failures, collapse = ", ")
    )
}
if (length(hash_failures) > 0L) {
    stop(
        "Signed Week 25 artifact SHA256 mismatch: ",
        paste(hash_failures, collapse = ", ")
    )
}

documents <- c(
    signature = read_text("docs/week25_signature_record.md"),
    acceptance = read_text("docs/week25_acceptance.md"),
    checklist = read_text("docs/week25_human_review_checklist.md"),
    report = read_text("docs/week25_evidence_grading_report.md"),
    decision = read_text("docs/week25_decision_record.md"),
    plan = read_text("docs/week25_analysis_plan.md"),
    figure_design = read_text("docs/week25_main_figure_design.md"),
    manuscript_outline = read_text("docs/week25_manuscript_outline.md"),
    governance = read_text("docs/decision_log.md"),
    schedule = read_text("docs/schedule_baseline_30_32w.md"),
    readme = read_text("README.md")
)

signature_id <- "W25-ACC-20261121-111508"
for (document_name in names(documents)) {
    if (!grepl(signature_id, documents[[document_name]], fixed = TRUE)) {
        stop(
            "Week 25 document is missing the signature ID: ",
            document_name
        )
    }
}

required_phrases <- c(
    "SIGNED_AND_ACCEPTED",
    "completed_formally_accepted",
    "2026-11-21T11:15:08+08:00",
    "> \u786e\u8ba4",
    "M3 = not_met",
    "M4 = not_met",
    "M5 = not_met_no_program_passed_permutation_and_FDR",
    "M6 = not_met_no_robust_colocalization",
    "causal_claim = not_established",
    "shared_axis_status = not_established",
    "parallel_tissue_programs",
    "week26 = unlocked_after_week25_acceptance"
)
for (phrase in required_phrases) {
    if (!grepl(phrase, documents[["signature"]], fixed = TRUE)) {
        stop("Week 25 signature record is missing: ", phrase)
    }
}

validation <- read_csv_utf8("results/tables/week25_validation.csv")
reproducibility <- read_csv_utf8(
    "results/tables/week25_reproducibility_check.csv"
)
main_evidence <- read_csv_utf8("results/tables/main_evidence_table.csv")
detailed_evidence <- read_csv_utf8(
    "results/tables/week25_evidence_matrix.csv"
)
candidates <- read_csv_utf8(
    "results/tables/week25_candidate_master.csv"
)
claims <- read_csv_utf8(
    "results/tables/week25_claim_boundary_matrix.csv"
)
panels <- read_csv_utf8(
    "results/tables/week25_figure_panel_plan.csv"
)
settings <- jsonlite::fromJSON(
    "results/logs/week25/week25_evidence_settings.json",
    simplifyVector = TRUE
)
week24_verification <- read_csv_utf8(
    "results/tables/week24_signature_verification.csv"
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
    "main_evidence_rows",
    "detailed_evidence_rows",
    "candidate_rows",
    "claim_rows",
    "figure_panel_rows",
    "m3_status",
    "m4_rpl_status",
    "m4_gdm_status",
    "m5_status",
    "m6_status",
    "causal_claim",
    "shared_axis_status",
    "manual_checklist_unchecked",
    "week26_unlocked",
    "week24_verification_pass",
    "week24_verification_fail",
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
    nrow(main_evidence),
    nrow(detailed_evidence),
    nrow(candidates),
    nrow(claims),
    nrow(panels),
    settings$m3_status,
    settings$m4_status_rpl,
    settings$m4_status_gdm,
    settings$m5_status,
    settings$m6_status,
    settings$causal_claim,
    settings$shared_axis_status,
    lengths(regmatches(
        documents[["checklist"]],
        gregexpr("- [ ]", documents[["checklist"]], fixed = TRUE)
    )),
    grepl(
        "week26 = unlocked_after_week25_acceptance",
        documents[["signature"]],
        fixed = TRUE
    ),
    sum(week24_verification$status == "pass"),
    sum(week24_verification$status != "pass"),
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
    "24", "0", "0", "0", "0", "11",
    "32", "0", "19", "19", "5", "14", "80", "12", "26",
    "not_met", "not_met", "not_met",
    "not_met_no_program_passed_permutation_and_fdr",
    "not_met_no_robust_colocalization",
    "not_established", "not_established", "0", "TRUE",
    "22", "0", "SIGNED_AND_ACCEPTED",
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
    stop("Week 25 signature verification failed.")
}

cat("Week 25 signature verification passed\n")
cat("signed_artifacts: ", nrow(manifest), "\n", sep = "")
cat("signature_id: ", signature_id, "\n", sep = "")
cat("week26: unlocked_after_week25_acceptance\n")
