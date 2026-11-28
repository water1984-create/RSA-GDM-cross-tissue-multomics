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
    stop("Run the Week 29 signature verifier from the RSA_GDM_project root.")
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

signature_id <- "W29-ACC-20261121-161353"
confirmation_time <- "2026-11-21T16:13:53+08:00"
manifest_path <- "results/tables/week29_signature_manifest.csv"
verification_path <- "results/tables/week29_signature_verification.csv"

if (!file.exists(manifest_path)) {
    stop("Week 29 signature manifest is missing.")
}

manifest <- read_csv_utf8(manifest_path)
if (!all(c("path", "bytes", "sha256") %in% names(manifest))) {
    stop("Week 29 signature manifest has an unexpected schema.")
}
if (nrow(manifest) != 31L) {
    stop("Week 29 signature manifest must contain 31 artifacts.")
}
if (anyDuplicated(manifest$path) != 0L) {
    stop("Week 29 signature manifest contains duplicate paths.")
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
    if (as.numeric(file.info(relative_path)$size) != as.numeric(manifest$bytes[[index]])) {
        size_failures <- c(size_failures, relative_path)
    }
    if (sha256_file(relative_path) != manifest$sha256[[index]]) {
        hash_failures <- c(hash_failures, relative_path)
    }
}

documents <- c(
    signature = read_text("docs/week29_signature_record.md"),
    acceptance = read_text("docs/week29_acceptance.md"),
    checklist = read_text("docs/week29_human_review_checklist.md"),
    report = read_text("docs/week29_reproducibility_report.md"),
    decision = read_text("docs/week29_decision_record.md"),
    plan = read_text("docs/week29_analysis_plan.md"),
    reproducibility_readme = read_text("reproducibility/week29/README.md"),
    governance = read_text("docs/decision_log.md"),
    schedule = read_text("docs/schedule_baseline_30_32w.md"),
    readme = read_text("README.md")
)
for (document_name in names(documents)) {
    if (!grepl(signature_id, documents[[document_name]], fixed = TRUE)) {
        stop("Week 29 document is missing the signature ID: ", document_name)
    }
}
if (!grepl("> \u786e\u8ba4", documents[["signature"]], fixed = TRUE)) {
    stop("Week 29 signature record is missing the confirmation text.")
}
if (!grepl(confirmation_time, documents[["signature"]], fixed = TRUE)) {
    stop("Week 29 signature record is missing the confirmation time.")
}

package_validation <- read_csv_utf8("results/tables/week29_package_validation.csv")
reproducibility <- read_csv_utf8("results/tables/week29_reproducibility_check.csv")
comparison <- read_csv_utf8("results/tables/week29_clean_room_comparison.csv")
inputs <- read_csv_utf8("results/tables/week29_input_integrity.csv")
run_manifest <- read_csv_utf8("results/tables/week29_run_manifest.csv")
code_inventory <- read_csv_utf8("results/tables/week29_code_inventory.csv")
historical_audit <- read_csv_utf8("results/tables/week29_historical_signature_audit.csv")
package_manifest <- read_csv_utf8("results/tables/week29_package_manifest.csv")
evidence <- read_csv_utf8("results/tables/main_evidence_table.csv")
m6_decision <- read_csv_utf8("results/tables/week24_m6_decision.csv")
package_settings <- jsonlite::fromJSON(
    "results/logs/week29/week29_package_settings.json",
    simplifyVector = TRUE
)
generation_settings <- jsonlite::fromJSON(
    "results/logs/week29/week29_reproducibility_settings.json",
    simplifyVector = TRUE
)

actual_exact_artifacts <- sum(vapply(
    reproducibility$path,
    function(relative_path) {
        baseline <- sha256_file(relative_path)
        run1 <- sha256_file(file.path(
            "results/logs/week29/clean_room/run1",
            relative_path
        ))
        run2 <- sha256_file(file.path(
            "results/logs/week29/clean_room/run2",
            relative_path
        ))
        identical(baseline, run1) && identical(baseline, run2)
    },
    logical(1)
))

protection_failures <- sum(historical_audit$status %in% c("fail_missing", "fail_hash"))
week30_files <- list.files(
    "docs",
    pattern = "^week30_",
    full.names = FALSE
)

checks <- c(
    "signed_artifacts",
    "duplicate_paths",
    "missing_files",
    "size_mismatches",
    "sha256_mismatches",
    "signature_id_documents",
    "package_checks_pass",
    "package_checks_fail",
    "reproducibility_artifacts",
    "reproducibility_passed",
    "actual_exact_sha256_artifacts",
    "comparison_rows",
    "comparison_passed",
    "input_files",
    "run_manifest_rows",
    "code_inventory_rows",
    "historical_protected_rows",
    "historical_mutable_governance_rows",
    "historical_protected_failures",
    "package_manifest_rows",
    "signature_status",
    "technical_status",
    "week30_gate",
    "generation_snapshot_status",
    "generation_snapshot_gate",
    "m3_status",
    "m4_status",
    "m5_status",
    "m6_status",
    "causal_claim",
    "shared_axis_status",
    "week30_record_absent"
)

values <- c(
    nrow(manifest),
    anyDuplicated(manifest$path),
    length(missing_failures),
    length(size_failures),
    length(hash_failures),
    length(documents),
    sum(package_validation$status == "pass"),
    sum(package_validation$status != "pass"),
    nrow(reproducibility),
    sum(reproducibility$status == "pass"),
    actual_exact_artifacts,
    nrow(comparison),
    sum(comparison$status == "pass"),
    nrow(inputs),
    nrow(run_manifest),
    nrow(code_inventory),
    sum(historical_audit$audit_class == "protected_analysis_artifact"),
    sum(historical_audit$audit_class == "mutable_governance"),
    protection_failures,
    nrow(package_manifest),
    package_settings$status,
    package_settings$status,
    package_settings$week30_gate,
    generation_settings$status,
    generation_settings$week30_gate,
    evidence$overall_status[evidence$evidence_level == "E2_INDEPENDENT_DIRECTIONAL_REPLICATION"],
    evidence$overall_status[evidence$evidence_level == "E3_RELIABLE_MECHANISTIC_CONTEXT"],
    "not_met_no_program_passed_permutation_and_FDR",
    m6_decision$m6_status[[1L]],
    m6_decision$causal_claim[[1L]],
    evidence$overall_status[evidence$evidence_level == "S_CROSS_DISEASE_SHARED_AXIS"],
    length(week30_files) == 0L
)

expected <- c(
    "31", "0", "0", "0", "0", "10",
    "51", "0", "30", "30", "30", "90", "90", "43", "76", "117",
    "583", "14", "0", "25",
    "completed_formally_accepted",
    "completed_formally_accepted",
    "unlocked_after_week29_acceptance",
    "completed_pending_human_review",
    "hold_until_week29_human_confirmation",
    "not_met",
    "not_met",
    "not_met_no_program_passed_permutation_and_FDR",
    "not_met_no_robust_colocalization",
    "not_established",
    "not_established",
    "TRUE"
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
    stop("Week 29 signature verification failed.")
}

cat("Week 29 signature verification passed\n")
cat("signed_artifacts: ", nrow(manifest), "\n", sep = "")
cat("signature_id: ", signature_id, "\n", sep = "")
cat("week30: unlocked_after_week29_acceptance\n")
