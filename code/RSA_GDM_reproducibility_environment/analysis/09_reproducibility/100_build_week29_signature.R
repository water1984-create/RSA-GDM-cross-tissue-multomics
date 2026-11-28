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
    stop("Run the Week 29 signature builder from the RSA_GDM_project root.")
}

signature_id <- "W29-ACC-20261121-161353"
confirmation_time <- "2026-11-21T16:13:53+08:00"

artifact_paths <- c(
    "analysis/09_reproducibility/98_verify_week29_reproducibility.ps1",
    "analysis/09_reproducibility/99_build_week29_package.ps1",
    "analysis/09_reproducibility/100_build_week29_signature.R",
    "analysis/09_reproducibility/101_verify_week29_signature.R",
    "docs/week29_analysis_plan.md",
    "docs/week29_reproducibility_report.md",
    "docs/week29_decision_record.md",
    "docs/week29_human_review_checklist.md",
    "docs/week29_software_environment.md",
    "docs/week29_acceptance.md",
    "docs/week29_signature_record.md",
    "reproducibility/week29/README.md",
    "reproducibility/week29/run_all.ps1",
    "reproducibility/week29/inputs_manifest.csv",
    "reproducibility/week29/outputs_manifest.csv",
    "reproducibility/week29/environment/software_versions.csv",
    "results/tables/week29_clean_room_comparison.csv",
    "results/tables/week29_reproducibility_check.csv",
    "results/tables/week29_input_integrity.csv",
    "results/tables/week29_run_manifest.csv",
    "results/tables/week29_environment.csv",
    "results/tables/week29_code_inventory.csv",
    "results/tables/week29_cleanup_audit.csv",
    "results/tables/week29_historical_signature_audit.csv",
    "results/tables/week29_package_manifest.csv",
    "results/tables/week29_package_validation.csv",
    "results/logs/week29/week29_reproducibility_settings.json",
    "results/logs/week29/week29_package_settings.json",
    "README.md",
    "docs/schedule_baseline_30_32w.md",
    "docs/decision_log.md"
)

missing_paths <- artifact_paths[!file.exists(artifact_paths)]
if (length(missing_paths) > 0L) {
    stop(
        "Week 29 signature artifacts are missing: ",
        paste(missing_paths, collapse = ", ")
    )
}

read_text <- function(path) {
    paste(readLines(path, warn = FALSE, encoding = "UTF-8"), collapse = "\n")
}

signature_record <- read_text("docs/week29_signature_record.md")
acceptance_record <- read_text("docs/week29_acceptance.md")
if (!grepl(signature_id, signature_record, fixed = TRUE)) {
    stop("Week 29 signature record is missing the signature ID.")
}
if (!grepl("SIGNED_AND_ACCEPTED", signature_record, fixed = TRUE)) {
    stop("Week 29 signature record is missing SIGNED_AND_ACCEPTED.")
}
if (!grepl("> \u786e\u8ba4", signature_record, fixed = TRUE)) {
    stop("Week 29 signature record is missing the confirmation text.")
}
if (!grepl(confirmation_time, signature_record, fixed = TRUE)) {
    stop("Week 29 signature record is missing the confirmation time.")
}
if (!grepl(signature_id, acceptance_record, fixed = TRUE)) {
    stop("Week 29 acceptance record is missing the signature ID.")
}

package_validation <- utils::read.csv(
    "results/tables/week29_package_validation.csv",
    check.names = FALSE,
    stringsAsFactors = FALSE
)
package_settings <- jsonlite::fromJSON(
    "results/logs/week29/week29_package_settings.json",
    simplifyVector = TRUE
)
if (nrow(package_validation) != 51L || any(package_validation$status != "pass")) {
    stop("Week 29 package validation must be 51/51 pass before signing.")
}
if (package_settings$status != "completed_formally_accepted") {
    stop("Week 29 package settings must be in accepted mode before signing.")
}
if (package_settings$week30_gate != "unlocked_after_week29_acceptance") {
    stop("Week 29 package settings must record the unlocked Week 30 gate.")
}
if (package_settings$package_manifest_rows != 25L) {
    stop("Week 29 package manifest must contain 25 artifacts before signing.")
}

artifact_info <- data.frame(
    path = artifact_paths,
    bytes = as.numeric(file.info(artifact_paths)$size),
    sha256 = toupper(vapply(
        artifact_paths,
        digest::digest,
        character(1),
        algo = "sha256",
        file = TRUE,
        serialize = FALSE
    )),
    stringsAsFactors = FALSE,
    check.names = FALSE
)

manifest_path <- "results/tables/week29_signature_manifest.csv"
utils::write.csv(
    artifact_info,
    file = manifest_path,
    row.names = FALSE,
    quote = TRUE,
    na = "",
    fileEncoding = "UTF-8"
)

cat("Week 29 signature manifest built\n")
cat("manifest: ", manifest_path, "\n", sep = "")
cat("signed_artifacts: ", nrow(artifact_info), "\n", sep = "")
cat("signature_id: ", signature_id, "\n", sep = "")
