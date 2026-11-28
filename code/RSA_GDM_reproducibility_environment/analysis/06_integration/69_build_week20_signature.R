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
    stop("Run the Week 20 signature builder from the RSA_GDM_project root.")
}

artifact_paths <- c(
    "analysis/06_integration/67_week20_program_overlap.R",
    "analysis/06_integration/68_verify_week20_reproducibility.ps1",
    "analysis/06_integration/69_build_week20_signature.R",
    "analysis/06_integration/70_verify_week20_signature.R",
    "docs/week20_analysis_plan.md",
    "docs/week20_shared_program_report.md",
    "docs/week20_decision_record.md",
    "docs/week20_acceptance.md",
    "docs/week20_human_review_checklist.md",
    "docs/week20_signature_record.md",
    "docs/snapshots/week19_decision_log.md",
    "docs/snapshots/week19_schedule_baseline_30_32w.md",
    "docs/snapshots/week19_signed_live_documents.provenance.csv",
    "results/tables/week20_frozen_program_inventory.csv",
    "results/tables/week20_shared_program_table.csv",
    "results/tables/week20_program_overlap_audit.csv",
    "results/tables/week20_collection_overlap_summary.csv",
    "results/tables/week20_input_integrity_audit.csv",
    "results/tables/week20_week19_signature_snapshot_audit.csv",
    "results/tables/week20_validation.csv",
    "results/tables/week20_run_manifest.csv",
    "results/tables/week20_reproducibility_check.csv",
    "results/logs/week20/week20_analysis_settings.json",
    "figures/week20_shared_program_map.png"
)

missing_paths <- artifact_paths[!file.exists(artifact_paths)]
if (length(missing_paths) > 0L) {
    stop(
        "Week 20 signature artifacts are missing: ",
        paste(missing_paths, collapse = ", ")
    )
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

manifest_path <- "results/tables/week20_signature_manifest.csv"
utils::write.csv(
    artifact_info,
    file = manifest_path,
    row.names = FALSE,
    quote = TRUE,
    na = ""
)

cat("Week 20 signature manifest built\n")
cat("manifest: ", manifest_path, "\n", sep = "")
cat("signed_artifacts: ", nrow(artifact_info), "\n", sep = "")
