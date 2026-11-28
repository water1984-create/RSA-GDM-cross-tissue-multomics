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
    stop("Run the Week 19 signature builder from the RSA_GDM_project root.")
}

artifact_paths <- c(
    "analysis/06_integration/63_week19_multimodal_evidence.R",
    "analysis/06_integration/64_verify_week19_reproducibility.ps1",
    "analysis/06_integration/65_build_week19_signature.R",
    "analysis/06_integration/66_verify_week19_signature.R",
    "docs/week19_analysis_plan.md",
    "docs/week19_decision_record.md",
    "docs/week19_multimodal_evidence_report.md",
    "docs/week19_acceptance.md",
    "docs/week19_human_review_checklist.md",
    "docs/week19_signature_record.md",
    "docs/decision_log.md",
    "docs/schedule_baseline_30_32w.md",
    "docs/snapshots/week17_schedule_baseline_30_32w.md",
    "docs/snapshots/week17_schedule_baseline_30_32w.provenance.csv",
    "docs/snapshots/week18_decision_log.md",
    "docs/snapshots/week18_schedule_baseline_30_32w.md",
    "docs/snapshots/week18_signed_live_documents.provenance.csv",
    "results/tables/week19_candidate_axis_evidence.csv",
    "results/tables/week19_multimodal_evidence_matrix.csv",
    "results/tables/week19_m4_criterion_audit.csv",
    "results/tables/week19_input_integrity_audit.csv",
    "results/tables/week19_live_document_snapshot_audit.csv",
    "results/tables/week19_week17_signature_snapshot_audit.csv",
    "results/tables/week19_validation.csv",
    "results/tables/week19_run_manifest.csv",
    "results/tables/week19_reproducibility_check.csv",
    "results/logs/week19/week19_analysis_settings.json",
    "figures/week19_multimodal_evidence.png"
)

missing_paths <- artifact_paths[!file.exists(artifact_paths)]
if (length(missing_paths) > 0L) {
    stop(
        "Week 19 signature artifacts are missing: ",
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

manifest_path <- "results/tables/week19_signature_manifest.csv"
utils::write.csv(
    artifact_info,
    file = manifest_path,
    row.names = FALSE,
    quote = TRUE,
    na = ""
)

cat("Week 19 signature manifest built\n")
cat("manifest: ", manifest_path, "\n", sep = "")
cat("signed_artifacts: ", nrow(artifact_info), "\n", sep = "")
