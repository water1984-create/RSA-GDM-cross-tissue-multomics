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
    stop("Run the Week 25 signature builder from the RSA_GDM_project root.")
}

artifact_paths <- c(
    "analysis/08_paper/82_week25_evidence_grading.R",
    "analysis/08_paper/83_verify_week25_reproducibility.ps1",
    "analysis/08_paper/84_build_week25_signature.R",
    "analysis/08_paper/85_verify_week25_signature.R",
    "docs/week25_analysis_plan.md",
    "docs/week25_evidence_grading_report.md",
    "docs/week25_main_figure_design.md",
    "docs/week25_manuscript_outline.md",
    "docs/week25_decision_record.md",
    "docs/week25_acceptance.md",
    "docs/week25_human_review_checklist.md",
    "docs/week25_signature_record.md",
    "results/tables/week25_input_integrity.csv",
    "results/tables/main_evidence_table.csv",
    "results/tables/week25_evidence_matrix.csv",
    "results/tables/week25_candidate_master.csv",
    "results/tables/week25_claim_boundary_matrix.csv",
    "results/tables/week25_figure_panel_plan.csv",
    "results/tables/week25_publication_readiness.csv",
    "results/tables/week25_validation.csv",
    "results/tables/week25_reproducibility_check.csv",
    "results/tables/week25_run_manifest.csv",
    "results/logs/week25/week25_evidence_settings.json",
    "figures/week25_main_figure_map.png"
)

missing_paths <- artifact_paths[!file.exists(artifact_paths)]
if (length(missing_paths) > 0L) {
    stop(
        "Week 25 signature artifacts are missing: ",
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

manifest_path <- "results/tables/week25_signature_manifest.csv"
utils::write.csv(
    artifact_info,
    file = manifest_path,
    row.names = FALSE,
    quote = TRUE,
    na = "",
    fileEncoding = "UTF-8"
)

cat("Week 25 signature manifest built\n")
cat("manifest: ", manifest_path, "\n", sep = "")
cat("signed_artifacts: ", nrow(artifact_info), "\n", sep = "")
