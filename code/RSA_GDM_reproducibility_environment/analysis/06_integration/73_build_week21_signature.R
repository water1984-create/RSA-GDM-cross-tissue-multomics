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
    stop("Run the Week 21 signature builder from the RSA_GDM_project root.")
}

artifact_paths <- c(
    "analysis/06_integration/71_week21_program_permutation.R",
    "analysis/06_integration/72_verify_week21_reproducibility.ps1",
    "analysis/06_integration/73_build_week21_signature.R",
    "analysis/06_integration/74_verify_week21_signature.R",
    "docs/week21_analysis_plan.md",
    "docs/week21_program_permutation_report.md",
    "docs/week21_decision_record.md",
    "docs/week21_acceptance.md",
    "docs/week21_human_review_checklist.md",
    "docs/week21_signature_record.md",
    "results/tables/week21_input_integrity_audit.csv",
    "results/tables/week21_frozen_program_gene_mapping.csv",
    "results/tables/week21_matching_background.csv",
    "results/tables/week21_program_permutation_results.csv",
    "results/tables/week21_null_coherence_summary.csv",
    "results/tables/week21_convergence_candidates.csv",
    "results/tables/week21_candidate_axis_evidence.csv",
    "results/tables/week21_m5_criterion_audit.csv",
    "results/tables/week21_validation.csv",
    "results/tables/week21_run_manifest.csv",
    "results/tables/week21_reproducibility_check.csv",
    "results/logs/week21/week21_analysis_settings.json",
    "figures/week21_permutation_and_m5_audit.png"
)

missing_paths <- artifact_paths[!file.exists(artifact_paths)]
if (length(missing_paths) > 0L) {
    stop(
        "Week 21 signature artifacts are missing: ",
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

manifest_path <- "results/tables/week21_signature_manifest.csv"
utils::write.csv(
    artifact_info,
    file = manifest_path,
    row.names = FALSE,
    quote = TRUE,
    na = "",
    fileEncoding = "UTF-8"
)

cat("Week 21 signature manifest built\n")
cat("manifest: ", manifest_path, "\n", sep = "")
cat("signed_artifacts: ", nrow(artifact_info), "\n", sep = "")
