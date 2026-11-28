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
    stop("Run the Week 11 signature builder from the RSA_GDM_project root.", call. = FALSE)
}

artifact_paths <- c(
    "access_log.csv",
    "analysis/00_setup/environment.md",
    "analysis/03_replication/18_prepare_hta20_annotation.ps1",
    "analysis/03_replication/19_gdm_external_replication.R",
    "analysis/03_replication/20_verify_week11_reproducibility.ps1",
    "analysis/03_replication/21_build_week11_signature.R",
    "analysis/03_replication/22_verify_week11_signature.R",
    "data_manifest.csv",
    "docs/week11_acceptance.md",
    "docs/week11_decision_record.md",
    "docs/week11_gdm_external_replication_report.md",
    "docs/week11_human_review_checklist.md",
    "results/logs/week11_reproducibility/README.md",
    "results/logs/week11_reproducibility/sha256_run1.csv",
    "results/logs/week11_reproducibility/sha256_run2.csv",
    "results/tables/gdm_external_annotation_mapping.csv",
    "results/tables/gdm_external_audit.csv",
    "results/tables/gdm_external_direction_summary.csv",
    "results/tables/gdm_external_gene_effects.csv",
    "results/tables/gdm_external_pathway_scores.csv",
    "results/tables/gdm_external_pathway_stability.csv",
    "results/tables/gdm_external_pathway_summary.csv",
    "results/tables/gdm_external_reproducibility_check.csv",
    "results/tables/gdm_external_run_manifest.csv",
    "results/tables/gdm_external_subject_effects.csv",
    "results/tables/gdm_external_validation.csv",
    "results/tables/gdm_external_whole_transcriptome_summary.csv"
)

missing_paths <- artifact_paths[!file.exists(artifact_paths)]
if (length(missing_paths) > 0L) {
    stop(
        "Week 11 signature artifacts are missing: ",
        paste(missing_paths, collapse = ", "),
        call. = FALSE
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

manifest_path <- "results/tables/week11_signature_manifest.csv"
utils::write.csv(
    artifact_info,
    file = manifest_path,
    row.names = FALSE,
    quote = TRUE,
    na = ""
)

cat("Week 11 signature manifest built\n")
cat("manifest: ", manifest_path, "\n", sep = "")
cat("signed_artifacts: ", nrow(artifact_info), "\n", sep = "")
