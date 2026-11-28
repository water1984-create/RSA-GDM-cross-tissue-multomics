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
    stop("Run the Week 15 signature builder from the RSA_GDM_project root.", call. = FALSE)
}

artifact_paths <- c(
    "analysis/04_singlecell/37_gdm_singlecell_pseudobulk.py",
    "analysis/04_singlecell/38_gdm_singlecell_localization.R",
    "analysis/04_singlecell/39_verify_week15_reproducibility.ps1",
    "analysis/04_singlecell/40_build_week15_signature.R",
    "analysis/04_singlecell/41_verify_week15_signature.R",
    "analysis/00_setup/analysis_lock_v1.md",
    "results/tables/lock_v1/gdm_candidate_genes.csv",
    "results/tables/lock_v1/gdm_candidate_pathways.csv",
    "results/tables/lock_v1/lock_v1_table_manifest.csv",
    "results/tables/week8_run_manifest.csv",
    "results/tables/gdm_pathways.csv",
    "results/tables/gdm_de_results.csv",
    "results/tables/week13_singlecell_cluster_annotation.csv",
    "results/tables/week13_singlecell_celltype_counts_by_library.csv",
    "results/tables/week14_signature_manifest.csv",
    "docs/week15_gdm_singlecell_localization_report.md",
    "docs/week15_acceptance.md",
    "docs/week15_decision_record.md",
    "docs/week15_human_review_checklist.md",
    "docs/week15_signature_record.md",
    "results/logs/week15_reproducibility/README.md",
    "results/logs/week15_reproducibility/sha256_run1.csv",
    "results/logs/week15_reproducibility/sha256_run2.csv",
    "results/logs/week15/week15_preprocessing_settings.json",
    "results/logs/week15/week15_localization_settings.json",
    "results/tables/week15_gdm_pseudobulk_sample_metadata.csv",
    "results/tables/week15_gdm_pseudobulk_celltype_qc.csv",
    "results/tables/week15_gdm_pseudobulk_matrix_manifest.csv",
    "results/tables/week15_gdm_preprocessing_validation.csv",
    "results/tables/week15_gdm_celltype_de_results.csv",
    "results/tables/week15_gdm_pathway_localization.csv",
    "results/tables/week15_gdm_celltype_localization.csv",
    "results/tables/week15_gdm_celltype_model_diagnostics.csv",
    "results/tables/week15_gdm_pathway_summary.csv",
    "results/tables/week15_gdm_singlecell_validation.csv",
    "results/tables/week15_gdm_singlecell_run_manifest.csv",
    "results/tables/week15_gdm_singlecell_reproducibility_check.csv",
    "figures/week15_gdm_cell_program_positioning.png",
    "data/processed/week15/pseudobulk/week15_gdm_placenta_marker_supported_pseudobulk_counts.tsv.gz",
    "data/processed/week15/pseudobulk/week15_gdm_placenta_marker_plus_provisional_pseudobulk_counts.tsv.gz"
)

missing_paths <- artifact_paths[!file.exists(artifact_paths)]
if (length(missing_paths) > 0L) {
    stop(
        "Week 15 signature artifacts are missing: ",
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

manifest_path <- "results/tables/week15_signature_manifest.csv"
utils::write.csv(
    artifact_info,
    file = manifest_path,
    row.names = FALSE,
    quote = TRUE,
    na = ""
)

cat("Week 15 signature manifest built\n")
cat("manifest: ", manifest_path, "\n", sep = "")
cat("signed_artifacts: ", nrow(artifact_info), "\n", sep = "")
