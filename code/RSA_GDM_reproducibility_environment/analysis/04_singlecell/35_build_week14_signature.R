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
    stop("Run the Week 14 signature builder from the RSA_GDM_project root.", call. = FALSE)
}

artifact_paths <- c(
    "analysis/04_singlecell/32_rpl_singlecell_pseudobulk.py",
    "analysis/04_singlecell/33_rpl_singlecell_localization.R",
    "analysis/04_singlecell/34_verify_week14_reproducibility.ps1",
    "analysis/04_singlecell/35_build_week14_signature.R",
    "analysis/04_singlecell/36_verify_week14_signature.R",
    "analysis/00_setup/analysis_lock_v1.md",
    "results/tables/lock_v1/rpl_candidate_genes.csv",
    "results/tables/lock_v1/lock_v1_table_manifest.csv",
    "docs/week14_rpl_singlecell_localization_report.md",
    "docs/week14_acceptance.md",
    "docs/week14_decision_record.md",
    "docs/week14_human_review_checklist.md",
    "docs/week14_signature_record.md",
    "results/logs/week14_reproducibility/README.md",
    "results/logs/week14_reproducibility/sha256_run1.csv",
    "results/logs/week14_reproducibility/sha256_run2.csv",
    "results/logs/week14/week14_localization_settings.json",
    "results/tables/week14_rpl_pseudobulk_sample_metadata.csv",
    "results/tables/week14_rpl_pseudobulk_celltype_qc.csv",
    "results/tables/week14_rpl_pseudobulk_matrix_manifest.csv",
    "results/tables/week14_rpl_preprocessing_validation.csv",
    "results/tables/week14_rpl_celltype_de_results.csv",
    "results/tables/week14_rpl_celltype_candidate_evidence.csv",
    "results/tables/week14_rpl_celltype_localization.csv",
    "results/tables/week14_rpl_celltype_model_diagnostics.csv",
    "results/tables/week14_rpl_celltype_gene_set_enrichment.csv",
    "results/tables/week14_rpl_singlecell_validation.csv",
    "results/tables/week14_rpl_singlecell_run_manifest.csv",
    "results/tables/week14_rpl_singlecell_reproducibility_check.csv",
    "figures/week14_rpl_celltype_localization.png"
)

missing_paths <- artifact_paths[!file.exists(artifact_paths)]
if (length(missing_paths) > 0L) {
    stop(
        "Week 14 signature artifacts are missing: ",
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

manifest_path <- "results/tables/week14_signature_manifest.csv"
utils::write.csv(
    artifact_info,
    file = manifest_path,
    row.names = FALSE,
    quote = TRUE,
    na = ""
)

cat("Week 14 signature manifest built\n")
cat("manifest: ", manifest_path, "\n", sep = "")
cat("signed_artifacts: ", nrow(artifact_info), "\n", sep = "")
