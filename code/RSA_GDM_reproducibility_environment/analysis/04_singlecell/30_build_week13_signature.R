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
    stop("Run the Week 13 signature builder from the RSA_GDM_project root.", call. = FALSE)
}

artifact_paths <- c(
    "analysis/04_singlecell/27_download_week13_singlecell.py",
    "analysis/04_singlecell/28_singlecell_qc_annotation.py",
    "analysis/04_singlecell/29_verify_week13_reproducibility.ps1",
    "analysis/04_singlecell/30_build_week13_signature.R",
    "analysis/04_singlecell/31_verify_week13_signature.R",
    "data/metadata/week13_singlecell_sample_map.csv",
    "docs/week13_acceptance.md",
    "docs/week13_decision_record.md",
    "docs/week13_human_review_checklist.md",
    "docs/week13_singlecell_qc_annotation_report.md",
    "results/logs/week13_reproducibility/README.md",
    "results/logs/week13_reproducibility/sha256_run1.csv",
    "results/logs/week13_reproducibility/sha256_run2.csv",
    "results/tables/week13_singlecell_cluster_annotation.csv",
    "results/tables/week13_singlecell_cluster_markers.csv",
    "results/tables/week13_singlecell_celltype_counts_by_library.csv",
    "results/tables/week13_singlecell_download_audit.csv",
    "results/tables/week13_singlecell_download_manifest.csv",
    "results/tables/week13_singlecell_download_pending.csv",
    "results/tables/week13_singlecell_donor_qc.csv",
    "results/tables/week13_singlecell_input_audit.csv",
    "results/tables/week13_singlecell_library_qc.csv",
    "results/tables/week13_singlecell_reproducibility_check.csv",
    "results/tables/week13_singlecell_run_manifest.csv",
    "results/tables/week13_singlecell_stratum_summary.csv",
    "results/tables/week13_singlecell_validation.csv",
    "figures/week13_singlecell_qc_by_library.png",
    "figures/week13_singlecell_rpl_decidua_marker_heatmap.png",
    "figures/week13_singlecell_rpl_decidua_umap.png",
    "figures/week13_singlecell_rpl_villi_marker_heatmap.png",
    "figures/week13_singlecell_rpl_villi_umap.png",
    "figures/week13_singlecell_gdm_placenta_marker_heatmap.png",
    "figures/week13_singlecell_gdm_placenta_umap.png"
)

missing_paths <- artifact_paths[!file.exists(artifact_paths)]
if (length(missing_paths) > 0L) {
    stop(
        "Week 13 signature artifacts are missing: ",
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

manifest_path <- "results/tables/week13_signature_manifest.csv"
utils::write.csv(
    artifact_info,
    file = manifest_path,
    row.names = FALSE,
    quote = TRUE,
    na = ""
)

cat("Week 13 signature manifest built\n")
cat("manifest: ", manifest_path, "\n", sep = "")
cat("signed_artifacts: ", nrow(artifact_info), "\n", sep = "")
