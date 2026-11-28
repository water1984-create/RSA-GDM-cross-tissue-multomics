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
    stop("Run the Week 17 signature builder from the RSA_GDM_project root.")
}

artifact_paths <- c(
    "analysis/05_methylation/50_download_week17_gse200659.ps1",
    "analysis/05_methylation/51_build_week17_sample_map.py",
    "analysis/05_methylation/52_build_week17_epic_annotation.R",
    "analysis/05_methylation/53_week17_gse200659_analysis.py",
    "analysis/05_methylation/54_verify_week17_reproducibility.ps1",
    "analysis/05_methylation/55_build_week17_signature.R",
    "analysis/05_methylation/56_verify_week17_signature.R",
    "access_log_week17.csv",
    "data/metadata/gse200659_sample_map.csv",
    "data/processed/week17/annotation/gse200659_epic_hg19_annotation.tsv.gz",
    "data/processed/week17/gse200659_latent_component_scores.csv",
    "docs/week17_analysis_decision_record.md",
    "docs/week17_analysis_plan.md",
    "docs/week17_acceptance.md",
    "docs/week17_decision_record.md",
    "docs/week17_gdm_external_methylation_report.md",
    "docs/week17_human_review_checklist.md",
    "docs/week17_signature_record.md",
    "docs/schedule_baseline_30_32w.md",
    "results/logs/week17/week17_analysis_settings.json",
    "results/tables/week17_gse200659_download_audit.csv",
    "results/tables/week17_gse200659_download_manifest.csv",
    "results/tables/week17_gse200659_sample_map_audit.csv",
    "results/tables/week17_gse200659_probe_annotation_audit.csv",
    "results/tables/week17_gse200659_dmp_all.csv",
    "results/tables/week17_gse200659_dmp_significant.csv",
    "results/tables/week17_gse200659_dmp_sensitivity_significant.csv",
    "results/tables/week17_gse200659_sample_qc.csv",
    "results/tables/week17_gse200659_pca_variance.csv",
    "results/tables/week17_cpg_direction_concordance.csv",
    "results/tables/week17_cpg_replication_summary.csv",
    "results/tables/week17_eqtm_external_evidence.csv",
    "results/tables/week17_eqtm_external_gene_summary.csv",
    "results/tables/week17_program_external_overlap.csv",
    "results/tables/week17_epigenetic_evidence_summary.csv",
    "results/tables/week17_gse200659_validation.csv",
    "results/tables/week17_gse200659_run_manifest.csv",
    "results/tables/week17_gse200659_reproducibility_check.csv",
    "figures/week17_gse200659_external_evidence.png",
    "figures/week17_gse200659_program_overlap.png"
)

missing_paths <- artifact_paths[!file.exists(artifact_paths)]
if (length(missing_paths) > 0L) {
    stop(
        "Week 17 signature artifacts are missing: ",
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

manifest_path <- "results/tables/week17_signature_manifest.csv"
utils::write.csv(
    artifact_info,
    file = manifest_path,
    row.names = FALSE,
    quote = TRUE,
    na = ""
)

cat("Week 17 signature manifest built\n")
cat("manifest: ", manifest_path, "\n", sep = "")
cat("signed_artifacts: ", nrow(artifact_info), "\n", sep = "")
