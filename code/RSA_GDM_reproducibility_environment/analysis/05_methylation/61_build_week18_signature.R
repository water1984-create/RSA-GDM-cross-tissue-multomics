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
    stop("Run the Week 18 signature builder from the RSA_GDM_project root.")
}

artifact_paths <- c(
    "analysis/05_methylation/57_download_week18_data.ps1",
    "analysis/05_methylation/58_build_week18_sample_maps.py",
    "analysis/05_methylation/59_week18_rpl_methylation_analysis.R",
    "analysis/05_methylation/60_verify_week18_reproducibility.ps1",
    "analysis/05_methylation/61_build_week18_signature.R",
    "analysis/05_methylation/62_verify_week18_signature.R",
    "data/metadata/gse198700_sample_map.csv",
    "data/metadata/gse43256_sample_map.csv",
    "data/metadata/gse113600_sample_map.csv",
    "data/processed/week18/annotation/gpl13534_annotation.tsv.gz",
    "data/processed/week18/annotation/gpl8490_annotation.tsv.gz",
    "data/processed/week18/dmp/week18_villi_dmp_all.tsv.gz",
    "data/processed/week18/dmp/week18_decidua_dmp_all.tsv.gz",
    "data/processed/week18/dmp/week18_paired_dmp_all.tsv.gz",
    "data/processed/week18/dmp/week18_gse43256_dmp_all.tsv.gz",
    "docs/week18_analysis_plan.md",
    "docs/week18_analysis_decision_record.md",
    "docs/week18_rpl_methylation_report.md",
    "docs/week18_decision_record.md",
    "docs/week18_acceptance.md",
    "docs/week18_human_review_checklist.md",
    "docs/week18_signature_record.md",
    "docs/decision_log.md",
    "docs/schedule_baseline_30_32w.md",
    "results/tables/week18_download_audit.csv",
    "results/tables/week18_download_manifest.csv",
    "results/tables/week18_gse198700_sample_map_audit.csv",
    "results/tables/week18_gse43256_sample_map_audit.csv",
    "results/tables/week18_gse113600_sample_map_audit.csv",
    "results/tables/week18_platform_annotation_audit.csv",
    "results/tables/week18_gse198700_sample_qc.csv",
    "results/tables/week18_gse198700_dmp_villi.csv",
    "results/tables/week18_gse198700_dmp_villi_sensitivity.csv",
    "results/tables/week18_gse198700_dmp_decidua.csv",
    "results/tables/week18_gse198700_dmp_decidua_sensitivity.csv",
    "results/tables/week18_gse198700_dmp_paired.csv",
    "results/tables/week18_gse198700_dmp_paired_sensitivity.csv",
    "results/tables/week18_gse43256_dmp.csv",
    "results/tables/week18_gse43256_external_direction.csv",
    "results/tables/week18_gse113600_descriptive_direction.csv",
    "results/tables/week18_rpl_methylation_evidence_summary.csv",
    "results/tables/week18_validation.csv",
    "results/tables/week18_run_manifest.csv",
    "results/tables/week18_rpl_methylation_reproducibility_check.csv",
    "figures/week18_rpl_methylation_qc.png",
    "figures/week18_rpl_methylation_evidence.png",
    "results/logs/week18/week18_analysis_settings.json"
)

missing_paths <- artifact_paths[!file.exists(artifact_paths)]
if (length(missing_paths) > 0L) {
    stop(
        "Week 18 signature artifacts are missing: ",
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

manifest_path <- "results/tables/week18_signature_manifest.csv"
utils::write.csv(
    artifact_info,
    file = manifest_path,
    row.names = FALSE,
    quote = TRUE,
    na = ""
)

cat("Week 18 signature manifest built\n")
cat("manifest: ", manifest_path, "\n", sep = "")
cat("signed_artifacts: ", nrow(artifact_info), "\n", sep = "")
