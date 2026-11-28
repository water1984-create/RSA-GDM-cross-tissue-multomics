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
    stop("Run the Week 16 signature builder from the RSA_GDM_project root.", call. = FALSE)
}

artifact_paths <- c(
    "analysis/05_methylation/42_download_week16_gse203169.ps1",
    "analysis/05_methylation/42b_download_week16_placenta_bedgraphs.ps1",
    "analysis/05_methylation/43_build_week16_sample_map.py",
    "analysis/05_methylation/44_build_week16_hg19_annotation.R",
    "analysis/05_methylation/45_build_week16_methylation_matrices.py",
    "analysis/05_methylation/46_week16_gdm_eqtm_analysis.py",
    "analysis/05_methylation/47_verify_week16_reproducibility.ps1",
    "analysis/05_methylation/48_build_week16_signature.R",
    "analysis/05_methylation/49_verify_week16_signature.R",
    "analysis/00_setup/analysis_lock_v1.md",
    "access_log.csv",
    "data/metadata/gdm_week16_donor_map.csv",
    "data/metadata/gdm_week16_sample_map.csv",
    "results/tables/week15_signature_manifest.csv",
    "docs/week16_gdm_expression_methylation_report.md",
    "docs/week16_acceptance.md",
    "docs/week16_decision_record.md",
    "docs/week16_human_review_checklist.md",
    "docs/week16_signature_record.md",
    "results/logs/week16_reproducibility/sha256_run1.csv",
    "results/logs/week16_reproducibility/sha256_run2.csv",
    "results/logs/week16_reproducibility/sha256_differences.csv",
    "results/logs/week16/week16_methylation_settings.json",
    "results/logs/week16/week16_eqtm_settings.json",
    "results/tables/week16_eqtm_all_pairs.csv",
    "results/tables/week16_eqtm_gene_summary.csv",
    "results/tables/week16_eqtm_lodo_stability.csv",
    "results/tables/week16_eqtm_nominal_signals.csv",
    "results/tables/week16_eqtm_program_overlap.csv",
    "results/tables/week16_eqtm_run_manifest.csv",
    "results/tables/week16_eqtm_summary.csv",
    "results/tables/week16_eqtm_validation.csv",
    "results/tables/week16_gdm_dmp_coverage_sensitivity.csv",
    "results/tables/week16_gdm_dmp_eqtm_overlap.csv",
    "results/tables/week16_gdm_dmp_fdr10_sensitivity.csv",
    "results/tables/week16_gdm_dmp_significant.csv",
    "results/tables/week16_gdm_dmp_summary.csv",
    "results/tables/week16_gdm_eqtm_sample_map_audit.csv",
    "results/tables/week16_gene_annotation_audit.csv",
    "results/tables/week16_gse203169_download_audit.csv",
    "results/tables/week16_gse203169_download_manifest.csv",
    "results/tables/week16_methylation_cpg_qc.csv",
    "results/tables/week16_methylation_run_manifest.csv",
    "results/tables/week16_methylation_sample_qc.csv",
    "results/tables/week16_methylation_validation.csv",
    "results/tables/week16_multimodal_reproducibility_check.csv",
    "figures/week16_gdm_methylation_qc.png",
    "figures/week16_gdm_dmp_qq.png",
    "figures/week16_gdm_eqtm_coupling.png",
    "data/processed/week16/annotation/hg19_longest_transcript_annotation.tsv",
    "data/processed/week16/methylation/week16_placenta_mvalue.tsv.gz",
    "data/processed/week16/methylation/week16_placenta_coverage.tsv.gz",
    "data/processed/week16/methylation/week16_placenta_cpg_index.tsv.gz",
    "data/processed/week16/methylation/week16_gdm_dmp_all.tsv.gz",
    "data/processed/week16/methylation/week16_gdm_dmp_coverage5_all.tsv.gz"
)

missing_paths <- artifact_paths[!file.exists(artifact_paths)]
if (length(missing_paths) > 0L) {
    stop(
        "Week 16 signature artifacts are missing: ",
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

manifest_path <- "results/tables/week16_signature_manifest.csv"
utils::write.csv(
    artifact_info,
    file = manifest_path,
    row.names = FALSE,
    quote = TRUE,
    na = ""
)

cat("Week 16 signature manifest built\n")
cat("manifest: ", manifest_path, "\n", sep = "")
cat("signed_artifacts: ", nrow(artifact_info), "\n", sep = "")
