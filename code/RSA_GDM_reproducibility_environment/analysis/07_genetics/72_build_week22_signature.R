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
    stop("Run the Week 22 signature builder from the RSA_GDM_project root.")
}

artifact_paths <- c(
    "analysis/00_setup/00_download_week22_gwas.ps1",
    "analysis/00_setup/00_download_week22_hum0197_segmented.ps1",
    "analysis/07_genetics/70_week22_genetic_audit.R",
    "analysis/07_genetics/71_verify_week22_reproducibility.ps1",
    "analysis/07_genetics/72_build_week22_signature.R",
    "analysis/07_genetics/73_verify_week22_signature.R",
    "docs/week22_analysis_plan.md",
    "docs/week22_gwas_mr_readiness_report.md",
    "docs/week22_decision_record.md",
    "docs/week22_acceptance.md",
    "docs/week22_human_review_checklist.md",
    "docs/week22_signature_record.md",
    "results/tables/week22_allele_harmonisation_audit.csv",
    "results/tables/week22_candidate_instruments_preclump.csv",
    "results/tables/week22_download_manifest.csv",
    "results/tables/week22_evidence_source_manifest.csv",
    "results/tables/week22_feasibility_decision.csv",
    "results/tables/week22_gwas_file_integrity.csv",
    "results/tables/week22_gwas_schema_audit.csv",
    "results/tables/week22_gwas_value_audit.csv",
    "results/tables/week22_instruments_clumped.csv",
    "results/tables/week22_ld_pairwise_audit.csv",
    "results/tables/week22_ld_reference_audit.csv",
    "results/tables/week22_ld_reference_files.csv",
    "results/tables/week22_mr_results.csv",
    "results/tables/week22_mr_sensitivity.csv",
    "results/tables/week22_reproducibility_check.csv",
    "results/tables/week22_rpl_remote_archive_inventory.csv",
    "results/tables/week22_run_manifest.csv",
    "results/tables/week22_trait_ancestry_overlap_audit.csv",
    "results/tables/week22_validation.csv",
    "results/logs/week22/week22_analysis_settings.json",
    "figures/week22_mr_data_audit.png",
    "data/processed/reference/week22_1000g_eas/chr11_GRCh37_92614547_92777089.rds",
    "data/processed/reference/week22_1000g_eas/chr6_GRCh37_20469120_20911152.rds",
    "data/processed/reference/week22_1000g_eas/chr8_GRCh37_118134783_118270270.rds"
)

missing_paths <- artifact_paths[!file.exists(artifact_paths)]
if (length(missing_paths) > 0L) {
    stop(
        "Week 22 signature artifacts are missing: ",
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

manifest_path <- "results/tables/week22_signature_manifest.csv"
utils::write.csv(
    artifact_info,
    file = manifest_path,
    row.names = FALSE,
    quote = TRUE,
    na = "",
    fileEncoding = "UTF-8"
)

cat("Week 22 signature manifest built\n")
cat("manifest: ", manifest_path, "\n", sep = "")
cat("signed_artifacts: ", nrow(artifact_info), "\n", sep = "")
