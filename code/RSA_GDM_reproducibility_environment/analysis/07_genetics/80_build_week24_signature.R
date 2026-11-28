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
    stop("Run the Week 24 signature builder from the RSA_GDM_project root.")
}

artifact_paths <- c(
    "analysis/00_setup/00_download_week24_coloc_inputs.ps1",
    "analysis/00_setup/00_download_week24_coloc_inputs_segmented.ps1",
    "analysis/00_setup/00_fetch_week24_qtd_regions.py",
    "analysis/00_setup/00_filter_week24_gwas_regions.py",
    "analysis/07_genetics/78_week24_coloc_m6_analysis.R",
    "analysis/07_genetics/79_verify_week24_reproducibility.ps1",
    "analysis/07_genetics/80_build_week24_signature.R",
    "analysis/07_genetics/81_verify_week24_signature.R",
    "docs/week24_analysis_plan.md",
    "docs/week24_coloc_m6_report.md",
    "docs/week24_decision_record.md",
    "docs/week24_acceptance.md",
    "docs/week24_human_review_checklist.md",
    "docs/week24_signature_record.md",
    "data/raw/gwas/GCST011887/33239672-GCST011887-EFO_0006923.h.tsv.gz",
    "data/raw/eqtl/QTD000346/QTD000346.all.tsv.gz.tbi",
    "data/processed/week24/GCST011887.candidate_regions.tsv.gz",
    "data/processed/week24/QTD000346.candidate_regions.tsv.gz",
    "data/processed/week24/week24_qtd_fetch_manifest.json",
    "results/logs/week24/week24_gwas_region_filter_manifest.json",
    "results/tables/week24_download_integrity.csv",
    "results/tables/week24_eqtl_header_audit.csv",
    "results/tables/week24_eqtl_region_fetch_audit.csv",
    "results/tables/week24_input_integrity.csv",
    "results/tables/week24_region_input_audit.csv",
    "results/tables/week24_allele_harmonisation_audit.csv",
    "results/tables/week24_coloc_primary.csv",
    "results/tables/week24_coloc_prior_sensitivity.csv",
    "results/tables/week24_coloc_window_sensitivity.csv",
    "results/tables/week24_coloc_mhc_sensitivity.csv",
    "results/tables/week24_m6_decision.csv",
    "results/tables/week24_validation.csv",
    "results/tables/week24_reproducibility_check.csv",
    "results/tables/week24_run_manifest.csv",
    "results/logs/week24/week24_analysis_settings.json",
    "figures/week24_coloc_m6_audit.png"
)

missing_paths <- artifact_paths[!file.exists(artifact_paths)]
if (length(missing_paths) > 0L) {
    stop(
        "Week 24 signature artifacts are missing: ",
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

manifest_path <- "results/tables/week24_signature_manifest.csv"
utils::write.csv(
    artifact_info,
    file = manifest_path,
    row.names = FALSE,
    quote = TRUE,
    na = "",
    fileEncoding = "UTF-8"
)

cat("Week 24 signature manifest built\n")
cat("manifest: ", manifest_path, "\n", sep = "")
cat("signed_artifacts: ", nrow(artifact_info), "\n", sep = "")
