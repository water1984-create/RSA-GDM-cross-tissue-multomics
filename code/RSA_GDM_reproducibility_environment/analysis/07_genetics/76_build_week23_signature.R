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
    stop("Run the Week 23 signature builder from the RSA_GDM_project root.")
}

artifact_paths <- c(
    "analysis/00_setup/00_audit_week23_remote_inputs.ps1",
    "analysis/00_setup/00_build_week23_candidate_map.R",
    "analysis/07_genetics/74_week23_coloc_readiness.R",
    "analysis/07_genetics/75_verify_week23_reproducibility.ps1",
    "analysis/07_genetics/76_build_week23_signature.R",
    "analysis/07_genetics/77_verify_week23_signature.R",
    "docs/week23_analysis_plan.md",
    "docs/week23_coloc_readiness_report.md",
    "docs/week23_decision_record.md",
    "docs/week23_acceptance.md",
    "docs/week23_human_review_checklist.md",
    "docs/week23_signature_record.md",
    "data/metadata/week23_candidate_gene_grch38.csv",
    "data/metadata/week23_eqtl_dataset_metadata_r7.tsv",
    "data/metadata/week23_gcst011887_harmonised_meta.yaml",
    "data/metadata/week23_gcst011887_harmonised_md5sum.txt",
    "results/tables/week23_eqtl_input_audit.csv",
    "results/tables/week23_gwas_identity_audit.csv",
    "results/tables/week23_remote_endpoint_audit.csv",
    "results/tables/week23_laisk_zip_inventory.csv",
    "results/tables/week23_input_role_decision.csv",
    "results/tables/week23_eqtl_candidate_availability.csv",
    "results/tables/week23_coloc_results.csv",
    "results/tables/week23_coloc_smoke_test.csv",
    "results/tables/week23_software_audit.csv",
    "results/tables/week23_validation.csv",
    "results/tables/week23_reproducibility_check.csv",
    "results/tables/week23_run_manifest.csv",
    "results/logs/week23/week23_analysis_settings.json",
    "figures/week23_coloc_readiness.png"
)

missing_paths <- artifact_paths[!file.exists(artifact_paths)]
if (length(missing_paths) > 0L) {
    stop(
        "Week 23 signature artifacts are missing: ",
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

manifest_path <- "results/tables/week23_signature_manifest.csv"
utils::write.csv(
    artifact_info,
    file = manifest_path,
    row.names = FALSE,
    quote = TRUE,
    na = "",
    fileEncoding = "UTF-8"
)

cat("Week 23 signature manifest built\n")
cat("manifest: ", manifest_path, "\n", sep = "")
cat("signed_artifacts: ", nrow(artifact_info), "\n", sep = "")
