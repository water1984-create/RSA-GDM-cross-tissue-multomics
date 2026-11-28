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
    stop("Run the Week 12 signature builder from the RSA_GDM_project root.", call. = FALSE)
}

artifact_paths <- c(
    "analysis/03_replication/23_week12_meta_evidence.R",
    "analysis/03_replication/24_verify_week12_reproducibility.ps1",
    "analysis/03_replication/25_build_week12_signature.R",
    "analysis/03_replication/26_verify_week12_signature.R",
    "docs/week12_acceptance.md",
    "docs/week12_decision_record.md",
    "docs/week12_human_review_checklist.md",
    "docs/week12_meta_evidence_report.md",
    "results/logs/week12_reproducibility/README.md",
    "results/logs/week12_reproducibility/sha256_run1.csv",
    "results/logs/week12_reproducibility/sha256_run2.csv",
    "results/tables/week12_audit.csv",
    "results/tables/week12_candidate_replication_grades.csv",
    "results/tables/week12_gdm_posthoc_gene_meta.csv",
    "results/tables/week12_program_evidence.csv",
    "results/tables/week12_replication_evidence.csv",
    "results/tables/week12_reproducibility_check.csv",
    "results/tables/week12_rpl_candidate_gene_loo.csv",
    "results/tables/week12_rpl_candidate_gene_meta.csv",
    "results/tables/week12_rpl_candidate_gene_sensitivity_includeC8.csv",
    "results/tables/week12_rpl_candidate_gene_sensitivity_includeC8_loo.csv",
    "results/tables/week12_rpl_candidate_gene_studies.csv",
    "results/tables/week12_rpl_module_loo.csv",
    "results/tables/week12_rpl_module_meta.csv",
    "results/tables/week12_run_manifest.csv",
    "results/tables/week12_validation.csv"
)

missing_paths <- artifact_paths[!file.exists(artifact_paths)]
if (length(missing_paths) > 0L) {
    stop(
        "Week 12 signature artifacts are missing: ",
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

manifest_path <- "results/tables/week12_signature_manifest.csv"
utils::write.csv(
    artifact_info,
    file = manifest_path,
    row.names = FALSE,
    quote = TRUE,
    na = ""
)

cat("Week 12 signature manifest built\n")
cat("manifest: ", manifest_path, "\n", sep = "")
cat("signed_artifacts: ", nrow(artifact_info), "\n", sep = "")
