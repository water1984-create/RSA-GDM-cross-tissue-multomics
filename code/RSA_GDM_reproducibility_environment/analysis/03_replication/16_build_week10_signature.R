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
    stop("Run the Week 10 signature builder from the RSA_GDM_project root.", call. = FALSE)
}

artifact_paths <- c(
    ".gitignore",
    "README.md",
    "analysis/03_replication/14_rpl_external_replication.R",
    "analysis/03_replication/15_verify_week10_reproducibility.ps1",
    "analysis/03_replication/16_build_week10_signature.R",
    "analysis/03_replication/17_verify_week10_signature.R",
    "docs/decision_log.md",
    "docs/schedule_baseline_30_32w.md",
    "docs/week10_acceptance.md",
    "docs/week10_human_review_checklist.md",
    "docs/week10_rpl_replication_report.md",
    "results/tables/README.md",
    "results/tables/rpl_replication_analysis_gene_effects.csv",
    "results/tables/rpl_replication_audit.csv",
    "results/tables/rpl_replication_direction_summary.csv",
    "results/tables/rpl_replication_gene_effects.csv",
    "results/tables/rpl_replication_module_scores.csv",
    "results/tables/rpl_replication_module_summary.csv",
    "results/tables/rpl_replication_pathway_scores.csv",
    "results/tables/rpl_replication_pathway_summary.csv",
    "results/tables/rpl_replication_reproducibility_check.csv",
    "results/tables/rpl_replication_run_manifest.csv",
    "results/tables/rpl_replication_validation.csv"
)

missing_paths <- artifact_paths[!file.exists(artifact_paths)]
if (length(missing_paths) > 0L) {
    stop(
        "Week 10 signature artifacts are missing: ",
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

manifest_path <- "results/tables/week10_signature_manifest.csv"
utils::write.csv(
    artifact_info,
    file = manifest_path,
    row.names = FALSE,
    quote = TRUE,
    na = ""
)

cat("Week 10 signature manifest built\n")
cat("manifest: ", manifest_path, "\n", sep = "")
cat("signed_artifacts: ", nrow(artifact_info), "\n", sep = "")
