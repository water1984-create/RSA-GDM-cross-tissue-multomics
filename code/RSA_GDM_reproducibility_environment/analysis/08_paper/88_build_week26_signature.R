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
    stop("Run the Week 26 signature builder from the RSA_GDM_project root.")
}

artifact_paths <- c(
    "analysis/08_paper/86_week26_figures_1_3.R",
    "analysis/08_paper/87_verify_week26_reproducibility.ps1",
    "analysis/08_paper/88_build_week26_signature.R",
    "analysis/08_paper/89_verify_week26_signature.R",
    "docs/week26_analysis_plan.md",
    "docs/week26_figure_generation_report.md",
    "docs/week26_decision_record.md",
    "docs/week26_acceptance.md",
    "docs/week26_human_review_checklist.md",
    "docs/week26_signature_record.md",
    "figures/week26_fig1_study_design.png",
    "figures/week26_fig2_rpl_discovery.png",
    "figures/week26_fig3_rpl_external_replication.png",
    "results/tables/week26_input_integrity.csv",
    "results/tables/week26_figure_checks.csv",
    "results/tables/week26_panel_completion.csv",
    "results/tables/week26_validation.csv",
    "results/tables/week26_run_manifest.csv",
    "results/tables/week26_reproducibility_check.csv",
    "results/logs/week26/week26_figure_settings.json"
)

missing_paths <- artifact_paths[!file.exists(artifact_paths)]
if (length(missing_paths) > 0L) {
    stop(
        "Week 26 signature artifacts are missing: ",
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

manifest_path <- "results/tables/week26_signature_manifest.csv"
utils::write.csv(
    artifact_info,
    file = manifest_path,
    row.names = FALSE,
    quote = TRUE,
    na = "",
    fileEncoding = "UTF-8"
)

cat("Week 26 signature manifest built\n")
cat("manifest: ", manifest_path, "\n", sep = "")
cat("signed_artifacts: ", nrow(artifact_info), "\n", sep = "")
