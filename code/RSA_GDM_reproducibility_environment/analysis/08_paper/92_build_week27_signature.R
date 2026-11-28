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
    stop("Run the Week 27 signature builder from the RSA_GDM_project root.")
}

artifact_paths <- c(
    "analysis/08_paper/90_week27_figures_4_6.R",
    "analysis/08_paper/91_verify_week27_reproducibility.ps1",
    "analysis/08_paper/91_compare_week27_png_reproducibility.R",
    "analysis/08_paper/92_build_week27_signature.R",
    "analysis/08_paper/93_verify_week27_signature.R",
    "docs/week27_analysis_plan.md",
    "docs/week27_figure_generation_report.md",
    "docs/week27_decision_record.md",
    "docs/week27_acceptance.md",
    "docs/week27_human_review_checklist.md",
    "docs/week27_signature_record.md",
    "figures/week27_fig4_gdm_discovery.png",
    "figures/week27_fig5_cell_epigenetic_context.png",
    "figures/week27_fig6_parallel_programs.png",
    "figures/week27_fig6d_claim_boundary_supplement.png",
    "results/tables/week27_input_integrity.csv",
    "results/tables/week27_figure_checks.csv",
    "results/tables/week27_panel_completion.csv",
    "results/tables/week27_validation.csv",
    "results/tables/week27_run_manifest.csv",
    "results/tables/week27_reproducibility_check.csv",
    "results/logs/week27/week27_figure_settings.json"
)

missing_paths <- artifact_paths[!file.exists(artifact_paths)]
if (length(missing_paths) > 0L) {
    stop(
        "Week 27 signature artifacts are missing: ",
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

manifest_path <- "results/tables/week27_signature_manifest.csv"
utils::write.csv(
    artifact_info,
    file = manifest_path,
    row.names = FALSE,
    quote = TRUE,
    na = "",
    fileEncoding = "UTF-8"
)

cat("Week 27 signature manifest built\n")
cat("manifest: ", manifest_path, "\n", sep = "")
cat("signed_artifacts: ", nrow(artifact_info), "\n", sep = "")
