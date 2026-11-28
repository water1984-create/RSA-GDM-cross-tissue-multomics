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
    stop("Run the Week 28 signature builder from the RSA_GDM_project root.")
}

artifact_paths <- c(
    "analysis/08_paper/94_verify_week28_manuscript.ps1",
    "analysis/08_paper/95_verify_week28_reproducibility.ps1",
    "analysis/08_paper/96_build_week28_signature.R",
    "analysis/08_paper/97_verify_week28_signature.R",
    "docs/week28_analysis_plan.md",
    "docs/week28_manuscript_report.md",
    "docs/week28_decision_record.md",
    "docs/week28_acceptance.md",
    "docs/week28_human_review_checklist.md",
    "docs/week28_signature_record.md",
    "manuscript/week28_manuscript_v0.1.md",
    "manuscript/week28_material_inventory.md",
    "manuscript/week28_supplementary_index.md",
    "manuscript/week28_claim_evidence_map.csv",
    "manuscript/week28_reference_placeholders.csv",
    "manuscript/week28_figure_index.csv",
    "figures/week26_fig1_study_design.png",
    "figures/week26_fig2_rpl_discovery.png",
    "figures/week26_fig3_rpl_external_replication.png",
    "figures/week27_fig4_gdm_discovery.png",
    "figures/week27_fig5_cell_epigenetic_context.png",
    "figures/week27_fig6_parallel_programs.png",
    "figures/week22_mr_data_audit.png",
    "figures/week24_coloc_m6_audit.png",
    "figures/week27_fig6d_claim_boundary_supplement.png",
    "results/tables/week28_input_integrity.csv",
    "results/tables/week28_validation.csv",
    "results/tables/week28_run_manifest.csv",
    "results/tables/week28_reproducibility_check.csv",
    "results/logs/week28/week28_manuscript_settings.json",
    "README.md",
    "docs/schedule_baseline_30_32w.md",
    "docs/decision_log.md"
)

missing_paths <- artifact_paths[!file.exists(artifact_paths)]
if (length(missing_paths) > 0L) {
    stop(
        "Week 28 signature artifacts are missing: ",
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

manifest_path <- "results/tables/week28_signature_manifest.csv"
utils::write.csv(
    artifact_info,
    file = manifest_path,
    row.names = FALSE,
    quote = TRUE,
    na = "",
    fileEncoding = "UTF-8"
)

cat("Week 28 signature manifest built\n")
cat("manifest: ", manifest_path, "\n", sep = "")
cat("signed_artifacts: ", nrow(artifact_info), "\n", sep = "")
