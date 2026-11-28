#!/usr/bin/env Rscript

suppressPackageStartupMessages({
    library(digest)
    library(jsonlite)
})

project_root <- normalizePath(getwd(), winslash = "/", mustWork = TRUE)
required_marker <- file.path(
    project_root,
    "analysis",
    "00_setup",
    "analysis_lock_v1.md"
)
if (!file.exists(required_marker)) {
    stop("Run the Week 27 signature verifier from the RSA_GDM_project root.")
}

read_csv_utf8 <- function(path) {
    lines <- readLines(path, warn = FALSE, encoding = "UTF-8")
    if (length(lines) > 0L) {
        lines[[1L]] <- sub("^\ufeff", "", lines[[1L]])
    }
    utils::read.csv(
        text = paste(lines, collapse = "\n"),
        check.names = FALSE,
        stringsAsFactors = FALSE,
        quote = "\""
    )
}

read_text <- function(path) {
    paste(readLines(path, warn = FALSE, encoding = "UTF-8"), collapse = "\n")
}

sha256_file <- function(path) {
    toupper(digest::digest(
        file = path,
        algo = "sha256",
        serialize = FALSE
    ))
}

manifest_path <- "results/tables/week27_signature_manifest.csv"
signature_record <- "docs/week27_signature_record.md"
verification_path <- "results/tables/week27_signature_verification.csv"

if (!file.exists(manifest_path)) {
    stop("Week 27 signature manifest is missing.")
}
if (!file.exists(signature_record)) {
    stop("Week 27 signature record is missing.")
}

manifest <- read_csv_utf8(manifest_path)
if (!all(c("path", "bytes", "sha256") %in% names(manifest))) {
    stop("Week 27 signature manifest has an unexpected schema.")
}
if (nrow(manifest) != 22L) {
    stop("Week 27 signature manifest must contain 22 artifacts.")
}
if (anyDuplicated(manifest$path) != 0L) {
    stop("Week 27 signature manifest contains duplicate paths.")
}

missing_failures <- character()
size_failures <- character()
hash_failures <- character()
for (index in seq_len(nrow(manifest))) {
    relative_path <- manifest$path[[index]]
    if (!file.exists(relative_path)) {
        missing_failures <- c(missing_failures, relative_path)
        next
    }
    if (
        as.numeric(file.info(relative_path)$size) !=
            as.numeric(manifest$bytes[[index]])
    ) {
        size_failures <- c(size_failures, relative_path)
    }
    if (sha256_file(relative_path) != manifest$sha256[[index]]) {
        hash_failures <- c(hash_failures, relative_path)
    }
}

if (length(missing_failures) > 0L) {
    stop(
        "Signed Week 27 artifact missing: ",
        paste(missing_failures, collapse = ", ")
    )
}
if (length(size_failures) > 0L) {
    stop(
        "Signed Week 27 artifact size mismatch: ",
        paste(size_failures, collapse = ", ")
    )
}
if (length(hash_failures) > 0L) {
    stop(
        "Signed Week 27 artifact SHA256 mismatch: ",
        paste(hash_failures, collapse = ", ")
    )
}

documents <- c(
    signature = read_text("docs/week27_signature_record.md"),
    acceptance = read_text("docs/week27_acceptance.md"),
    checklist = read_text("docs/week27_human_review_checklist.md"),
    report = read_text("docs/week27_figure_generation_report.md"),
    decision = read_text("docs/week27_decision_record.md"),
    plan = read_text("docs/week27_analysis_plan.md"),
    figures_index = read_text("figures/README.md"),
    governance = read_text("docs/decision_log.md"),
    schedule = read_text("docs/schedule_baseline_30_32w.md"),
    readme = read_text("README.md")
)

signature_id <- "W27-ACC-20261121-143126"
for (document_name in names(documents)) {
    if (!grepl(signature_id, documents[[document_name]], fixed = TRUE)) {
        stop(
            "Week 27 document is missing the signature ID: ",
            document_name
        )
    }
}

required_phrases <- c(
    "SIGNED_AND_ACCEPTED",
    "completed_formally_accepted",
    "2026-11-21T14:31:26+08:00",
    "> \u786e\u8ba4",
    "M3 = not_met",
    "M4 = not_met",
    "M5 = not_met_no_program_passed_permutation_and_FDR",
    "M6 = not_met_no_robust_colocalization",
    "causal_claim = not_established",
    "shared_axis_status = not_established",
    "parallel_tissue_programs",
    "fig4_to_fig6_completed = yes",
    "fig6d_placement = supplement_ready",
    "week28 = unlocked_after_week27_acceptance"
)
for (phrase in required_phrases) {
    if (!grepl(phrase, documents[["signature"]], fixed = TRUE)) {
        stop("Week 27 signature record is missing: ", phrase)
    }
}

validation <- read_csv_utf8("results/tables/week27_validation.csv")
reproducibility <- read_csv_utf8(
    "results/tables/week27_reproducibility_check.csv"
)
input_integrity <- read_csv_utf8(
    "results/tables/week27_input_integrity.csv"
)
figure_checks <- read_csv_utf8(
    "results/tables/week27_figure_checks.csv"
)
panels <- read_csv_utf8(
    "results/tables/week27_panel_completion.csv"
)
eqtm_summary <- read_csv_utf8(
    "results/tables/week16_eqtm_gene_summary.csv"
)
claims <- read_csv_utf8(
    "results/tables/week25_claim_boundary_matrix.csv"
)
settings <- jsonlite::fromJSON(
    "results/logs/week27/week27_figure_settings.json",
    simplifyVector = TRUE
)
week26_verification <- read_csv_utf8(
    "results/tables/week26_signature_verification.csv"
)

checks <- c(
    "signed_artifacts",
    "duplicate_paths",
    "missing_files",
    "size_mismatches",
    "sha256_mismatches",
    "signature_id_documents",
    "technical_validation_pass",
    "technical_validation_fail",
    "reproducibility_artifacts",
    "reproducibility_passed",
    "input_files",
    "panel_rows",
    "panel_rendered",
    "main_panel_rows",
    "supplement_panel_rows",
    "figure_checks",
    "figure_checks_pass",
    "gdm_gene_tests",
    "gdm_primary_genes",
    "gdm_programs",
    "gdm_models_all3",
    "gdm_models_at_least2",
    "rpl_cell_models",
    "rpl_stable_models",
    "gdm_cell_models",
    "gdm_stable_models",
    "eqtm_genes",
    "direct_cis_eqtm_pairs",
    "formal_eqtm_genes",
    "methylation_matched",
    "methylation_concordant",
    "stable_external_dmps",
    "exact_key_programs",
    "permutation_replicates",
    "shared_axis_candidates",
    "claim_rows",
    "claim_allowed",
    "claim_conditional",
    "claim_prohibited",
    "m3_status",
    "m4_status",
    "m5_status",
    "m6_status",
    "causal_claim",
    "shared_axis_status",
    "paper_program_language",
    "manual_checklist_unchecked",
    "week28_unlocked",
    "week26_verification_pass",
    "week26_verification_fail",
    "generation_snapshot_status",
    "generation_snapshot_gate",
    "signature_status",
    "technical_status"
)

values <- c(
    nrow(manifest),
    anyDuplicated(manifest$path),
    length(missing_failures),
    length(size_failures),
    length(hash_failures),
    length(documents),
    sum(validation$status == "pass"),
    sum(validation$status != "pass"),
    nrow(reproducibility),
    sum(reproducibility$overall_status == "pass"),
    nrow(input_integrity),
    nrow(panels),
    sum(panels$status == "rendered"),
    sum(panels$placement == "main"),
    sum(panels$placement == "supplement_ready"),
    nrow(figure_checks),
    sum(figure_checks$status == "pass"),
    settings$gdm_gene_tests,
    settings$gdm_primary_genes,
    settings$gdm_programs,
    settings$gdm_models_all3,
    settings$gdm_models_at_least2,
    settings$rpl_cell_models,
    settings$rpl_stable_models,
    settings$gdm_cell_models,
    settings$gdm_stable_models,
    nrow(eqtm_summary),
    settings$direct_cis_eqtm_pairs,
    settings$formal_eqtm_genes,
    settings$methylation_matched,
    settings$methylation_concordant,
    settings$stable_external_dmps,
    settings$exact_key_programs,
    settings$permutation_replicates,
    settings$shared_axis_candidates,
    nrow(claims),
    sum(claims$status == "allowed"),
    sum(claims$status == "conditional"),
    sum(claims$status == "prohibited"),
    settings$m3_status,
    settings$m4_status,
    settings$m5_status,
    settings$m6_status,
    settings$causal_claim,
    settings$shared_axis_status,
    settings$paper_program_language,
    lengths(regmatches(
        documents[["checklist"]],
        gregexpr("- [ ]", documents[["checklist"]], fixed = TRUE)
    )),
    grepl(
        "week28 = unlocked_after_week27_acceptance",
        documents[["signature"]],
        fixed = TRUE
    ),
    sum(week26_verification$status == "pass"),
    sum(week26_verification$status != "pass"),
    settings$status,
    settings$week28_gate,
    if (grepl(
        "SIGNED_AND_ACCEPTED",
        documents[["signature"]],
        fixed = TRUE
    )) {
        "SIGNED_AND_ACCEPTED"
    } else {
        "fail"
    },
    if (grepl(
        "completed_formally_accepted",
        documents[["signature"]],
        fixed = TRUE
    )) {
        "completed_formally_accepted"
    } else {
        "fail"
    }
)

expected <- c(
    "22", "0", "0", "0", "0", "10",
    "37", "0", "17", "17", "14",
    "11", "11", "10", "1", "4", "4",
    "38109", "0", "38", "32", "33",
    "21", "0", "10", "0",
    "67", "1092", "0", "481", "268", "0",
    "2", "10000", "0",
    "12", "3", "2", "7",
    "not_met", "not_met",
    "not_met_no_program_passed_permutation_and_FDR",
    "not_met_no_robust_colocalization",
    "not_established", "not_established", "parallel_tissue_programs",
    "0", "TRUE", "36", "0",
    "completed_pending_human_review",
    "hold_until_week27_human_confirmation",
    "SIGNED_AND_ACCEPTED",
    "completed_formally_accepted"
)

verification_rows <- data.frame(
    check = checks,
    value = as.character(values),
    expected = expected,
    status = ifelse(as.character(values) == expected, "pass", "fail"),
    stringsAsFactors = FALSE,
    check.names = FALSE
)

utils::write.csv(
    verification_rows,
    file = verification_path,
    row.names = FALSE,
    quote = TRUE,
    na = "",
    fileEncoding = "UTF-8"
)

if (any(verification_rows$status == "fail")) {
    stop("Week 27 signature verification failed.")
}

cat("Week 27 signature verification passed\n")
cat("signed_artifacts: ", nrow(manifest), "\n", sep = "")
cat("signature_id: ", signature_id, "\n", sep = "")
cat("week28: unlocked_after_week27_acceptance\n")
