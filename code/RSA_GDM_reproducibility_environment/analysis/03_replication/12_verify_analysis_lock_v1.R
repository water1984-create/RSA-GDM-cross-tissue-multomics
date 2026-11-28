#!/usr/bin/env Rscript

suppressPackageStartupMessages({
    library(digest)
})

project_root <- normalizePath(getwd(), winslash = "/", mustWork = TRUE)
if (!file.exists(file.path(project_root, "analysis", "00_setup", "statistical_analysis_plan_v1.md"))) {
    stop("Run the Week 9 validator from the RSA_GDM_project root.", call. = FALSE)
}
lock_dir <- file.path("results", "tables", "lock_v1")
artifact_manifest_path <- file.path(lock_dir, "week9_artifact_checksums.csv")

if (!file.exists(artifact_manifest_path)) {
    stop("Week 9 artifact manifest is missing.", call. = FALSE)
}

sha256_file <- function(path) {
    toupper(digest::digest(file = path, algo = "sha256", serialize = FALSE))
}

read_manifest <- function(path) {
    lines <- readLines(path, warn = FALSE, encoding = "UTF-8")
    utils::read.csv(
        text = paste(lines, collapse = "\n"),
        check.names = FALSE,
        stringsAsFactors = FALSE,
        quote = "\""
    )
}

artifact_manifest <- read_manifest(artifact_manifest_path)
if (!all(c("artifact", "bytes", "sha256") %in% names(artifact_manifest))) {
    stop("Artifact manifest has an unexpected schema.", call. = FALSE)
}

hash_failures <- character()
size_failures <- character()
for (index in seq_len(nrow(artifact_manifest))) {
    relative_path <- artifact_manifest$artifact[[index]]
    path <- relative_path
    if (!file.exists(path)) {
        hash_failures <- c(hash_failures, relative_path)
        next
    }
    if (as.numeric(file.info(path)$size) != as.numeric(artifact_manifest$bytes[[index]])) {
        size_failures <- c(size_failures, relative_path)
    }
    if (sha256_file(path) != artifact_manifest$sha256[[index]]) {
        hash_failures <- c(hash_failures, relative_path)
    }
}
if (length(size_failures) > 0L) {
    stop(
        "Artifact size mismatch: ",
        paste(size_failures, collapse = ", "),
        call. = FALSE
    )
}
if (length(hash_failures) > 0L) {
    stop(
        "Artifact SHA256 mismatch: ",
        paste(hash_failures, collapse = ", "),
        call. = FALSE
    )
}

input_manifest <- read_manifest(file.path(lock_dir, "frozen_input_manifest.csv"))
if (any(toupper(as.character(input_manifest$external_replication_result_used)) != "FALSE")) {
    stop("An external replication result was marked as a lock input.", call. = FALSE)
}
if (!any(toupper(as.character(input_manifest$included_in_candidate_selection)) == "TRUE")) {
    stop("No candidate-selection inputs were registered.", call. = FALSE)
}

gdm_genes <- read_manifest(file.path(lock_dir, "gdm_candidate_genes.csv"))
gdm_module_genes <- read_manifest(file.path(lock_dir, "gdm_candidate_module_genes.csv"))
if (nrow(gdm_genes) != 0L || nrow(gdm_module_genes) != 0L) {
    stop("GDM candidate gene or candidate-module gene files must be empty.", call. = FALSE)
}

gdm_modules <- read_manifest(file.path(lock_dir, "gdm_candidate_modules.csv"))
if (!all(toupper(as.character(gdm_modules$candidate_status)) == "NOT_SELECTED_EXPLORATORY")) {
    stop("GDM exploratory modules were incorrectly promoted.", call. = FALSE)
}
if (any(toupper(as.character(gdm_modules$eligible_for_frozen_replication)) == "TRUE")) {
    stop("A nonselected GDM module was marked eligible for replication.", call. = FALSE)
}

rpl_genes <- read_manifest(file.path(lock_dir, "rpl_candidate_genes.csv"))
if (nrow(rpl_genes) != 950L) {
    stop("RPL candidate gene count is not 950.", call. = FALSE)
}
strict_count <- sum(toupper(as.character(rpl_genes$candidate_tier)) == "STRICT_CORE")
if (strict_count != 80L) {
    stop("RPL strict-core gene count is not 80.", call. = FALSE)
}
if (any(!grepl("^discovery_only_", as.character(rpl_genes$evidence_stage)))) {
    stop("An RPL candidate lacks a discovery-only label.", call. = FALSE)
}

rpl_modules <- read_manifest(file.path(lock_dir, "rpl_candidate_modules.csv"))
if (!setequal(as.character(rpl_modules$module), c("ME8", "ME11"))) {
    stop("RPL candidate modules are not exactly ME8 and ME11.", call. = FALSE)
}

rpl_pathways <- read_manifest(file.path(lock_dir, "rpl_candidate_pathways.csv"))
gdm_pathways <- read_manifest(file.path(lock_dir, "gdm_candidate_pathways.csv"))
if (nrow(rpl_pathways) != 42L || nrow(gdm_pathways) != 38L) {
    stop("Frozen pathway counts do not match 42 RPL and 38 GDM.", call. = FALSE)
}
if (any(!grepl("^discovery_only_", as.character(gdm_pathways$evidence_stage)))) {
    stop("A GDM pathway lacks a discovery-only label.", call. = FALSE)
}

external_audit <- read_manifest(file.path(lock_dir, "external_access_audit.csv"))
required_external_accessions <- c("GSE183555", "GSE65099", "GSE70493")
if (!all(required_external_accessions %in% external_audit$accession)) {
    stop("Prior external QC access is not fully disclosed.", call. = FALSE)
}
if (any(toupper(as.character(
    external_audit$disease_contrast_used_for_candidate_selection
)) == "TRUE")) {
    stop("External disease contrast was used for candidate selection.", call. = FALSE)
}

lock_document <- readLines(
    file.path("analysis", "00_setup", "analysis_lock_v1.md"),
    warn = FALSE,
    encoding = "UTF-8"
)
if (!any(grepl("SIGNED_AND_LOCKED", lock_document, fixed = TRUE))) {
    stop("Lock document does not preserve signed-and-locked status.", call. = FALSE)
}
if (!any(grepl("GO with documented restriction", lock_document, fixed = TRUE))) {
    stop("Lock document does not preserve the documented restriction.", call. = FALSE)
}

cat("Week 9 artifact validation passed\n")
cat("verified_artifacts: ", nrow(artifact_manifest), "\n", sep = "")
cat("rpl_candidate_genes: ", nrow(rpl_genes), "\n", sep = "")
cat("rpl_strict_core: ", strict_count, "\n", sep = "")
cat("gdm_candidate_genes: ", nrow(gdm_genes), "\n", sep = "")
cat("gdm_candidate_modules: 0\n")
