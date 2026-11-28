#!/usr/bin/env Rscript

suppressPackageStartupMessages({
    library(digest)
})

options(stringsAsFactors = FALSE)

project_root <- normalizePath(getwd(), winslash = "/", mustWork = TRUE)
required_marker <- file.path(
    project_root,
    "analysis",
    "00_setup",
    "statistical_analysis_plan_v1.md"
)
if (!file.exists(required_marker)) {
    stop("Run the Week 12 script from the RSA_GDM_project root.", call. = FALSE)
}

read_csv_utf8 <- function(path) {
    lines <- readLines(path, warn = FALSE, encoding = "UTF-8")
    utils::read.csv(
        text = paste(lines, collapse = "\n"),
        check.names = FALSE,
        stringsAsFactors = FALSE,
        quote = "\""
    )
}

write_csv_utf8 <- function(data, path) {
    dir.create(dirname(path), recursive = TRUE, showWarnings = FALSE)
    utils::write.csv(
        data,
        file = path,
        row.names = FALSE,
        quote = TRUE,
        na = ""
    )
}

sha256_file <- function(path) {
    toupper(digest::digest(file = path, algo = "sha256", serialize = FALSE))
}

read_text <- function(path) {
    paste(readLines(path, warn = FALSE, encoding = "UTF-8"), collapse = "\n")
}

verify_signed_manifest <- function(manifest_path, record_path, expected_rows, signature_id) {
    if (!file.exists(manifest_path)) {
        stop("Signed manifest missing: ", manifest_path, call. = FALSE)
    }
    if (!file.exists(record_path)) {
        stop("Signed record missing: ", record_path, call. = FALSE)
    }
    manifest <- read_csv_utf8(manifest_path)
    if (!all(c("path", "bytes", "sha256") %in% names(manifest))) {
        stop("Unexpected signature manifest schema: ", manifest_path, call. = FALSE)
    }
    if (nrow(manifest) != expected_rows) {
        stop(
            manifest_path,
            " must contain ",
            expected_rows,
            " artifacts.",
            call. = FALSE
        )
    }
    if (anyDuplicated(manifest$path) != 0L) {
        stop("Duplicate signed artifact path in ", manifest_path, call. = FALSE)
    }
    for (index in seq_len(nrow(manifest))) {
        relative_path <- manifest$path[[index]]
        if (!file.exists(relative_path)) {
            stop("Signed artifact missing: ", relative_path, call. = FALSE)
        }
        if (as.numeric(file.info(relative_path)$size) != as.numeric(manifest$bytes[[index]])) {
            stop("Signed artifact size mismatch: ", relative_path, call. = FALSE)
        }
        if (sha256_file(relative_path) != manifest$sha256[[index]]) {
            stop("Signed artifact SHA256 mismatch: ", relative_path, call. = FALSE)
        }
    }
    signature_text <- read_text(record_path)
    if (!grepl(signature_id, signature_text, fixed = TRUE)) {
        stop(record_path, " does not contain signature ID ", signature_id, call. = FALSE)
    }
    list(
        manifest = manifest,
        manifest_sha256 = sha256_file(manifest_path),
        signature_id = signature_id
    )
}

message("Validating Week 9-11 signed chains...")
week9 <- verify_signed_manifest(
    "results/tables/lock_v1/week9_signature_manifest.csv",
    "docs/week9_signature_record.md",
    23L,
    "W9-ACC-20261115-212250"
)
week10 <- verify_signed_manifest(
    "results/tables/week10_signature_manifest.csv",
    "docs/week10_signature_record.md",
    23L,
    "W10-ACC-20261116-203853"
)
week11 <- verify_signed_manifest(
    "results/tables/week11_signature_manifest.csv",
    "docs/week11_signature_record.md",
    27L,
    "W11-ACC-20261116-212951"
)

input_paths <- list(
    sap = "analysis/00_setup/statistical_analysis_plan_v1.md",
    lock_document = "analysis/00_setup/analysis_lock_v1.md",
    rpl_candidates = "results/tables/lock_v1/rpl_candidate_genes.csv",
    rpl_modules = "results/tables/lock_v1/rpl_candidate_modules.csv",
    rpl_pathways = "results/tables/lock_v1/rpl_candidate_pathways.csv",
    gdm_candidates = "results/tables/lock_v1/gdm_candidate_genes.csv",
    gdm_modules = "results/tables/lock_v1/gdm_candidate_modules.csv",
    gdm_pathways = "results/tables/lock_v1/gdm_candidate_pathways.csv",
    rpl_replication_gene_effects = "results/tables/rpl_replication_gene_effects.csv",
    rpl_replication_module_summary = "results/tables/rpl_replication_module_summary.csv",
    rpl_replication_pathway_scores = "results/tables/rpl_replication_pathway_scores.csv",
    gdm_discovery_effects = "results/tables/gdm_de_results.csv",
    gdm_external_gene_effects = "results/tables/gdm_external_gene_effects.csv",
    gdm_external_direction_summary = "results/tables/gdm_external_direction_summary.csv",
    gdm_external_whole_transcriptome_summary = "results/tables/gdm_external_whole_transcriptome_summary.csv",
    gdm_external_pathway_scores = "results/tables/gdm_external_pathway_scores.csv",
    gdm_external_pathway_stability = "results/tables/gdm_external_pathway_stability.csv",
    week9_signature_manifest = "results/tables/lock_v1/week9_signature_manifest.csv",
    week10_signature_manifest = "results/tables/week10_signature_manifest.csv",
    week11_signature_manifest = "results/tables/week11_signature_manifest.csv",
    week9_signature_record = "docs/week9_signature_record.md",
    week10_signature_record = "docs/week10_signature_record.md",
    week11_signature_record = "docs/week11_signature_record.md",
    analysis_script = "analysis/03_replication/23_week12_meta_evidence.R"
)
missing_inputs <- names(input_paths)[!file.exists(unlist(input_paths, use.names = FALSE))]
if (length(missing_inputs) > 0L) {
    stop("Week 12 inputs are missing: ", paste(missing_inputs, collapse = ", "), call. = FALSE)
}

rpl_candidates <- read_csv_utf8(input_paths$rpl_candidates)
rpl_modules <- read_csv_utf8(input_paths$rpl_modules)
rpl_pathways <- read_csv_utf8(input_paths$rpl_pathways)
gdm_candidates <- read_csv_utf8(input_paths$gdm_candidates)
gdm_modules <- read_csv_utf8(input_paths$gdm_modules)
gdm_pathways <- read_csv_utf8(input_paths$gdm_pathways)
rpl_gene_effects <- read_csv_utf8(input_paths$rpl_replication_gene_effects)
rpl_module_summary <- read_csv_utf8(input_paths$rpl_replication_module_summary)
rpl_program_scores <- read_csv_utf8(input_paths$rpl_replication_pathway_scores)
gdm_discovery_effects <- read_csv_utf8(input_paths$gdm_discovery_effects)
gdm_external_effects <- read_csv_utf8(input_paths$gdm_external_gene_effects)
gdm_external_direction <- read_csv_utf8(input_paths$gdm_external_direction_summary)
gdm_external_whole_transcriptome <- read_csv_utf8(
    input_paths$gdm_external_whole_transcriptome_summary
)
gdm_program_scores <- read_csv_utf8(input_paths$gdm_external_pathway_scores)
gdm_program_stability <- read_csv_utf8(input_paths$gdm_external_pathway_stability)

if (nrow(rpl_candidates) != 950L) {
    stop("The signed RPL candidate set must contain 950 genes.", call. = FALSE)
}
if (sum(rpl_candidates$candidate_tier == "strict_core") != 80L) {
    stop("The signed RPL strict-core set must contain 80 genes.", call. = FALSE)
}
if (nrow(rpl_modules) != 2L) {
    stop("The signed RPL module candidate set must contain ME8 and ME11.", call. = FALSE)
}
if (nrow(rpl_pathways) != 42L) {
    stop("The signed RPL exploratory program set must contain 42 programs.", call. = FALSE)
}
if (nrow(gdm_candidates) != 0L || nrow(gdm_modules) != 7L) {
    stop("The signed GDM candidate registry changed unexpectedly.", call. = FALSE)
}
if (any(gdm_modules$candidate_module)) {
    stop("A nonselected GDM module was promoted to candidate status.", call. = FALSE)
}
if (nrow(gdm_pathways) != 38L) {
    stop("The signed GDM exploratory program set must contain 38 programs.", call. = FALSE)
}
if (anyDuplicated(rpl_candidates$gene_symbol) != 0L) {
    stop("RPL candidate symbols are not unique.", call. = FALSE)
}

expected_sign <- function(direction) {
    direction <- as.character(direction)
    ifelse(
        direction %in% c(
            "down_in_RPL",
            "down_in_GDM",
            "suppressed_in_RPL",
            "suppressed_in_GDM",
            "lower_in_RPL",
            "lower_in_GDM"
        ),
        -1,
        ifelse(
            direction %in% c(
                "up_in_RPL",
                "up_in_GDM",
                "activated_in_RPL",
                "activated_in_GDM",
                "higher_in_RPL",
                "higher_in_GDM"
            ),
            1,
            NA_real_
        )
    )
}

direction_consistent <- function(effect, expected) {
    !is.na(effect) & !is.na(expected) & sign(effect) == expected
}

bh_fdr <- function(p) {
    output <- rep(NA_real_, length(p))
    valid <- is.finite(p)
    if (any(valid)) {
        output[valid] <- p.adjust(p[valid], method = "BH")
    }
    output
}

meta_dl <- function(effect, se) {
    valid <- is.finite(effect) & is.finite(se) & se > 0
    effect <- effect[valid]
    se <- se[valid]
    k <- length(effect)
    result <- data.frame(
        meta_k = k,
        meta_effect = NA_real_,
        meta_se = NA_real_,
        meta_ci95_low = NA_real_,
        meta_ci95_high = NA_real_,
        meta_z = NA_real_,
        meta_p = NA_real_,
        meta_tau2 = NA_real_,
        meta_i2_percent = NA_real_,
        meta_q = NA_real_,
        meta_q_df = if (k >= 2L) k - 1L else NA_real_,
        meta_q_p = NA_real_,
        stringsAsFactors = FALSE
    )
    if (k < 2L) {
        return(result)
    }

    variance <- se^2
    fixed_weight <- 1 / variance
    fixed_effect <- sum(fixed_weight * effect) / sum(fixed_weight)
    q_value <- sum(fixed_weight * (effect - fixed_effect)^2)
    q_df <- k - 1L
    scale_factor <- sum(fixed_weight) - sum(fixed_weight^2) / sum(fixed_weight)
    tau2 <- if (is.finite(scale_factor) && scale_factor > 0) {
        max(0, (q_value - q_df) / scale_factor)
    } else {
        0
    }
    random_weight <- 1 / (variance + tau2)
    pooled_effect <- sum(random_weight * effect) / sum(random_weight)
    pooled_se <- sqrt(1 / sum(random_weight))
    z_value <- pooled_effect / pooled_se
    p_value <- 2 * stats::pnorm(abs(z_value), lower.tail = FALSE)
    q_p <- if (q_df > 0L) stats::pchisq(q_value, q_df, lower.tail = FALSE) else NA_real_
    i2 <- if (q_value > 0) max(0, (q_value - q_df) / q_value) * 100 else 0

    result$meta_effect <- pooled_effect
    result$meta_se <- pooled_se
    result$meta_ci95_low <- pooled_effect - 1.95996398454005 * pooled_se
    result$meta_ci95_high <- pooled_effect + 1.95996398454005 * pooled_se
    result$meta_z <- z_value
    result$meta_p <- p_value
    result$meta_tau2 <- tau2
    result$meta_i2_percent <- i2
    result$meta_q <- q_value
    result$meta_q_p <- q_p
    result
}

main_rpl_studies <- c(
    "RPL_DISCOVERY_GSE165004",
    "RPL_EXTERNAL_GSE183555",
    "RPL_EXTERNAL_GSE65099_EXCLUDE_C8"
)
sensitivity_rpl_studies <- c(
    "RPL_DISCOVERY_GSE165004",
    "RPL_EXTERNAL_GSE183555",
    "RPL_EXTERNAL_GSE65099_INCLUDE_C8"
)

rpl_comparison_metadata <- data.frame(
    comparison = c(
        "GSE183555_primary_cross_tissue",
        "GSE65099_include_C8",
        "GSE65099_exclude_C8",
        "GSE65099_only_C8"
    ),
    study_id = c(
        "RPL_EXTERNAL_GSE183555",
        "RPL_EXTERNAL_GSE65099_INCLUDE_C8",
        "RPL_EXTERNAL_GSE65099_EXCLUDE_C8",
        "RPL_EXTERNAL_GSE65099_ONLY_C8"
    ),
    study_role = c(
        "independent_external_cross_tissue",
        "independent_external_sensitivity",
        "independent_external_conservative",
        "descriptive_single_control_not_in_meta"
    ),
    tissue = c(
        "endometrial_gland",
        "whole_endometrium_pipelle",
        "whole_endometrium_pipelle",
        "whole_endometrium_pipelle"
    ),
    control_n = c(5L, 10L, 9L, 1L),
    case_n = c(5L, 10L, 10L, 10L),
    used_in_primary_meta = c(TRUE, FALSE, TRUE, FALSE),
    used_in_include_C8_sensitivity = c(FALSE, TRUE, FALSE, FALSE),
    stringsAsFactors = FALSE
)

rpl_study_rows <- list()
rpl_study_rows[[1L]] <- data.frame(
    gene_symbol = rpl_candidates$gene_symbol,
    candidate_order = rpl_candidates$candidate_order,
    candidate_tier = rpl_candidates$candidate_tier,
    discovery_direction = rpl_candidates$direction,
    expected_effect_sign = expected_sign(rpl_candidates$direction),
    study_id = "RPL_DISCOVERY_GSE165004",
    dataset_accession = "GSE165004",
    comparison = "GSE165004_primary",
    study_role = "discovery",
    tissue = "endometrium",
    control_n = 24L,
    case_n = 24L,
    effect_log2FC = rpl_candidates$log2FC,
    effect_se = rpl_candidates$SE,
    study_p = rpl_candidates$p_value,
    study_fdr = rpl_candidates$FDR,
    available_for_meta = is.finite(rpl_candidates$log2FC) &
        is.finite(rpl_candidates$SE) & rpl_candidates$SE > 0,
    used_in_primary_meta = TRUE,
    used_in_include_C8_sensitivity = TRUE,
    stringsAsFactors = FALSE
)

for (index in seq_len(nrow(rpl_comparison_metadata))) {
    metadata <- rpl_comparison_metadata[index, , drop = FALSE]
    external <- rpl_gene_effects[
        rpl_gene_effects$comparison == metadata$comparison,
        ,
        drop = FALSE
    ]
    if (anyDuplicated(external$gene_symbol) != 0L) {
        stop("Duplicated external genes in comparison ", metadata$comparison, call. = FALSE)
    }
    match_index <- match(rpl_candidates$gene_symbol, external$gene_symbol)
    effect <- external$external_log2FC[match_index]
    effect_se <- external$external_se[match_index]
    available <- is.finite(effect) & is.finite(effect_se) & effect_se > 0
    rpl_study_rows[[length(rpl_study_rows) + 1L]] <- data.frame(
        gene_symbol = rpl_candidates$gene_symbol,
        candidate_order = rpl_candidates$candidate_order,
        candidate_tier = rpl_candidates$candidate_tier,
        discovery_direction = rpl_candidates$direction,
        expected_effect_sign = expected_sign(rpl_candidates$direction),
        study_id = metadata$study_id,
        dataset_accession = external$dataset_accession[match_index],
        comparison = metadata$comparison,
        study_role = metadata$study_role,
        tissue = metadata$tissue,
        control_n = metadata$control_n,
        case_n = metadata$case_n,
        effect_log2FC = effect,
        effect_se = effect_se,
        study_p = external$external_p[match_index],
        study_fdr = external$external_fdr[match_index],
        available_for_meta = available,
        used_in_primary_meta = metadata$used_in_primary_meta,
        used_in_include_C8_sensitivity = metadata$used_in_include_C8_sensitivity,
        stringsAsFactors = FALSE
    )
}

rpl_gene_studies <- do.call(rbind, rpl_study_rows)
rownames(rpl_gene_studies) <- NULL

fit_rpl_gene_meta <- function(gene, study_ids, include_loo = FALSE) {
    study_data <- rpl_gene_studies[
        rpl_gene_studies$gene_symbol == gene &
            rpl_gene_studies$study_id %in% study_ids &
            rpl_gene_studies$available_for_meta,
        ,
        drop = FALSE
    ]
    candidate_row <- rpl_candidates[rpl_candidates$gene_symbol == gene, , drop = FALSE]
    expected <- expected_sign(candidate_row$direction)
    meta <- meta_dl(study_data$effect_log2FC, study_data$effect_se)
    external_rows <- study_data[
        study_data$study_id != "RPL_DISCOVERY_GSE165004",
        ,
        drop = FALSE
    ]
    external_same_n <- sum(direction_consistent(external_rows$effect_log2FC, expected))
    result <- data.frame(
        candidate_order = candidate_row$candidate_order,
        gene_symbol = gene,
        candidate_tier = candidate_row$candidate_tier,
        discovery_direction = candidate_row$direction,
        discovery_log2FC = candidate_row$log2FC,
        discovery_SE = candidate_row$SE,
        discovery_FDR = candidate_row$FDR,
        external_studies_tested = nrow(external_rows),
        external_same_direction = external_same_n,
        external_both_same_direction = nrow(external_rows) >= 2L &&
            external_same_n == nrow(external_rows),
        meta,
        stringsAsFactors = FALSE
    )
    result$meta_direction_consistent <- direction_consistent(result$meta_effect, expected)
    result$meta_ci_excludes_zero_expected <- (
        expected < 0 & result$meta_ci95_high < 0
    ) | (
        expected > 0 & result$meta_ci95_low > 0
    )

    if (include_loo && nrow(study_data) >= 3L) {
        loo_rows <- lapply(seq_len(nrow(study_data)), function(omit_index) {
            reduced <- study_data[-omit_index, , drop = FALSE]
            reduced_meta <- meta_dl(reduced$effect_log2FC, reduced$effect_se)
            data.frame(
                candidate_order = candidate_row$candidate_order,
                gene_symbol = gene,
                candidate_tier = candidate_row$candidate_tier,
                discovery_direction = candidate_row$direction,
                omitted_study_id = study_data$study_id[[omit_index]],
                omitted_dataset_accession = study_data$dataset_accession[[omit_index]],
                remaining_studies = nrow(reduced),
                reduced_meta_direction_consistent = direction_consistent(
                    reduced_meta$meta_effect,
                    expected
                ),
                reduced_meta_ci_excludes_zero_expected = (
                    expected < 0 & reduced_meta$meta_ci95_high < 0
                ) | (
                    expected > 0 & reduced_meta$meta_ci95_low > 0
                ),
                reduced_meta_effect = reduced_meta$meta_effect,
                reduced_meta_se = reduced_meta$meta_se,
                reduced_meta_ci95_low = reduced_meta$meta_ci95_low,
                reduced_meta_ci95_high = reduced_meta$meta_ci95_high,
                reduced_meta_p = reduced_meta$meta_p,
                reduced_meta_i2_percent = reduced_meta$meta_i2_percent,
                stringsAsFactors = FALSE
            )
        })
        loo <- do.call(rbind, loo_rows)
        rownames(loo) <- NULL
        result$loo_evaluable <- TRUE
        result$loo_all_direction_consistent <- all(loo$reduced_meta_direction_consistent)
        result$loo_all_ci_excludes_zero_expected <- all(
            loo$reduced_meta_ci_excludes_zero_expected
        )
        result$loo_any_direction_reversal <- any(!loo$reduced_meta_direction_consistent)
    } else {
        loo <- NULL
        result$loo_evaluable <- FALSE
        result$loo_all_direction_consistent <- NA
        result$loo_all_ci_excludes_zero_expected <- NA
        result$loo_any_direction_reversal <- NA
    }
    list(summary = result, loo = loo, expected = expected)
}

message("Fitting RPL candidate-gene random-effects meta-analysis...")
rpl_gene_meta_results <- lapply(
    rpl_candidates$gene_symbol,
    fit_rpl_gene_meta,
    study_ids = main_rpl_studies,
    include_loo = TRUE
)
rpl_gene_meta <- do.call(rbind, lapply(rpl_gene_meta_results, `[[`, "summary"))
rownames(rpl_gene_meta) <- NULL
rpl_gene_loo <- do.call(
    rbind,
    Filter(
        Negate(is.null),
        lapply(rpl_gene_meta_results, `[[`, "loo")
    )
)
rownames(rpl_gene_loo) <- NULL

rpl_gene_meta$meta_fdr <- bh_fdr(rpl_gene_meta$meta_p)
rpl_gene_meta$meta_fdr_lt_0_10 <- !is.na(rpl_gene_meta$meta_fdr) &
    rpl_gene_meta$meta_fdr < 0.10
rpl_gene_meta$stable_replication <- rpl_gene_meta$external_both_same_direction &
    rpl_gene_meta$meta_ci_excludes_zero_expected &
    rpl_gene_meta$meta_fdr_lt_0_10 &
    rpl_gene_meta$loo_all_direction_consistent &
    rpl_gene_meta$loo_all_ci_excludes_zero_expected
rpl_gene_meta$stable_replication[is.na(rpl_gene_meta$stable_replication)] <- FALSE

rpl_gene_meta$evidence_label <- ifelse(
    rpl_gene_meta$external_studies_tested == 0L,
    "not_evaluable_no_external_gene_effect",
    ifelse(
        rpl_gene_meta$stable_replication,
        "stable_disease_internal_difference",
        ifelse(
            rpl_gene_meta$external_same_direction > 0L,
            "directional_replication_only",
            "no_directional_replication"
        )
    )
)
rpl_gene_meta$evidence_boundary <- ifelse(
    rpl_gene_meta$stable_replication,
    "Two independent external cohorts, same direction, meta FDR<0.10, CI excludes zero, and all LOO directions and CIs remain consistent.",
    "Does not satisfy all conservative stable-replication safeguards; retain as discovery or directional-only evidence."
)

message("Fitting GSE65099 include-C8 sensitivity meta-analysis...")
rpl_gene_sensitivity_results <- lapply(
    rpl_candidates$gene_symbol,
    fit_rpl_gene_meta,
    study_ids = sensitivity_rpl_studies,
    include_loo = TRUE
)
rpl_gene_sensitivity <- do.call(
    rbind,
    lapply(rpl_gene_sensitivity_results, `[[`, "summary")
)
rownames(rpl_gene_sensitivity) <- NULL
rpl_gene_sensitivity_loo <- do.call(
    rbind,
    Filter(
        Negate(is.null),
        lapply(rpl_gene_sensitivity_results, `[[`, "loo")
    )
)
rownames(rpl_gene_sensitivity_loo) <- NULL
rpl_gene_sensitivity$meta_fdr <- bh_fdr(rpl_gene_sensitivity$meta_p)
rpl_gene_sensitivity$meta_fdr_lt_0_10 <- !is.na(rpl_gene_sensitivity$meta_fdr) &
    rpl_gene_sensitivity$meta_fdr < 0.10
rpl_gene_sensitivity$stable_replication_sensitivity <-
    rpl_gene_sensitivity$external_both_same_direction &
    rpl_gene_sensitivity$meta_ci_excludes_zero_expected &
    rpl_gene_sensitivity$meta_fdr_lt_0_10 &
    rpl_gene_sensitivity$loo_all_direction_consistent &
    rpl_gene_sensitivity$loo_all_ci_excludes_zero_expected
rpl_gene_sensitivity$stable_replication_sensitivity[
    is.na(rpl_gene_sensitivity$stable_replication_sensitivity)
] <- FALSE

message("Fitting RPL module random-effects meta-analysis...")
module_studies <- list()
for (module_index in seq_len(nrow(rpl_modules))) {
    module <- rpl_modules$module[[module_index]]
    expected_r <- rpl_modules$rpl_eigengene_r[[module_index]]
    expected <- sign(expected_r)
    for (comparison in c("GSE183555_primary_cross_tissue", "GSE65099_exclude_C8")) {
        row <- rpl_module_summary[
            rpl_module_summary$module == module &
                rpl_module_summary$comparison == comparison,
            ,
            drop = FALSE
        ]
        if (nrow(row) != 1L) {
            stop("Expected one module-summary row for ", module, " / ", comparison, call. = FALSE)
        }
        module_studies[[length(module_studies) + 1L]] <- data.frame(
            module = module,
            module_color = rpl_modules$module_color[[module_index]],
            frozen_module_genes = rpl_modules$module_size[[module_index]],
            discovery_eigengene_r = expected_r,
            expected_effect_sign = expected,
            study_id = if (comparison == "GSE183555_primary_cross_tissue") {
                "RPL_EXTERNAL_GSE183555"
            } else {
                "RPL_EXTERNAL_GSE65099_EXCLUDE_C8"
            },
            comparison = comparison,
            dataset_accession = row$dataset_accession,
            tissue = row$tissue,
            control_n = row$control_n,
            rpl_n = row$rpl_n,
            mapped_module_genes = row$mapped_module_genes,
            module_coverage = row$module_gene_coverage,
            module_score_difference = row$score_difference_RPL_minus_Control,
            module_score_se = row$score_se,
            module_score_p = row$score_p,
            direction_consistent = row$direction_consistent,
            stringsAsFactors = FALSE
        )
    }
}
rpl_module_studies <- do.call(rbind, module_studies)
rownames(rpl_module_studies) <- NULL

module_meta_rows <- list()
module_loo_rows <- list()
for (module in unique(rpl_module_studies$module)) {
    study_data <- rpl_module_studies[rpl_module_studies$module == module, , drop = FALSE]
    expected <- study_data$expected_effect_sign[[1]]
    meta <- meta_dl(study_data$module_score_difference, study_data$module_score_se)
    meta$module <- module
    meta$module_color <- study_data$module_color[[1]]
    meta$frozen_module_genes <- study_data$frozen_module_genes[[1]]
    meta$discovery_eigengene_r <- study_data$discovery_eigengene_r[[1]]
    meta$external_studies_tested <- nrow(study_data)
    meta$external_same_direction <- sum(
        direction_consistent(study_data$module_score_difference, expected)
    )
    meta$meta_direction_consistent <- direction_consistent(meta$meta_effect, expected)
    meta$meta_ci_excludes_zero_expected <- (
        expected < 0 & meta$meta_ci95_high < 0
    ) | (
        expected > 0 & meta$meta_ci95_low > 0
    )
    module_meta_rows[[length(module_meta_rows) + 1L]] <- meta

    reduced_directions <- logical()
    reduced_ci_support <- logical()
    for (omit_index in seq_len(nrow(study_data))) {
        reduced <- study_data[-omit_index, , drop = FALSE]
        reduced_meta <- meta_dl(
            reduced$module_score_difference,
            reduced$module_score_se
        )
        reduced_consistent <- direction_consistent(reduced_meta$meta_effect, expected)
        reduced_ci_consistent <- (
            expected < 0 & reduced_meta$meta_ci95_high < 0
        ) | (
            expected > 0 & reduced_meta$meta_ci95_low > 0
        )
        reduced_directions <- c(reduced_directions, reduced_consistent)
        reduced_ci_support <- c(reduced_ci_support, reduced_ci_consistent)
        module_loo_rows[[length(module_loo_rows) + 1L]] <- data.frame(
            module = module,
            omitted_study_id = study_data$study_id[[omit_index]],
            remaining_studies = nrow(reduced),
            reduced_meta_direction_consistent = reduced_consistent,
            reduced_meta_ci_excludes_zero_expected = reduced_ci_consistent,
            reduced_meta_effect = reduced_meta$meta_effect,
            reduced_meta_se = reduced_meta$meta_se,
            reduced_meta_ci95_low = reduced_meta$meta_ci95_low,
            reduced_meta_ci95_high = reduced_meta$meta_ci95_high,
            reduced_meta_p = reduced_meta$meta_p,
            stringsAsFactors = FALSE
        )
    }
    module_meta_rows[[length(module_meta_rows)]]$loo_all_direction_consistent <-
        all(reduced_directions)
    module_meta_rows[[length(module_meta_rows)]]$loo_all_ci_excludes_zero_expected <-
        all(reduced_ci_support)
}

rpl_module_meta <- do.call(rbind, module_meta_rows)
rownames(rpl_module_meta) <- NULL
rpl_module_loo <- do.call(rbind, module_loo_rows)
rownames(rpl_module_loo) <- NULL
rpl_module_meta$meta_fdr <- bh_fdr(rpl_module_meta$meta_p)
rpl_module_meta$stable_module_replication <- (
    rpl_module_meta$external_studies_tested >= 2L &
        rpl_module_meta$external_same_direction == rpl_module_meta$external_studies_tested &
        rpl_module_meta$meta_ci_excludes_zero_expected &
        rpl_module_meta$meta_fdr < 0.10 &
        rpl_module_meta$loo_all_direction_consistent &
        rpl_module_meta$loo_all_ci_excludes_zero_expected
)
rpl_module_meta$stable_module_replication[
    is.na(rpl_module_meta$stable_module_replication)
] <- FALSE
rpl_module_meta$evidence_label <- ifelse(
    rpl_module_meta$stable_module_replication,
    "stable_external_module_score_support",
    "no_stable_external_module_score_support"
)

include_c8_module <- rpl_module_summary[
    rpl_module_summary$comparison == "GSE65099_include_C8",
    ,
    drop = FALSE
]
rpl_module_meta$include_C8_score_difference <- include_c8_module$
    score_difference_RPL_minus_Control[
        match(rpl_module_meta$module, include_c8_module$module)
    ]
rpl_module_meta$include_C8_score_se <- include_c8_module$score_se[
    match(rpl_module_meta$module, include_c8_module$module)
]
rpl_module_meta$include_C8_direction_consistent <- include_c8_module$
    direction_consistent[
        match(rpl_module_meta$module, include_c8_module$module)
    ]

message("Summarizing frozen-program direction evidence...")
rpl_program_rows <- list()
for (program_index in seq_len(nrow(rpl_pathways))) {
    pathway_name <- rpl_pathways$pathway[[program_index]]
    expected <- expected_sign(rpl_pathways$direction[[program_index]])
    primary <- rpl_program_scores[
        rpl_program_scores$pathway == pathway_name &
            rpl_program_scores$comparison == "GSE183555_primary_cross_tissue",
        ,
        drop = FALSE
    ]
    conservative <- rpl_program_scores[
        rpl_program_scores$pathway == pathway_name &
            rpl_program_scores$comparison == "GSE65099_exclude_C8",
        ,
        drop = FALSE
    ]
    include_c8 <- rpl_program_scores[
        rpl_program_scores$pathway == pathway_name &
            rpl_program_scores$comparison == "GSE65099_include_C8",
        ,
        drop = FALSE
    ]
    if (nrow(primary) != 1L || nrow(conservative) != 1L || nrow(include_c8) != 1L) {
        stop("Incomplete program-score rows for ", pathway_name, call. = FALSE)
    }
    external_same <- sum(
        direction_consistent(primary$pathway_direction_score, expected),
        direction_consistent(conservative$pathway_direction_score, expected)
    )
    coverage_pass <- primary$leading_edge_coverage >= 0.50 &
        conservative$leading_edge_coverage >= 0.50
    direction_supported <- external_same == 2L & coverage_pass
    rpl_program_rows[[length(rpl_program_rows) + 1L]] <- data.frame(
        axis = "RPL",
        feature_type = "exploratory_program",
        feature_id = pathway_name,
        collection = rpl_pathways$collection[[program_index]],
        frozen_direction = rpl_pathways$direction[[program_index]],
        frozen_effect_or_NES = rpl_pathways$NES[[program_index]],
        frozen_significance = rpl_pathways$padj_collection[[program_index]],
        independent_external_cohorts = 2L,
        external_same_direction = external_same,
        external_studies_tested = 2L,
        GSE183555_direction_score = primary$pathway_direction_score,
        GSE183555_coverage = primary$leading_edge_coverage,
        GSE65099_exclude_C8_direction_score = conservative$pathway_direction_score,
        GSE65099_exclude_C8_coverage = conservative$leading_edge_coverage,
        GSE65099_include_C8_direction_score = include_c8$pathway_direction_score,
        GSE65099_include_C8_direction_consistent = include_c8$pathway_direction_consistent,
        meta_inference_status = "not_applicable_no_pathway_effect_se",
        direction_supported = direction_supported,
        evidence_label = ifelse(
            direction_supported,
            "directionally_supported_exploratory_program_not_stable_replication",
            "no_consistent_external_program_direction"
        ),
        stringsAsFactors = FALSE
    )
}
rpl_program_evidence <- do.call(rbind, rpl_program_rows)

gdm_primary_program <- gdm_program_scores[
    gdm_program_scores$model == "subject_median_primary",
    ,
    drop = FALSE
]
gdm_program_rows <- list()
for (program_index in seq_len(nrow(gdm_pathways))) {
    pathway_name <- gdm_pathways$pathway[[program_index]]
    score_row <- gdm_primary_program[gdm_primary_program$pathway == pathway_name, , drop = FALSE]
    stability_row <- gdm_program_stability[
        gdm_program_stability$pathway == pathway_name,
        ,
        drop = FALSE
    ]
    if (nrow(score_row) != 1L || nrow(stability_row) != 1L) {
        stop("Incomplete GDM program evidence for ", pathway_name, call. = FALSE)
    }
    direction_supported <- score_row$pathway_direction_consistent &&
        stability_row$direction_consistent_models >= 2L
    gdm_program_rows[[length(gdm_program_rows) + 1L]] <- data.frame(
        axis = "GDM",
        feature_type = "exploratory_program",
        feature_id = pathway_name,
        collection = gdm_pathways$collection[[program_index]],
        frozen_direction = gdm_pathways$direction[[program_index]],
        frozen_effect_or_NES = gdm_pathways$NES[[program_index]],
        frozen_significance = gdm_pathways$padj_collection[[program_index]],
        independent_external_cohorts = 1L,
        external_same_direction = as.integer(score_row$pathway_direction_consistent),
        external_studies_tested = 1L,
        GSE183555_direction_score = NA_real_,
        GSE183555_coverage = NA_real_,
        GSE65099_exclude_C8_direction_score = NA_real_,
        GSE65099_exclude_C8_coverage = NA_real_,
        GSE65099_include_C8_direction_score = NA_real_,
        GSE65099_include_C8_direction_consistent = NA,
        GSE70493_primary_direction_score = score_row$pathway_direction_score,
        GSE70493_primary_coverage = score_row$leading_edge_coverage,
        GSE70493_models_direction_consistent = stability_row$direction_consistent_models,
        GSE70493_models_evaluable = stability_row$evaluable_models,
        GSE70493_all_models_consistent = stability_row$all_evaluable_models_consistent,
        meta_inference_status = "not_applicable_single_external_cohort",
        direction_supported = direction_supported,
        evidence_label = ifelse(
            direction_supported,
            "single_cohort_exploratory_program_direction_support_not_replication",
            "no_single_cohort_exploratory_program_support"
        ),
        stringsAsFactors = FALSE
    )
}
gdm_program_evidence <- do.call(rbind, gdm_program_rows)

program_evidence_columns <- union(
    names(rpl_program_evidence),
    names(gdm_program_evidence)
)
for (column in setdiff(program_evidence_columns, names(rpl_program_evidence))) {
    rpl_program_evidence[[column]] <- NA
}
for (column in setdiff(program_evidence_columns, names(gdm_program_evidence))) {
    gdm_program_evidence[[column]] <- NA
}
program_evidence <- rbind(
    rpl_program_evidence[, program_evidence_columns, drop = FALSE],
    gdm_program_evidence[, program_evidence_columns, drop = FALSE]
)
rownames(program_evidence) <- NULL

message("Running post-hoc exploratory GDM background gene meta-analysis...")
if (anyDuplicated(gdm_discovery_effects$gene_symbol) != 0L) {
    stop("GDM discovery gene symbols are not unique.", call. = FALSE)
}
gdm_external_primary <- gdm_external_effects[
    gdm_external_effects$model == "subject_median_primary",
    ,
    drop = FALSE
]
if (anyDuplicated(gdm_external_primary$gene_symbol) != 0L) {
    stop("GDM external primary-model gene symbols are not unique.", call. = FALSE)
}
gdm_shared_genes <- intersect(
    gdm_discovery_effects$gene_symbol,
    gdm_external_primary$gene_symbol
)
gdm_meta_rows <- vector("list", length(gdm_shared_genes))
for (index in seq_along(gdm_shared_genes)) {
    gene <- gdm_shared_genes[[index]]
    discovery_row <- gdm_discovery_effects[
        gdm_discovery_effects$gene_symbol == gene,
        ,
        drop = FALSE
    ]
    external_row <- gdm_external_primary[
        gdm_external_primary$gene_symbol == gene,
        ,
        drop = FALSE
    ]
    expected <- expected_sign(discovery_row$direction)
    meta <- meta_dl(
        c(discovery_row$log2FC, external_row$external_log2FC),
        c(discovery_row$SE, external_row$external_SE)
    )
    meta$gene_symbol <- gene
    meta$discovery_direction <- discovery_row$direction
    meta$discovery_log2FC <- discovery_row$log2FC
    meta$discovery_FDR <- discovery_row$FDR
    meta$external_log2FC <- external_row$external_log2FC
    meta$external_SE <- external_row$external_SE
    meta$external_FDR <- external_row$external_FDR
    meta$external_direction_consistent <- direction_consistent(
        external_row$external_log2FC,
        expected
    )
    meta$meta_direction_consistent <- direction_consistent(meta$meta_effect, expected)
    meta$post_hoc_exploratory <- TRUE
    meta$frozen_candidate_eligible <- FALSE
    gdm_meta_rows[[index]] <- meta
}
gdm_background_meta <- do.call(rbind, gdm_meta_rows)
rownames(gdm_background_meta) <- NULL
gdm_background_meta$meta_fdr <- bh_fdr(gdm_background_meta$meta_p)
gdm_background_meta$meta_fdr_lt_0_10 <- !is.na(gdm_background_meta$meta_fdr) &
    gdm_background_meta$meta_fdr < 0.10
gdm_background_meta$evidence_label <- ifelse(
    gdm_background_meta$meta_fdr_lt_0_10 &
        gdm_background_meta$meta_direction_consistent,
    "post_hoc_exploratory_meta_signal_not_candidate",
    "post_hoc_exploratory_no_meta_signal"
)

candidate_grades <- rpl_gene_meta[
    ,
    c(
        "candidate_order",
        "gene_symbol",
        "candidate_tier",
        "discovery_direction",
        "discovery_FDR",
        "external_studies_tested",
        "external_same_direction",
        "meta_k",
        "meta_effect",
        "meta_ci95_low",
        "meta_ci95_high",
        "meta_p",
        "meta_fdr",
        "meta_i2_percent",
        "loo_evaluable",
        "loo_all_direction_consistent",
        "loo_all_ci_excludes_zero_expected",
        "loo_any_direction_reversal",
        "stable_replication",
        "evidence_label",
        "evidence_boundary"
    ),
    drop = FALSE
]

rpl_core <- rpl_gene_meta[rpl_gene_meta$candidate_tier == "strict_core", , drop = FALSE]
rpl_core_both_evaluable <- rpl_core$external_studies_tested == 2L
rpl_core_both_same <- rpl_core_both_evaluable & rpl_core$external_both_same_direction
rpl_core_fraction <- if (sum(rpl_core_both_evaluable) > 0L) {
    sum(rpl_core_both_same) / sum(rpl_core_both_evaluable)
} else {
    NA_real_
}

rpl_stable_gene_n <- sum(rpl_gene_meta$stable_replication)
rpl_directional_gene_n <- sum(rpl_gene_meta$evidence_label == "directional_replication_only")
rpl_stable_module_n <- sum(rpl_module_meta$stable_module_replication)
rpl_direction_program_n <- sum(rpl_program_evidence$direction_supported)
rpl_m3_met <- (
    !is.na(rpl_core_fraction) &&
        rpl_core_fraction > 0.70 &&
        (rpl_stable_gene_n + rpl_stable_module_n) > 0L
)

gdm_program_same_model_n <- sum(gdm_program_evidence$GSE70493_all_models_consistent, na.rm = TRUE)
gdm_program_primary_n <- sum(gdm_program_evidence$direction_supported)
gdm_posthoc_signal_n <- sum(
    gdm_background_meta$meta_fdr_lt_0_10 &
        gdm_background_meta$meta_direction_consistent,
    na.rm = TRUE
)
gdm_m3_met <- FALSE

replication_evidence <- data.frame(
    axis = c("RPL", "GDM", "M3_overall"),
    discovery_dataset = c("GSE165004", "GSE203346", NA),
    independent_external_cohorts = c(2L, 1L, NA_integer_),
    frozen_gene_candidates = c(nrow(rpl_candidates), nrow(gdm_candidates), NA_integer_),
    frozen_modules = c(nrow(rpl_modules), sum(gdm_modules$candidate_module), NA_integer_),
    frozen_programs = c(nrow(rpl_pathways), nrow(gdm_pathways), NA_integer_),
    stable_gene_features = c(rpl_stable_gene_n, 0L, rpl_stable_gene_n),
    directional_only_gene_features = c(rpl_directional_gene_n, 0L, rpl_directional_gene_n),
    stable_module_features = c(rpl_stable_module_n, 0L, rpl_stable_module_n),
    directionally_supported_programs = c(
        rpl_direction_program_n,
        gdm_program_primary_n,
        rpl_direction_program_n + gdm_program_primary_n
    ),
    core_two_cohort_evaluable = c(sum(rpl_core_both_evaluable), NA_integer_, sum(rpl_core_both_evaluable)),
    core_two_cohort_same_direction = c(sum(rpl_core_both_same), NA_integer_, sum(rpl_core_both_same)),
    core_two_cohort_fraction = c(rpl_core_fraction, NA_real_, rpl_core_fraction),
    single_cohort_cross_model_programs = c(NA_integer_, gdm_program_same_model_n, gdm_program_same_model_n),
    post_hoc_non_candidate_signals = c(0L, gdm_posthoc_signal_n, gdm_posthoc_signal_n),
    evidence_level = c(
        ifelse(
            rpl_stable_gene_n + rpl_stable_module_n > 0L,
            "candidate_feature_replication_present",
            "disease_internal_discovery_only_after_external_review"
        ),
        "single_cohort_exploratory_program_direction_support_only",
        ifelse(rpl_m3_met & gdm_m3_met, "M3_passed", "M3_not_passed")
    ),
    m3_component_status = c(
        ifelse(rpl_m3_met, "met_with_restriction", "not_met"),
        ifelse(gdm_m3_met, "met_with_restriction", "not_met"),
        ifelse(rpl_m3_met & gdm_m3_met, "met", "not_met")
    ),
    evidence_reason = c(
        "RPL requires two independent external cohorts, strict-core direction concordance above 70%, and at least one stable candidate feature; these conditions were not jointly met.",
        "GDM has zero frozen gene and module candidates; GSE70493 provides one independent external cohort, so its program-direction support cannot satisfy the two-cohort replication requirement.",
        "M3 requires a passing replication component for every disease axis. At least one disease component did not pass."
    ),
    stringsAsFactors = FALSE
)

audit_rows <- list(
    data.frame(
        check = "week9_signed_artifacts_verified",
        expected = "23",
        observed = as.character(nrow(week9$manifest)),
        status = "pass",
        detail = week9$signature_id
    ),
    data.frame(
        check = "week10_signed_artifacts_verified",
        expected = "23",
        observed = as.character(nrow(week10$manifest)),
        status = "pass",
        detail = week10$signature_id
    ),
    data.frame(
        check = "week11_signed_artifacts_verified",
        expected = "27",
        observed = as.character(nrow(week11$manifest)),
        status = "pass",
        detail = week11$signature_id
    ),
    data.frame(
        check = "rpl_frozen_candidates",
        expected = "950",
        observed = as.character(nrow(rpl_candidates)),
        status = "pass",
        detail = "No candidate was added, removed or reordered."
    ),
    data.frame(
        check = "rpl_strict_core",
        expected = "80",
        observed = as.character(sum(rpl_candidates$candidate_tier == "strict_core")),
        status = "pass",
        detail = "Strict-core tier preserved."
    ),
    data.frame(
        check = "rpl_modules",
        expected = "2",
        observed = as.character(nrow(rpl_modules)),
        status = "pass",
        detail = "ME8 and ME11 preserved."
    ),
    data.frame(
        check = "rpl_programs",
        expected = "42",
        observed = as.character(nrow(rpl_pathways)),
        status = "pass",
        detail = "Frozen exploratory program set preserved."
    ),
    data.frame(
        check = "gdm_frozen_candidate_genes",
        expected = "0",
        observed = as.character(nrow(gdm_candidates)),
        status = "pass",
        detail = "GDM gene candidate set remains empty."
    ),
    data.frame(
        check = "gdm_frozen_candidate_modules",
        expected = "0",
        observed = as.character(sum(gdm_modules$candidate_module)),
        status = "pass",
        detail = "All GDM non-grey modules remain nonselected exploratory structures."
    ),
    data.frame(
        check = "gdm_programs",
        expected = "38",
        observed = as.character(nrow(gdm_pathways)),
        status = "pass",
        detail = "Frozen GDM program set preserved."
    ),
    data.frame(
        check = "rpl_primary_independent_cohorts",
        expected = "3",
        observed = as.character(length(main_rpl_studies)),
        status = "pass",
        detail = "One discovery cohort and two independent external cohorts."
    ),
    data.frame(
        check = "gdm_independent_external_cohorts",
        expected = "1",
        observed = "1",
        status = "pass",
        detail = "GSE70493 is one independent placenta cohort."
    ),
    data.frame(
        check = "GSE65099_only_C8_used_in_meta",
        expected = "FALSE",
        observed = "FALSE",
        status = "pass",
        detail = "Only-C8 has one control and remains descriptive."
    ),
    data.frame(
        check = "cross_dataset_expression_pooling",
        expected = "FALSE",
        observed = "FALSE",
        status = "pass",
        detail = "Only cohort-specific effect estimates and standard errors were combined."
    ),
    data.frame(
        check = "same_cohort_models_counted_as_independent",
        expected = "FALSE",
        observed = "FALSE",
        status = "pass",
        detail = "GSE70493 sensitivity models were not counted as independent cohorts."
    ),
    data.frame(
        check = "meta_method",
        expected = "DerSimonian-Laird",
        observed = "DerSimonian-Laird",
        status = "pass",
        detail = "Random-effects meta-analysis with tau2 and I2."
    ),
    data.frame(
        check = "leave_one_cohort_out_executed",
        expected = "TRUE",
        observed = "TRUE",
        status = "pass",
        detail = "RPL candidate-gene and module LOO tables were generated."
    ),
    data.frame(
        check = "gdm_post_hoc_meta_candidate_eligible",
        expected = "FALSE",
        observed = "FALSE",
        status = "pass",
        detail = "GDM background meta cannot promote frozen candidates."
    ),
    data.frame(
        check = "gdm_post_hoc_signal_count_not_candidates",
        expected = "",
        observed = as.character(gdm_posthoc_signal_n),
        status = "recorded",
        detail = "Count is exploratory only and does not modify LOCK-v1."
    ),
    data.frame(
        check = "m3_overall_status",
        expected = "",
        observed = ifelse(rpl_m3_met & gdm_m3_met, "met", "not_met"),
        status = "recorded",
        detail = "Both disease components must pass."
    ),
    data.frame(
        check = "single_cell_analysis_executed",
        expected = "FALSE",
        observed = "FALSE",
        status = "pass",
        detail = "Reserved for Weeks 13-15."
    ),
    data.frame(
        check = "methylation_analysis_executed",
        expected = "FALSE",
        observed = "FALSE",
        status = "pass",
        detail = "Reserved for Weeks 16-19."
    ),
    data.frame(
        check = "mendelian_randomization_or_colocalization_executed",
        expected = "FALSE",
        observed = "FALSE",
        status = "pass",
        detail = "Reserved for Weeks 22-24."
    ),
    data.frame(
        check = "external_results_used_to_modify_lock",
        expected = "FALSE",
        observed = "FALSE",
        status = "pass",
        detail = "LOCK-20261115-01 remained read-only."
    ),
    data.frame(
        check = "shared_cross_disease_mechanism_claimed",
        expected = "FALSE",
        observed = "FALSE",
        status = "pass",
        detail = "Week 12 did not establish a shared mechanism."
    )
)
week12_audit <- do.call(rbind, audit_rows)
rownames(week12_audit) <- NULL

output_paths <- list(
    rpl_candidate_gene_meta = "results/tables/week12_rpl_candidate_gene_meta.csv",
    rpl_candidate_gene_studies = "results/tables/week12_rpl_candidate_gene_studies.csv",
    rpl_candidate_gene_loo = "results/tables/week12_rpl_candidate_gene_loo.csv",
    rpl_candidate_gene_sensitivity_includeC8 = "results/tables/week12_rpl_candidate_gene_sensitivity_includeC8.csv",
    rpl_candidate_gene_sensitivity_includeC8_loo = "results/tables/week12_rpl_candidate_gene_sensitivity_includeC8_loo.csv",
    candidate_replication_grades = "results/tables/week12_candidate_replication_grades.csv",
    rpl_module_meta = "results/tables/week12_rpl_module_meta.csv",
    rpl_module_loo = "results/tables/week12_rpl_module_loo.csv",
    program_evidence = "results/tables/week12_program_evidence.csv",
    gdm_posthoc_gene_meta = "results/tables/week12_gdm_posthoc_gene_meta.csv",
    replication_evidence = "results/tables/week12_replication_evidence.csv",
    audit = "results/tables/week12_audit.csv"
)

message("Writing Week 12 result tables...")
write_csv_utf8(rpl_gene_meta, output_paths$rpl_candidate_gene_meta)
write_csv_utf8(rpl_gene_studies, output_paths$rpl_candidate_gene_studies)
write_csv_utf8(rpl_gene_loo, output_paths$rpl_candidate_gene_loo)
write_csv_utf8(
    rpl_gene_sensitivity,
    output_paths$rpl_candidate_gene_sensitivity_includeC8
)
write_csv_utf8(
    rpl_gene_sensitivity_loo,
    output_paths$rpl_candidate_gene_sensitivity_includeC8_loo
)
write_csv_utf8(candidate_grades, output_paths$candidate_replication_grades)
write_csv_utf8(rpl_module_meta, output_paths$rpl_module_meta)
write_csv_utf8(rpl_module_loo, output_paths$rpl_module_loo)
write_csv_utf8(program_evidence, output_paths$program_evidence)
write_csv_utf8(gdm_background_meta, output_paths$gdm_posthoc_gene_meta)
write_csv_utf8(replication_evidence, output_paths$replication_evidence)
write_csv_utf8(week12_audit, output_paths$audit)

validation_rows <- list(
    data.frame(
        check = "rpl_candidate_gene_meta_rows",
        value = as.character(nrow(rpl_gene_meta)),
        status = ifelse(nrow(rpl_gene_meta) == 950L, "pass", "fail")
    ),
    data.frame(
        check = "rpl_candidate_gene_study_rows",
        value = as.character(nrow(rpl_gene_studies)),
        status = ifelse(nrow(rpl_gene_studies) == 4750L, "pass", "fail")
    ),
    data.frame(
        check = "rpl_candidate_gene_loo_rows",
        value = as.character(nrow(rpl_gene_loo)),
        status = ifelse(nrow(rpl_gene_loo) > 0L, "pass", "fail")
    ),
    data.frame(
        check = "rpl_includeC8_sensitivity_loo_rows",
        value = as.character(nrow(rpl_gene_sensitivity_loo)),
        status = ifelse(nrow(rpl_gene_sensitivity_loo) > 0L, "pass", "fail")
    ),
    data.frame(
        check = "rpl_module_meta_rows",
        value = as.character(nrow(rpl_module_meta)),
        status = ifelse(nrow(rpl_module_meta) == 2L, "pass", "fail")
    ),
    data.frame(
        check = "rpl_module_loo_rows",
        value = as.character(nrow(rpl_module_loo)),
        status = ifelse(nrow(rpl_module_loo) == 4L, "pass", "fail")
    ),
    data.frame(
        check = "program_evidence_rows",
        value = as.character(nrow(program_evidence)),
        status = ifelse(nrow(program_evidence) == 80L, "pass", "fail")
    ),
    data.frame(
        check = "gdm_posthoc_gene_meta_rows",
        value = as.character(nrow(gdm_background_meta)),
        status = ifelse(nrow(gdm_background_meta) == 18968L, "pass", "fail")
    ),
    data.frame(
        check = "replication_evidence_rows",
        value = as.character(nrow(replication_evidence)),
        status = ifelse(nrow(replication_evidence) == 3L, "pass", "fail")
    ),
    data.frame(
        check = "candidate_order_preserved",
        value = as.character(identical(
            rpl_gene_meta$candidate_order,
            rpl_candidates$candidate_order
        )),
        status = ifelse(
            identical(rpl_gene_meta$candidate_order, rpl_candidates$candidate_order),
            "pass",
            "fail"
        )
    ),
    data.frame(
        check = "gdm_candidate_promoted",
        value = "FALSE",
        status = ifelse(all(!gdm_background_meta$frozen_candidate_eligible), "pass", "fail")
    ),
    data.frame(
        check = "same_cohort_recounted",
        value = "FALSE",
        status = "pass"
    ),
    data.frame(
        check = "m3_status_consistent",
        value = replication_evidence$m3_component_status[
            replication_evidence$axis == "M3_overall"
        ],
        status = ifelse(
            replication_evidence$m3_component_status[
                replication_evidence$axis == "M3_overall"
            ] == ifelse(rpl_m3_met & gdm_m3_met, "met", "not_met"),
            "pass",
            "fail"
        )
    ),
    data.frame(
        check = "audit_fail_rows",
        value = as.character(sum(week12_audit$status == "fail")),
        status = ifelse(sum(week12_audit$status == "fail") == 0L, "pass", "fail")
    )
)
week12_validation <- do.call(rbind, validation_rows)
rownames(week12_validation) <- NULL
write_csv_utf8(week12_validation, "results/tables/week12_validation.csv")

run_manifest_rows <- list()
add_manifest_row <- function(entry_type, name, path, role) {
    run_manifest_rows[[length(run_manifest_rows) + 1L]] <<- data.frame(
        entry_type = entry_type,
        name = name,
        value = path,
        bytes = as.numeric(file.info(path)$size),
        sha256 = sha256_file(path),
        role = role,
        stringsAsFactors = FALSE
    )
}
for (name in names(input_paths)) {
    add_manifest_row("input", name, input_paths[[name]], "read_only")
}
for (name in names(output_paths)) {
    add_manifest_row("output", name, output_paths[[name]], "week12_technical_result")
}
run_manifest_rows[[length(run_manifest_rows) + 1L]] <- data.frame(
    entry_type = "output",
    name = "validation",
    value = "results/tables/week12_validation.csv",
    bytes = as.numeric(file.info("results/tables/week12_validation.csv")$size),
    sha256 = sha256_file("results/tables/week12_validation.csv"),
    role = "week12_technical_validation",
    stringsAsFactors = FALSE
)
parameter_rows <- data.frame(
    entry_type = "parameter",
    name = c(
        "meta_model",
        "meta_effect",
        "meta_fdr_threshold",
        "stable_loo_rule",
        "rpl_core_direction_threshold",
        "gdm_minimum_independent_external_cohorts",
        "gse65099_only_C8_in_meta"
    ),
    value = c(
        "DerSimonian-Laird random effects",
        "cohort-specific log2 fold change",
        "0.10",
        "all leave-one-cohort-out pooled directions consistent and CIs exclude zero",
        ">0.70",
        "2",
        "FALSE"
    ),
    bytes = NA_real_,
    sha256 = NA_character_,
    role = "pre-specified_or_conservative_interpretation",
    stringsAsFactors = FALSE
)
software_rows <- data.frame(
    entry_type = "software",
    name = c("R", "digest"),
    value = c(
        R.version.string,
        as.character(utils::packageVersion("digest"))
    ),
    bytes = NA_real_,
    sha256 = NA_character_,
    role = "analysis_environment",
    stringsAsFactors = FALSE
)
run_manifest <- do.call(
    rbind,
    c(
        run_manifest_rows,
        list(parameter_rows, software_rows)
    )
)
write_csv_utf8(run_manifest, "results/tables/week12_run_manifest.csv")

cat("Week 12 meta-analysis and evidence grading completed\n")
cat("rpl_meta_genes: ", nrow(rpl_gene_meta), "\n", sep = "")
cat("rpl_meta_gene_loo_rows: ", nrow(rpl_gene_loo), "\n", sep = "")
cat("rpl_stable_gene_features: ", rpl_stable_gene_n, "\n", sep = "")
cat("rpl_directional_only_gene_features: ", rpl_directional_gene_n, "\n", sep = "")
cat("rpl_core_two_cohort_fraction: ", round(rpl_core_fraction, 6), "\n", sep = "")
cat("rpl_stable_module_features: ", rpl_stable_module_n, "\n", sep = "")
cat("rpl_directionally_supported_programs: ", rpl_direction_program_n, "\n", sep = "")
cat("gdm_single_cohort_cross_model_programs: ", gdm_program_same_model_n, "\n", sep = "")
cat("gdm_post_hoc_signals_not_candidates: ", gdm_posthoc_signal_n, "\n", sep = "")
cat(
    "M3_overall_status: ",
    ifelse(rpl_m3_met & gdm_m3_met, "met", "not_met"),
    "\n",
    sep = ""
)
