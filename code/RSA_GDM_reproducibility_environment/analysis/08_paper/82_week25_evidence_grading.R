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
    stop("Run the Week 25 evidence-grading analysis from the RSA_GDM_project root.")
}

read_csv_utf8 <- function(path) {
    lines <- readLines(path, warn = FALSE, encoding = "UTF-8")
    if (length(lines) > 0L) {
        lines[[1L]] <- sub("^\ufeff", "", lines[[1L]])
    }
    if (length(lines) == 0L) {
        return(data.frame())
    }
    utils::read.csv(
        text = paste(lines, collapse = "\n"),
        check.names = FALSE,
        stringsAsFactors = FALSE,
        quote = "\""
    )
}

count_data_rows <- function(path) {
    lines <- readLines(path, warn = FALSE, encoding = "UTF-8")
    max(0L, length(lines) - 1L)
}

write_csv <- function(data, path) {
    utils::write.csv(
        data,
        path,
        row.names = FALSE,
        quote = TRUE,
        na = "",
        fileEncoding = "UTF-8"
    )
}

sha256_file <- function(path) {
    toupper(digest::digest(
        file = path,
        algo = "sha256",
        serialize = FALSE
    ))
}

as_logical_safe <- function(value) {
    value <- toupper(trimws(as.character(value)))
    value %in% c("TRUE", "T", "1", "YES")
}

path_key <- function(path) {
    gsub("\\\\", "/", path)
}

input_paths <- c(
    lock_candidates =
        "results/tables/lock_v1/rpl_candidate_genes.csv",
    lock_gdm_candidates =
        "results/tables/lock_v1/gdm_candidate_genes.csv",
    week12_grades =
        "results/tables/week12_candidate_replication_grades.csv",
    week12_evidence =
        "results/tables/week12_replication_evidence.csv",
    week19_matrix =
        "results/tables/week19_multimodal_evidence_matrix.csv",
    week19_axes =
        "results/tables/week19_candidate_axis_evidence.csv",
    week20_shared =
        "results/tables/week20_shared_program_table.csv",
    week21_permutation =
        "results/tables/week21_program_permutation_results.csv",
    week22_feasibility =
        "results/tables/week22_feasibility_decision.csv",
    week23_availability =
        "results/tables/week23_eqtl_candidate_availability.csv",
    week24_primary =
        "results/tables/week24_coloc_primary.csv",
    week24_prior =
        "results/tables/week24_coloc_prior_sensitivity.csv",
    week24_window =
        "results/tables/week24_coloc_window_sensitivity.csv",
    week24_mhc =
        "results/tables/week24_coloc_mhc_sensitivity.csv",
    week24_m6 =
        "results/tables/week24_m6_decision.csv"
)

missing_inputs <- input_paths[!file.exists(input_paths)]
if (length(missing_inputs) > 0L) {
    stop(
        "Week 25 inputs are missing: ",
        paste(missing_inputs, collapse = ", ")
    )
}

manifest_paths <- c(
    "results/tables/lock_v1/week9_signature_manifest.csv",
    "results/tables/week12_signature_manifest.csv",
    "results/tables/week19_signature_manifest.csv",
    "results/tables/week20_signature_manifest.csv",
    "results/tables/week21_signature_manifest.csv",
    "results/tables/week22_signature_manifest.csv",
    "results/tables/week23_signature_manifest.csv",
    "results/tables/week24_signature_manifest.csv"
)
missing_manifests <- manifest_paths[!file.exists(manifest_paths)]
if (length(missing_manifests) > 0L) {
    stop(
        "Week 25 historical manifests are missing: ",
        paste(missing_manifests, collapse = ", ")
    )
}

manifest_frames <- lapply(manifest_paths, function(path) {
    manifest <- read_csv_utf8(path)
    manifest$manifest_path <- path
    manifest
})
manifest_all <- do.call(rbind, manifest_frames)
manifest_all$path <- path_key(manifest_all$path)

input_integrity_rows <- lapply(names(input_paths), function(input_id) {
    relative_path <- input_paths[[input_id]]
    absolute_path <- file.path(project_root, relative_path)
    matching <- manifest_all[
        manifest_all$path == path_key(relative_path),
        ,
        drop = FALSE
    ]
    observed_sha256 <- sha256_file(absolute_path)
    observed_bytes <- as.numeric(file.info(absolute_path)$size)
    if (nrow(matching) == 0L) {
        return(data.frame(
            input_id = input_id,
            path = path_key(relative_path),
            bytes = observed_bytes,
            sha256 = observed_sha256,
            registered_manifests = NA_character_,
            registered_sha256 = NA_character_,
            hash_status = "not_registered_in_week9_to_week24_manifest",
            notes = "Input exists and is hashed for Week 25 provenance.",
            stringsAsFactors = FALSE,
            check.names = FALSE
        ))
    }
    matching_hashes <- unique(toupper(matching$sha256))
    consistent_manifest_hashes <- length(matching_hashes) == 1L
    hash_match <- consistent_manifest_hashes &&
        identical(observed_sha256, matching_hashes[[1L]])
    data.frame(
        input_id = input_id,
        path = path_key(relative_path),
        bytes = observed_bytes,
        sha256 = observed_sha256,
        registered_manifests = paste(
            unique(matching$manifest_path),
            collapse = ";"
        ),
        registered_sha256 = paste(
            matching_hashes,
            collapse = ";"
        ),
        hash_status = if (hash_match) {
            "pass"
        } else {
            "fail_hash_or_manifest_disagreement"
        },
        notes = "Compared with the Week 9-24 signed artifact manifests.",
        stringsAsFactors = FALSE,
        check.names = FALSE
    )
})
input_integrity <- do.call(rbind, input_integrity_rows)
if (any(input_integrity$hash_status == "fail_hash_or_manifest_disagreement")) {
    stop("A Week 25 input fails the signed-manifest hash audit.")
}
write_csv(
    input_integrity,
    "results/tables/week25_input_integrity.csv"
)

lock_candidates <- read_csv_utf8(input_paths[["lock_candidates"]])
lock_gdm_candidates <- count_data_rows(
    input_paths[["lock_gdm_candidates"]]
)
week12_grades <- read_csv_utf8(input_paths[["week12_grades"]])
week12_evidence <- read_csv_utf8(input_paths[["week12_evidence"]])
week19_matrix <- read_csv_utf8(input_paths[["week19_matrix"]])
week19_axes <- read_csv_utf8(input_paths[["week19_axes"]])
week20_shared <- read_csv_utf8(input_paths[["week20_shared"]])
week21_permutation <- read_csv_utf8(input_paths[["week21_permutation"]])
week22_feasibility <- read_csv_utf8(input_paths[["week22_feasibility"]])
week23_availability <- read_csv_utf8(input_paths[["week23_availability"]])
week24_primary <- read_csv_utf8(input_paths[["week24_primary"]])
week24_prior <- read_csv_utf8(input_paths[["week24_prior"]])
week24_window <- read_csv_utf8(input_paths[["week24_window"]])
week24_mhc <- read_csv_utf8(input_paths[["week24_mhc"]])
week24_m6 <- read_csv_utf8(input_paths[["week24_m6"]])

rpl_evidence <- week12_evidence[week12_evidence$axis == "RPL", ]
gdm_evidence <- week12_evidence[week12_evidence$axis == "GDM", ]
m3_evidence <- week12_evidence[
    week12_evidence$axis == "M3_overall",
]

rpl_axis <- week19_axes[
    week19_axes$candidate_axis_id == "RPL_DISEASE_AXIS",
]
gdm_axis <- week19_axes[
    week19_axes$candidate_axis_id == "GDM_DISEASE_AXIS",
]

strict_core <- lock_candidates[
    lock_candidates$candidate_tier == "strict_core",
]
if (nrow(strict_core) != 80L) {
    stop("LOCK-v1 strict-core candidates must contain 80 rows.")
}

stable_gene_features <- sum(
    as_logical_safe(week12_grades$stable_replication)
)
stable_strict_core <- sum(
    as_logical_safe(
        week12_grades$stable_replication[
            week12_grades$candidate_tier == "strict_core"
        ]
    )
)
rpl_external_cohorts <- as.integer(
    rpl_evidence$independent_external_cohorts[[1L]]
)
gdm_external_cohorts <- as.integer(
    gdm_evidence$independent_external_cohorts[[1L]]
)
strict_core_evaluable <- as.integer(
    rpl_evidence$core_two_cohort_evaluable[[1L]]
)
strict_core_same_direction <- as.integer(
    rpl_evidence$core_two_cohort_same_direction[[1L]]
)
strict_core_fraction <- as.numeric(
    rpl_evidence$core_two_cohort_fraction[[1L]]
)
m3_status <- m3_evidence$m3_component_status[[1L]]
m4_status_rpl <- rpl_axis$m4_component_status[[1L]]
m4_status_gdm <- gdm_axis$m4_component_status[[1L]]

program_pass <- as_logical_safe(
    week21_permutation$passes_permutation_and_fdr
)
program_pass_count <- sum(program_pass)
m5_status <- if (program_pass_count == 0L) {
    "not_met_no_program_passed_permutation_and_fdr"
} else {
    "requires_manual_review"
}

mr_clumps <- as.integer(
    week22_feasibility$independent_clumps[[1L]]
)
mr_minimum <- as.integer(
    week22_feasibility$minimum_instruments[[1L]]
)
mr_primary_run <- as_logical_safe(
    week22_feasibility$primary_ivw_run[[1L]]
)

coloc_evaluable <- week24_primary$coloc_status == "evaluated"
coloc_pp_h4 <- suppressWarnings(as.numeric(week24_primary$PP.H4))
max_primary_pp_h4 <- max(coloc_pp_h4, na.rm = TRUE)
strong_coloc_count <- sum(
    !is.na(coloc_pp_h4) & coloc_pp_h4 > 0.8
)
suggestive_coloc_count <- sum(
    !is.na(coloc_pp_h4) & coloc_pp_h4 >= 0.5
)
prior_pp_h4 <- suppressWarnings(
    as.numeric(week24_prior$PP.H4)
)
window_pp_h4 <- suppressWarnings(
    as.numeric(week24_window$PP.H4)
)
mhc_pp_h4 <- suppressWarnings(
    as.numeric(week24_mhc$PP.H4)
)
max_prior_pp_h4 <- max(prior_pp_h4, na.rm = TRUE)
max_window_pp_h4 <- max(window_pp_h4, na.rm = TRUE)
max_mhc_pp_h4 <- max(mhc_pp_h4, na.rm = TRUE)
m6_status <- week24_m6$m6_status[[1L]]
causal_claim <- week24_m6$causal_claim[[1L]]

if (m3_status != "not_met") {
    stop("Week 25 expects the signed M3 status to remain not_met.")
}
if (m4_status_rpl != "not_met" || m4_status_gdm != "not_met") {
    stop("Week 25 expects both signed M4 components to remain not_met.")
}
if (!grepl("^not_met_", m5_status)) {
    stop("Week 25 expects a non-passing M5 status.")
}
if (!grepl("^not_met_", m6_status) ||
    causal_claim != "not_established") {
    stop("Week 25 expects M6 not met and causal_claim not established.")
}

main_evidence_table <- data.frame(
    evidence_level = c(
        "E1_DISEASE_INTERNAL_DISCOVERY",
        "E2_INDEPENDENT_DIRECTIONAL_REPLICATION",
        "E3_RELIABLE_MECHANISTIC_CONTEXT",
        "E4_EXPLORATORY_GENETIC_SUPPORT",
        "S_CROSS_DISEASE_SHARED_AXIS"
    ),
    definition = c(
        paste(
            "Disease-internal expression and program discovery.",
            "This establishes candidates within a dataset, not external",
            "replication or mechanism."
        ),
        paste(
            "Prespecified candidate features retain direction in independent",
            "cohorts and meet the M3 joint rule."
        ),
        paste(
            "A reliable cell or epigenetic layer supports a disease-internal",
            "mechanistic context under the Week 19 M4 rule."
        ),
        paste(
            "MR or colocalization satisfies input, ancestry, tissue,",
            "sensitivity and minimum-evidence conditions under M6."
        ),
        paste(
            "A cross-disease program passes direction, matched permutation,",
            "FDR and independent support rules."
        )
    ),
    rpl_status = c(
        "supported_as_discovery",
        "not_met_despite_9_candidate_level_meta_support",
        m4_status_rpl,
        "not_established",
        "not_applicable"
    ),
    gdm_status = c(
        "gene_level_not_supported_exploratory_programs_only",
        "not_met_only_one_independent_external_cohort",
        m4_status_gdm,
        "not_established",
        "not_applicable"
    ),
    cross_disease_status = c(
        "not_applicable",
        "not_applicable",
        "not_applicable",
        "not_applicable",
        "not_established_descriptive_exact_key_overlap_only"
    ),
    overall_status = c(
        "partially_supported_for_disease_internal_discovery",
        m3_status,
        "not_met",
        "not_met",
        "not_established"
    ),
    key_metrics = c(
        paste0(
            "RPL: 950 primary / 80 strict-core genes, 2 modules, ",
            "42 programs; GDM: 0 genes, 0 modules, 38 programs."
        ),
        paste0(
            "RPL: 9/950 conservative candidate-level meta support; ",
            strict_core_same_direction,
            "/",
            strict_core_evaluable,
            " strict-core directional concordance (",
            sprintf("%.1f", strict_core_fraction * 100),
            "%). GDM: ",
            gdm_external_cohorts,
            " external cohort."
        ),
        paste0(
            "RPL single-cell: 21 exploratory models, 0 stable; ",
            "RPL methylation: 0 main DMPs. GDM single-cell: ",
            "10 exploratory models, 0 stable; GDM direct cis pairs: ",
            "1092, formal coupling: 0; external CpGs: ",
            "268/481 aggregate direction support."
        ),
        paste0(
            "MR: ",
            mr_clumps,
            " independent clumps versus minimum ",
            mr_minimum,
            "; primary IVW run = ",
            mr_primary_run,
            ". Colocalization: ",
            sum(coloc_evaluable),
            " evaluable candidates; maximum primary PP.H4 = ",
            sprintf("%.6f", max_primary_pp_h4),
            "; strong candidates = ",
            strong_coloc_count,
            "."
        ),
        paste0(
            nrow(week20_shared),
            " exact-key descriptive overlaps; ",
            program_pass_count,
            "/",
            nrow(week21_permutation),
            " passed permutation and FDR; final shared-axis candidates = 0."
        )
    ),
    manuscript_use = c(
        "main_results",
        "main_results_with_candidate_level_caveat",
        "main_and_supplement_with_explicit_null_or_exploratory_labels",
        "supplement_or_limitations",
        "main_results_as_parallel_not_shared_programs"
    ),
    allowed_claim = c(
        paste(
            "RPL and GDM contain disease-internal expression or exploratory",
            "program signals under the frozen public-data analyses."
        ),
        paste(
            "Nine RPL frozen features meet a conservative candidate-level",
            "meta rule, while disease-level M3 remains not met."
        ),
        paste(
            "Single-cell and methylation analyses were completed and are",
            "reported as exploratory, null or aggregate-level context."
        ),
        paste(
            "Restricted exploratory genetic analyses were attempted and did",
            "not establish robust colocalization or a primary MR estimate."
        ),
        paste(
            "Two exact-key program names overlap descriptively, but neither",
            "passes matched permutation and FDR."
        )
    ),
    prohibited_claim = c(
        "Established disease mechanism, validated biomarker or treatment target.",
        paste(
            "Stable disease-level replication; the 9 candidate-level features",
            "cannot upgrade M3."
        ),
        paste(
            "Reliable cell-type mechanism, stable expression-methylation",
            "coupling, mediation or epigenetic regulation."
        ),
        paste(
            "Shared causal variant, causal effect of GDM on RPL, validated",
            "drug target or absence of shared genetic basis."
        ),
        paste(
            "Shared regulatory program, shared molecular axis, shared causal",
            "mechanism or common therapeutic target."
        )
    ),
    stringsAsFactors = FALSE,
    check.names = FALSE
)
write_csv(
    main_evidence_table,
    "results/tables/main_evidence_table.csv"
)

matrix_row <- function(axis_id, layer) {
    week19_matrix[
        week19_matrix$axis_id == axis_id &
            week19_matrix$evidence_layer == layer,
        ,
        drop = FALSE
    ]
}
rpl_sc <- matrix_row("RPL_DISEASE_AXIS", "single_cell_localization")
rpl_epi <- matrix_row("RPL_DISEASE_AXIS", "external_methylation")
gdm_sc <- matrix_row("GDM_DISEASE_AXIS", "single_cell_localization")
gdm_eqtm <- matrix_row(
    "GDM_DISEASE_AXIS",
    "paired_expression_methylation"
)
gdm_epi <- matrix_row("GDM_DISEASE_AXIS", "external_methylation")

week25_evidence_matrix <- data.frame(
    evidence_id = sprintf("W25-EV-%02d", 1:14),
    evidence_grade = c(
        "E1", "E2", "E2", "E3", "E3",
        "E1", "E2", "E3", "E3", "E3",
        "S1", "S2", "E4", "E4"
    ),
    disease_scope = c(
        "RPL", "RPL", "RPL", "RPL", "RPL",
        "GDM", "GDM", "GDM", "GDM", "GDM",
        "RPL_plus_GDM", "RPL_plus_GDM", "GDM_to_RPL", "RPL_eQTL"
    ),
    evidence_layer = c(
        "discovery_expression",
        "candidate_gene_meta",
        "strict_core_direction",
        "single_cell_localization",
        "methylation_context",
        "discovery_expression",
        "independent_external_expression",
        "single_cell_localization",
        "paired_expression_methylation",
        "external_methylation",
        "descriptive_program_overlap",
        "matched_program_permutation",
        "exploratory_mr_data_audit",
        "restricted_colocalization"
    ),
    source_week = c(
        9L, 12L, 12L, 14L, 18L,
        9L, 11L, 15L, 16L, 17L,
        20L, 21L, 22L, 24L
    ),
    source_path = c(
        "results/tables/lock_v1/rpl_candidate_genes.csv",
        "results/tables/week12_candidate_replication_grades.csv",
        "results/tables/week12_replication_evidence.csv",
        "results/tables/week19_multimodal_evidence_matrix.csv",
        "results/tables/week19_multimodal_evidence_matrix.csv",
        "results/tables/lock_v1/gdm_candidate_genes.csv",
        "results/tables/week12_replication_evidence.csv",
        "results/tables/week19_multimodal_evidence_matrix.csv",
        "results/tables/week19_multimodal_evidence_matrix.csv",
        "results/tables/week19_multimodal_evidence_matrix.csv",
        "results/tables/week20_shared_program_table.csv",
        "results/tables/week21_program_permutation_results.csv",
        "results/tables/week22_feasibility_decision.csv",
        "results/tables/week24_coloc_primary.csv"
    ),
    source_dataset = c(
        "GSE165004",
        "GSE165004;GSE183555;GSE65099",
        "GSE183555;GSE65099",
        "GSE214607",
        "GSE198700;GSE43256;GSE113600",
        "GSE203346",
        "GSE70493",
        "GSE173193",
        "GSE203346;GSE203169",
        "GSE200659",
        "Locks v1 program inventories",
        "MSigDB 2023.2.Hs and locks v1",
        "GCST90841456;hum0197 audit",
        "GCST011887;QTD000346"
    ),
    n_units = c(
        "48 participants",
        "950 frozen candidates",
        "46 strict-core candidates evaluable",
        rpl_sc$n_units[[1L]],
        "10 participants;20 tissues plus external audits",
        "41 placenta donors",
        "1 external cohort",
        gdm_sc$n_units[[1L]],
        gdm_eqtm$n_units[[1L]],
        gdm_epi$n_units[[1L]],
        "80 frozen programs",
        "2 exact-key programs",
        "3 independent GDM clumps",
        "80 locked candidates"
    ),
    metric_name = c(
        "candidate_and_program_inventory",
        "conservative_gene_meta_support",
        "strict_core_same_direction",
        "exploratory_models_and_stable_models",
        "main_DMPs_and_external_rule",
        "gene_candidate_inventory",
        "independent_external_cohorts",
        "exploratory_models_stable_models_stable_pathways",
        "formal_expression_methylation_coupling",
        "aggregate_direction_and_stable_DMPs",
        "exact_key_shared_programs",
        "programs_passing_permutation_and_FDR",
        "independent_clumps_and_minimum",
        "evaluable_candidates_and_max_PP_H4"
    ),
    metric_value = c(
        "950 primary;80 strict core;2 modules;42 programs",
        paste0(
            stable_gene_features,
            "/950 stable-rule features; strict-core stable=",
            stable_strict_core
        ),
        paste0(
            strict_core_same_direction,
            "/",
            strict_core_evaluable,
            " (",
            sprintf("%.1f", strict_core_fraction * 100),
            "%)"
        ),
        rpl_sc$metric_value[[1L]],
        "0;0;0 main DMPs; external rule not evaluable",
        "0 genes;0 modules;38 exploratory programs",
        as.character(gdm_external_cohorts),
        gdm_sc$metric_value[[1L]],
        gdm_eqtm$metric_value[[1L]],
        gdm_epi$metric_value[[1L]],
        as.character(nrow(week20_shared)),
        as.character(program_pass_count),
        paste0(mr_clumps, ";", mr_minimum),
        paste0(
            sum(coloc_evaluable),
            ";",
            sprintf("%.6f", max_primary_pp_h4)
        )
    ),
    status = c(
        "supported_as_discovery",
        "candidate_level_partial_support_M3_not_met",
        m3_status,
        "not_met",
        "not_met",
        "gene_level_not_supported",
        m3_status,
        "not_met",
        "not_met",
        "aggregate_only_not_sufficient",
        "descriptive_overlap_only",
        m5_status,
        "descriptive_only_insufficient_instruments",
        m6_status
    ),
    independent_of_discovery = c(
        FALSE, TRUE, TRUE, TRUE, TRUE,
        FALSE, TRUE, TRUE, TRUE, TRUE,
        TRUE, TRUE, TRUE, TRUE
    ),
    main_or_supplement = c(
        "main", "main", "main", "main", "supplement",
        "main", "main", "main", "main", "main",
        "main", "main", "supplement", "main_or_supplement"
    ),
    allowed_claim = c(
        "RPL disease-internal expression discovery.",
        "Nine RPL frozen features meet a conservative candidate-level meta rule.",
        "Most strict-core features did not retain external direction.",
        "RPL single-cell localization remains exploratory.",
        "RPL methylation does not provide a reliable mechanistic layer.",
        "GDM has no frozen gene-level expression candidate.",
        "GDM has only one independent external expression cohort.",
        "GDM single-cell localization remains exploratory.",
        "GDM same-donor data do not establish formal coupling.",
        "GDM shows aggregate CpG direction only.",
        "Two exact-key program names overlap descriptively.",
        "Neither exact-key overlap passes matched permutation and FDR.",
        "MR was blocked by input and instrument conditions.",
        "Restricted colocalization shows no robust PP.H4 support."
    ),
    prohibited_claim = c(
        "Stable RPL replication or mechanism.",
        "Disease-level M3 passed or 950 candidates validated.",
        "RPL strict core is consistently replicated.",
        "Stable RPL cell-type mechanism.",
        "Stable RPL methylation coupling or mediation.",
        "GDM gene signature or module discovery.",
        "GDM external replication with two independent cohorts.",
        "Stable GDM cell-type mechanism.",
        "Stable GDM expression-methylation coupling.",
        "Stable external GDM DMP replication.",
        "Shared regulatory program.",
        "Shared molecular axis or causal mechanism.",
        "GDM causes RPL or MR was completed.",
        "Shared causal variant or absence of shared genetic basis."
    ),
    figure_panel = c(
        "Fig2A", "Fig3B", "Fig3A", "Fig5A", "FigS2D",
        "Fig4A", "Fig4C", "Fig5B", "Fig5C", "Fig5D",
        "Fig6A", "Fig6B", "FigS1", "FigS2A-D"
    ),
    stringsAsFactors = FALSE,
    check.names = FALSE
)
write_csv(
    week25_evidence_matrix,
    "results/tables/week25_evidence_matrix.csv"
)

grade_match <- match(
    strict_core$candidate_order,
    week12_grades$candidate_order
)
availability_match <- match(
    strict_core$candidate_order,
    week23_availability$candidate_order
)
coloc_match <- match(
    strict_core$candidate_order,
    week24_primary$candidate_order
)

grade_rows <- week12_grades[grade_match, , drop = FALSE]
availability_rows <- week23_availability[
    availability_match,
    ,
    drop = FALSE
]
coloc_rows <- week24_primary[coloc_match, , drop = FALSE]

stable_feature_rule <- as_logical_safe(grade_rows$stable_replication)
candidate_evidence_label <- grade_rows$evidence_label
coloc_pp_h4_candidate <- suppressWarnings(
    as.numeric(coloc_rows$PP.H4)
)
overall_candidate_status <- ifelse(
    stable_feature_rule,
    "candidate_level_meta_support_disease_level_M3_not_met",
    ifelse(
        candidate_evidence_label == "directional_replication_only",
        "directional_only_candidate_evidence",
        ifelse(
            candidate_evidence_label == "no_directional_replication",
            "no_external_directional_support",
            "external_direction_not_evaluable"
        )
    )
)
allowed_candidate_claim <- ifelse(
    stable_feature_rule,
    paste(
        "Conservative candidate-level meta support; disease-level M3",
        "remains not met."
    ),
    ifelse(
        candidate_evidence_label == "directional_replication_only",
        paste(
            "Directional support only; not stable replication and not an",
            "M3 pass."
        ),
        ifelse(
            candidate_evidence_label == "no_directional_replication",
            "Discovery-stage candidate without external directional support.",
            "Discovery-stage candidate; external direction not evaluable."
        )
    )
)

candidate_master <- data.frame(
    candidate_order = as.integer(strict_core$candidate_order),
    gene_symbol = strict_core$gene_symbol,
    candidate_tier = strict_core$candidate_tier,
    discovery_direction = strict_core$direction,
    discovery_log2FC = as.numeric(strict_core$log2FC),
    discovery_FDR = as.numeric(strict_core$FDR),
    external_studies_tested = as.integer(
        grade_rows$external_studies_tested
    ),
    external_same_direction = as.integer(
        grade_rows$external_same_direction
    ),
    meta_effect = as.numeric(grade_rows$meta_effect),
    meta_fdr = as.numeric(grade_rows$meta_fdr),
    stable_feature_rule = stable_feature_rule,
    candidate_evidence_label = candidate_evidence_label,
    rpl_m3_component_status = m3_status,
    grch38_mapping_status = availability_rows$eqtl_status,
    coloc_status = coloc_rows$coloc_status,
    PP.H4 = coloc_pp_h4_candidate,
    coloc_evidence_label = coloc_rows$evidence_label,
    overall_candidate_status = overall_candidate_status,
    allowed_claim = allowed_candidate_claim,
    prohibited_claim = paste(
        "Validated RPL biomarker, shared causal gene or drug target."
    ),
    stringsAsFactors = FALSE,
    check.names = FALSE
)
candidate_master <- candidate_master[
    order(candidate_master$candidate_order),
    ,
    drop = FALSE
]
write_csv(
    candidate_master,
    "results/tables/week25_candidate_master.csv"
)

claim_boundary_matrix <- data.frame(
    claim_id = sprintf("W25-CL-%02d", 1:12),
    claim = c(
        "A cross-tissue public-data multi-omics integration was completed.",
        "RPL has disease-internal transcriptomic candidates.",
        "RPL strict-core candidates were stably replicated across two cohorts.",
        "Nine RPL frozen features meet a conservative candidate-level meta rule.",
        "GDM has a stable gene-level expression signature.",
        "GDM shows exploratory programs and aggregate external CpG direction.",
        "Reliable cell or epigenetic mechanisms were established for either disease.",
        "RPL and GDM share a regulatory program or molecular axis.",
        "RPL and GDM share a causal mechanism or causal variant.",
        "Restricted exploratory colocalization found no robust PP.H4 support.",
        "The absence of robust colocalization proves no shared genetic basis.",
        "A clinical biomarker or drug target has been validated."
    ),
    status = c(
        "allowed",
        "allowed",
        "prohibited",
        "conditional",
        "prohibited",
        "conditional",
        "prohibited",
        "prohibited",
        "prohibited",
        "allowed",
        "prohibited",
        "prohibited"
    ),
    evidence_ids = c(
        "W25-EV-01;W25-EV-06",
        "W25-EV-01",
        "W25-EV-02;W25-EV-03",
        "W25-EV-02",
        "W25-EV-06;W25-EV-07",
        "W25-EV-06;W25-EV-07;W25-EV-10",
        "W25-EV-04;W25-EV-05;W25-EV-08;W25-EV-09",
        "W25-EV-11;W25-EV-12",
        "W25-EV-12;W25-EV-13;W25-EV-14",
        "W25-EV-14",
        "W25-EV-14",
        "W25-EV-01;W25-EV-14"
    ),
    required_language = c(
        "Completed evidence-graded descriptive integration.",
        "Disease-internal discovery evidence.",
        "Do not use; M3 remains not met.",
        paste(
            "Candidate-level conservative meta support, with disease-level",
            "M3 explicitly not met."
        ),
        "Do not use; GDM gene candidates and modules are empty.",
        paste(
            "Exploratory program and aggregate-direction support only;",
            "not stable coupling."
        ),
        "Report exploratory/null context and M4 not met.",
        paste(
            "Two exact-key descriptive overlaps only; no shared regulatory",
            "program."
        ),
        "State causal claim not established.",
        "Restricted exploratory analysis under ancestry and tissue mismatch.",
        "Null/restricted study cannot prove absence of shared genetics.",
        "No validated biomarker or drug target."
    ),
    location = c(
        "Title;Abstract;Results;Discussion",
        "Abstract;Results;Discussion",
        "Limitations;response-to-review boundary",
        "Results;Discussion",
        "Limitations;response-to-review boundary",
        "Abstract;Results;Discussion",
        "Limitations;Discussion",
        "Results;Discussion;Limitations",
        "Discussion;Limitations",
        "Results;Supplement",
        "Discussion;Limitations",
        "Discussion;Limitations"
    ),
    severity_if_violated = c(
        "moderate", "low", "critical", "moderate", "critical",
        "high", "critical", "critical", "critical", "moderate",
        "critical", "critical"
    ),
    stringsAsFactors = FALSE,
    check.names = FALSE
)
write_csv(
    claim_boundary_matrix,
    "results/tables/week25_claim_boundary_matrix.csv"
)

figure_panel_plan <- data.frame(
    panel_id = c(
        "Fig1A", "Fig1B", "Fig1C",
        "Fig2A", "Fig2B", "Fig2C",
        "Fig3A", "Fig3B", "Fig3C",
        "Fig4A", "Fig4B", "Fig4C",
        "Fig5A", "Fig5B", "Fig5C", "Fig5D",
        "Fig6A", "Fig6B", "Fig6C", "Fig6D",
        "FigS1A", "FigS1B",
        "FigS2A", "FigS2B", "FigS2C", "FigS2D"
    ),
    figure = c(
        rep("Figure 1", 3), rep("Figure 2", 3),
        rep("Figure 3", 3), rep("Figure 4", 3),
        rep("Figure 5", 4), rep("Figure 6", 4),
        rep("Figure S1", 2), rep("Figure S2", 4)
    ),
    panel_title = c(
        "Study design and prespecified evidence gates",
        "Data roles, tissues and independent units",
        "Four-level evidence and shared-axis framework",
        "RPL differential-expression landscape",
        "RPL modules and exploratory programs",
        "RPL strict-core candidate evidence map",
        "RPL strict-core external direction concordance",
        "Candidate-level meta forest for supported features",
        "Leave-one-cohort-out stability",
        "GDM placental expression at gene level",
        "GDM exploratory program landscape",
        "GDM single external cohort program direction",
        "RPL exploratory single-cell localization",
        "GDM exploratory single-cell localization",
        "GDM same-donor direct cis eQTM",
        "GDM external methylation aggregate audit",
        "Exact-key program overlap",
        "Matched permutation null and FDR",
        "Evidence dashboard with M3-M6 decisions",
        "Claim ceiling for disease-internal, cross-disease and causal language",
        "MR input, instrument and outcome integrity audit",
        "MR stop-rule summary",
        "Primary restricted colocalization PP.H4",
        "Prior sensitivity",
        "Window sensitivity",
        "MHC sensitivity and evaluability"
    ),
    display_type = c(
        "schematic", "schematic", "matrix",
        "volcano", "module_and_pathway_plot", "heatmap_or_dot_matrix",
        "stacked_bar_and_forest", "forest", "heatmap",
        "FDR_rank_and_effect_plot", "program_effect_map", "direction_bar_plot",
        "celltype_dotplot", "celltype_dotplot", "eQTM_scatter_or_effect_plot",
        "aggregate_bar_and_DMP_plot", "venn_or_overlap_matrix",
        "null_histogram", "decision_dashboard", "claim_matrix",
        "integrity_dashboard", "stop_rule_flow",
        "PP_H4_bar_or_dotplot", "PP_H4_comparison",
        "PP_H4_comparison", "PP_H4_comparison"
    ),
    primary_data_source = c(
        "docs/schedule_baseline_30_32w.md;docs/data_roles_and_scope.md",
        "data/metadata/independence_map.csv;data/metadata/sample_unit_audit.csv",
        "results/tables/main_evidence_table.csv",
        "results/tables/rpl_de_results.csv",
        "results/tables/rpl_wgcna_modules.csv;rpl_pathways.csv",
        "results/tables/week25_candidate_master.csv",
        "results/tables/week12_replication_evidence.csv",
        "results/tables/week12_candidate_replication_grades.csv",
        "results/tables/week12_rpl_candidate_gene_loo.csv",
        "results/tables/gdm_de_results.csv",
        "results/tables/gdm_pathways.csv;week12_program_evidence.csv",
        "results/tables/week12_program_evidence.csv",
        "results/tables/week14_rpl_celltype_localization.csv",
        "results/tables/week15_gdm_celltype_localization.csv",
        "results/tables/week16_eqtm_gene_summary.csv",
        "results/tables/week17_epigenetic_evidence_summary.csv",
        "results/tables/week20_shared_program_table.csv",
        "results/tables/week21_program_permutation_results.csv",
        "results/tables/main_evidence_table.csv",
        "results/tables/week25_claim_boundary_matrix.csv",
        "results/tables/week22_feasibility_decision.csv",
        "results/tables/week22_gwas_file_integrity.csv;week22_instruments_clumped.csv",
        "results/tables/week24_coloc_primary.csv",
        "results/tables/week24_coloc_prior_sensitivity.csv",
        "results/tables/week24_coloc_window_sensitivity.csv",
        "results/tables/week24_coloc_mhc_sensitivity.csv"
    ),
    unit_of_inference = c(
        "Study design", "Dataset and participant", "Evidence level",
        "Participant pseudobulk", "Gene and module", "Frozen candidate",
        "Independent cohort", "Frozen candidate", "Cohort",
        "Placenta donor", "Program", "Independent cohort",
        "Donor", "Donor", "Donor", "Participant or CpG set",
        "Frozen program", "Matched random program", "Evidence level",
        "Claim", "Data resource", "Instrument",
        "Candidate region", "Candidate region", "Candidate region",
        "Candidate region"
    ),
    statistical_annotation = c(
        "No inference", "Sample-unit audit", "Status legend",
        "FDR and effect size", "Module-trait FDR and GSEA FDR",
        "Evidence-label counts", "9/46 same direction; M3 not met",
        "Meta effect, 95% CI and FDR", "Direction and CI stability",
        "FDR rank and zero gene candidates", "Nominal exploratory status",
        "One cohort; 33/38 and 32/38 same-direction",
        "Exploratory model count and stable=0",
        "Exploratory model count and stable=0",
        "Direct cis pairs=1092; formal coupling=0",
        "268/481 aggregate; stable DMP=0",
        "Exact-key count=2", "10,000 permutations; FDR=0.630",
        "M3-M6 not met", "Allowed/conditional/prohibited",
        "3 clumps versus minimum 5", "Primary IVW not run",
        "Maximum PP.H4=0.047776", "Maximum PP.H4=0.334104",
        "Maximum PP.H4=0.047774", "MHC maximum PP.H4=0.050568"
    ),
    status_for_week26 = "design_frozen_pending_generation",
    main_or_supplement = c(
        rep("main", 19), rep("supplement", 7)
    ),
    claim_role = c(
        "frame", "frame", "frame",
        "discovery", "discovery", "candidate_audit",
        "replication", "replication", "robustness",
        "discovery_null", "exploratory_program", "single_cohort_limit",
        "mechanistic_context_null", "mechanistic_context_null",
        "mechanistic_context_null", "aggregate_only",
        "cross_disease_descriptive", "cross_disease_not_met",
        "overall_evidence", "claim_boundary",
        "genetic_limit", "genetic_limit", "genetic_limit",
        "sensitivity", "sensitivity", "sensitivity"
    ),
    stringsAsFactors = FALSE,
    check.names = FALSE
)
write_csv(
    figure_panel_plan,
    "results/tables/week25_figure_panel_plan.csv"
)

publication_readiness <- data.frame(
    readiness_id = sprintf("W25-READ-%02d", 1:10),
    criterion = c(
        "Public-data provenance and accession audit",
        "Prespecified SAP and frozen candidate control",
        "Disease-internal discovery evidence",
        "Independent external replication",
        "Reliable cell or epigenetic mechanism",
        "MR or colocalization support",
        "Cross-disease shared-axis evidence",
        "Wet-lab validation",
        "High-impact mechanistic submission",
        "Evidence-graded observational/resource manuscript"
    ),
    status = c(
        "pass",
        "pass",
        "partial",
        "not_met",
        "not_met",
        "not_met",
        "not_established",
        "absent",
        "not_ready",
        "draft_ready_after_week26_30_package"
    ),
    evidence = c(
        "Inputs trace to Week 9-24 signed manifests.",
        "LOCK-20261115-01 and four-level grading are fixed.",
        "RPL has 950/80 candidates; GDM has 0 genes and 38 programs.",
        "M3 not met; RPL strict core 9/46 same direction and GDM has one cohort.",
        "M4 not met; stable cell models and formal couplings are zero.",
        "M6 not met; primary IVW not run and no robust PP.H4.",
        "M5 not met; 0 shared-axis candidates after 10,000 permutations.",
        "No wet experiment was performed.",
        "Mechanistic claims are not supported by the current evidence.",
        "Transparent descriptive integration and reproducible evidence grading are available."
    ),
    consequence = c(
        "Can be described as public-data research.",
        "Supports auditable analysis and limits result-driven selection.",
        "Frame as disease-internal discovery.",
        "Do not claim stable replication.",
        "Do not claim cell, epigenetic, mediation or regulatory mechanism.",
        "Move genetic audit to supplement or limitations.",
        "Use parallel tissue programs, not shared regulatory programs.",
        "State absence of wet-lab validation in limitations.",
        "Do not target a high-impact mechanistic journal framing.",
        "Target a conservative 3-5 IF evidence-graded observational paper after full drafting and rereun."
    ),
    stringsAsFactors = FALSE,
    check.names = FALSE
)
write_csv(
    publication_readiness,
    "results/tables/week25_publication_readiness.csv"
)

signature_record_exists <- file.exists("docs/week25_signature_record.md")
current_status <- if (signature_record_exists) {
    "completed_formally_accepted"
} else {
    "completed_pending_human_review"
}
current_signature_status <- if (signature_record_exists) {
    "SIGNED_AND_ACCEPTED"
} else {
    "not_created_pending_human_confirmation"
}
current_week26_gate <- if (signature_record_exists) {
    "unlocked_after_week25_acceptance"
} else {
    "hold_until_week25_human_confirmation"
}

settings <- list(
    week = 25L,
    analysis_date = "2026-11-21",
    status = current_status,
    evidence_framework = c(
        "E1 disease-internal discovery",
        "E2 independent directional replication",
        "E3 reliable mechanistic context",
        "E4 exploratory genetic support",
        "S cross-disease shared axis"
    ),
    m3_status = m3_status,
    m4_status_rpl = m4_status_rpl,
    m4_status_gdm = m4_status_gdm,
    m5_status = m5_status,
    m6_status = m6_status,
    causal_claim = causal_claim,
    shared_axis_status = "not_established",
    paper_program_language = "parallel_tissue_programs",
    rpl_frozen_primary_candidates = nrow(lock_candidates),
    rpl_strict_core_candidates = nrow(strict_core),
    rpl_candidate_level_stable_features = stable_gene_features,
    gdm_frozen_gene_candidates = lock_gdm_candidates,
    exact_key_program_overlaps = nrow(week20_shared),
    programs_passing_permutation_and_fdr = program_pass_count,
    mr_independent_clumps = mr_clumps,
    mr_minimum_instruments = mr_minimum,
    mr_primary_ivw_run = mr_primary_run,
    coloc_evaluable_candidates = sum(coloc_evaluable),
    coloc_max_primary_pp_h4 = max_primary_pp_h4,
    coloc_max_prior_sensitivity_pp_h4 = max_prior_pp_h4,
    coloc_max_window_sensitivity_pp_h4 = max_window_pp_h4,
    coloc_max_mhc_sensitivity_pp_h4 = max_mhc_pp_h4,
    strong_primary_colocalizations = strong_coloc_count,
    publication_ceiling =
        "evidence_graded_descriptive_cross_tissue_study_not_mechanistic_discovery",
    signature_status = current_signature_status,
    week26_gate = current_week26_gate
)
dir.create(
    "results/logs/week25",
    recursive = TRUE,
    showWarnings = FALSE
)
jsonlite::write_json(
    settings,
    "results/logs/week25/week25_evidence_settings.json",
    pretty = TRUE,
    auto_unbox = TRUE,
    null = "null"
)

draw_box <- function(
    xleft,
    ybottom,
    xright,
    ytop,
    title,
    body,
    fill,
    title_cex = 1.05,
    body_cex = 0.82
) {
    wrapped_title <- paste(
        strwrap(title, width = 25),
        collapse = "\n"
    )
    wrapped_body <- paste(
        strwrap(body, width = 29),
        collapse = "\n"
    )
    graphics::rect(
        xleft,
        ybottom,
        xright,
        ytop,
        col = fill,
        border = "#263238",
        lwd = 1.2
    )
    graphics::text(
        xleft + 1.2,
        ytop - 2.1,
        wrapped_title,
        adj = c(0, 1),
        font = 2,
        cex = title_cex * 0.90,
        col = "#17252A"
    )
    title_lines <- length(strsplit(wrapped_title, "\n", fixed = TRUE)[[1L]])
    graphics::text(
        xleft + 1.2,
        ytop - 4.2 - title_lines * 2.2,
        wrapped_body,
        adj = c(0, 1),
        cex = body_cex * 0.88,
        col = "#263238"
    )
}

figure_path <- "figures/week25_main_figure_map.png"
grDevices::png(
    figure_path,
    width = 1800,
    height = 1100,
    res = 145
)
graphics::par(mar = c(0, 0, 0, 0))
graphics::plot.new()
graphics::plot.window(xlim = c(0, 100), ylim = c(0, 100))

graphics::text(
    2,
    97,
    "Week 25 evidence grading and main-figure architecture",
    adj = c(0, 1),
    font = 2,
    cex = 1.55,
    col = "#17252A"
)
graphics::text(
    2,
    92.8,
    paste(
        "Descriptive cross-tissue package; M3-M6 not met;",
        "shared axis not established"
    ),
    adj = c(0, 1),
    cex = 0.95,
    col = "#455A64"
)

figure_titles <- c(
    "Fig. 1 | Study and evidence design",
    "Fig. 2 | RPL disease-internal discovery",
    "Fig. 3 | RPL external direction",
    "Fig. 4 | GDM discovery and one-cohort audit",
    "Fig. 5 | Exploratory cell and methylation context",
    "Fig. 6 | Parallel programs and evidence dashboard"
)
figure_bodies <- c(
    "Data roles | independent units | four-level gates",
    "DE | modules | 80 strict-core candidates",
    "9/46 same direction | meta forest | LOO",
    "0 gene candidates | 38 programs | one cohort",
    "Single cell | same-donor eQTM | aggregate CpG",
    "2 exact-key overlaps | 0 pass FDR | claim ceiling"
)
figure_fills <- c(
    "#DDEBF7",
    "#D9EAD3",
    "#FCE5CD",
    "#FFF2CC",
    "#EADCF8",
    "#D9E7F5"
)
xlefts <- c(2, 20.5, 39, 2, 20.5, 39)
ybottoms <- c(61, 61, 61, 33, 33, 33)
for (index in seq_along(figure_titles)) {
    draw_box(
        xlefts[[index]],
        ybottoms[[index]],
        xlefts[[index]] + 17,
        ybottoms[[index]] + 23,
        figure_titles[[index]],
        figure_bodies[[index]],
        figure_fills[[index]]
    )
}

graphics::rect(
    59,
    31,
    98,
    87,
    col = "#FAFAFA",
    border = "#455A64",
    lwd = 1.4
)
graphics::text(
    60.5,
    84.5,
    "Evidence ladder",
    adj = c(0, 1),
    font = 2,
    cex = 1.25,
    col = "#17252A"
)
ladder_titles <- c(
    "E1 Disease-internal discovery",
    "E2 Independent replication",
    "E3 Reliable mechanism context",
    "E4 Exploratory genetic support",
    "S Shared cross-disease axis"
)
ladder_bodies <- c(
    "Partial: RPL discovery; GDM programs only",
    "Not met: RPL 9/46; GDM one cohort",
    "Not met: no stable cell or coupling layer",
    "Not met: MR blocked; no robust PP.H4",
    "Not established: 2 descriptive overlaps"
)
ladder_fills <- c(
    "#D9EAD3",
    "#FCE5CD",
    "#FCE5CD",
    "#FCE5CD",
    "#EFEFEF"
)
ladder_y <- c(74, 64, 54, 44, 34)
for (index in seq_along(ladder_titles)) {
    graphics::rect(
        61,
        ladder_y[[index]],
        96,
        ladder_y[[index]] + 7.5,
        col = ladder_fills[[index]],
        border = "#546E7A",
        lwd = 1
    )
    graphics::text(
        62.2,
        ladder_y[[index]] + 5.2,
        ladder_titles[[index]],
        adj = c(0, 1),
        font = 2,
        cex = 0.92,
        col = "#17252A"
    )
    graphics::text(
        62.2,
        ladder_y[[index]] + 2.1,
        ladder_bodies[[index]],
        adj = c(0, 1),
        cex = 0.78,
        col = "#37474F"
    )
}

graphics::rect(
    2,
    9,
    56,
    24,
    col = "#F5F5F5",
    border = "#607D8B",
    lwd = 1.2
)
graphics::text(
    3.5,
    21,
    "Frozen conclusion ceiling",
    adj = c(0, 1),
    font = 2,
    cex = 1.08,
    col = "#17252A"
)
graphics::text(
    3.5,
    17.2,
    paste(
        strwrap(
            paste(
                "Allowed: completed evidence-graded public-data integration;",
                "parallel tissue programs; exploratory/null context."
            ),
            width = 72
        ),
        collapse = "\n"
    ),
    adj = c(0, 1),
    cex = 0.76,
    col = "#37474F"
)
graphics::text(
    3.5,
    12.5,
    paste(
        strwrap(
            paste(
                "Not allowed: shared regulatory program, shared causal",
                "mechanism, validated cell mechanism, biomarker or drug",
                "target."
            ),
            width = 72
        ),
        collapse = "\n"
    ),
    adj = c(0, 1),
    cex = 0.76,
    col = "#B71C1C"
)

graphics::rect(
    59,
    9,
    98,
    24,
    col = "#E8EEF4",
    border = "#607D8B",
    lwd = 1.2
)
graphics::text(
    60.5,
    21,
    "Week 26 starting point",
    adj = c(0, 1),
    font = 2,
    cex = 1.08,
    col = "#17252A"
)
graphics::text(
    60.5,
    17.2,
    "Generate Fig. 1-3 from frozen panel plan.",
    adj = c(0, 1),
    cex = 0.88,
    col = "#37474F"
)
graphics::text(
    60.5,
    13.2,
    "Do not reopen candidates, thresholds or negative-result labels.",
    adj = c(0, 1),
    cex = 0.82,
    col = "#37474F"
)

grDevices::dev.off()

validation_specs <- list(
    list("rpl_locked_candidates", 950L, nrow(lock_candidates)),
    list("rpl_strict_core", 80L, nrow(strict_core)),
    list("rpl_stable_candidate_features", 9L, stable_gene_features),
    list("rpl_stable_strict_core", 1L, stable_strict_core),
    list(
        "rpl_strict_core_evaluable",
        strict_core_evaluable,
        strict_core_evaluable
    ),
    list(
        "rpl_strict_core_same_direction",
        strict_core_same_direction,
        strict_core_same_direction
    ),
    list(
        "strict_core_fraction_below_M3_threshold",
        TRUE,
        strict_core_fraction < 0.70
    ),
    list(
        "gdm_frozen_gene_candidates",
        0L,
        lock_gdm_candidates
    ),
    list(
        "gdm_external_cohorts",
        1L,
        gdm_external_cohorts
    ),
    list("m3_status", "not_met", m3_status),
    list(
        "m4_rpl_status",
        "not_met",
        m4_status_rpl
    ),
    list(
        "m4_gdm_status",
        "not_met",
        m4_status_gdm
    ),
    list(
        "exact_key_program_overlaps",
        2L,
        nrow(week20_shared)
    ),
    list(
        "programs_passing_permutation_and_fdr",
        0L,
        program_pass_count
    ),
    list("m5_status", m5_status, m5_status),
    list("mr_independent_clumps", 3L, mr_clumps),
    list("mr_primary_ivw_run", FALSE, mr_primary_run),
    list(
        "coloc_evaluable_candidates",
        45L,
        sum(coloc_evaluable)
    ),
    list(
        "coloc_primary_pp_h4_below_0_5",
        TRUE,
        max_primary_pp_h4 < 0.5
    ),
    list(
        "strong_primary_colocalizations",
        0L,
        strong_coloc_count
    ),
    list("m6_status", m6_status, m6_status),
    list("causal_claim", "not_established", causal_claim),
    list(
        "candidate_master_rows",
        80L,
        nrow(candidate_master)
    ),
    list(
        "main_evidence_levels",
        5L,
        nrow(main_evidence_table)
    ),
    list(
        "detailed_evidence_rows",
        14L,
        nrow(week25_evidence_matrix)
    ),
    list(
        "claim_boundary_rows",
        12L,
        nrow(claim_boundary_matrix)
    ),
    list(
        "main_figures_planned",
        6L,
        length(unique(figure_panel_plan$figure[
            grepl("^Figure [1-6]$", figure_panel_plan$figure)
        ]))
    ),
    list(
        "figure_panels_planned",
        26L,
        nrow(figure_panel_plan)
    ),
    list(
        "prohibited_shared_axis_claim",
        TRUE,
        any(
            claim_boundary_matrix$claim ==
                "RPL and GDM share a regulatory program or molecular axis." &
                claim_boundary_matrix$status == "prohibited"
        )
    ),
    list(
        "publication_ceiling_not_high_impact_mechanism",
        TRUE,
        publication_readiness$status[
            publication_readiness$criterion ==
                "High-impact mechanistic submission"
        ] == "not_ready"
    ),
    list(
        "status_current_lifecycle",
        current_status,
        settings$status
    ),
    list(
        "e1_partial_support_status",
        "partially_supported_for_disease_internal_discovery",
        main_evidence_table$overall_status[
            main_evidence_table$evidence_level ==
                "E1_DISEASE_INTERNAL_DISCOVERY"
        ]
    )
)

validation_rows <- data.frame(
    check_id = sprintf("W25-CHK-%02d", seq_along(validation_specs)),
    check = vapply(validation_specs, `[[`, character(1), 1L),
    expected = vapply(
        validation_specs,
        function(item) as.character(item[[2L]]),
        character(1)
    ),
    observed = vapply(
        validation_specs,
        function(item) as.character(item[[3L]]),
        character(1)
    ),
    stringsAsFactors = FALSE,
    check.names = FALSE
)
validation_rows$status <- ifelse(
    validation_rows$expected == validation_rows$observed,
    "pass",
    "fail"
)
write_csv(
    validation_rows,
    "results/tables/week25_validation.csv"
)

run_manifest_paths <- c(
    "analysis/08_paper/82_week25_evidence_grading.R",
    input_paths,
    manifest_paths,
    "results/tables/week25_input_integrity.csv",
    "results/tables/main_evidence_table.csv",
    "results/tables/week25_evidence_matrix.csv",
    "results/tables/week25_candidate_master.csv",
    "results/tables/week25_claim_boundary_matrix.csv",
    "results/tables/week25_figure_panel_plan.csv",
    "results/tables/week25_publication_readiness.csv",
    "results/tables/week25_validation.csv",
    "results/logs/week25/week25_evidence_settings.json",
    figure_path
)
run_manifest_paths <- unique(run_manifest_paths)
missing_outputs <- run_manifest_paths[
    !file.exists(run_manifest_paths)
]
if (length(missing_outputs) > 0L) {
    stop(
        "Week 25 outputs are missing: ",
        paste(missing_outputs, collapse = ", ")
    )
}
run_manifest <- data.frame(
    path = path_key(run_manifest_paths),
    bytes = as.numeric(file.info(run_manifest_paths)$size),
    sha256 = vapply(
        run_manifest_paths,
        sha256_file,
        character(1)
    ),
    stringsAsFactors = FALSE,
    check.names = FALSE
)
write_csv(
    run_manifest,
    "results/tables/week25_run_manifest.csv"
)

if (any(validation_rows$status != "pass")) {
    print(validation_rows[validation_rows$status != "pass", ])
    stop("Week 25 technical validation failed.")
}

cat("Week 25 evidence grading and paper-package design completed\n")
cat("M3: ", m3_status, "\n", sep = "")
cat("M4: not_met\n")
cat("M5: ", m5_status, "\n", sep = "")
cat("M6: ", m6_status, "\n", sep = "")
cat("status: ", current_status, "\n", sep = "")
cat("signature_status: ", current_signature_status, "\n", sep = "")
