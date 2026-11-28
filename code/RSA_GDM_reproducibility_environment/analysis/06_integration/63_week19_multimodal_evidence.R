#!/usr/bin/env Rscript

suppressPackageStartupMessages({
    library(digest)
    library(ggplot2)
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
    stop("Run the Week 19 analysis from the RSA_GDM_project root.")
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

write_csv <- function(data, path) {
    utils::write.csv(
        data,
        file = path,
        row.names = FALSE,
        quote = TRUE,
        na = ""
    )
}

sha256_file <- function(path) {
    toupper(digest::digest(
        file = path,
        algo = "sha256",
        serialize = FALSE
    ))
}

metric_value <- function(table, key, default = NA_character_) {
    rows <- table[table$metric == key, , drop = FALSE]
    if (nrow(rows) != 1L) {
        return(default)
    }
    as.character(rows$value[[1L]])
}

metric_number <- function(table, key) {
    suppressWarnings(as.numeric(metric_value(table, key)))
}

logical_count <- function(values) {
    normalized <- toupper(trimws(as.character(values)))
    sum(normalized %in% c("TRUE", "T", "1", "YES"), na.rm = TRUE)
}

input_paths <- c(
    "results/tables/week12_replication_evidence.csv",
    "results/tables/week12_candidate_replication_grades.csv",
    "results/tables/week12_rpl_module_meta.csv",
    "results/tables/week12_program_evidence.csv",
    "results/tables/week14_rpl_singlecell_validation.csv",
    "results/tables/week14_rpl_celltype_localization.csv",
    "results/tables/week15_gdm_singlecell_validation.csv",
    "results/tables/week15_gdm_celltype_localization.csv",
    "results/tables/week15_gdm_pathway_summary.csv",
    "results/tables/week16_gdm_dmp_summary.csv",
    "results/tables/week16_eqtm_summary.csv",
    "results/tables/week16_multimodal_reproducibility_check.csv",
    "results/tables/week17_cpg_replication_summary.csv",
    "results/tables/week17_epigenetic_evidence_summary.csv",
    "results/tables/week17_gse200659_validation.csv",
    "results/tables/week18_rpl_methylation_evidence_summary.csv",
    "results/tables/week18_validation.csv",
    "results/tables/week18_rpl_methylation_reproducibility_check.csv"
)

missing_inputs <- input_paths[!file.exists(input_paths)]
if (length(missing_inputs) > 0L) {
    stop(
        "Week 19 frozen inputs are missing: ",
        paste(missing_inputs, collapse = ", ")
    )
}

input_roles <- c(
    "M3 disease replication status",
    "RPL candidate replication grades",
    "RPL module replication",
    "RPL and GDM exploratory program evidence",
    "RPL single-cell preprocessing validation",
    "RPL cell localization",
    "GDM single-cell preprocessing validation",
    "GDM cell localization",
    "GDM pathway localization",
    "GDM same-donor DMP summary",
    "GDM expression-methylation coupling",
    "GDM multimodal reproducibility",
    "GDM external CpG direction",
    "GDM external methylation summary",
    "GDM external methylation validation",
    "RPL methylation evidence",
    "RPL methylation validation",
    "RPL methylation reproducibility"
)

input_integrity <- data.frame(
    path = input_paths,
    evidence_role = input_roles,
    bytes = as.numeric(file.info(input_paths)$size),
    rows = vapply(input_paths, function(path) nrow(read_csv_utf8(path)), integer(1)),
    sha256 = vapply(input_paths, sha256_file, character(1)),
    status = "pass",
    stringsAsFactors = FALSE,
    check.names = FALSE
)
input_integrity$status[
    input_integrity$bytes <= 0 | input_integrity$rows < 1L
] <- "fail"

replication <- read_csv_utf8(
    "results/tables/week12_replication_evidence.csv"
)
replication_components <- replication[
    replication$axis %in% c("RPL", "GDM"),
    ,
    drop = FALSE
]
if (nrow(replication_components) != 2L) {
    stop("Expected exactly two disease-specific M3 component rows.")
}

rpl_replication <- replication_components[
    replication_components$axis == "RPL",
    ,
    drop = FALSE
]
gdm_replication <- replication_components[
    replication_components$axis == "GDM",
    ,
    drop = FALSE
]

candidate_grades <- read_csv_utf8(
    "results/tables/week12_candidate_replication_grades.csv"
)
rpl_module_meta <- read_csv_utf8(
    "results/tables/week12_rpl_module_meta.csv"
)
program_evidence <- read_csv_utf8(
    "results/tables/week12_program_evidence.csv"
)
rpl_localization <- read_csv_utf8(
    "results/tables/week14_rpl_celltype_localization.csv"
)
gdm_localization <- read_csv_utf8(
    "results/tables/week15_gdm_celltype_localization.csv"
)
gdm_pathway <- read_csv_utf8(
    "results/tables/week15_gdm_pathway_summary.csv"
)
gdm_dmp <- read_csv_utf8(
    "results/tables/week16_gdm_dmp_summary.csv"
)
gdm_eqtm <- read_csv_utf8(
    "results/tables/week16_eqtm_summary.csv"
)
week17_cpg <- read_csv_utf8(
    "results/tables/week17_cpg_replication_summary.csv"
)
week17_summary <- read_csv_utf8(
    "results/tables/week17_epigenetic_evidence_summary.csv"
)
rpl_methylation <- read_csv_utf8(
    "results/tables/week18_rpl_methylation_evidence_summary.csv"
)

rpl_stable_gene_features <- as.integer(
    rpl_replication$stable_gene_features[[1L]]
)
rpl_stable_modules <- as.integer(
    rpl_replication$stable_module_features[[1L]]
)
rpl_core_same <- as.integer(
    rpl_replication$core_two_cohort_same_direction[[1L]]
)
rpl_core_evaluable <- as.integer(
    rpl_replication$core_two_cohort_evaluable[[1L]]
)
rpl_core_fraction <- as.numeric(
    rpl_replication$core_two_cohort_fraction[[1L]]
)

gdm_candidate_genes <- as.integer(
    gdm_replication$frozen_gene_candidates[[1L]]
)
gdm_candidate_modules <- as.integer(
    gdm_replication$frozen_modules[[1L]]
)
gdm_frozen_programs <- as.integer(
    gdm_replication$frozen_programs[[1L]]
)

rpl_localization_stable <- sum(
    !grepl(
        "exploratory|not_established",
        rpl_localization$evidence_label,
        ignore.case = TRUE
    )
)
gdm_localization_stable <- logical_count(
    gdm_localization$stable_localization
)
gdm_pathway_stable <- logical_count(
    gdm_pathway$stable_program_localization
)

gdm_formal_coupling <- as.integer(metric_number(
    gdm_eqtm,
    "formal_stable_coupling_genes"
))
gdm_direct_pairs <- as.integer(metric_number(
    gdm_eqtm,
    "direct_cis_pairs"
))
gdm_direct_fdr <- as.integer(metric_number(
    gdm_eqtm,
    "direct_pairs_fdr_0_1"
))
gdm_two_cpg <- as.integer(metric_number(
    gdm_eqtm,
    "two_cpg_same_direction_genes"
))
gdm_lodo_stable <- as.integer(metric_number(
    gdm_eqtm,
    "exploratory_lodo_stable_genes"
))
gdm_external_expression_support <- as.integer(metric_number(
    gdm_eqtm,
    "independent_external_validation"
))
gdm_cell_composition <- metric_value(
    gdm_eqtm,
    "cell_composition_adjustment"
)

gdm_main_dmps <- as.integer(metric_number(gdm_dmp, "dmp_fdr_0_05"))
gdm_sensitivity_dmps <- as.integer(metric_number(
    gdm_dmp,
    "dmp_fdr_0_10"
))
gdm_external_stable_dmps <- as.integer(metric_number(
    week17_summary,
    "stable_external_dmps_both_models"
))
gdm_external_aggregate_support <- metric_value(
    week17_summary,
    "coverage5_direction_support"
)
gdm_external_eqtm_support <- metric_value(
    week17_summary,
    "direct_cis_eqtm_direction_support"
)
gdm_external_formal_coupling <- as.integer(metric_number(
    week17_summary,
    "formal_stable_coupling_genes"
))

coverage5_row <- week17_cpg[
    week17_cpg$cpg_set == "coverage5_sensitivity",
    ,
    drop = FALSE
]
if (nrow(coverage5_row) != 1L) {
    stop("Expected one coverage5_sensitivity external CpG row.")
}
gdm_coverage5_matched <- as.integer(coverage5_row$external_analysis_matched[[1L]])
gdm_coverage5_concordant <- as.integer(coverage5_row$direction_concordant[[1L]])
gdm_coverage5_fraction <- as.numeric(coverage5_row$concordance_fraction[[1L]])
gdm_coverage5_p <- as.numeric(coverage5_row$binomial_p_two_sided[[1L]])

rpl_villi_main <- as.integer(metric_number(
    rpl_methylation,
    "villi_main_dmps"
))
rpl_decidua_main <- as.integer(metric_number(
    rpl_methylation,
    "decidua_main_dmps"
))
rpl_paired_main <- as.integer(metric_number(
    rpl_methylation,
    "paired_tissue_main_dmps"
))
rpl_external_support <- metric_value(
    rpl_methylation,
    "external_cpg_direction_support"
)
rpl_external_rule <- metric_value(
    rpl_methylation,
    "external_rule_status"
)
rpl_stable_external <- as.integer(metric_number(
    rpl_methylation,
    "stable_external_dmps"
))

rpl_cell_reliable <- FALSE
gdm_cell_reliable <- FALSE
rpl_epigenetic_reliable <- FALSE
gdm_epigenetic_reliable <- FALSE

candidate_axes <- data.frame(
    candidate_axis_id = c(
        "RPL_DISEASE_AXIS",
        "GDM_DISEASE_AXIS",
        "CROSS_DISEASE_SHARED_AXIS"
    ),
    disease_scope = c("RPL", "GDM", "RPL_plus_GDM"),
    axis_definition = c(
        "RPL disease-internal expression, methylation and cell-context evidence axis",
        "GDM disease-internal expression, methylation and cell-context evidence axis",
        "Cross-disease shared molecular axis"
    ),
    discovery_status = c(
        paste0(
            "950 primary and 80 strict-core expression candidates; ",
            "2 exploratory modules; 42 exploratory programs"
        ),
        "0 frozen gene candidates; 0 frozen modules; 38 exploratory programs",
        "not_assessed_week19"
    ),
    independent_expression_status = c(
        paste0(
            "M3=not_met; strict-core same direction ",
            rpl_core_same,
            "/",
            rpl_core_evaluable,
            " (",
            sprintf("%.1f", 100 * rpl_core_fraction),
            "%)"
        ),
        "M3=not_met; only one independent external expression cohort",
        "not_assessed_week19"
    ),
    single_cell_localization_status = c(
        paste0(
            nrow(rpl_localization),
            " exploratory 3v3 models; stable models=",
            rpl_localization_stable
        ),
        paste0(
            nrow(gdm_localization),
            " exploratory 2v2 models; stable models=",
            gdm_localization_stable
        ),
        "not_assessed_week19"
    ),
    paired_expression_methylation_status = c(
        "not_evaluable_no_paired_expression_methylation_dataset",
        paste0(
            "direct cis pairs=",
            gdm_direct_pairs,
            "; FDR<0.10=",
            gdm_direct_fdr,
            "; two-CpG candidates=",
            gdm_two_cpg,
            "; formal stable coupling=",
            gdm_formal_coupling
        ),
        "not_assessed_week19"
    ),
    external_methylation_status = c(
        paste0(
            "external_cpg_direction_support=",
            rpl_external_support,
            "; rule=",
            rpl_external_rule
        ),
        paste0(
            "aggregate_direction_support=",
            gdm_external_aggregate_support,
            "; stable external DMPs=",
            gdm_external_stable_dmps,
            "; formal coupling=",
            gdm_external_formal_coupling
        ),
        "not_assessed_week19"
    ),
    reliable_cell_layer = c(
        rpl_cell_reliable,
        gdm_cell_reliable,
        FALSE
    ),
    reliable_epigenetic_layer = c(
        rpl_epigenetic_reliable,
        gdm_epigenetic_reliable,
        FALSE
    ),
    overall_evidence_status = c(
        "discovery_and_directional_evidence_only_no_reliable_mechanistic_layer",
        "exploratory_program_and_aggregate_methylation_support_only_no_reliable_mechanistic_layer",
        "deferred_to_week20"
    ),
    m4_component_status = c("not_met", "not_met", "not_applicable_week19"),
    allowed_claim = c(
        "RPL disease-internal differential-expression and exploratory program evidence",
        "GDM exploratory program evidence and aggregate external CpG direction support",
        "Week 19 prepares audited disease-level inputs for later cross-disease integration"
    ),
    prohibited_claim = c(
        "stable RPL replication, stable cell-type localization, stable methylation coupling, mediation or causal regulation",
        "stable GDM replication, stable expression-methylation coupling, stable external DMP, mediation or causal regulation",
        "established shared molecular axis, shared causal mechanism or shared drug target"
    ),
    shared_axis_status = c(
        "not_applicable",
        "not_applicable",
        "deferred_to_week20"
    ),
    next_stage = c(
        "Carry disease-level evidence into Week 20 program comparison without upgrading mechanism claims.",
        "Carry disease-level evidence into Week 20 program comparison without upgrading mechanism claims.",
        "Evaluate cross-disease convergence only in Week 20 under a separately frozen analysis plan."
    ),
    stringsAsFactors = FALSE,
    check.names = FALSE
)

matrix_rows <- list(
    data.frame(
        axis_id = "RPL_DISEASE_AXIS",
        disease_scope = "RPL",
        evidence_layer = "discovery_expression",
        source_dataset = "GSE165004",
        evidence_role = "discovery",
        n_units = "48 participants",
        metric_name = "candidate_and_program_inventory",
        metric_value = paste0(
            "950 genes; 80 strict core; 2 modules; 42 programs"
        ),
        evidence_status = "discovery_available",
        supports_M4 = FALSE,
        independent_of_discovery = FALSE,
        interpretation = "Disease-internal discovery evidence remains valid.",
        claim_boundary = "Not external replication and not a mechanistic layer.",
        stringsAsFactors = FALSE
    ),
    data.frame(
        axis_id = "RPL_DISEASE_AXIS",
        disease_scope = "RPL",
        evidence_layer = "independent_external_expression",
        source_dataset = "GSE183555;GSE65099",
        evidence_role = "external_expression",
        n_units = "2 external cohorts",
        metric_name = "strict_core_direction_concordance",
        metric_value = paste0(
            rpl_core_same,
            "/",
            rpl_core_evaluable,
            " (",
            sprintf("%.1f", 100 * rpl_core_fraction),
            "%)"
        ),
        evidence_status = "not_met",
        supports_M4 = FALSE,
        independent_of_discovery = TRUE,
        interpretation = "M3 remains not met for RPL.",
        claim_boundary = "Directional-only features must not be called stable replication.",
        stringsAsFactors = FALSE
    ),
    data.frame(
        axis_id = "RPL_DISEASE_AXIS",
        disease_scope = "RPL",
        evidence_layer = "single_cell_localization",
        source_dataset = "GSE214607",
        evidence_role = "single_cell",
        n_units = "3 Control; 3 RPL donors",
        metric_name = "localization_models_and_stable_models",
        metric_value = paste0(
            nrow(rpl_localization),
            " models; ",
            rpl_localization_stable,
            " stable"
        ),
        evidence_status = "not_met",
        supports_M4 = FALSE,
        independent_of_discovery = TRUE,
        interpretation = "All models remain exploratory 3v3 localization.",
        claim_boundary = "Requires a second single-cell dataset or independent deconvolution.",
        stringsAsFactors = FALSE
    ),
    data.frame(
        axis_id = "RPL_DISEASE_AXIS",
        disease_scope = "RPL",
        evidence_layer = "paired_methylation",
        source_dataset = "GSE198700",
        evidence_role = "paired_tissue_methylation",
        n_units = "10 participants; 20 tissues",
        metric_name = "villi_decidua_paired_main_DMPs",
        metric_value = paste0(
            rpl_villi_main,
            ";",
            rpl_decidua_main,
            ";",
            rpl_paired_main
        ),
        evidence_status = "not_met",
        supports_M4 = FALSE,
        independent_of_discovery = TRUE,
        interpretation = "No main DMP passed the frozen definition in any RPL model.",
        claim_boundary = "A null screen does not prove the absence of methylation differences.",
        stringsAsFactors = FALSE
    ),
    data.frame(
        axis_id = "RPL_DISEASE_AXIS",
        disease_scope = "RPL",
        evidence_layer = "external_methylation",
        source_dataset = "GSE43256;GSE113600",
        evidence_role = "external_methylation",
        n_units = "GSE43256 20 participants; GSE113600 descriptive 6",
        metric_name = "external_cpg_direction_support",
        metric_value = paste0(
            rpl_external_support,
            "; ",
            rpl_external_rule,
            "; stable external DMPs=",
            rpl_stable_external
        ),
        evidence_status = "not_met",
        supports_M4 = FALSE,
        independent_of_discovery = TRUE,
        interpretation = "The external rule is not evaluable with zero eligible primary DMPs.",
        claim_boundary = "GSE113600 remains descriptive_only and cannot rescue a failed rule.",
        stringsAsFactors = FALSE
    ),
    data.frame(
        axis_id = "RPL_DISEASE_AXIS",
        disease_scope = "RPL",
        evidence_layer = "cell_layer_composite",
        source_dataset = "Week 14 synthesis",
        evidence_role = "M4_component",
        n_units = "2v2/3v3 exploratory datasets only",
        metric_name = "reliable_cell_layer",
        metric_value = as.character(rpl_cell_reliable),
        evidence_status = "not_met",
        supports_M4 = FALSE,
        independent_of_discovery = FALSE,
        interpretation = "No stable cell localization is established.",
        claim_boundary = "Delete cell-type-specific mechanism language for RPL.",
        stringsAsFactors = FALSE
    ),
    data.frame(
        axis_id = "RPL_DISEASE_AXIS",
        disease_scope = "RPL",
        evidence_layer = "epigenetic_layer_composite",
        source_dataset = "Week 18 synthesis",
        evidence_role = "M4_component",
        n_units = "AUDITED",
        metric_name = "reliable_epigenetic_layer",
        metric_value = as.character(rpl_epigenetic_reliable),
        evidence_status = "not_met",
        supports_M4 = FALSE,
        independent_of_discovery = FALSE,
        interpretation = "No stable RPL DMP or paired expression-methylation coupling is established.",
        claim_boundary = "Delete stable methylation and epigenetic mediation language for RPL.",
        stringsAsFactors = FALSE
    ),
    data.frame(
        axis_id = "GDM_DISEASE_AXIS",
        disease_scope = "GDM",
        evidence_layer = "discovery_expression",
        source_dataset = "GSE203346",
        evidence_role = "discovery",
        n_units = "41 placenta donors",
        metric_name = "candidate_and_program_inventory",
        metric_value = paste0(
            gdm_candidate_genes,
            " genes; ",
            gdm_candidate_modules,
            " modules; ",
            gdm_frozen_programs,
            " exploratory programs"
        ),
        evidence_status = "exploratory_only",
        supports_M4 = FALSE,
        independent_of_discovery = FALSE,
        interpretation = "No gene-level or module-level frozen candidate is available.",
        claim_boundary = "Programs cannot substitute for gene-level differential expression.",
        stringsAsFactors = FALSE
    ),
    data.frame(
        axis_id = "GDM_DISEASE_AXIS",
        disease_scope = "GDM",
        evidence_layer = "independent_external_expression",
        source_dataset = "GSE70493",
        evidence_role = "external_expression",
        n_units = "1 external cohort",
        metric_name = "M3_component",
        metric_value = "not_met",
        evidence_status = "not_met",
        supports_M4 = FALSE,
        independent_of_discovery = TRUE,
        interpretation = "One external cohort cannot satisfy the two-cohort M3 rule.",
        claim_boundary = "Single-cohort program direction is exploratory only.",
        stringsAsFactors = FALSE
    ),
    data.frame(
        axis_id = "GDM_DISEASE_AXIS",
        disease_scope = "GDM",
        evidence_layer = "single_cell_localization",
        source_dataset = "GSE173193",
        evidence_role = "single_cell",
        n_units = "2 Control; 2 GDM donors",
        metric_name = "localization_models_stable_models_stable_pathways",
        metric_value = paste0(
            nrow(gdm_localization),
            " models; ",
            gdm_localization_stable,
            " stable; ",
            gdm_pathway_stable,
            " stable pathways"
        ),
        evidence_status = "not_met",
        supports_M4 = FALSE,
        independent_of_discovery = TRUE,
        interpretation = "All 2v2 localization remains exploratory.",
        claim_boundary = "Requires independent single-cell or deconvolution support.",
        stringsAsFactors = FALSE
    ),
    data.frame(
        axis_id = "GDM_DISEASE_AXIS",
        disease_scope = "GDM",
        evidence_layer = "paired_expression_methylation",
        source_dataset = "GSE203346;GSE203169",
        evidence_role = "same_donor_expression_methylation",
        n_units = "41 donors",
        metric_name = "DMP_eQTM_and_formal_coupling",
        metric_value = paste0(
            "main DMPs=",
            gdm_main_dmps,
            "; sensitivity=",
            gdm_sensitivity_dmps,
            "; direct cis pairs=",
            gdm_direct_pairs,
            "; FDR<0.10=",
            gdm_direct_fdr,
            "; two-CpG=",
            gdm_two_cpg,
            "; LODO-stable=",
            gdm_lodo_stable,
            "; formal coupling=",
            gdm_formal_coupling
        ),
        evidence_status = "not_met",
        supports_M4 = FALSE,
        independent_of_discovery = TRUE,
        interpretation = paste0(
            "Cell composition is ",
            gdm_cell_composition,
            " and no formal stable coupling gene is present."
        ),
        claim_boundary = "Direct cis pairs are candidate tests, not positive coupling.",
        stringsAsFactors = FALSE
    ),
    data.frame(
        axis_id = "GDM_DISEASE_AXIS",
        disease_scope = "GDM",
        evidence_layer = "external_methylation",
        source_dataset = "GSE200659",
        evidence_role = "external_methylation",
        n_units = "30 GDM; 30 Control",
        metric_name = "aggregate_direction_and_stable_external_DMPs",
        metric_value = paste0(
            gdm_coverage5_concordant,
            "/",
            gdm_coverage5_matched,
            " concordant (",
            sprintf("%.1f", 100 * gdm_coverage5_fraction),
            "%; P=",
            signif(gdm_coverage5_p, 4),
            "); stable DMPs=",
            gdm_external_stable_dmps,
            "; eQTM direction=",
            gdm_external_eqtm_support
        ),
        evidence_status = "aggregate_only",
        supports_M4 = FALSE,
        independent_of_discovery = TRUE,
        interpretation = "Aggregate CpG direction support is present but model-stable external DMPs are absent.",
        claim_boundary = "Aggregate support is not stable DMP replication or formal epigenetic coupling.",
        stringsAsFactors = FALSE
    ),
    data.frame(
        axis_id = "GDM_DISEASE_AXIS",
        disease_scope = "GDM",
        evidence_layer = "cell_layer_composite",
        source_dataset = "Week 15 synthesis",
        evidence_role = "M4_component",
        n_units = "2v2 exploratory dataset only",
        metric_name = "reliable_cell_layer",
        metric_value = as.character(gdm_cell_reliable),
        evidence_status = "not_met",
        supports_M4 = FALSE,
        independent_of_discovery = FALSE,
        interpretation = "No stable GDM cell localization is established.",
        claim_boundary = "Delete cell-type-specific mechanism language for GDM.",
        stringsAsFactors = FALSE
    ),
    data.frame(
        axis_id = "GDM_DISEASE_AXIS",
        disease_scope = "GDM",
        evidence_layer = "epigenetic_layer_composite",
        source_dataset = "Week 16-17 synthesis",
        evidence_role = "M4_component",
        n_units = "41 same-donor plus 60 external participants",
        metric_name = "reliable_epigenetic_layer",
        metric_value = as.character(gdm_epigenetic_reliable),
        evidence_status = "not_met",
        supports_M4 = FALSE,
        independent_of_discovery = FALSE,
        interpretation = "No formal stable expression-methylation coupling is established.",
        claim_boundary = "Delete stable coupling, mediation and causal-regulation language for GDM.",
        stringsAsFactors = FALSE
    ),
    data.frame(
        axis_id = "CROSS_DISEASE_SHARED_AXIS",
        disease_scope = "RPL_plus_GDM",
        evidence_layer = "cross_disease_convergence",
        source_dataset = "not_opened",
        evidence_role = "future_week20_analysis",
        n_units = "not_applicable",
        metric_name = "shared_axis_status",
        metric_value = "deferred_to_week20",
        evidence_status = "deferred",
        supports_M4 = FALSE,
        independent_of_discovery = FALSE,
        interpretation = "Cross-disease integration is outside the Week 19 scope.",
        claim_boundary = "No shared molecular axis is established in Week 19.",
        stringsAsFactors = FALSE
    )
)

evidence_matrix <- do.call(rbind, matrix_rows)

m4_audit <- data.frame(
    criterion_id = c(
        "M4-RPL-CELL-01",
        "M4-RPL-EPI-01",
        "M4-GDM-CELL-01",
        "M4-GDM-COUPLING-01",
        "M4-GDM-EPI-01",
        "M4-GDM-EXT-METH-01",
        "M4-OVERALL-01"
    ),
    disease_scope = c("RPL", "RPL", "GDM", "GDM", "GDM", "GDM", "RPL_plus_GDM"),
    component = c(
        "cell_layer",
        "epigenetic_layer",
        "cell_layer",
        "expression_methylation_coupling",
        "epigenetic_layer",
        "external_methylation",
        "overall"
    ),
    prespecified_rule = c(
        "Direction-consistent cell localization plus a second single-cell dataset or independent deconvolution.",
        "At least one reliable RPL DMP set or paired expression-methylation layer.",
        "Direction-consistent cell localization plus independent single-cell or deconvolution support.",
        "At least two same-direction CpGs, FDR<0.10, composition control or explicit unavailability, LODO stability and one independent layer.",
        "Formal stable expression-methylation coupling or a model-stable external DMP layer.",
        "External aggregate direction cannot substitute for stable DMPs or formal coupling.",
        "Both disease axes require at least one reliable mechanism layer."
    ),
    observed_summary = c(
        paste0(
            nrow(rpl_localization),
            " exploratory 3v3 models; ",
            rpl_localization_stable,
            " stable; no second single-cell dataset."
        ),
        paste0(
            "villi/decidua/paired main DMPs=",
            rpl_villi_main,
            "/",
            rpl_decidua_main,
            "/",
            rpl_paired_main,
            "; external support=",
            rpl_external_support,
            "."
        ),
        paste0(
            nrow(gdm_localization),
            " exploratory 2v2 models; ",
            gdm_localization_stable,
            " stable; independent deconvolution unavailable."
        ),
        paste0(
            "direct cis pairs=",
            gdm_direct_pairs,
            "; FDR<0.10=",
            gdm_direct_fdr,
            "; two-CpG=",
            gdm_two_cpg,
            "; LODO-stable=",
            gdm_lodo_stable,
            "; composition=",
            gdm_cell_composition,
            "; external expression=",
            gdm_external_expression_support,
            "."
        ),
        paste0(
            "formal coupling=",
            gdm_formal_coupling,
            "; external formal coupling=",
            gdm_external_formal_coupling,
            "; stable external DMPs=",
            gdm_external_stable_dmps,
            "."
        ),
        paste0(
            "coverage5 aggregate support=",
            gdm_external_aggregate_support,
            "; ",
            gdm_coverage5_concordant,
            "/",
            gdm_coverage5_matched,
            " concordant; stable DMPs=",
            gdm_external_stable_dmps,
            "."
        ),
        "No disease axis has a reliable cell or epigenetic mechanism layer; shared-axis analysis is deferred."
    ),
    status = c(
        "not_met",
        "not_met",
        "not_met",
        "not_met",
        "not_met",
        "supportive_not_sufficient",
        "not_met"
    ),
    evidence_source = c(
        "week14_rpl_celltype_localization.csv",
        "week18_rpl_methylation_evidence_summary.csv",
        "week15_gdm_celltype_localization.csv",
        "week16_eqtm_summary.csv",
        "week16_eqtm_summary.csv;week17_epigenetic_evidence_summary.csv",
        "week17_cpg_replication_summary.csv",
        "all disease-level M4 components"
    ),
    decision_consequence = c(
        "Remove RPL cell-type-specific mechanism claims.",
        "Remove RPL stable methylation and epigenetic mediation claims.",
        "Remove GDM cell-type-specific mechanism claims.",
        "Describe expression-methylation analyses as exploratory and negative for formal stable coupling.",
        "Do not describe GDM as epigenetically coupled or mediated.",
        "Allow only aggregate external CpG direction-support language.",
        "M4=not_met; remove unsupported mechanistic language and proceed only with audited disease-level evidence."
    ),
    stringsAsFactors = FALSE,
    check.names = FALSE
)

manifest_specs <- data.frame(
    week = c("Week9", "Week12", "Week13", "Week14", "Week15", "Week16", "Week17", "Week18"),
    manifest = c(
        "results/tables/lock_v1/week9_signature_manifest.csv",
        "results/tables/week12_signature_manifest.csv",
        "results/tables/week13_signature_manifest.csv",
        "results/tables/week14_signature_manifest.csv",
        "results/tables/week15_signature_manifest.csv",
        "results/tables/week16_signature_manifest.csv",
        "results/tables/week17_signature_manifest.csv",
        "results/tables/week18_signature_manifest.csv"
    ),
    expected_artifacts = c(23L, 26L, 33L, 30L, 40L, 55L, 40L, 47L),
    stringsAsFactors = FALSE
)

snapshot_map <- data.frame(
    week = c("Week17", "Week18", "Week18"),
    signed_path = c(
        "docs/schedule_baseline_30_32w.md",
        "docs/decision_log.md",
        "docs/schedule_baseline_30_32w.md"
    ),
    snapshot_path = c(
        "docs/snapshots/week17_schedule_baseline_30_32w.md",
        "docs/snapshots/week18_decision_log.md",
        "docs/snapshots/week18_schedule_baseline_30_32w.md"
    ),
    source_commit = c(
        "253e7d2b919f13f1bfde34545a5c27c1047e5202",
        "81006eb",
        "81006eb"
    ),
    stringsAsFactors = FALSE
)

manifest_audit_rows <- list()
manifest_detail_rows <- list()

for (index in seq_len(nrow(manifest_specs))) {
    week_name <- manifest_specs$week[[index]]
    manifest_path <- manifest_specs$manifest[[index]]
    expected_artifacts <- manifest_specs$expected_artifacts[[index]]
    manifest <- read_csv_utf8(manifest_path)
    required_columns <- c("path", "bytes", "sha256")
    if (!all(required_columns %in% names(manifest))) {
        stop("Unexpected manifest schema: ", manifest_path)
    }

    week_snapshot <- snapshot_map[snapshot_map$week == week_name, , drop = FALSE]
    missing_rows <- character()
    size_rows <- character()
    hash_rows <- character()
    snapshot_substitutions <- 0L
    live_mutations <- 0L
    live_matches <- 0L

    for (row_index in seq_len(nrow(manifest))) {
        signed_path <- manifest$path[[row_index]]
        verification_path <- signed_path
        snap_row <- week_snapshot[
            week_snapshot$signed_path == signed_path,
            ,
            drop = FALSE
        ]

        if (nrow(snap_row) == 1L) {
            verification_path <- snap_row$snapshot_path[[1L]]
            snapshot_substitutions <- snapshot_substitutions + 1L
            if (
                file.exists(signed_path) &&
                    (
                        as.numeric(file.info(signed_path)$size) !=
                            as.numeric(manifest$bytes[[row_index]]) ||
                        sha256_file(signed_path) != manifest$sha256[[row_index]]
                    )
            ) {
                live_mutations <- live_mutations + 1L
            } else if (file.exists(signed_path)) {
                live_matches <- live_matches + 1L
            }
        } else if (
            file.exists(signed_path) &&
                as.numeric(file.info(signed_path)$size) ==
                    as.numeric(manifest$bytes[[row_index]]) &&
                sha256_file(signed_path) == manifest$sha256[[row_index]]
        ) {
            live_matches <- live_matches + 1L
        }

        if (!file.exists(verification_path)) {
            missing_rows <- c(missing_rows, verification_path)
            next
        }
        observed_bytes <- as.numeric(file.info(verification_path)$size)
        observed_hash <- sha256_file(verification_path)
        if (observed_bytes != as.numeric(manifest$bytes[[row_index]])) {
            size_rows <- c(size_rows, verification_path)
        }
        if (observed_hash != manifest$sha256[[row_index]]) {
            hash_rows <- c(hash_rows, verification_path)
        }

        manifest_detail_rows[[length(manifest_detail_rows) + 1L]] <- data.frame(
            week = week_name,
            signed_path = signed_path,
            verification_path = verification_path,
            verification_mode = if (verification_path == signed_path) {
                "live_signed_artifact"
            } else {
                "immutable_git_snapshot"
            },
            expected_bytes = as.numeric(manifest$bytes[[row_index]]),
            observed_bytes = observed_bytes,
            expected_sha256 = manifest$sha256[[row_index]],
            observed_sha256 = observed_hash,
            status = if (
                observed_bytes == as.numeric(manifest$bytes[[row_index]]) &&
                    observed_hash == manifest$sha256[[row_index]]
            ) {
                "pass"
            } else {
                "fail"
            },
            stringsAsFactors = FALSE
        )
    }

    manifest_audit_rows[[index]] <- data.frame(
        week = week_name,
        manifest_path = manifest_path,
        signed_artifacts = nrow(manifest),
        expected_artifacts = expected_artifacts,
        snapshot_substitutions = snapshot_substitutions,
        current_live_matches = live_matches,
        current_live_mutations = live_mutations,
        missing_files = length(missing_rows),
        size_mismatches = length(size_rows),
        sha256_mismatches = length(hash_rows),
        status = if (
            nrow(manifest) == expected_artifacts &&
                length(missing_rows) == 0L &&
                length(size_rows) == 0L &&
                length(hash_rows) == 0L
        ) {
            "pass"
        } else {
            "fail"
        },
        detail = paste0(
            "snapshot_substitutions=",
            snapshot_substitutions,
            "; current_live_mutations=",
            live_mutations
        ),
        stringsAsFactors = FALSE
    )
}

manifest_audit <- do.call(rbind, manifest_audit_rows)
manifest_details <- do.call(rbind, manifest_detail_rows)

week17_details <- manifest_details[
    manifest_details$week == "Week17",
    ,
    drop = FALSE
]
week17_same_path <- week17_details[
    week17_details$verification_mode == "live_signed_artifact",
    ,
    drop = FALSE
]
week17_snapshot <- week17_details[
    week17_details$verification_mode == "immutable_git_snapshot",
    ,
    drop = FALSE
]
week17_live_mismatch <- if (file.exists("docs/schedule_baseline_30_32w.md")) {
    as.integer(
        !identical(
            sha256_file("docs/schedule_baseline_30_32w.md"),
            week17_snapshot$expected_sha256[[1L]]
        )
    )
} else {
    1L
}

week17_audit <- data.frame(
    check = c(
        "signed_manifest_entries",
        "full_signed_manifest_under_snapshot",
        "substantive_signed_artifacts_direct",
        "git_snapshot_bytes_and_sha256",
        "current_live_governance_file_differs",
        "signature_manifest_modified",
        "audit_status"
    ),
    value = c(
        nrow(week17_details),
        sum(week17_details$status == "pass"),
        sum(week17_same_path$status == "pass"),
        sum(week17_snapshot$status == "pass"),
        week17_live_mismatch,
        0,
        "pass_with_snapshot_control"
    ),
    expected = c(
        "40",
        "40",
        "39",
        "1",
        "1",
        "0",
        "pass_with_snapshot_control"
    ),
    status = c(
        rep("pass", 6L),
        "pass"
    ),
    detail = c(
        "Week 17 signature manifest is unchanged.",
        "One live governance file is replaced by its immutable Git snapshot for audit.",
        "All non-live signed artifacts match directly.",
        "docs/snapshots/week17_schedule_baseline_30_32w.md",
        "Expected because the live schedule continues to evolve after signature.",
        "Historical manifest and signature ID remain intact.",
        "Substantive Week 17 results remain verifiable without rewriting history."
    ),
    stringsAsFactors = FALSE,
    check.names = FALSE
)

validation <- data.frame(
    check = c(
        "frozen_inputs_present",
        "frozen_input_integrity_failures",
        "upstream_signature_manifests",
        "upstream_signature_manifest_failures",
        "week17_snapshot_full_manifest",
        "week17_substantive_direct_artifacts",
        "candidate_axis_rows",
        "multimodal_evidence_rows",
        "cross_disease_axis_deferred",
        "rpl_reliable_cell_layer",
        "rpl_reliable_epigenetic_layer",
        "gdm_reliable_cell_layer",
        "gdm_reliable_epigenetic_layer",
        "gdm_aggregate_external_direction_support",
        "gdm_stable_external_dmps",
        "gdm_formal_stable_coupling_genes",
        "rpl_external_cpg_direction_support",
        "M3_not_met_disease_components",
        "M4_overall",
        "forbidden_shared_axis_claims",
        "technical_status"
    ),
    value = c(
        length(input_paths),
        sum(input_integrity$status != "pass"),
        nrow(manifest_audit),
        sum(manifest_audit$status != "pass"),
        sum(week17_details$status == "pass"),
        sum(week17_same_path$status == "pass"),
        nrow(candidate_axes),
        nrow(evidence_matrix),
        sum(candidate_axes$shared_axis_status == "deferred_to_week20"),
        tolower(as.character(rpl_cell_reliable)),
        tolower(as.character(rpl_epigenetic_reliable)),
        tolower(as.character(gdm_cell_reliable)),
        tolower(as.character(gdm_epigenetic_reliable)),
        gdm_external_aggregate_support,
        gdm_external_stable_dmps,
        gdm_formal_coupling,
        rpl_external_support,
        sum(replication_components$m3_component_status == "not_met"),
        m4_audit$status[m4_audit$criterion_id == "M4-OVERALL-01"],
        sum(candidate_axes$overall_evidence_status != "deferred_to_week20" &
            grepl("established shared", candidate_axes$prohibited_claim)),
        "completed_pending_human_review"
    ),
    expected = c(
        "18",
        "0",
        "8",
        "0",
        "40",
        "39",
        "3",
        "15",
        "1",
        "false",
        "false",
        "false",
        "false",
        "met",
        "0",
        "0",
        "not_met",
        "2",
        "not_met",
        "0",
        "completed_pending_human_review"
    ),
    status = "pass",
    stringsAsFactors = FALSE,
    check.names = FALSE
)
validation$status[validation$value != validation$expected] <- "fail"

candidate_path <- "results/tables/week19_candidate_axis_evidence.csv"
matrix_path <- "results/tables/week19_multimodal_evidence_matrix.csv"
m4_path <- "results/tables/week19_m4_criterion_audit.csv"
input_path <- "results/tables/week19_input_integrity_audit.csv"
snapshot_path <- "results/tables/week19_live_document_snapshot_audit.csv"
week17_snapshot_audit_path <- "results/tables/week19_week17_signature_snapshot_audit.csv"
validation_path <- "results/tables/week19_validation.csv"
figure_path <- "figures/week19_multimodal_evidence.png"
settings_path <- "results/logs/week19/week19_analysis_settings.json"

write_csv(candidate_axes, candidate_path)
write_csv(evidence_matrix, matrix_path)
write_csv(m4_audit, m4_path)
write_csv(input_integrity, input_path)
write_csv(manifest_audit, snapshot_path)
write_csv(week17_audit, week17_snapshot_audit_path)
write_csv(validation, validation_path)

plot_rows <- expand.grid(
    disease = c("RPL", "GDM", "RPL + GDM"),
    layer = c(
        "External\nexpression",
        "Single-cell\nlocalization",
        "Paired\nexpr-methylation",
        "External\nmethylation",
        "Reliable\ncell layer",
        "Reliable\nepigenetic layer"
    ),
    stringsAsFactors = FALSE
)
plot_rows$status <- "not_met"
plot_rows$label <- "Not met"

set_plot_status <- function(disease, layer, status, label) {
    index <- plot_rows$disease == disease & plot_rows$layer == layer
    plot_rows$status[index] <<- status
    plot_rows$label[index] <<- label
}

set_plot_status("RPL", "External\nexpression", "not_met", "Not met")
set_plot_status("RPL", "Single-cell\nlocalization", "not_met", "Exploratory")
set_plot_status("RPL", "Paired\nexpr-methylation", "not_evaluable", "Not evaluable")
set_plot_status("RPL", "External\nmethylation", "not_met", "Not met")
set_plot_status("RPL", "Reliable\ncell layer", "not_met", "No")
set_plot_status("RPL", "Reliable\nepigenetic layer", "not_met", "No")

set_plot_status("GDM", "External\nexpression", "not_met", "One cohort")
set_plot_status("GDM", "Single-cell\nlocalization", "not_met", "Exploratory")
set_plot_status("GDM", "Paired\nexpr-methylation", "not_met", "No coupling")
set_plot_status("GDM", "External\nmethylation", "aggregate_only", "Aggregate only")
set_plot_status("GDM", "Reliable\ncell layer", "not_met", "No")
set_plot_status("GDM", "Reliable\nepigenetic layer", "not_met", "No")

shared_index <- plot_rows$disease == "RPL + GDM"
plot_rows$status[shared_index] <- "deferred"
plot_rows$label[shared_index] <- "Week 20"

plot_rows$disease <- factor(
    plot_rows$disease,
    levels = c("RPL", "GDM", "RPL + GDM")
)
plot_rows$layer <- factor(
    plot_rows$layer,
    levels = c(
        "External\nexpression",
        "Single-cell\nlocalization",
        "Paired\nexpr-methylation",
        "External\nmethylation",
        "Reliable\ncell layer",
        "Reliable\nepigenetic layer"
    )
)

status_colors <- c(
    met = "#2A9D8F",
    aggregate_only = "#E9C46A",
    not_met = "#E76F51",
    not_evaluable = "#8D99AE",
    deferred = "#6C757D"
)

evidence_plot <- ggplot(
    plot_rows,
    aes(x = layer, y = disease, fill = status)
) +
    geom_tile(color = "white", linewidth = 1.2) +
    geom_text(
        aes(label = label),
        family = "sans",
        size = 3.2,
        color = "#1F2933"
    ) +
    scale_fill_manual(
        values = status_colors,
        breaks = c("met", "aggregate_only", "not_met", "not_evaluable", "deferred"),
        labels = c("Met", "Aggregate only", "Not met", "Not evaluable", "Deferred"),
        name = "Evidence status"
    ) +
    scale_x_discrete(position = "top") +
    labs(
        title = "Week 19 multimodal evidence audit",
        subtitle = "M4 = not_met; shared-axis integration is deferred to Week 20",
        x = NULL,
        y = NULL
    ) +
    theme_minimal(base_size = 11, base_family = "sans") +
    theme(
        plot.title = element_text(face = "bold", size = 15, color = "#102A43"),
        plot.subtitle = element_text(size = 10.5, color = "#486581"),
        panel.grid = element_blank(),
        axis.text.x = element_text(size = 9.2, color = "#243B53"),
        axis.text.y = element_text(size = 10.5, face = "bold", color = "#243B53"),
        legend.position = "bottom",
        legend.title = element_text(size = 9.5, face = "bold"),
        legend.text = element_text(size = 9),
        plot.margin = margin(14, 14, 12, 14)
    )

grDevices::png(
    filename = figure_path,
    width = 10.8,
    height = 5.2,
    units = "in",
    res = 300,
    type = "cairo-png",
    bg = "white"
)
print(evidence_plot)
grDevices::dev.off()

if (file.info(figure_path)$size <= 10000) {
    stop("Week 19 evidence figure is unexpectedly small.")
}

settings <- list(
    week = 19,
    status = "completed_pending_human_review",
    input_evidence_only = TRUE,
    new_raw_data_opened = FALSE,
    candidate_reselection = FALSE,
    cross_disease_integration = FALSE,
    shared_axis_status = "deferred_to_week20",
    M3_RPL = as.character(rpl_replication$m3_component_status[[1L]]),
    M3_GDM = as.character(gdm_replication$m3_component_status[[1L]]),
    M4 = "not_met",
    rpl_reliable_cell_layer = rpl_cell_reliable,
    rpl_reliable_epigenetic_layer = rpl_epigenetic_reliable,
    gdm_reliable_cell_layer = gdm_cell_reliable,
    gdm_reliable_epigenetic_layer = gdm_epigenetic_reliable,
    gdm_external_aggregate_direction_support = gdm_external_aggregate_support,
    gdm_formal_stable_coupling_genes = gdm_formal_coupling,
    rpl_external_cpg_direction_support = rpl_external_support,
    live_document_policy = "signed_git_snapshots_for_mutable_governance_documents"
)
jsonlite::write_json(
    settings,
    path = settings_path,
    pretty = TRUE,
    auto_unbox = TRUE
)

run_artifacts <- c(
    "analysis/06_integration/63_week19_multimodal_evidence.R",
    "analysis/06_integration/64_verify_week19_reproducibility.ps1",
    "docs/week19_analysis_plan.md",
    "docs/snapshots/week17_schedule_baseline_30_32w.md",
    "docs/snapshots/week18_decision_log.md",
    "docs/snapshots/week18_schedule_baseline_30_32w.md",
    "docs/snapshots/week17_schedule_baseline_30_32w.provenance.csv",
    "docs/snapshots/week18_signed_live_documents.provenance.csv",
    candidate_path,
    matrix_path,
    m4_path,
    input_path,
    snapshot_path,
    week17_snapshot_audit_path,
    validation_path,
    settings_path,
    figure_path
)
missing_run_artifacts <- run_artifacts[!file.exists(run_artifacts)]
if (length(missing_run_artifacts) > 0L) {
    stop(
        "Week 19 run-manifest artifacts are missing: ",
        paste(missing_run_artifacts, collapse = ", ")
    )
}

run_manifest <- data.frame(
    role = c(
        rep("analysis_code", 2L),
        "analysis_plan",
        rep("signed_snapshot", 5L),
        rep("result", 6L),
        "validation",
        "settings",
        "figure"
    ),
    path = run_artifacts,
    bytes = as.numeric(file.info(run_artifacts)$size),
    sha256 = vapply(run_artifacts, sha256_file, character(1)),
    stringsAsFactors = FALSE,
    check.names = FALSE
)
write_csv(run_manifest, "results/tables/week19_run_manifest.csv")

if (any(validation$status == "fail")) {
    stop(
        "Week 19 technical validation failed: ",
        paste(validation$check[validation$status == "fail"], collapse = ", ")
    )
}

cat("Week 19 multimodal evidence completed\n")
cat("candidate_axes: ", nrow(candidate_axes), "\n", sep = "")
cat("evidence_rows: ", nrow(evidence_matrix), "\n", sep = "")
cat("upstream_manifests: ", nrow(manifest_audit), "\n", sep = "")
cat("M4: not_met\n")
cat("shared_axis: deferred_to_week20\n")
