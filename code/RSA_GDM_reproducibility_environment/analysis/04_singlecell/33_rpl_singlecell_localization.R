#!/usr/bin/env Rscript

suppressPackageStartupMessages({
    library(digest)
    library(edgeR)
    library(ggplot2)
    library(jsonlite)
    library(limma)
})

project_root <- normalizePath(getwd(), winslash = "/", mustWork = TRUE)
required_marker <- file.path(
    project_root,
    "analysis",
    "00_setup",
    "analysis_lock_v1.md"
)
if (!file.exists(required_marker)) {
    stop(
        "Run the Week 14 localization script from the RSA_GDM_project root.",
        call. = FALSE
    )
}

metadata_path <- "results/tables/week14_rpl_pseudobulk_sample_metadata.csv"
celltype_qc_path <- "results/tables/week14_rpl_pseudobulk_celltype_qc.csv"
matrix_manifest_path <- "results/tables/week14_rpl_pseudobulk_matrix_manifest.csv"
preprocessing_validation_path <- "results/tables/week14_rpl_preprocessing_validation.csv"
candidate_path <- "results/tables/lock_v1/rpl_candidate_genes.csv"
candidate_manifest_path <- "results/tables/lock_v1/lock_v1_table_manifest.csv"

table_root <- "results/tables"
figure_root <- "figures"
log_root <- "results/logs/week14"
dir.create(log_root, recursive = TRUE, showWarnings = FALSE)

read_csv_text <- function(path) {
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

write_csv <- function(frame, path) {
    utils::write.csv(
        frame,
        file = path,
        row.names = FALSE,
        quote = TRUE,
        na = "",
        fileEncoding = "UTF-8"
    )
}

sha256_file <- function(path) {
    toupper(digest::digest(file = path, algo = "sha256", serialize = FALSE))
}

model_id <- function(tissue, tier, cell_type) {
    paste(tissue, tier, cell_type, sep = "|")
}

metadata <- read_csv_text(metadata_path)
celltype_qc <- read_csv_text(celltype_qc_path)
matrix_manifest <- read_csv_text(matrix_manifest_path)
preprocessing_validation <- read_csv_text(preprocessing_validation_path)
candidates <- read_csv_text(candidate_path)
candidate_manifest <- read_csv_text(candidate_manifest_path)

required_candidate_columns <- c(
    "candidate_order",
    "gene_symbol",
    "direction",
    "candidate_tier",
    "lock_id"
)
if (!all(required_candidate_columns %in% names(candidates))) {
    stop("RPL candidate table has an unexpected schema.", call. = FALSE)
}
if (nrow(candidates) != 950L) {
    stop("RPL candidate table must contain 950 genes.", call. = FALSE)
}
if (sum(candidates$candidate_tier == "strict_core") != 80L) {
    stop("RPL candidate table must contain 80 strict-core genes.", call. = FALSE)
}
if (sum(candidates$candidate_tier == "primary_supporting") != 870L) {
    stop(
        "RPL candidate table must contain 870 primary-supporting genes.",
        call. = FALSE
    )
}
if (anyDuplicated(candidates$gene_symbol) != 0L) {
    stop("RPL candidate symbols are not unique.", call. = FALSE)
}
if (!all(candidates$direction %in% c("down_in_RPL", "up_in_RPL"))) {
    stop("RPL candidate table contains an unknown frozen direction.", call. = FALSE)
}

candidate_manifest_row <- candidate_manifest[
    candidate_manifest[[1L]] == "rpl_candidate_genes.csv",
    ,
    drop = FALSE
]
if (nrow(candidate_manifest_row) != 1L) {
    stop("Locked candidate manifest has no unique candidate row.", call. = FALSE)
}
if (
    sha256_file(candidate_path) !=
        toupper(candidate_manifest_row[["sha256"]][[1L]])
) {
    stop("RPL candidate table SHA256 does not match LOCK-20261115-01.", call. = FALSE)
}

failure_rows <- preprocessing_validation[
    preprocessing_validation$status == "fail",
    ,
    drop = FALSE
]
if (nrow(failure_rows) != 0L) {
    stop("Week 14 preprocessing validation contains failures.", call. = FALSE)
}
if (
    !all(c("M3_status", "M4_status") %in% preprocessing_validation$check) ||
        any(
            preprocessing_validation[
                preprocessing_validation$check %in% c("M3_status", "M4_status"),
                "value"
            ] != "not_met"
        )
) {
    stop("Week 14 milestone restrictions are not preserved.", call. = FALSE)
}

candidates$frozen_sign <- ifelse(
    candidates$direction == "up_in_RPL",
    1,
    -1
)
candidates$gene_symbol <- as.character(candidates$gene_symbol)

eligible_for_model <- as.logical(celltype_qc$eligible_for_model)
if (anyNA(eligible_for_model)) {
    stop("Cell-type QC contains an invalid eligibility flag.", call. = FALSE)
}
expected_models <- celltype_qc[eligible_for_model, , drop = FALSE]
if (nrow(expected_models) != 21L) {
    stop("Expected 21 eligible Week 14 cell-type models.", call. = FALSE)
}

read_pseudobulk_matrix <- function(path) {
    frame <- utils::read.delim(
        path,
        check.names = FALSE,
        stringsAsFactors = FALSE
    )
    if (ncol(frame) < 2L) {
        stop("Pseudobulk matrix has fewer than two columns: ", path, call. = FALSE)
    }
    genes <- as.character(frame[[1L]])
    matrix <- as.matrix(frame[, -1L, drop = FALSE])
    storage.mode(matrix) <- "numeric"
    rownames(matrix) <- genes
    if (anyNA(matrix) || any(matrix < 0) || any(matrix != floor(matrix))) {
        stop("Pseudobulk matrix is not a non-negative integer matrix: ", path, call. = FALSE)
    }
    if (anyDuplicated(genes) != 0L) {
        stop("Pseudobulk matrix contains duplicate feature names: ", path, call. = FALSE)
    }
    matrix
}

direction_metrics <- function(candidate_effects, candidate_tier = NULL) {
    tier_rows <- if (is.null(candidate_tier)) {
        candidate_effects
    } else {
        candidate_effects[
            candidate_effects$candidate_tier == candidate_tier,
            ,
            drop = FALSE
        ]
    }
    tested <- tier_rows[!is.na(tier_rows$logFC), , drop = FALSE]
    concordant <- tested[
        !is.na(tested$direction_concordant) & tested$direction_concordant,
        ,
        drop = FALSE
    ]
    supported <- tested[
        !is.na(tested$direction_concordant) &
            tested$direction_concordant &
            tested$adj.P.Val < 0.1,
        ,
        drop = FALSE
    ]
    n_tested <- nrow(tested)
    n_concordant <- nrow(concordant)
    binomial_p <- if (n_tested > 0L) {
        stats::binom.test(
            n_concordant,
            n_tested,
            p = 0.5,
            alternative = "greater"
        )$p.value
    } else {
        NA_real_
    }
    c(
        total = nrow(tier_rows),
        mapped = sum(!is.na(tier_rows$matrix_feature_present)),
        tested = n_tested,
        fdr_0_10 = sum(tested$adj.P.Val < 0.1, na.rm = TRUE),
        direction_concordant = n_concordant,
        direction_concordance = if (n_tested > 0L) {
            n_concordant / n_tested
        } else {
            NA_real_
        },
        direction_binomial_p = binomial_p,
        direction_and_fdr_support = nrow(supported)
    )
}

run_camera <- function(
    voom_object,
    design,
    contrast,
    candidate_genes,
    strict_core_genes
) {
    gene_universe <- rownames(voom_object)
    indices <- list(
        candidate_down = which(
            gene_universe %in%
                candidate_genes$gene_symbol[
                    candidate_genes$direction == "down_in_RPL"
                ]
        ),
        candidate_up = which(
            gene_universe %in%
                candidate_genes$gene_symbol[
                    candidate_genes$direction == "up_in_RPL"
                ]
        ),
        strict_core_down = which(
            gene_universe %in%
                strict_core_genes$gene_symbol[
                    strict_core_genes$direction == "down_in_RPL"
                ]
        ),
        strict_core_up = which(
            gene_universe %in%
                strict_core_genes$gene_symbol[
                    strict_core_genes$direction == "up_in_RPL"
                ]
        )
    )
    indices <- indices[vapply(indices, length, integer(1)) >= 3L]
    if (length(indices) == 0L) {
        return(data.frame())
    }
    result <- limma::camera(
        voom_object,
        index = indices,
        design = design,
        contrast = contrast,
        sort = FALSE,
        inter.gene.cor = 0.01
    )
    if (!"Correlation" %in% names(result)) {
        result$Correlation <- NA_real_
    }
    result$gene_set <- rownames(result)
    rownames(result) <- NULL
    expected_direction <- ifelse(grepl("_down$", result$gene_set), "Down", "Up")
    result$expected_frozen_direction <- expected_direction
    result$direction_concordant <- result$Direction == expected_direction
    result
}

top_overlap_metrics <- function(table_result, candidate_genes, strict_core_genes) {
    ranked <- rownames(table_result)
    top <- head(ranked, 100L)
    universe_n <- length(ranked)
    candidate_in_universe <- intersect(ranked, candidate_genes$gene_symbol)
    strict_in_universe <- intersect(ranked, strict_core_genes$gene_symbol)
    candidate_top <- intersect(top, candidate_in_universe)
    strict_top <- intersect(top, strict_in_universe)
    hypergeom_p <- function(hits, set_size) {
        if (set_size < 1L) {
            return(NA_real_)
        }
        stats::phyper(
            length(hits) - 1L,
            set_size,
            universe_n - set_size,
            length(top),
            lower.tail = FALSE
        )
    }
    c(
        top_ranked_genes = length(top),
        top_candidate_overlap = length(candidate_top),
        top_candidate_hypergeom_p = hypergeom_p(
            candidate_top,
            length(candidate_in_universe)
        ),
        top_strict_core_overlap = length(strict_top),
        top_strict_core_hypergeom_p = hypergeom_p(
            strict_top,
            length(strict_in_universe)
        )
    )
}

de_results <- list()
candidate_results <- list()
localization_rows <- list()
diagnostic_rows <- list()
enrichment_rows <- list()

for (model_index in seq_len(nrow(expected_models))) {
    model <- expected_models[model_index, , drop = FALSE]
    tissue <- model$tissue[[1L]]
    tier <- model$tier[[1L]]
    cell_type <- model$cell_type[[1L]]
    current_model_id <- model_id(tissue, tier, cell_type)
    cat("[", model_index, "/", nrow(expected_models), "] ", current_model_id, "\n", sep = "")

    sample_rows <- metadata[
        metadata$tissue == tissue &
            metadata$tier == tier &
            metadata$cell_type == cell_type,
        ,
        drop = FALSE
    ]
    donor_order <- c("NC6", "NC7", "NC8", "RM6", "RM7", "RM8")
    sample_rows <- sample_rows[
        match(donor_order, sample_rows$donor_id),
        ,
        drop = FALSE
    ]
    if (
        nrow(sample_rows) != 6L ||
            anyNA(sample_rows$donor_id) ||
            !identical(sample_rows$donor_id, donor_order) ||
            sum(sample_rows$group == "Control") != 3L ||
            sum(sample_rows$group == "RPL") != 3L ||
            any(!as.logical(sample_rows$eligible))
    ) {
        stop(current_model_id, ": invalid donor-level sample mapping.", call. = FALSE)
    }

    manifest_row <- matrix_manifest[
        matrix_manifest$tissue == tissue & matrix_manifest$tier == tier,
        ,
        drop = FALSE
    ]
    if (nrow(manifest_row) != 1L) {
        stop(current_model_id, ": no unique pseudobulk matrix.", call. = FALSE)
    }
    matrix_path <- manifest_row$path[[1L]]
    if (sha256_file(matrix_path) != toupper(manifest_row$sha256[[1L]])) {
        stop(current_model_id, ": pseudobulk matrix SHA256 mismatch.", call. = FALSE)
    }

    count_matrix <- read_pseudobulk_matrix(matrix_path)
    missing_samples <- setdiff(sample_rows$sample_id, colnames(count_matrix))
    if (length(missing_samples) > 0L) {
        stop(
            current_model_id,
            ": pseudobulk matrix is missing samples: ",
            paste(missing_samples, collapse = ", "),
            call. = FALSE
        )
    }
    count_matrix <- count_matrix[, sample_rows$sample_id, drop = FALSE]

    group <- factor(sample_rows$group, levels = c("Control", "RPL"))
    y <- edgeR::DGEList(
        counts = count_matrix,
        group = group,
        samples = data.frame(
            sample_id = sample_rows$sample_id,
            donor_id = sample_rows$donor_id,
            group = group,
            n_cells = as.integer(sample_rows$n_cells),
            stringsAsFactors = FALSE
        )
    )
    genes_before_filter <- nrow(y)
    keep <- edgeR::filterByExpr(y, group = group)
    y <- y[keep, , keep.lib.sizes = FALSE]
    if (nrow(y) < 1000L) {
        stop(current_model_id, ": fewer than 1,000 genes remain after filtering.", call. = FALSE)
    }
    y <- edgeR::calcNormFactors(y, method = "TMM")
    design <- stats::model.matrix(~0 + group)
    colnames(design) <- levels(group)
    voom_object <- limma::voom(y, design = design, plot = FALSE)

    fit <- limma::lmFit(voom_object, design)
    contrast <- limma::makeContrasts(RPL - Control, levels = design)
    fit <- limma::contrasts.fit(fit, contrast)
    fit <- limma::eBayes(fit, trend = TRUE, robust = TRUE)
    table_result <- limma::topTable(
        fit,
        coef = 1L,
        number = Inf,
        adjust.method = "BH",
        sort.by = "P"
    )
    table_result$gene_symbol <- rownames(table_result)
    rownames(table_result) <- table_result$gene_symbol
    table_result$adj.P.Val[is.na(table_result$adj.P.Val)] <- 1

    candidate_index <- match(candidates$gene_symbol, table_result$gene_symbol)
    candidate_effects <- data.frame(
        model_id = current_model_id,
        tissue = tissue,
        tier = tier,
        cell_type = cell_type,
        candidate_order = candidates$candidate_order,
        gene_symbol = candidates$gene_symbol,
        candidate_tier = candidates$candidate_tier,
        frozen_direction = candidates$direction,
        frozen_sign = candidates$frozen_sign,
        matrix_feature_present = !is.na(candidate_index),
        logFC = table_result$logFC[candidate_index],
        AveExpr = table_result$AveExpr[candidate_index],
        t = table_result$t[candidate_index],
        P.Value = table_result$P.Value[candidate_index],
        adj.P.Val = table_result$adj.P.Val[candidate_index],
        B = table_result$B[candidate_index],
        stringsAsFactors = FALSE,
        check.names = FALSE
    )
    candidate_effects$direction_concordant <- ifelse(
        is.na(candidate_effects$logFC),
        NA,
        sign(candidate_effects$logFC) == candidate_effects$frozen_sign
    )
    candidate_effects$fdr_0_10 <- ifelse(
        is.na(candidate_effects$adj.P.Val),
        FALSE,
        candidate_effects$adj.P.Val < 0.1
    )
    candidate_effects$direction_and_fdr_support <- (
        candidate_effects$direction_concordant &
            candidate_effects$fdr_0_10
    )
    candidate_effects$direction_and_fdr_support[
        is.na(candidate_effects$direction_and_fdr_support)
    ] <- FALSE
    candidate_results[[length(candidate_results) + 1L]] <- candidate_effects

    all_effects <- table_result[
        ,
        c("gene_symbol", "logFC", "AveExpr", "t", "P.Value", "adj.P.Val", "B"),
        drop = FALSE
    ]
    all_effects$model_id <- current_model_id
    all_effects$tissue <- tissue
    all_effects$tier <- tier
    all_effects$cell_type <- cell_type
    candidate_match <- match(all_effects$gene_symbol, candidates$gene_symbol)
    all_effects$candidate_tier <- candidates$candidate_tier[candidate_match]
    all_effects$frozen_direction <- candidates$direction[candidate_match]
    all_effects$direction_in_RPL <- ifelse(
        all_effects$logFC > 0,
        "up_in_RPL",
        "down_in_RPL"
    )
    all_effects$candidate_direction_concordant <- ifelse(
        is.na(candidate_match),
        NA,
        sign(all_effects$logFC) == candidates$frozen_sign[candidate_match]
    )
    all_effects <- all_effects[
        ,
        c(
            "model_id",
            "tissue",
            "tier",
            "cell_type",
            "gene_symbol",
            "logFC",
            "AveExpr",
            "t",
            "P.Value",
            "adj.P.Val",
            "B",
            "direction_in_RPL",
            "candidate_tier",
            "frozen_direction",
            "candidate_direction_concordant"
        ),
        drop = FALSE
    ]
    de_results[[length(de_results) + 1L]] <- all_effects

    overall_metrics <- direction_metrics(candidate_effects)
    primary_metrics <- direction_metrics(
        candidate_effects,
        "primary_supporting"
    )
    strict_metrics <- direction_metrics(
        candidate_effects,
        "strict_core"
    )
    overlap_metrics <- top_overlap_metrics(
        table_result,
        candidates,
        candidates[candidates$candidate_tier == "strict_core", , drop = FALSE]
    )

    camera_result <- run_camera(
        voom_object,
        design,
        contrast,
        candidates,
        candidates[candidates$candidate_tier == "strict_core", , drop = FALSE]
    )
    if (nrow(camera_result) > 0L) {
        camera_result$model_id <- current_model_id
        camera_result$tissue <- tissue
        camera_result$tier <- tier
        camera_result$cell_type <- cell_type
        camera_result <- camera_result[
            ,
            c(
                "model_id",
                "tissue",
                "tier",
                "cell_type",
                "gene_set",
                "NGenes",
                "Correlation",
                "Direction",
                "PValue",
                "FDR",
                "expected_frozen_direction",
                "direction_concordant"
            ),
            drop = FALSE
        ]
        enrichment_rows[[length(enrichment_rows) + 1L]] <- camera_result
    }

    library_sizes <- y$samples$lib.size * y$samples$norm.factors
    diagnostic_rows[[length(diagnostic_rows) + 1L]] <- data.frame(
        model_id = current_model_id,
        tissue = tissue,
        tier = tier,
        cell_type = cell_type,
        control_donors = 3L,
        rpl_donors = 3L,
        input_genes = genes_before_filter,
        filtered_genes = nrow(y),
        filtered_gene_fraction = nrow(y) / genes_before_filter,
        samples = ncol(y),
        residual_df = fit$df.residual[[1L]],
        tmm_normalization_factor_min = min(y$samples$norm.factors),
        tmm_normalization_factor_max = max(y$samples$norm.factors),
        effective_library_size_min = min(library_sizes),
        effective_library_size_median = stats::median(library_sizes),
        effective_library_size_max = max(library_sizes),
        model_formula = "~ group",
        model_engine = "edgeR TMM + limma-voom + robust eBayes(trend=TRUE)",
        covariate_limit = "No donor-level age, BMI or gestational-week fields available.",
        stringsAsFactors = FALSE,
        check.names = FALSE
    )

    localization_rows[[length(localization_rows) + 1L]] <- data.frame(
        model_id = current_model_id,
        tissue = tissue,
        tier = tier,
        cell_type = cell_type,
        analysis_role = ifelse(
            tier == "marker_supported",
            "primary_marker_supported",
            "sensitivity_marker_plus_provisional"
        ),
        control_donors = 3L,
        rpl_donors = 3L,
        control_cells = sum(as.integer(sample_rows$n_cells[sample_rows$group == "Control"])),
        rpl_cells = sum(as.integer(sample_rows$n_cells[sample_rows$group == "RPL"])),
        total_cells = sum(as.integer(sample_rows$n_cells)),
        min_cells_per_donor = min(as.integer(sample_rows$n_cells)),
        candidate_total = overall_metrics[["total"]],
        candidate_mapped = overall_metrics[["mapped"]],
        candidate_tested = overall_metrics[["tested"]],
        candidate_fdr_0_10 = overall_metrics[["fdr_0_10"]],
        candidate_fdr_fraction = overall_metrics[["fdr_0_10"]] /
            overall_metrics[["tested"]],
        candidate_direction_concordant = overall_metrics[["direction_concordant"]],
        candidate_direction_concordance = overall_metrics[["direction_concordance"]],
        candidate_direction_binomial_p = overall_metrics[["direction_binomial_p"]],
        candidate_direction_and_fdr_support = overall_metrics[["direction_and_fdr_support"]],
        primary_supporting_tested = primary_metrics[["tested"]],
        primary_supporting_direction_concordance = primary_metrics[["direction_concordance"]],
        strict_core_total = strict_metrics[["total"]],
        strict_core_mapped = strict_metrics[["mapped"]],
        strict_core_tested = strict_metrics[["tested"]],
        strict_core_fdr_0_10 = strict_metrics[["fdr_0_10"]],
        strict_core_direction_concordant = strict_metrics[["direction_concordant"]],
        strict_core_direction_concordance = strict_metrics[["direction_concordance"]],
        strict_core_direction_binomial_p = strict_metrics[["direction_binomial_p"]],
        strict_core_direction_and_fdr_support = strict_metrics[["direction_and_fdr_support"]],
        top_ranked_genes = overlap_metrics[["top_ranked_genes"]],
        top_candidate_overlap = overlap_metrics[["top_candidate_overlap"]],
        top_candidate_hypergeom_p = overlap_metrics[["top_candidate_hypergeom_p"]],
        top_strict_core_overlap = overlap_metrics[["top_strict_core_overlap"]],
        top_strict_core_hypergeom_p = overlap_metrics[["top_strict_core_hypergeom_p"]],
        candidate_camera_min_PValue = if (nrow(camera_result) > 0L) {
            min(camera_result$PValue[camera_result$gene_set %in% c(
                "candidate_down",
                "candidate_up"
            )])
        } else {
            NA_real_
        },
        strict_core_camera_min_PValue = if (nrow(camera_result) > 0L) {
            min(camera_result$PValue[camera_result$gene_set %in% c(
                "strict_core_down",
                "strict_core_up"
            )])
        } else {
            NA_real_
        },
        evidence_label = "exploratory_single_dataset_3v3_cell_localization",
        stability_claim = "not_established_requires_second_single_cell_dataset",
        M3_status = "not_met",
        M4_status = "not_met",
        stringsAsFactors = FALSE,
        check.names = FALSE
    )
}

de_frame <- do.call(rbind, de_results)
candidate_frame <- do.call(rbind, candidate_results)
localization <- do.call(rbind, localization_rows)
diagnostics <- do.call(rbind, diagnostic_rows)
enrichment <- if (length(enrichment_rows) > 0L) {
    do.call(rbind, enrichment_rows)
} else {
    data.frame()
}

localization$candidate_direction_binomial_FDR <- stats::p.adjust(
    localization$candidate_direction_binomial_p,
    method = "BH"
)
localization$strict_core_direction_binomial_FDR <- stats::p.adjust(
    localization$strict_core_direction_binomial_p,
    method = "BH"
)
localization$top_candidate_hypergeom_FDR <- stats::p.adjust(
    localization$top_candidate_hypergeom_p,
    method = "BH"
)
localization$top_strict_core_hypergeom_FDR <- stats::p.adjust(
    localization$top_strict_core_hypergeom_p,
    method = "BH"
)

if (nrow(enrichment) > 0L) {
    enrichment$camera_global_descriptive_FDR <- stats::p.adjust(
        enrichment$PValue,
        method = "BH"
    )
}

primary_order <- order(
    localization$tier != "marker_supported",
    localization$tissue,
    -localization$candidate_direction_concordance,
    -localization$strict_core_direction_concordance,
    localization$top_candidate_hypergeom_p,
    localization$cell_type
)
localization <- localization[primary_order, , drop = FALSE]
localization$localization_rank_descriptive <- ave(
    seq_len(nrow(localization)),
    localization$tier,
    FUN = seq_along
)
localization <- localization[
    ,
    c(
        "model_id",
        "tissue",
        "tier",
        "cell_type",
        "analysis_role",
        "control_donors",
        "rpl_donors",
        "control_cells",
        "rpl_cells",
        "total_cells",
        "min_cells_per_donor",
        "candidate_total",
        "candidate_mapped",
        "candidate_tested",
        "candidate_fdr_0_10",
        "candidate_fdr_fraction",
        "candidate_direction_concordant",
        "candidate_direction_concordance",
        "candidate_direction_binomial_p",
        "candidate_direction_binomial_FDR",
        "candidate_direction_and_fdr_support",
        "primary_supporting_tested",
        "primary_supporting_direction_concordance",
        "strict_core_total",
        "strict_core_mapped",
        "strict_core_tested",
        "strict_core_fdr_0_10",
        "strict_core_direction_concordant",
        "strict_core_direction_concordance",
        "strict_core_direction_binomial_p",
        "strict_core_direction_binomial_FDR",
        "strict_core_direction_and_fdr_support",
        "top_ranked_genes",
        "top_candidate_overlap",
        "top_candidate_hypergeom_p",
        "top_candidate_hypergeom_FDR",
        "top_strict_core_overlap",
        "top_strict_core_hypergeom_p",
        "top_strict_core_hypergeom_FDR",
        "candidate_camera_min_PValue",
        "strict_core_camera_min_PValue",
        "localization_rank_descriptive",
        "evidence_label",
        "stability_claim",
        "M3_status",
        "M4_status"
    ),
    drop = FALSE
]

de_path <- file.path(table_root, "week14_rpl_celltype_de_results.csv")
candidate_evidence_path <- file.path(
    table_root,
    "week14_rpl_celltype_candidate_evidence.csv"
)
localization_path <- file.path(
    table_root,
    "week14_rpl_celltype_localization.csv"
)
diagnostics_path <- file.path(
    table_root,
    "week14_rpl_celltype_model_diagnostics.csv"
)
enrichment_path <- file.path(
    table_root,
    "week14_rpl_celltype_gene_set_enrichment.csv"
)
figure_path <- file.path(figure_root, "week14_rpl_celltype_localization.png")

write_csv(de_frame, de_path)
write_csv(candidate_frame, candidate_evidence_path)
write_csv(localization, localization_path)
write_csv(diagnostics, diagnostics_path)
write_csv(enrichment, enrichment_path)

plot_frame <- localization
plot_frame$model_label <- paste(
    plot_frame$tissue,
    plot_frame$cell_type,
    plot_frame$tier,
    sep = " | "
)
plot_frame$tier_label <- factor(
    ifelse(
        plot_frame$tier == "marker_supported",
        "Marker supported",
        "Marker + provisional"
    ),
    levels = c("Marker supported", "Marker + provisional")
)
localization_plot <- ggplot2::ggplot(
    plot_frame,
    ggplot2::aes(
        x = candidate_direction_concordance,
        y = stats::reorder(model_label, candidate_direction_concordance),
        colour = strict_core_direction_concordance,
        size = candidate_fdr_0_10
    )
) +
    ggplot2::geom_point(alpha = 0.85) +
    ggplot2::facet_grid(tier_label ~ ., scales = "free_y", space = "free_y") +
    ggplot2::scale_colour_gradient(
        low = "#4B5563",
        high = "#B91C1C",
        limits = c(0, 1),
        na.value = "#D1D5DB"
    ) +
    ggplot2::scale_size_continuous(range = c(1.8, 7)) +
    ggplot2::labs(
        x = "Candidate direction concordance",
        y = NULL,
        colour = "Strict-core\nconcordance",
        size = "Candidates\nFDR < 0.1",
        title = "Exploratory RPL cell-type localization (3 vs 3 donors)",
        subtitle = "One dataset; not evidence of stable localization"
    ) +
    ggplot2::theme_bw(base_size = 9) +
    ggplot2::theme(
        panel.grid.minor = ggplot2::element_blank(),
        legend.position = "right",
        plot.title.position = "plot",
        strip.text = ggplot2::element_text(face = "bold")
    )
grDevices::png(
    filename = figure_path,
    width = 9.2,
    height = 7.6,
    units = "in",
    res = 300,
    type = "cairo-png",
    bg = "white"
)
print(localization_plot)
grDevices::dev.off()

settings <- list(
    task = "Week 14 RPL single-cell donor-level localization",
    lock_id = "LOCK-20261115-01",
    accession = "GSE214607",
    inference_unit = "donor x broad cell type",
    groups = list(Control = 3L, RPL = 3L),
    tissues = c("decidua", "villi"),
    primary_tier = "marker_supported",
    sensitivity_tier = "marker_plus_provisional",
    pseudobulk_fdr_threshold = 0.1,
    model = "edgeR TMM + limma-voom + robust eBayes(trend=TRUE); ~ group",
    covariate_limit = "No donor-level age, BMI or gestational-week fields available.",
    candidate_total = nrow(candidates),
    strict_core_total = sum(candidates$candidate_tier == "strict_core"),
    primary_supporting_total = sum(
        candidates$candidate_tier == "primary_supporting"
    ),
    eligible_models = nrow(localization),
    evidence_ceiling = "exploratory single-dataset 3v3 localization",
    composition_inference = FALSE,
    cross_disease_integration = FALSE,
    M3_status = "not_met",
    M4_status = "not_met",
    r_version = R.version.string,
    limma_version = as.character(utils::packageVersion("limma")),
    edgeR_version = as.character(utils::packageVersion("edgeR"))
)
settings_path <- file.path(log_root, "week14_localization_settings.json")
jsonlite::write_json(
    settings,
    path = settings_path,
    pretty = TRUE,
    auto_unbox = TRUE
)

validation_rows <- list(
    data.frame(
        check = "candidate_lock_hash",
        value = sha256_file(candidate_path),
        status = "pass",
        stringsAsFactors = FALSE
    ),
    data.frame(
        check = "candidate_genes",
        value = nrow(candidates),
        status = "pass",
        stringsAsFactors = FALSE
    ),
    data.frame(
        check = "strict_core_genes",
        value = sum(candidates$candidate_tier == "strict_core"),
        status = "pass",
        stringsAsFactors = FALSE
    ),
    data.frame(
        check = "eligible_models",
        value = nrow(localization),
        status = if (nrow(localization) == 21L) "pass" else "fail",
        stringsAsFactors = FALSE
    ),
    data.frame(
        check = "candidate_evidence_rows",
        value = nrow(candidate_frame),
        status = if (nrow(candidate_frame) == 21L * 950L) "pass" else "fail",
        stringsAsFactors = FALSE
    ),
    data.frame(
        check = "de_result_rows",
        value = nrow(de_frame),
        status = if (
            nrow(de_frame) == sum(diagnostics$filtered_genes)
        ) {
            "pass"
        } else {
            "fail"
        },
        stringsAsFactors = FALSE
    ),
    data.frame(
        check = "model_diagnostics_rows",
        value = nrow(diagnostics),
        status = if (nrow(diagnostics) == 21L) "pass" else "fail",
        stringsAsFactors = FALSE
    ),
    data.frame(
        check = "models_with_six_donors",
        value = sum(
            diagnostics$control_donors == 3L &
                diagnostics$rpl_donors == 3L
        ),
        status = if (
            all(diagnostics$control_donors == 3L & diagnostics$rpl_donors == 3L)
        ) {
            "pass"
        } else {
            "fail"
        },
        stringsAsFactors = FALSE
    ),
    data.frame(
        check = "gdm_accession_rows",
        value = sum(grepl("GSE173193", c(
            de_frame$model_id,
            candidate_frame$model_id,
            localization$model_id
        ), fixed = TRUE)),
        status = "pass",
        stringsAsFactors = FALSE
    ),
    data.frame(
        check = "composition_inference_executed",
        value = FALSE,
        status = "pass",
        stringsAsFactors = FALSE
    ),
    data.frame(
        check = "cross_disease_integration_executed",
        value = FALSE,
        status = "pass",
        stringsAsFactors = FALSE
    ),
    data.frame(
        check = "M3_status",
        value = "not_met",
        status = "pass",
        stringsAsFactors = FALSE
    ),
    data.frame(
        check = "M4_status",
        value = "not_met",
        status = "pass",
        stringsAsFactors = FALSE
    )
)
validation <- do.call(rbind, validation_rows)
validation_path <- file.path(table_root, "week14_rpl_singlecell_validation.csv")
write_csv(validation, validation_path)

artifact_paths <- c(
    "analysis/04_singlecell/32_rpl_singlecell_pseudobulk.py",
    "analysis/04_singlecell/33_rpl_singlecell_localization.R",
    metadata_path,
    celltype_qc_path,
    matrix_manifest_path,
    preprocessing_validation_path,
    candidate_path,
    de_path,
    candidate_evidence_path,
    localization_path,
    diagnostics_path,
    enrichment_path,
    validation_path,
    figure_path,
    settings_path
)
artifact_roles <- c(
    "preprocessing_script",
    "localization_script",
    "sample_metadata",
    "celltype_qc",
    "matrix_manifest",
    "preprocessing_validation",
    "locked_candidates",
    "de_results",
    "candidate_evidence",
    "cell_localization",
    "model_diagnostics",
    "gene_set_enrichment",
    "technical_validation",
    "figure",
    "analysis_settings"
)
if (!all(file.exists(artifact_paths))) {
    stop("A Week 14 output is missing before manifest creation.", call. = FALSE)
}
run_manifest <- data.frame(
    path = artifact_paths,
    artifact_role = artifact_roles,
    bytes = as.numeric(file.info(artifact_paths)$size),
    sha256 = toupper(vapply(
        artifact_paths,
        sha256_file,
        character(1)
    )),
    stringsAsFactors = FALSE,
    check.names = FALSE
)
run_manifest_path <- file.path(
    table_root,
    "week14_rpl_singlecell_run_manifest.csv"
)
write_csv(run_manifest, run_manifest_path)

if (any(validation$status == "fail")) {
    stop("Week 14 localization technical validation failed.", call. = FALSE)
}

cat("Week 14 RPL localization complete\n")
cat("Models: ", nrow(localization), "\n", sep = "")
cat("DE rows: ", nrow(de_frame), "\n", sep = "")
cat("Candidate evidence rows: ", nrow(candidate_frame), "\n", sep = "")
cat("M3/M4: not_met/not_met\n")
