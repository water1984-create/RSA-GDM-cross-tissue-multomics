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
        "Run the Week 15 localization script from the RSA_GDM_project root.",
        call. = FALSE
    )
}

metadata_path <- "results/tables/week15_gdm_pseudobulk_sample_metadata.csv"
celltype_qc_path <- "results/tables/week15_gdm_pseudobulk_celltype_qc.csv"
matrix_manifest_path <- "results/tables/week15_gdm_pseudobulk_matrix_manifest.csv"
preprocessing_validation_path <- (
    "results/tables/week15_gdm_preprocessing_validation.csv"
)
candidate_path <- "results/tables/lock_v1/gdm_candidate_genes.csv"
candidate_pathway_path <- (
    "results/tables/lock_v1/gdm_candidate_pathways.csv"
)
pathway_source_path <- "results/tables/gdm_pathways.csv"
bulk_de_path <- "results/tables/gdm_de_results.csv"
lock_manifest_path <- "results/tables/lock_v1/lock_v1_table_manifest.csv"
week8_manifest_path <- "results/tables/week8_run_manifest.csv"

table_root <- "results/tables"
figure_root <- "figures"
log_root <- "results/logs/week15"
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

sha256_text <- function(text) {
    toupper(digest::digest(
        charToRaw(enc2utf8(text)),
        algo = "sha256",
        serialize = FALSE
    ))
}

as_flag <- function(values) {
    !is.na(values) &
        toupper(trimws(as.character(values))) %in% c("TRUE", "T", "1", "YES")
}

model_id <- function(tier, cell_type) {
    paste("placenta", tier, cell_type, sep = "|")
}

metadata <- read_csv_text(metadata_path)
celltype_qc <- read_csv_text(celltype_qc_path)
matrix_manifest <- read_csv_text(matrix_manifest_path)
preprocessing_validation <- read_csv_text(preprocessing_validation_path)
candidates <- read_csv_text(candidate_path)
candidate_pathways <- read_csv_text(candidate_pathway_path)
pathway_source <- read_csv_text(pathway_source_path)
bulk_de <- read_csv_text(bulk_de_path)
lock_manifest <- read_csv_text(lock_manifest_path)
week8_manifest <- read_csv_text(week8_manifest_path)

expected_week8_manifest_sha256 <- (
    "0A3AFBD91CF7951668929A175F338099F9884577D616616E6297917D6090F4EE"
)
if (sha256_file(week8_manifest_path) != expected_week8_manifest_sha256) {
    stop("Signed Week 8 run manifest SHA256 mismatch.", call. = FALSE)
}

lock_row <- function(artifact) {
    rows <- lock_manifest[lock_manifest$artifact == artifact, , drop = FALSE]
    if (nrow(rows) != 1L) {
        stop("Lock-v1 manifest has no unique row for ", artifact, call. = FALSE)
    }
    rows
}
assert_lock_hash <- function(path, artifact) {
    row <- lock_row(artifact)
    if (sha256_file(path) != toupper(row$sha256[[1L]])) {
        stop(path, " does not match LOCK-20261115-01.", call. = FALSE)
    }
    sha256_file(path)
}

candidate_hash <- assert_lock_hash(
    candidate_path,
    "gdm_candidate_genes.csv"
)
candidate_pathway_hash <- assert_lock_hash(
    candidate_pathway_path,
    "gdm_candidate_pathways.csv"
)
pathway_source_hash <- sha256_file(pathway_source_path)
week8_pathway_row <- week8_manifest[
    week8_manifest$item == "gdm_pathways.csv",
    ,
    drop = FALSE
]
if (nrow(week8_pathway_row) != 1L) {
    stop("Week 8 manifest has no unique gdm_pathways.csv row.", call. = FALSE)
}
if (pathway_source_hash != toupper(week8_pathway_row$sha256[[1L]])) {
    stop("gdm_pathways.csv does not match the signed Week 8 output.", call. = FALSE)
}

if (nrow(candidates) != 0L) {
    stop("Week 15 requires the signed GDM candidate gene set to remain empty.", call. = FALSE)
}
if (nrow(candidate_pathways) != 38L) {
    stop("Expected 38 frozen GDM exploratory pathways.", call. = FALSE)
}
required_pathway_columns <- c(
    "candidate_order",
    "pathway",
    "collection",
    "NES",
    "direction",
    "leading_edge_gene_count",
    "leading_edge_sha256"
)
if (!all(required_pathway_columns %in% names(candidate_pathways))) {
    stop("Locked GDM pathway table has an unexpected schema.", call. = FALSE)
}
if (
    !all(
        candidate_pathways$direction %in%
            c("activated_in_GDM", "suppressed_in_GDM")
    )
) {
    stop("Locked GDM pathway table contains an unknown direction.", call. = FALSE)
}

source_match <- match(candidate_pathways$pathway, pathway_source$pathway)
if (anyNA(source_match) || anyDuplicated(pathway_source$pathway) != 0L) {
    stop("Cannot uniquely resolve all frozen pathways in gdm_pathways.csv.", call. = FALSE)
}
candidate_pathways$leading_edge_genes <- pathway_source$leading_edge_genes[
    source_match
]
candidate_pathways$source_direction <- pathway_source$direction[source_match]
if (any(candidate_pathways$source_direction != candidate_pathways$direction)) {
    stop("A frozen GDM pathway direction differs from its signed source.", call. = FALSE)
}

leading_edge_split <- strsplit(
    candidate_pathways$leading_edge_genes,
    ";",
    fixed = TRUE
)
leading_edge_counts <- vapply(leading_edge_split, function(values) {
    sum(nzchar(trimws(values)))
}, integer(1))
leading_edge_hashes <- vapply(
    candidate_pathways$leading_edge_genes,
    sha256_text,
    character(1)
)
if (
    any(leading_edge_counts != candidate_pathways$leading_edge_gene_count) ||
        any(
            leading_edge_hashes !=
                toupper(candidate_pathways$leading_edge_sha256)
        )
) {
    stop("Frozen GDM leading-edge genes failed count or SHA256 verification.", call. = FALSE)
}
leading_edge_sets <- lapply(leading_edge_split, function(values) {
    unique(trimws(values[nzchar(trimws(values))]))
})
names(leading_edge_sets) <- candidate_pathways$pathway
expected_camera_direction <- ifelse(
    candidate_pathways$direction == "activated_in_GDM",
    "Up",
    "Down"
)

bulk_de_required <- c("gene_symbol", "log2FC")
if (!all(bulk_de_required %in% names(bulk_de))) {
    stop("Signed GDM bulk discovery table has an unexpected schema.", call. = FALSE)
}
if (anyDuplicated(bulk_de$gene_symbol) != 0L) {
    stop("Signed GDM bulk discovery table contains duplicate symbols.", call. = FALSE)
}

failure_rows <- preprocessing_validation[
    preprocessing_validation$status == "fail",
    ,
    drop = FALSE
]
if (nrow(failure_rows) != 0L) {
    stop("Week 15 preprocessing validation contains failures.", call. = FALSE)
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
    stop("Week 15 milestone restrictions are not preserved.", call. = FALSE)
}

expected_models <- celltype_qc[as_flag(celltype_qc$eligible_for_model), , drop = FALSE]
if (nrow(expected_models) == 0L) {
    stop("No eligible Week 15 GDM cell-type models.", call. = FALSE)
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

run_camera <- function(voom_object, design, contrast, leading_edge_sets) {
    gene_universe <- rownames(voom_object)
    indices <- lapply(leading_edge_sets, function(values) {
        which(gene_universe %in% values)
    })
    mapped_counts <- vapply(indices, length, integer(1))
    testable <- indices[mapped_counts >= 3L]
    full_result <- data.frame(
        pathway = names(leading_edge_sets),
        NGenes = NA_integer_,
        Correlation = NA_real_,
        Direction = NA_character_,
        PValue = NA_real_,
        FDR = NA_real_,
        stringsAsFactors = FALSE,
        check.names = FALSE
    )
    if (length(testable) > 0L) {
        result <- limma::camera(
            voom_object,
            index = testable,
            design = design,
            contrast = contrast,
            sort = FALSE,
            inter.gene.cor = 0.01
        )
        if (!"Correlation" %in% names(result)) {
            result$Correlation <- NA_real_
        }
        result$pathway <- rownames(result)
        rownames(result) <- NULL
        result_index <- match(full_result$pathway, result$pathway)
        tested <- !is.na(result_index)
        full_result$NGenes[tested] <- result$NGenes[result_index[tested]]
        full_result$Correlation[tested] <- (
            result$Correlation[result_index[tested]]
        )
        full_result$Direction[tested] <- (
            as.character(result$Direction[result_index[tested]])
        )
        full_result$PValue[tested] <- result$PValue[result_index[tested]]
        full_result$FDR[tested] <- result$FDR[result_index[tested]]
    }
    list(result = full_result, mapped_counts = mapped_counts)
}

de_results <- list()
pathway_rows <- list()
localization_rows <- list()
diagnostic_rows <- list()

for (model_index in seq_len(nrow(expected_models))) {
    model <- expected_models[model_index, , drop = FALSE]
    tier <- model$tier[[1L]]
    cell_type <- model$cell_type[[1L]]
    current_model_id <- model_id(tier, cell_type)
    cat("[", model_index, "/", nrow(expected_models), "] ", current_model_id, "\n", sep = "")

    sample_rows <- metadata[
        metadata$tier == tier &
            metadata$cell_type == cell_type,
        ,
        drop = FALSE
    ]
    donor_order <- c("C1", "C2", "G1", "G2")
    sample_rows <- sample_rows[
        match(donor_order, sample_rows$donor_id),
        ,
        drop = FALSE
    ]
    if (
        nrow(sample_rows) != 4L ||
            anyNA(sample_rows$donor_id) ||
            !identical(sample_rows$donor_id, donor_order) ||
            sum(sample_rows$group == "Control") != 2L ||
            sum(sample_rows$group == "GDM") != 2L ||
            any(!as_flag(sample_rows$eligible))
    ) {
        stop(current_model_id, ": invalid 2/2 donor-level mapping.", call. = FALSE)
    }

    manifest_row <- matrix_manifest[
        matrix_manifest$tier == tier,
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

    group <- factor(sample_rows$group, levels = c("Control", "GDM"))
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
    contrast <- limma::makeContrasts(GDM - Control, levels = design)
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

    bulk_index <- match(table_result$gene_symbol, bulk_de$gene_symbol)
    common <- !is.na(bulk_index)
    bulk_spearman <- if (sum(common) >= 3L) {
        stats::cor(
            table_result$logFC[common],
            bulk_de$log2FC[bulk_index[common]],
            method = "spearman",
            use = "complete.obs"
        )
    } else {
        NA_real_
    }
    bulk_direction_concordance <- if (sum(common) > 0L) {
        mean(
            sign(table_result$logFC[common]) ==
                sign(bulk_de$log2FC[bulk_index[common]])
        )
    } else {
        NA_real_
    }

    all_effects <- table_result[
        ,
        c("gene_symbol", "logFC", "AveExpr", "t", "P.Value", "adj.P.Val", "B"),
        drop = FALSE
    ]
    all_effects$model_id <- current_model_id
    all_effects$tissue <- "placenta"
    all_effects$tier <- tier
    all_effects$cell_type <- cell_type
    all_effects$bulk_gdm_log2FC <- bulk_de$log2FC[bulk_index]
    all_effects$direction_in_GDM <- ifelse(
        all_effects$logFC > 0,
        "up_in_GDM",
        "down_in_GDM"
    )
    all_effects$bulk_direction_concordant <- ifelse(
        is.na(all_effects$bulk_gdm_log2FC),
        NA,
        sign(all_effects$logFC) == sign(all_effects$bulk_gdm_log2FC)
    )
    all_effects$inference_status <- "descriptive_2v2_no_stable_inference"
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
            "direction_in_GDM",
            "bulk_gdm_log2FC",
            "bulk_direction_concordant",
            "inference_status"
        ),
        drop = FALSE
    ]
    de_results[[length(de_results) + 1L]] <- all_effects

    camera_output <- run_camera(
        voom_object,
        design,
        contrast,
        leading_edge_sets
    )
    camera_result <- camera_output$result
    mapped_counts <- camera_output$mapped_counts
    if (nrow(camera_result) > 0L) {
        camera_result$model_id <- current_model_id
        camera_result$tissue <- "placenta"
        camera_result$tier <- tier
        camera_result$cell_type <- cell_type
        metadata_index <- match(camera_result$pathway, candidate_pathways$pathway)
        camera_result$candidate_order <- candidate_pathways$candidate_order[
            metadata_index
        ]
        camera_result$collection <- candidate_pathways$collection[metadata_index]
        camera_result$frozen_direction <- candidate_pathways$direction[metadata_index]
        camera_result$bulk_gdm_NES <- candidate_pathways$NES[metadata_index]
        camera_result$mapped_leading_edge_genes <- mapped_counts[
            match(camera_result$pathway, names(mapped_counts))
        ]
        camera_result$expected_camera_direction <- expected_camera_direction[
            metadata_index
        ]
        camera_result$direction_concordant <- ifelse(
            is.na(camera_result$Direction),
            NA,
            as.character(camera_result$Direction) ==
                camera_result$expected_camera_direction
        )
        camera_result$evidence_status <- ifelse(
            is.na(camera_result$PValue),
            "not_testable_lt3_mapped_leading_edge_genes",
            "exploratory_2v2_only_no_stable_support"
        )
        camera_result <- camera_result[
            order(camera_result$candidate_order),
            c(
                "model_id",
                "tissue",
                "tier",
                "cell_type",
                "candidate_order",
                "pathway",
                "collection",
                "NGenes",
                "mapped_leading_edge_genes",
                "Correlation",
                "Direction",
                "expected_camera_direction",
                "direction_concordant",
                "PValue",
                "FDR",
                "frozen_direction",
                "bulk_gdm_NES",
                "evidence_status"
            ),
            drop = FALSE
        ]
        pathway_rows[[length(pathway_rows) + 1L]] <- camera_result
    }

    library_sizes <- y$samples$lib.size * y$samples$norm.factors
    diagnostic_rows[[length(diagnostic_rows) + 1L]] <- data.frame(
        model_id = current_model_id,
        tissue = "placenta",
        tier = tier,
        cell_type = cell_type,
        control_donors = 2L,
        gdm_donors = 2L,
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
        bulk_all_gene_spearman = bulk_spearman,
        bulk_all_gene_direction_concordance = bulk_direction_concordance,
        inference_status = "descriptive_2v2_no_stable_inference",
        stringsAsFactors = FALSE,
        check.names = FALSE
    )
}

de_frame <- do.call(rbind, de_results)
pathway_frame <- do.call(rbind, pathway_rows)
diagnostics <- do.call(rbind, diagnostic_rows)

pathway_frame$camera_model_FDR <- ave(
    pathway_frame$PValue,
    pathway_frame$model_id,
    FUN = function(values) stats::p.adjust(values, method = "BH")
)
pathway_frame$camera_cross_model_FDR <- stats::p.adjust(
    pathway_frame$PValue,
    method = "BH"
)

for (model_index in seq_len(nrow(expected_models))) {
    tier <- expected_models$tier[[model_index]]
    cell_type <- expected_models$cell_type[[model_index]]
    current_model_id <- model_id(tier, cell_type)
    model_pathways <- pathway_frame[
        pathway_frame$model_id == current_model_id,
        ,
        drop = FALSE
    ]
    testable_pathways <- model_pathways[
        !is.na(model_pathways$PValue),
        ,
        drop = FALSE
    ]
    model_de <- de_frame[
        de_frame$model_id == current_model_id,
        ,
        drop = FALSE
    ]
    model_diagnostic <- diagnostics[
        diagnostics$model_id == current_model_id,
        ,
        drop = FALSE
    ]
    sample_rows <- metadata[
        metadata$tier == tier & metadata$cell_type == cell_type,
        ,
        drop = FALSE
    ]
    localization_rows[[length(localization_rows) + 1L]] <- data.frame(
        model_id = current_model_id,
        tissue = "placenta",
        tier = tier,
        cell_type = cell_type,
        analysis_role = ifelse(
            tier == "marker_supported",
            "primary_marker_supported",
            "sensitivity_marker_plus_provisional"
        ),
        control_donors = 2L,
        gdm_donors = 2L,
        control_cells = sum(
            as.integer(sample_rows$n_cells[sample_rows$group == "Control"])
        ),
        gdm_cells = sum(
            as.integer(sample_rows$n_cells[sample_rows$group == "GDM"])
        ),
        total_cells = sum(as.integer(sample_rows$n_cells)),
        min_cells_per_donor = min(as.integer(sample_rows$n_cells)),
        frozen_candidate_genes = nrow(candidates),
        frozen_pathways = nrow(candidate_pathways),
        pathways_tested = nrow(testable_pathways),
        pathways_not_testable = sum(is.na(model_pathways$PValue)),
        pathway_direction_concordant = sum(
            testable_pathways$direction_concordant,
            na.rm = TRUE
        ),
        pathway_direction_concordance = if (nrow(testable_pathways) > 0L) {
            mean(testable_pathways$direction_concordant, na.rm = TRUE)
        } else {
            NA_real_
        },
        pathways_camera_FDR_0_10 = sum(
            testable_pathways$camera_model_FDR < 0.1,
            na.rm = TRUE
        ),
        genes_nominal_P_0_05 = sum(model_de$P.Value < 0.05, na.rm = TRUE),
        genes_FDR_0_10 = sum(model_de$adj.P.Val < 0.1, na.rm = TRUE),
        bulk_all_gene_spearman = model_diagnostic$bulk_all_gene_spearman[[1L]],
        bulk_all_gene_direction_concordance = (
            model_diagnostic$bulk_all_gene_direction_concordance[[1L]]
        ),
        residual_df = model_diagnostic$residual_df[[1L]],
        group_assignments = 6L,
        minimum_one_sided_permutation_P = 1 / 6,
        minimum_two_sided_permutation_P = 2 / 6,
        evidence_label = "exploratory_single_dataset_2v2_cell_program_positioning",
        stable_localization = FALSE,
        stability_claim = "not_established_requires_independent_single_cell_or_deconvolution",
        M3_status = "not_met",
        M4_status = "not_met",
        stringsAsFactors = FALSE,
        check.names = FALSE
    )
}

localization <- do.call(rbind, localization_rows)
localization <- localization[
    order(
        localization$tier != "marker_supported",
        -localization$pathway_direction_concordance,
        localization$cell_type
    ),
    ,
    drop = FALSE
]
localization$localization_rank_descriptive <- ave(
    seq_len(nrow(localization)),
    localization$tier,
    FUN = seq_along
)

pathway_summary <- data.frame(
    pathway = candidate_pathways$pathway,
    collection = candidate_pathways$collection,
    frozen_direction = candidate_pathways$direction,
    bulk_gdm_NES = candidate_pathways$NES,
    stringsAsFactors = FALSE,
    check.names = FALSE
)
pathway_summary$models_tested <- as.integer(
    tapply(
        !is.na(pathway_frame$PValue),
        pathway_frame$pathway,
        sum
    )[pathway_summary$pathway]
)
pathway_summary$direction_concordant_models <- as.integer(
    tapply(
        !is.na(pathway_frame$direction_concordant) &
            pathway_frame$direction_concordant,
        pathway_frame$pathway,
        sum
    )[pathway_summary$pathway]
)
pathway_summary$camera_FDR_0_10_models <- as.integer(
    tapply(
        !is.na(pathway_frame$camera_model_FDR) &
            pathway_frame$camera_model_FDR < 0.1,
        pathway_frame$pathway,
        sum
    )[pathway_summary$pathway]
)
pathway_summary$camera_cross_model_FDR <- as.numeric(
    tapply(
        pathway_frame$camera_cross_model_FDR,
        pathway_frame$pathway,
        min
    )[pathway_summary$pathway]
)
pathway_summary$mapped_leading_edge_genes <- as.numeric(
    tapply(
        pathway_frame$mapped_leading_edge_genes,
        pathway_frame$pathway,
        stats::median
    )[pathway_summary$pathway]
)
pathway_summary <- pathway_summary[
    ,
    c(
        "pathway",
        "collection",
        "frozen_direction",
        "bulk_gdm_NES",
        "models_tested",
        "direction_concordant_models",
        "camera_FDR_0_10_models",
        "mapped_leading_edge_genes",
        "camera_cross_model_FDR"
    ),
    drop = FALSE
]
pathway_summary$stable_program_localization <- FALSE
pathway_summary$evidence_status <- "exploratory_2v2_only_no_stable_support"
pathway_summary <- pathway_summary[
    order(
        -pathway_summary$direction_concordant_models,
        pathway_summary$camera_cross_model_FDR,
        pathway_summary$pathway
    ),
    ,
    drop = FALSE
]

de_path <- file.path(table_root, "week15_gdm_celltype_de_results.csv")
pathway_path <- file.path(table_root, "week15_gdm_pathway_localization.csv")
localization_path <- file.path(table_root, "week15_gdm_celltype_localization.csv")
diagnostics_path <- file.path(table_root, "week15_gdm_celltype_model_diagnostics.csv")
pathway_summary_path <- file.path(table_root, "week15_gdm_pathway_summary.csv")
figure_path <- file.path(figure_root, "week15_gdm_cell_program_positioning.png")

write_csv(de_frame, de_path)
write_csv(pathway_frame, pathway_path)
write_csv(localization, localization_path)
write_csv(diagnostics, diagnostics_path)
write_csv(pathway_summary, pathway_summary_path)

plot_frame <- localization
plot_frame$model_label <- paste(plot_frame$cell_type, plot_frame$tier, sep = " | ")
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
        x = pathway_direction_concordance,
        y = stats::reorder(model_label, pathway_direction_concordance),
        colour = pathways_camera_FDR_0_10,
        size = pathways_tested
    )
) +
    ggplot2::geom_point(alpha = 0.85) +
    ggplot2::facet_grid(tier_label ~ ., scales = "free_y", space = "free_y") +
    ggplot2::scale_colour_gradient(
        low = "#4B5563",
        high = "#B91C1C",
        limits = c(0, 38)
    ) +
    ggplot2::scale_size_continuous(range = c(2.5, 6)) +
    ggplot2::labs(
        x = "Frozen-program direction concordance",
        y = NULL,
        colour = "Programs with\ncamera FDR < 0.1",
        size = "Programs tested",
        title = "Exploratory GDM placenta cell-program positioning (2 vs 2 donors)",
        subtitle = "One dataset; descriptive only, not stable localization"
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
    height = 6.6,
    units = "in",
    res = 300,
    type = "cairo-png",
    bg = "white"
)
print(localization_plot)
grDevices::dev.off()

settings <- list(
    task = "Week 15 GDM placenta single-cell exploratory localization",
    lock_id = "LOCK-20261115-01",
    accession = "GSE173193",
    inference_unit = "donor x broad cell type",
    groups = list(Control = 2L, GDM = 2L),
    tissue = "placenta",
    primary_tier = "marker_supported",
    sensitivity_tier = "marker_plus_provisional",
    pseudobulk_fdr_threshold = 0.1,
    model = "edgeR TMM + limma-voom + robust eBayes(trend=TRUE); ~ group",
    covariate_limit = "No donor-level age, BMI or gestational-week fields available.",
    gdm_candidate_genes = nrow(candidates),
    gdm_frozen_pathways = nrow(candidate_pathways),
    leading_edge_integrity = "38/38 count and SHA256 verified",
    eligible_models = nrow(localization),
    primary_models = sum(localization$tier == "marker_supported"),
    sensitivity_models = sum(localization$tier == "marker_plus_provisional"),
    possible_group_assignments = 6L,
    minimum_one_sided_permutation_P = 1 / 6,
    minimum_two_sided_permutation_P = 2 / 6,
    evidence_ceiling = "exploratory single-dataset 2v2 cell-program positioning",
    stable_localization = FALSE,
    gse212309_analysis = FALSE,
    composition_inference = FALSE,
    cross_disease_integration = FALSE,
    M3_status = "not_met",
    M4_status = "not_met",
    r_version = R.version.string,
    limma_version = as.character(utils::packageVersion("limma")),
    edgeR_version = as.character(utils::packageVersion("edgeR"))
)
settings_path <- file.path(log_root, "week15_localization_settings.json")
jsonlite::write_json(
    settings,
    path = settings_path,
    pretty = TRUE,
    auto_unbox = TRUE
)

validation_rows <- list(
    data.frame(
        check = "week8_manifest_hash",
        value = sha256_file(week8_manifest_path),
        status = "pass",
        stringsAsFactors = FALSE
    ),
    data.frame(
        check = "gdm_candidate_gene_lock_hash",
        value = candidate_hash,
        status = "pass",
        stringsAsFactors = FALSE
    ),
    data.frame(
        check = "gdm_candidate_pathway_lock_hash",
        value = candidate_pathway_hash,
        status = "pass",
        stringsAsFactors = FALSE
    ),
    data.frame(
        check = "gdm_pathway_source_hash",
        value = pathway_source_hash,
        status = "pass",
        stringsAsFactors = FALSE
    ),
    data.frame(
        check = "gdm_candidate_genes",
        value = nrow(candidates),
        status = if (nrow(candidates) == 0L) "pass" else "fail",
        stringsAsFactors = FALSE
    ),
    data.frame(
        check = "frozen_pathways",
        value = nrow(candidate_pathways),
        status = if (nrow(candidate_pathways) == 38L) "pass" else "fail",
        stringsAsFactors = FALSE
    ),
    data.frame(
        check = "leading_edge_hash_matches",
        value = sum(
            leading_edge_hashes == toupper(candidate_pathways$leading_edge_sha256)
        ),
        status = if (
            all(
                leading_edge_hashes ==
                    toupper(candidate_pathways$leading_edge_sha256)
            )
        ) {
            "pass"
        } else {
            "fail"
        },
        stringsAsFactors = FALSE
    ),
    data.frame(
        check = "eligible_models",
        value = nrow(localization),
        status = if (nrow(localization) == 10L) "pass" else "fail",
        stringsAsFactors = FALSE
    ),
    data.frame(
        check = "primary_models",
        value = sum(localization$tier == "marker_supported"),
        status = if (
            sum(localization$tier == "marker_supported") == 5L
        ) {
            "pass"
        } else {
            "fail"
        },
        stringsAsFactors = FALSE
    ),
    data.frame(
        check = "sensitivity_models",
        value = sum(localization$tier == "marker_plus_provisional"),
        status = if (
            sum(localization$tier == "marker_plus_provisional") == 5L
        ) {
            "pass"
        } else {
            "fail"
        },
        stringsAsFactors = FALSE
    ),
    data.frame(
        check = "models_with_two_control_and_two_gdm_donors",
        value = sum(
            diagnostics$control_donors == 2L &
                diagnostics$gdm_donors == 2L
        ),
        status = if (
            all(
                diagnostics$control_donors == 2L &
                    diagnostics$gdm_donors == 2L
            )
        ) {
            "pass"
        } else {
            "fail"
        },
        stringsAsFactors = FALSE
    ),
    data.frame(
        check = "pathway_localization_rows",
        value = nrow(pathway_frame),
        status = if (nrow(pathway_frame) == 10L * 38L) "pass" else "fail",
        stringsAsFactors = FALSE
    ),
    data.frame(
        check = "gse214607_rows_in_week15_outputs",
        value = sum(grepl(
            "GSE214607",
            c(de_frame$model_id, pathway_frame$model_id, localization$model_id),
            fixed = TRUE
        )),
        status = if (
            sum(grepl(
                "GSE214607",
                c(de_frame$model_id, pathway_frame$model_id, localization$model_id),
                fixed = TRUE
            )) == 0L
        ) {
            "pass"
        } else {
            "fail"
        },
        stringsAsFactors = FALSE
    ),
    data.frame(
        check = "bulk_expression_matrix_used",
        value = FALSE,
        status = "pass",
        stringsAsFactors = FALSE
    ),
    data.frame(
        check = "gse212309_analysis_executed",
        value = FALSE,
        status = "pass",
        stringsAsFactors = FALSE
    ),
    data.frame(
        check = "stable_localization",
        value = FALSE,
        status = if (!any(localization$stable_localization)) "pass" else "fail",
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
validation_path <- file.path(
    table_root,
    "week15_gdm_singlecell_validation.csv"
)
write_csv(validation, validation_path)

artifact_paths <- c(
    "analysis/04_singlecell/37_gdm_singlecell_pseudobulk.py",
    "analysis/04_singlecell/38_gdm_singlecell_localization.R",
    metadata_path,
    celltype_qc_path,
    matrix_manifest_path,
    preprocessing_validation_path,
    candidate_path,
    candidate_pathway_path,
    pathway_source_path,
    bulk_de_path,
    de_path,
    pathway_path,
    localization_path,
    diagnostics_path,
    pathway_summary_path,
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
    "locked_empty_candidate_genes",
    "locked_exploratory_pathways",
    "signed_week8_pathway_source",
    "signed_week8_bulk_de_effects",
    "de_results",
    "pathway_localization",
    "cell_localization",
    "model_diagnostics",
    "pathway_summary",
    "technical_validation",
    "figure",
    "analysis_settings"
)
if (!all(file.exists(artifact_paths))) {
    stop("A Week 15 output is missing before manifest creation.", call. = FALSE)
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
    "week15_gdm_singlecell_run_manifest.csv"
)
write_csv(run_manifest, run_manifest_path)

if (any(validation$status == "fail")) {
    stop("Week 15 localization technical validation failed.", call. = FALSE)
}

cat("Week 15 GDM placenta localization complete\n")
cat("Models: ", nrow(localization), "\n", sep = "")
cat("DE rows: ", nrow(de_frame), "\n", sep = "")
cat("Pathway localization rows: ", nrow(pathway_frame), "\n", sep = "")
cat("Stable localization: FALSE\n")
cat("M3/M4: not_met/not_met\n")
