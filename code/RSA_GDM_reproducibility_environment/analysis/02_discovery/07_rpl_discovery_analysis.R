#!/usr/bin/env Rscript

suppressPackageStartupMessages({
    library(limma)
    library(fgsea)
    library(WGCNA)
    library(ggplot2)
    library(ggrepel)
    library(matrixStats)
})

options(stringsAsFactors = FALSE)

project_root <- normalizePath(getwd(), mustWork = TRUE)
if (!file.exists(file.path(project_root, "data_manifest.csv"))) {
    stop("Run this script from the RSA_GDM_project root directory.")
}

seed <- 20261115L
set.seed(seed)

input_matrix <- file.path(
    "data", "processed", "qc", "GSE165004_gene_filtered_qc_matrix.tsv.gz"
)
platform_file <- file.path(
    "data", "raw", "GSE165004", "GPL16699_platform_full.txt"
)
sample_map_file <- file.path("data", "metadata", "rpl_sample_map.csv")
msigdb_dir <- file.path(
    "data", "raw", "reference", "msigdb", "2023.2.Hs"
)
gmt_files <- c(
    Hallmark = file.path(msigdb_dir, "h.all.v2023.2.Hs.symbols.gmt"),
    KEGG_legacy = file.path(
        msigdb_dir, "c2.cp.kegg_legacy.v2023.2.Hs.symbols.gmt"
    ),
    GO_BP = file.path(msigdb_dir, "c5.go.bp.v2023.2.Hs.symbols.gmt")
)

results_dir <- file.path("results", "tables")
figures_dir <- "figures"
processed_dir <- file.path("data", "processed", "discovery")
for (directory in c(results_dir, figures_dir, processed_dir)) {
    if (!dir.exists(directory)) {
        dir.create(directory, recursive = TRUE)
    }
}

required_inputs <- c(
    input_matrix, platform_file, sample_map_file, unname(gmt_files)
)
missing_inputs <- required_inputs[!file.exists(required_inputs)]
if (length(missing_inputs) > 0L) {
    stop("Missing required inputs: ", paste(missing_inputs, collapse = ", "))
}

assert_true <- function(condition, message) {
    if (!isTRUE(condition)) {
        stop(message, call. = FALSE)
    }
}

write_table <- function(data, path, row.names = FALSE) {
    write.csv(
        data,
        file = path,
        row.names = row.names,
        na = "",
        fileEncoding = "UTF-8"
    )
}

read_gmt <- function(path) {
    lines <- readLines(path, warn = FALSE)
    lines <- lines[nzchar(lines)]
    gene_sets <- lapply(lines, function(line) {
        fields <- strsplit(line, "\t", fixed = TRUE)[[1]]
        unique(fields[-1][nzchar(fields[-1])])
    })
    names(gene_sets) <- vapply(
        strsplit(lines, "\t", fixed = TRUE),
        function(fields) fields[[1]],
        character(1)
    )
    gene_sets
}

read_platform_table <- function(path) {
    lines <- readLines(path, warn = FALSE)
    begin <- which(lines == "!platform_table_begin")
    end <- which(lines == "!platform_table_end")
    assert_true(
        length(begin) == 1L && length(end) == 1L && end > begin + 1L,
        "GPL16699 platform table markers are missing or malformed."
    )
    read.delim(
        text = lines[(begin + 1L):(end - 1L)],
        sep = "\t",
        quote = "",
        comment.char = "",
        check.names = FALSE,
        stringsAsFactors = FALSE
    )
}

hash_sha256 <- function(path) {
    digest::digest(file = path, algo = "sha256")
}

package_version_or_na <- function(package) {
    if (requireNamespace(package, quietly = TRUE)) {
        as.character(packageVersion(package))
    } else {
        NA_character_
    }
}

message("Reading and validating the locked GSE165004 primary input...")
sample_map <- read.csv(
    sample_map_file,
    check.names = FALSE,
    stringsAsFactors = FALSE
)
primary_map <- sample_map[
    sample_map$dataset_accession == "GSE165004" &
        sample_map$analysis_group %in% c("Control", "RPL"),
    ,
    drop = FALSE
]
assert_true(nrow(primary_map) == 48L, "Expected exactly 48 Control/RPL samples.")
group_counts <- table(primary_map$analysis_group)
assert_true(
    identical(as.integer(group_counts[c("Control", "RPL")]), c(24L, 24L)),
    "Expected 24 Control and 24 RPL samples."
)
primary_gsms <- primary_map$gsm_id
assert_true(
    !anyDuplicated(primary_gsms),
    "Primary sample map contains duplicated GSM identifiers."
)

feature_matrix <- read.delim(
    gzfile(input_matrix),
    check.names = FALSE,
    row.names = 1,
    stringsAsFactors = FALSE
)
assert_true(
    ncol(feature_matrix) == 72L,
    "The QC matrix should contain 72 GSM columns before UIF exclusion."
)
assert_true(
    all(primary_gsms %in% colnames(feature_matrix)),
    "Primary sample map GSMs are not all present in the expression matrix."
)
uif_gsms <- sample_map$gsm_id[
    sample_map$dataset_accession == "GSE165004" &
        sample_map$analysis_group == "UIF"
]
assert_true(length(uif_gsms) == 24L, "Expected 24 UIF samples to remain excluded.")
assert_true(
    !any(primary_gsms %in% uif_gsms),
    "A UIF sample was accidentally included in the primary comparison."
)

primary_expr <- as.matrix(feature_matrix[, primary_gsms, drop = FALSE])
storage.mode(primary_expr) <- "double"
assert_true(
    all(is.finite(primary_expr)),
    "Primary expression matrix contains non-finite values."
)
assert_true(
    identical(rownames(primary_expr), rownames(feature_matrix)),
    "Primary expression row order changed unexpectedly."
)

message("Mapping Agilent feature numbers to unique gene symbols...")
platform <- read_platform_table(platform_file)
required_platform_columns <- c(
    "ID", "CONTROL_TYPE", "GENE_SYMBOL", "GENE_NAME", "ENSEMBL_ID"
)
assert_true(
    all(required_platform_columns %in% colnames(platform)),
    "GPL16699 annotation lacks required columns."
)
platform$ID <- as.character(platform$ID)
assert_true(
    !anyDuplicated(platform$ID),
    "GPL16699 annotation contains duplicated feature IDs."
)
feature_ids <- rownames(primary_expr)
assert_true(
    setequal(feature_ids, platform$ID),
    "GPL16699 feature IDs do not match the expression matrix."
)
platform <- platform[match(feature_ids, platform$ID), , drop = FALSE]

symbol <- toupper(trimws(platform$GENE_SYMBOL))
valid_symbol <- !is.na(symbol) &
    nzchar(symbol) &
    !symbol %in% c("---", "NA", "NULL", "N/A")
non_control <- toupper(trimws(platform$CONTROL_TYPE)) == "FALSE"
usable_feature <- non_control & valid_symbol
assert_true(
    sum(usable_feature) >= 30000L,
    "Too few annotated non-control features passed the mapping rule."
)

feature_stats <- data.frame(
    feature_id = feature_ids,
    gene_symbol = symbol,
    gene_name = platform$GENE_NAME,
    ensembl_id = platform$ENSEMBL_ID,
    chromosomal_location = platform$CHROMOSOMAL_LOCATION,
    control_type = platform$CONTROL_TYPE,
    usable_feature = usable_feature,
    mean_expression = rowMeans(primary_expr),
    sd_expression = rowSds(primary_expr),
    iqr_expression = apply(primary_expr, 1L, IQR),
    stringsAsFactors = FALSE,
    check.names = FALSE
)
selected_pool <- feature_stats[usable_feature, , drop = FALSE]
selection_order <- order(
    selected_pool$gene_symbol,
    -selected_pool$iqr_expression,
    -selected_pool$mean_expression,
    selected_pool$feature_id,
    method = "radix"
)
selected_pool <- selected_pool[selection_order, , drop = FALSE]
selected_pool <- selected_pool[
    !duplicated(selected_pool$gene_symbol),
    ,
    drop = FALSE
]
assert_true(
    !anyDuplicated(selected_pool$gene_symbol),
    "Gene symbol collapse did not yield unique gene symbols."
)

annotated_feature_counts <- table(
    feature_stats$gene_symbol[usable_feature]
)
collapse_audit <- data.frame(
    gene_symbol = selected_pool$gene_symbol,
    gene_name = selected_pool$gene_name,
    ensembl_id = selected_pool$ensembl_id,
    chromosomal_location = selected_pool$chromosomal_location,
    selected_feature = selected_pool$feature_id,
    n_annotated_features = as.integer(
        table(feature_stats$gene_symbol[usable_feature])[
            selected_pool$gene_symbol
        ]
    ),
    selected_mean_expression = selected_pool$mean_expression,
    selected_sd_expression = selected_pool$sd_expression,
    selected_iqr_expression = selected_pool$iqr_expression,
    stringsAsFactors = FALSE,
    check.names = FALSE
)
write_table(
    collapse_audit,
    file.path(results_dir, "rpl_gene_collapse_audit.csv")
)

gene_expr <- primary_expr[selected_pool$feature_id, , drop = FALSE]
rownames(gene_expr) <- selected_pool$gene_symbol
assert_true(
    !anyDuplicated(rownames(gene_expr)),
    "Gene-level expression matrix contains duplicated row names."
)
assert_true(
    all(is.finite(gene_expr)),
    "Gene-level expression matrix contains non-finite values."
)

primary_manifest <- primary_map[, c(
    "gsm_id", "source_subject_id", "analysis_group", "tissue",
    "cycle_phase", "age_years", "bmi", "library_or_array_batch"
)]
primary_manifest$model_role <- "RPL discovery"
primary_manifest$included_in_primary_model <- TRUE
primary_manifest$covariates_available <- "group only"
write_table(
    primary_manifest,
    file.path(results_dir, "rpl_primary_sample_manifest.csv")
)

mapping_summary <- data.frame(
    metric = c(
        "platform_features",
        "non_control_features",
        "non_control_valid_symbol_features",
        "unique_gene_symbols",
        "multi_feature_gene_symbols",
        "features_removed_by_collapse",
        "uif_samples_excluded",
        "primary_samples",
        "control_samples",
        "rpl_samples"
    ),
    value = c(
        nrow(feature_stats),
        sum(non_control),
        sum(usable_feature),
        nrow(gene_expr),
        sum(annotated_feature_counts > 1L),
        sum(usable_feature) - nrow(gene_expr),
        length(uif_gsms),
        length(primary_gsms),
        unname(group_counts["Control"]),
        unname(group_counts["RPL"])
    ),
    stringsAsFactors = FALSE
)
write_table(
    mapping_summary,
    file.path(results_dir, "rpl_gene_mapping_summary.csv")
)

gene_matrix_path <- file.path(
    processed_dir, "GSE165004_rpl_primary_gene_matrix.tsv.gz"
)
gene_matrix_output <- data.frame(
    gene_symbol = rownames(gene_expr),
    gene_expr,
    check.names = FALSE
)
con <- gzfile(gene_matrix_path, "w")
write.table(
    gene_matrix_output,
    file = con,
    sep = "\t",
    quote = FALSE,
    row.names = FALSE,
    col.names = TRUE
)
close(con)

message("Fitting the prespecified limma robust empirical-Bayes model...")
group <- factor(
    primary_map$analysis_group,
    levels = c("Control", "RPL")
)
assert_true(
    identical(as.integer(table(group)[c("Control", "RPL")]), c(24L, 24L)),
    "Group factor does not contain the locked 24/24 design."
)
design <- model.matrix(~ group)
colnames(design) <- sub("^group", "", colnames(design))
colnames(design)[colnames(design) == "(Intercept)"] <- "Intercept"
assert_true(
    "RPL" %in% colnames(design),
    "The RPL coefficient is missing from the design matrix."
)

fit <- lmFit(gene_expr, design)
fit <- eBayes(fit, trend = TRUE, robust = TRUE)
de_table <- topTable(
    fit,
    coef = "RPL",
    number = Inf,
    sort.by = "none",
    adjust.method = "BH",
    confint = TRUE
)
assert_true(
    identical(rownames(de_table), rownames(gene_expr)),
    "Differential-expression table changed the gene order."
)

posterior_se <- fit$stdev.unscaled[, "RPL"] * sqrt(fit$s2.post)
df_total <- fit$df.prior + fit$df.residual
if (length(df_total) == 1L) {
    df_total <- rep(df_total, nrow(gene_expr))
}
ci_half_width <- qt(0.975, df = df_total) * posterior_se

de_results <- data.frame(
    gene_symbol = rownames(de_table),
    base_mean = de_table$AveExpr,
    log2FC = de_table$logFC,
    SE = posterior_se,
    t = de_table$t,
    p_value = de_table$P.Value,
    FDR = de_table$adj.P.Val,
    ci95_low = de_table$logFC - ci_half_width,
    ci95_high = de_table$logFC + ci_half_width,
    B = de_table$B,
    df_total = df_total,
    stringsAsFactors = FALSE,
    check.names = FALSE
)
annotation_match <- match(de_results$gene_symbol, selected_pool$gene_symbol)
de_results$gene_name <- selected_pool$gene_name[annotation_match]
de_results$ensembl_id <- selected_pool$ensembl_id[annotation_match]
de_results$chromosomal_location <- (
    selected_pool$chromosomal_location[annotation_match]
)
de_results$direction <- ifelse(
    de_results$log2FC > 0,
    "up_in_RPL",
    ifelse(de_results$log2FC < 0, "down_in_RPL", "no_direction")
)
de_results$significant_main <- (
    is.finite(de_results$FDR) &
        de_results$FDR < 0.05 &
        abs(de_results$log2FC) >= 0.5
)
de_results$significant_sensitivity <- (
    is.finite(de_results$FDR) &
        de_results$FDR < 0.05 &
        abs(de_results$log2FC) >= 1.0
)
de_results <- de_results[order(
    de_results$FDR,
    -abs(de_results$log2FC),
    de_results$gene_symbol
), , drop = FALSE]
rownames(de_results) <- NULL
write_table(
    de_results,
    file.path(results_dir, "rpl_de_results.csv")
)

de_summary <- data.frame(
    metric = c(
        "primary_samples",
        "control_samples",
        "rpl_samples",
        "uif_samples_excluded",
        "genes_tested",
        "model",
        "moderation",
        "tested_covariates",
        "main_FDR_threshold",
        "main_abs_log2FC_threshold",
        "sensitivity_abs_log2FC_threshold",
        "main_significant_total",
        "main_significant_up_in_RPL",
        "main_significant_down_in_RPL",
        "sensitivity_significant_total",
        "sensitivity_significant_up_in_RPL",
        "sensitivity_significant_down_in_RPL"
    ),
    value = c(
        nrow(primary_map),
        sum(group == "Control"),
        sum(group == "RPL"),
        length(uif_gsms),
        nrow(de_results),
        "limma lmFit; RPL - Control",
        "robust empirical Bayes with intensity trend",
        "group only; age, BMI, exact cycle day and processing batch unavailable",
        "0.05",
        "0.5",
        "1.0",
        sum(de_results$significant_main),
        sum(de_results$significant_main & de_results$log2FC > 0),
        sum(de_results$significant_main & de_results$log2FC < 0),
        sum(de_results$significant_sensitivity),
        sum(de_results$significant_sensitivity & de_results$log2FC > 0),
        sum(de_results$significant_sensitivity & de_results$log2FC < 0)
    ),
    stringsAsFactors = FALSE
)
write_table(
    de_summary,
    file.path(results_dir, "rpl_de_summary.csv")
)

message("Creating differential-expression figures...")
volcano_df <- de_results
volcano_df$status <- ifelse(
    volcano_df$significant_sensitivity,
    "FDR<0.05 and |log2FC|>=1",
    ifelse(
        volcano_df$significant_main,
        "FDR<0.05 and |log2FC|>=0.5",
        "Not main-significant"
    )
)
volcano_df$minus_log10_fdr <- -log10(pmax(volcano_df$FDR, .Machine$double.xmin))
label_candidates <- volcano_df[volcano_df$significant_main, , drop = FALSE]
if (nrow(label_candidates) > 0L) {
    label_candidates <- label_candidates[order(
        label_candidates$FDR,
        -abs(label_candidates$log2FC)
    ), , drop = FALSE]
    label_candidates <- head(label_candidates, 15L)
} else {
    label_candidates <- head(
        volcano_df[order(volcano_df$FDR, -abs(volcano_df$log2FC)), ],
        10L
    )
}
volcano_plot <- ggplot(
    volcano_df,
    aes(x = log2FC, y = minus_log10_fdr, color = status)
) +
    geom_point(alpha = 0.55, size = 1.1) +
    geom_vline(xintercept = c(-0.5, 0.5), linetype = "dashed", color = "grey45") +
    geom_hline(
        yintercept = -log10(0.05),
        linetype = "dashed",
        color = "grey45"
    ) +
    geom_text_repel(
        data = label_candidates,
        aes(label = gene_symbol),
        size = 2.8,
        max.overlaps = Inf,
        min.segment.length = 0
    ) +
    scale_color_manual(values = c(
        "FDR<0.05 and |log2FC|>=1" = "#B2182B",
        "FDR<0.05 and |log2FC|>=0.5" = "#EF8A62",
        "Not main-significant" = "grey70"
    )) +
    labs(
        x = "log2 fold change (RPL - Control)",
        y = "-log10(FDR)",
        color = NULL,
        title = "RPL endometrial differential expression",
        subtitle = "GSE165004; 24 Control and 24 RPL; limma robust empirical Bayes"
    ) +
    theme_classic(base_size = 10) +
    theme(
        legend.position = "bottom",
        legend.text = element_text(size = 8),
        plot.title = element_text(face = "bold")
    )
ggsave(
    file.path(figures_dir, "rpl_de_volcano.png"),
    volcano_plot,
    width = 7.2,
    height = 5.8,
    dpi = 300,
    device = grDevices::png,
    bg = "white"
)

ma_df <- de_results
ma_plot <- ggplot(ma_df, aes(x = base_mean, y = log2FC)) +
    geom_point(
        aes(color = significant_main),
        alpha = 0.45,
        size = 0.9
    ) +
    geom_hline(yintercept = 0, color = "black", linewidth = 0.4) +
    scale_color_manual(
        values = c("TRUE" = "#B2182B", "FALSE" = "grey70"),
        labels = c("TRUE" = "Main significant", "FALSE" = "Other")
    ) +
    labs(
        x = "Mean log2 expression",
        y = "log2 fold change (RPL - Control)",
        color = NULL,
        title = "RPL endometrial MA plot"
    ) +
    theme_classic(base_size = 10) +
    theme(legend.position = "bottom")
ggsave(
    file.path(figures_dir, "rpl_de_ma.png"),
    ma_plot,
    width = 6.4,
    height = 5.2,
    dpi = 300,
    device = grDevices::png,
    bg = "white"
)

message("Running collection-specific GSEA for Hallmark, KEGG and GO:BP...")
gene_sets <- lapply(gmt_files, read_gmt)
names(gene_sets) <- names(gmt_files)
rank_stats <- de_results$t
names(rank_stats) <- de_results$gene_symbol
rank_stats <- rank_stats[is.finite(rank_stats)]
rank_stats <- sort(rank_stats, decreasing = TRUE)

gsea_results <- vector("list", length(gene_sets))
names(gsea_results) <- names(gene_sets)
for (collection in names(gene_sets)) {
    message("  GSEA collection: ", collection)
    set.seed(seed)
    result <- fgsea(
        pathways = gene_sets[[collection]],
        stats = rank_stats,
        minSize = 15L,
        maxSize = 500L,
        eps = 0,
        nPermSimple = 10000L,
        nproc = 1L
    )
    result <- as.data.frame(result)
    if (nrow(result) == 0L) {
        result <- data.frame(
            pathway = character(),
            pval = numeric(),
            padj = numeric(),
            log2err = numeric(),
            ES = numeric(),
            NES = numeric(),
            size = integer(),
            leadingEdge = I(list())
        )
    }
    result$collection <- collection
    result$padj_collection <- p.adjust(result$pval, method = "BH")
    result$significant_collection <- is.finite(result$padj_collection) &
        result$padj_collection < 0.05
    result$direction <- ifelse(
        result$NES > 0,
        "activated_in_RPL",
        "suppressed_in_RPL"
    )
    if ("leadingEdge" %in% colnames(result)) {
        result$leading_edge_genes <- vapply(
            result$leadingEdge,
            function(x) paste(x, collapse = ";"),
            character(1)
        )
        result$leadingEdge <- NULL
    } else {
        result$leading_edge_genes <- ""
    }
    result <- result[order(
        result$padj_collection,
        -abs(result$NES),
        result$pathway
    ), , drop = FALSE]
    gsea_results[[collection]] <- result
}
pathway_results <- do.call(rbind, gsea_results)
rownames(pathway_results) <- NULL
write_table(
    pathway_results,
    file.path(results_dir, "rpl_pathways.csv")
)
write_table(
    pathway_results[pathway_results$significant_collection, , drop = FALSE],
    file.path(results_dir, "rpl_pathways_significant.csv")
)

pathway_plot_df <- do.call(rbind, lapply(gsea_results, function(result) {
    result <- result[order(result$padj_collection, -abs(result$NES)), ]
    significant_result <- result[result$significant_collection, , drop = FALSE]
    if (nrow(significant_result) > 0L) {
        head(significant_result, 6L)
    } else {
        head(result, 6L)
    }
}))
if (nrow(pathway_plot_df) > 0L) {
    pathway_plot_df$label <- paste0(
        pathway_plot_df$collection,
        ": ",
        pathway_plot_df$pathway
    )
    pathway_plot_df$label <- ifelse(
        nchar(pathway_plot_df$label) > 85L,
        paste0(substr(pathway_plot_df$label, 1L, 82L), "..."),
        pathway_plot_df$label
    )
    pathway_plot_df$minus_log10_padj <- -log10(
        pmax(pathway_plot_df$padj_collection, .Machine$double.xmin)
    )
    pathway_plot <- ggplot(
        pathway_plot_df,
        aes(
            x = NES,
            y = reorder(label, NES),
            color = NES,
            size = minus_log10_padj
        )
    ) +
        geom_point(alpha = 0.9) +
        scale_color_gradient2(
            low = "#2166AC",
            mid = "grey75",
            high = "#B2182B",
            midpoint = 0
        ) +
        scale_size_continuous(range = c(1.8, 5.2)) +
        labs(
            x = "Normalized enrichment score (RPL vs Control)",
            y = NULL,
            color = "NES",
            size = "-log10(FDR)",
            title = "RPL endometrial pathway enrichment",
            subtitle = "Collection-specific BH correction; top six terms per collection"
        ) +
        theme_classic(base_size = 9) +
        theme(
            plot.title = element_text(face = "bold"),
            axis.text.y = element_text(size = 7.5)
        )
    ggsave(
        file.path(figures_dir, "rpl_pathways.png"),
        pathway_plot,
        width = 9.8,
        height = 7.2,
        dpi = 300,
        device = grDevices::png,
        bg = "white"
    )
}

message("Running exploratory signed WGCNA on the 8,000 most variable genes...")
wgcna_status <- "not_started"
wgcna_error <- NA_character_
module_table <- data.frame()
module_gene_table <- data.frame()
module_pathway_table <- data.frame()
soft_threshold_table <- data.frame()
wgcna_parameters <- data.frame(
    parameter = c(
        "top_variable_genes",
        "network_type",
        "tom_type",
        "min_module_size",
        "deep_split",
        "merge_cut_height",
        "max_block_size",
        "trait_permutations",
        "stability_bootstrap_iterations",
        "scale_free_r2_target"
    ),
    value = c(
        "8000",
        "signed",
        "signed",
        "30",
        "2",
        "0.25",
        "5000",
        "10000",
        "200",
        "0.80"
    ),
    stringsAsFactors = FALSE
)

tryCatch({
    gene_variance <- rowVars(gene_expr)
    names(gene_variance) <- rownames(gene_expr)
    top_genes <- names(sort(gene_variance, decreasing = TRUE))[
        seq_len(min(8000L, length(gene_variance)))
    ]
    dat_expr <- t(gene_expr[top_genes, , drop = FALSE])
    gsg <- goodSamplesGenes(dat_expr, verbose = 0)
    if (!gsg$allOK) {
        dat_expr <- dat_expr[gsg$goodSamples, gsg$goodGenes, drop = FALSE]
    }
    assert_true(
        nrow(dat_expr) == 48L,
        "WGCNA sample filtering unexpectedly removed a primary sample."
    )

    powers <- c(1:10, seq(12, 20, by = 2))
    sft <- pickSoftThreshold(
        dat_expr,
        powerVector = powers,
        networkType = "signed",
        verbose = 0
    )
    soft_threshold_table <- as.data.frame(sft$fitIndices)
    soft_threshold_table$scale_free_target <- 0.80
    eligible <- soft_threshold_table[
        soft_threshold_table$SFT.R.sq >= 0.80 &
            soft_threshold_table$mean.k. <= 100,
        ,
        drop = FALSE
    ]
    if (nrow(eligible) > 0L) {
        soft_power <- min(eligible$Power)
        scale_free_criterion_met <- TRUE
        soft_power_reason <- "minimum power with R2>=0.80 and mean connectivity<=100"
    } else {
        soft_power <- 12L
        scale_free_criterion_met <- FALSE
        soft_power_reason <- "fallback 12; no tested power met R2>=0.80 without excessive connectivity"
    }
    soft_threshold_table$selected_power <- soft_threshold_table$Power == soft_power
    soft_threshold_table$scale_free_criterion_met <- scale_free_criterion_met
    write_table(
        soft_threshold_table,
        file.path(results_dir, "rpl_wgcna_soft_thresholds.csv")
    )

    png(
        file.path(figures_dir, "rpl_wgcna_soft_threshold.png"),
        width = 2400,
        height = 1200,
        res = 300
    )
    par(mfrow = c(1, 2), mar = c(4.2, 4.2, 2.5, 1))
    plot(
        soft_threshold_table$Power,
        soft_threshold_table$SFT.R.sq,
        type = "n",
        xlab = "Soft-threshold power",
        ylab = "Scale-free topology R^2",
        main = "Scale-free topology fit"
    )
    abline(h = 0.80, col = "#B2182B", lty = 2)
    points(
        soft_threshold_table$Power,
        soft_threshold_table$SFT.R.sq,
        pch = 19,
        col = "#2166AC"
    )
    abline(v = soft_power, col = "#B2182B", lty = 3)
    plot(
        soft_threshold_table$Power,
        soft_threshold_table$mean.k.,
        type = "n",
        xlab = "Soft-threshold power",
        ylab = "Mean connectivity",
        main = "Network connectivity"
    )
    points(
        soft_threshold_table$Power,
        soft_threshold_table$mean.k.,
        pch = 19,
        col = "#2166AC"
    )
    abline(v = soft_power, col = "#B2182B", lty = 3)
    dev.off()

    network <- blockwiseModules(
        dat_expr,
        power = soft_power,
        networkType = "signed",
        TOMType = "signed",
        corType = "pearson",
        minModuleSize = 30L,
        deepSplit = 2L,
        pamRespectsDendro = FALSE,
        mergeCutHeight = 0.25,
        numericLabels = TRUE,
        saveTOMs = FALSE,
        maxBlockSize = 5000L,
        randomSeed = seed,
        verbose = 2
    )
    module_labels <- network$colors
    names(module_labels) <- colnames(dat_expr)
    module_colors <- labels2colors(module_labels)
    names(module_colors) <- names(module_labels)

    module_eigengenes <- moduleEigengenes(dat_expr, module_labels)$eigengenes
    module_eigengenes <- orderMEs(module_eigengenes)
    rpl_status <- as.numeric(group == "RPL")

    non_grey_labels <- sort(unique(module_labels[module_labels != 0L]))
    if (length(non_grey_labels) > 0L) {
        me_names <- paste0("ME", non_grey_labels)
        me_names <- me_names[me_names %in% colnames(module_eigengenes)]
        module_sizes <- table(module_labels)

        observed_r <- as.numeric(cor(
            module_eigengenes[, me_names, drop = FALSE],
            rpl_status,
            use = "pairwise.complete.obs"
        ))
        pearson_p <- as.numeric(corPvalueStudent(
            observed_r,
            nSamples = nrow(dat_expr)
        ))

        n_permutations <- 10000L
        set.seed(seed)
        permutation_r <- matrix(
            NA_real_,
            nrow = length(me_names),
            ncol = n_permutations
        )
        for (permutation_index in seq_len(n_permutations)) {
            permutation_r[, permutation_index] <- as.numeric(cor(
                module_eigengenes[, me_names, drop = FALSE],
                sample(rpl_status),
                use = "pairwise.complete.obs"
            ))
        }
        permutation_p <- vapply(seq_along(me_names), function(index) {
            (sum(
                abs(permutation_r[index, ]) >=
                    abs(observed_r[index]) - 1e-12
            ) + 1) / (n_permutations + 1)
        }, numeric(1))

        n_bootstrap <- 200L
        set.seed(seed + 1L)
        control_indices <- which(group == "Control")
        rpl_indices <- which(group == "RPL")
        stability_cor <- matrix(
            NA_real_,
            nrow = n_bootstrap,
            ncol = length(me_names)
        )
        for (bootstrap_index in seq_len(n_bootstrap)) {
            sampled_indices <- c(
                sample(control_indices, length(control_indices), replace = TRUE),
                sample(rpl_indices, length(rpl_indices), replace = TRUE)
            )
            boot_me <- moduleEigengenes(
                dat_expr[sampled_indices, , drop = FALSE],
                module_labels
            )$eigengenes
            common_me <- intersect(me_names, colnames(boot_me))
            for (me in common_me) {
                stability_cor[bootstrap_index, match(me, me_names)] <- cor(
                    module_eigengenes[sampled_indices, me],
                    boot_me[, me],
                    use = "pairwise.complete.obs"
                )
            }
        }

        module_table <- data.frame(
            module = me_names,
            numeric_label = non_grey_labels,
            module_color = labels2colors(non_grey_labels),
            module_size = as.integer(module_sizes[as.character(non_grey_labels)]),
            rpl_eigengene_r = observed_r,
            pearson_p = pearson_p,
            pearson_fdr = p.adjust(pearson_p, method = "BH"),
            permutation_p = permutation_p,
            permutation_fdr = p.adjust(permutation_p, method = "BH"),
            stability_median_r = apply(
                stability_cor, 2L, median, na.rm = TRUE
            ),
            stability_q05_r = apply(
                stability_cor, 2L, quantile, probs = 0.05, na.rm = TRUE
            ),
            stability_fraction_r_ge_0.8 = colMeans(
                stability_cor >= 0.80,
                na.rm = TRUE
            ),
            stringsAsFactors = FALSE,
            check.names = FALSE
        )
        module_table$stable_eigengene <- (
            module_table$stability_q05_r >= 0.80 &
                module_table$stability_fraction_r_ge_0.8 >= 0.90
        )
        module_table$candidate_module <- (
            module_table$pearson_fdr < 0.10 &
                module_table$permutation_fdr < 0.10 &
                abs(module_table$rpl_eigengene_r) >= 0.30 &
                module_table$module_size >= 30L
        )
        module_table <- module_table[order(
            module_table$pearson_fdr,
            -abs(module_table$rpl_eigengene_r)
        ), , drop = FALSE]
        write_table(
            module_table,
            file.path(results_dir, "rpl_wgcna_modules.csv")
        )

        adjacency_matrix <- adjacency(
            dat_expr,
            power = soft_power,
            type = "signed"
        )
        connectivity <- intramodularConnectivity(
            adjacency_matrix,
            module_labels,
            scaleByMax = TRUE
        )
        rm(adjacency_matrix)
        invisible(gc())
        kme_result <- corAndPvalue(dat_expr, module_eigengenes)
        kme <- kme_result$cor
        gene_me_names <- paste0("ME", module_labels)
        me_column_index <- match(gene_me_names, colnames(kme))
        gene_kme <- kme[cbind(seq_len(nrow(kme)), me_column_index)]
        module_gene_table <- data.frame(
            gene_symbol = colnames(dat_expr),
            module = gene_me_names,
            module_numeric_label = module_labels,
            module_color = module_colors[colnames(dat_expr)],
            k_total = connectivity$kTotal,
            k_within = connectivity$kWithin,
            k_out = connectivity$kOut,
            kME = gene_kme,
            stringsAsFactors = FALSE,
            check.names = FALSE
        )
        module_gene_table$hub_score <- (
            pmax(module_gene_table$k_within, 0) *
                abs(module_gene_table$kME)
        )
        module_gene_table$hub_rank_within_module <- NA_integer_
        for (module in unique(module_gene_table$module)) {
            rows <- which(module_gene_table$module == module)
            ordered_rows <- rows[order(
                -module_gene_table$hub_score[rows],
                -module_gene_table$k_within[rows]
            )]
            module_gene_table$hub_rank_within_module[ordered_rows] <- seq_along(
                ordered_rows
            )
        }
        module_gene_table <- module_gene_table[order(
            module_gene_table$module_numeric_label,
            module_gene_table$hub_rank_within_module
        ), , drop = FALSE]
        write_table(
            module_gene_table,
            file.path(results_dir, "rpl_wgcna_module_genes.csv")
        )

        png(
            file.path(figures_dir, "rpl_wgcna_dendrogram.png"),
            width = 2400,
            height = max(1200, 550 * length(network$dendrograms)),
            res = 300
        )
        par(mfrow = c(length(network$dendrograms), 1), mar = c(3.5, 4, 2, 1))
        for (block_index in seq_along(network$dendrograms)) {
            block_genes <- network$blockGenes[[block_index]]
            plotDendroAndColors(
                network$dendrograms[[block_index]],
                module_colors[block_genes],
                groupLabels = "Module",
                dendroLabels = FALSE,
                hang = 0.03,
                addGuide = TRUE,
                guideHang = 0.05,
                main = paste0("Gene dendrogram, block ", block_index)
            )
        }
        dev.off()

        trait_heatmap_df <- data.frame(
            module = module_table$module,
            module_size = module_table$module_size,
            r = module_table$rpl_eigengene_r,
            label = paste0(
                module_table$module,
                " (",
                module_table$module_color,
                ", n=",
                module_table$module_size,
                ")"
            )
        )
        module_trait_plot <- ggplot(
            trait_heatmap_df,
            aes(x = "RPL status", y = reorder(label, r), fill = r)
        ) +
            geom_tile(color = "white", linewidth = 0.8) +
            geom_text(aes(label = sprintf("%.2f", r)), size = 3) +
            scale_fill_gradient2(
                low = "#2166AC",
                mid = "white",
                high = "#B2182B",
                midpoint = 0,
                limits = c(-1, 1)
            ) +
            labs(
                x = NULL,
                y = NULL,
                fill = "Pearson r",
                title = "Module eigengene association with RPL"
            ) +
            theme_minimal(base_size = 9) +
            theme(
                panel.grid = element_blank(),
                plot.title = element_text(face = "bold")
            )
        ggsave(
            file.path(figures_dir, "rpl_wgcna_module_trait.png"),
            module_trait_plot,
            width = 5.8,
            height = max(4.0, 0.34 * nrow(module_table) + 1.6),
            dpi = 300,
            device = grDevices::png,
            bg = "white"
        )

        module_pathway_list <- list()
        universe <- colnames(dat_expr)
        for (module in module_table$module) {
            module_genes <- module_gene_table$gene_symbol[
                module_gene_table$module == module
            ]
            for (collection in names(gene_sets)) {
                ora_result <- tryCatch(
                    fora(
                        pathways = gene_sets[[collection]],
                        genes = module_genes,
                        universe = universe,
                        minSize = 10L,
                        maxSize = 500L
                    ),
                    error = function(e) data.frame()
                )
                if (nrow(ora_result) == 0L) {
                    next
                }
                ora_result <- as.data.frame(ora_result)
                ora_result <- ora_result[
                    !is.na(ora_result$overlap) & ora_result$overlap >= 3L,
                    ,
                    drop = FALSE
                ]
                if (nrow(ora_result) == 0L) {
                    next
                }
                ora_result$module <- module
                ora_result$collection <- collection
                ora_result$module_size <- length(module_genes)
                ora_result$padj_module_collection <- p.adjust(
                    ora_result$pval,
                    method = "BH"
                )
                if ("overlapGenes" %in% colnames(ora_result)) {
                    ora_result$overlap_genes <- vapply(
                        ora_result$overlapGenes,
                        function(x) paste(x, collapse = ";"),
                        character(1)
                    )
                    ora_result$overlapGenes <- NULL
                } else {
                    ora_result$overlap_genes <- ""
                }
                module_pathway_list[[paste(module, collection)]] <- ora_result
            }
        }
        if (length(module_pathway_list) > 0L) {
            module_pathway_table <- do.call(rbind, module_pathway_list)
            module_pathway_table <- module_pathway_table[order(
                module_pathway_table$module,
                module_pathway_table$collection,
                module_pathway_table$pval
            ), , drop = FALSE]
            rownames(module_pathway_table) <- NULL
            write_table(
                module_pathway_table,
                file.path(results_dir, "rpl_modules_pathways.csv")
            )
            write_table(
                module_pathway_table[
                    module_pathway_table$padj_module_collection < 0.10,
                    ,
                    drop = FALSE
                ],
                file.path(
                    results_dir, "rpl_modules_pathways_significant.csv"
                )
            )

            plot_rows <- list()
            for (module in unique(module_pathway_table$module)) {
                module_rows <- module_pathway_table[
                    module_pathway_table$module == module,
                    ,
                    drop = FALSE
                ]
                module_rows <- module_rows[order(
                    module_rows$padj_module_collection,
                    module_rows$pval
                ), , drop = FALSE]
                plot_rows[[module]] <- head(module_rows, 3L)
            }
            plot_df <- do.call(rbind, plot_rows)
            if (nrow(plot_df) > 0L) {
                plot_df$label <- paste0(
                    plot_df$module, ": ", plot_df$pathway
                )
                plot_df$label <- ifelse(
                    nchar(plot_df$label) > 80L,
                    paste0(substr(plot_df$label, 1L, 77L), "..."),
                    plot_df$label
                )
                plot_df$minus_log10_padj <- -log10(
                    pmax(plot_df$padj_module_collection, .Machine$double.xmin)
                )
                module_pathway_plot <- ggplot(
                    plot_df,
                    aes(
                        x = minus_log10_padj,
                        y = reorder(label, minus_log10_padj),
                        size = overlap,
                        color = collection
                    )
                ) +
                    geom_point(alpha = 0.9) +
                    labs(
                        x = "-log10(module and collection-specific BH FDR)",
                        y = NULL,
                        size = "Overlap genes",
                        color = "Collection",
                        title = "Pathway overlap of WGCNA modules"
                    ) +
                    theme_classic(base_size = 9) +
                    theme(
                        axis.text.y = element_text(size = 7.5),
                        plot.title = element_text(face = "bold")
                    )
                ggsave(
                    file.path(figures_dir, "rpl_modules_pathways.png"),
                    module_pathway_plot,
                    width = 9.4,
                    height = max(5.0, 0.26 * nrow(plot_df) + 2.0),
                    dpi = 300,
                    device = grDevices::png,
                    bg = "white"
                )
            }
        }
    }
    wgcna_status <- "completed"
}, error = function(error) {
    wgcna_status <<- "failed"
    wgcna_error <<- conditionMessage(error)
    message("WGCNA failed: ", wgcna_error)
})

if (!nrow(module_gene_table)) {
    module_gene_table <- data.frame(
        gene_symbol = character(),
        module = character(),
        module_numeric_label = integer(),
        module_color = character(),
        k_total = numeric(),
        k_within = numeric(),
        k_out = numeric(),
        kME = numeric(),
        hub_score = numeric(),
        hub_rank_within_module = integer()
    )
}
if (!nrow(module_table)) {
    module_table <- data.frame(
        module = character(),
        numeric_label = integer(),
        module_color = character(),
        module_size = integer(),
        rpl_eigengene_r = numeric(),
        pearson_p = numeric(),
        pearson_fdr = numeric(),
        permutation_p = numeric(),
        permutation_fdr = numeric(),
        stability_median_r = numeric(),
        stability_q05_r = numeric(),
        stability_fraction_r_ge_0.8 = numeric(),
        stable_eigengene = logical(),
        candidate_module = logical()
    )
}
if (!nrow(module_pathway_table)) {
    module_pathway_table <- data.frame(
        pathway = character(),
        pval = numeric(),
        padj = numeric(),
        overlap = integer(),
        size = integer(),
        overlap_genes = character(),
        module = character(),
        collection = character(),
        module_size = integer(),
        padj_module_collection = numeric()
    )
    write_table(
        module_pathway_table,
        file.path(results_dir, "rpl_modules_pathways.csv")
    )
}

de_results$wgcna_module <- module_gene_table$module[
    match(de_results$gene_symbol, module_gene_table$gene_symbol)
]
de_results$wgcna_module_color <- module_gene_table$module_color[
    match(de_results$gene_symbol, module_gene_table$gene_symbol)
]
candidate_module_names <- if (nrow(module_table) > 0L) {
    module_table$module[module_table$candidate_module]
} else {
    character()
}
de_results$in_candidate_module <- (
    !is.na(de_results$wgcna_module) &
        de_results$wgcna_module %in% candidate_module_names
)
write_table(
    de_results,
    file.path(results_dir, "rpl_de_results.csv")
)
write_table(
    de_results[de_results$significant_main, , drop = FALSE],
    file.path(results_dir, "rpl_de_main_significant.csv")
)
write_table(
    de_results[de_results$significant_sensitivity, , drop = FALSE],
    file.path(results_dir, "rpl_de_sensitivity_significant.csv")
)

shortlist <- de_results[de_results$significant_main, , drop = FALSE]
shortlist$evidence_stage <- "discovery_only_not_external_locked"
shortlist <- shortlist[order(
    shortlist$FDR,
    -abs(shortlist$log2FC)
), , drop = FALSE]
write_table(
    shortlist,
    file.path(results_dir, "rpl_discovery_candidate_shortlist.csv")
)

wgcna_summary <- data.frame(
    metric = c(
        "wgcna_status",
        "wgcna_error",
        "genes_entered_wgcna",
        "soft_power",
        "scale_free_criterion_met",
        "modules_non_grey",
        "candidate_modules",
        "stable_eigengene_modules"
    ),
    value = c(
        wgcna_status,
        ifelse(is.na(wgcna_error), "", wgcna_error),
        if (exists("dat_expr")) ncol(dat_expr) else 0,
        if (exists("soft_power")) soft_power else NA,
        if (exists("scale_free_criterion_met")) {
            scale_free_criterion_met
        } else {
            NA
        },
        nrow(module_table),
        sum(module_table$candidate_module),
        sum(module_table$stable_eigengene)
    ),
    stringsAsFactors = FALSE
)
write_table(
    wgcna_summary,
    file.path(results_dir, "rpl_wgcna_summary.csv")
)

message("Writing the reproducible run manifest...")
manifest_rows <- list()
add_manifest_row <- function(category, item, path = "", value = "", hash = "") {
    manifest_rows[[length(manifest_rows) + 1L]] <<- data.frame(
        category = category,
        item = item,
        path = path,
        value = as.character(value),
        sha256 = hash,
        stringsAsFactors = FALSE
    )
}

for (input_path in required_inputs) {
    add_manifest_row(
        "input",
        basename(input_path),
        input_path,
        file.info(input_path)$size,
        hash_sha256(input_path)
    )
}
add_manifest_row("software", "R", value = R.version.string)
for (package in c(
    "limma", "fgsea", "WGCNA", "ggplot2", "ggrepel",
    "matrixStats", "digest", "org.Hs.eg.db"
)) {
    add_manifest_row(
        "software",
        package,
        value = package_version_or_na(package)
    )
}
add_manifest_row("parameter", "seed", value = seed)
add_manifest_row("parameter", "contrast", value = "RPL - Control")
add_manifest_row("parameter", "main_FDR", value = "0.05")
add_manifest_row("parameter", "main_abs_log2FC", value = "0.5")
add_manifest_row("parameter", "sensitivity_abs_log2FC", value = "1.0")
add_manifest_row("parameter", "fgsea_minSize", value = "15")
add_manifest_row("parameter", "fgsea_maxSize", value = "500")
add_manifest_row("parameter", "fgsea_nPermSimple", value = "10000")
for (row_index in seq_len(nrow(wgcna_parameters))) {
    add_manifest_row(
        "parameter",
        wgcna_parameters$parameter[row_index],
        value = wgcna_parameters$value[row_index]
    )
}

output_paths <- c(
    file.path(results_dir, "rpl_gene_mapping_summary.csv"),
    file.path(results_dir, "rpl_gene_collapse_audit.csv"),
    file.path(results_dir, "rpl_primary_sample_manifest.csv"),
    file.path(results_dir, "rpl_de_results.csv"),
    file.path(results_dir, "rpl_de_main_significant.csv"),
    file.path(results_dir, "rpl_de_sensitivity_significant.csv"),
    file.path(results_dir, "rpl_de_summary.csv"),
    file.path(results_dir, "rpl_pathways.csv"),
    file.path(results_dir, "rpl_pathways_significant.csv"),
    file.path(results_dir, "rpl_wgcna_soft_thresholds.csv"),
    file.path(results_dir, "rpl_wgcna_modules.csv"),
    file.path(results_dir, "rpl_wgcna_module_genes.csv"),
    file.path(results_dir, "rpl_modules_pathways.csv"),
    file.path(results_dir, "rpl_modules_pathways_significant.csv"),
    file.path(results_dir, "rpl_wgcna_summary.csv"),
    file.path(results_dir, "rpl_discovery_candidate_shortlist.csv"),
    file.path(figures_dir, "rpl_de_volcano.png"),
    file.path(figures_dir, "rpl_de_ma.png"),
    file.path(figures_dir, "rpl_pathways.png"),
    file.path(figures_dir, "rpl_wgcna_soft_threshold.png"),
    file.path(figures_dir, "rpl_wgcna_dendrogram.png"),
    file.path(figures_dir, "rpl_wgcna_module_trait.png"),
    file.path(figures_dir, "rpl_modules_pathways.png"),
    gene_matrix_path
)
for (output_path in output_paths[file.exists(output_paths)]) {
    add_manifest_row(
        "output",
        basename(output_path),
        output_path,
        file.info(output_path)$size,
        hash_sha256(output_path)
    )
}
run_manifest <- do.call(rbind, manifest_rows)
write_table(
    run_manifest,
    file.path(results_dir, "week5_run_manifest.csv")
)

message("Week 5 RPL discovery analysis completed.")
message("DE genes at main threshold: ", sum(de_results$significant_main))
message("DE genes at sensitivity threshold: ", sum(de_results$significant_sensitivity))
message("WGCNA status: ", wgcna_status)
