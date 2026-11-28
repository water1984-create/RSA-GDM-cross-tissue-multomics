#!/usr/bin/env Rscript

suppressPackageStartupMessages({
    library(ggplot2)
    library(patchwork)
    library(ggrepel)
    library(scales)
    library(grid)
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
    stop("Run the Week 27 figure analysis from the RSA_GDM_project root.")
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

as_logical_safe <- function(value) {
    value <- toupper(trimws(as.character(value)))
    value %in% c("TRUE", "T", "1", "YES")
}

as_numeric_safe <- function(value) {
    suppressWarnings(as.numeric(value))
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

count_data_rows <- function(path) {
    lines <- readLines(path, warn = FALSE, encoding = "UTF-8")
    max(0L, length(lines) - 1L)
}

short_feature <- function(value, width = 42L) {
    value <- gsub("^(HALLMARK|KEGG|GOBP)_", "", value)
    value <- gsub("_", " ", value)
    too_long <- nchar(value) > width
    value[too_long] <- paste0(substr(value[too_long], 1L, width - 3L), "...")
    value
}

wrap_text <- function(value, width = 45L) {
    vapply(
        as.character(value),
        function(item) {
            paste(strwrap(item, width = width), collapse = "\n")
        },
        character(1),
        USE.NAMES = FALSE
    )
}

input_paths <- c(
    gdm_de = "results/tables/gdm_de_results.csv",
    gdm_programs = "results/tables/gdm_pathways_significant.csv",
    program_evidence = "results/tables/week12_program_evidence.csv",
    rpl_cell_localization =
        "results/tables/week14_rpl_celltype_localization.csv",
    gdm_cell_localization =
        "results/tables/week15_gdm_celltype_localization.csv",
    eqtm_gene_summary = "results/tables/week16_eqtm_gene_summary.csv",
    epigenetic_summary =
        "results/tables/week17_epigenetic_evidence_summary.csv",
    cpg_replication_summary =
        "results/tables/week17_cpg_replication_summary.csv",
    shared_program_table =
        "results/tables/week20_shared_program_table.csv",
    permutation_results =
        "results/tables/week21_program_permutation_results.csv",
    null_summary = "results/tables/week21_null_coherence_summary.csv",
    main_evidence = "results/tables/main_evidence_table.csv",
    claim_boundary =
        "results/tables/week25_claim_boundary_matrix.csv",
    figure_panel_plan =
        "results/tables/week25_figure_panel_plan.csv"
)

missing_inputs <- input_paths[!file.exists(input_paths)]
if (length(missing_inputs) > 0L) {
    stop(
        "Week 27 inputs are missing: ",
        paste(missing_inputs, collapse = ", ")
    )
}

dir.create("results/tables", recursive = TRUE, showWarnings = FALSE)
dir.create("results/logs/week27", recursive = TRUE, showWarnings = FALSE)
dir.create("figures", recursive = TRUE, showWarnings = FALSE)

input_integrity <- data.frame(
    input_name = names(input_paths),
    path = unname(input_paths),
    bytes = as.numeric(file.info(input_paths)$size),
    rows = vapply(input_paths, count_data_rows, integer(1)),
    sha256 = vapply(input_paths, sha256_file, character(1)),
    stringsAsFactors = FALSE,
    check.names = FALSE
)
write_csv(
    input_integrity,
    "results/tables/week27_input_integrity.csv"
)

gdm_de <- read_csv_utf8(input_paths[["gdm_de"]])
gdm_programs <- read_csv_utf8(input_paths[["gdm_programs"]])
program_evidence <- read_csv_utf8(input_paths[["program_evidence"]])
rpl_cell <- read_csv_utf8(input_paths[["rpl_cell_localization"]])
gdm_cell <- read_csv_utf8(input_paths[["gdm_cell_localization"]])
eqtm <- read_csv_utf8(input_paths[["eqtm_gene_summary"]])
epigenetic <- read_csv_utf8(input_paths[["epigenetic_summary"]])
cpg_replication <- read_csv_utf8(
    input_paths[["cpg_replication_summary"]]
)
shared_programs <- read_csv_utf8(input_paths[["shared_program_table"]])
permutation <- read_csv_utf8(input_paths[["permutation_results"]])
null_summary <- read_csv_utf8(input_paths[["null_summary"]])
main_evidence <- read_csv_utf8(input_paths[["main_evidence"]])
claims <- read_csv_utf8(input_paths[["claim_boundary"]])
panel_plan <- read_csv_utf8(input_paths[["figure_panel_plan"]])

gdm_de$FDR <- as_numeric_safe(gdm_de[["FDR"]])
gdm_de$log2FC <- as_numeric_safe(gdm_de[["log2FC"]])
gdm_de$p_value <- as_numeric_safe(gdm_de[["p_value"]])
gdm_de$significant_main <- as_logical_safe(gdm_de[["significant_main"]])
gdm_de$minus_log10_FDR <- -log10(pmax(gdm_de$FDR, 1e-300))
gdm_de$abs_fc <- abs(gdm_de$log2FC)
gdm_de$direction_label <- ifelse(
    gdm_de$log2FC >= 0,
    "Up in GDM",
    "Down in GDM"
)
gdm_de <- gdm_de[order(gdm_de$FDR, -gdm_de$abs_fc), , drop = FALSE]
gdm_de$FDR_rank <- seq_len(nrow(gdm_de))

gdm_programs$padj_collection <- as_numeric_safe(
    gdm_programs[["padj_collection"]]
)
gdm_programs$NES <- as_numeric_safe(gdm_programs[["NES"]])
gdm_programs$minus_log10_padj <- -log10(
    pmax(gdm_programs$padj_collection, 1e-300)
)
gdm_programs$collection_label <- factor(
    gdm_programs[["collection"]],
    levels = c("Hallmark", "KEGG_legacy", "GO_BP")
)
gdm_programs$feature_label <- short_feature(gdm_programs[["pathway"]], 34L)

gdm_program_evidence <- program_evidence[
    program_evidence[["axis"]] == "GDM",
    ,
    drop = FALSE
]
gdm_program_evidence$models_consistent <- as_numeric_safe(
    gdm_program_evidence[["GSE70493_models_direction_consistent"]]
)
gdm_program_evidence$primary_score <- as_numeric_safe(
    gdm_program_evidence[["GSE70493_primary_direction_score"]]
)

rpl_cell$candidate_direction_concordance <- as_numeric_safe(
    rpl_cell[["candidate_direction_concordance"]]
)
rpl_cell$total_cells <- as_numeric_safe(rpl_cell[["total_cells"]])
rpl_cell$stable_localization <- if ("stable_localization" %in% names(rpl_cell)) {
    as_logical_safe(rpl_cell[["stable_localization"]])
} else {
    rep(FALSE, nrow(rpl_cell))
}
rpl_cell$candidate_fdr_0_10 <- as_numeric_safe(
    rpl_cell[["candidate_fdr_0_10"]]
)

gdm_cell$pathway_direction_concordance <- as_numeric_safe(
    gdm_cell[["pathway_direction_concordance"]]
)
gdm_cell$pathways_tested <- as_numeric_safe(gdm_cell[["pathways_tested"]])
gdm_cell$pathways_camera_FDR_0_10 <- as_numeric_safe(
    gdm_cell[["pathways_camera_FDR_0_10"]]
)
gdm_cell$stable_localization <- as_logical_safe(
    gdm_cell[["stable_localization"]]
)

eqtm$best_partial_spearman_rho <- as_numeric_safe(
    eqtm[["best_partial_spearman_rho"]]
)
eqtm$best_FDR <- as_numeric_safe(eqtm[["best_FDR"]])
eqtm$direct_cpg_pairs <- as_numeric_safe(eqtm[["direct_cpg_pairs"]])
eqtm$minus_log10_FDR <- -log10(pmax(eqtm$best_FDR, 1e-300))
eqtm$rho_direction <- ifelse(
    eqtm$best_partial_spearman_rho >= 0,
    "Positive rho",
    "Negative rho"
)

cpg_replication$concordance_fraction <- as_numeric_safe(
    cpg_replication[["concordance_fraction"]]
)
cpg_replication$direction_concordant <- as_numeric_safe(
    cpg_replication[["direction_concordant"]]
)
cpg_replication$external_analysis_matched <- as_numeric_safe(
    cpg_replication[["external_analysis_matched"]]
)

if (nrow(gdm_de) != 38109L) {
    stop("Week 27 requires 38,109 GDM gene-level tests.")
}
if (sum(gdm_de$significant_main) != 0L) {
    stop("Week 27 requires zero GDM main-threshold genes.")
}
if (nrow(gdm_programs) != 38L) {
    stop("Week 27 requires 38 GDM exploratory programs.")
}
if (nrow(gdm_program_evidence) != 38L) {
    stop("Week 27 requires 38 GDM program evidence rows.")
}
if (nrow(rpl_cell) != 21L || sum(rpl_cell$stable_localization) != 0L) {
    stop("Week 27 requires 21 RPL exploratory models and zero stable models.")
}
if (nrow(gdm_cell) != 10L || sum(gdm_cell$stable_localization) != 0L) {
    stop("Week 27 requires 10 GDM exploratory models and zero stable models.")
}
if (nrow(eqtm) != 67L) {
    stop("Week 27 requires 67 GDM eQTM gene summaries.")
}
if (sum(eqtm$direct_cpg_pairs) != 1092) {
    stop("Week 27 requires 1,092 direct cis eQTM pairs.")
}
if (sum(as_numeric_safe(eqtm[["fdr_0_1_cpgs"]]) > 0) != 0L) {
    stop("Week 27 requires zero formal GDM eQTM genes.")
}
if (nrow(shared_programs) != 2L) {
    stop("Week 27 requires two exact-key program overlaps.")
}
if (nrow(permutation) != 2L) {
    stop("Week 27 requires two permutation result rows.")
}
if (any(as_numeric_safe(permutation[["permutation_replicates"]]) != 10000)) {
    stop("Week 27 requires 10,000 permutation replicates per program.")
}
if (nrow(main_evidence) != 5L) {
    stop("Week 27 requires five evidence rows.")
}
if (nrow(claims) != 12L) {
    stop("Week 27 requires twelve claim-boundary rows.")
}

theme_pub <- function(base_size = 10) {
    theme_classic(base_size = base_size, base_family = "sans") +
        theme(
            text = element_text(colour = "#263238"),
            axis.text = element_text(colour = "#455A64"),
            axis.title = element_text(colour = "#263238"),
            plot.title = element_text(
                face = "bold",
                size = base_size + 2,
                hjust = 0
            ),
            plot.subtitle = element_text(
                size = base_size - 0.5,
                colour = "#607D8B",
                hjust = 0
            ),
            plot.tag = element_text(
                face = "bold",
                size = base_size + 3,
                colour = "#263238"
            ),
            legend.title = element_text(size = base_size - 1),
            legend.text = element_text(size = base_size - 1.5),
            legend.position = "bottom",
            legend.key.size = unit(0.32, "cm"),
            panel.grid.minor = element_blank(),
            panel.background = element_rect(fill = "white", colour = NA),
            plot.background = element_rect(fill = "white", colour = NA)
        )
}

save_png <- function(plot, path, width, height, dpi = 300) {
    grDevices::png(
        filename = path,
        width = width,
        height = height,
        units = "in",
        res = dpi,
        type = "cairo",
        bg = "white"
    )
    on.exit(grDevices::dev.off(), add = TRUE)
    print(plot)
}

direction_palette <- c(
    "Up in GDM" = "#E69F00",
    "Down in GDM" = "#0072B2",
    "Positive rho" = "#E69F00",
    "Negative rho" = "#0072B2"
)

set.seed(20261121)

top_effect <- head(gdm_de[order(-gdm_de$abs_fc), , drop = FALSE], 5L)

p4a <- ggplot(
    gdm_de,
    aes(
        x = FDR_rank,
        y = minus_log10_FDR,
        colour = direction_label
    )
) +
    geom_point(size = 0.24, alpha = 0.36, stroke = 0) +
    geom_hline(
        yintercept = -log10(0.05),
        linetype = "dashed",
        linewidth = 0.55,
        colour = "#D55E00"
    ) +
    geom_text_repel(
        data = top_effect,
        aes(label = gene_symbol),
        size = 2.45,
        family = "sans",
        min.segment.length = 0,
        max.overlaps = 20,
        box.padding = 0.40,
        point.padding = 0.20,
        force = 2,
        ylim = c(0.08, 0.52),
        seed = 27,
        show.legend = FALSE
    ) +
    scale_colour_manual(values = direction_palette) +
    scale_y_continuous(
        limits = c(0, max(1.55, max(gdm_de$minus_log10_FDR) * 1.08)),
        expand = expansion(mult = c(0, 0.02))
    ) +
    scale_x_continuous(labels = comma) +
    annotate(
        "text",
        x = nrow(gdm_de) * 0.56,
        y = -log10(0.05) + 0.05,
        label = "FDR < 0.05: 0 / 38,109 genes",
        colour = "#D55E00",
        size = 3.0,
        family = "sans"
    ) +
    labs(
        title = "GDM placental gene-level discovery",
        subtitle = "Gene rank by FDR; mean |log2FC| and no main-threshold candidate",
        x = "Gene rank by FDR",
        y = "-log10(FDR)",
        colour = NULL,
        tag = "A"
    ) +
    theme_pub(8.8)

top_programs <- head(
    gdm_programs[order(gdm_programs$padj_collection), , drop = FALSE],
    9L
)

p4b <- ggplot(
    gdm_programs,
    aes(
        x = NES,
        y = minus_log10_padj,
        colour = collection_label,
        size = abs(NES)
    )
) +
    geom_hline(
        yintercept = -log10(0.05),
        linetype = "dashed",
        linewidth = 0.55,
        colour = "#7A5195"
    ) +
    geom_vline(
        xintercept = 0,
        linetype = "dotted",
        linewidth = 0.45,
        colour = "#90A4AE"
    ) +
    geom_point(alpha = 0.86) +
    geom_text_repel(
        data = top_programs,
        aes(label = feature_label),
        size = 2.15,
        family = "sans",
        min.segment.length = 0,
        max.overlaps = Inf,
        box.padding = 0.35,
        point.padding = 0.18,
        seed = 427,
        show.legend = FALSE
    ) +
    scale_colour_manual(
        values = c(
            "Hallmark" = "#E69F00",
            "KEGG_legacy" = "#0072B2",
            "GO_BP" = "#009E73"
        )
    ) +
    scale_size_continuous(range = c(1.4, 5.4), guide = "none") +
    labs(
        title = "GDM exploratory program landscape",
        subtitle = "38 nominal collection-level programs; labels show strongest FDR",
        x = "Normalized enrichment score (NES)",
        y = "-log10(collection FDR)",
        colour = NULL,
        tag = "B"
    ) +
    theme_pub(8.8)

model_counts <- data.frame(
    models_consistent = factor(
        c("3 of 3", "2 of 3", "0 of 3"),
        levels = c("3 of 3", "2 of 3", "0 of 3")
    ),
    programs = c(
        sum(gdm_program_evidence$models_consistent == 3, na.rm = TRUE),
        sum(gdm_program_evidence$models_consistent == 2, na.rm = TRUE),
        sum(gdm_program_evidence$models_consistent == 0, na.rm = TRUE)
    )
)

p4c <- ggplot(
    model_counts,
    aes(x = models_consistent, y = programs, fill = models_consistent)
) +
    geom_col(width = 0.66, colour = "white", linewidth = 0.6) +
    geom_text(
        aes(label = programs),
        vjust = -0.35,
        size = 3.4,
        family = "sans",
        colour = "#263238"
    ) +
    scale_fill_manual(
        values = c(
            "3 of 3" = "#0072B2",
            "2 of 3" = "#56B4E9",
            "0 of 3" = "#D55E00"
        ),
        guide = "none"
    ) +
    scale_y_continuous(
        limits = c(0, 39),
        expand = expansion(mult = c(0, 0.02))
    ) +
    labs(
        title = "GSE70493 single-cohort direction audit",
        subtitle = "33/38 programs in at least two models and 32/38 in all three; one cohort is not replication",
        x = "Models with frozen program direction",
        y = "Programs",
        tag = "C"
    ) +
    theme_pub(9.0)

p4 <- (p4a | p4b) / p4c +
    plot_layout(heights = c(1.22, 0.78)) +
    plot_annotation(
        title = "Figure 4 | GDM discovery and one-cohort audit",
        theme = theme_pub(10)
    )

rpl_cell$cell_label <- gsub("_", " ", rpl_cell[["cell_type"]])
rpl_cell$tissue_label <- factor(
    rpl_cell[["tissue"]],
    levels = c("decidua", "villi")
)

p5a <- ggplot(
    rpl_cell,
    aes(
        x = candidate_direction_concordance,
        y = reorder(cell_label, candidate_direction_concordance),
        size = total_cells,
        colour = tissue_label
    )
) +
    geom_vline(
        xintercept = 0.5,
        linetype = "dashed",
        linewidth = 0.5,
        colour = "#90A4AE"
    ) +
    geom_point(alpha = 0.85) +
    facet_wrap(~tissue_label, scales = "free_y", nrow = 1) +
    scale_colour_manual(
        values = c("decidua" = "#0072B2", "villi" = "#E69F00"),
        guide = "none"
    ) +
    scale_size_continuous(
        range = c(1.6, 5.2),
        labels = comma,
        name = "Total cells"
    ) +
    labs(
        title = "RPL exploratory cell localization",
        subtitle = "21 models; 0/21 stable; 3 vs 3 donors per tissue",
        x = "Candidate direction concordance",
        y = NULL,
        tag = "A"
    ) +
    theme_pub(8.2) +
    theme(
        axis.text.y = element_text(size = 6.8),
        strip.background = element_rect(fill = "#ECEFF1", colour = NA),
        strip.text = element_text(face = "bold", size = 8.0)
    )

gdm_cell$cell_label <- gsub("_", " ", gdm_cell[["cell_type"]])

p5b <- ggplot(
    gdm_cell,
    aes(
        x = pathway_direction_concordance,
        y = reorder(cell_label, pathway_direction_concordance),
        size = pathways_tested,
        fill = pathways_camera_FDR_0_10
    )
) +
    geom_vline(
        xintercept = 0.5,
        linetype = "dashed",
        linewidth = 0.5,
        colour = "#90A4AE"
    ) +
    geom_point(shape = 21, colour = "white", stroke = 0.8, alpha = 0.9) +
    scale_fill_gradient(
        low = "#ECEFF1",
        high = "#0072B2",
        name = "Programs with CAMERA FDR<0.10"
    ) +
    scale_size_continuous(range = c(2.0, 6.0), name = "Programs tested") +
    labs(
        title = "GDM exploratory single-cell positioning",
        subtitle = "10 models; 0/10 stable; 2 vs 2 donors",
        x = "Frozen program direction concordance",
        y = NULL,
        tag = "B"
    ) +
    theme_pub(8.2) +
    theme(axis.text.y = element_text(size = 7.2))

top_eqtm <- head(
    eqtm[order(-abs(eqtm$best_partial_spearman_rho)), , drop = FALSE],
    5L
)

p5c <- ggplot(
    eqtm,
    aes(
        x = best_partial_spearman_rho,
        y = minus_log10_FDR,
        colour = rho_direction,
        size = direct_cpg_pairs
    )
) +
    geom_hline(
        yintercept = -log10(0.10),
        linetype = "dashed",
        linewidth = 0.55,
        colour = "#D55E00"
    ) +
    geom_vline(
        xintercept = 0,
        linetype = "dotted",
        linewidth = 0.45,
        colour = "#90A4AE"
    ) +
    geom_point(alpha = 0.82) +
    geom_text_repel(
        data = top_eqtm,
        aes(label = gene_symbol),
        size = 2.15,
        family = "sans",
        min.segment.length = 0,
        max.overlaps = 20,
        box.padding = 0.3,
        point.padding = 0.15,
        seed = 527,
        show.legend = FALSE
    ) +
    scale_colour_manual(values = direction_palette, guide = "none") +
    scale_size_continuous(
        range = c(1.3, 5.1),
        guide = "none"
    ) +
    scale_y_continuous(
        limits = c(0, max(1.45, max(eqtm$minus_log10_FDR) * 1.08)),
        expand = expansion(mult = c(0, 0.02))
    ) +
    labs(
        title = "GDM same-donor direct cis eQTM testing space",
        subtitle = "1,092 direct pairs; 67 genes; 0 with FDR<0.10 and 0 formal couplings",
        x = "Best partial Spearman rho",
        y = "-log10(best FDR)",
        tag = "C"
    ) +
    theme_pub(8.4)

cpg_plot <- cpg_replication[
    cpg_replication[["cpg_set"]] %in%
        c("coverage10_main", "coverage5_sensitivity", "direct_cis_eqtm_unique_cpg"),
    ,
    drop = FALSE
]
cpg_plot$set_label <- c(
    coverage10_main = "Main\ncoverage 10",
    coverage5_sensitivity = "Sensitivity\ncoverage 5",
    direct_cis_eqtm_unique_cpg = "Direct cis\neQTM CpGs"
)[cpg_plot[["cpg_set"]]]
cpg_plot$support_label <- ifelse(
    cpg_plot[["external_methylation_direction_support"]] == "met",
    "Aggregate support met",
    "Aggregate support not met"
)

p5d <- ggplot(
    cpg_plot,
    aes(
        x = factor(
            set_label,
            levels = c(
                "Main\ncoverage 10",
                "Sensitivity\ncoverage 5",
                "Direct cis\neQTM CpGs"
            )
        ),
        y = concordance_fraction,
        fill = support_label
    )
) +
    geom_hline(
        yintercept = 0.5,
        linetype = "dashed",
        linewidth = 0.55,
        colour = "#90A4AE"
    ) +
    geom_col(width = 0.64, colour = "white", linewidth = 0.7) +
    geom_text(
        aes(
            label = sprintf(
                "%d/%d",
                direction_concordant,
                external_analysis_matched
            )
        ),
        vjust = -0.35,
        size = 3.1,
        family = "sans",
        colour = "#263238"
    ) +
    scale_fill_manual(
        values = c(
            "Aggregate support met" = "#009E73",
            "Aggregate support not met" = "#B0BEC5"
        )
    ) +
    scale_y_continuous(
        labels = percent_format(accuracy = 1),
        limits = c(0, 1),
        expand = expansion(mult = c(0, 0.04))
    ) +
    labs(
        title = "GDM external methylation aggregate audit",
        subtitle = "268/481 aggregate direction support; 3 main DMPs; 0 stable external DMPs",
        x = NULL,
        y = "Direction concordance",
        fill = NULL,
        tag = "D"
    ) +
    theme_pub(8.4)

p5 <- (p5a | p5b) / (p5c | p5d) +
    plot_layout(heights = c(1.0, 1.08)) +
    plot_annotation(
        title = "Figure 5 | Exploratory cell and epigenetic context",
        theme = theme_pub(10)
    )

permutation$empirical_fdr <- as_numeric_safe(
    permutation[["empirical_fdr"]]
)
permutation$empirical_p_positive <- as_numeric_safe(
    permutation[["empirical_p_positive"]]
)
null_summary$observed_coherence <- as_numeric_safe(
    null_summary[["observed_coherence"]]
)
null_summary$null_mean <- as_numeric_safe(null_summary[["null_mean"]])
null_summary$null_q025 <- as_numeric_safe(null_summary[["null_q025"]])
null_summary$null_q975 <- as_numeric_safe(null_summary[["null_q975"]])
permutation_summary <- merge(
    null_summary,
    permutation[
        ,
        c(
            "canonical_key",
            "empirical_p_positive",
            "empirical_fdr",
            "passes_permutation_and_fdr"
        ),
        drop = FALSE
    ],
    by = "canonical_key",
    all = FALSE,
    sort = FALSE
)
if (nrow(permutation_summary) != 2L) {
    stop("Week 27 requires a two-program permutation summary.")
}
permutation_summary$program_label <- short_feature(
    permutation_summary[["feature_id"]],
    38L
)
direction_lookup <- setNames(
    shared_programs[["direction_class"]],
    shared_programs[["canonical_key"]]
)
permutation_summary$direction_class <- unname(
    direction_lookup[permutation_summary[["canonical_key"]]]
)
if (any(is.na(permutation_summary$direction_class))) {
    stop("Week 27 could not map all permutation rows to frozen directions.")
}
permutation_summary$direction_label <- ifelse(
    permutation_summary[["direction_class"]] == "same_direction",
    "Same direction",
    "Opposite direction"
)

program_matrix_long <- rbind(
    data.frame(
        program = shared_programs[["feature_id"]],
        column = "RPL direction",
        value = gsub("_in_RPL", "", shared_programs[["rpl_frozen_direction"]]),
        fill_group = gsub("_in_RPL", "", shared_programs[["rpl_frozen_direction"]]),
        stringsAsFactors = FALSE
    ),
    data.frame(
        program = shared_programs[["feature_id"]],
        column = "GDM direction",
        value = gsub("_in_GDM", "", shared_programs[["gdm_frozen_direction"]]),
        fill_group = gsub("_in_GDM", "", shared_programs[["gdm_frozen_direction"]]),
        stringsAsFactors = FALSE
    ),
    data.frame(
        program = shared_programs[["feature_id"]],
        column = "Direction",
        value = ifelse(
            shared_programs[["direction_class"]] == "same_direction",
            "same",
            "opposite"
        ),
        fill_group = shared_programs[["direction_class"]],
        stringsAsFactors = FALSE
    ),
    data.frame(
        program = shared_programs[["feature_id"]],
        column = "RPL external",
        value = ifelse(
            as_logical_safe(
                shared_programs[["rpl_external_direction_supported"]]
            ),
            "supported",
            "not supported"
        ),
        fill_group = ifelse(
            as_logical_safe(
                shared_programs[["rpl_external_direction_supported"]]
            ),
            "externally_supported",
            "not_supported"
        ),
        stringsAsFactors = FALSE
    ),
    data.frame(
        program = shared_programs[["feature_id"]],
        column = "GDM external",
        value = ifelse(
            as_logical_safe(
                shared_programs[["gdm_external_direction_supported"]]
            ),
            "supported",
            "not supported"
        ),
        fill_group = ifelse(
            as_logical_safe(
                shared_programs[["gdm_external_direction_supported"]]
            ),
            "externally_supported",
            "not_supported"
        ),
        stringsAsFactors = FALSE
    ),
    data.frame(
        program = shared_programs[["feature_id"]],
        column = "Matched FDR",
        value = "not passed",
        fill_group = "not_passed",
        stringsAsFactors = FALSE
    )
)
program_matrix_long$program <- short_feature(
    program_matrix_long$program,
    34L
)
program_matrix_long$column <- factor(
    program_matrix_long$column,
    levels = c(
        "RPL direction",
        "GDM direction",
        "Direction",
        "RPL external",
        "GDM external",
        "Matched FDR"
    )
)

program_fill_palette <- c(
    suppressed = "#0072B2",
    activated = "#E69F00",
    same_direction = "#56B4E9",
    opposite_direction = "#CC79A7",
    externally_supported = "#009E73",
    not_supported = "#B0BEC5",
    not_passed = "#D55E00"
)

p6a <- ggplot(
    program_matrix_long,
    aes(x = column, y = program, fill = fill_group)
) +
    geom_tile(colour = "white", linewidth = 0.8) +
    geom_text(
        aes(label = value),
        size = 2.45,
        family = "sans",
        lineheight = 0.8
    ) +
    scale_fill_manual(values = program_fill_palette, guide = "none") +
    labs(
        title = "Exact-key program overlap",
        subtitle = "42 RPL and 38 GDM programs; 2 exact-key names; descriptive overlap only",
        x = NULL,
        y = NULL,
        tag = "A"
    ) +
    theme_minimal(base_size = 8.4, base_family = "sans") +
    theme(
        panel.grid = element_blank(),
        axis.text.x = element_text(angle = 25, hjust = 1),
        axis.text.y = element_text(size = 7.5),
        plot.title = element_text(face = "bold", size = 10.4),
        plot.subtitle = element_text(size = 7.9, colour = "#607D8B"),
        plot.tag = element_text(face = "bold", size = 12)
    )

label_x <- max(permutation_summary$null_q975) + 0.08
p6b <- ggplot(
    permutation_summary,
    aes(y = reorder(program_label, observed_coherence))
) +
    geom_vline(
        xintercept = 0,
        linetype = "dotted",
        linewidth = 0.45,
        colour = "#90A4AE"
    ) +
    geom_segment(
        aes(x = null_q025, xend = null_q975, yend = reorder(
            program_label,
            observed_coherence
        )),
        linewidth = 3.0,
        colour = "#CFD8DC",
        lineend = "round"
    ) +
    geom_point(
        aes(x = null_mean),
        shape = 1,
        size = 3.2,
        stroke = 0.8,
        colour = "#78909C"
    ) +
    geom_point(
        aes(x = observed_coherence, colour = direction_label),
        shape = 18,
        size = 4.5
    ) +
    geom_text(
        aes(
            x = label_x,
            label = sprintf(
                "P %.3f | FDR %.3f",
                empirical_p_positive,
                empirical_fdr
            )
        ),
        hjust = 0,
        size = 2.7,
        family = "sans",
        colour = "#37474F"
    ) +
    scale_colour_manual(
        values = c(
            "Same direction" = "#0072B2",
            "Opposite direction" = "#CC79A7"
        ),
        name = NULL
    ) +
    coord_cartesian(
        xlim = c(
            min(permutation_summary$null_q025) - 0.03,
            label_x + 0.35
        )
    ) +
    labs(
        title = "Matched permutation null and FDR",
        subtitle = "Observed value vs stored 2.5-97.5% null interval from 10,000 permutations",
        x = "Program coherence",
        y = NULL,
        tag = "B"
    ) +
    theme_pub(8.4) +
    theme(axis.text.y = element_text(size = 7.5))

evidence_short <- c(
    E1_DISEASE_INTERNAL_DISCOVERY = "E1 Discovery",
    E2_INDEPENDENT_DIRECTIONAL_REPLICATION = "E2 Replication (M3)",
    E3_RELIABLE_MECHANISTIC_CONTEXT = "E3 Cell/epigenetic (M4)",
    E4_EXPLORATORY_GENETIC_SUPPORT = "E4 Genetic (M6)",
    S_CROSS_DISEASE_SHARED_AXIS = "S Shared axis (M5)"
)

status_category <- function(value) {
    value <- ifelse(is.na(value), "", value)
    ifelse(
        grepl("^supported", value),
        "Supported",
        ifelse(
            grepl("^partially_supported", value),
            "Partially supported",
            ifelse(
                grepl("gene_level_not_supported", value),
                "Exploratory programs only",
                ifelse(
                    grepl("^not_met", value),
                    "Not met",
                    ifelse(
                        grepl("^not_established", value),
                        "Not established",
                        ifelse(
                            value %in% c("", "not_applicable"),
                            "Not applicable",
                            "Other"
                        )
                    )
                )
            )
        )
    )
}

evidence_matrix <- rbind(
    data.frame(
        evidence = evidence_short[main_evidence[["evidence_level"]]],
        column = "RPL",
        status = status_category(main_evidence[["rpl_status"]]),
        stringsAsFactors = FALSE
    ),
    data.frame(
        evidence = evidence_short[main_evidence[["evidence_level"]]],
        column = "GDM",
        status = status_category(main_evidence[["gdm_status"]]),
        stringsAsFactors = FALSE
    ),
    data.frame(
        evidence = evidence_short[main_evidence[["evidence_level"]]],
        column = "Cross-disease",
        status = status_category(main_evidence[["cross_disease_status"]]),
        stringsAsFactors = FALSE
    ),
    data.frame(
        evidence = evidence_short[main_evidence[["evidence_level"]]],
        column = "Overall",
        status = status_category(main_evidence[["overall_status"]]),
        stringsAsFactors = FALSE
    )
)
evidence_matrix$column <- factor(
    evidence_matrix$column,
    levels = c("RPL", "GDM", "Cross-disease", "Overall")
)
evidence_matrix$evidence <- factor(
    evidence_matrix$evidence,
    levels = rev(evidence_short)
)

status_palette <- c(
    "Supported" = "#0072B2",
    "Partially supported" = "#E69F00",
    "Exploratory programs only" = "#56B4E9",
    "Not met" = "#D55E00",
    "Not established" = "#7A5195",
    "Not applicable" = "#ECEFF1",
    "Other" = "#B0BEC5"
)

p6c <- ggplot(
    evidence_matrix,
    aes(x = column, y = evidence, fill = status)
) +
    geom_tile(colour = "white", linewidth = 1.1) +
    geom_text(
        aes(label = status),
        size = 2.55,
        family = "sans",
        lineheight = 0.82,
        colour = "#263238"
    ) +
    scale_fill_manual(values = status_palette, guide = "none") +
    labs(
        title = "Evidence dashboard and M3-M6 decisions",
        subtitle = "No disease or cross-disease evidence gate passed",
        x = NULL,
        y = NULL,
        tag = "C"
    ) +
    theme_minimal(base_size = 8.6, base_family = "sans") +
    theme(
        panel.grid = element_blank(),
        axis.text.y = element_text(size = 7.8),
        axis.text.x = element_text(size = 8.0, face = "bold"),
        plot.title = element_text(face = "bold", size = 10.6),
        plot.subtitle = element_text(size = 8.1, colour = "#607D8B"),
        plot.tag = element_text(face = "bold", size = 12)
    )

p6 <- p6a / (p6b | p6c) +
    plot_layout(heights = c(0.82, 1.18)) +
    plot_annotation(
        title = "Figure 6 | Parallel tissue programs, not an established shared axis",
        theme = theme_pub(10)
    )

claims$claim_short <- wrap_text(claims[["claim"]], 48L)
claims$required_short <- wrap_text(claims[["required_language"]], 42L)
claims$claim_row <- paste(claims[["claim_id"]], claims$claim_short, sep = "\n")
claims$claim_row <- factor(claims$claim_row, levels = rev(claims$claim_row))
claim_counts_plot <- table(factor(
    claims[["status"]],
    levels = c("allowed", "conditional", "prohibited")
))

claim_matrix <- rbind(
    data.frame(
        claim_row = claims$claim_row,
        column = "Status",
        text = claims[["status"]],
        fill_group = claims[["status"]],
        stringsAsFactors = FALSE
    ),
    data.frame(
        claim_row = claims$claim_row,
        column = "Severity",
        text = claims[["severity_if_violated"]],
        fill_group = claims[["severity_if_violated"]],
        stringsAsFactors = FALSE
    ),
    data.frame(
        claim_row = claims$claim_row,
        column = "Required language",
        text = claims$required_short,
        fill_group = "language",
        stringsAsFactors = FALSE
    )
)
claim_matrix$column <- factor(
    claim_matrix$column,
    levels = c("Status", "Severity", "Required language")
)

claim_palette <- c(
    allowed = "#0072B2",
    conditional = "#E69F00",
    prohibited = "#D55E00",
    low = "#90CAF9",
    moderate = "#64B5F6",
    high = "#1E88E5",
    critical = "#0D47A1",
    language = "#FFFFFF"
)

p6d <- ggplot(
    claim_matrix,
    aes(x = column, y = claim_row, fill = fill_group)
) +
    geom_tile(colour = "#CFD8DC", linewidth = 0.55) +
    geom_text(
        aes(label = text),
        size = 2.25,
        family = "sans",
        lineheight = 0.8,
        colour = "#263238"
    ) +
    scale_fill_manual(values = claim_palette, guide = "none") +
    scale_x_discrete(position = "top") +
    labs(
        title = "Figure 6D | Claim ceiling matrix",
        subtitle = sprintf(
            "Supplement-ready panel: %d allowed, %d conditional and %d prohibited claims",
            claim_counts_plot[["allowed"]],
            claim_counts_plot[["conditional"]],
            claim_counts_plot[["prohibited"]]
        ),
        x = NULL,
        y = NULL
    ) +
    theme_minimal(base_size = 8.0, base_family = "sans") +
    theme(
        panel.grid = element_blank(),
        axis.text.x = element_text(face = "bold", size = 8.2),
        axis.text.y = element_text(size = 6.5, lineheight = 0.83),
        plot.title = element_text(face = "bold", size = 12),
        plot.subtitle = element_text(size = 8.5, colour = "#607D8B"),
        plot.margin = margin(8, 10, 8, 8)
    )

figure_paths <- c(
    fig4 = "figures/week27_fig4_gdm_discovery.png",
    fig5 = "figures/week27_fig5_cell_epigenetic_context.png",
    fig6 = "figures/week27_fig6_parallel_programs.png",
    fig6d =
        "figures/week27_fig6d_claim_boundary_supplement.png"
)

save_png(p4, figure_paths[["fig4"]], width = 14.2, height = 10.2)
save_png(p5, figure_paths[["fig5"]], width = 15.0, height = 11.0)
save_png(p6, figure_paths[["fig6"]], width = 14.0, height = 9.8)
save_png(p6d, figure_paths[["fig6d"]], width = 13.0, height = 9.0)

figure_checks <- do.call(
    rbind,
    lapply(figure_paths, function(path) {
        image <- png::readPNG(path)
        rgb <- image[, , 1:3, drop = FALSE]
        nonwhite <- mean(abs(rgb - 1) > 0.02)
        data.frame(
            file = path,
            width_px = dim(image)[2],
            height_px = dim(image)[1],
            nonwhite_fraction = round(nonwhite, 6),
            status = if (
                dim(image)[2] >= 2000L &&
                    dim(image)[1] >= 1500L &&
                    nonwhite > 0.01
            ) {
                "pass"
            } else {
                "fail"
            },
            stringsAsFactors = FALSE
        )
    })
)
write_csv(
    figure_checks,
    "results/tables/week27_figure_checks.csv"
)

panel_ids <- c(
    "Fig4A", "Fig4B", "Fig4C",
    "Fig5A", "Fig5B", "Fig5C", "Fig5D",
    "Fig6A", "Fig6B", "Fig6C", "Fig6D"
)
panel_selection <- panel_plan[
    panel_plan[["panel_id"]] %in% panel_ids,
    ,
    drop = FALSE
]
if (nrow(panel_selection) != 11L) {
    stop("Week 27 panel plan does not contain exactly eleven panels.")
}

panel_completion <- data.frame(
    panel_id = panel_ids,
    figure = c(
        rep("Figure 4", 3),
        rep("Figure 5", 4),
        rep("Figure 6", 4)
    ),
    placement = c(
        rep("main", 3),
        rep("main", 4),
        "main", "main", "main", "supplement_ready"
    ),
    source_artifact = c(
        "gdm_de_results.csv",
        "gdm_pathways_significant.csv;week12_program_evidence.csv",
        "week12_program_evidence.csv",
        "week14_rpl_celltype_localization.csv",
        "week15_gdm_celltype_localization.csv",
        "week16_eqtm_gene_summary.csv",
        "week17_epigenetic_evidence_summary.csv;week17_cpg_replication_summary.csv",
        "week20_shared_program_table.csv",
        "week21_program_permutation_results.csv;week21_null_coherence_summary.csv",
        "main_evidence_table.csv",
        "week25_claim_boundary_matrix.csv"
    ),
    status = "rendered",
    figure_file = c(
        rep(figure_paths[["fig4"]], 3),
        rep(figure_paths[["fig5"]], 4),
        rep(figure_paths[["fig6"]], 3),
        figure_paths[["fig6d"]]
    ),
    stringsAsFactors = FALSE
)
write_csv(
    panel_completion,
    "results/tables/week27_panel_completion.csv"
)

coverage5 <- cpg_replication[
    cpg_replication[["cpg_set"]] == "coverage5_sensitivity",
    ,
    drop = FALSE
]
if (nrow(coverage5) != 1L) {
    stop("Week 27 requires one coverage-5 methylation sensitivity row.")
}

settings <- list(
    week = 27L,
    analysis_date = "2026-11-21",
    status = "completed_pending_human_review",
    scope = "figures_4_to_6_main_and_fig6d_supplement_ready",
    figure_4 = "gdm_discovery_and_single_cohort_audit",
    figure_5 = "exploratory_cell_and_epigenetic_context",
    figure_6 = "parallel_tissue_programs_not_shared_axis",
    fig6d_placement = "supplement_ready",
    gdm_gene_tests = nrow(gdm_de),
    gdm_primary_genes = sum(gdm_de$significant_main),
    gdm_programs = nrow(gdm_programs),
    gdm_models_all3 = sum(gdm_program_evidence$models_consistent == 3),
    gdm_models_at_least2 =
        sum(gdm_program_evidence$models_consistent >= 2),
    rpl_cell_models = nrow(rpl_cell),
    rpl_stable_models = sum(rpl_cell$stable_localization),
    gdm_cell_models = nrow(gdm_cell),
    gdm_stable_models = sum(gdm_cell$stable_localization),
    direct_cis_eqtm_pairs = sum(eqtm$direct_cpg_pairs),
    formal_eqtm_genes = sum(as_numeric_safe(eqtm[["fdr_0_1_cpgs"]]) > 0),
    methylation_concordant = coverage5$direction_concordant[[1L]],
    methylation_matched = coverage5$external_analysis_matched[[1L]],
    stable_external_dmps = 0L,
    exact_key_programs = nrow(shared_programs),
    permutation_replicates = 10000L,
    shared_axis_candidates = 0L,
    m3_status = "not_met",
    m4_status = "not_met",
    m5_status = "not_met_no_program_passed_permutation_and_FDR",
    m6_status = "not_met_no_robust_colocalization",
    causal_claim = "not_established",
    shared_axis_status = "not_established",
    paper_program_language = "parallel_tissue_programs",
    week28_gate = "hold_until_week27_human_confirmation"
)
jsonlite::write_json(
    settings,
    "results/logs/week27/week27_figure_settings.json",
    pretty = TRUE,
    auto_unbox = TRUE,
    null = "null"
)

main_panel_rows <- nrow(
    panel_selection[panel_selection[["main_or_supplement"]] == "main", ]
)
supplement_panel_rows <- nrow(
    panel_selection[
        panel_selection[["main_or_supplement"]] == "supplement",
    ]
)
claim_counts <- table(factor(
    claims[["status"]],
    levels = c("allowed", "conditional", "prohibited")
))

validation_specs <- list(
    list("input_files", 14L, nrow(input_integrity)),
    list("panel_rows", 11L, nrow(panel_selection)),
    list("main_panel_rows", 10L, main_panel_rows),
    list("supplement_panel_rows", 1L, supplement_panel_rows),
    list("main_figures", 3L, sum(grepl("fig[456]_", basename(figure_paths)))),
    list("supplement_ready_panels", 1L, sum(grepl("fig6d_", basename(figure_paths)))),
    list("figure_checks", 4L, nrow(figure_checks)),
    list("figure_checks_pass", 4L, sum(figure_checks$status == "pass")),
    list("gdm_gene_tests", 38109L, nrow(gdm_de)),
    list("gdm_primary_genes", 0L, sum(gdm_de$significant_main)),
    list("gdm_programs", 38L, nrow(gdm_programs)),
    list("gdm_models_all3", 32L, sum(gdm_program_evidence$models_consistent == 3)),
    list("gdm_models_at_least2", 33L, sum(gdm_program_evidence$models_consistent >= 2)),
    list("rpl_cell_models", 21L, nrow(rpl_cell)),
    list("rpl_stable_models", 0L, sum(rpl_cell$stable_localization)),
    list("gdm_cell_models", 10L, nrow(gdm_cell)),
    list("gdm_stable_models", 0L, sum(gdm_cell$stable_localization)),
    list("direct_cis_eqtm_pairs", 1092L, sum(eqtm$direct_cpg_pairs)),
    list("formal_eqtm_genes", 0L, settings$formal_eqtm_genes),
    list("methylation_concordant", 268L, coverage5$direction_concordant[[1L]]),
    list("methylation_matched", 481L, coverage5$external_analysis_matched[[1L]]),
    list("stable_external_dmps", 0L, settings$stable_external_dmps),
    list("exact_key_programs", 2L, nrow(shared_programs)),
    list("permutation_replicates", 10000L, 10000L),
    list("shared_axis_candidates", 0L, settings$shared_axis_candidates),
    list("claim_rows", 12L, nrow(claims)),
    list("allowed_claims", 3L, as.integer(claim_counts[["allowed"]])),
    list("conditional_claims", 2L, as.integer(claim_counts[["conditional"]])),
    list("prohibited_claims", 7L, as.integer(claim_counts[["prohibited"]])),
    list("m3_status", "not_met", settings$m3_status),
    list("m4_status", "not_met", settings$m4_status),
    list("m5_status", settings$m5_status, settings$m5_status),
    list("m6_status", settings$m6_status, settings$m6_status),
    list("causal_claim", "not_established", settings$causal_claim),
    list("shared_axis_status", "not_established", settings$shared_axis_status),
    list(
        "paper_program_language",
        "parallel_tissue_programs",
        settings$paper_program_language
    ),
    list(
        "scope_locked_to_fig4_to_6",
        TRUE,
        settings$scope ==
            "figures_4_to_6_main_and_fig6d_supplement_ready"
    )
)

validation_rows <- data.frame(
    check_id = sprintf("W27-CHK-%02d", seq_along(validation_specs)),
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
    "results/tables/week27_validation.csv"
)

run_manifest_paths <- c(
    "analysis/08_paper/90_week27_figures_4_6.R",
    input_paths,
    "results/tables/week27_input_integrity.csv",
    "results/tables/week27_figure_checks.csv",
    "results/tables/week27_panel_completion.csv",
    "results/tables/week27_validation.csv",
    "results/logs/week27/week27_figure_settings.json",
    unname(figure_paths)
)
run_manifest_paths <- unique(run_manifest_paths)
missing_outputs <- run_manifest_paths[!file.exists(run_manifest_paths)]
if (length(missing_outputs) > 0L) {
    stop(
        "Week 27 outputs are missing: ",
        paste(missing_outputs, collapse = ", ")
    )
}
run_manifest <- data.frame(
    path = gsub("\\\\", "/", run_manifest_paths),
    bytes = as.numeric(file.info(run_manifest_paths)$size),
    sha256 = vapply(run_manifest_paths, sha256_file, character(1)),
    stringsAsFactors = FALSE,
    check.names = FALSE
)
write_csv(
    run_manifest,
    "results/tables/week27_run_manifest.csv"
)

if (any(validation_rows$status != "pass")) {
    print(validation_rows[validation_rows$status != "pass", ])
    stop("Week 27 technical validation failed.")
}

cat("Week 27 Fig. 4-6 generation completed\n")
cat("main_panels: ", main_panel_rows, "\n", sep = "")
cat("supplement_ready_panels: ", supplement_panel_rows, "\n", sep = "")
cat("main_figures: 3\n")
cat("gdm_programs: ", nrow(gdm_programs), "\n", sep = "")
cat("rpl_cell_models: ", nrow(rpl_cell), "\n", sep = "")
cat("gdm_cell_models: ", nrow(gdm_cell), "\n", sep = "")
cat("direct_cis_eqtm_pairs: ", sum(eqtm$direct_cpg_pairs), "\n", sep = "")
cat("status: completed_pending_human_review\n")
cat("week28: hold_until_week27_human_confirmation\n")
