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
    stop("Run the Week 26 figure analysis from the RSA_GDM_project root.")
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

as_logical_safe <- function(value) {
    value <- toupper(trimws(as.character(value)))
    value %in% c("TRUE", "T", "1", "YES")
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

input_paths <- c(
    rpl_de = "results/tables/rpl_de_results.csv",
    rpl_wgcna_modules = "results/tables/rpl_wgcna_modules.csv",
    rpl_pathways = "results/tables/rpl_pathways_significant.csv",
    replication_grades =
        "results/tables/week12_candidate_replication_grades.csv",
    replication_loo =
        "results/tables/week12_rpl_candidate_gene_loo.csv",
    candidate_master = "results/tables/week25_candidate_master.csv",
    main_evidence = "results/tables/main_evidence_table.csv",
    figure_panel_plan =
        "results/tables/week25_figure_panel_plan.csv",
    independence_map = "data/metadata/independence_map.csv",
    sample_unit_audit = "data/metadata/sample_unit_audit.csv"
)

missing_inputs <- input_paths[!file.exists(input_paths)]
if (length(missing_inputs) > 0L) {
    stop(
        "Week 26 inputs are missing: ",
        paste(missing_inputs, collapse = ", ")
    )
}

dir.create("results/tables", recursive = TRUE, showWarnings = FALSE)
dir.create("results/logs/week26", recursive = TRUE, showWarnings = FALSE)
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
    "results/tables/week26_input_integrity.csv"
)

rpl_de <- read_csv_utf8(input_paths[["rpl_de"]])
rpl_wgcna <- read_csv_utf8(input_paths[["rpl_wgcna_modules"]])
rpl_pathways <- read_csv_utf8(input_paths[["rpl_pathways"]])
replication_grades <- read_csv_utf8(
    input_paths[["replication_grades"]]
)
replication_loo <- read_csv_utf8(input_paths[["replication_loo"]])
candidate_master <- read_csv_utf8(input_paths[["candidate_master"]])
main_evidence <- read_csv_utf8(input_paths[["main_evidence"]])
figure_panel_plan <- read_csv_utf8(input_paths[["figure_panel_plan"]])
independence_map <- read_csv_utf8(input_paths[["independence_map"]])
sample_unit_audit <- read_csv_utf8(input_paths[["sample_unit_audit"]])

core_candidates <- candidate_master[
    candidate_master$candidate_tier == "strict_core",
    ,
    drop = FALSE
]
if (nrow(core_candidates) != 80L) {
    stop("Week 26 requires exactly 80 strict-core candidates.")
}

core_grades <- replication_grades[
    replication_grades$candidate_tier == "strict_core",
    ,
    drop = FALSE
]
core_evaluable <- core_grades[
    as.numeric(core_grades$external_studies_tested) >= 2,
    ,
    drop = FALSE
]
core_concordant <- core_evaluable[
    as.numeric(core_evaluable$external_same_direction) ==
        as.numeric(core_evaluable$external_studies_tested),
    ,
    drop = FALSE
]
meta_features <- replication_grades[
    replication_grades$evidence_label ==
        "stable_disease_internal_difference",
    ,
    drop = FALSE
]
loo_features <- replication_loo[
    replication_loo$gene_symbol %in%
        meta_features$gene_symbol,
    ,
    drop = FALSE
]

if (nrow(core_evaluable) != 46L) {
    stop("Week 26 requires 46 evaluable strict-core candidates.")
}
if (nrow(core_concordant) != 9L) {
    stop("Week 26 requires 9 concordant strict-core candidates.")
}
if (nrow(meta_features) != 9L) {
    stop("Week 26 requires 9 candidate-level meta features.")
}
if (nrow(loo_features) != 27L) {
    stop("Week 26 requires 27 leave-one-cohort-out rows.")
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
            legend.title = element_blank(),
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

status_palette <- c(
    "Partially supported" = "#D99A00",
    "Not met" = "#C62828",
    "Not established" = "#6A1B9A",
    "Up in RPL" = "#B2182B",
    "Down in RPL" = "#2166AC",
    "Not significant" = "#B0BEC5",
    "Meta support" = "#1B9E77",
    "Directional only" = "#66A61E",
    "No direction" = "#D95F02",
    "Not evaluable" = "#9E9E9E",
    "Mapped" = "#4575B4",
    "No cis record" = "#BDBDBD",
    "Unmapped" = "#757575",
    "Inconclusive" = "#F4A582",
    "Concordant in both cohorts" = "#1B9E77",
    "Not concordant" = "#BDBDBD",
    "Candidate module" = "#E7298A",
    "Other module" = "#B0BEC5",
    "Hallmark" = "#1F78B4",
    "GO_BP" = "#33A02C",
    "KEGG_legacy" = "#FF7F00"
)

## Figure 1: study design, data units and evidence framework.

evidence_labels <- c("E1", "E2", "E3", "E4", "S")
evidence_status <- c(
    "Partially supported",
    "Not met",
    "Not met",
    "Not met",
    "Not established"
)
evidence_notes <- c(
    "Disease-internal signals differ by disease",
    "No disease passes the joint M3 rule",
    "No reliable cell or epigenetic layer",
    "No robust MR or colocalization support",
    "Descriptive overlap only"
)
evidence_frame <- data.frame(
    evidence_level = factor(evidence_labels, levels = evidence_labels),
    status = factor(evidence_status, levels = names(status_palette)),
    note = evidence_notes,
    y = 5:1,
    stringsAsFactors = FALSE
)

p1a <- ggplot() +
    annotate(
        "text",
        x = 5,
        y = 5.75,
        label = "Public-data cross-tissue evidence map",
        family = "sans",
        fontface = "bold",
        size = 4.2
    ) +
    annotate(
        "text",
        x = 5,
        y = 5.38,
        label = "Two diseases, different tissues, separate independent units",
        family = "sans",
        colour = "#607D8B",
        size = 3.2
    ) +
    annotate(
        "rect",
        xmin = 0.25, xmax = 3.25, ymin = 3.15, ymax = 4.95,
        fill = "#E3F2FD", colour = "#4575B4", linewidth = 0.5
    ) +
    annotate(
        "text",
        x = 1.75, y = 4.62,
        label = "RPL axis",
        family = "sans", fontface = "bold", size = 3.8
    ) +
    annotate(
        "text",
        x = 1.75, y = 4.08,
        label = "GSE165004 endometrium\n24 Control / 24 RPL",
        family = "sans", size = 3.0
    ) +
    annotate(
        "text",
        x = 1.75, y = 3.48,
        label = "External: GSE183555\nand GSE65099",
        family = "sans", size = 3.0, colour = "#455A64"
    ) +
    annotate(
        "rect",
        xmin = 3.55, xmax = 6.55, ymin = 3.15, ymax = 4.95,
        fill = "#FFF3E0", colour = "#EF6C00", linewidth = 0.5
    ) +
    annotate(
        "text",
        x = 5.05, y = 4.62,
        label = "GDM axis",
        family = "sans", fontface = "bold", size = 3.8
    ) +
    annotate(
        "text",
        x = 5.05, y = 4.08,
        label = "GSE203346 placenta\n41 donors",
        family = "sans", size = 3.0
    ) +
    annotate(
        "text",
        x = 5.05, y = 3.48,
        label = "External: GSE70493\nsingle independent cohort",
        family = "sans", size = 3.0, colour = "#455A64"
    ) +
    annotate(
        "rect",
        xmin = 6.85, xmax = 9.75, ymin = 3.15, ymax = 4.95,
        fill = "#E8F5E9", colour = "#2E7D32", linewidth = 0.5
    ) +
    annotate(
        "text",
        x = 8.30, y = 4.62,
        label = "Cross-tissue comparison",
        family = "sans", fontface = "bold", size = 3.8
    ) +
    annotate(
        "text",
        x = 8.30, y = 4.06,
        label = "Parallel tissue programs\nno shared samples or matrix",
        family = "sans", size = 3.0
    ) +
    annotate(
        "text",
        x = 8.30, y = 3.42,
        label = "GTEx uterus eQTL\nrestricted secondary resource",
        family = "sans", size = 3.0, colour = "#455A64"
    ) +
    annotate(
        "segment",
        x = 3.30, xend = 3.50, y = 4.02, yend = 4.02,
        arrow = arrow(length = unit(0.08, "in")),
        linewidth = 0.55, colour = "#78909C"
    ) +
    annotate(
        "segment",
        x = 6.60, xend = 6.80, y = 4.02, yend = 4.02,
        arrow = arrow(length = unit(0.08, "in")),
        linewidth = 0.55, colour = "#78909C"
    ) +
    annotate(
        "rect",
        xmin = 0.25, xmax = 9.75, ymin = 0.45, ymax = 2.55,
        fill = "#FAFAFA", colour = "#CFD8DC", linewidth = 0.4
    ) +
    annotate(
        "text",
        x = 0.45, y = 2.22,
        label = "Prespecified evidence gates",
        family = "sans", fontface = "bold", size = 3.5,
        hjust = 0
    ) +
    annotate(
        "label",
        x = 1.55, y = 1.48,
        label = "M3\nnot met",
        family = "sans", size = 3.0,
        fill = "#FDECEA", colour = "#B71C1C"
    ) +
    annotate(
        "label",
        x = 3.70, y = 1.48,
        label = "M4\nnot met",
        family = "sans", size = 3.0,
        fill = "#FDECEA", colour = "#B71C1C"
    ) +
    annotate(
        "label",
        x = 5.85, y = 1.48,
        label = "M5\nnot met",
        family = "sans", size = 3.0,
        fill = "#FDECEA", colour = "#B71C1C"
    ) +
    annotate(
        "label",
        x = 8.00, y = 1.48,
        label = "M6\nnot met",
        family = "sans", size = 3.0,
        fill = "#FDECEA", colour = "#B71C1C"
    ) +
    annotate(
        "text",
        x = 5.0, y = 0.85,
        label = "Evidence is graded as descriptive; no shared causal axis is established",
        family = "sans", size = 2.9, colour = "#455A64"
    ) +
    coord_cartesian(xlim = c(0, 10), ylim = c(0, 6), clip = "off") +
    labs(tag = "A") +
    theme_void(base_family = "sans") +
    theme(
        plot.background = element_rect(fill = "white", colour = NA),
        plot.tag = element_text(
            face = "bold", size = 13, colour = "#263238"
        )
    )

unit_rows <- data.frame(
    dataset = c(
        "GSE165004",
        "GSE203346",
        "GSE183555",
        "GSE65099",
        "GTEx v8 uterus"
    ),
    axis = c("RPL", "GDM", "RPL", "RPL", "secondary"),
    tissue = c(
        "endometrium",
        "placenta",
        "endometrial gland",
        "endometrium",
        "uterus eQTL"
    ),
    units = c(
        "48 subjects",
        "41 donors",
        "10 subjects",
        "20 subjects",
        "reference"
    ),
    role = c(
        "discovery",
        "discovery",
        "external direction",
        "conditional external",
        "restricted coloc"
    ),
    y = c(5, 4, 3, 2, 1),
    stringsAsFactors = FALSE
)

p1b <- ggplot(unit_rows, aes(y = y)) +
    annotate(
        "text", x = 0.05, y = 5.75,
        label = "Data roles and independent units",
        hjust = 0, family = "sans", fontface = "bold", size = 3.6
    ) +
    annotate(
        "text", x = 0.05, y = 5.55,
        label = "GSM counts are not used as biological units",
        hjust = 0, family = "sans", colour = "#607D8B", size = 2.8
    ) +
    annotate(
        "text", x = 0.05, y = 5.20,
        label = "Dataset", hjust = 0, family = "sans",
        fontface = "bold", size = 2.8
    ) +
    annotate(
        "text", x = 1.55, y = 5.20,
        label = "Axis", hjust = 0, family = "sans",
        fontface = "bold", size = 2.8
    ) +
    annotate(
        "text", x = 2.35, y = 5.20,
        label = "Tissue", hjust = 0, family = "sans",
        fontface = "bold", size = 2.8
    ) +
    annotate(
        "text", x = 4.00, y = 5.20,
        label = "Independent unit", hjust = 0, family = "sans",
        fontface = "bold", size = 2.8
    ) +
    annotate(
        "text", x = 5.55, y = 5.20,
        label = "Role", hjust = 0, family = "sans",
        fontface = "bold", size = 2.8
    ) +
    geom_text(
        aes(x = 0.05, label = dataset),
        hjust = 0, family = "sans", size = 2.6
    ) +
    geom_text(
        aes(x = 1.55, label = axis),
        hjust = 0, family = "sans", size = 2.6
    ) +
    geom_text(
        aes(x = 2.35, label = tissue),
        hjust = 0, family = "sans", size = 2.6
    ) +
    geom_text(
        aes(x = 4.00, label = units),
        hjust = 0, family = "sans", size = 2.6
    ) +
    geom_text(
        aes(x = 5.55, label = role),
        hjust = 0, family = "sans", size = 2.6
    ) +
    geom_hline(
        yintercept = 5.30,
        colour = "#CFD8DC",
        linewidth = 0.4
    ) +
    geom_hline(
        yintercept = 0.55,
        colour = "#CFD8DC",
        linewidth = 0.4
    ) +
    coord_cartesian(xlim = c(0, 6.8), ylim = c(0.45, 5.85), clip = "off") +
    labs(tag = "B") +
    theme_void(base_family = "sans") +
    theme(
        plot.tag = element_text(
            face = "bold", size = 13, colour = "#263238"
        ),
        plot.background = element_rect(fill = "white", colour = NA)
    )

p1c <- ggplot(evidence_frame, aes(y = y)) +
    geom_tile(
        aes(x = 1, fill = status),
        width = 1.15, height = 0.72,
        colour = "white", linewidth = 0.7
    ) +
    geom_text(
        aes(x = 1, label = as.character(evidence_level)),
        family = "sans", fontface = "bold", colour = "white", size = 3.2
    ) +
    geom_text(
        aes(x = 2.55, label = as.character(status)),
        hjust = 0, family = "sans", size = 2.8
    ) +
    geom_text(
        aes(x = 4.00, label = note),
        hjust = 0, family = "sans", size = 2.5, colour = "#455A64"
    ) +
    annotate(
        "text", x = 1, y = 5.85,
        label = "Evidence framework",
        family = "sans", fontface = "bold", size = 3.4
    ) +
    annotate(
        "text", x = 2.55, y = 5.52,
        label = "Status", hjust = 0, family = "sans",
        fontface = "bold", size = 2.7
    ) +
    annotate(
        "text", x = 4.00, y = 5.52,
        label = "Interpretation", hjust = 0, family = "sans",
        fontface = "bold", size = 2.7
    ) +
    scale_fill_manual(
        name = "Evidence status",
        values = status_palette
    ) +
    coord_cartesian(xlim = c(0, 6.7), ylim = c(0.35, 6.0), clip = "off") +
    labs(tag = "C") +
    theme_void(base_family = "sans") +
    theme(
        legend.position = "none",
        plot.tag = element_text(
            face = "bold", size = 13, colour = "#263238"
        ),
        plot.background = element_rect(fill = "white", colour = NA)
    )

p1 <- p1a / (p1b | p1c) +
    plot_layout(heights = c(1.15, 0.95)) +
    plot_annotation(
        title = "Figure 1 | Study design and evidence gates",
        theme = theme_pub(10)
    )

## Figure 2: RPL discovery landscape.

rpl_de$significant_main_flag <- as_logical_safe(
    rpl_de$significant_main
)
rpl_de$volcano_status <- ifelse(
    rpl_de$significant_main_flag,
    ifelse(rpl_de$log2FC > 0, "Up in RPL", "Down in RPL"),
    "Not significant"
)
rpl_de$volcano_status <- factor(
    rpl_de$volcano_status,
    levels = c("Up in RPL", "Down in RPL", "Not significant")
)
rpl_de$neglog10_fdr <- -log10(pmax(
    as.numeric(rpl_de$FDR),
    .Machine$double.xmin
))

volcano_labels <- rpl_de[
    rpl_de$volcano_status != "Not significant",
    ,
    drop = FALSE
]
volcano_labels <- volcano_labels[
    order(
        -abs(volcano_labels$log2FC),
        volcano_labels$FDR
    ),
    ,
    drop = FALSE
][seq_len(min(10L, nrow(volcano_labels))), , drop = FALSE]

p2a <- ggplot(
    rpl_de,
    aes(x = log2FC, y = neglog10_fdr, colour = volcano_status)
) +
    geom_point(size = 0.35, alpha = 0.62, stroke = 0) +
    geom_vline(
        xintercept = c(-0.5, 0.5),
        linetype = "dashed",
        colour = "#90A4AE",
        linewidth = 0.35
    ) +
    geom_hline(
        yintercept = -log10(0.05),
        linetype = "dashed",
        colour = "#90A4AE",
        linewidth = 0.35
    ) +
    geom_text_repel(
        data = volcano_labels,
        aes(label = gene_symbol),
        inherit.aes = FALSE,
        x = volcano_labels$log2FC,
        y = volcano_labels$neglog10_fdr,
        size = 2.2,
        max.overlaps = 30,
        min.segment.length = 0,
        segment.size = 0.25,
        box.padding = 0.2,
        point.padding = 0.15,
        seed = 20261121
    ) +
    scale_color_manual(values = status_palette) +
    coord_cartesian(xlim = c(-4.2, 3.4), clip = "on") +
    labs(
        title = "RPL differential expression",
        subtitle = "950 genes at FDR<0.05 and |log2FC|>=0.5",
        x = "log2 fold change (RPL - Control)",
        y = "-log10(FDR)",
        tag = "A"
    ) +
    theme_pub(9.5) +
    theme(legend.position = "right")

rpl_wgcna$candidate_module_flag <- as_logical_safe(
    rpl_wgcna$candidate_module
)
rpl_wgcna$module_class <- ifelse(
    rpl_wgcna$candidate_module_flag,
    "Candidate module",
    "Other module"
)
p2b_module <- ggplot(
    rpl_wgcna,
    aes(
        x = reorder(module, rpl_eigengene_r),
        y = rpl_eigengene_r,
        fill = module_class
    )
) +
    geom_col(width = 0.72) +
    geom_hline(
        yintercept = 0,
        colour = "#455A64",
        linewidth = 0.35
    ) +
    coord_flip() +
    scale_fill_manual(values = status_palette) +
    labs(
        title = "WGCNA module-trait correlation",
        subtitle = "Two candidate modules; permutation FDR<=0.05",
        x = NULL,
        y = "Module eigengene r",
        tag = "B"
    ) +
    theme_pub(8.4) +
    theme(legend.position = "none")

pathways_top <- rpl_pathways[
    order(as.numeric(rpl_pathways$padj_collection)),
    ,
    drop = FALSE
][seq_len(min(12L, nrow(rpl_pathways))), , drop = FALSE]
pathways_top$pathway_short <- vapply(
    gsub("_", " ", pathways_top$pathway),
    function(x) paste(strwrap(x, width = 38), collapse = "\n"),
    character(1)
)
p2b_pathway <- ggplot(
    pathways_top,
    aes(
        x = reorder(pathway_short, NES),
        y = as.numeric(NES),
        fill = collection
    )
) +
    geom_col(width = 0.72) +
    geom_hline(
        yintercept = 0,
        colour = "#455A64",
        linewidth = 0.35
    ) +
    coord_flip() +
    scale_fill_manual(values = status_palette) +
    labs(
        title = "Top exploratory programs",
        subtitle = "Collection-wise FDR-ranked Hallmark, GO:BP and KEGG",
        x = NULL,
        y = "Normalized enrichment score"
    ) +
    theme_pub(8.4) +
    theme(legend.position = "bottom")

p2b <- p2b_module / p2b_pathway +
    plot_layout(heights = c(0.85, 1.15))

candidate_map <- candidate_master[
    order(candidate_master$candidate_order),
    ,
    drop = FALSE
]
candidate_map$external_display <- ifelse(
    candidate_map$candidate_evidence_label ==
        "stable_disease_internal_difference",
    "Meta support",
    ifelse(
        candidate_map$candidate_evidence_label ==
            "directional_replication_only",
        "Directional only",
        ifelse(
            candidate_map$candidate_evidence_label ==
                "no_directional_replication",
            "No direction",
            "Not evaluable"
        )
    )
)
candidate_map$mapping_display <- ifelse(
    candidate_map$grch38_mapping_status ==
        "permuted_top_cis_association_available",
    "Mapped",
    ifelse(
        candidate_map$grch38_mapping_status ==
            "no_permuted_cis_eqtl_record",
        "No cis record",
        "Unmapped"
    )
)
candidate_map$coloc_display <- ifelse(
    candidate_map$coloc_evidence_label == "inconclusive",
    "Inconclusive",
    "Not evaluable"
)

map_long <- rbind(
    data.frame(
        candidate_order = candidate_map$candidate_order,
        gene_symbol = candidate_map$gene_symbol,
        variable = "Discovery",
        value = ifelse(
            candidate_map$discovery_direction == "up_in_RPL",
            "Up in RPL",
            "Down in RPL"
        )
    ),
    data.frame(
        candidate_order = candidate_map$candidate_order,
        gene_symbol = candidate_map$gene_symbol,
        variable = "External",
        value = candidate_map$external_display
    ),
    data.frame(
        candidate_order = candidate_map$candidate_order,
        gene_symbol = candidate_map$gene_symbol,
        variable = "GRCh38 map",
        value = candidate_map$mapping_display
    ),
    data.frame(
        candidate_order = candidate_map$candidate_order,
        gene_symbol = candidate_map$gene_symbol,
        variable = "Colocalization",
        value = candidate_map$coloc_display
    )
)
map_long$variable <- factor(
    map_long$variable,
    levels = c("Discovery", "External", "GRCh38 map", "Colocalization")
)
map_long$gene_symbol <- factor(
    map_long$gene_symbol,
    levels = candidate_map$gene_symbol
)

p2c <- ggplot(
    map_long,
    aes(x = variable, y = gene_symbol, fill = value)
) +
    geom_tile(colour = "white", linewidth = 0.45) +
    scale_fill_manual(
        name = "Evidence status",
        values = status_palette
    ) +
    labs(
        title = "RPL strict-core candidate evidence map",
        subtitle = "80 frozen candidates; discovery evidence and external audit are not equivalent",
        x = NULL,
        y = NULL,
        tag = "C"
    ) +
    theme_minimal(base_size = 8.3, base_family = "sans") +
    theme(
        axis.text.x = element_text(angle = 0, size = 7.4),
        axis.text.y = element_text(size = 4.2),
        panel.grid = element_blank(),
        legend.position = "right",
        legend.key.size = unit(0.24, "cm"),
        legend.text = element_text(size = 6.5),
        plot.title = element_text(face = "bold", size = 10.2),
        plot.subtitle = element_text(size = 8.0, colour = "#607D8B"),
        plot.tag = element_text(face = "bold", size = 13),
        plot.background = element_rect(fill = "white", colour = NA)
    )

p2 <- (p2a | p2b) / p2c +
    plot_layout(heights = c(1.05, 1.0)) +
    plot_annotation(
        title = "Figure 2 | RPL disease-internal discovery",
        theme = theme_pub(10)
    )

## Figure 3: RPL external directional replication.

concordance <- data.frame(
    status = factor(
        c("Concordant in both cohorts", "Not concordant"),
        levels = c("Concordant in both cohorts", "Not concordant")
    ),
    n = c(
        nrow(core_concordant),
        nrow(core_evaluable) - nrow(core_concordant)
    )
)
p3a <- ggplot(
    concordance,
    aes(x = "46 evaluable\nstrict-core", y = n, fill = status)
) +
    geom_col(width = 0.48, colour = "white", linewidth = 0.5) +
    geom_text(
        aes(label = n),
        position = position_stack(vjust = 0.5),
        family = "sans",
        size = 3.2,
        colour = "white",
        fontface = "bold"
    ) +
    coord_flip() +
    scale_fill_manual(values = status_palette) +
    scale_y_continuous(expand = expansion(mult = c(0, 0.04))) +
    labs(
        title = "Strict-core external direction concordance",
        subtitle = "9/46 concordant in both cohorts (19.6%); M3 threshold 70%",
        x = NULL,
        y = "Number of frozen candidates",
        tag = "A"
    ) +
    theme_pub(9.0) +
    theme(legend.position = "bottom")

meta_features$gene_symbol <- factor(
    meta_features$gene_symbol,
    levels = meta_features$gene_symbol[
        order(as.numeric(meta_features$meta_effect))
    ]
)
meta_features$meta_effect_num <- as.numeric(meta_features$meta_effect)
meta_features$meta_low_num <- as.numeric(meta_features$meta_ci95_low)
meta_features$meta_high_num <- as.numeric(meta_features$meta_ci95_high)
meta_features$direction_display <- factor(
    ifelse(
        meta_features$discovery_direction == "up_in_RPL",
        "Up in RPL",
        "Down in RPL"
    ),
    levels = c("Up in RPL", "Down in RPL")
)
p3b <- ggplot(
    meta_features,
    aes(
        x = meta_effect_num,
        y = gene_symbol,
        colour = direction_display
    )
) +
    geom_vline(
        xintercept = 0,
        linetype = "dashed",
        colour = "#78909C",
        linewidth = 0.45
    ) +
    geom_pointrange(
        aes(xmin = meta_low_num, xmax = meta_high_num),
        size = 0.35,
        linewidth = 0.65
    ) +
    scale_colour_manual(
        values = status_palette[c("Up in RPL", "Down in RPL")]
    ) +
    labs(
        title = "Candidate-level meta support",
        subtitle = "9 features; meta FDR<0.05; disease-level M3 remains not met",
        x = "Random-effects meta effect (95% CI)",
        y = NULL,
        tag = "B"
    ) +
    theme_pub(9.0) +
    theme(legend.position = "bottom")

loo_plot <- loo_features
loo_plot$omitted_label <- ifelse(
    grepl("GSE165004", loo_plot$omitted_dataset_accession),
    "GSE165004",
    ifelse(
        grepl("GSE183555", loo_plot$omitted_dataset_accession),
        "GSE183555",
        "GSE65099"
    )
)
loo_plot$omitted_label <- factor(
    loo_plot$omitted_label,
    levels = c("GSE165004", "GSE183555", "GSE65099")
)
loo_plot$gene_symbol <- factor(
    loo_plot$gene_symbol,
    levels = levels(meta_features$gene_symbol)
)
loo_plot$reduced_effect_num <- as.numeric(loo_plot$reduced_meta_effect)
loo_plot$direction_text <- ifelse(
    as_logical_safe(loo_plot$reduced_meta_direction_consistent),
    "retained",
    "reversed"
)
loo_plot$ci_text <- ifelse(
    as_logical_safe(loo_plot$reduced_meta_ci_excludes_zero_expected),
    "*",
    ""
)
loo_plot$tile_label <- sprintf(
    "%+.2f%s\n%s",
    loo_plot$reduced_effect_num,
    loo_plot$ci_text,
    loo_plot$direction_text
)

p3c <- ggplot(
    loo_plot,
    aes(
        x = omitted_label,
        y = gene_symbol,
        fill = reduced_effect_num
    )
) +
    geom_tile(colour = "white", linewidth = 0.8) +
    geom_text(
        aes(label = tile_label),
        family = "sans",
        size = 2.05,
        lineheight = 0.82
    ) +
    scale_fill_gradient2(
        low = "#2166AC",
        mid = "#F7F7F7",
        high = "#B2182B",
        midpoint = 0,
        name = "reduced\nmeta effect"
    ) +
    labs(
        title = "Leave-one-cohort-out stability",
        subtitle = "Direction retained or reversed; * CI excludes zero in the expected direction",
        x = "Omitted cohort",
        y = NULL,
        tag = "C"
    ) +
    theme_pub(8.6) +
    theme(
        legend.position = "right",
        axis.text.x = element_text(size = 7.8),
        axis.text.y = element_text(size = 7.0)
    )

p3 <- (p3a | p3b) / p3c +
    plot_layout(heights = c(0.9, 1.15)) +
    plot_annotation(
        title = "Figure 3 | RPL external direction and candidate-level support",
        theme = theme_pub(10)
    )

figure_paths <- c(
    fig1 = "figures/week26_fig1_study_design.png",
    fig2 = "figures/week26_fig2_rpl_discovery.png",
    fig3 = "figures/week26_fig3_rpl_external_replication.png"
)

save_png(
    p1,
    figure_paths[["fig1"]],
    width = 11.2,
    height = 8.2
)
save_png(
    p2,
    figure_paths[["fig2"]],
    width = 13.2,
    height = 12.0
)
save_png(
    p3,
    figure_paths[["fig3"]],
    width = 12.0,
    height = 9.8
)

figure_checks <- do.call(
    rbind,
    lapply(figure_paths, function(path) {
        image <- png::readPNG(path)
        rgb <- image[, , 1:3, drop = FALSE]
        nonwhite <- mean(
            abs(rgb - 1) > 0.02
        )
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
    "results/tables/week26_figure_checks.csv"
)

panel_ids <- c(
    "Fig1A", "Fig1B", "Fig1C",
    "Fig2A", "Fig2B", "Fig2C",
    "Fig3A", "Fig3B", "Fig3C"
)
panel_plan <- figure_panel_plan[
    figure_panel_plan$panel_id %in% panel_ids,
    ,
    drop = FALSE
]
if (nrow(panel_plan) != 9L) {
    stop("Week 26 panel plan does not contain exactly nine panels.")
}

panel_completion <- data.frame(
    panel_id = panel_ids,
    figure = c(
        rep("Figure 1", 3),
        rep("Figure 2", 3),
        rep("Figure 3", 3)
    ),
    source_artifact = c(
        "independence_map.csv;sample_unit_audit.csv;main_evidence_table.csv",
        "sample_unit_audit.csv;independence_map.csv",
        "main_evidence_table.csv",
        "rpl_de_results.csv",
        "rpl_wgcna_modules.csv;rpl_pathways_significant.csv",
        "week25_candidate_master.csv",
        "week12_candidate_replication_grades.csv",
        "week12_candidate_replication_grades.csv",
        "week12_rpl_candidate_gene_loo.csv"
    ),
    status = "rendered",
    figure_file = c(
        rep(figure_paths[["fig1"]], 3),
        rep(figure_paths[["fig2"]], 3),
        rep(figure_paths[["fig3"]], 3)
    ),
    stringsAsFactors = FALSE
)
write_csv(
    panel_completion,
    "results/tables/week26_panel_completion.csv"
)

settings <- list(
    week = 26L,
    analysis_date = "2026-11-21",
    status = "completed_pending_human_review",
    scope = "figures_1_to_3_only",
    figure_1 = "study_design_and_evidence_gates",
    figure_2 = "rpl_disease_internal_discovery",
    figure_3 = "rpl_external_direction_and_candidate_level_support",
    strict_core_candidates = nrow(core_candidates),
    core_evaluable_candidates = nrow(core_evaluable),
    core_concordant_candidates = nrow(core_concordant),
    core_concordance_fraction = round(
        nrow(core_concordant) / nrow(core_evaluable),
        6
    ),
    meta_supported_features = nrow(meta_features),
    loo_rows = nrow(loo_features),
    m3_status = "not_met",
    m4_status = "not_met",
    m5_status = "not_met_no_program_passed_permutation_and_FDR",
    m6_status = "not_met_no_robust_colocalization",
    causal_claim = "not_established",
    paper_program_language = "parallel_tissue_programs",
    week27_gate = "hold_until_week26_human_confirmation"
)
jsonlite::write_json(
    settings,
    "results/logs/week26/week26_figure_settings.json",
    pretty = TRUE,
    auto_unbox = TRUE,
    null = "null"
)

validation_specs <- list(
    list("input_files", length(input_paths), nrow(input_integrity)),
    list("panel_plan_rows", 9L, nrow(panel_plan)),
    list("strict_core_candidates", 80L, nrow(core_candidates)),
    list("core_evaluable_candidates", 46L, nrow(core_evaluable)),
    list("core_concordant_candidates", 9L, nrow(core_concordant)),
    list("meta_supported_features", 9L, nrow(meta_features)),
    list("loo_rows", 27L, nrow(loo_features)),
    list("figure_1_exists", TRUE, file.exists(figure_paths[["fig1"]])),
    list("figure_2_exists", TRUE, file.exists(figure_paths[["fig2"]])),
    list("figure_3_exists", TRUE, file.exists(figure_paths[["fig3"]])),
    list(
        "figure_checks_pass",
        3L,
        sum(figure_checks$status == "pass")
    ),
    list(
        "fig4_to_fig6_not_created",
        TRUE,
        !any(file.exists(c(
            "figures/week26_fig4_gdm_discovery.png",
            "figures/week26_fig5_cell_epigenetic_context.png",
            "figures/week26_fig6_parallel_programs.png"
        )))
    ),
    list("m3_status", "not_met", settings$m3_status),
    list("m4_status", "not_met", settings$m4_status),
    list("m5_status", settings$m5_status, settings$m5_status),
    list("m6_status", settings$m6_status, settings$m6_status),
    list("causal_claim", "not_established", settings$causal_claim),
    list(
        "paper_program_language",
        "parallel_tissue_programs",
        settings$paper_program_language
    ),
    list(
        "scope_locked_to_fig1_to_3",
        TRUE,
        settings$scope == "figures_1_to_3_only"
    )
)

validation_rows <- data.frame(
    check_id = sprintf("W26-CHK-%02d", seq_along(validation_specs)),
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
    "results/tables/week26_validation.csv"
)

run_manifest_paths <- c(
    "analysis/08_paper/86_week26_figures_1_3.R",
    input_paths,
    "results/tables/week26_input_integrity.csv",
    "results/tables/week26_figure_checks.csv",
    "results/tables/week26_panel_completion.csv",
    "results/tables/week26_validation.csv",
    "results/logs/week26/week26_figure_settings.json",
    unname(figure_paths)
)
run_manifest_paths <- unique(run_manifest_paths)
missing_outputs <- run_manifest_paths[!file.exists(run_manifest_paths)]
if (length(missing_outputs) > 0L) {
    stop(
        "Week 26 outputs are missing: ",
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
    "results/tables/week26_run_manifest.csv"
)

if (any(validation_rows$status != "pass")) {
    print(validation_rows[validation_rows$status != "pass", ])
    stop("Week 26 technical validation failed.")
}

cat("Week 26 Fig. 1-3 generation completed\n")
cat("strict_core: ", nrow(core_candidates), "\n", sep = "")
cat("core_evaluable: ", nrow(core_evaluable), "\n", sep = "")
cat("core_concordant: ", nrow(core_concordant), "\n", sep = "")
cat("meta_features: ", nrow(meta_features), "\n", sep = "")
cat("figures: ", length(figure_paths), "\n", sep = "")
cat("status: completed_pending_human_review\n")
cat("week27: hold_until_week26_human_confirmation\n")
