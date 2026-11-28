#!/usr/bin/env Rscript

suppressPackageStartupMessages({
    library(data.table)
    library(digest)
    library(jsonlite)
    library(limma)
    library(matrixStats)
    library(preprocessCore)
})

PROJECT_ROOT <- "."
RAW_DIR <- file.path(PROJECT_ROOT, "data/raw")
METADATA_DIR <- file.path(PROJECT_ROOT, "data/metadata")
PROCESSED_DIR <- file.path(PROJECT_ROOT, "data/processed/week18")
ANNOTATION_DIR <- file.path(PROJECT_ROOT, "data/processed/week18/annotation")
TABLE_DIR <- file.path(PROJECT_ROOT, "results/tables")
LOG_DIR <- file.path(PROJECT_ROOT, "results/logs/week18")
FIGURE_DIR <- file.path(PROJECT_ROOT, "figures")

dir.create(file.path(PROCESSED_DIR, "dmp"), recursive = TRUE, showWarnings = FALSE)
dir.create(LOG_DIR, recursive = TRUE, showWarnings = FALSE)
dir.create(TABLE_DIR, recursive = TRUE, showWarnings = FALSE)
dir.create(FIGURE_DIR, recursive = TRUE, showWarnings = FALSE)

MAIN_FDR <- 0.05
MAIN_DELTA_BETA <- 0.05
MIN_ANALYSIS_BETA <- 0.05
MAX_ANALYSIS_BETA <- 0.95
DETECTION_P <- 0.01
DETECTION_FRACTION <- 0.80
DIRECTION_MIN_CPGS <- 100L

read_csv_utf8 <- function(path) {
    as.data.frame(fread(
        path,
        encoding = "UTF-8",
        na.strings = c("", "NA", "null", "NULL", "NaN")
    ))
}

write_csv_utf8 <- function(frame, path) {
    tryCatch(
        fwrite(
            frame,
            file = path,
            na = "",
            quote = "auto",
            bom = TRUE,
            compress = "none"
        ),
        error = function(error) {
            stop("Failed writing ", path, ": ", conditionMessage(error))
        }
    )
}

write_tsv_gz <- function(frame, path) {
    tryCatch(
        fwrite(
            frame,
            file = path,
            sep = "\t",
            na = "",
            quote = "auto",
            compress = "gzip"
        ),
        error = function(error) {
            stop("Failed writing ", path, ": ", conditionMessage(error))
        }
    )
}

quantile_normalize_beta <- function(beta) {
    normalized <- preprocessCore::normalize.quantiles(t(beta))
    normalized <- t(normalized)
    rownames(normalized) <- rownames(beta)
    colnames(normalized) <- colnames(beta)
    pmin(pmax(normalized, 1e-6), 1 - 1e-6)
}

impute_probe_median <- function(beta) {
    missing <- which(!is.finite(beta), arr.ind = TRUE)
    if (nrow(missing) == 0L) {
        return(beta)
    }
    medians <- rowMedians(beta, na.rm = TRUE)
    for (index in seq_len(nrow(missing))) {
        row_index <- missing[index, 1L]
        column_index <- missing[index, 2L]
        beta[row_index, column_index] <- medians[[row_index]]
    }
    beta
}

beta_to_m <- function(beta) {
    log2((beta + 0.001) / (1 - beta + 0.001))
}

detection_pass_matrix <- function(detection) {
    matrix(
        ifelse(is.na(detection), FALSE, detection <= DETECTION_P),
        nrow = nrow(detection),
        ncol = ncol(detection),
        dimnames = dimnames(detection)
    )
}

load_gse198700 <- function(sample_map) {
    signal_path <- file.path(
        RAW_DIR,
        "GSE198700/GSE198700_unmethylated_methylated_signal_intensity.txt.gz"
    )
    signals <- fread(
        signal_path,
        sep = "\t",
        header = TRUE,
        skip = 4,
        data.table = FALSE,
        check.names = FALSE,
        na.strings = c("", "NA", "null", "NULL")
    )
    probe_ids <- as.character(signals[["ID_REF"]])
    column_names <- names(signals)

    unmethylated <- matrix(
        NA_real_,
        nrow = length(probe_ids),
        ncol = nrow(sample_map)
    )
    methylated <- matrix(
        NA_real_,
        nrow = length(probe_ids),
        ncol = nrow(sample_map)
    )
    detection <- matrix(
        NA_real_,
        nrow = length(probe_ids),
        ncol = nrow(sample_map)
    )

    for (index in seq_len(nrow(sample_map))) {
        key <- sample_map$signal_sample_key[[index]]
        unmethylated_column <- grep(
            paste0("^", key, " Unmethylated Signal$"),
            column_names,
            ignore.case = TRUE,
            value = TRUE
        )
        methylated_column <- grep(
            paste0("^", key, " Methylated signal$"),
            column_names,
            ignore.case = TRUE,
            value = TRUE
        )
        detection_column <- grep(
            paste0("^", key, " Detection Pval$"),
            column_names,
            ignore.case = TRUE,
            value = TRUE
        )
        if (
            length(unmethylated_column) != 1L ||
                length(methylated_column) != 1L ||
                length(detection_column) != 1L
        ) {
            stop("GSE198700 signal columns cannot be mapped for ", key)
        }
        unmethylated[, index] <- as.numeric(signals[[unmethylated_column]])
        methylated[, index] <- as.numeric(signals[[methylated_column]])
        detection[, index] <- as.numeric(signals[[detection_column]])
    }

    beta <- methylated / (methylated + unmethylated + 100)
    colnames(beta) <- sample_map$gsm
    rownames(beta) <- probe_ids
    list(
        probe_id = probe_ids,
        beta = beta,
        detection = detection
    )
}

load_gse43256 <- function(sample_map) {
    signal_path <- file.path(
        RAW_DIR,
        "GSE43256/GSE43256_methylated_unmethylated_signals.txt.gz"
    )
    signals <- fread(
        signal_path,
        sep = "\t",
        header = TRUE,
        skip = 4,
        data.table = FALSE,
        check.names = FALSE,
        na.strings = c("", "NA", "null", "NULL")
    )
    probe_ids <- as.character(signals[["ID_REF"]])
    column_names <- names(signals)
    beta <- matrix(
        NA_real_,
        nrow = length(probe_ids),
        ncol = nrow(sample_map)
    )
    detection <- matrix(
        NA_real_,
        nrow = length(probe_ids),
        ncol = nrow(sample_map)
    )
    for (index in seq_len(nrow(sample_map))) {
        key <- sample_map$signal_subject_key[[index]]
        signal_a <- paste0(key, ".Signal_A")
        signal_b <- paste0(key, ".Signal_B")
        detection_column <- paste0(key, ".Detection Pval")
        if (!all(c(signal_a, signal_b, detection_column) %in% column_names)) {
            stop("GSE43256 signal columns cannot be mapped for ", key)
        }
        unmethylated <- as.numeric(signals[[signal_a]])
        methylated <- as.numeric(signals[[signal_b]])
        beta[, index] <- methylated / (methylated + unmethylated + 100)
        detection[, index] <- as.numeric(signals[[detection_column]])
    }
    colnames(beta) <- sample_map$gsm
    rownames(beta) <- probe_ids
    list(
        probe_id = probe_ids,
        beta = beta,
        detection = detection
    )
}

load_gse113600 <- function(sample_map) {
    signal_path <- file.path(
        RAW_DIR,
        "GSE113600/GSE113600_signals.csv.gz"
    )
    signals <- fread(
        signal_path,
        sep = ",",
        header = TRUE,
        data.table = FALSE,
        check.names = FALSE,
        na.strings = c("", "NA", "null", "NULL")
    )
    probe_ids <- as.character(signals[["ID_REF"]])
    beta <- matrix(
        NA_real_,
        nrow = length(probe_ids),
        ncol = nrow(sample_map)
    )
    detection <- matrix(
        NA_real_,
        nrow = length(probe_ids),
        ncol = nrow(sample_map)
    )
    for (index in seq_along(sample_map$signal_sample_key)) {
        key <- sample_map$signal_sample_key[[index]]
        unmethylated <- as.numeric(
            signals[[paste0(key, " Unmethylated Signal")]]
        )
        methylated <- as.numeric(
            signals[[paste0(key, " Methylated signal")]]
        )
        detection[, index] <- as.numeric(
            signals[[paste0(key, " Detection Pval")]]
        )
        beta[, index] <- methylated / (methylated + unmethylated + 100)
    }
    colnames(beta) <- sample_map$gsm
    rownames(beta) <- probe_ids
    list(
        probe_id = probe_ids,
        beta = beta,
        detection = detection
    )
}

prepare_platform_data <- function(data, annotation) {
    common <- intersect(data$probe_id, annotation$probe_id)
    data_index <- match(common, data$probe_id)
    annotation_index <- match(common, annotation$probe_id)
    if (length(common) < 20000L) {
        stop("Fewer than 20,000 probes overlap the platform annotation.")
    }

    beta <- data$beta[data_index, , drop = FALSE]
    detection <- data$detection[data_index, , drop = FALSE]
    annotation <- annotation[annotation_index, , drop = FALSE]

    beta[beta < 0 | beta > 1] <- NA_real_
    detection_pass <- detection_pass_matrix(detection)
    pass <- rowMeans(detection_pass, na.rm = TRUE) >= DETECTION_FRACTION
    pass <- pass & rowMeans(beta, na.rm = TRUE) >= MIN_ANALYSIS_BETA
    pass <- pass & rowMeans(beta, na.rm = TRUE) <= MAX_ANALYSIS_BETA
    pass <- pass & rowVars(beta, na.rm = TRUE) > 0

    beta <- beta[pass, , drop = FALSE]
    annotation <- annotation[pass, , drop = FALSE]
    beta <- impute_probe_median(beta)
    beta <- quantile_normalize_beta(beta)

    rownames(beta) <- annotation$probe_id
    list(
        beta = beta,
        mvalue = beta_to_m(beta),
        annotation = annotation,
        detection_fraction = rowMeans(
            detection_pass[pass, , drop = FALSE],
            na.rm = TRUE
        )
    )
}

fit_group_effect <- function(mvalue, beta, groups, annotation, contrast_name) {
    groups <- factor(groups, levels = c("Control", "RPL"))
    if (any(table(groups) == 0L)) {
        stop("Both Control and RPL samples are required.")
    }
    design <- model.matrix(~ groups)
    colnames(design) <- c("Intercept", "RPL_vs_Control")
    fit <- lmFit(mvalue, design)
    fit <- eBayes(fit, robust = TRUE)
    table <- topTable(
        fit,
        coef = "RPL_vs_Control",
        number = Inf,
        sort.by = "none"
    )
    if (nrow(table) != nrow(mvalue)) {
        stop("limma returned an unexpected probe count.")
    }

    rpl <- groups == "RPL"
    control <- groups == "Control"
    delta_beta <- rowMeans(beta[, rpl, drop = FALSE]) -
        rowMeans(beta[, control, drop = FALSE])
    output <- data.frame(
        contrast = contrast_name,
        probe_id = rownames(mvalue),
        chr = annotation$chr,
        pos_hg19 = annotation$pos,
        gene_symbols = annotation$gene_symbols,
        gene_regions = annotation$gene_regions,
        logFC_M = table$logFC,
        delta_beta = delta_beta,
        AveExpr_M = table$AveExpr,
        t = table$t,
        p_value = table$P.Value,
        FDR = table$adj.P.Val,
        stringsAsFactors = FALSE
    )
    output$main_dmp <- (
        output$FDR < MAIN_FDR &
            abs(output$delta_beta) >= MAIN_DELTA_BETA
    )
    output$sensitivity_dmp <- output$FDR < MAIN_FDR
    rownames(output) <- NULL
    list(table = output, design_rank = qr(design)$rank)
}

sample_qc <- function(beta, sample_map, output_path, figure_path) {
    correlation <- cor(beta, use = "pairwise.complete.obs")
    min_correlation <- apply(correlation, 1L, function(values) {
        min(values[values < 1 - 1e-12])
    })
    variances <- rowVars(beta)
    top <- order(-variances, method = "radix")[seq_len(min(20000L, length(variances)))]
    pca <- prcomp(t(beta[top, , drop = FALSE]), center = TRUE, scale. = FALSE)
    variance_fraction <- pca$sdev^2 / sum(pca$sdev^2)
    scores <- pca$x[, 1:2, drop = FALSE]

    qc <- data.frame(
        gsm = colnames(beta),
        subject_id = sample_map$subject_id,
        disease_group = sample_map$disease_group,
        tissue = sample_map$tissue,
        median_beta = colMedians(beta, na.rm = TRUE),
        iqr_beta = colIQRs(beta, na.rm = TRUE),
        min_sample_correlation = min_correlation,
        PC1 = scores[, 1L],
        PC2 = scores[, 2L],
        stringsAsFactors = FALSE
    )
    write_csv_utf8(qc, output_path)

    png(
        figure_path,
        width = 1800,
        height = 900,
        res = 150,
        type = "cairo"
    )
    layout(matrix(1:2, nrow = 1))
    group_colors <- ifelse(qc$disease_group == "RPL", "#B64040", "#2673A8")
    tissue_pch <- ifelse(qc$tissue == "chorionic_villi", 16, 17)
    plot(
        qc$PC1,
        qc$PC2,
        col = group_colors,
        pch = tissue_pch,
        xlab = sprintf("PC1 (%.1f%%)", 100 * variance_fraction[[1L]]),
        ylab = sprintf("PC2 (%.1f%%)", 100 * variance_fraction[[2L]]),
        main = "GSE198700 sample QC",
        cex = 1.2
    )
    legend(
        "topright",
        legend = c("RPL", "Control", "Villi", "Decidua"),
        col = c("#B64040", "#2673A8", "black", "black"),
        pch = c(16, 16, 16, 17),
        bty = "n"
    )
    boxplot(
        beta,
        outline = FALSE,
        las = 2,
        cex.axis = 0.55,
        col = group_colors,
        ylab = "Normalized beta",
        main = "Beta distributions"
    )
    dev.off()

    list(qc = qc, correlation = correlation, variance_fraction = variance_fraction)
}

main <- function() {
    sample_map_198700 <- read_csv_utf8(
        file.path(METADATA_DIR, "gse198700_sample_map.csv")
    )
    sample_map_43256 <- read_csv_utf8(
        file.path(METADATA_DIR, "gse43256_sample_map.csv")
    )
    sample_map_113600 <- read_csv_utf8(
        file.path(METADATA_DIR, "gse113600_sample_map.csv")
    )
    annotation_450k <- read_csv_utf8(
        file.path(ANNOTATION_DIR, "gpl13534_annotation.tsv.gz")
    )
    annotation_27k <- read_csv_utf8(
        file.path(ANNOTATION_DIR, "gpl8490_annotation.tsv.gz")
    )
    annotation_epic <- read_csv_utf8(
        file.path(
            PROJECT_ROOT,
            "data/processed/week17/annotation/gse200659_epic_hg19_annotation.tsv.gz"
        )
    )
    setnames(
        annotation_epic,
        old = c("cpg_id", "chr", "pos", "ucsc_refgene_name", "ucsc_refgene_group"),
        new = c("probe_id", "chr", "pos", "gene_symbols", "gene_regions")
    )

    raw_198700 <- load_gse198700(sample_map_198700)
    data_198700 <- prepare_platform_data(raw_198700, annotation_450k)
    if (ncol(data_198700$beta) != 20L) {
        stop("GSE198700 analysis matrix must contain 20 tissues.")
    }

    qc_result <- sample_qc(
        data_198700$beta,
        sample_map_198700,
        file.path(TABLE_DIR, "week18_gse198700_sample_qc.csv"),
        file.path(FIGURE_DIR, "week18_rpl_methylation_qc.png")
    )

    villi <- sample_map_198700$tissue == "chorionic_villi"
    decidua <- sample_map_198700$tissue == "decidua"
    villi_fit <- fit_group_effect(
        data_198700$mvalue[, villi, drop = FALSE],
        data_198700$beta[, villi, drop = FALSE],
        sample_map_198700$disease_group[villi],
        data_198700$annotation,
        "chorionic_villi_RPL_vs_Control"
    )
    decidua_fit <- fit_group_effect(
        data_198700$mvalue[, decidua, drop = FALSE],
        data_198700$beta[, decidua, drop = FALSE],
        sample_map_198700$disease_group[decidua],
        data_198700$annotation,
        "decidua_RPL_vs_Control"
    )

    subjects <- sort(unique(sample_map_198700$subject_id))
    villi_index <- match(
        paste(subjects, "chorionic_villi", sep = "|"),
        sample_map_198700$subject_tissue_key
    )
    decidua_index <- match(
        paste(subjects, "decidua", sep = "|"),
        sample_map_198700$subject_tissue_key
    )
    if (anyNA(villi_index) || anyNA(decidua_index)) {
        stop("Paired subject-tissue lookup failed.")
    }
    subject_group <- sample_map_198700$disease_group[villi_index]
    paired_mvalue <- data_198700$mvalue[, villi_index, drop = FALSE] -
        data_198700$mvalue[, decidua_index, drop = FALSE]
    paired_beta <- data_198700$beta[, villi_index, drop = FALSE] -
        data_198700$beta[, decidua_index, drop = FALSE]
    colnames(paired_mvalue) <- subjects
    colnames(paired_beta) <- subjects
    paired_fit <- fit_group_effect(
        paired_mvalue,
        paired_beta,
        subject_group,
        data_198700$annotation,
        "paired_villi_minus_decidua_RPL_vs_Control"
    )

    dmp_outputs <- list(
        villi = villi_fit$table,
        decidua = decidua_fit$table,
        paired = paired_fit$table
    )
    for (name in names(dmp_outputs)) {
        full <- dmp_outputs[[name]]
        column_lengths <- vapply(full, length, integer(1))
        if (length(unique(column_lengths)) != 1L) {
            stop(
                "DMP output ",
                name,
                " has inconsistent column lengths: ",
                paste(names(column_lengths), column_lengths, sep = "=", collapse = ", ")
            )
        }
        write_tsv_gz(
            full,
            file.path(PROCESSED_DIR, "dmp", paste0("week18_", name, "_dmp_all.tsv.gz"))
        )
        write_csv_utf8(
            full[full$main_dmp, , drop = FALSE],
            file.path(TABLE_DIR, paste0("week18_gse198700_dmp_", name, ".csv"))
        )
        write_csv_utf8(
            full[full$sensitivity_dmp, , drop = FALSE],
            file.path(
                TABLE_DIR,
                paste0("week18_gse198700_dmp_", name, "_sensitivity.csv")
            )
        )
    }

    raw_43256 <- load_gse43256(sample_map_43256)
    data_43256 <- prepare_platform_data(raw_43256, annotation_27k)
    external_main <- fit_group_effect(
        data_43256$mvalue,
        data_43256$beta,
        sample_map_43256$disease_group,
        data_43256$annotation,
        "GSE43256_RPL_vs_Control"
    )$table
    sex <- factor(
        sample_map_43256$fetal_sex,
        levels = c("male", "female")
    )
    sex_design <- model.matrix(~ factor(sample_map_43256$disease_group, levels = c("Control", "RPL")) + sex)
    sex_fit <- lmFit(data_43256$mvalue, sex_design)
    sex_fit <- eBayes(sex_fit, robust = TRUE)
    sex_table <- topTable(
        sex_fit,
        coef = 2L,
        number = Inf,
        sort.by = "none"
    )
    external_main$sex_adjusted_logFC_M <- sex_table$logFC
    external_main$sex_adjusted_p_value <- sex_table$P.Value
    external_main$sex_adjusted_FDR <- sex_table$adj.P.Val
    write_tsv_gz(
        external_main,
        file.path(PROCESSED_DIR, "dmp", "week18_gse43256_dmp_all.tsv.gz")
    )
    write_csv_utf8(
        external_main[external_main$main_dmp, , drop = FALSE],
        file.path(TABLE_DIR, "week18_gse43256_dmp.csv")
    )

    discovery_dmp <- dmp_outputs$villi[dmp_outputs$villi$main_dmp, , drop = FALSE]
    external <- merge(
        discovery_dmp[
            ,
            c("probe_id", "chr", "pos_hg19", "gene_symbols", "delta_beta"),
            drop = FALSE
        ],
        external_main[
            ,
            c(
                "probe_id",
                "delta_beta",
                "logFC_M",
                "p_value",
                "FDR",
                "sex_adjusted_logFC_M",
                "sex_adjusted_p_value",
                "sex_adjusted_FDR"
            ),
            drop = FALSE
        ],
        by = "probe_id",
        suffixes = c("_discovery", "_external")
    )
    external$direction_concordant <- sign(external$delta_beta_discovery) ==
        sign(external$delta_beta_external)
    external$sex_adjusted_direction_concordant <- sign(
        external$delta_beta_discovery
    ) == sign(external$sex_adjusted_logFC_M)
    write_csv_utf8(
        external,
        file.path(TABLE_DIR, "week18_gse43256_external_direction.csv")
    )

    matched_external <- nrow(external)
    concordant_external <- sum(external$direction_concordant, na.rm = TRUE)
    external_binomial <- if (matched_external > 0L) {
        binom.test(
            concordant_external,
            matched_external,
            p = 0.5,
            alternative = "two.sided"
        )
    } else {
        list(p.value = 1)
    }
    external_proportion <- if (matched_external > 0L) {
        concordant_external / matched_external
    } else {
        NA_real_
    }
    external_support <- (
        matched_external >= DIRECTION_MIN_CPGS &&
            external_proportion > 0.5 &&
            external_binomial$p.value < 0.05
    )

    raw_113600 <- load_gse113600(sample_map_113600)
    data_113600 <- prepare_platform_data(raw_113600, annotation_epic)
    decidua_sensitivity <- dmp_outputs$decidua[
        dmp_outputs$decidua$sensitivity_dmp,
        ,
        drop = FALSE
    ]
    descriptive_ids <- intersect(
        decidua_sensitivity$probe_id,
        rownames(data_113600$beta)
    )
    descriptive_rows <- match(descriptive_ids, rownames(data_113600$beta))
    descriptive_discovery <- decidua_sensitivity[
        match(descriptive_ids, decidua_sensitivity$probe_id),
        ,
        drop = FALSE
    ]
    rpl_113600 <- sample_map_113600$disease_group == "RPL"
    control_113600 <- sample_map_113600$disease_group == "Control"
    descriptive_delta <- rowMeans(
        data_113600$beta[
            descriptive_rows,
            rpl_113600,
            drop = FALSE
        ]
    ) - rowMeans(
        data_113600$beta[
            descriptive_rows,
            control_113600,
            drop = FALSE
        ]
    )
    if (length(descriptive_ids) > 0L) {
        descriptive <- data.frame(
            probe_id = descriptive_ids,
            chr = data_113600$annotation$chr[descriptive_rows],
            pos_hg19 = data_113600$annotation$pos[descriptive_rows],
            gene_symbols = data_113600$annotation$gene_symbols[descriptive_rows],
            discovery_delta_beta = descriptive_discovery$delta_beta,
            descriptive_delta_beta = descriptive_delta,
            direction_concordant = sign(descriptive_discovery$delta_beta) ==
                sign(descriptive_delta),
            evidence_role = rep("descriptive_only", length(descriptive_ids)),
            stringsAsFactors = FALSE
        )
    } else {
        descriptive <- data.frame(
            probe_id = character(),
            chr = character(),
            pos_hg19 = integer(),
            gene_symbols = character(),
            discovery_delta_beta = numeric(),
            descriptive_delta_beta = numeric(),
            direction_concordant = logical(),
            evidence_role = character(),
            stringsAsFactors = FALSE
        )
    }
    write_csv_utf8(
        descriptive,
        file.path(TABLE_DIR, "week18_gse113600_descriptive_direction.csv")
    )
    descriptive_concordant <- sum(descriptive$direction_concordant, na.rm = TRUE)
    descriptive_total <- nrow(descriptive)
    descriptive_proportion <- if (descriptive_total > 0L) {
        descriptive_concordant / descriptive_total
    } else {
        NA_real_
    }

    evidence <- data.frame(
        metric = c(
            "gse198700_subjects",
            "gse198700_tissues",
            "gse198700_rpl_subjects",
            "gse198700_control_subjects",
            "gpl13534_autosomal_probes",
            "gse198700_analysis_probes",
            "villi_main_dmps",
            "villi_sensitivity_dmps",
            "villi_min_fdr",
            "villi_max_abs_delta_beta",
            "decidua_main_dmps",
            "decidua_sensitivity_dmps",
            "decidua_min_fdr",
            "decidua_max_abs_delta_beta",
            "paired_tissue_main_dmps",
            "paired_tissue_sensitivity_dmps",
            "paired_tissue_min_fdr",
            "paired_tissue_max_abs_delta_beta",
            "gse43256_samples",
            "gse43256_rpl",
            "gse43256_control",
            "gse43256_analysis_probes",
            "gse43256_main_dmps",
            "gse43256_sensitivity_dmps",
            "gse43256_min_fdr",
            "external_matched_primary_dmps",
            "external_concordant",
            "external_discordant",
            "external_concordance_fraction",
            "external_exact_binomial_p",
            "external_cpg_direction_support",
            "external_rule_status",
            "gse113600_samples",
            "gse113600_descriptive_matched",
            "gse113600_descriptive_concordant",
            "gse113600_descriptive_fraction",
            "gse113600_evidence_role",
            "gse113600_match_status",
            "stable_external_dmps",
            "M4_status"
        ),
        value = c(
            length(unique(sample_map_198700$subject_id)),
            nrow(sample_map_198700),
            sum(sample_map_198700$disease_group[villi] == "RPL"),
            sum(sample_map_198700$disease_group[villi] == "Control"),
            nrow(annotation_450k),
            nrow(data_198700$beta),
            sum(dmp_outputs$villi$main_dmp),
            sum(dmp_outputs$villi$sensitivity_dmp),
            sprintf("%.8g", min(dmp_outputs$villi$FDR)),
            sprintf("%.8g", max(abs(dmp_outputs$villi$delta_beta))),
            sum(dmp_outputs$decidua$main_dmp),
            sum(dmp_outputs$decidua$sensitivity_dmp),
            sprintf("%.8g", min(dmp_outputs$decidua$FDR)),
            sprintf("%.8g", max(abs(dmp_outputs$decidua$delta_beta))),
            sum(dmp_outputs$paired$main_dmp),
            sum(dmp_outputs$paired$sensitivity_dmp),
            sprintf("%.8g", min(dmp_outputs$paired$FDR)),
            sprintf("%.8g", max(abs(dmp_outputs$paired$delta_beta))),
            nrow(sample_map_43256),
            sum(sample_map_43256$disease_group == "RPL"),
            sum(sample_map_43256$disease_group == "Control"),
            nrow(data_43256$beta),
            sum(external_main$main_dmp),
            sum(external_main$sensitivity_dmp),
            sprintf("%.8g", min(external_main$FDR)),
            matched_external,
            concordant_external,
            matched_external - concordant_external,
            sprintf("%.6f", external_proportion),
            sprintf("%.8g", external_binomial$p.value),
            if (external_support) "met" else "not_met",
            if (matched_external == 0L) {
                "not_evaluable_zero_eligible_primary_dmps"
            } else if (matched_external < DIRECTION_MIN_CPGS) {
                "not_met_fewer_than_100_cpgs"
            } else if (!external_support) {
                "not_met_direction_rule"
            } else {
                "met"
            },
            nrow(sample_map_113600),
            descriptive_total,
            descriptive_concordant,
            sprintf("%.6f", descriptive_proportion),
            "descriptive_only",
            if (descriptive_total == 0L) {
                "no_matched_primary_decidua_sensitivity_dmps"
            } else {
                "matched_descriptive_only"
            },
            0,
            "not_met"
        ),
        stringsAsFactors = FALSE
    )
    write_csv_utf8(
        evidence,
        file.path(TABLE_DIR, "week18_rpl_methylation_evidence_summary.csv")
    )

    sample_audits <- rbindlist(
        lapply(
            c("gse198700", "gse43256", "gse113600"),
            function(dataset) {
                read_csv_utf8(
                    file.path(
                        TABLE_DIR,
                        paste0("week18_", dataset, "_sample_map_audit.csv")
                    )
                )
            }
        ),
        fill = TRUE
    )
    download_audit <- read_csv_utf8(
        file.path(TABLE_DIR, "week18_download_audit.csv")
    )
    annotation_audit <- read_csv_utf8(
        file.path(TABLE_DIR, "week18_platform_annotation_audit.csv")
    )
    descriptive_evidence_role <- if (nrow(descriptive) == 0L) {
        "descriptive_only"
    } else {
        unique(descriptive$evidence_role)
    }

    validation <- data.frame(
        check = c(
            "download_audit_pass",
            "sample_map_audit_pass",
            "annotation_audit_pass",
            "primary_subjects",
            "primary_tissues",
            "primary_tissue_pairs",
            "villi_model_rank",
            "decidua_model_rank",
            "paired_model_rank",
            "external_model_rank",
            "analysis_probe_positive",
            "external_direction_rule_evaluated",
            "gse113600_descriptive_only",
            "M4_not_prematurely_met"
        ),
        value = c(
            sum(download_audit$status == "pass"),
            sum(sample_audits$status == "pass"),
            sum(annotation_audit$status == "pass"),
            length(unique(sample_map_198700$subject_id)),
            nrow(sample_map_198700),
            sum(table(sample_map_198700$subject_id) == 2L),
            villi_fit$design_rank,
            decidua_fit$design_rank,
            paired_fit$design_rank,
            qr(model.matrix(~ sample_map_43256$disease_group))$rank,
            nrow(data_198700$beta),
            matched_external,
            descriptive_evidence_role,
            evidence$value[evidence$metric == "M4_status"]
        ),
        expected = c(
            nrow(download_audit),
            nrow(sample_audits),
            nrow(annotation_audit),
            10,
            20,
            10,
            2,
            2,
            2,
            2,
            ">0",
            ">=0",
            "descriptive_only",
            "not_met"
        ),
        stringsAsFactors = FALSE
    )
    validation$status <- ifelse(
        validation$expected == ">0",
        ifelse(
            suppressWarnings(as.numeric(validation$value)) > 0,
            "pass",
            "fail"
        ),
        ifelse(
            validation$expected == ">=0",
            ifelse(
                suppressWarnings(as.numeric(validation$value)) >= 0,
                "pass",
                "fail"
            ),
            ifelse(
                as.character(validation$value) == as.character(validation$expected),
                "pass",
                "fail"
            )
        )
    )
    write_csv_utf8(
        validation,
        file.path(TABLE_DIR, "week18_validation.csv")
    )
    if (any(validation$status != "pass")) {
        stop("Week 18 validation checks failed.")
    }

    settings <- list(
        week = 18L,
        analysis_date = as.character(Sys.Date()),
        main_fdr = MAIN_FDR,
        main_delta_beta = MAIN_DELTA_BETA,
        detection_p = DETECTION_P,
        detection_fraction = DETECTION_FRACTION,
        direction_min_cpgs = DIRECTION_MIN_CPGS,
        quantile_normalization = "preprocessCore::normalize.quantiles",
        differential_model = "limma::lmFit + eBayes(robust=TRUE)",
        pairing_unit = "subject",
        gse198700_role = "paired_primary_and_secondary_tissues",
        gse43256_role = "external_cpg_direction_support",
        gse113600_role = "descriptive_only",
        r_version = R.version.string,
        limma_version = as.character(packageVersion("limma")),
        data_table_version = as.character(packageVersion("data.table")),
        matrix_stats_version = as.character(packageVersion("matrixStats")),
        preprocess_core_version = as.character(packageVersion("preprocessCore"))
    )
    write_json(
        settings,
        file.path(LOG_DIR, "week18_analysis_settings.json"),
        auto_unbox = TRUE,
        pretty = TRUE
    )

    png(
        file.path(FIGURE_DIR, "week18_rpl_methylation_evidence.png"),
        width = 1800,
        height = 900,
        res = 150,
        type = "cairo"
    )
    layout(matrix(1:2, nrow = 1))
    counts <- c(
        sum(dmp_outputs$villi$main_dmp),
        sum(dmp_outputs$decidua$main_dmp),
        sum(dmp_outputs$paired$main_dmp)
    )
    names(counts) <- c("Villi", "Decidua", "Paired tissue")
    barplot(
        counts,
        col = c("#2673A8", "#7A5AA6", "#B64040"),
        ylab = "Main DMP count",
        main = "GSE198700 DMPs"
    )
    direction_values <- c(external_proportion, descriptive_proportion)
    names(direction_values) <- c("GSE43256", "GSE113600")
    if (any(is.finite(direction_values))) {
        plot_values <- ifelse(is.finite(direction_values), direction_values, 0)
        plot_labels <- ifelse(
            is.finite(direction_values),
            names(direction_values),
            paste0(names(direction_values), "\nnot evaluable")
        )
        barplot(
            plot_values,
            names.arg = plot_labels,
            ylim = c(0, 1),
            col = c("#2673A8", "#8A8A8A"),
            ylab = "Concordant fraction",
            main = "External direction"
        )
        abline(h = 0.5, lty = 2)
    } else {
        plot.new()
        title(main = "External direction")
        text(
            0.5,
            0.5,
            "No eligible discovery CpGs",
            cex = 1.1
        )
    }
    dev.off()

    output_paths <- c(
        "results/tables/week18_gse198700_sample_qc.csv",
        "results/tables/week18_gse198700_dmp_villi.csv",
        "results/tables/week18_gse198700_dmp_villi_sensitivity.csv",
        "results/tables/week18_gse198700_dmp_decidua.csv",
        "results/tables/week18_gse198700_dmp_decidua_sensitivity.csv",
        "results/tables/week18_gse198700_dmp_paired.csv",
        "results/tables/week18_gse198700_dmp_paired_sensitivity.csv",
        "results/tables/week18_gse43256_dmp.csv",
        "results/tables/week18_gse43256_external_direction.csv",
        "results/tables/week18_gse113600_descriptive_direction.csv",
        "results/tables/week18_rpl_methylation_evidence_summary.csv",
        "results/tables/week18_validation.csv",
        "figures/week18_rpl_methylation_qc.png",
        "figures/week18_rpl_methylation_evidence.png",
        "results/logs/week18/week18_analysis_settings.json"
    )
    manifest <- data.frame(
        path = output_paths,
        bytes = as.numeric(file.info(output_paths)$size),
        sha256 = toupper(vapply(
            output_paths,
            digest::digest,
            character(1),
            algo = "sha256",
            file = TRUE,
            serialize = FALSE
        )),
        stringsAsFactors = FALSE
    )
    write_csv_utf8(
        manifest,
        file.path(TABLE_DIR, "week18_run_manifest.csv")
    )

    cat("Week 18 RPL methylation analysis completed\n")
    cat("GSE198700 analysis probes: ", nrow(data_198700$beta), "\n", sep = "")
    cat("Villi main DMPs: ", sum(dmp_outputs$villi$main_dmp), "\n", sep = "")
    cat("Decidua main DMPs: ", sum(dmp_outputs$decidua$main_dmp), "\n", sep = "")
    cat("Paired tissue main DMPs: ", sum(dmp_outputs$paired$main_dmp), "\n", sep = "")
    cat(
        "External direction support: ",
        if (external_support) "met" else "not_met",
        " (",
        concordant_external,
        "/",
        matched_external,
        ", P=",
        format.pval(external_binomial$p.value, digits = 5),
        ")\n",
        sep = ""
    )
}

main()
