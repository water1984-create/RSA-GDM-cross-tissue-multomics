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
    stop("Run the Week 21 analysis from the RSA_GDM_project root.")
}

table_dir <- file.path(project_root, "results", "tables")
figure_dir <- file.path(project_root, "figures")
log_dir <- file.path(project_root, "results", "logs", "week21")
dir.create(log_dir, recursive = TRUE, showWarnings = FALSE)

analysis_id <- "week21_v1.0"
n_permutations <- 10000L
permutation_seed <- 20261121L
fdr_threshold <- 0.10
minimum_candidate_axes <- 5L
maximum_candidate_axes <- 15L
expected_background_size <- 16253L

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

normalize_symbol <- function(value) {
    toupper(trimws(as.character(value)))
}

normalize_direction <- function(value, axis) {
    token <- tolower(trimws(as.character(value)))
    suffix <- tolower(axis)
    if (identical(token, paste0("activated_in_", suffix))) {
        return("activated")
    }
    if (identical(token, paste0("suppressed_in_", suffix))) {
        return("suppressed")
    }
    NA_character_
}

as_logical_token <- function(value) {
    !is.na(value) & toupper(trimws(as.character(value))) %in% c(
        "TRUE",
        "T",
        "1"
    )
}

manifest_lookup <- function(manifest, key_column, key_value) {
    rows <- manifest[
        manifest[[key_column]] == key_value,
        ,
        drop = FALSE
    ]
    if (nrow(rows) != 1L) {
        return(NA_character_)
    }
    toupper(as.character(rows$sha256[[1L]]))
}

relative_path <- function(path) {
    normalized <- normalizePath(path, winslash = "/", mustWork = TRUE)
    prefix <- paste0(project_root, "/")
    if (startsWith(normalized, prefix)) {
        substring(normalized, nchar(prefix) + 1L)
    } else {
        normalized
    }
}

input_specs <- data.frame(
    path = c(
        "results/tables/week20_frozen_program_inventory.csv",
        "results/tables/week20_shared_program_table.csv",
        "results/tables/rpl_de_results.csv",
        "results/tables/gdm_de_results.csv",
        "results/tables/rpl_wgcna_module_genes.csv",
        "results/tables/gdm_wgcna_module_genes.csv",
        "results/tables/week12_program_evidence.csv",
        "results/tables/week15_gdm_pathway_summary.csv",
        "results/tables/week19_candidate_axis_evidence.csv",
        "results/tables/week19_multimodal_evidence_matrix.csv",
        "data/raw/reference/msigdb/2023.2.Hs/h.all.v2023.2.Hs.symbols.gmt",
        paste0(
            "data/raw/reference/msigdb/2023.2.Hs/",
            "c2.cp.kegg_legacy.v2023.2.Hs.symbols.gmt"
        ),
        "data/raw/reference/msigdb/2023.2.Hs/c5.go.bp.v2023.2.Hs.symbols.gmt"
    ),
    evidence_role = c(
        "Week 20 frozen RPL and GDM program inventory",
        "Week 20 exact-key shared program table",
        "RPL disease-internal expression effects and expression strata",
        "GDM disease-internal expression effects and expression strata",
        "RPL WGCNA connectivity strata",
        "GDM WGCNA connectivity strata",
        "Disease program external-direction evidence",
        "GDM exploratory single-cell program localization",
        "Week 19 disease-axis evidence boundary",
        "Week 19 multimodal evidence boundary",
        "MSigDB Hallmark 2023.2.Hs",
        "MSigDB KEGG Legacy 2023.2.Hs",
        "MSigDB GO Biological Process 2023.2.Hs"
    ),
    expected_rows = c(
        80L,
        2L,
        32080L,
        38109L,
        8000L,
        8000L,
        80L,
        38L,
        3L,
        15L,
        50L,
        186L,
        7647L
    ),
    manifest_role = c(
        "week20",
        "week20",
        "lock_v1",
        "lock_v1",
        "lock_v1",
        "lock_v1",
        "week12",
        "week15",
        "week19",
        "week19",
        "gmt",
        "gmt",
        "gmt"
    ),
    stringsAsFactors = FALSE,
    check.names = FALSE
)

missing_inputs <- input_specs$path[!file.exists(input_specs$path)]
if (length(missing_inputs) > 0L) {
    stop(
        "Week 21 frozen inputs are missing: ",
        paste(missing_inputs, collapse = ", ")
    )
}

manifest_paths <- c(
    week20 = "results/tables/week20_signature_manifest.csv",
    week12 = "results/tables/week12_signature_manifest.csv",
    week15 = "results/tables/week15_signature_manifest.csv",
    week19 = "results/tables/week19_signature_manifest.csv",
    lock_v1 = "results/tables/lock_v1/frozen_input_manifest.csv"
)
if (any(!file.exists(manifest_paths))) {
    stop("One or more required signed manifests are missing.")
}

manifests <- list(
    week20 = read_csv_utf8(manifest_paths[["week20"]]),
    week12 = read_csv_utf8(manifest_paths[["week12"]]),
    week15 = read_csv_utf8(manifest_paths[["week15"]]),
    week19 = read_csv_utf8(manifest_paths[["week19"]]),
    lock_v1 = read_csv_utf8(manifest_paths[["lock_v1"]])
)

input_integrity <- input_specs
input_integrity$observed_rows <- vapply(
    input_integrity$path,
    function(path) length(readLines(path, warn = FALSE)),
    integer(1)
)
csv_input <- input_integrity$manifest_role != "gmt"
input_integrity$observed_rows[csv_input] <- vapply(
    input_integrity$path[csv_input],
    function(path) nrow(read_csv_utf8(path)),
    integer(1)
)
input_integrity$bytes <- as.numeric(file.info(input_integrity$path)$size)
input_integrity$sha256 <- vapply(
    input_integrity$path,
    sha256_file,
    character(1)
)
input_integrity$signed_sha256 <- vapply(
    seq_len(nrow(input_integrity)),
    function(index) {
        role <- input_integrity$manifest_role[[index]]
        if (role == "gmt") {
            return(NA_character_)
        }
        manifest <- manifests[[role]]
        manifest_lookup(
            manifest,
            "path",
            input_integrity$path[[index]]
        )
    },
    character(1)
)
input_integrity$hash_verification <- ifelse(
    input_integrity$manifest_role == "gmt",
    "baseline_hash_only_not_signed",
    "signed_manifest_match"
)
input_integrity$hash_match <- ifelse(
    input_integrity$manifest_role == "gmt",
    NA,
    !is.na(input_integrity$signed_sha256) &
        input_integrity$sha256 == input_integrity$signed_sha256
)
input_integrity$status <- ifelse(
    input_integrity$bytes > 0 &
        input_integrity$observed_rows == input_integrity$expected_rows &
        ifelse(
            input_integrity$manifest_role == "gmt",
            TRUE,
            input_integrity$hash_match
        ),
    "pass",
    "fail"
)
write_csv(
    input_integrity[, c(
        "path",
        "evidence_role",
        "expected_rows",
        "observed_rows",
        "bytes",
        "sha256",
        "manifest_role",
        "signed_sha256",
        "hash_verification",
        "hash_match",
        "status"
    )],
    file.path(table_dir, "week21_input_integrity_audit.csv")
)

if (any(input_integrity$status != "pass")) {
    stop("Week 21 input integrity audit failed.")
}

inventory <- read_csv_utf8(
    "results/tables/week20_frozen_program_inventory.csv"
)
week20_shared <- read_csv_utf8(
    "results/tables/week20_shared_program_table.csv"
)
rpl_de <- read_csv_utf8("results/tables/rpl_de_results.csv")
gdm_de <- read_csv_utf8("results/tables/gdm_de_results.csv")
rpl_wgcna <- read_csv_utf8(
    "results/tables/rpl_wgcna_module_genes.csv"
)
gdm_wgcna <- read_csv_utf8(
    "results/tables/gdm_wgcna_module_genes.csv"
)
week12_evidence <- read_csv_utf8(
    "results/tables/week12_program_evidence.csv"
)
week15_evidence <- read_csv_utf8(
    "results/tables/week15_gdm_pathway_summary.csv"
)
week19_axis <- read_csv_utf8(
    "results/tables/week19_candidate_axis_evidence.csv"
)
week19_matrix <- read_csv_utf8(
    "results/tables/week19_multimodal_evidence_matrix.csv"
)

inventory$feature_id <- normalize_symbol(inventory$feature_id)
inventory$collection <- trimws(as.character(inventory$collection))
inventory$canonical_key <- paste(
    inventory$feature_id,
    inventory$collection,
    sep = "|"
)
inventory$normalized_direction_recomputed <- vapply(
    seq_len(nrow(inventory)),
    function(index) {
        normalize_direction(
            inventory$frozen_direction[[index]],
            inventory$axis[[index]]
        )
    },
    character(1)
)

if (nrow(inventory) != 80L) {
    stop("Week 20 frozen program inventory must contain 80 rows.")
}
if (sum(inventory$axis == "RPL") != 42L) {
    stop("Expected 42 RPL frozen programs.")
}
if (sum(inventory$axis == "GDM") != 38L) {
    stop("Expected 38 GDM frozen programs.")
}
if (anyDuplicated(inventory[, c("axis", "canonical_key")])) {
    stop("Duplicate axis-program keys are present in the frozen inventory.")
}
if (any(is.na(inventory$normalized_direction_recomputed))) {
    stop("Invalid frozen program direction in the Week 20 inventory.")
}

rpl_keys <- inventory$canonical_key[inventory$axis == "RPL"]
gdm_keys <- inventory$canonical_key[inventory$axis == "GDM"]
exact_shared_keys <- sort(intersect(rpl_keys, gdm_keys))
signed_shared_keys <- sort(unique(week20_shared$canonical_key))
if (!identical(exact_shared_keys, signed_shared_keys)) {
    stop("Exact shared keys do not match the signed Week 20 table.")
}

rpl_de$gene_symbol_canonical <- normalize_symbol(rpl_de$gene_symbol)
gdm_de$gene_symbol_canonical <- normalize_symbol(gdm_de$gene_symbol)
if (any(!nzchar(rpl_de$gene_symbol_canonical)) ||
    any(!nzchar(gdm_de$gene_symbol_canonical))) {
    stop("Empty canonical gene symbols are present in a DE table.")
}
if (anyDuplicated(rpl_de$gene_symbol_canonical) ||
    anyDuplicated(gdm_de$gene_symbol_canonical)) {
    stop("Canonical DE gene symbols are not unique.")
}

common_background <- sort(intersect(
    rpl_de$gene_symbol_canonical,
    gdm_de$gene_symbol_canonical
))
if (length(common_background) != expected_background_size) {
    stop(
        "Expected ",
        expected_background_size,
        " common genes, observed ",
        length(common_background),
        "."
    )
}

rpl_wgcna$gene_symbol_canonical <- normalize_symbol(
    rpl_wgcna$gene_symbol
)
gdm_wgcna$gene_symbol_canonical <- normalize_symbol(
    gdm_wgcna$gene_symbol
)
if (anyDuplicated(rpl_wgcna$gene_symbol_canonical) ||
    anyDuplicated(gdm_wgcna$gene_symbol_canonical)) {
    stop("Canonical WGCNA gene symbols are not unique.")
}

make_three_bins <- function(value) {
    finite <- is.finite(value)
    result <- rep(NA_integer_, length(value))
    ranks <- rank(value[finite], ties.method = "average")
    bins <- floor((ranks - 1) * 3 / length(ranks)) + 1L
    result[finite] <- pmin(3L, as.integer(bins))
    result
}

make_connectivity_bins <- function(
    background_genes,
    module_table
) {
    index <- match(
        background_genes,
        module_table$gene_symbol_canonical
    )
    in_network <- !is.na(index)
    abs_kme <- rep(NA_real_, length(background_genes))
    abs_kme[in_network] <- abs(as.numeric(module_table$kME[index[in_network]]))
    if (any(!is.finite(abs_kme[in_network]))) {
        stop("WGCNA genes contain missing or non-finite kME values.")
    }
    network_median <- stats::median(abs_kme[in_network], na.rm = TRUE)
    bins <- rep("not_in_wgcna", length(background_genes))
    bins[in_network & abs_kme <= network_median] <- "connected_low"
    bins[in_network & abs_kme > network_median] <- "connected_high"
    list(
        bins = bins,
        abs_kme = abs_kme,
        network_median = network_median,
        module = ifelse(
            in_network,
            as.character(module_table$module[index]),
            "not_in_wgcna"
        )
    )
}

rpl_de_index <- match(common_background, rpl_de$gene_symbol_canonical)
gdm_de_index <- match(common_background, gdm_de$gene_symbol_canonical)
if (anyNA(rpl_de_index) || anyNA(gdm_de_index)) {
    stop("Failed to align common background genes to DE results.")
}

rpl_connectivity <- make_connectivity_bins(common_background, rpl_wgcna)
gdm_connectivity <- make_connectivity_bins(common_background, gdm_wgcna)

matching_background <- data.frame(
    gene_symbol = common_background,
    rpl_base_mean = as.numeric(rpl_de$base_mean[rpl_de_index]),
    gdm_base_mean = as.numeric(gdm_de$base_mean[gdm_de_index]),
    rpl_log2FC = as.numeric(rpl_de$log2FC[rpl_de_index]),
    gdm_log2FC = as.numeric(gdm_de$log2FC[gdm_de_index]),
    rpl_t = as.numeric(rpl_de$t[rpl_de_index]),
    gdm_t = as.numeric(gdm_de$t[gdm_de_index]),
    rpl_expression_bin = make_three_bins(
        as.numeric(rpl_de$base_mean[rpl_de_index])
    ),
    gdm_expression_bin = make_three_bins(
        as.numeric(gdm_de$base_mean[gdm_de_index])
    ),
    rpl_connectivity_bin = rpl_connectivity$bins,
    gdm_connectivity_bin = gdm_connectivity$bins,
    rpl_wgcna_module = rpl_connectivity$module,
    gdm_wgcna_module = gdm_connectivity$module,
    rpl_abs_kME = rpl_connectivity$abs_kme,
    gdm_abs_kME = gdm_connectivity$abs_kme,
    stringsAsFactors = FALSE,
    check.names = FALSE
)
matching_background$matching_stratum <- paste(
    paste0("RPL_E", matching_background$rpl_expression_bin),
    paste0("GDM_E", matching_background$gdm_expression_bin),
    paste0("RPL_C_", matching_background$rpl_connectivity_bin),
    paste0("GDM_C_", matching_background$gdm_connectivity_bin),
    sep = "|"
)

if (anyNA(matching_background[, c(
    "rpl_base_mean",
    "gdm_base_mean",
    "rpl_t",
    "gdm_t",
    "rpl_expression_bin",
    "gdm_expression_bin"
)])) {
    stop("Matching background contains missing required values.")
}
if (length(unique(matching_background$matching_stratum)) > 81L) {
    stop("Unexpected number of matching strata.")
}
write_csv(
    matching_background,
    file.path(table_dir, "week21_matching_background.csv")
)

load_gmt <- function(path) {
    lines <- readLines(path, warn = FALSE, encoding = "UTF-8")
    if (length(lines) == 0L) {
        stop("Empty GMT file: ", path)
    }
    fields <- strsplit(lines, "\t", fixed = TRUE)
    set_names <- normalize_symbol(vapply(
        fields,
        function(parts) parts[[1L]],
        character(1)
    ))
    if (anyDuplicated(set_names)) {
        stop("Duplicate set names in GMT: ", path)
    }
    set_genes <- lapply(fields, function(parts) {
        if (length(parts) < 2L) {
            return(character(0))
        }
        genes <- normalize_symbol(parts[-1L])
        unique(genes[nzchar(genes)])
    })
    names(set_genes) <- set_names
    set_genes
}

gmt_sets <- list(
    Hallmark = load_gmt(
        "data/raw/reference/msigdb/2023.2.Hs/h.all.v2023.2.Hs.symbols.gmt"
    ),
    KEGG_legacy = load_gmt(
        paste0(
            "data/raw/reference/msigdb/2023.2.Hs/",
            "c2.cp.kegg_legacy.v2023.2.Hs.symbols.gmt"
        )
    ),
    GO_BP = load_gmt(
        "data/raw/reference/msigdb/2023.2.Hs/c5.go.bp.v2023.2.Hs.symbols.gmt"
    )
)

mapping_rows <- vector("list", nrow(inventory))
program_recovery <- vector("list", nrow(inventory))
for (index in seq_len(nrow(inventory))) {
    collection <- inventory$collection[[index]]
    feature_id <- inventory$feature_id[[index]]
    if (!collection %in% names(gmt_sets)) {
        stop("Unsupported collection: ", collection)
    }
    genes <- gmt_sets[[collection]][[feature_id]]
    if (is.null(genes) || length(genes) == 0L) {
        stop("Failed to recover GMT program: ", inventory$canonical_key[[index]])
    }
    in_background <- genes %in% common_background
    mapping_rows[[index]] <- data.frame(
        record_id = inventory$record_id[[index]],
        axis = inventory$axis[[index]],
        feature_id = feature_id,
        collection = collection,
        canonical_key = inventory$canonical_key[[index]],
        gene_symbol = genes,
        in_common_background = in_background,
        recovered_original_size = length(genes),
        common_testable_size = sum(in_background),
        stringsAsFactors = FALSE,
        check.names = FALSE
    )
    program_recovery[[index]] <- data.frame(
        record_id = inventory$record_id[[index]],
        axis = inventory$axis[[index]],
        feature_id = feature_id,
        collection = collection,
        canonical_key = inventory$canonical_key[[index]],
        recovered_original_size = length(genes),
        common_testable_size = sum(in_background),
        recovered = TRUE,
        stringsAsFactors = FALSE,
        check.names = FALSE
    )
}
program_gene_mapping <- do.call(rbind, mapping_rows)
program_recovery <- do.call(rbind, program_recovery)
if (length(unique(program_recovery$record_id)) != 80L) {
    stop("Not all 80 frozen programs were recovered from GMT files.")
}
if (any(program_recovery$common_testable_size <= 0L)) {
    stop("At least one frozen program has no common-background genes.")
}
write_csv(
    program_gene_mapping,
    file.path(table_dir, "week21_frozen_program_gene_mapping.csv")
)

make_signed_rank_score <- function(t_value) {
    if (any(!is.finite(t_value))) {
        stop("Non-finite t statistics prevent signed-rank transformation.")
    }
    magnitude_rank <- rank(abs(t_value), ties.method = "average")
    score <- stats::qnorm((magnitude_rank - 0.5) / length(t_value))
    score * sign(t_value)
}

matching_background$rpl_signed_rank_score <- make_signed_rank_score(
    matching_background$rpl_t
)
matching_background$gdm_signed_rank_score <- make_signed_rank_score(
    matching_background$gdm_t
)

stratum_indices <- split(
    seq_len(nrow(matching_background)),
    matching_background$matching_stratum
)

draw_matched_indices <- function(stratum_counts) {
    counts <- as.integer(stratum_counts)
    names(counts) <- names(stratum_counts)
    sampled <- vector("list", length(counts))
    for (index in seq_along(counts)) {
        stratum <- names(counts)[[index]]
        required <- counts[[index]]
        pool <- stratum_indices[[stratum]]
        if (is.null(pool) || length(pool) < required) {
            stop("Insufficient matched-null pool for stratum: ", stratum)
        }
        sampled[[index]] <- pool[sample.int(length(pool), required)]
    }
    unlist(sampled, use.names = FALSE)
}

set.seed(permutation_seed)
permutation_rows <- vector("list", length(exact_shared_keys))
null_summary_rows <- vector("list", length(exact_shared_keys))
null_distributions <- vector("list", length(exact_shared_keys))
names(null_distributions) <- exact_shared_keys

for (index in seq_along(exact_shared_keys)) {
    key <- exact_shared_keys[[index]]
    shared_row <- week20_shared[week20_shared$canonical_key == key, , drop = FALSE]
    if (nrow(shared_row) != 1L) {
        stop("Expected exactly one signed shared row for key: ", key)
    }
    common_genes <- program_gene_mapping$gene_symbol[
        program_gene_mapping$canonical_key == key &
            program_gene_mapping$in_common_background
    ]
    common_genes <- unique(common_genes)
    background_index <- match(common_genes, matching_background$gene_symbol)
    if (anyNA(background_index)) {
        stop("Program genes failed to align to the common background: ", key)
    }
    observed_coherence <- mean(
        matching_background$rpl_signed_rank_score[background_index] *
            matching_background$gdm_signed_rank_score[background_index]
    )
    same_direction_fraction <- mean(
        sign(matching_background$rpl_log2FC[background_index]) ==
            sign(matching_background$gdm_log2FC[background_index])
    )
    stratum_counts <- table(
        matching_background$matching_stratum[background_index]
    )
    if (sum(stratum_counts) != length(common_genes)) {
        stop("Matched stratum counts do not equal the tested program size.")
    }

    null_coherence <- numeric(n_permutations)
    for (permutation_index in seq_len(n_permutations)) {
        sampled_index <- draw_matched_indices(stratum_counts)
        null_coherence[[permutation_index]] <- mean(
            matching_background$rpl_signed_rank_score[sampled_index] *
                matching_background$gdm_signed_rank_score[sampled_index]
        )
    }
    n_ge_observed <- sum(
        null_coherence >= observed_coherence - 1e-12
    )
    n_abs_ge_observed <- sum(
        abs(null_coherence) >= abs(observed_coherence) - 1e-12
    )
    p_positive <- (1 + n_ge_observed) / (n_permutations + 1)
    p_absolute <- (1 + n_abs_ge_observed) / (n_permutations + 1)
    rpl_direction <- normalize_direction(
        shared_row$rpl_frozen_direction[[1L]],
        "RPL"
    )
    gdm_direction <- normalize_direction(
        shared_row$gdm_frozen_direction[[1L]],
        "GDM"
    )

    permutation_rows[[index]] <- data.frame(
        canonical_key = key,
        feature_id = shared_row$feature_id[[1L]],
        collection = shared_row$collection[[1L]],
        rpl_direction = rpl_direction,
        gdm_direction = gdm_direction,
        direction_class = shared_row$direction_class[[1L]],
        original_rpl_size = program_recovery$common_testable_size[
            program_recovery$canonical_key == key &
                program_recovery$axis == "RPL"
        ][[1L]],
        original_gdm_size = program_recovery$common_testable_size[
            program_recovery$canonical_key == key &
                program_recovery$axis == "GDM"
        ][[1L]],
        common_testable_size = length(common_genes),
        matching_strata = length(stratum_counts),
        observed_coherence = observed_coherence,
        same_direction_fraction = same_direction_fraction,
        empirical_p_positive = p_positive,
        empirical_p_absolute = p_absolute,
        permutation_replicates = n_permutations,
        permutation_seed = permutation_seed,
        stringsAsFactors = FALSE,
        check.names = FALSE
    )
    null_summary_rows[[index]] <- data.frame(
        canonical_key = key,
        feature_id = shared_row$feature_id[[1L]],
        collection = shared_row$collection[[1L]],
        observed_coherence = observed_coherence,
        null_mean = mean(null_coherence),
        null_sd = stats::sd(null_coherence),
        null_q025 = unname(stats::quantile(null_coherence, 0.025)),
        null_q975 = unname(stats::quantile(null_coherence, 0.975)),
        null_min = min(null_coherence),
        null_max = max(null_coherence),
        null_ge_observed = n_ge_observed,
        null_abs_ge_observed = n_abs_ge_observed,
        permutation_replicates = n_permutations,
        stringsAsFactors = FALSE,
        check.names = FALSE
    )
    null_distributions[[index]] <- null_coherence
}

permutation_results <- do.call(rbind, permutation_rows)
null_summary <- do.call(rbind, null_summary_rows)
permutation_results$empirical_fdr <- stats::p.adjust(
    permutation_results$empirical_p_positive,
    method = "BH"
)
permutation_results$same_frozen_direction <- (
    permutation_results$rpl_direction == permutation_results$gdm_direction
)
permutation_results$positive_coherence <- (
    permutation_results$observed_coherence > 0
)
permutation_results$passes_permutation_and_fdr <- (
    permutation_results$same_frozen_direction &
        permutation_results$positive_coherence &
        permutation_results$empirical_fdr < fdr_threshold
)
permutation_results$correlation_matching_mode <- (
    "WGCNA_abs_kME_connectivity_strata_not_pairwise_correlation_spectrum"
)
permutation_results$evidence_boundary <- (
    "matched_null_exploratory_not_causal_or_clinically_actionable"
)
write_csv(
    permutation_results,
    file.path(table_dir, "week21_program_permutation_results.csv")
)
write_csv(
    null_summary,
    file.path(table_dir, "week21_null_coherence_summary.csv")
)

rpl_axis_row <- week19_axis[week19_axis$disease_scope == "RPL", , drop = FALSE]
gdm_axis_row <- week19_axis[week19_axis$disease_scope == "GDM", , drop = FALSE]
if (nrow(rpl_axis_row) != 1L || nrow(gdm_axis_row) != 1L) {
    stop("Expected one Week 19 axis row for each disease.")
}

evidence_rows <- vector(
    "list",
    nrow(permutation_results)
)
for (index in seq_len(nrow(permutation_results))) {
    result <- permutation_results[index, , drop = FALSE]
    key <- result$canonical_key[[1L]]
    feature_id <- result$feature_id[[1L]]
    collection <- result$collection[[1L]]

    week12_rows <- week12_evidence[
        normalize_symbol(week12_evidence$feature_id) == feature_id &
            trimws(week12_evidence$collection) == collection,
        ,
        drop = FALSE
    ]
    if (nrow(week12_rows) != 2L) {
        stop("Expected RPL and GDM Week 12 evidence for key: ", key)
    }
    rpl_week12 <- week12_rows[
        toupper(week12_rows$axis) == "RPL",
        ,
        drop = FALSE
    ]
    gdm_week12 <- week12_rows[
        toupper(week12_rows$axis) == "GDM",
        ,
        drop = FALSE
    ]
    if (nrow(rpl_week12) != 1L || nrow(gdm_week12) != 1L) {
        stop("Week 12 evidence axes are incomplete for key: ", key)
    }
    rpl_external <- as_logical_token(rpl_week12$direction_supported[[1L]])
    gdm_external <- as_logical_token(gdm_week12$direction_supported[[1L]])
    external_expression_layer <- rpl_external && gdm_external
    exploratory_direction_only_layer <- (
        (rpl_external || gdm_external) && !external_expression_layer
    )

    week15_row <- week15_evidence[
        normalize_symbol(week15_evidence$pathway) == feature_id &
            trimws(week15_evidence$collection) == collection,
        ,
        drop = FALSE
    ]
    if (nrow(week15_row) != 1L) {
        stop("Expected one Week 15 GDM program row for key: ", key)
    }
    gdm_stable_single_cell <- as_logical_token(
        week15_row$stable_program_localization[[1L]]
    )
    rpl_reliable_cell_layer <- as_logical_token(
        rpl_axis_row$reliable_cell_layer[[1L]]
    )
    gdm_reliable_cell_layer <- as_logical_token(
        gdm_axis_row$reliable_cell_layer[[1L]]
    )
    single_cell_layer <- (
        rpl_reliable_cell_layer &&
            gdm_reliable_cell_layer &&
            gdm_stable_single_cell
    )
    rpl_reliable_epigenetic_layer <- as_logical_token(
        rpl_axis_row$reliable_epigenetic_layer[[1L]]
    )
    gdm_reliable_epigenetic_layer <- as_logical_token(
        gdm_axis_row$reliable_epigenetic_layer[[1L]]
    )
    paired_expression_methylation_layer <- (
        rpl_reliable_epigenetic_layer && gdm_reliable_epigenetic_layer
    )

    gdm_external_methylation_rows <- week19_matrix[
        toupper(week19_matrix$disease_scope) == "GDM" &
            tolower(week19_matrix$evidence_layer) == "external_methylation",
        ,
        drop = FALSE
    ]
    rpl_external_methylation_rows <- week19_matrix[
        toupper(week19_matrix$disease_scope) == "RPL" &
            tolower(week19_matrix$evidence_layer) == "external_methylation",
        ,
        drop = FALSE
    ]
    external_methylation_layer <- (
        nrow(rpl_external_methylation_rows) > 0L &&
            nrow(gdm_external_methylation_rows) > 0L &&
            any(as_logical_token(rpl_external_methylation_rows$supports_M4)) &&
            any(as_logical_token(gdm_external_methylation_rows$supports_M4))
    )

    evidence_layer_count <- 1L +
        as.integer(external_expression_layer) +
        as.integer(exploratory_direction_only_layer) +
        as.integer(single_cell_layer) +
        as.integer(paired_expression_methylation_layer) +
        as.integer(external_methylation_layer)
    independent_evidence_layer_count <- (
        as.integer(external_expression_layer) +
            as.integer(single_cell_layer) +
            as.integer(paired_expression_methylation_layer) +
            as.integer(external_methylation_layer)
    )
    at_least_two_layers <- evidence_layer_count >= 2L
    at_least_one_independent <- independent_evidence_layer_count >= 1L
    final_candidate <- (
        result$passes_permutation_and_fdr[[1L]] &&
            at_least_two_layers &&
            at_least_one_independent
    )

    evidence_rows[[index]] <- data.frame(
        canonical_key = key,
        feature_id = feature_id,
        collection = collection,
        direction_class = result$direction_class[[1L]],
        observed_coherence = result$observed_coherence[[1L]],
        empirical_p_positive = result$empirical_p_positive[[1L]],
        empirical_fdr = result$empirical_fdr[[1L]],
        passes_permutation_and_fdr = result$passes_permutation_and_fdr[[1L]],
        rpl_external_direction_supported = rpl_external,
        gdm_external_direction_supported = gdm_external,
        external_expression_layer = external_expression_layer,
        exploratory_direction_only_layer = exploratory_direction_only_layer,
        rpl_single_cell_status = "not_met_week19_no_reliable_program_localization",
        gdm_single_cell_status = if (gdm_stable_single_cell) {
            "stable_program_localization"
        } else {
            as.character(week15_row$evidence_status[[1L]])
        },
        single_cell_layer = single_cell_layer,
        paired_expression_methylation_layer = (
            paired_expression_methylation_layer
        ),
        external_methylation_layer = external_methylation_layer,
        internal_cross_disease_discovery_layer = TRUE,
        evidence_layer_count = evidence_layer_count,
        independent_evidence_layer_count = independent_evidence_layer_count,
        at_least_two_evidence_layers = at_least_two_layers,
        at_least_one_independent_layer = at_least_one_independent,
        final_candidate = final_candidate,
        evidence_boundary = (
            "disease_level_exploratory_support_only_not_program_level_stable_replication"
        ),
        stringsAsFactors = FALSE,
        check.names = FALSE
    )
}
candidate_axis_evidence <- do.call(rbind, evidence_rows)

convergence_candidate_columns <- c(
    "canonical_key",
    "feature_id",
    "collection",
    "direction_class",
    "common_testable_size",
    "observed_coherence",
    "empirical_p_positive",
    "empirical_fdr",
    "passes_permutation_and_fdr",
    "evidence_layer_count",
    "independent_evidence_layer_count",
    "final_candidate"
)
convergence_candidates <- merge(
    permutation_results[, c(
        "canonical_key",
        "feature_id",
        "collection",
        "direction_class",
        "common_testable_size",
        "observed_coherence",
        "empirical_p_positive",
        "empirical_fdr",
        "passes_permutation_and_fdr"
    )],
    candidate_axis_evidence[, c(
        "canonical_key",
        "evidence_layer_count",
        "independent_evidence_layer_count",
        "final_candidate"
    )],
    by = "canonical_key",
    all.x = TRUE,
    sort = FALSE
)
convergence_candidates <- convergence_candidates[
    convergence_candidates$passes_permutation_and_fdr,
    convergence_candidate_columns,
    drop = FALSE
]
write_csv(
    convergence_candidates,
    file.path(table_dir, "week21_convergence_candidates.csv")
)
write_csv(
    candidate_axis_evidence,
    file.path(table_dir, "week21_candidate_axis_evidence.csv")
)

statistical_candidate_count <- sum(
    permutation_results$passes_permutation_and_fdr
)
final_candidate_count <- sum(candidate_axis_evidence$final_candidate)
if (final_candidate_count == 0L) {
    if (statistical_candidate_count == 0L) {
        m5_status <- "not_met_no_program_passed_permutation_and_FDR"
    } else {
        m5_status <- "not_met_evidence_layers_insufficient"
    }
} else if (final_candidate_count < minimum_candidate_axes) {
    m5_status <- "not_met_candidate_count_below_5"
} else if (final_candidate_count <= maximum_candidate_axes) {
    m5_status <- "met"
} else {
    m5_status <- "not_met_candidate_count_above_15"
}
shared_axis_status <- if (m5_status == "met") {
    "frozen_candidate_axes"
} else {
    "not_established"
}
paper_program_language <- if (m5_status == "met") {
    "shared_regulatory_programs"
} else {
    "parallel_tissue_programs"
}

m5_criterion_audit <- data.frame(
    criterion_id = c(
        "exact_key_shared_programs",
        "frozen_program_gmt_recovery",
        "permutation_replicates",
        "statistical_candidates",
        "final_candidates",
        "candidate_count_minimum",
        "candidate_count_maximum",
        "candidate_count_in_range",
        "all_final_candidates_same_direction",
        "all_final_candidates_fdr_lt_0.10",
        "all_final_candidates_at_least_two_layers",
        "all_final_candidates_at_least_one_independent_layer",
        "m5_status",
        "shared_axis_status",
        "paper_program_language"
    ),
    observed_value = c(
        as.character(length(exact_shared_keys)),
        as.character(nrow(program_recovery)),
        as.character(n_permutations),
        as.character(statistical_candidate_count),
        as.character(final_candidate_count),
        as.character(minimum_candidate_axes),
        as.character(maximum_candidate_axes),
        as.character(
            final_candidate_count >= minimum_candidate_axes &&
                final_candidate_count <= maximum_candidate_axes
        ),
        as.character(
            final_candidate_count > 0L &&
                all(
                    candidate_axis_evidence$direction_class[
                        candidate_axis_evidence$final_candidate
                    ] == "same_direction"
                )
        ),
        as.character(
            final_candidate_count > 0L &&
                all(
                    candidate_axis_evidence$empirical_fdr[
                        candidate_axis_evidence$final_candidate
                    ] < fdr_threshold
                )
        ),
        as.character(
            final_candidate_count > 0L &&
                all(
                    candidate_axis_evidence$at_least_two_evidence_layers[
                        candidate_axis_evidence$final_candidate
                    ]
                )
        ),
        as.character(
            final_candidate_count > 0L &&
                all(
                    candidate_axis_evidence$at_least_one_independent_layer[
                        candidate_axis_evidence$final_candidate
                    ]
                )
        ),
        m5_status,
        shared_axis_status,
        paper_program_language
    ),
    required_value = c(
        ">0 exact-key shared programs",
        "80 of 80 recovered",
        ">=10000",
        "candidate programs passing direction and FDR",
        "5-15 with required evidence layers",
        "5",
        "15",
        "TRUE",
        "TRUE when candidates exist",
        "TRUE when candidates exist",
        "TRUE when candidates exist",
        "TRUE when candidates exist",
        "met for shared regulatory programs",
        "frozen_candidate_axes only if M5 met",
        "shared_regulatory_programs only if M5 met"
    ),
    status = c(
        if (length(exact_shared_keys) > 0L) "pass" else "fail",
        if (nrow(program_recovery) == 80L) "pass" else "fail",
        if (n_permutations >= 10000L) "pass" else "fail",
        if (statistical_candidate_count > 0L) "observed" else "zero",
        if (final_candidate_count > 0L) "observed" else "zero",
        "threshold",
        "threshold",
        if (
            final_candidate_count >= minimum_candidate_axes &&
                final_candidate_count <= maximum_candidate_axes
        ) "pass" else "fail",
        if (
            final_candidate_count > 0L &&
                all(
                    candidate_axis_evidence$direction_class[
                        candidate_axis_evidence$final_candidate
                    ] == "same_direction"
                )
        ) "pass" else "fail",
        if (
            final_candidate_count > 0L &&
                all(
                    candidate_axis_evidence$empirical_fdr[
                        candidate_axis_evidence$final_candidate
                    ] < fdr_threshold
                )
        ) "pass" else "fail",
        if (
            final_candidate_count > 0L &&
                all(
                    candidate_axis_evidence$at_least_two_evidence_layers[
                        candidate_axis_evidence$final_candidate
                    ]
                )
        ) "pass" else "fail",
        if (
            final_candidate_count > 0L &&
                all(
                    candidate_axis_evidence$at_least_one_independent_layer[
                        candidate_axis_evidence$final_candidate
                    ]
                )
        ) "pass" else "fail",
        if (m5_status == "met") "pass" else "fail",
        if (shared_axis_status == "frozen_candidate_axes") "pass" else "fail",
        if (paper_program_language == "shared_regulatory_programs") {
            "shared_regulatory_programs"
        } else {
            "parallel_tissue_programs"
        }
    ),
    stringsAsFactors = FALSE,
    check.names = FALSE
)
write_csv(
    m5_criterion_audit,
    file.path(table_dir, "week21_m5_criterion_audit.csv")
)

settings <- list(
    project = "RSA_GDM_project",
    analysis_id = analysis_id,
    week = 21L,
    analysis_date = "2026-11-20",
    seed = permutation_seed,
    permutations = n_permutations,
    fdr_method = "BH",
    fdr_threshold = fdr_threshold,
    candidate_range = c(minimum_candidate_axes, maximum_candidate_axes),
    background = list(
        definition = "intersection of unique canonical DE gene symbols",
        observed_size = length(common_background)
    ),
    matching = list(
        expression = "within-disease tertiles of base_mean",
        correlation_proxy = "WGCNA abs(kME) low/high/not-in-network",
        joint_strata_maximum = 81L,
        pairwise_correlation_spectrum_matched = FALSE,
        limitation = paste0(
            "No common-sample cross-disease matrix was available; ",
            "WGCNA connectivity strata are an audited proxy."
        )
    ),
    statistic = list(
        gene_score = "sign(t) * qnorm((rank(abs(t)) - 0.5) / n)",
        program_score = "mean(RPL_score * GDM_score)",
        primary_p = "one-sided empirical positive-coherence P"
    ),
    exact_shared_keys = exact_shared_keys,
    statistical_candidate_count = statistical_candidate_count,
    final_candidate_count = final_candidate_count,
    m5_status = m5_status,
    shared_axis_status = shared_axis_status,
    paper_program_language = paper_program_language,
    mr_or_colocalization_executed = FALSE,
    direct_cross_tissue_raw_matrix_concatenation = FALSE
)
jsonlite::write_json(
    settings,
    path = file.path(log_dir, "week21_analysis_settings.json"),
    auto_unbox = TRUE,
    pretty = TRUE,
    digits = NA
)

figure_path <- file.path(
    figure_dir,
    "week21_permutation_and_m5_audit.png"
)
figure_temp_path <- tempfile(fileext = ".png")
png(
    filename = figure_temp_path,
    width = 3200,
    height = 1500,
    res = 300
)
par(
    mfrow = c(1, 3),
    mar = c(5.5, 4.5, 4.5, 1.2),
    las = 1,
    family = "sans"
)
colors <- c("#0072B2", "#D55E00")
x_limits <- range(unlist(null_distributions))
x_limits <- range(
    c(x_limits, permutation_results$observed_coherence)
)
for (index in seq_along(null_distributions)) {
    result <- permutation_results[index, , drop = FALSE]
    hist(
        null_distributions[[index]],
        breaks = 50,
        freq = FALSE,
        col = adjustcolor(colors[[index]], alpha.f = 0.28),
        border = "white",
        xlim = x_limits,
        main = result$feature_id[[1L]],
        xlab = "Matched-null cross-tissue coherence",
        ylab = "Density",
        cex.main = 0.95,
        cex.lab = 0.85,
        cex.axis = 0.78
    )
    abline(
        v = result$observed_coherence[[1L]],
        col = colors[[index]],
        lwd = 2.5,
        lty = 2
    )
    legend(
        "topleft",
        legend = c(
            "Matched null",
            sprintf(
                "Observed %.3f; P %.4g; FDR %.4g",
                result$observed_coherence[[1L]],
                result$empirical_p_positive[[1L]],
                result$empirical_fdr[[1L]]
            )
        ),
        fill = c(adjustcolor(colors[[index]], alpha.f = 0.28), NA),
        border = c("white", NA),
        lty = c(NA, 2),
        lwd = c(NA, 2.5),
        col = c(NA, colors[[index]]),
        bty = "n",
        cex = 0.72
    )
}

bar_values <- c(
    "Exact overlap" = length(exact_shared_keys),
    "Pass P/FDR" = statistical_candidate_count,
    "Evidence-ready" = final_candidate_count,
    "Minimum target" = minimum_candidate_axes
)
bar_colors <- c("#56B4E9", "#009E73", "#E69F00", "#999999")
barplot(
    bar_values,
    col = bar_colors,
    border = NA,
    ylim = c(0, max(bar_values) + 2),
    ylab = "Program count",
    main = "M5 candidate-axis audit",
    cex.names = 0.75,
    cex.main = 0.95,
    cex.axis = 0.78,
    cex.lab = 0.85
)
text(
    x = seq_along(bar_values),
    y = bar_values,
    labels = bar_values,
    pos = 3,
    cex = 0.8
)
legend(
    "topright",
    legend = c(
        if (m5_status == "met") "M5: met" else "M5: not met",
        if (paper_program_language == "shared_regulatory_programs") {
            "Claim: shared programs"
        } else {
            "Claim: parallel programs"
        }
    ),
    bty = "n",
    cex = 0.68
)
dev.off()
if (!file.copy(
    figure_temp_path,
    figure_path,
    overwrite = TRUE,
    copy.mode = FALSE
)) {
    stop("Failed to copy the Week 21 figure into the project.")
}
unlink(figure_temp_path, force = TRUE)

checks <- list()
add_check <- function(
    domain,
    check,
    expected,
    observed,
    pass,
    notes = ""
) {
    checks[[length(checks) + 1L]] <<- data.frame(
        domain = domain,
        check = check,
        expected = as.character(expected),
        observed = as.character(observed),
        status = if (isTRUE(pass)) "pass" else "fail",
        notes = notes,
        stringsAsFactors = FALSE,
        check.names = FALSE
    )
}

add_check(
    "input",
    "All 13 input audits pass",
    "13 of 13",
    paste0(sum(input_integrity$status == "pass"), " of ", nrow(input_integrity)),
    all(input_integrity$status == "pass")
)
add_check(
    "inventory",
    "RPL frozen program count",
    42L,
    sum(inventory$axis == "RPL"),
    sum(inventory$axis == "RPL") == 42L
)
add_check(
    "inventory",
    "GDM frozen program count",
    38L,
    sum(inventory$axis == "GDM"),
    sum(inventory$axis == "GDM") == 38L
)
add_check(
    "inventory",
    "Exact-key shared program count matches Week 20",
    length(signed_shared_keys),
    length(exact_shared_keys),
    identical(exact_shared_keys, signed_shared_keys)
)
add_check(
    "mapping",
    "All frozen programs recovered from GMT",
    80L,
    length(unique(program_recovery$record_id)),
    length(unique(program_recovery$record_id)) == 80L
)
add_check(
    "background",
    "Common testable gene background",
    expected_background_size,
    length(common_background),
    length(common_background) == expected_background_size,
    paste0("Observed background size=", length(common_background))
)
add_check(
    "permutation",
    "Every exact shared program has testable genes",
    "all > 0",
    paste(permutation_results$common_testable_size, collapse = ";"),
    all(permutation_results$common_testable_size > 0L)
)
add_check(
    "permutation",
    "Permutation replicate count",
    n_permutations,
    unique(permutation_results$permutation_replicates),
    all(permutation_results$permutation_replicates == n_permutations)
)
add_check(
    "permutation",
    "All matched-null values are finite",
    "TRUE",
    all(vapply(null_distributions, function(x) all(is.finite(x)), logical(1))),
    all(vapply(null_distributions, function(x) all(is.finite(x)), logical(1)))
)
add_check(
    "permutation",
    "Empirical P values are in (0, 1]",
    "TRUE",
    all(
        permutation_results$empirical_p_positive > 0 &
            permutation_results$empirical_p_positive <= 1
    ),
    all(
        permutation_results$empirical_p_positive > 0 &
            permutation_results$empirical_p_positive <= 1
    )
)
add_check(
    "permutation",
    "FDR vector length equals tested programs",
    nrow(permutation_results),
    length(permutation_results$empirical_fdr),
    length(permutation_results$empirical_fdr) == nrow(permutation_results)
)
add_check(
    "candidate",
    "Statistical candidates equal permutation/FDR passes",
    statistical_candidate_count,
    nrow(convergence_candidates),
    statistical_candidate_count == nrow(convergence_candidates)
)
add_check(
    "candidate",
    "Final candidate count equals evidence table",
    final_candidate_count,
    sum(candidate_axis_evidence$final_candidate),
    final_candidate_count == sum(candidate_axis_evidence$final_candidate)
)
add_check(
    "m5",
    "M5 decision matches frozen candidate rule",
    m5_status,
    m5_status,
    if (statistical_candidate_count == 0L) {
        m5_status == "not_met_no_program_passed_permutation_and_FDR"
    } else if (final_candidate_count < minimum_candidate_axes) {
        m5_status %in% c(
            "not_met_candidate_count_below_5",
            "not_met_evidence_layers_insufficient"
        )
    } else {
        m5_status %in% c(
            "met",
            "not_met_candidate_count_above_15"
        )
    }
)
add_check(
    "m5",
    "Shared axis status follows M5",
    if (m5_status == "met") {
        "frozen_candidate_axes"
    } else {
        "not_established"
    },
    shared_axis_status,
    identical(
        shared_axis_status,
        if (m5_status == "met") {
            "frozen_candidate_axes"
        } else {
            "not_established"
        }
    )
)
add_check(
    "m5",
    "Paper program language follows M5",
    if (m5_status == "met") {
        "shared_regulatory_programs"
    } else {
        "parallel_tissue_programs"
    },
    paper_program_language,
    identical(
        paper_program_language,
        if (m5_status == "met") {
            "shared_regulatory_programs"
        } else {
            "parallel_tissue_programs"
        }
    )
)
add_check(
    "scope",
    "No cross-disease raw matrix concatenation",
    FALSE,
    FALSE,
    TRUE,
    "Only signed summary tables and GMT files were read."
)
add_check(
    "scope",
    "No MR or colocalization executed",
    FALSE,
    FALSE,
    TRUE
)
add_check(
    "matching",
    "Pairwise correlation-spectrum match explicitly not claimed",
    FALSE,
    FALSE,
    all(
        permutation_results$correlation_matching_mode ==
            "WGCNA_abs_kME_connectivity_strata_not_pairwise_correlation_spectrum"
    )
)
add_check(
    "figure",
    "Week 21 audit figure is non-empty",
    ">10000 bytes",
    file.info(figure_path)$size,
    file.exists(figure_path) && file.info(figure_path)$size > 10000L
)

validation <- do.call(rbind, checks)
validation$check_id <- sprintf("W21_CHK_%02d", seq_len(nrow(validation)))
validation <- validation[, c(
    "check_id",
    "domain",
    "check",
    "expected",
    "observed",
    "status",
    "notes"
)]
write_csv(
    validation,
    file.path(table_dir, "week21_validation.csv")
)
if (any(validation$status != "pass")) {
    stop("Week 21 technical validation failed.")
}

manifest_paths_for_run <- c(
    "analysis/06_integration/71_week21_program_permutation.R",
    "docs/week21_analysis_plan.md",
    input_specs$path,
    "results/tables/week21_frozen_program_gene_mapping.csv",
    "results/tables/week21_matching_background.csv",
    "results/tables/week21_program_permutation_results.csv",
    "results/tables/week21_null_coherence_summary.csv",
    "results/tables/week21_convergence_candidates.csv",
    "results/tables/week21_candidate_axis_evidence.csv",
    "results/tables/week21_m5_criterion_audit.csv",
    "results/tables/week21_input_integrity_audit.csv",
    "results/tables/week21_validation.csv",
    "results/logs/week21/week21_analysis_settings.json",
    "figures/week21_permutation_and_m5_audit.png"
)
if (any(!file.exists(manifest_paths_for_run))) {
    stop("A Week 21 run-manifest artifact is missing.")
}
run_manifest <- data.frame(
    artifact_type = c(
        "analysis_script",
        "analysis_plan",
        rep("input", nrow(input_specs)),
        rep("table", 9L),
        "settings",
        "figure"
    ),
    path = manifest_paths_for_run,
    bytes = as.numeric(file.info(manifest_paths_for_run)$size),
    sha256 = vapply(
        manifest_paths_for_run,
        sha256_file,
        character(1)
    ),
    stringsAsFactors = FALSE,
    check.names = FALSE
)
write_csv(
    run_manifest,
    file.path(table_dir, "week21_run_manifest.csv")
)

cat("Week 21 analysis complete.\n")
cat("Exact shared programs:", length(exact_shared_keys), "\n")
cat("Common background genes:", length(common_background), "\n")
cat("Permutations per program:", n_permutations, "\n")
cat("Statistical candidates:", statistical_candidate_count, "\n")
cat("Final candidates:", final_candidate_count, "\n")
cat("M5:", m5_status, "\n")
cat("Shared axis:", shared_axis_status, "\n")
cat("Paper language:", paper_program_language, "\n")
cat("Validation failures:", sum(validation$status != "pass"), "\n")
