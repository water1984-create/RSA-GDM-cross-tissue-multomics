#!/usr/bin/env Rscript

suppressPackageStartupMessages({
    library(coloc)
    library(data.table)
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
    stop("Run the Week 24 analysis from the RSA_GDM_project root.")
}

gwas_path <- file.path(
    "data",
    "raw",
    "gwas",
    "GCST011887",
    "33239672-GCST011887-EFO_0006923.h.tsv.gz"
)
gwas_region_path <- file.path(
    "data",
    "processed",
    "week24",
    "GCST011887.candidate_regions.tsv.gz"
)
gwas_filter_manifest_path <- file.path(
    "results",
    "logs",
    "week24",
    "week24_gwas_region_filter_manifest.json"
)
eqtl_path <- file.path(
    "data",
    "processed",
    "week24",
    "QTD000346.candidate_regions.tsv.gz"
)
candidate_path <- file.path(
    "data",
    "metadata",
    "week23_candidate_gene_grch38.csv"
)
eqtl_fetch_audit_path <- file.path(
    "results",
    "tables",
    "week24_eqtl_region_fetch_audit.csv"
)
eqtl_fetch_manifest_path <- file.path(
    "data",
    "processed",
    "week24",
    "week24_qtd_fetch_manifest.json"
)
eqtl_index_path <- file.path(
    "data",
    "raw",
    "eqtl",
    "QTD000346",
    "QTD000346.all.tsv.gz.tbi"
)

expected_gwas_bytes <- 934858965
expected_gwas_md5 <- "04589db0976d262d31c54e84f36dcbab"
expected_outcome_n <- 150965L
expected_cases <- 750L
expected_controls <- 150215L
expected_eqtl_n <- 129L
minimum_common_snps <- 50L
primary_p12 <- 1e-5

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

safe_maf <- function(value) {
    value <- suppressWarnings(as.numeric(value))
    value[!is.finite(value)] <- NA_real_
    value <- pmin(value, 1 - value)
    value[value <= 0 | value > 0.5] <- NA_real_
    value
}

clean_allele <- function(value) {
    value <- toupper(trimws(as.character(value)))
    value[!value %in% c("A", "C", "G", "T")] <- NA_character_
    value
}

valid_rsid <- function(value) {
    value <- as.character(value)
    value[!grepl("^rs[0-9]+$", value, ignore.case = TRUE)] <- NA_character_
    toupper(value)
}

prepare_snps <- function(
    data,
    chr_column,
    pos_column,
    effect_column,
    other_column,
    rsid_column,
    maf_column,
    p_column,
    beta_column = NULL,
    se_column = NULL
) {
    snps <- data.table::as.data.table(data)
    chr <- as.character(snps[[chr_column]])
    pos <- suppressWarnings(as.integer(snps[[pos_column]]))
    effect <- clean_allele(snps[[effect_column]])
    other <- clean_allele(snps[[other_column]])
    allele1 <- ifelse(
        !is.na(effect) & !is.na(other),
        pmin(effect, other, na.rm = FALSE),
        NA_character_
    )
    allele2 <- ifelse(
        !is.na(effect) & !is.na(other),
        pmax(effect, other, na.rm = FALSE),
        NA_character_
    )
    rsid <- valid_rsid(snps[[rsid_column]])
    site_key <- paste(chr, pos, allele1, allele2, sep = ":")
    key <- ifelse(!is.na(rsid), rsid, site_key)

    prepared <- data.table::data.table(
        snp = key,
        chr = chr,
        pos = pos,
        allele1 = allele1,
        allele2 = allele2,
        maf = safe_maf(snps[[maf_column]]),
        pvalue = suppressWarnings(as.numeric(snps[[p_column]]))
    )
    if (!is.null(beta_column)) {
        prepared[, beta := suppressWarnings(as.numeric(snps[[beta_column]]))]
    }
    if (!is.null(se_column)) {
        prepared[, se := suppressWarnings(as.numeric(snps[[se_column]]))]
    }

    prepared <- prepared[
        !is.na(snp) &
            !is.na(chr) &
            is.finite(pos) &
            !is.na(allele1) &
            !is.na(allele2) &
            is.finite(pvalue) &
            pvalue > 0 &
            pvalue <= 1
    ]

    duplicate_snp <- unique(prepared$snp[
        duplicated(prepared$snp) |
            duplicated(prepared$snp, fromLast = TRUE)
    ])
    ambiguous <- if (length(duplicate_snp) > 0L) {
        prepared[
            snp %in% duplicate_snp,
            .(
                n_positions = data.table::uniqueN(pos),
                n_allele_sets = data.table::uniqueN(
                    paste(allele1, allele2, sep = "/")
                )
            ),
            by = snp
        ][n_positions > 1L | n_allele_sets > 1L]
    } else {
        data.table::data.table(
            snp = character(),
            n_positions = integer(),
            n_allele_sets = integer()
        )
    }
    prepared <- prepared[!snp %in% ambiguous$snp]
    prepared <- unique(prepared, by = "snp")
    list(
        data = prepared,
        input_rows = nrow(data),
        kept_rows = nrow(prepared),
        ambiguous_keys = nrow(ambiguous)
    )
}

label_coloc <- function(pp_h1, pp_h2, pp_h3, pp_h4) {
    if (is.na(pp_h4)) {
        return("not_evaluable")
    }
    if (pp_h4 > 0.8) {
        return("strong_restricted_exploratory_colocalization")
    }
    if (pp_h4 >= 0.5) {
        return("suggestive_restricted_exploratory_colocalization")
    }
    if (!is.na(pp_h3) && pp_h3 > 0.8) {
        return("distinct_causal_variants_favored")
    }
    if (!is.na(pp_h2) && pp_h2 > 0.8) {
        return("eqtl_only_signal_favored")
    }
    if (!is.na(pp_h1) && pp_h1 > 0.8) {
        return("gwas_only_signal_favored")
    }
    "inconclusive"
}

empty_result <- function(
    status,
    shared = NA_integer_,
    palindromic = NA_integer_
) {
    list(
        status = status,
        n_shared = shared,
        n_palindromic_shared = palindromic,
        pp = rep(NA_real_, 5L),
        label = "not_evaluable"
    )
}

run_coloc <- function(
    disease_snps,
    eqtl_snps,
    p12 = primary_p12
) {
    if (nrow(disease_snps) == 0L || nrow(eqtl_snps) == 0L) {
        return(empty_result("insufficient_shared_snps", 0L, 0L))
    }
    shared <- merge(
        disease_snps[
            ,
            .(snp, disease_pos = pos, disease_maf = maf, disease_p = pvalue,
              disease_a1 = allele1, disease_a2 = allele2)
        ],
        eqtl_snps[
            ,
            .(snp, eqtl_pos = pos, eqtl_maf = maf, eqtl_beta = beta,
              eqtl_se = se, eqtl_a1 = allele1, eqtl_a2 = allele2)
        ],
        by = "snp",
        all = FALSE
    )
    shared <- shared[
        disease_pos == eqtl_pos &
            disease_a1 == eqtl_a1 &
            disease_a2 == eqtl_a2 &
            is.finite(disease_maf) &
            is.finite(eqtl_maf) &
            is.finite(disease_p) &
            is.finite(eqtl_beta) &
            is.finite(eqtl_se) &
            eqtl_se > 0
    ]
    shared <- unique(shared, by = "snp")
    n_palindromic <- sum(
        (shared$disease_a1 == "A" & shared$disease_a2 == "T") |
            (shared$disease_a1 == "C" & shared$disease_a2 == "G")
    )
    if (nrow(shared) < minimum_common_snps) {
        return(empty_result(
            "insufficient_shared_snps",
            nrow(shared),
            n_palindromic
        ))
    }

    dataset_disease <- list(
        snp = shared$snp,
        pvalues = shared$disease_p,
        N = expected_outcome_n,
        MAF = pmin(shared$disease_maf, 1 - shared$disease_maf),
        type = "cc",
        s = expected_cases / expected_outcome_n
    )
    dataset_eqtl <- list(
        snp = shared$snp,
        beta = shared$eqtl_beta,
        varbeta = shared$eqtl_se^2,
        MAF = pmin(shared$eqtl_maf, 1 - shared$eqtl_maf),
        N = expected_eqtl_n,
        type = "quant",
        sdY = 1
    )
    fit <- tryCatch(
        suppressWarnings(coloc::coloc.abf(
            dataset_disease,
            dataset_eqtl,
            p1 = 1e-4,
            p2 = 1e-4,
            p12 = p12
        )),
        error = function(error) error
    )
    if (inherits(fit, "error")) {
        return(empty_result(
            paste0("coloc_error:", conditionMessage(fit)),
            nrow(shared),
            n_palindromic
        ))
    }
    summary <- fit$summary
    pp <- as.numeric(summary[c(
        "PP.H0.abf",
        "PP.H1.abf",
        "PP.H2.abf",
        "PP.H3.abf",
        "PP.H4.abf"
    )])
    if (any(!is.finite(pp)) || abs(sum(pp) - 1) > 1e-6) {
        return(empty_result(
            "coloc_posterior_invalid",
            nrow(shared),
            n_palindromic
        ))
    }
    list(
        status = "evaluated",
        n_shared = nrow(shared),
        n_palindromic_shared = n_palindromic,
        pp = pp,
        label = label_coloc(pp[[2L]], pp[[3L]], pp[[4L]], pp[[5L]])
    )
}

result_frame <- function(
    candidate,
    analysis_layer,
    window_bp,
    p12,
    result,
    eqtl_resource = "QTD000346.all_remote_range"
) {
    denominator <- if (
        is.finite(result$pp[[4L]]) && is.finite(result$pp[[5L]])
    ) {
        result$pp[[4L]] + result$pp[[5L]]
    } else {
        NA_real_
    }
    data.frame(
        candidate_order = candidate$candidate_order,
        gene_symbol = candidate$gene_symbol,
        ensembl_gene_id = candidate$ensembl_gene_id,
        outcome = "GCST011887",
        eqtl_dataset = "QTD000346",
        eqtl_resource = eqtl_resource,
        analysis_layer = analysis_layer,
        chr = candidate$chr,
        tss = candidate$tss,
        window_bp = window_bp,
        mhc_region = candidate$mhc_region,
        n_shared_snps = result$n_shared,
        minimum_common_snps = minimum_common_snps,
        beta_input = "gwas_pvalue_eqtl_beta",
        p12 = p12,
        PP.H0 = result$pp[[1L]],
        PP.H1 = result$pp[[2L]],
        PP.H2 = result$pp[[3L]],
        PP.H3 = result$pp[[4L]],
        PP.H4 = result$pp[[5L]],
        PP.H4_over_H3_H4 = if (
            is.finite(denominator) && denominator > 0
        ) result$pp[[5L]] / denominator else NA_real_,
        coloc_status = result$status,
        evidence_label = result$label,
        ancestry_tissue_flag = "restricted_exploratory_ancestry_and_tissue_mismatch",
        stringsAsFactors = FALSE,
        check.names = FALSE
    )
}

if (!file.exists(gwas_path)) {
    stop("The complete GCST011887 harmonised outcome file is missing.")
}
if (!file.exists(gwas_region_path)) {
    stop("The audited GCST011887 candidate-region subset is missing.")
}
if (!file.exists(gwas_filter_manifest_path)) {
    stop("The GCST011887 region-filter manifest is missing.")
}
if (!file.exists(eqtl_path)) {
    stop("The staged QTD000346 candidate-region file is missing.")
}
if (!file.exists(eqtl_fetch_audit_path)) {
    stop("The QTD000346 region fetch audit is missing.")
}
if (!file.exists(eqtl_fetch_manifest_path)) {
    stop("The QTD000346 fetch manifest is missing.")
}

gwas_bytes <- file.info(gwas_path)$size
gwas_md5 <- tolower(unname(tools::md5sum(gwas_path)))
gwas_sha256 <- sha256_file(gwas_path)
gwas_size_pass <- unname(gwas_bytes == expected_gwas_bytes)
gwas_md5_pass <- identical(gwas_md5, expected_gwas_md5)

gwas_header_connection <- gzfile(gwas_path, "rt")
gwas_header <- readLines(gwas_header_connection, n = 1L, warn = FALSE)
close(gwas_header_connection)
gwas_header_fields <- strsplit(gwas_header, "\t", fixed = TRUE)[[1L]]
required_gwas_fields <- c(
    "hm_rsid",
    "hm_chrom",
    "hm_pos",
    "hm_other_allele",
    "hm_effect_allele",
    "hm_effect_allele_frequency",
    "p_value",
    "effect_allele",
    "other_allele",
    "effect_allele_frequency"
)
missing_gwas_fields <- setdiff(required_gwas_fields, gwas_header_fields)
if (length(missing_gwas_fields) > 0L) {
    stop(
        "GCST011887 is missing required fields: ",
        paste(missing_gwas_fields, collapse = ", ")
    )
}

gwas_filter_manifest <- jsonlite::fromJSON(
    gwas_filter_manifest_path,
    simplifyVector = TRUE
)
if (!identical(gwas_filter_manifest$input_sha256, gwas_sha256)) {
    stop("The region-filter manifest input SHA256 does not match GWAS.")
}
if (as.numeric(gwas_filter_manifest$input_bytes) != as.numeric(gwas_bytes)) {
    stop("The region-filter manifest input size does not match GWAS.")
}
gwas_region_sha256 <- sha256_file(gwas_region_path)
if (!identical(
    gwas_filter_manifest$output_sha256,
    gwas_region_sha256
)) {
    stop("The candidate-region subset SHA256 does not match its manifest.")
}

gwas_raw <- data.table::fread(
    gwas_region_path,
    data.table = TRUE,
    showProgress = FALSE
)
gwas_rows <- as.integer(gwas_filter_manifest$input_rows)
gwas_region_rows <- nrow(gwas_raw)
if (
    gwas_region_rows !=
        as.integer(gwas_filter_manifest$selected_rows)
) {
    stop("The candidate-region subset row count does not match its manifest.")
}

gwas <- data.table::data.table(
    chr = as.character(gwas_raw$hm_chrom),
    pos = suppressWarnings(as.integer(gwas_raw$hm_pos)),
    effect_allele = ifelse(
        !is.na(gwas_raw$hm_effect_allele),
        gwas_raw$hm_effect_allele,
        gwas_raw$effect_allele
    ),
    other_allele = ifelse(
        !is.na(gwas_raw$hm_other_allele),
        gwas_raw$hm_other_allele,
        gwas_raw$other_allele
    ),
    rsid = ifelse(
        !is.na(gwas_raw$hm_rsid) & gwas_raw$hm_rsid != "",
        gwas_raw$hm_rsid,
        gwas_raw$variant_id
    ),
    effect_allele_frequency = ifelse(
        is.finite(gwas_raw$hm_effect_allele_frequency),
        gwas_raw$hm_effect_allele_frequency,
        gwas_raw$effect_allele_frequency
    ),
    pvalue = gwas_raw$p_value,
    beta = gwas_raw$beta,
    standard_error = gwas_raw$standard_error
)
rm(gwas_raw)
gc()

disease_prepared <- prepare_snps(
    gwas,
    chr_column = "chr",
    pos_column = "pos",
    effect_column = "effect_allele",
    other_column = "other_allele",
    rsid_column = "rsid",
    maf_column = "effect_allele_frequency",
    p_column = "pvalue",
    beta_column = "beta",
    se_column = "standard_error"
)
disease_snps <- disease_prepared$data
ambiguous_disease_keys <- disease_prepared$ambiguous_keys
rm(disease_prepared)
rm(gwas)
gc()

eqtl_header_connection <- gzfile(eqtl_path, "rt")
eqtl_header <- readLines(eqtl_header_connection, n = 1L, warn = FALSE)
close(eqtl_header_connection)
eqtl_header_fields <- strsplit(eqtl_header, "\t", fixed = TRUE)[[1L]]
required_eqtl_fields <- c(
    "candidate_order",
    "gene_symbol",
    "ensembl_gene_id",
    "region_chr",
    "region_start",
    "region_end",
    "molecular_trait_id",
    "chromosome",
    "position",
    "ref",
    "alt",
    "variant",
    "rsid",
    "maf",
    "pvalue",
    "beta",
    "se",
    "type"
)
missing_eqtl_fields <- setdiff(required_eqtl_fields, eqtl_header_fields)
if (length(missing_eqtl_fields) > 0L) {
    stop(
        "The staged QTD000346 file is missing fields: ",
        paste(missing_eqtl_fields, collapse = ", ")
    )
}
eqtl_raw <- data.table::fread(
    eqtl_path,
    data.table = TRUE,
    showProgress = FALSE
)
eqtl_rows <- nrow(eqtl_raw)
eqtl_raw[, candidate_order := as.integer(candidate_order)]
eqtl_raw[, position := as.integer(position)]
eqtl_raw[, chromosome := as.character(chromosome)]

fetch_manifest <- jsonlite::fromJSON(
    eqtl_fetch_manifest_path,
    simplifyVector = TRUE
)
fetch_audit <- read_csv_utf8(eqtl_fetch_audit_path)
candidate_map <- data.table::as.data.table(read_csv_utf8(candidate_path))
if (nrow(candidate_map) != 80L) {
    stop("LOCK-v1 candidate map must contain 80 rows.")
}

candidate_map[
    ,
    candidate_order := as.integer(candidate_order)
][
    ,
    chr := as.character(chr)
][
    ,
    start := suppressWarnings(as.integer(start))
][
    ,
    end := suppressWarnings(as.integer(end))
][
    ,
    strand := suppressWarnings(as.integer(strand))
][
    ,
    mapped := mapping_status == "mapped_grch38" &
        !is.na(ensembl_gene_id) &
        ensembl_gene_id != "" &
        !is.na(chr) &
        !is.na(start) &
        !is.na(end) &
        !is.na(strand)
][
    ,
    tss := data.table::fifelse(strand == 1L, start, end)
][
    ,
    autosomal := mapped & grepl("^[0-9]+$", chr) &
        as.integer(chr) >= 1L & as.integer(chr) <= 22L
][
    ,
    mhc_region := autosomal & chr == "6" &
        start <= 35000000L & end >= 25000000L
]

region_audit_rows <- vector("list", nrow(candidate_map))
for (index in seq_len(nrow(candidate_map))) {
    candidate <- candidate_map[index]
    fetch_row <- fetch_audit[
        as.integer(fetch_audit$candidate_order) ==
            candidate$candidate_order,
        ,
        drop = FALSE
    ]
    eqtl_status <- if (nrow(fetch_row) == 1L) {
        fetch_row$query_status[[1L]]
    } else {
        "missing_fetch_audit"
    }
    main_start <- if (isTRUE(candidate$mapped)) {
        max(1L, candidate$tss - 1000000L)
    } else {
        NA_integer_
    }
    main_end <- if (isTRUE(candidate$mapped)) {
        candidate$tss + 1000000L
    } else {
        NA_integer_
    }
    staged_start <- if (isTRUE(candidate$mapped)) {
        max(1L, candidate$tss - 2000000L)
    } else {
        NA_integer_
    }
    staged_end <- if (isTRUE(candidate$mapped)) {
        candidate$tss + 2000000L
    } else {
        NA_integer_
    }
    main_status <- if (!isTRUE(candidate$mapped)) {
        "not_queried_gene_not_mapped"
    } else if (!isTRUE(candidate$autosomal)) {
        "not_queried_non_autosomal"
    } else if (isTRUE(candidate$mhc_region)) {
        "excluded_mhc_primary_sensitivity_only"
    } else if (
        eqtl_status %in% c("fetched_gene_snps", "fetched_no_gene_snps")
    ) {
        "eligible_for_primary_coloc"
    } else {
        "not_evaluable_eqtl_region_fetch"
    }
    n_eqtl_1m <- if (isTRUE(candidate$mapped)) {
        uniqueN(eqtl_raw[
            candidate_order == candidate$candidate_order &
                position >= main_start &
                position <= main_end &
                type == "SNP",
            variant
        ])
    } else {
        0L
    }
    n_eqtl_2m <- if (isTRUE(candidate$mapped)) {
        uniqueN(eqtl_raw[
            candidate_order == candidate$candidate_order &
                position >= staged_start &
                position <= staged_end &
                type == "SNP",
            variant
        ])
    } else {
        0L
    }
    region_audit_rows[[index]] <- data.frame(
        candidate_order = candidate$candidate_order,
        gene_symbol = candidate$gene_symbol,
        ensembl_gene_id = candidate$ensembl_gene_id,
        mapping_status = candidate$mapping_status,
        chr = candidate$chr,
        tss = candidate$tss,
        autosomal = candidate$autosomal,
        mhc_region = candidate$mhc_region,
        main_region_start = main_start,
        main_region_end = main_end,
        staged_region_start = staged_start,
        staged_region_end = staged_end,
        eqtl_fetch_status = eqtl_status,
        n_staged_eqtl_snps_1m = n_eqtl_1m,
        n_staged_eqtl_snps_2m = n_eqtl_2m,
        primary_layer_status = main_status,
        stringsAsFactors = FALSE,
        check.names = FALSE
    )
}
region_audit <- do.call(rbind, region_audit_rows)

allele_audit_rows <- vector("list", nrow(candidate_map))
primary_rows <- vector("list", nrow(candidate_map))
prior_rows <- list()
window_rows <- list()
mhc_rows <- list()

for (index in seq_len(nrow(candidate_map))) {
    candidate <- candidate_map[index]
    primary_palindromic <- NA_integer_
    primary_row <- data.frame(
        candidate_order = candidate$candidate_order,
        gene_symbol = candidate$gene_symbol,
        ensembl_gene_id = candidate$ensembl_gene_id,
        outcome = "GCST011887",
        eqtl_dataset = "QTD000346",
        eqtl_resource = "QTD000346.all_remote_range",
        analysis_layer = "primary_1mb",
        chr = candidate$chr,
        tss = candidate$tss,
        window_bp = 1000000L,
        mhc_region = candidate$mhc_region,
        n_shared_snps = NA_integer_,
        minimum_common_snps = minimum_common_snps,
        beta_input = "gwas_pvalue_eqtl_beta",
        p12 = primary_p12,
        PP.H0 = NA_real_,
        PP.H1 = NA_real_,
        PP.H2 = NA_real_,
        PP.H3 = NA_real_,
        PP.H4 = NA_real_,
        PP.H4_over_H3_H4 = NA_real_,
        coloc_status = "",
        evidence_label = "not_evaluable",
        ancestry_tissue_flag =
            "restricted_exploratory_ancestry_and_tissue_mismatch",
        stringsAsFactors = FALSE,
        check.names = FALSE
    )

    if (!isTRUE(candidate$mapped)) {
        primary_row$coloc_status <- "not_queried_gene_not_mapped"
    } else if (!isTRUE(candidate$autosomal)) {
        primary_row$coloc_status <- "not_queried_non_autosomal"
    } else if (isTRUE(candidate$mhc_region)) {
        primary_row$coloc_status <- "excluded_mhc_primary_sensitivity_only"
    } else {
        disease_region <- disease_snps[
            chr == candidate$chr &
                pos >= max(1L, candidate$tss - 1000000L) &
                pos <= candidate$tss + 1000000L
        ]
        eqtl_region <- eqtl_raw[
            candidate_order == candidate$candidate_order &
                chromosome == candidate$chr &
                position >= max(1L, candidate$tss - 1000000L) &
                position <= candidate$tss + 1000000L &
                type == "SNP"
        ]
        eqtl_prepared <- prepare_snps(
            eqtl_region,
            chr_column = "chromosome",
            pos_column = "position",
            effect_column = "alt",
            other_column = "ref",
            rsid_column = "rsid",
            maf_column = "maf",
            p_column = "pvalue",
            beta_column = "beta",
            se_column = "se"
        )
        eqtl_snps <- eqtl_prepared$data
        result <- run_coloc(disease_region, eqtl_snps, primary_p12)
        primary_palindromic <- result$n_palindromic_shared
        populated <- result_frame(
            candidate,
            analysis_layer = "primary_1mb",
            window_bp = 1000000L,
            p12 = primary_p12,
            result = result
        )
        primary_row <- populated
        if (identical(result$status, "evaluated")) {
            for (prior in c(1e-6, 1e-4)) {
                prior_result <- run_coloc(
                    disease_region,
                    eqtl_snps,
                    p12 = prior
                )
                prior_rows[[length(prior_rows) + 1L]] <- result_frame(
                    candidate,
                    analysis_layer = "prior_sensitivity",
                    window_bp = 1000000L,
                    p12 = prior,
                    result = prior_result
                )
            }
        }
        for (window in c(500000L, 2000000L)) {
            window_disease <- disease_snps[
                chr == candidate$chr &
                    pos >= max(1L, candidate$tss - window) &
                    pos <= candidate$tss + window
            ]
            window_eqtl <- eqtl_raw[
                candidate_order == candidate$candidate_order &
                    chromosome == candidate$chr &
                    position >= max(1L, candidate$tss - window) &
                    position <= candidate$tss + window &
                    type == "SNP"
            ]
            window_prepared <- prepare_snps(
                window_eqtl,
                chr_column = "chromosome",
                pos_column = "position",
                effect_column = "alt",
                other_column = "ref",
                rsid_column = "rsid",
                maf_column = "maf",
                p_column = "pvalue",
                beta_column = "beta",
                se_column = "se"
            )
            window_result <- run_coloc(
                window_disease,
                window_prepared$data,
                primary_p12
            )
            window_rows[[length(window_rows) + 1L]] <- result_frame(
                candidate,
                analysis_layer = paste0("window_", window),
                window_bp = window,
                p12 = primary_p12,
                result = window_result
            )
        }
    }

    if (isTRUE(candidate$mhc_region)) {
        disease_region <- disease_snps[
            chr == candidate$chr &
                pos >= max(1L, candidate$tss - 1000000L) &
                pos <= candidate$tss + 1000000L
        ]
        eqtl_region <- eqtl_raw[
            candidate_order == candidate$candidate_order &
                chromosome == candidate$chr &
                position >= max(1L, candidate$tss - 1000000L) &
                position <= candidate$tss + 1000000L &
                type == "SNP"
        ]
        eqtl_prepared <- prepare_snps(
            eqtl_region,
            chr_column = "chromosome",
            pos_column = "position",
            effect_column = "alt",
            other_column = "ref",
            rsid_column = "rsid",
            maf_column = "maf",
            p_column = "pvalue",
            beta_column = "beta",
            se_column = "se"
        )
        mhc_result <- run_coloc(
            disease_region,
            eqtl_prepared$data,
            primary_p12
        )
        mhc_rows[[length(mhc_rows) + 1L]] <- result_frame(
            candidate,
            analysis_layer = "mhc_sensitivity",
            window_bp = 1000000L,
            p12 = primary_p12,
            result = mhc_result
        )
        allele_audit_rows[[index]] <- data.frame(
            candidate_order = candidate$candidate_order,
            gene_symbol = candidate$gene_symbol,
            ensembl_gene_id = candidate$ensembl_gene_id,
            analysis_layer = "mhc_sensitivity",
            disease_input_rows = nrow(disease_region),
            eqtl_input_rows = eqtl_prepared$input_rows,
            disease_unique_snps = nrow(disease_region),
            eqtl_unique_snps = nrow(eqtl_prepared$data),
            ambiguous_disease_keys = ambiguous_disease_keys,
            ambiguous_eqtl_keys = eqtl_prepared$ambiguous_keys,
            n_shared_snps = mhc_result$n_shared,
            n_palindromic_shared_snps = mhc_result$n_palindromic_shared,
            harmonisation_status = mhc_result$status,
            stringsAsFactors = FALSE,
            check.names = FALSE
        )
    } else {
        disease_region <- if (isTRUE(candidate$mapped) &&
            isTRUE(candidate$autosomal)) {
            disease_snps[
                chr == candidate$chr &
                    pos >= max(1L, candidate$tss - 1000000L) &
                    pos <= candidate$tss + 1000000L
            ]
        } else {
            disease_snps[0]
        }
        eqtl_region <- if (isTRUE(candidate$mapped) &&
            isTRUE(candidate$autosomal)) {
            eqtl_raw[
                candidate_order == candidate$candidate_order &
                    chromosome == candidate$chr &
                    position >= max(1L, candidate$tss - 1000000L) &
                    position <= candidate$tss + 1000000L &
                    type == "SNP"
            ]
        } else {
            eqtl_raw[0]
        }
        eqtl_prepared <- prepare_snps(
            eqtl_region,
            chr_column = "chromosome",
            pos_column = "position",
            effect_column = "alt",
            other_column = "ref",
            rsid_column = "rsid",
            maf_column = "maf",
            p_column = "pvalue",
            beta_column = "beta",
            se_column = "se"
        )
        allele_audit_rows[[index]] <- data.frame(
            candidate_order = candidate$candidate_order,
            gene_symbol = candidate$gene_symbol,
            ensembl_gene_id = candidate$ensembl_gene_id,
            analysis_layer = "primary_1mb",
            disease_input_rows = nrow(disease_region),
            eqtl_input_rows = eqtl_prepared$input_rows,
            disease_unique_snps = nrow(disease_region),
            eqtl_unique_snps = nrow(eqtl_prepared$data),
            ambiguous_disease_keys = ambiguous_disease_keys,
            ambiguous_eqtl_keys = eqtl_prepared$ambiguous_keys,
            n_shared_snps = primary_row$n_shared_snps[[1L]],
            n_palindromic_shared_snps = primary_palindromic,
            harmonisation_status = primary_row$coloc_status[[1L]],
            stringsAsFactors = FALSE,
            check.names = FALSE
        )
    }
    primary_rows[[index]] <- primary_row
    cat(
        "Week 24 candidate ",
        candidate$candidate_order,
        ": ",
        primary_row$gene_symbol[[1L]],
        " / ",
        primary_row$coloc_status[[1L]],
        "\n",
        sep = ""
    )
    flush.console()
}

primary_results <- do.call(rbind, primary_rows)
allele_audit <- do.call(rbind, allele_audit_rows)
prior_results <- if (length(prior_rows) > 0L) {
    do.call(rbind, prior_rows)
} else {
    data.frame()
}
window_results <- if (length(window_rows) > 0L) {
    do.call(rbind, window_rows)
} else {
    data.frame()
}
mhc_results <- if (length(mhc_rows) > 0L) {
    do.call(rbind, mhc_rows)
} else {
    data.frame()
}

write_csv(region_audit, "results/tables/week24_region_input_audit.csv")
write_csv(allele_audit, "results/tables/week24_allele_harmonisation_audit.csv")
write_csv(primary_results, "results/tables/week24_coloc_primary.csv")
write_csv(
    prior_results,
    "results/tables/week24_coloc_prior_sensitivity.csv"
)
write_csv(
    window_results,
    "results/tables/week24_coloc_window_sensitivity.csv"
)
write_csv(
    mhc_results,
    "results/tables/week24_coloc_mhc_sensitivity.csv"
)

input_integrity <- data.frame(
    resource_id = c(
        "GCST011887_harmonised",
        "GCST011887_candidate_region_subset",
        "GCST011887_region_filter_manifest",
        "QTD000346_all_remote_range",
        "QTD000346_all_tbi",
        "week23_candidate_map"
    ),
    path = c(
        gwas_path,
        gwas_region_path,
        gwas_filter_manifest_path,
        eqtl_path,
        eqtl_index_path,
        candidate_path
    ),
    bytes = c(
        gwas_bytes,
        file.info(gwas_region_path)$size,
        file.info(gwas_filter_manifest_path)$size,
        file.info(eqtl_path)$size,
        file.info(eqtl_index_path)$size,
        file.info(candidate_path)$size
    ),
    expected_bytes = c(
        expected_gwas_bytes,
        NA_real_,
        NA_real_,
        NA_real_,
        2146754,
        NA_real_
    ),
    md5 = c(
        gwas_md5,
        NA_character_,
        NA_character_,
        NA_character_,
        NA_character_,
        NA_character_
    ),
    expected_md5 = c(
        expected_gwas_md5,
        NA_character_,
        NA_character_,
        NA_character_,
        NA_character_,
        NA_character_
    ),
    sha256 = c(
        gwas_sha256,
        gwas_region_sha256,
        sha256_file(gwas_filter_manifest_path),
        sha256_file(eqtl_path),
        sha256_file(eqtl_index_path),
        sha256_file(candidate_path)
    ),
    rows = c(
        gwas_rows,
        gwas_region_rows,
        NA_integer_,
        eqtl_rows,
        NA_integer_,
        nrow(candidate_map)
    ),
    readable = c(TRUE, TRUE, TRUE, eqtl_rows > 0L, TRUE, TRUE),
    integrity_status = c(
        if (gwas_size_pass && gwas_md5_pass) "pass" else "fail",
        if (gwas_region_rows > 0L) "pass" else "fail",
        "pass",
        if (eqtl_rows > 0L) "pass" else "fail",
        if (unname(file.info(eqtl_index_path)$size) == 2146754) {
            "pass"
        } else {
            "fail"
        },
        "pass"
    ),
    notes = c(
        "Complete GRCh38 harmonised European multiple consecutive miscarriage file.",
        paste0(
            "Streamed TSS+/-2Mb union; rows=",
            gwas_region_rows,
            " from ",
            gwas_rows,
            " input rows."
        ),
        "Input/output SHA256 and region definitions bound to the filtered subset.",
        paste0(
            "HTTP Range/BGZF/TBI region staging; manifest output_rows=",
            fetch_manifest$output_rows,
            "."
        ),
        "Official QTD000346.all Tabix index.",
        "LOCK-20261115-01 strict-core candidates."
    ),
    stringsAsFactors = FALSE,
    check.names = FALSE
)
write_csv(input_integrity, "results/tables/week24_input_integrity.csv")

primary_evaluable <- primary_results[
    primary_results$coloc_status == "evaluated",
]
strong_primary <- primary_evaluable[
    !is.na(primary_evaluable$PP.H4) & primary_evaluable$PP.H4 > 0.8,
]
suggestive_primary <- primary_evaluable[
    !is.na(primary_evaluable$PP.H4) & primary_evaluable$PP.H4 >= 0.5,
]
input_failed <- any(input_integrity$integrity_status != "pass") ||
    nrow(primary_evaluable) == 0L

m6_status <- if (input_failed) {
    "not_met_input_conditions_failed"
} else if (nrow(strong_primary) > 0L) {
    "not_met_ancestry_tissue_and_mr_limitations"
} else {
    "not_met_no_robust_colocalization"
}
mhc_positive <- if (nrow(mhc_results) > 0L) {
    any(!is.na(mhc_results$PP.H4) & mhc_results$PP.H4 > 0.8)
} else {
    FALSE
}

m6_decision <- data.frame(
    decision_id = "W24-M6-001",
    outcome = "GCST011887",
    eqtl = "QTD000346",
    primary_evaluable_candidates = nrow(primary_evaluable),
    strong_primary_candidates = nrow(strong_primary),
    suggestive_primary_candidates = nrow(suggestive_primary),
    mhc_sensitivity_positive = mhc_positive,
    mr_primary_run = FALSE,
    mr_status = "not_run_minimum_instrument_condition_not_met",
    ancestry_status = "not_ancestry_matched_non_european_eqtl",
    tissue_status = "uterus_not_pregnancy_endometrium",
    susie_status = "not_run_no_matched_ld_reference",
    m6_status = m6_status,
    causal_claim = "not_established",
    interpretation = if (m6_status ==
        "not_met_ancestry_tissue_and_mr_limitations") {
        paste(
            "At least one restricted exploratory PP.H4 exceeds 0.8, but",
            "ancestry, tissue and MR limitations prevent primary causal",
            "genetic support from being established."
        )
    } else if (m6_status == "not_met_no_robust_colocalization") {
        paste(
            "At least one candidate region was evaluable, but no primary",
            "restricted PP.H4 exceeded 0.8 within the prespecified inputs."
        )
    } else {
        paste(
            "The prespecified integrity or evaluability conditions were",
            "not met; no M6 claim is permitted."
        )
    },
    stringsAsFactors = FALSE,
    check.names = FALSE
)
write_csv(m6_decision, "results/tables/week24_m6_decision.csv")

settings <- list(
    week = 24L,
    outcome_accession = "GCST011887",
    outcome_file_bytes = expected_gwas_bytes,
    outcome_md5 = expected_gwas_md5,
    outcome_rows = gwas_rows,
    outcome_candidate_region_rows = gwas_region_rows,
    outcome_candidate_region_sha256 = gwas_region_sha256,
    outcome_samples = expected_outcome_n,
    outcome_cases = expected_cases,
    outcome_controls = expected_controls,
    eqtl_dataset = "QTD000346 GTEx v8 uterus",
    eqtl_samples = expected_eqtl_n,
    eqtl_access = "curl HTTP Range over BGZF using local TBI",
    primary_window_bp = 1000000L,
    staged_window_bp = 2000000L,
    window_sensitivity_bp = c(500000L, 2000000L),
    priors = list(p1 = 1e-4, p2 = 1e-4, p12 = 1e-5),
    prior_sensitivity = c(1e-6, 1e-4),
    minimum_common_snps = minimum_common_snps,
    mhc_primary_exclusion = "chr6:25000000-35000000",
    disease_input = "pvalues_case_control",
    eqtl_input = "beta_varbeta_quantitative",
    susie = "not_run_no_matched_ld_reference",
    restricted_label =
        "restricted_exploratory_ancestry_and_tissue_mismatch",
    m6_status = m6_status,
    causal_claim = "not_established",
    analysis_date = "2026-11-21"
)
dir.create("results/logs/week24", recursive = TRUE, showWarnings = FALSE)
jsonlite::write_json(
    settings,
    "results/logs/week24/week24_analysis_settings.json",
    pretty = TRUE,
    auto_unbox = TRUE,
    null = "null"
)

figure_path <- "figures/week24_coloc_m6_audit.png"
grDevices::png(figure_path, width = 1500, height = 1050, res = 130)
graphics::par(mfrow = c(1, 2), mar = c(8, 7, 5, 2))
counts <- c(
    "Locked" = nrow(candidate_map),
    "Mapped" = sum(candidate_map$mapped),
    "Autosomal" = sum(candidate_map$autosomal),
    "Primary set" = sum(candidate_map$autosomal & !candidate_map$mhc_region),
    "Evaluable" = nrow(primary_evaluable)
)
midpoints <- graphics::barplot(
    counts,
    col = c("#4C78A8", "#72B7B2", "#F2A541", "#6C8EAD", "#B8B8B8"),
    border = NA,
    las = 2,
    ylab = "Candidate regions",
    main = "Week 24 candidate evaluability"
)
graphics::text(midpoints, counts, labels = counts, pos = 3)

plot_data <- primary_results[
    !is.na(primary_results$PP.H4),
    c("gene_symbol", "PP.H4"),
]
plot_data <- plot_data[order(plot_data$PP.H4, decreasing = FALSE), ]
if (nrow(plot_data) > 0L) {
    plot_data <- utils::tail(plot_data, 25L)
    graphics::par(mar = c(6, 10, 5, 2))
    graphics::barplot(
        plot_data$PP.H4,
        names.arg = plot_data$gene_symbol,
        horiz = TRUE,
        las = 1,
        col = ifelse(
            plot_data$PP.H4 > 0.8,
            "#C44E52",
            ifelse(plot_data$PP.H4 >= 0.5, "#F2A541", "#7F7F7F")
        ),
        border = NA,
        xlim = c(0, 1),
        xlab = "Restricted exploratory PP.H4",
        main = "Primary colocalization posterior"
    )
    graphics::abline(v = c(0.5, 0.8), lty = c(2, 3), col = "black")
} else {
    graphics::plot.new()
    graphics::title(main = "Primary colocalization posterior")
    graphics::text(
        0.5,
        0.5,
        "No candidate passed input conditions",
        cex = 1.1
    )
}
grDevices::dev.off()

pp_columns <- c("PP.H0", "PP.H1", "PP.H2", "PP.H3", "PP.H4")
finite_pp <- primary_results[primary_results$coloc_status == "evaluated", ]
validation_rows <- data.frame(
    check_id = sprintf("W24_CHK_%02d", 1:22),
    check = c(
        "week23_candidates",
        "mapped_grch38",
        "autosomal_candidates",
        "x_linked_not_queried",
        "mhc_primary_exclusions",
        "gwas_size",
        "gwas_md5",
        "gwas_header",
        "gwas_rows",
        "eqtl_staging_rows",
        "eqtl_header",
        "eqtl_fetch_audit_rows",
        "remote_access_success",
        "region_audit_rows",
        "primary_result_rows",
        "evaluable_primary_rows",
        "shared_snp_minimum",
        "posterior_sums",
        "prior_sensitivity",
        "window_sensitivity",
        "mhc_sensitivity",
        "m6_boundary"
    ),
    expected = c(
        "80",
        "57",
        "55",
        "2",
        "2",
        as.character(expected_gwas_bytes),
        expected_gwas_md5,
        "TRUE",
        ">0",
        ">0",
        "TRUE",
        "80",
        ">0",
        "80",
        "80",
        ">0",
        "TRUE",
        "TRUE",
        "TRUE",
        "TRUE",
        "TRUE",
        "TRUE"
    ),
    observed = c(
        nrow(candidate_map),
        sum(candidate_map$mapped),
        sum(candidate_map$autosomal),
        sum(candidate_map$mapped & !candidate_map$autosomal),
        sum(candidate_map$mhc_region),
        gwas_bytes,
        gwas_md5,
        length(missing_gwas_fields) == 0L,
        gwas_rows,
        eqtl_rows,
        length(missing_eqtl_fields) == 0L,
        nrow(fetch_audit),
        sum(grepl("^fetched_", fetch_audit$query_status)),
        nrow(region_audit),
        nrow(primary_results),
        nrow(primary_evaluable),
        if (nrow(primary_evaluable) > 0L) {
            all(primary_evaluable$n_shared_snps >= minimum_common_snps)
        } else {
            TRUE
        },
        if (nrow(finite_pp) > 0L) {
            all(abs(rowSums(finite_pp[, pp_columns]) - 1) <= 1e-6)
        } else {
            TRUE
        },
        nrow(prior_results) >= nrow(primary_evaluable) * 2L,
        nrow(window_results) ==
            sum(candidate_map$autosomal & !candidate_map$mhc_region) * 2L,
        nrow(mhc_results) == sum(candidate_map$mhc_region),
        grepl("^not_met_", m6_status) &&
            m6_decision$causal_claim[[1L]] == "not_established"
    ),
    stringsAsFactors = FALSE,
    check.names = FALSE
)
validation_numeric_expected <- suppressWarnings(
    as.numeric(validation_rows$expected)
)
validation_numeric_observed <- suppressWarnings(
    as.numeric(validation_rows$observed)
)
validation_rows$status <- ifelse(
    validation_rows$expected == ">0",
    ifelse(
        !is.na(validation_numeric_observed) &
            validation_numeric_observed > 0,
        "pass",
        "fail"
    ),
    ifelse(
        validation_rows$expected == validation_rows$observed,
        "pass",
        "fail"
    )
)
write_csv(validation_rows, "results/tables/week24_validation.csv")

run_manifest_paths <- c(
    "analysis/00_setup/00_download_week24_coloc_inputs_segmented.ps1",
    "analysis/00_setup/00_filter_week24_gwas_regions.py",
    "analysis/00_setup/00_fetch_week24_qtd_regions.py",
    "analysis/07_genetics/78_week24_coloc_m6_analysis.R",
    "data/raw/gwas/GCST011887/33239672-GCST011887-EFO_0006923.h.tsv.gz",
    "data/processed/week24/GCST011887.candidate_regions.tsv.gz",
    "data/raw/eqtl/QTD000346/QTD000346.all.tsv.gz.tbi",
    "data/processed/week24/QTD000346.candidate_regions.tsv.gz",
    "data/processed/week24/week24_qtd_fetch_manifest.json",
    "results/tables/week24_download_integrity.csv",
    "results/tables/week24_eqtl_header_audit.csv",
    "results/tables/week24_eqtl_region_fetch_audit.csv",
    "results/logs/week24/week24_gwas_region_filter_manifest.json",
    "results/tables/week24_input_integrity.csv",
    "results/tables/week24_region_input_audit.csv",
    "results/tables/week24_allele_harmonisation_audit.csv",
    "results/tables/week24_coloc_primary.csv",
    "results/tables/week24_coloc_prior_sensitivity.csv",
    "results/tables/week24_coloc_window_sensitivity.csv",
    "results/tables/week24_coloc_mhc_sensitivity.csv",
    "results/tables/week24_m6_decision.csv",
    "results/tables/week24_validation.csv",
    "results/logs/week24/week24_analysis_settings.json",
    "figures/week24_coloc_m6_audit.png"
)
missing_outputs <- run_manifest_paths[!file.exists(run_manifest_paths)]
if (length(missing_outputs) > 0L) {
    stop(
        "Week 24 outputs are missing: ",
        paste(missing_outputs, collapse = ", ")
    )
}
cached_sha256 <- c(
    "data/raw/gwas/GCST011887/33239672-GCST011887-EFO_0006923.h.tsv.gz" =
        gwas_sha256,
    "data/processed/week24/GCST011887.candidate_regions.tsv.gz" =
        gwas_region_sha256
)
run_manifest_sha256 <- vapply(
    run_manifest_paths,
    function(path) {
        if (path %in% names(cached_sha256)) {
            unname(cached_sha256[[path]])
        } else {
            sha256_file(path)
        }
    },
    character(1)
)
run_manifest <- data.frame(
    path = run_manifest_paths,
    bytes = as.numeric(file.info(run_manifest_paths)$size),
    sha256 = run_manifest_sha256,
    stringsAsFactors = FALSE,
    check.names = FALSE
)
write_csv(run_manifest, "results/tables/week24_run_manifest.csv")

if (any(validation_rows$status != "pass")) {
    print(validation_rows[validation_rows$status != "pass", ])
    stop("Week 24 validation failed.")
}

cat("Week 24 colocalization and M6 audit completed\n")
cat("primary_evaluable: ", nrow(primary_evaluable), "\n", sep = "")
cat("strong_primary: ", nrow(strong_primary), "\n", sep = "")
cat("suggestive_primary: ", nrow(suggestive_primary), "\n", sep = "")
cat("M6: ", m6_status, "\n", sep = "")
cat("causal_claim: not_established\n")
