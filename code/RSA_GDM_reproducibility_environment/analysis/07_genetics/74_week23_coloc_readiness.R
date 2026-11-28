#!/usr/bin/env Rscript

suppressPackageStartupMessages({
    library(coloc)
    library(data.table)
    library(digest)
    library(jsonlite)
    library(Rsamtools)
})

project_root <- normalizePath(getwd(), winslash = "/", mustWork = TRUE)
required_marker <- file.path(
    project_root,
    "analysis",
    "00_setup",
    "analysis_lock_v1.md"
)
if (!file.exists(required_marker)) {
    stop("Run the Week 23 coloc readiness script from the RSA_GDM_project root.")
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

sha256_file <- function(path) {
    toupper(digest::digest(
        file = path,
        algo = "sha256",
        serialize = FALSE
    ))
}

eqtl_permuted_path <- paste0(
    "data/raw/eqtl/QTD000346/QTD000346.permuted.tsv.gz"
)
eqtl_full_region_url <- paste0(
    "https://ftp.ebi.ac.uk/pub/databases/spot/eQTL/sumstats/",
    "QTS000015/QTD000346/QTD000346.all.tsv.gz"
)
eqtl_columns <- c(
    "molecular_trait_object_id",
    "molecular_trait_id",
    "n_traits",
    "n_variants",
    "variant",
    "chromosome",
    "position",
    "pvalue",
    "beta",
    "p_perm",
    "p_beta"
)
window_bp <- 1000000L
minimum_common_snps <- 50L

candidate_map <- read_csv_utf8(
    "data/metadata/week23_candidate_gene_grch38.csv"
)
if (nrow(candidate_map) != 80L) {
    stop("Week 23 candidate map must contain 80 rows.")
}

endpoint_audit <- read_csv_utf8(
    "results/tables/week23_remote_endpoint_audit.csv"
)
zip_inventory <- read_csv_utf8(
    "results/tables/week23_laisk_zip_inventory.csv"
)
eqtl_input_audit <- read_csv_utf8(
    "results/tables/week23_eqtl_input_audit.csv"
)
gwas_identity <- read_csv_utf8(
    "results/tables/week23_gwas_identity_audit.csv"
)

input_role_decision <- data.frame(
    decision_id = c(
        "W23-IN-001",
        "W23-IN-002",
        "W23-IN-003",
        "W23-IN-004",
        "W23-IN-005"
    ),
    role = c(
        "outcome_primary_accession",
        "outcome_original_archive",
        "eqtl_primary_planned",
        "eqtl_availability_audit",
        "excluded_week23"
    ),
    resource = c(
        "GCST011887",
        "Laisk2020 misc_sumstats.zip",
        "Mortlock2020 endometrial eQTL",
        "eQTL Catalogue QTD000346 GTEx v8 uterus permuted table",
        "hum0197 and GCST90841457"
    ),
    decision = c(
        "use_as_european_multiple_consecutive_miscarriage_outcome",
        "identity_crosscheck_only_until_full_download",
        "unavailable_dns_failure",
        "availability_audit_only_full_regions_deferred",
        "do_not_use_for_week23_european_coloc"
    ),
    limitation = c(
        "Phenotype is multiple consecutive miscarriage, not all RPL.",
        "Full archive not downloaded; only ZIP central directory audited.",
        "Original host could not be resolved.",
        "Uterus is not equivalent to pregnancy endometrium; ancestry is not European-only; the permuted table is not a full regional summary.",
        "hum0197 remains blocked; GDM requires a matched maternal eQTL and has overlap limitations."
    ),
    stringsAsFactors = FALSE,
    check.names = FALSE
)
utils::write.csv(
    input_role_decision,
    "results/tables/week23_input_role_decision.csv",
    row.names = FALSE,
    quote = TRUE,
    na = "",
    fileEncoding = "UTF-8"
)

if (!file.exists(eqtl_permuted_path)) {
    stop("The Week 23 permuted eQTL table is missing.")
}
eqtl_permuted <- data.table::fread(
    eqtl_permuted_path,
    header = TRUE,
    data.table = FALSE,
    showProgress = FALSE
)
if (!identical(names(eqtl_permuted), eqtl_columns)) {
    stop("Unexpected eQTL Catalogue permuted file schema.")
}
if (nrow(eqtl_permuted) < 20000L) {
    stop("The permuted eQTL table has unexpectedly few molecular traits.")
}

availability_rows <- vector("list", nrow(candidate_map))
for (index in seq_len(nrow(candidate_map))) {
    gene <- candidate_map[index, , drop = FALSE]
    mapped <- gene$mapping_status[[1L]] == "mapped_grch38" &&
        !is.na(gene$start[[1L]]) &&
        !is.na(gene$end[[1L]])
    mhc <- mapped &&
        gene$chr[[1L]] == "6" &&
        gene$start[[1L]] <= 35000000L &&
        gene$end[[1L]] >= 25000000L
    if (!mapped) {
        availability_rows[[index]] <- data.frame(
            candidate_order = gene$candidate_order,
            gene_symbol = gene$gene_symbol,
            ensembl_gene_id = gene$ensembl_gene_id,
            chr = gene$chr,
            start = gene$start,
            end = gene$end,
            eqtl_dataset = "QTD000346",
            eqtl_resource = "permuted_top_association_table",
            eqtl_status = "not_queried_gene_not_mapped",
            n_top_associations = 0L,
            n_tested_variants = NA_integer_,
            min_eqtl_p = NA_real_,
            lead_eqtl_variant = NA_character_,
            lead_eqtl_chr = NA_character_,
            lead_eqtl_position = NA_integer_,
            lead_eqtl_beta = NA_real_,
            lead_eqtl_p_perm = NA_real_,
            lead_eqtl_p_beta = NA_real_,
            mhc_region = NA,
            stringsAsFactors = FALSE,
            check.names = FALSE
        )
        next
    }

    records <- eqtl_permuted[
        eqtl_permuted$molecular_trait_id == gene$ensembl_gene_id[[1L]],
        ,
        drop = FALSE
    ]
    if (nrow(records) == 0L) {
        availability_rows[[index]] <- data.frame(
            candidate_order = gene$candidate_order,
            gene_symbol = gene$gene_symbol,
            ensembl_gene_id = gene$ensembl_gene_id,
            chr = gene$chr,
            start = gene$start,
            end = gene$end,
            eqtl_dataset = "QTD000346",
            eqtl_resource = "permuted_top_association_table",
            eqtl_status = "no_permuted_cis_eqtl_record",
            n_top_associations = 0L,
            n_tested_variants = NA_integer_,
            min_eqtl_p = NA_real_,
            lead_eqtl_variant = NA_character_,
            lead_eqtl_chr = NA_character_,
            lead_eqtl_position = NA_integer_,
            lead_eqtl_beta = NA_real_,
            lead_eqtl_p_perm = NA_real_,
            lead_eqtl_p_beta = NA_real_,
            mhc_region = mhc,
            stringsAsFactors = FALSE,
            check.names = FALSE
        )
    } else {
        lead <- records[which.min(records$pvalue), , drop = FALSE]
        availability_rows[[index]] <- data.frame(
            candidate_order = gene$candidate_order,
            gene_symbol = gene$gene_symbol,
            ensembl_gene_id = gene$ensembl_gene_id,
            chr = gene$chr,
            start = gene$start,
            end = gene$end,
            eqtl_dataset = "QTD000346",
            eqtl_resource = "permuted_top_association_table",
            eqtl_status = "permuted_top_cis_association_available",
            n_top_associations = nrow(records),
            n_tested_variants = lead$n_variants[[1L]],
            min_eqtl_p = lead$pvalue[[1L]],
            lead_eqtl_variant = lead$variant[[1L]],
            lead_eqtl_chr = as.character(lead$chromosome[[1L]]),
            lead_eqtl_position = as.integer(lead$position[[1L]]),
            lead_eqtl_beta = lead$beta[[1L]],
            lead_eqtl_p_perm = lead$p_perm[[1L]],
            lead_eqtl_p_beta = lead$p_beta[[1L]],
            mhc_region = mhc,
            stringsAsFactors = FALSE,
            check.names = FALSE
        )
    }
}

availability <- do.call(rbind, availability_rows)
availability$candidate_order <- as.integer(availability$candidate_order)
availability$start <- as.integer(availability$start)
availability$end <- as.integer(availability$end)
availability$n_top_associations <- as.integer(
    availability$n_top_associations
)
availability$n_tested_variants <- as.integer(
    availability$n_tested_variants
)
availability$lead_eqtl_position <- as.integer(
    availability$lead_eqtl_position
)
utils::write.csv(
    availability,
    "results/tables/week23_eqtl_candidate_availability.csv",
    row.names = FALSE,
    quote = TRUE,
    na = "",
    fileEncoding = "UTF-8"
)

coloc_results <- data.frame(
    candidate_order = availability$candidate_order,
    gene_symbol = availability$gene_symbol,
    ensembl_gene_id = availability$ensembl_gene_id,
    outcome = "GCST011887",
    eqtl_dataset = "QTD000346",
    eqtl_resource = "permuted_top_association_table",
    eqtl_status = availability$eqtl_status,
    mhc_region = availability$mhc_region,
    n_top_associations = availability$n_top_associations,
    n_full_region_summary_snps = NA_integer_,
    n_shared_snps = NA_integer_,
    minimum_common_snps = minimum_common_snps,
    beta_input = "not_evaluated",
    PP.H0 = NA_real_,
    PP.H1 = NA_real_,
    PP.H2 = NA_real_,
    PP.H3 = NA_real_,
    PP.H4 = NA_real_,
    coloc_status = "not_run_outcome_region_statistics_not_staged",
    evidence_label = "not_evaluated",
    stringsAsFactors = FALSE,
    check.names = FALSE
)
utils::write.csv(
    coloc_results,
    "results/tables/week23_coloc_results.csv",
    row.names = FALSE,
    quote = TRUE,
    na = "",
    fileEncoding = "UTF-8"
)

set.seed(20261120)
smoke_n <- 200L
smoke_snp <- paste0("synthetic_rs", seq_len(smoke_n))
smoke_maf <- stats::runif(smoke_n, 0.05, 0.5)
smoke_dataset1 <- list(
    snp = smoke_snp,
    pvalues = stats::runif(smoke_n),
    N = 1000,
    MAF = smoke_maf,
    type = "cc",
    s = 0.2
)
smoke_dataset2 <- list(
    snp = smoke_snp,
    beta = stats::rnorm(smoke_n),
    varbeta = rep(0.1, smoke_n),
    MAF = smoke_maf,
    type = "quant",
    sdY = 1
)
smoke_fit <- suppressWarnings(coloc::coloc.abf(smoke_dataset1, smoke_dataset2))
smoke_summary <- smoke_fit$summary
smoke_table <- data.frame(
    test = c(
        "synthetic_snp_count",
        "posterior_sum",
        "PP.H4_present",
        "coloc_abf_completed"
    ),
    value = c(
        as.character(smoke_summary[["nsnps"]]),
        format(
            sum(smoke_summary[c(
                "PP.H0.abf",
                "PP.H1.abf",
                "PP.H2.abf",
                "PP.H3.abf",
                "PP.H4.abf"
            )]),
            digits = 12,
            scientific = FALSE
        ),
        as.character(!is.na(smoke_summary[["PP.H4.abf"]])),
        "TRUE"
    ),
    biological_interpretation = "none_synthetic_fixture_only",
    stringsAsFactors = FALSE,
    check.names = FALSE
)
utils::write.csv(
    smoke_table,
    "results/tables/week23_coloc_smoke_test.csv",
    row.names = FALSE,
    quote = TRUE,
    fileEncoding = "UTF-8"
)

software_audit <- data.frame(
    software = c("R", "coloc", "susieR", "Rsamtools", "data.table"),
    version = c(
        paste(R.version$major, R.version$minor, sep = "."),
        as.character(utils::packageVersion("coloc")),
        as.character(utils::packageVersion("susieR")),
        as.character(utils::packageVersion("Rsamtools")),
        as.character(utils::packageVersion("data.table"))
    ),
    status = "available",
    stringsAsFactors = FALSE,
    check.names = FALSE
)
utils::write.csv(
    software_audit,
    "results/tables/week23_software_audit.csv",
    row.names = FALSE,
    quote = TRUE,
    fileEncoding = "UTF-8"
)

settings <- list(
    week = 23L,
    outcome_accession = "GCST011887",
    outcome_phenotype = "European multiple consecutive miscarriage",
    outcome_cases = 750L,
    outcome_controls = 150215L,
    planned_eqtl = "Mortlock2020 endometrial eQTL",
    planned_eqtl_status = "unavailable_dns_failure",
    fallback_eqtl = "eQTL Catalogue QTD000346 GTEx v8 uterus",
    availability_resource = "QTD000346.permuted.tsv.gz",
    full_region_resource = "QTD000346.all.tsv.gz",
    fallback_eqtl_samples = 129L,
    fallback_eqtl_genome_build = "GRCh38",
    candidate_tier = "strict_core",
    candidate_count = 80L,
    cis_window_bp = window_bp,
    minimum_common_snps = minimum_common_snps,
    mhc_primary_exclusion = "chr6:25000000-35000000",
    coloc_method = "coloc.abf",
    susie_sensitivity = "planned_after_real_regions_available",
    priors = list(p1 = 1e-4, p2 = 1e-4, p12 = 1e-5),
    real_coloc_status = "not_run_outcome_region_statistics_not_staged",
    week23_gate = "hold_primary_outcome_dependent_work_until_full_hum0197_audit",
    m6_status = "not_evaluated_week23",
    causal_claim = "not_established",
    analysis_date = "2026-11-20"
)
dir.create("results/logs/week23", recursive = TRUE, showWarnings = FALSE)
jsonlite::write_json(
    settings,
    "results/logs/week23/week23_analysis_settings.json",
    pretty = TRUE,
    auto_unbox = TRUE,
    null = "null"
)

figure_path <- "figures/week23_coloc_readiness.png"
grDevices::png(figure_path, width = 1200, height = 800, res = 130)
graphics::par(mar = c(6, 5, 4, 2))
counts <- c(
    "Frozen strict-core genes" = nrow(candidate_map),
    "Mapped to GRCh38" = sum(
        candidate_map$mapping_status == "mapped_grch38"
    ),
    "Top cis-eQTL record" = sum(
        availability$eqtl_status ==
            "permuted_top_cis_association_available"
    ),
    "Real coloc evaluated" = sum(
        coloc_results$coloc_status !=
            "not_run_outcome_region_statistics_not_staged"
    )
)
bar_midpoints <- graphics::barplot(
    counts,
    col = c("#4C78A8", "#72B7B2", "#F58518", "#BAB0AC"),
    border = NA,
    las = 1,
    cex.names = 0.85,
    ylab = "Count",
    main = "Week 23 conditional colocalization readiness"
)
graphics::text(
    bar_midpoints,
    counts,
    labels = counts,
    pos = 3,
    cex = 0.9
)
grDevices::dev.off()

validation <- data.frame(
    check_id = sprintf("W23_CHK_%02d", 1:18),
    check = c(
        "strict_core_candidates",
        "candidate_map_rows",
        "mapped_grch38",
        "unique_mapped_ensembl_gene_ids",
        "eqtl_input_rows",
        "gwas_identity_verified",
        "eqtl_input_complete",
        "eqtl_testable_molecular_traits",
        "eqtl_rows_with_top_association",
        "eqtl_missing_top_records",
        "real_coloc_not_run",
        "coloc_pp_values_absent",
        "outcome_region_statistics_not_staged",
        "laisk_zip_entries",
        "laisk_zip_full_downloaded_false",
        "mortlock_unavailable",
        "smoke_test_posterior_sum",
        "causal_claim_not_established"
    ),
    expected = c(
        "80",
        "80",
        "57",
        "57",
        "1",
        "TRUE",
        "TRUE",
        "23274",
        "48",
        "9",
        "80",
        "80",
        "TRUE",
        "3",
        "TRUE",
        "TRUE",
        "1",
        "TRUE"
    ),
    observed = c(
        as.character(nrow(candidate_map)),
        as.character(nrow(candidate_map)),
        as.character(sum(candidate_map$mapping_status == "mapped_grch38")),
        as.character(length(unique(
            candidate_map$ensembl_gene_id[
                candidate_map$mapping_status == "mapped_grch38"
            ]
        ))),
        as.character(nrow(eqtl_input_audit)),
        as.character(
            gwas_identity$identity_status[[1L]] ==
                "metadata_and_md5_verified_file_not_fully_downloaded"
        ),
        as.character(
            eqtl_input_audit$download_status[[1L]] ==
                "complete_size_matched"
        ),
        as.character(nrow(eqtl_permuted)),
        as.character(sum(
            availability$eqtl_status ==
                "permuted_top_cis_association_available"
        )),
        as.character(sum(
            availability$eqtl_status == "no_permuted_cis_eqtl_record"
        )),
        as.character(sum(
            coloc_results$coloc_status ==
                "not_run_outcome_region_statistics_not_staged"
        )),
        as.character(sum(is.na(coloc_results$PP.H4))),
        as.character(all(is.na(coloc_results$n_shared_snps))),
        as.character(nrow(zip_inventory)),
        as.character(all(zip_inventory$full_archive_downloaded == "FALSE")),
        as.character(
            any(
                endpoint_audit$resource_id == "Mortlock2020_eqtl" &
                    endpoint_audit$status == "ERROR"
            )
        ),
        format(
            sum(smoke_summary[c(
                "PP.H0.abf",
                "PP.H1.abf",
                "PP.H2.abf",
                "PP.H3.abf",
                "PP.H4.abf"
            )]),
            digits = 12,
            scientific = FALSE
        ),
        as.character(settings$causal_claim == "not_established")
    ),
    stringsAsFactors = FALSE,
    check.names = FALSE
)

observed_numeric <- suppressWarnings(as.numeric(validation$observed))
expected_numeric <- suppressWarnings(as.numeric(validation$expected))
status <- character(nrow(validation))
for (index in seq_len(nrow(validation))) {
    if (validation$expected[[index]] == ">0") {
        status[[index]] <- if (
            !is.na(observed_numeric[[index]]) &&
                observed_numeric[[index]] > 0
        ) "pass" else "fail"
    } else if (!is.na(expected_numeric[[index]])) {
        tolerance <- if (
            validation$check[[index]] == "smoke_test_posterior_sum"
        ) 1e-8 else 0
        status[[index]] <- if (
            !is.na(observed_numeric[[index]]) &&
                abs(observed_numeric[[index]] - expected_numeric[[index]]) <=
                    tolerance
        ) "pass" else "fail"
    } else {
        status[[index]] <- if (
            validation$observed[[index]] == validation$expected[[index]]
        ) "pass" else "fail"
    }
}
validation$status <- status
utils::write.csv(
    validation,
    "results/tables/week23_validation.csv",
    row.names = FALSE,
    quote = TRUE,
    fileEncoding = "UTF-8"
)

run_manifest_paths <- c(
    "data/metadata/week23_candidate_gene_grch38.csv",
    "data/metadata/week23_eqtl_dataset_metadata_r7.tsv",
    "data/metadata/week23_gcst011887_harmonised_meta.yaml",
    "data/metadata/week23_gcst011887_harmonised_md5sum.txt",
    "data/raw/eqtl/QTD000346/QTD000346.permuted.tsv.gz",
    "results/tables/week23_eqtl_input_audit.csv",
    "results/tables/week23_gwas_identity_audit.csv",
    "results/tables/week23_remote_endpoint_audit.csv",
    "results/tables/week23_laisk_zip_inventory.csv",
    "results/tables/week23_input_role_decision.csv",
    "results/tables/week23_eqtl_candidate_availability.csv",
    "results/tables/week23_coloc_results.csv",
    "results/tables/week23_coloc_smoke_test.csv",
    "results/tables/week23_software_audit.csv",
    "results/tables/week23_validation.csv",
    "results/logs/week23/week23_analysis_settings.json",
    "figures/week23_coloc_readiness.png"
)
missing_outputs <- run_manifest_paths[!file.exists(run_manifest_paths)]
if (length(missing_outputs) > 0L) {
    stop(
        "Week 23 outputs are missing: ",
        paste(missing_outputs, collapse = ", ")
    )
}
run_manifest <- data.frame(
    path = run_manifest_paths,
    bytes = as.numeric(file.info(run_manifest_paths)$size),
    sha256 = vapply(run_manifest_paths, sha256_file, character(1)),
    stringsAsFactors = FALSE,
    check.names = FALSE
)
utils::write.csv(
    run_manifest,
    "results/tables/week23_run_manifest.csv",
    row.names = FALSE,
    quote = TRUE,
    fileEncoding = "UTF-8"
)

if (any(validation$status != "pass")) {
    stop("Week 23 readiness validation failed.")
}

cat("Week 23 conditional colocalization readiness completed\n")
cat("candidates: ", nrow(candidate_map), "\n", sep = "")
cat(
    "mapped_grch38: ",
    sum(candidate_map$mapping_status == "mapped_grch38"),
    "\n",
    sep = ""
)
cat(
    "top_cis_eqtl_available: ",
    sum(
        availability$eqtl_status ==
            "permuted_top_cis_association_available"
    ),
    "\n",
    sep = ""
)
cat("real_coloc: not run\n")
cat("outcome_region_status: not staged\n")
cat("M6: not_evaluated_week23\n")
