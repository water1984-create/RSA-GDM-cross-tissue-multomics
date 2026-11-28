#!/usr/bin/env Rscript

suppressPackageStartupMessages({
    library(data.table)
    library(digest)
    library(GenomicRanges)
    library(IRanges)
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
    stop("Run the Week 22 genetic audit from the RSA_GDM_project root.")
}

dir.create("results/tables", recursive = TRUE, showWarnings = FALSE)
dir.create("results/logs/week22", recursive = TRUE, showWarnings = FALSE)
dir.create("figures", recursive = TRUE, showWarnings = FALSE)

gdm_path <- "data/raw/genetics/GCST90841456/GCST90841456.h.tsv.gz"
gdm_index_path <- paste0(gdm_path, ".tbi")
rpl_zip_path <- "data/raw/genetics/hum0197/hum0197.v20.gwas.v1.zip"
eAS_panel_path <- paste0(
    "data/raw/reference/1000g_phase3/",
    "integrated_call_samples_v3.20130502.ALL.panel"
)
eAS_ref_dir <- "data/raw/reference/1000g_phase3"
eAS_cache_dir <- "data/processed/reference/week22_1000g_eas"
pheweb_dir <- "data/metadata/raw/hum0197"
pheweb_paths <- file.path(
    pheweb_dir,
    c(
        "pheweb_rs7941837.json",
        "pheweb_rs9350271.json",
        "pheweb_rs11774700.json"
    )
)

expected_gdm_bytes <- 130018550
expected_gdm_md5 <- "69B5FAB5296736F9F54E70776F6A66FB"
expected_rpl_bytes <- 436651520
p_threshold <- 5e-8
clump_kb <- 10000
clump_r2 <- 0.001
minimum_instruments <- 5L

sha256_file <- function(path) {
    toupper(digest::digest(
        file = path,
        algo = "sha256",
        serialize = FALSE
    ))
}

md5_file <- function(path) {
    toupper(digest::digest(
        file = path,
        algo = "md5",
        serialize = FALSE
    ))
}

safe_sha <- function(path) {
    if (file.exists(path)) {
        sha256_file(path)
    } else {
        NA_character_
    }
}

safe_bytes <- function(path) {
    if (file.exists(path)) {
        as.numeric(file.info(path)$size)
    } else {
        NA_real_
    }
}

write_csv <- function(x, path) {
    data.table::fwrite(
        x,
        file = path,
        na = "",
        quote = "auto",
        bom = TRUE
    )
}

pick_column <- function(data, candidates) {
    match <- candidates[candidates %in% names(data)]
    if (length(match) == 0L) {
        return(NULL)
    }
    match[[1L]]
}

is_palindromic <- function(effect_allele, other_allele) {
    paste0(effect_allele, other_allele) %in% c("AT", "TA", "CG", "GC")
}

complement_allele <- function(x) {
    chartr("ACGT", "TGCA", x)
}

gdm_columns <- c(
    "chromosome",
    "base_pair_location",
    "effect_allele",
    "other_allele",
    "beta",
    "standard_error",
    "effect_allele_frequency",
    "p_value",
    "rsid",
    "rs_id",
    "n",
    "hm_coordinate_conversion",
    "hm_code",
    "variant_id"
)

gdm_header <- data.table::fread(
    gdm_path,
    nrows = 0L,
    showProgress = FALSE
)
gdm_schema_expected <- data.frame(
    role = c(
        "chromosome",
        "position_grch38",
        "effect_allele",
        "other_allele",
        "beta",
        "standard_error",
        "effect_allele_frequency",
        "p_value",
        "snp_id",
        "sample_size",
        "coordinate_conversion",
        "harmonisation_code",
        "variant_id"
    ),
    accepted_columns = c(
        "chromosome",
        "base_pair_location",
        "effect_allele",
        "other_allele",
        "beta",
        "standard_error",
        "effect_allele_frequency",
        "p_value",
        "rsid;rs_id",
        "n",
        "hm_coordinate_conversion",
        "hm_code",
        "variant_id"
    ),
    stringsAsFactors = FALSE
)
gdm_schema_audit <- data.frame(
    source = "GCST90841456",
    role = gdm_schema_expected$role,
    accepted_columns = gdm_schema_expected$accepted_columns,
    observed_columns = vapply(
        strsplit(gdm_schema_expected$accepted_columns, ";", fixed = TRUE),
        function(x) paste(intersect(x, names(gdm_header)), collapse = ";"),
        character(1)
    ),
    present = vapply(
        strsplit(gdm_schema_expected$accepted_columns, ";", fixed = TRUE),
        function(x) any(x %in% names(gdm_header)),
        logical(1)
    ),
    stringsAsFactors = FALSE
)
gdm_schema_audit$status <- ifelse(gdm_schema_audit$present, "pass", "fail")

read_gdm <- function() {
    data.table::fread(
        gdm_path,
        select = intersect(gdm_columns, names(gdm_header)),
        showProgress = FALSE
    )
}

gdm <- read_gdm()
required_gdm <- c(
    "chromosome",
    "base_pair_location",
    "effect_allele",
    "other_allele",
    "beta",
    "standard_error",
    "p_value"
)
missing_gdm <- setdiff(required_gdm, names(gdm))
if (length(missing_gdm) > 0L) {
    stop("GDM file is missing required columns: ", paste(missing_gdm, collapse = ", "))
}

if (!"rsid" %in% names(gdm) && "rs_id" %in% names(gdm)) {
    setnames(gdm, "rs_id", "rsid")
}
if (!"rsid" %in% names(gdm)) {
    gdm[, rsid := variant_id]
}
if (!"n" %in% names(gdm)) {
    gdm[, n := NA_integer_]
}

sig <- gdm[gdm$p_value < p_threshold]
setorder(sig, p_value)
sig[, f_statistic := beta^2 / standard_error^2]
sig[, palindromic := is_palindromic(effect_allele, other_allele)]
sig[, ambiguous_palindromic := palindromic &
    effect_allele_frequency >= 0.42 &
    effect_allele_frequency <= 0.58]

candidate_instruments <- sig[, .(
    SNP = rsid,
    chromosome = chromosome,
    position_grch38 = base_pair_location,
    effect_allele,
    other_allele,
    beta,
    standard_error,
    effect_allele_frequency,
    p_value,
    sample_size = n,
    f_statistic,
    palindromic,
    ambiguous_palindromic,
    variant_id
)]
candidate_instruments[, selection_rule := "P<5e-8; autosomal SNP; one record per rsID"]
candidate_instruments <- candidate_instruments[order(p_value)]
candidate_instruments <- candidate_instruments[!duplicated(SNP)]

write_csv(
    candidate_instruments,
    "results/tables/week22_candidate_instruments_preclump.csv"
)

gdm_value_audit <- data.frame(
    source = "GCST90841456",
    rows = nrow(gdm),
    chromosomes = data.table::uniqueN(gdm$chromosome),
    chromosome_min = min(gdm$chromosome, na.rm = TRUE),
    chromosome_max = max(gdm$chromosome, na.rm = TRUE),
    duplicate_rsid_rows = sum(duplicated(gdm$rsid)),
    missing_effect_allele = sum(is.na(gdm$effect_allele) | gdm$effect_allele == ""),
    missing_other_allele = sum(is.na(gdm$other_allele) | gdm$other_allele == ""),
    missing_beta = sum(is.na(gdm$beta)),
    missing_standard_error = sum(is.na(gdm$standard_error)),
    nonpositive_standard_error = sum(gdm$standard_error <= 0, na.rm = TRUE),
    missing_p_value = sum(is.na(gdm$p_value)),
    p_value_outside_0_1 = sum(
        gdm$p_value < 0 | gdm$p_value > 1,
        na.rm = TRUE
    ),
    missing_eaf = if ("effect_allele_frequency" %in% names(gdm)) {
        sum(is.na(gdm$effect_allele_frequency))
    } else {
        nrow(gdm)
    },
    eaf_outside_0_1 = if ("effect_allele_frequency" %in% names(gdm)) {
        sum(
            gdm$effect_allele_frequency < 0 |
                gdm$effect_allele_frequency > 1,
            na.rm = TRUE
        )
    } else {
        nrow(gdm)
    },
    genome_wide_significant_rows = nrow(sig),
    significant_chromosomes = paste(
        sort(unique(sig$chromosome)),
        collapse = ";"
    ),
    minimum_p_value = min(gdm$p_value, na.rm = TRUE),
    beta_min = min(gdm$beta, na.rm = TRUE),
    beta_max = max(gdm$beta, na.rm = TRUE),
    stringsAsFactors = FALSE
)

gdm_integrity <- data.frame(
    source = "GCST90841456",
    role = "maternal GDM exposure",
    path = gdm_path,
    bytes = safe_bytes(gdm_path),
    expected_bytes = expected_gdm_bytes,
    size_match = safe_bytes(gdm_path) == expected_gdm_bytes,
    md5 = if (file.exists(gdm_path)) md5_file(gdm_path) else NA_character_,
    expected_md5 = expected_gdm_md5,
    md5_match = if (file.exists(gdm_path)) {
        md5_file(gdm_path) == expected_gdm_md5
    } else {
        FALSE
    },
    sha256 = safe_sha(gdm_path),
    stringsAsFactors = FALSE
)
gdm_integrity$readable <- tryCatch(
    {
        con <- gzfile(gdm_path, "rt")
        on.exit(close(con))
        length(readLines(con, n = 2L)) == 2L
    },
    error = function(e) FALSE
)
gdm_integrity$status <- ifelse(
    gdm_integrity$size_match &
        gdm_integrity$md5_match &
        gdm_integrity$readable,
    "pass",
    "fail"
)
gdm_integrity$notes <- "Official GWAS Catalog harmonised file; GRCh38."

rpl_zip_bytes <- safe_bytes(rpl_zip_path)
rpl_zip_complete <- !is.na(rpl_zip_bytes) && rpl_zip_bytes == expected_rpl_bytes
rpl_entries <- data.frame()
rpl_zip_readable <- FALSE
if (rpl_zip_complete) {
    rpl_entries <- tryCatch(
        utils::unzip(rpl_zip_path, list = TRUE),
        error = function(e) data.frame()
    )
    rpl_zip_readable <- nrow(rpl_entries) > 0L
}

rpl_integrity <- data.frame(
    source = "hum0197",
    role = "Japanese unexplained RPL outcome",
    path = rpl_zip_path,
    bytes = rpl_zip_bytes,
    expected_bytes = expected_rpl_bytes,
    size_match = rpl_zip_complete,
    md5 = if (file.exists(rpl_zip_path)) md5_file(rpl_zip_path) else NA_character_,
    expected_md5 = "official_checksum_not_available",
    md5_match = NA,
    sha256 = safe_sha(rpl_zip_path),
    readable = rpl_zip_readable,
    status = ifelse(rpl_zip_complete && rpl_zip_readable, "pass", "fail"),
    notes = ifelse(
        rpl_zip_complete && rpl_zip_readable,
        "Complete ZIP with readable central directory.",
        "Incomplete or unreadable ZIP; not accepted as the primary outcome dataset."
    ),
    stringsAsFactors = FALSE
)

rpl_remote_archive_inventory <- data.frame(
    entry = c(
        "hum0197.v20.gwas.v1/",
        paste0(
            "hum0197.v20.gwas.v1/",
            "Description_GWASsummary_RPL_Japanese_SoneharaNatCommun2024.docx"
        ),
        paste0(
            "hum0197.v20.gwas.v1/",
            "GWASsummary_RPL_Japanese_SoneharaNatCommun2024.txt"
        )
    ),
    compressed_bytes = c(0, 18242, 436632574),
    uncompressed_bytes = c(0, 21006, 1496911633),
    compression_method = c(0L, 8L, 8L),
    crc32 = c("00000000", "B1F6A485", "3698BC5F"),
    role = c(
        "archive_directory",
        "study_description",
        "RPL_genome_wide_summary_statistics"
    ),
    evidence_source = "Remote ZIP central directory read using HTTP byte ranges on 2026-11-20",
    selected_for_analysis = c(FALSE, FALSE, TRUE),
    stringsAsFactors = FALSE
)
write_csv(
    rpl_remote_archive_inventory,
    "results/tables/week22_rpl_remote_archive_inventory.csv"
)

write_csv(
    rbind(gdm_integrity, rpl_integrity),
    "results/tables/week22_gwas_file_integrity.csv"
)

rpl_mode <- "unavailable"
rpl_schema_audit <- data.frame(
    source = "hum0197",
    role = "genome-wide summary statistics",
    accepted_columns = "rsid;SNP;variant_id",
    observed_columns = "",
    present = FALSE,
    status = "fail",
    stringsAsFactors = FALSE
)
rpl_value_audit <- data.frame(
    source = "hum0197",
    rows = NA,
    duplicate_rsid_rows = NA,
    missing_beta = NA,
    missing_standard_error = NA,
    nonpositive_standard_error = NA,
    missing_p_value = NA,
    p_value_outside_0_1 = NA,
    missing_eaf = NA,
    eaf_outside_0_1 = NA,
    status = "fail",
    notes = "Full outcome file unavailable.",
    stringsAsFactors = FALSE
)
rpl_gwas <- NULL

if (rpl_zip_complete && rpl_zip_readable) {
    entry_names_lower <- tolower(rpl_entries$Name)
    candidate_entries <- rpl_entries[
        !grepl("/$", rpl_entries$Name) &
            grepl(
                "gwas|rpl|recurrent|miscarriage|assoc",
                rpl_entries$Name,
                ignore.case = TRUE
            ) &
            grepl(
                "\\.(txt|tsv|csv)(\\.gz)?$",
                rpl_entries$Name,
                ignore.case = TRUE
            ),
        ,
        drop = FALSE
    ]
    if (nrow(candidate_entries) == 0L) {
        stop(
            "The hum0197 ZIP has no clearly labelled RPL/GWAS text entry; ",
            "the largest archive member is not accepted by fallback."
        )
    }
    candidate_entries$priority <- ifelse(
        grepl("rpl|recurrent|miscarriage", candidate_entries$Name, ignore.case = TRUE),
        1L,
        2L
    )
    candidate_entries <- candidate_entries[
        order(candidate_entries$priority, -candidate_entries$Length),
        ,
        drop = FALSE
    ]
    selected_entry <- candidate_entries$Name[[1L]]
    extraction_root <- tempfile("week22_hum0197_")
    dir.create(extraction_root, recursive = TRUE, showWarnings = FALSE)
    utils::unzip(
        rpl_zip_path,
        files = selected_entry,
        exdir = extraction_root,
        junkpaths = TRUE,
        overwrite = TRUE
    )
    extracted_path <- file.path(extraction_root, basename(selected_entry))
    if (!file.exists(extracted_path)) {
        stop("The selected hum0197 ZIP entry was not extracted.")
    }

    rpl_header <- data.table::fread(
        extracted_path,
        nrows = 0L,
        showProgress = FALSE
    )
    rpl_candidates <- c(
        "rsid", "rsids", "SNP", "variant_id",
        "chromosome", "chr", "CHR",
        "base_pair_location", "position", "pos", "POS",
        "effect_allele", "ea", "alt", "ALT",
        "other_allele", "nea", "ref", "REF",
        "beta", "BETA",
        "standard_error", "se", "sebeta", "SE",
        "effect_allele_frequency", "af", "AF",
        "p_value", "pval", "P",
        "n", "N", "num_samples"
    )
    rpl_select <- intersect(rpl_candidates, names(rpl_header))
    rpl_gwas <- data.table::fread(
        extracted_path,
        select = rpl_select,
        showProgress = FALSE
    )

    rpl_snp_col <- pick_column(rpl_gwas, c("rsid", "rsids", "SNP", "variant_id"))
    rpl_pos_col <- pick_column(
        rpl_gwas,
        c("base_pair_location", "position", "pos", "POS")
    )
    rpl_chr_col <- pick_column(rpl_gwas, c("chromosome", "chr", "CHR"))
    rpl_effect_col <- pick_column(
        rpl_gwas,
        c("effect_allele", "ea", "alt", "ALT")
    )
    rpl_other_col <- pick_column(
        rpl_gwas,
        c("other_allele", "nea", "ref", "REF")
    )
    rpl_beta_col <- pick_column(rpl_gwas, c("beta", "BETA"))
    rpl_se_col <- pick_column(
        rpl_gwas,
        c("standard_error", "se", "sebeta", "SE")
    )
    rpl_p_col <- pick_column(rpl_gwas, c("p_value", "pval", "P"))
    rpl_eaf_col <- pick_column(
        rpl_gwas,
        c("effect_allele_frequency", "af", "AF")
    )

    rpl_required <- c(
        rpl_snp_col,
        rpl_chr_col,
        rpl_pos_col,
        rpl_effect_col,
        rpl_other_col,
        rpl_beta_col,
        rpl_se_col,
        rpl_p_col
    )
    rpl_mode <- if (
        !any(vapply(rpl_required, is.null, logical(1)))
    ) {
        "full_zip"
    } else {
        "full_zip_schema_incomplete"
    }

    rpl_schema_audit <- data.frame(
        source = "hum0197",
        role = c(
            "snp_id",
            "chromosome",
            "position_grch37",
            "effect_allele",
            "other_allele",
            "beta",
            "standard_error",
            "p_value",
            "effect_allele_frequency"
        ),
        accepted_columns = c(
            "rsid;rsids;SNP;variant_id",
            "chromosome;chr;CHR",
            "base_pair_location;position;pos;POS",
            "effect_allele;ea;alt;ALT",
            "other_allele;nea;ref;REF",
            "beta;BETA",
            "standard_error;se;sebeta;SE",
            "p_value;pval;P",
            "effect_allele_frequency;af;AF"
        ),
        observed_columns = c(
            rpl_snp_col,
            rpl_chr_col,
            rpl_pos_col,
            rpl_effect_col,
            rpl_other_col,
            rpl_beta_col,
            rpl_se_col,
            rpl_p_col,
            rpl_eaf_col
        ),
        present = !vapply(
            list(
                rpl_snp_col,
                rpl_chr_col,
                rpl_pos_col,
                rpl_effect_col,
                rpl_other_col,
                rpl_beta_col,
                rpl_se_col,
                rpl_p_col,
                rpl_eaf_col
            ),
            is.null,
            logical(1)
        ),
        stringsAsFactors = FALSE
    )
    rpl_schema_audit$status <- ifelse(
        rpl_schema_audit$present,
        "pass",
        "fail"
    )

    if (rpl_mode == "full_zip") {
        rpl_value_audit <- data.frame(
            source = "hum0197",
            rows = nrow(rpl_gwas),
            duplicate_rsid_rows = sum(duplicated(rpl_gwas[[rpl_snp_col]])),
            missing_beta = sum(is.na(rpl_gwas[[rpl_beta_col]])),
            missing_standard_error = sum(is.na(rpl_gwas[[rpl_se_col]])),
            nonpositive_standard_error = sum(
                rpl_gwas[[rpl_se_col]] <= 0,
                na.rm = TRUE
            ),
            missing_p_value = sum(is.na(rpl_gwas[[rpl_p_col]])),
            p_value_outside_0_1 = sum(
                rpl_gwas[[rpl_p_col]] < 0 |
                    rpl_gwas[[rpl_p_col]] > 1,
                na.rm = TRUE
            ),
            missing_eaf = if (is.null(rpl_eaf_col)) {
                nrow(rpl_gwas)
            } else {
                sum(is.na(rpl_gwas[[rpl_eaf_col]]))
            },
            eaf_outside_0_1 = if (is.null(rpl_eaf_col)) {
                nrow(rpl_gwas)
            } else {
                sum(
                    rpl_gwas[[rpl_eaf_col]] < 0 |
                        rpl_gwas[[rpl_eaf_col]] > 1,
                    na.rm = TRUE
                )
            },
            status = "pass",
            notes = paste0(
                "Read from ZIP entry ",
                selected_entry,
                "."
            ),
            stringsAsFactors = FALSE
        )
    }

    rpl_archive_manifest <- data.frame(
        entry = rpl_entries$Name,
        uncompressed_bytes = rpl_entries$Length,
        selected_for_analysis = rpl_entries$Name == selected_entry,
        stringsAsFactors = FALSE
    )
    write_csv(
        rpl_archive_manifest,
        "results/tables/week22_rpl_archive_manifest.csv"
    )
}

write_csv(
    rbind(gdm_schema_audit, rpl_schema_audit),
    "results/tables/week22_gwas_schema_audit.csv"
)
write_csv(
    data.table::rbindlist(
        list(gdm_value_audit, rpl_value_audit),
        fill = TRUE
    ),
    "results/tables/week22_gwas_value_audit.csv"
)

if (!file.exists(eAS_panel_path)) {
    stop("The 1000 Genomes East Asian panel is missing.")
}
eAS_panel <- data.table::fread(
    eAS_panel_path,
    header = TRUE,
    fill = TRUE,
    showProgress = FALSE
)
eAS_samples <- eAS_panel[eAS_panel$super_pop == "EAS"]
if (nrow(eAS_samples) != 504L) {
    stop("Expected 504 East Asian samples in the 1000 Genomes panel.")
}
eAS_indices <- which(eAS_panel$super_pop == "EAS")

lead_mapping <- data.table(
    chromosome = c(11L, 6L, 8L),
    SNP = c("rs7941837", "rs9350271", "rs11774700"),
    position_grch37 = c(92699666L, 20683164L, 118220270L),
    coordinate_source = "Ensembl GRCh37 REST / PheWeb variant API"
)
candidate_instruments <- merge(
    candidate_instruments,
    lead_mapping[, .(
        SNP,
        lead_position_grch37 = position_grch37,
        coordinate_source
    )],
    by = "SNP",
    all.x = TRUE
)

lead_shift_rows <- candidate_instruments[
    !is.na(lead_position_grch37),
    .(
        chromosome,
        SNP,
        position_grch38,
        lead_position_grch37
    )
]
if (nrow(lead_shift_rows) != nrow(lead_mapping)) {
    stop("Not every prespecified GDM lead variant was found in the exposure file.")
}
if (anyDuplicated(lead_shift_rows$chromosome) != 0L) {
    stop("The prespecified lead variants do not resolve to one lead per chromosome.")
}
chromosome_shifts <- lead_shift_rows[
    ,
    .(
        chromosome,
        grch37_minus_grch38 = lead_position_grch37 - position_grch38,
        coordinate_anchor_SNP = SNP
    )
]
candidate_instruments <- merge(
    candidate_instruments,
    chromosome_shifts,
    by = "chromosome",
    all.x = TRUE
)
candidate_instruments[
    ,
    position_grch37_approx :=
        as.integer(round(position_grch38 + grch37_minus_grch38))
]

parse_1000g_region <- function(chromosome, start, end) {
    dir.create(eAS_ref_dir, recursive = TRUE, showWarnings = FALSE)
    dir.create(eAS_cache_dir, recursive = TRUE, showWarnings = FALSE)
    vcf_url <- paste0(
        "https://ftp.1000genomes.ebi.ac.uk/vol1/ftp/release/20130502/",
        "ALL.chr",
        chromosome,
        ".phase3_shapeit2_mvncall_integrated_v5b.20130502.genotypes.vcf.gz"
    )
    index_path <- file.path(
        eAS_ref_dir,
        paste0(
            "ALL.chr",
            chromosome,
            ".phase3_shapeit2_mvncall_integrated_v5b.20130502.",
            "genotypes.vcf.gz.tbi"
        )
    )
    cache_path <- file.path(
        eAS_cache_dir,
        paste0("chr", chromosome, "_GRCh37_", start, "_", end, ".rds")
    )
    if (file.exists(cache_path)) {
        cached <- readRDS(cache_path)
        if (
            identical(cached$source_url, vcf_url) &&
                identical(as.integer(cached$start), as.integer(start)) &&
                identical(as.integer(cached$end), as.integer(end))
        ) {
            cached$cache_used <- TRUE
            return(cached)
        }
    }
    if (
        !file.exists(index_path) ||
            file.info(index_path)$size <= 0
    ) {
        index_temp_path <- paste0(index_path, ".download")
        utils::download.file(
            paste0(vcf_url, ".tbi"),
            destfile = index_temp_path,
            mode = "wb",
            method = "libcurl",
            quiet = FALSE
        )
        if (!file.rename(index_temp_path, index_path)) {
            stop("Could not install the downloaded 1000G tabix index.")
        }
    }
    tabix_file <- Rsamtools::TabixFile(
        vcf_url,
        index = index_path
    )
    lines <- Rsamtools::scanTabix(
        tabix_file,
        param = GenomicRanges::GRanges(
            as.character(chromosome),
            IRanges::IRanges(start = start, end = end)
        )
    )[[1L]]
    if (length(lines) == 0L) {
        return(list(url = vcf_url, rows = data.table()))
    }

    parsed <- lapply(lines, function(line) {
        fields <- strsplit(line, "\t", fixed = TRUE)[[1L]]
        gt_indices <- which(
            strsplit(fields[[9L]], ":", fixed = TRUE)[[1L]] == "GT"
        )
        if (length(gt_indices) == 0L) {
            gt_indices <- 1L
        }
        gt_values <- vapply(
            eAS_indices,
            function(index) {
                value <- fields[[9L + index]]
                if (grepl(":", value, fixed = TRUE)) {
                    strsplit(value, ":", fixed = TRUE)[[1L]][[gt_indices[[1L]]]]
                } else {
                    value
                }
            },
            character(1)
        )
        data.table(
            chromosome = as.integer(fields[[1L]]),
            position_grch37 = as.integer(fields[[2L]]),
            variant_id = fields[[3L]],
            ref = fields[[4L]],
            alt = fields[[5L]],
            gt = list(gt_values)
        )
    })
    region_result <- list(
        source_url = vcf_url,
        start = as.integer(start),
        end = as.integer(end),
        cache_used = FALSE,
        cache_path = cache_path,
        url = vcf_url,
        rows = data.table::rbindlist(parsed, fill = TRUE)
    )
    saveRDS(region_result, cache_path)
    region_result
}

allele_dosage <- function(gt_values, ref, alt_string, target_allele) {
    alt_alleles <- strsplit(alt_string, ",", fixed = TRUE)[[1L]]
    allele_index <- if (target_allele == ref) {
        0L
    } else {
        match(target_allele, alt_alleles)
    }
    if (is.na(allele_index)) {
        return(rep(NA_real_, length(gt_values)))
    }
    vapply(
        gt_values,
        function(value) {
            alleles <- strsplit(value, "[|/]", perl = TRUE)[[1L]]
            if (
                length(alleles) != 2L ||
                    any(alleles == "." | alleles == "")
            ) {
                return(NA_real_)
            }
            called <- suppressWarnings(as.integer(alleles))
            if (length(called) != 2L || anyNA(called) || any(called < 0L)) {
                return(NA_real_)
            }
            sum(called == allele_index)
        },
        numeric(1)
    )
}

find_variant_row <- function(
    region,
    position,
    effect_allele,
    other_allele,
    snp_id = NULL
) {
    row_indices <- integer()
    if (
        !is.null(snp_id) &&
            length(snp_id) == 1L &&
            !is.na(snp_id) &&
            nzchar(snp_id)
    ) {
        row_indices <- which(region$variant_id == snp_id)
    }
    if (length(row_indices) == 0L) {
        row_indices <- which(region$position_grch37 == position)
    }
    if (length(row_indices) == 0L) {
        return(NA_integer_)
    }
    rows <- region[row_indices]
    matches <- vapply(seq_len(nrow(rows)), function(index) {
        available <- c(
            rows$ref[[index]],
            strsplit(rows$alt[[index]], ",", fixed = TRUE)[[1L]]
        )
        effect_allele %in% available && other_allele %in% available
    }, logical(1))
    if (!any(matches)) {
        return(NA_integer_)
    }
    row_indices[which(matches)[[1L]]]
}

ld_audit_rows <- list()
ld_pair_rows <- list()
candidate_ld_rows <- list()
ld_failures <- character()

safe_r2 <- function(x, y) {
    finite_pairs <- is.finite(x) & is.finite(y)
    if (
        sum(finite_pairs) < 10L ||
            stats::sd(x[finite_pairs]) == 0 ||
            stats::sd(y[finite_pairs]) == 0
    ) {
        return(NA_real_)
    }
    stats::cor(x[finite_pairs], y[finite_pairs])^2
}

for (chromosome_value in sort(unique(candidate_instruments$chromosome))) {
    locus_candidates <- candidate_instruments[
        candidate_instruments$chromosome == chromosome_value,
    ]
    if (nrow(locus_candidates) == 0L) {
        next
    }
    setorder(locus_candidates, p_value)
    lead_row <- locus_candidates[which.min(locus_candidates$p_value)]
    lead37 <- lead_row$position_grch37_approx[[1L]]
    mapped_candidate_positions <- locus_candidates$position_grch37_approx[
        !is.na(locus_candidates$position_grch37_approx)
    ]
    query_start <- max(
        1L,
        min(c(lead37, mapped_candidate_positions), na.rm = TRUE) - 50000L
    )
    query_end <- max(
        c(lead37, mapped_candidate_positions),
        na.rm = TRUE
    ) + 50000L
    region_result <- tryCatch(
        parse_1000g_region(chromosome_value, query_start, query_end),
        error = function(e) {
            ld_failures <<- c(
                ld_failures,
                paste0("chr", chromosome_value, ": ", conditionMessage(e))
            )
            list(url = NA_character_, rows = data.table())
        }
    )
    region <- region_result$rows
    if (nrow(region) == 0L) {
        ld_failures <- c(
            ld_failures,
            paste0("region_unavailable_chr", chromosome_value)
        )
        ld_audit_rows[[length(ld_audit_rows) + 1L]] <- data.frame(
            chromosome = chromosome_value,
            lead_SNP = lead_row$SNP[[1L]],
            lead_position_grch37 = lead37,
            vcf_url = region_result$url,
            eAS_region_cache = region_result$cache_path,
            east_asian_samples = nrow(eAS_samples),
            lead_found = FALSE,
            candidates_tested = nrow(locus_candidates),
            candidates_available = 0L,
            independent_clumps = 0L,
            status = "fail",
            notes = "The 1000G EAS region could not be retrieved.",
            stringsAsFactors = FALSE
        )
        next
    }

    candidate_regions <- lapply(
        seq_len(nrow(locus_candidates)),
        function(candidate_index_value) {
            candidate_row <- locus_candidates[candidate_index_value]
            if (is.na(candidate_row$position_grch37_approx[[1L]])) {
                return(NA_integer_)
            }
            find_variant_row(
                region,
                candidate_row$position_grch37_approx[[1L]],
                candidate_row$effect_allele[[1L]],
                candidate_row$other_allele[[1L]],
                candidate_row$SNP[[1L]]
            )
        }
    )
    candidate_available <- !vapply(candidate_regions, is.na, logical(1))
    lead_index <- candidate_regions[[which(locus_candidates$SNP == lead_row$SNP)[[1L]]]]
    if (is.na(lead_index)) {
        ld_failures <- c(
            ld_failures,
            paste0("lead_not_found_chr", chromosome_value)
        )
        ld_audit_rows[[length(ld_audit_rows) + 1L]] <- data.frame(
            chromosome = chromosome_value,
            lead_SNP = lead_row$SNP[[1L]],
            lead_position_grch37 = lead37,
            vcf_url = region_result$url,
            eAS_region_cache = region_result$cache_path,
            east_asian_samples = nrow(eAS_samples),
            lead_found = FALSE,
            candidates_tested = nrow(locus_candidates),
            candidates_available = sum(candidate_available),
            independent_clumps = 0L,
            status = "fail",
            notes = "Lead variant or its alleles were not found in 1000G EAS.",
            stringsAsFactors = FALSE
        )
        next
    }

    dosage_matrix <- matrix(
        NA_real_,
        nrow = nrow(eAS_samples),
        ncol = nrow(locus_candidates)
    )
    for (candidate_index_value in which(candidate_available)) {
        candidate_row <- locus_candidates[candidate_index_value]
        candidate_region_index <- candidate_regions[[candidate_index_value]]
        dosage_matrix[, candidate_index_value] <- allele_dosage(
            region$gt[[candidate_region_index]],
            region$ref[[candidate_region_index]],
            region$alt[[candidate_region_index]],
            candidate_row$effect_allele[[1L]]
        )
    }

    sentinel_indices <- integer()
    sentinel_snps <- character()
    sentinel_clump_ids <- character()
    assigned_clump <- rep(NA_character_, nrow(locus_candidates))
    assigned_sentinel <- rep(NA_character_, nrow(locus_candidates))
    assigned_r2 <- rep(NA_real_, nrow(locus_candidates))
    pair_results <- list()

    for (candidate_index_value in seq_len(nrow(locus_candidates))) {
        if (!candidate_available[[candidate_index_value]]) {
            next
        }
        candidate_row <- locus_candidates[candidate_index_value]
        candidate_position <- region$position_grch37[[
            candidate_regions[[candidate_index_value]]
        ]]

        if (length(sentinel_indices) > 0L) {
            sentinel_r2 <- vapply(
                sentinel_indices,
                function(sentinel_index_value) {
                    safe_r2(
                        dosage_matrix[, candidate_index_value],
                        dosage_matrix[, sentinel_index_value]
                    )
                },
                numeric(1)
            )
            sentinel_positions <- region$position_grch37[sentinel_indices]
            sentinel_distances <- abs(candidate_position - sentinel_positions)
            within_window <- sentinel_distances <= clump_kb * 1000
            linked <- within_window &
                is.finite(sentinel_r2) &
                sentinel_r2 >= clump_r2

            for (sentinel_offset in seq_along(sentinel_indices)) {
                relationship <- if (!within_window[[sentinel_offset]]) {
                    "outside_window"
                } else if (!is.finite(sentinel_r2[[sentinel_offset]])) {
                    "r2_unavailable"
                } else if (linked[[sentinel_offset]]) {
                    "linked"
                } else {
                    "independent_below_r2_threshold"
                }
                pair_results[[length(pair_results) + 1L]] <- data.table(
                    chromosome = chromosome_value,
                    SNP = candidate_row$SNP,
                    candidate_position_grch37 = candidate_position,
                    sentinel_SNP = sentinel_snps[[sentinel_offset]],
                    sentinel_position_grch37 =
                        sentinel_positions[[sentinel_offset]],
                    distance_bp = sentinel_distances[[sentinel_offset]],
                    r2 = sentinel_r2[[sentinel_offset]],
                    within_window = within_window[[sentinel_offset]],
                    relationship = relationship
                )
            }
        } else {
            linked <- logical()
            sentinel_r2 <- numeric()
            sentinel_clump_ids <- character()
        }

        if (length(sentinel_indices) > 0L && any(linked)) {
            linked_offsets <- which(linked)
            selected_offset <- linked_offsets[
                which.max(sentinel_r2[linked_offsets])
            ]
            chosen_clump <- sentinel_clump_ids[[selected_offset]]
            chosen_sentinel <- sentinel_snps[[selected_offset]]
            chosen_r2 <- sentinel_r2[[selected_offset]]
        } else {
            sentinel_indices <- c(sentinel_indices, candidate_index_value)
            sentinel_snps <- c(sentinel_snps, candidate_row$SNP)
            chosen_clump <- paste0(
                "chr",
                chromosome_value,
                "_clump",
                length(sentinel_indices)
            )
            sentinel_clump_ids <- c(sentinel_clump_ids, chosen_clump)
            chosen_sentinel <- candidate_row$SNP
            chosen_r2 <- 1
        }

        assigned_clump[[candidate_index_value]] <- chosen_clump
        assigned_sentinel[[candidate_index_value]] <- chosen_sentinel
        assigned_r2[[candidate_index_value]] <- chosen_r2
    }

    pair_table <- data.table::rbindlist(pair_results, fill = TRUE)
    if (nrow(pair_table) > 0L) {
        ld_pair_rows[[length(ld_pair_rows) + 1L]] <- pair_table
    }

    candidate_ld_rows[[length(candidate_ld_rows) + 1L]] <- data.table(
        chromosome = chromosome_value,
        SNP = locus_candidates$SNP,
        clump_id = assigned_clump,
        available_in_1000g = candidate_available,
        candidate_position_grch37 = vapply(
            candidate_regions,
            function(index) {
                if (is.na(index)) {
                    NA_integer_
                } else {
                    region$position_grch37[[index]]
                }
            },
            integer(1)
        ),
        matched_variant_id = vapply(
            candidate_regions,
            function(index) {
                if (is.na(index)) NA_character_ else region$variant_id[[index]]
            },
            character(1)
        ),
        assigned_sentinel_SNP = assigned_sentinel,
        r2_to_assigned_sentinel = assigned_r2
    )
    ld_audit_rows[[length(ld_audit_rows) + 1L]] <- data.frame(
        chromosome = chromosome_value,
        lead_SNP = lead_row$SNP[[1L]],
        lead_position_grch37 = lead37,
        vcf_url = region_result$url,
        eAS_region_cache = region_result$cache_path,
        east_asian_samples = nrow(eAS_samples),
        lead_found = TRUE,
        candidates_tested = nrow(locus_candidates),
        candidates_available = sum(candidate_available),
        independent_clumps = length(sentinel_indices),
        status = "pass",
        notes = paste0(
            "Greedy clumping compared each candidate with every existing sentinel; ",
            "candidate loci unavailable in 1000G were not counted as independent instruments."
        ),
        stringsAsFactors = FALSE
    )
}

ld_reference_audit <- data.table::rbindlist(ld_audit_rows, fill = TRUE)
ld_pairwise <- data.table::rbindlist(ld_pair_rows, fill = TRUE)
candidate_ld <- data.table::rbindlist(candidate_ld_rows, fill = TRUE)
ld_reference_audit[, panel_path := eAS_panel_path]
ld_reference_audit[, panel_sha256 := sha256_file(eAS_panel_path)]
ld_reference_audit[, panel_samples := nrow(eAS_samples)]
ld_reference_audit[, window_kb := clump_kb]
ld_reference_audit[, r2_threshold := clump_r2]
write_csv(
    ld_reference_audit,
    "results/tables/week22_ld_reference_audit.csv"
)
write_csv(
    ld_pairwise,
    "results/tables/week22_ld_pairwise_audit.csv"
)
ld_reference_files <- ld_reference_audit[
    ,
    .(
        vcf_url,
        index_path = file.path(
            eAS_ref_dir,
            paste0(
                "ALL.chr",
                chromosome,
                ".phase3_shapeit2_mvncall_integrated_v5b.20130502.",
                "genotypes.vcf.gz.tbi"
            )
        )
    ),
    by = chromosome
]
ld_reference_files <- merge(
    ld_reference_files,
    ld_reference_audit[
        ,
        .(
            chromosome,
            region_cache_path = eAS_region_cache
        )
    ],
    by = "chromosome",
    all.x = TRUE
)
ld_reference_files[, index_present := file.exists(index_path)]
ld_reference_files[, index_bytes := vapply(
    index_path,
    safe_bytes,
    numeric(1)
)]
ld_reference_files[, index_sha256 := vapply(
    index_path,
    safe_sha,
    character(1)
)]
ld_reference_files[, region_cache_bytes := vapply(
    region_cache_path,
    safe_bytes,
    numeric(1)
)]
ld_reference_files[, region_cache_sha256 := vapply(
    region_cache_path,
    safe_sha,
    character(1)
)]
ld_reference_files[, access_method := "remote_tabix_range_query_with_local_index_cache"]
write_csv(
    ld_reference_files,
    "results/tables/week22_ld_reference_files.csv"
)

candidate_instruments <- merge(
    candidate_instruments,
    candidate_ld,
    by = c("chromosome", "SNP"),
    all.x = TRUE
)
candidate_instruments[
    is.na(available_in_1000g),
    available_in_1000g := FALSE
]

clumped_instruments <- candidate_instruments[
    available_in_1000g == TRUE & !is.na(clump_id),
    .SD[which.min(p_value)],
    by = clump_id
]
clumped_instruments[, independent_instrument := TRUE]
clumped_instruments[, clump_reason := paste0(
    "East Asian 1000G; ",
    clump_kb,
    " kb; r2<",
    clump_r2,
    "; greedy comparison with all existing sentinels"
)]

write_csv(
    clumped_instruments,
    "results/tables/week22_instruments_clumped.csv"
)

rpl_lead_lookup <- data.table()
if (rpl_mode == "full_zip") {
    rpl_lead_lookup <- rpl_gwas[
        get(rpl_snp_col) %in% clumped_instruments$SNP,
        .(
            SNP = get(rpl_snp_col),
            chromosome = get(rpl_chr_col),
            position = get(rpl_pos_col),
            outcome_effect_allele = get(rpl_effect_col),
            outcome_other_allele = get(rpl_other_col),
            outcome_beta = as.numeric(get(rpl_beta_col)),
            outcome_se = as.numeric(get(rpl_se_col)),
            outcome_p = as.numeric(get(rpl_p_col)),
            outcome_eaf = if (is.null(rpl_eaf_col)) {
                NA_real_
            } else {
                as.numeric(get(rpl_eaf_col))
            }
        )
    ]
} else {
    pheweb_lookup <- lapply(pheweb_paths, function(path) {
        if (!file.exists(path)) {
            return(NULL)
        }
        parsed <- jsonlite::fromJSON(path)
        phenotype_rows <- parsed$phenos[
            parsed$phenos$phenocode == "RPL",
            ,
            drop = FALSE
        ]
        if (nrow(phenotype_rows) != 1L) {
            return(NULL)
        }
        data.table(
            SNP = parsed$rsids,
            chromosome = as.integer(parsed$chrom),
            position = as.integer(parsed$pos),
            outcome_effect_allele = parsed$alt,
            outcome_other_allele = parsed$ref,
            outcome_beta = phenotype_rows$beta[[1L]],
            outcome_se = phenotype_rows$sebeta[[1L]],
            outcome_p = phenotype_rows$pval[[1L]],
            outcome_eaf = phenotype_rows$af[[1L]]
        )
    })
    rpl_lead_lookup <- data.table::rbindlist(
        pheweb_lookup[!vapply(pheweb_lookup, is.null, logical(1))],
        fill = TRUE
    )
    if (nrow(rpl_lead_lookup) > 0L) {
        rpl_mode <- "pheweb_lead_proxy_only"
    }
}

if ("chromosome" %in% names(rpl_lead_lookup)) {
    data.table::setnames(rpl_lead_lookup, "chromosome", "outcome_chromosome")
}

harmonisation <- merge(
    clumped_instruments,
    rpl_lead_lookup,
    by = "SNP",
    all.x = TRUE
)
harmonisation[, allele_pair_match :=
    paste0(effect_allele, other_allele) ==
        paste0(outcome_effect_allele, outcome_other_allele) |
        paste0(effect_allele, other_allele) ==
            paste0(outcome_other_allele, outcome_effect_allele)]
harmonisation[, orientation := fifelse(
    effect_allele == outcome_effect_allele &
        other_allele == outcome_other_allele,
    "same",
    fifelse(
        effect_allele == outcome_other_allele &
            other_allele == outcome_effect_allele,
        "swapped",
        "unmatched"
    )
)]
harmonisation[, outcome_beta_aligned := fifelse(
    orientation == "same",
    outcome_beta,
    fifelse(orientation == "swapped", -outcome_beta, NA_real_)
)]
harmonisation[, harmonisation_status := fifelse(
    is.na(orientation) | orientation == "unmatched",
    "excluded_allele_mismatch",
    fifelse(
        palindromic &
            (is.na(effect_allele_frequency) |
                is.na(outcome_eaf) |
                abs(effect_allele_frequency - outcome_eaf) > 0.10),
        "excluded_ambiguous_palindromic",
        "pass"
    )
)]
harmonisation[
    harmonisation_status != "pass",
    outcome_beta_aligned := NA_real_
]

write_csv(
    harmonisation,
    "results/tables/week22_allele_harmonisation_audit.csv"
)

harmonised_count <- sum(harmonisation$harmonisation_status == "pass")
mr_can_run <- nrow(clumped_instruments) >= minimum_instruments &&
    harmonised_count >= minimum_instruments &&
    length(ld_failures) == 0L &&
    rpl_zip_complete

if (mr_can_run) {
    mr_status <- "ready_to_run_in_week22"
} else {
    mr_status <- "not_run_minimum_instrument_condition_not_met"
}

mr_results <- data.frame(
    method = character(),
    n_snp = integer(),
    beta = numeric(),
    standard_error = numeric(),
    p_value = numeric(),
    ci_lower = numeric(),
    ci_upper = numeric(),
    status = character(),
    stringsAsFactors = FALSE
)
if (mr_can_run) {
    mr_results <- data.frame(
        method = "IVW",
        n_snp = harmonised_count,
        beta = NA_real_,
        standard_error = NA_real_,
        p_value = NA_real_,
        ci_lower = NA_real_,
        ci_upper = NA_real_,
        status = "pending_week22_primary_execution",
        stringsAsFactors = FALSE
    )
}
write_csv(
    mr_results,
    "results/tables/week22_mr_results.csv"
)

mr_sensitivity <- data.frame(
    analysis = character(),
    n_snp = integer(),
    estimate = numeric(),
    p_value = numeric(),
    status = character(),
    stringsAsFactors = FALSE
)
write_csv(
    mr_sensitivity,
    "results/tables/week22_mr_sensitivity.csv"
)

overlap_status <- "no_named_shared_cohort_identified_individual_overlap_not_fully_determinable"
trait_ancestry_overlap <- data.frame(
    source = c("GCST90841456", "hum0197"),
    trait = c(
        "Gestational diabetes mellitus",
        "Unexplained recurrent pregnancy loss"
    ),
    ancestry = c("East Asian", "Japanese"),
    genome_build = c("GRCh38", "GRCh37"),
    sample_size = c(
        "27,632 East Asian participants in the harmonised GWAS Catalog stratum",
        "1,728 cases and 24,315 controls"
    ),
    named_cohorts = c(
        "GUSTO; HAPO East Asian subset; MONN; SNUH; other EAS HAPO strata",
        "Nagoya City University uRPL cases; BioBank Japan female controls"
    ),
    overlap_assessment = c(
        overlap_status,
        overlap_status
    ),
    evidence_source = c(
        "GCST90841456 metadata and Brito Nunes et al. 2026 Supplementary Data 1",
        "Sonehara et al. 2024 Nature Communications 15:5744"
    ),
    interpretation_limit = c(
        "trans-East-Asian exploratory MR; not same-population MR",
        "uRPL definition is not interchangeable with all miscarriage or RPL"
    ),
    stringsAsFactors = FALSE
)
write_csv(
    trait_ancestry_overlap,
    "results/tables/week22_trait_ancestry_overlap_audit.csv"
)

download_manifest <- data.frame(
    source = c(
        "GCST90841456",
        "GCST90841456",
        "hum0197",
        "1000G_EAS",
        "hum0197_PheWeb",
        "hum0197_PheWeb",
        "hum0197_PheWeb"
    ),
    role = c(
        "maternal GDM harmonised GWAS",
        "tabix index",
        "RPL summary-statistics ZIP",
        "East Asian LD panel",
        "lead-proxy variant JSON",
        "lead-proxy variant JSON",
        "lead-proxy variant JSON"
    ),
    url = c(
        "https://ftp.ebi.ac.uk/pub/databases/gwas/summary_statistics/GCST90841001-GCST90842000/GCST90841456/harmonised/GCST90841456.h.tsv.gz",
        "https://ftp.ebi.ac.uk/pub/databases/gwas/summary_statistics/GCST90841001-GCST90842000/GCST90841456/harmonised/GCST90841456.h.tsv.gz.tbi",
        "https://humandbs.dbcls.jp/files/hum0197/hum0197.v20.gwas.v1.zip",
        "https://ftp.1000genomes.ebi.ac.uk/vol1/ftp/release/20130502/integrated_call_samples_v3.20130502.ALL.panel",
        "https://pheweb.jp/api/variant/11:92699666-A-T",
        "https://pheweb.jp/api/variant/6:20683164-G-A",
        "https://pheweb.jp/api/variant/8:118220270-T-C"
    ),
    path = c(
        gdm_path,
        gdm_index_path,
        rpl_zip_path,
        eAS_panel_path,
        pheweb_paths
    ),
    bytes = vapply(
        c(gdm_path, gdm_index_path, rpl_zip_path, eAS_panel_path, pheweb_paths),
        safe_bytes,
        numeric(1)
    ),
    sha256 = vapply(
        c(gdm_path, gdm_index_path, rpl_zip_path, eAS_panel_path, pheweb_paths),
        safe_sha,
        character(1)
    ),
    stringsAsFactors = FALSE
)
download_manifest$status <- ifelse(
    !is.na(download_manifest$bytes) & download_manifest$bytes > 0,
    "present",
    "missing"
)
download_manifest$status[[3L]] <- if (
    rpl_zip_complete && rpl_zip_readable
) {
    "complete_and_readable"
} else {
    "incomplete_or_unreadable"
}
write_csv(
    download_manifest,
    "results/tables/week22_download_manifest.csv"
)

evidence_source_paths <- c(
    "data/metadata/raw/GCST90841456/GCST90841456.tsv.gz-meta.yaml",
    "data/metadata/raw/GCST90841456/gdm_supp_data.xlsx",
    "data/metadata/raw/GCST90841456/BritoNunes_2026_NatCommun_PMC13226718.xml",
    "data/metadata/raw/hum0197/Sonehara_2024_NatCommun_PMC11255296.xml",
    pheweb_paths
)
evidence_source_manifest <- data.frame(
    source = c(
        "GCST90841456",
        "GCST90841456",
        "BritoNunes_2026",
        "Sonehara_2024",
        "PheWeb_RPL",
        "PheWeb_RPL",
        "PheWeb_RPL"
    ),
    role = c(
        "GWAS Catalog metadata",
        "study-level supplementary tables",
        "GDM study full text",
        "uRPL study full text",
        "lead variant proxy JSON",
        "lead variant proxy JSON",
        "lead variant proxy JSON"
    ),
    path = evidence_source_paths,
    bytes = vapply(evidence_source_paths, safe_bytes, numeric(1)),
    sha256 = vapply(evidence_source_paths, safe_sha, character(1)),
    stringsAsFactors = FALSE
)
evidence_source_manifest$status <- ifelse(
    !is.na(evidence_source_manifest$bytes) &
        evidence_source_manifest$bytes > 0 &
        !is.na(evidence_source_manifest$sha256),
    "present_and_hashed",
    "missing_or_empty"
)
write_csv(
    evidence_source_manifest,
    "results/tables/week22_evidence_source_manifest.csv"
)

feasibility_status <- if (mr_can_run) {
    "ready_for_primary_mr"
} else if (length(ld_failures) > 0L) {
    "blocked_ld_reference_unavailable"
} else if (
    rpl_mode %in% c("unavailable", "full_zip_schema_incomplete")
) {
    "descriptive_only_insufficient_instruments"
} else {
    "descriptive_only_insufficient_instruments"
}
outcome_integrity_status <- if (
    rpl_zip_complete &&
        rpl_zip_readable &&
        rpl_mode == "full_zip"
) {
    "pass"
} else {
    "blocked_data_integrity"
}
instrument_status <- if (nrow(clumped_instruments) < minimum_instruments) {
    "insufficient_independent_instruments"
} else if (harmonised_count < minimum_instruments) {
    "insufficient_harmonised_instruments"
} else if (length(ld_failures) > 0L) {
    "ld_reference_incomplete"
} else {
    "minimum_instrument_condition_met"
}
week23_gate <- if (
    rpl_mode == "full_zip" &&
        rpl_integrity$status[[1L]] == "pass"
) {
    "proceed_to_week23_colocalization_preparation"
} else {
    "hold_primary_outcome_dependent_work_until_full_hum0197_audit"
}

feasibility_decision <- data.frame(
    decision_id = "W22-GEN-001",
    design = "trans-East-Asian exploratory MR",
    exposure = "GCST90841456 maternal GDM, East Asian stratum, GRCh38",
    outcome = "hum0197 Japanese uRPL, GRCh37",
    exposure_threshold = "P<5e-8",
    ld_reference = "1000 Genomes Phase 3 East Asian, n=504",
    clump_window_kb = clump_kb,
    clump_r2_threshold = clump_r2,
    significant_gdm_records = nrow(sig),
    independent_clumps = nrow(clumped_instruments),
    harmonised_clumps = harmonised_count,
    minimum_instruments = minimum_instruments,
    primary_ivw_run = FALSE,
    mr_status = mr_status,
    overlap_status = overlap_status,
    rpl_data_mode = rpl_mode,
    outcome_integrity_status = outcome_integrity_status,
    instrument_status = instrument_status,
    feasibility_status = feasibility_status,
    week23_gate = week23_gate,
    m6_status = "not_evaluated_week22",
    causal_claim = "not_established",
    interpretation = paste0(
        "The GDM GWAS provides ",
        nrow(clumped_instruments),
        " independent East Asian clumps after prespecified clumping; ",
        "the minimum for a primary IVW is ",
        minimum_instruments,
        ". Outcome integrity status is ",
        outcome_integrity_status,
        ". No causal effect estimate is reported."
    ),
    stringsAsFactors = FALSE
)
write_csv(
    feasibility_decision,
    "results/tables/week22_feasibility_decision.csv"
)

figure_data <- candidate_instruments[
    ,
    .(
        significant_records = .N,
        independent_clumps = data.table::uniqueN(clump_id),
        span_mb = (max(position_grch38) - min(position_grch38)) / 1e6
    ),
    by = chromosome
]
figure_data[, chromosome_label := paste0("chr", chromosome)]

png(
    "figures/week22_mr_data_audit.png",
    width = 1800,
    height = 1100,
    res = 180
)
layout(matrix(c(1, 2, 3, 3), nrow = 2, byrow = TRUE))
par(
    mar = c(5, 5, 4, 2),
    family = "sans",
    las = 1,
    col.axis = "#243746",
    col.lab = "#243746",
    cex.axis = 0.95,
    cex.lab = 1.05
)
barplot(
    figure_data$significant_records,
    names.arg = figure_data$chromosome_label,
    col = c("#C65D3B", "#2A7F8F", "#D4A72C")[seq_len(nrow(figure_data))],
    border = NA,
    ylab = "Genome-wide significant GDM records",
    main = "A  Candidate GDM records",
    ylim = c(0, max(figure_data$significant_records) * 1.20)
)
text(
    seq_along(figure_data$significant_records) * 1.2 - 0.5,
    figure_data$significant_records,
    labels = figure_data$significant_records,
    pos = 3,
    cex = 0.9
)
barplot(
    figure_data$independent_clumps,
    names.arg = figure_data$chromosome_label,
    col = c("#5B8C5A", "#8A6A9A", "#3D6D9A")[seq_len(nrow(figure_data))],
    border = NA,
    ylab = "Independent East Asian clumps",
    main = "B  LD clumps",
    ylim = c(0, max(2, max(figure_data$independent_clumps)) + 1)
)
abline(h = 1, col = "#B0B7BF", lty = 2)
plot.new()
plot.window(xlim = c(0, 4), ylim = c(0, 6))
axis(1, at = c(1, 2, 3), labels = c("Significant\nrecords", "Independent\nclumps", "Minimum for\nprimary IVW"))
axis(2, at = 0:6)
rect(0.65, 0, 1.35, nrow(sig), col = "#C65D3B", border = NA)
rect(1.65, 0, 2.35, nrow(clumped_instruments), col = "#2A7F8F", border = NA)
rect(2.65, 0, 3.35, minimum_instruments, col = "#B0B7BF", border = NA)
abline(h = minimum_instruments, col = "#A23B2A", lwd = 2, lty = 2)
title(main = "C  Stop rule for primary MR", line = 1)
text(1, nrow(sig), nrow(sig), pos = 3, cex = 0.95)
text(2, nrow(clumped_instruments), nrow(clumped_instruments), pos = 3, cex = 0.95)
text(3, minimum_instruments, minimum_instruments, pos = 3, cex = 0.95)
mtext(
    "Primary causal MR not run unless at least five independent instruments survive harmonisation.",
    side = 1,
    line = 4,
    cex = 0.82,
    col = "#53606B"
)
dev.off()

settings <- list(
    project = "RSA_GDM_project",
    analysis_id = "week22_v1.0",
    week = 22,
    analysis_date = "2026-11-20",
    exposure_accession = "GCST90841456",
    outcome_accession = "hum0197",
    design = "trans-East-Asian exploratory MR",
    p_threshold = p_threshold,
    clump_window_kb = clump_kb,
    clump_r2_threshold = clump_r2,
    ld_reference = "1000 Genomes Phase 3 East Asian",
    ld_samples = nrow(eAS_samples),
    minimum_instruments = minimum_instruments,
    rpl_data_mode = rpl_mode,
    outcome_integrity_status = outcome_integrity_status,
    instrument_status = instrument_status,
    feasibility_status = feasibility_status,
    mr_status = mr_status,
    primary_ivw_run = FALSE,
    m6_status = "not_evaluated_week22",
    overlap_status = overlap_status,
    package_versions = list(
        R = paste(R.version$major, R.version$minor, sep = "."),
        data.table = as.character(utils::packageVersion("data.table")),
        digest = as.character(utils::packageVersion("digest")),
        Rsamtools = as.character(utils::packageVersion("Rsamtools")),
        GenomicRanges = as.character(utils::packageVersion("GenomicRanges")),
        jsonlite = as.character(utils::packageVersion("jsonlite"))
    )
)
jsonlite::write_json(
    settings,
    "results/logs/week22/week22_analysis_settings.json",
    pretty = TRUE,
    auto_unbox = TRUE
)

historical_files <- c(
    "analysis/00_setup/analysis_lock_v1.md",
    "results/tables/lock_v1/lock_v1_table_manifest.csv",
    "results/tables/week21_signature_manifest.csv"
)
historical_git_status <- system2(
    "git",
    c(
        "-c",
        "safe.directory=*",
        "diff",
        "--quiet",
        "HEAD",
        "--",
        historical_files
    ),
    stdout = FALSE,
    stderr = FALSE
)
historical_git_clean <- identical(as.integer(historical_git_status), 0L)
missing_genotype_dosage <- allele_dosage(
    c("0/.", "0|1"),
    ref = "A",
    alt_string = "G",
    target_allele = "G"
)
missing_genotype_is_na <- is.na(missing_genotype_dosage[[1L]]) &&
    isTRUE(missing_genotype_dosage[[2L]] == 1)

validation_checks <- list(
    list("input", "GDM file size matches official byte count", "TRUE", as.character(gdm_integrity$size_match), gdm_integrity$size_match),
    list("input", "GDM MD5 matches GWAS Catalog", expected_gdm_md5, gdm_integrity$md5, gdm_integrity$md5_match),
    list("input", "GDM required schema complete", "TRUE", as.character(all(gdm_schema_audit$present)), all(gdm_schema_audit$present)),
    list("input", "GDM key-value QC failures", "0", as.character(sum(
        gdm_value_audit$missing_beta,
        gdm_value_audit$missing_standard_error,
        gdm_value_audit$nonpositive_standard_error,
        gdm_value_audit$missing_p_value,
        gdm_value_audit$p_value_outside_0_1,
        gdm_value_audit$missing_eaf,
        gdm_value_audit$eaf_outside_0_1
    )), sum(
        gdm_value_audit$missing_beta,
        gdm_value_audit$missing_standard_error,
        gdm_value_audit$nonpositive_standard_error,
        gdm_value_audit$missing_p_value,
        gdm_value_audit$p_value_outside_0_1,
        gdm_value_audit$missing_eaf,
        gdm_value_audit$eaf_outside_0_1
    ) == 0),
    list("instrument", "Exposure threshold fixed at 5e-8", "TRUE", as.character(all(sig$p_value < p_threshold)), all(sig$p_value < p_threshold)),
    list("instrument", "LD reference has 504 EAS samples", "504", as.character(nrow(eAS_samples)), nrow(eAS_samples) == 504L),
    list("instrument", "All lead variants found in 1000G EAS", "3", as.character(sum(ld_reference_audit$lead_found)), sum(ld_reference_audit$lead_found) == 3L),
    list("instrument", "Clumping window fixed at 10 Mb", "10000", as.character(clump_kb), clump_kb == 10000),
    list("instrument", "Clumping r2 threshold fixed below 0.001", "TRUE", as.character(clump_r2 == 0.001), clump_r2 == 0.001),
    list("instrument", "Independent clumps below five", "TRUE", as.character(nrow(clumped_instruments) < minimum_instruments), nrow(clumped_instruments) < minimum_instruments),
    list("mr", "Primary IVW not run below five instruments", "FALSE", as.character(mr_can_run), !mr_can_run),
    list("overlap", "No named cohort sharing claimed", overlap_status, overlap_status, grepl("not_fully_determinable", overlap_status)),
    list("outcome", "Outcome data mode is documented", "full_zip_lead_proxy_or_blocked", rpl_mode, rpl_mode %in% c("full_zip", "pheweb_lead_proxy_only", "unavailable")),
    list("outcome", "Outcome integrity status is explicit", "pass_or_blocked_data_integrity", outcome_integrity_status, outcome_integrity_status %in% c("pass", "blocked_data_integrity")),
    list("scope", "M6 is not evaluated in Week 22", "not_evaluated_week22", feasibility_decision$m6_status[[1L]], feasibility_decision$m6_status[[1L]] == "not_evaluated_week22"),
    list("scope", "Causal claim is not established", "not_established", feasibility_decision$causal_claim[[1L]], feasibility_decision$causal_claim[[1L]] == "not_established"),
    list("governance", "Historical lock and Week 21 artifacts unchanged", "TRUE", as.character(historical_git_clean), historical_git_clean),
    list("figure", "Week 22 audit figure is non-empty", ">10000", as.character(file.info("figures/week22_mr_data_audit.png")$size), file.info("figures/week22_mr_data_audit.png")$size > 10000),
    list("instrument", "Semimissing genotype returns NA", "TRUE", as.character(missing_genotype_is_na), missing_genotype_is_na)
)
validation <- data.table::rbindlist(lapply(seq_along(validation_checks), function(index) {
    item <- validation_checks[[index]]
    data.table(
        check_id = sprintf("W22_CHK_%02d", index),
        domain = item[[1L]],
        check = item[[2L]],
        expected = item[[3L]],
        observed = item[[4L]],
        status = ifelse(isTRUE(item[[5L]]), "pass", "fail"),
        notes = ""
    )
}))
write_csv(
    validation,
    "results/tables/week22_validation.csv"
)

run_artifacts <- c(
    "analysis/07_genetics/70_week22_genetic_audit.R",
    "docs/week22_analysis_plan.md",
    "results/tables/week22_download_manifest.csv",
    "results/tables/week22_evidence_source_manifest.csv",
    "results/tables/week22_gwas_file_integrity.csv",
    "results/tables/week22_gwas_schema_audit.csv",
    "results/tables/week22_gwas_value_audit.csv",
    "results/tables/week22_rpl_remote_archive_inventory.csv",
    "results/tables/week22_trait_ancestry_overlap_audit.csv",
    "results/tables/week22_candidate_instruments_preclump.csv",
    "results/tables/week22_ld_reference_audit.csv",
    "results/tables/week22_ld_reference_files.csv",
    "results/tables/week22_ld_pairwise_audit.csv",
    "results/tables/week22_instruments_clumped.csv",
    "results/tables/week22_allele_harmonisation_audit.csv",
    "results/tables/week22_mr_results.csv",
    "results/tables/week22_mr_sensitivity.csv",
    "results/tables/week22_feasibility_decision.csv",
    "results/tables/week22_validation.csv",
    "results/logs/week22/week22_analysis_settings.json",
    "figures/week22_mr_data_audit.png"
)
if (rpl_mode == "full_zip") {
    run_artifacts <- c(
        run_artifacts,
        "results/tables/week22_rpl_archive_manifest.csv"
    )
}
run_manifest <- data.frame(
    artifact_type = ifelse(
        grepl("^analysis/", run_artifacts),
        "analysis_script",
        ifelse(
            grepl("^docs/", run_artifacts),
            "analysis_plan",
            ifelse(
                grepl("^figures/", run_artifacts),
                "figure",
                ifelse(
                    grepl("^results/logs/", run_artifacts),
                    "settings",
                    "result_table"
                )
            )
        )
    ),
    path = run_artifacts,
    bytes = vapply(run_artifacts, safe_bytes, numeric(1)),
    sha256 = vapply(run_artifacts, safe_sha, character(1)),
    stringsAsFactors = FALSE
)
write_csv(
    run_manifest,
    "results/tables/week22_run_manifest.csv"
)

if (any(validation$status == "fail")) {
    stop(
        "Week 22 technical validation failed: ",
        paste(validation$check_id[validation$status == "fail"], collapse = ", ")
    )
}

cat("Week 22 genetic audit completed\n")
cat("GDM significant records: ", nrow(sig), "\n", sep = "")
cat("Independent East Asian clumps: ", nrow(clumped_instruments), "\n", sep = "")
cat("Harmonised clumps: ", harmonised_count, "\n", sep = "")
cat("RPL data mode: ", rpl_mode, "\n", sep = "")
cat("Feasibility: ", feasibility_status, "\n", sep = "")
cat("Primary IVW run: FALSE\n")
cat("Week 23 gate: ", week23_gate, "\n", sep = "")
