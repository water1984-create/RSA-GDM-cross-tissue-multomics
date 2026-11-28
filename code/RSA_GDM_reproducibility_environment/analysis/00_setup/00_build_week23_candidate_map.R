#!/usr/bin/env Rscript

suppressPackageStartupMessages({
    library(httr)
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
    stop("Run the Week 23 candidate mapper from the RSA_GDM_project root.")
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

candidates <- read_csv_utf8(
    "results/tables/lock_v1/rpl_candidate_genes.csv"
)
strict <- candidates[
    candidates$candidate_tier == "strict_core",
    c(
        "candidate_order",
        "gene_symbol",
        "ensembl_id",
        "chromosomal_location"
    ),
    drop = FALSE
]
if (nrow(strict) != 80L) {
    stop("Expected exactly 80 strict_core RPL candidate genes.")
}
strict$gene_symbol <- trimws(strict$gene_symbol)

hgnc <- utils::read.delim(
    "data/raw/reference/hgnc/hgnc_complete_set_2026-11-13.txt",
    check.names = FALSE,
    stringsAsFactors = FALSE,
    quote = ""
)
hgnc_index <- match(toupper(strict$gene_symbol), toupper(hgnc$symbol))
strict$hgnc_ensembl_gene_id <- hgnc$ensembl_gene_id[hgnc_index]
strict$hgnc_location <- hgnc$location[hgnc_index]

symbols <- unique(strict$gene_symbol[
    !is.na(strict$gene_symbol) & nzchar(strict$gene_symbol)
])

lookup_symbols <- function(batch) {
    last_error <- NULL
    for (attempt in seq_len(4L)) {
        response <- tryCatch(
            httr::POST(
                "https://rest.ensembl.org/lookup/symbol/homo_sapiens",
                body = list(symbols = as.list(batch)),
                encode = "json",
                httr::content_type_json(),
                httr::accept_json(),
                httr::timeout(120)
            ),
            error = function(error) error
        )
        if (!inherits(response, "error") && !httr::http_error(response)) {
            return(jsonlite::fromJSON(
                httr::content(response, as = "text", encoding = "UTF-8"),
                simplifyVector = FALSE
            ))
        }
        last_error <- if (inherits(response, "error")) {
            conditionMessage(response)
        } else {
            paste0("HTTP ", httr::status_code(response))
        }
        if (attempt < 4L) {
            message(
                "Ensembl lookup attempt ",
                attempt,
                " failed (",
                last_error,
                "); retrying"
            )
            Sys.sleep(2^attempt)
        }
    }
    stop("Ensembl symbol lookup failed after 4 attempts: ", last_error)
}

lookup <- list()
batch_size <- 25L
batch_starts <- seq.int(1L, length(symbols), by = batch_size)
for (batch_start in batch_starts) {
    batch_end <- min(batch_start + batch_size - 1L, length(symbols))
    batch <- symbols[batch_start:batch_end]
    message(
        "Ensembl lookup ",
        batch_start,
        "-",
        batch_end,
        " of ",
        length(symbols)
    )
    result <- lookup_symbols(batch)
    lookup[names(result)] <- result
    Sys.sleep(2)
}

lookup_value <- function(symbol, field) {
    record <- lookup[[toupper(symbol)]]
    if (is.null(record) && !is.null(lookup[[symbol]])) {
        record <- lookup[[symbol]]
    }
    if (is.null(record) || is.null(record[[field]])) {
        return(NA_character_)
    }
    as.character(record[[field]][[1L]])
}

strict$ensembl_gene_id <- vapply(
    strict$gene_symbol,
    lookup_value,
    character(1),
    field = "id"
)
strict$ensembl_display_name <- vapply(
    strict$gene_symbol,
    lookup_value,
    character(1),
    field = "display_name"
)
strict$chr <- vapply(
    strict$gene_symbol,
    lookup_value,
    character(1),
    field = "seq_region_name"
)
strict$start <- suppressWarnings(as.integer(vapply(
    strict$gene_symbol,
    lookup_value,
    character(1),
    field = "start"
)))
strict$end <- suppressWarnings(as.integer(vapply(
    strict$gene_symbol,
    lookup_value,
    character(1),
    field = "end"
)))
strict$strand <- suppressWarnings(as.integer(vapply(
    strict$gene_symbol,
    lookup_value,
    character(1),
    field = "strand"
)))
strict$assembly_name <- vapply(
    strict$gene_symbol,
    lookup_value,
    character(1),
    field = "assembly_name"
)
strict$biotype <- vapply(
    strict$gene_symbol,
    lookup_value,
    character(1),
    field = "biotype"
)

strict$mapping_status <- ifelse(
    !is.na(strict$ensembl_gene_id) &
        nzchar(strict$ensembl_gene_id) &
        !is.na(strict$start) &
        !is.na(strict$end) &
        strict$assembly_name == "GRCh38",
    "mapped_grch38",
    "not_mapped_to_unique_grch38_gene"
)
strict$ensembl_lookup_date <- "2026-11-20"
strict$source_url <- "https://rest.ensembl.org/lookup/symbol/homo_sapiens"

strict <- strict[
    ,
    c(
        "candidate_order",
        "gene_symbol",
        "ensembl_id",
        "chromosomal_location",
        "hgnc_ensembl_gene_id",
        "hgnc_location",
        "ensembl_gene_id",
        "ensembl_display_name",
        "chr",
        "start",
        "end",
        "strand",
        "assembly_name",
        "biotype",
        "mapping_status",
        "ensembl_lookup_date",
        "source_url"
    ),
    drop = FALSE
]

output_path <- "data/metadata/week23_candidate_gene_grch38.csv"
utils::write.csv(
    strict,
    file = output_path,
    row.names = FALSE,
    quote = TRUE,
    na = "",
    fileEncoding = "UTF-8"
)

cat("Week 23 candidate gene map built\n")
cat("candidates: ", nrow(strict), "\n", sep = "")
cat(
    "mapped_grch38: ",
    sum(strict$mapping_status == "mapped_grch38"),
    "\n",
    sep = ""
)
cat("output: ", output_path, "\n", sep = "")
