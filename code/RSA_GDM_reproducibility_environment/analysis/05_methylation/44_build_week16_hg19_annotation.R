#!/usr/bin/env Rscript

suppressPackageStartupMessages({
    library(TxDb.Hsapiens.UCSC.hg19.knownGene)
    library(org.Hs.eg.db)
    library(GenomicRanges)
})

project_root <- normalizePath(getwd(), winslash = "/", mustWork = TRUE)
required_marker <- file.path(
    project_root,
    "analysis",
    "00_setup",
    "analysis_lock_v1.md"
)
if (!file.exists(required_marker)) {
    stop("Run the Week 16 annotation builder from the RSA_GDM_project root.", call. = FALSE)
}

output_dir <- file.path(project_root, "data", "processed", "week16", "annotation")
dir.create(output_dir, recursive = TRUE, showWarnings = FALSE)

annotation_path <- file.path(output_dir, "hg19_longest_transcript_annotation.tsv")
audit_path <- file.path(
    project_root,
    "results",
    "tables",
    "week16_gene_annotation_audit.csv"
)

txdb <- TxDb.Hsapiens.UCSC.hg19.knownGene
transcripts <- GenomicFeatures::transcripts(
    txdb,
    columns = c("tx_id", "tx_name", "gene_id")
)
transcripts <- transcripts[
    as.character(GenomicRanges::seqnames(transcripts)) %in%
        paste0("chr", 1:22)
]

transcript_table <- data.frame(
    entrez_id = as.character(GenomicRanges::mcols(transcripts)$gene_id),
    transcript_id = as.character(GenomicRanges::mcols(transcripts)$tx_name),
    chr = as.character(GenomicRanges::seqnames(transcripts)),
    transcript_start = as.integer(GenomicRanges::start(transcripts)),
    transcript_end = as.integer(GenomicRanges::end(transcripts)),
    strand = as.character(GenomicRanges::strand(transcripts)),
    transcript_length = as.integer(GenomicRanges::width(transcripts)),
    stringsAsFactors = FALSE
)

transcript_table <- transcript_table[
    order(
        transcript_table$entrez_id,
        -transcript_table$transcript_length,
        transcript_table$transcript_id
    ),
]
longest <- transcript_table[!duplicated(transcript_table$entrez_id), ]

symbols <- AnnotationDbi::mapIds(
    org.Hs.eg.db,
    keys = longest$entrez_id,
    keytype = "ENTREZID",
    column = "SYMBOL",
    multiVals = "first"
)
gene_names <- AnnotationDbi::mapIds(
    org.Hs.eg.db,
    keys = longest$entrez_id,
    keytype = "ENTREZID",
    column = "GENENAME",
    multiVals = "first"
)

annotation <- data.frame(
    gene_symbol = as.character(symbols),
    gene_name = as.character(gene_names),
    entrez_id = longest$entrez_id,
    transcript_id = longest$transcript_id,
    chr = longest$chr,
    gene_start = longest$transcript_start,
    gene_end = longest$transcript_end,
    tss = ifelse(
        longest$strand == "+",
        longest$transcript_start,
        longest$transcript_end
    ),
    strand = longest$strand,
    transcript_length = longest$transcript_length,
    stringsAsFactors = FALSE
)
annotation <- annotation[
    !is.na(annotation$entrez_id) &
        annotation$entrez_id != "" &
    !is.na(annotation$gene_symbol) &
        annotation$gene_symbol != "" &
        !duplicated(annotation$gene_symbol),
]
annotation <- annotation[
    order(annotation$chr, annotation$gene_start, annotation$gene_symbol),
]
rownames(annotation) <- NULL

utils::write.table(
    annotation,
    file = annotation_path,
    sep = "\t",
    quote = FALSE,
    row.names = FALSE,
    col.names = TRUE,
    na = ""
)

checks <- data.frame(
    check = c(
        "annotation_rows",
        "autosomal_annotation_rows",
        "unique_gene_symbols",
        "missing_tss",
        "missing_entrez_ids",
        "sex_or_mitochondrial_rows"
    ),
    value = c(
        nrow(annotation),
        sum(annotation$chr %in% paste0("chr", 1:22)),
        !anyDuplicated(annotation$gene_symbol),
        sum(is.na(annotation$tss)),
        sum(is.na(annotation$entrez_id) | annotation$entrez_id == ""),
        sum(!annotation$chr %in% paste0("chr", 1:22))
    ),
    expected = c(
        ">15000",
        nrow(annotation),
        "TRUE",
        0,
        0,
        0
    ),
    status = c(
        if (nrow(annotation) > 15000L) "pass" else "fail",
        if (all(annotation$chr %in% paste0("chr", 1:22))) "pass" else "fail",
        if (!anyDuplicated(annotation$gene_symbol)) "pass" else "fail",
        if (sum(is.na(annotation$tss)) == 0L) "pass" else "fail",
        if (
            sum(is.na(annotation$entrez_id) | annotation$entrez_id == "") == 0L
        ) {
            "pass"
        } else {
            "fail"
        },
        if (sum(!annotation$chr %in% paste0("chr", 1:22)) == 0L) {
            "pass"
        } else {
            "fail"
        }
    ),
    detail = c(
        "longest hg19 transcript per Entrez gene",
        "only chr1-chr22 are retained",
        "one row per HGNC symbol",
        "TSS is defined from transcript strand",
        "Entrez identifiers are required",
        "sex chromosomes and chrM are excluded"
    ),
    stringsAsFactors = FALSE,
    check.names = FALSE
)

utils::write.csv(
    checks,
    file = audit_path,
    row.names = FALSE,
    quote = TRUE,
    na = ""
)

if (any(checks$status == "fail")) {
    stop("Week 16 hg19 annotation audit failed.", call. = FALSE)
}

cat("Week 16 hg19 annotation built\n")
cat("annotation: ", annotation_path, "\n", sep = "")
cat("genes: ", nrow(annotation), "\n", sep = "")
cat("audit: ", audit_path, "\n", sep = "")
