#!/usr/bin/env Rscript
# Extract EPIC hg19 coordinates and UCSC gene annotation without minfi.

suppressPackageStartupMessages({
  library(data.table)
  library(S4Vectors)
})

project_root <- "."
if (!file.exists(file.path(project_root, "access_log.csv"))) {
  stop("Run this script from the RSA_GDM_project root.")
}

package_root <- file.path(
  project_root,
  "data/raw/reference/bioconductor/epic_anno_unpacked",
  "IlluminaHumanMethylationEPICanno.ilm10b4.hg19"
)
locations_path <- file.path(package_root, "data/Locations.rda")
other_path <- file.path(package_root, "data/Other.rda")
output_path <- file.path(
  project_root,
  "data/processed/week17/annotation/gse200659_epic_hg19_annotation.tsv.gz"
)
audit_path <- file.path(
  project_root,
  "results/tables/week17_gse200659_probe_annotation_audit.csv"
)

dir.create(dirname(output_path), recursive = TRUE, showWarnings = FALSE)
dir.create(dirname(audit_path), recursive = TRUE, showWarnings = FALSE)

load_locations <- function(path) {
  container <- new.env(parent = baseenv())
  load(path, envir = container)
  object <- get("Locations", envir = container)
  if (is.environment(object)) {
    object <- get("Locations", envir = object)
  }
  object
}

load_other <- function(path) {
  container <- new.env(parent = baseenv())
  load(path, envir = container)
  object <- get("Other", envir = container)
  if (is.environment(object)) {
    object <- get("Other", envir = object)
  }
  object
}

locations <- as.data.frame(load_locations(locations_path))
other <- as.data.frame(load_other(other_path))

if (!identical(rownames(locations), rownames(other))) {
  stop("Locations and Other annotation tables have different probe order.")
}
if (anyDuplicated(rownames(locations)) > 0) {
  stop("Duplicate probe identifiers in EPIC annotation.")
}

annotation <- data.table(
  cpg_id = rownames(locations),
  chr = as.character(locations$chr),
  pos = as.integer(locations$pos),
  strand = as.character(locations$strand),
  ucsc_refgene_name = as.character(other$UCSC_RefGene_Name),
  ucsc_refgene_group = as.character(other$UCSC_RefGene_Group),
  ucsc_refgene_accession = as.character(other$UCSC_RefGene_Accession)
)

fwrite(
  annotation,
  file = output_path,
  sep = "\t",
  quote = FALSE,
  na = "NA",
  compress = "gzip"
)

autosomal <- annotation[grepl("^chr([1-9]|1[0-9]|2[0-2])$", chr)]
gene_nonempty <- !is.na(annotation$ucsc_refgene_name) &
  nzchar(annotation$ucsc_refgene_name)

audit <- data.table(
  check = c(
    "annotation_rows",
    "unique_probe_ids",
    "autosomal_rows",
    "annotated_gene_rows",
    "autosomal_annotated_gene_rows"
  ),
  value = c(
    nrow(annotation),
    uniqueN(annotation$cpg_id),
    nrow(autosomal),
    sum(gene_nonempty),
    nrow(autosomal[!is.na(ucsc_refgene_name) & nzchar(ucsc_refgene_name)])
  ),
  expected = c(865859L, nrow(annotation), NA_integer_, NA_integer_, NA_integer_),
  status = c(
    ifelse(nrow(annotation) == 865859L, "pass", "fail"),
    ifelse(uniqueN(annotation$cpg_id) == nrow(annotation), "pass", "fail"),
    ifelse(nrow(autosomal) > 0L, "pass", "fail"),
    ifelse(sum(gene_nonempty) > 0L, "pass", "fail"),
    ifelse(
      nrow(autosomal[!is.na(ucsc_refgene_name) & nzchar(ucsc_refgene_name)]) > 0L,
      "pass",
      "fail"
    )
  ),
  detail = c(
    "EPIC ilmn10b4 hg19 Locations rows",
    "probe identifiers are non-duplicated",
    "chr1-chr22 records retained for model applicability",
    "UCSC_RefGene_Name is non-empty",
    "gene mapping background available on autosomes"
  )
)

fwrite(audit, audit_path, quote = TRUE)
if (any(audit$status != "pass")) {
  stop("EPIC annotation audit failed.")
}

cat(sprintf(
  "Built EPIC annotation: %d probes, %d autosomal, %d with UCSC genes\n",
  nrow(annotation),
  nrow(autosomal),
  sum(gene_nonempty)
))
