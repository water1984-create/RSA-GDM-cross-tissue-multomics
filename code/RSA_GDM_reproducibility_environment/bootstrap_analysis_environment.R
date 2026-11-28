#!/usr/bin/env Rscript

library_path <- "C:/Rlib/RSA_GDM_4.5"
dir.create(library_path, recursive = TRUE, showWarnings = FALSE)
.libPaths(c(library_path, .libPaths()))
options(repos = BiocManager::repositories())

analysis_packages <- c(
  "limma",
  "fgsea",
  "WGCNA",
  "ggplot2",
  "ggrepel",
  "matrixStats",
  "digest",
  "jsonlite",
  "edgeR",
  "data.table",
  "S4Vectors",
  "preprocessCore",
  "AnnotationDbi",
  "hta20transcriptcluster.db",
  "coloc",
  "Rsamtools",
  "TxDb.Hsapiens.UCSC.hg19.knownGene",
  "org.Hs.eg.db",
  "GenomicRanges",
  "IRanges",
  "httr",
  "png",
  "patchwork",
  "scales"
)

BiocManager::install(
  analysis_packages,
  lib = library_path,
  ask = FALSE,
  update = FALSE,
  type = "binary",
  Ncpus = 4
)

installed <- installed.packages(lib.loc = library_path)
missing <- setdiff(analysis_packages, rownames(installed))

# Preserve the versions recorded in the signed project runtime manifest.
ggplot_archive <- paste0(
  "https://cran.r-project.org/src/contrib/Archive/ggplot2/",
  "ggplot2_4.0.3.tar.gz"
)
install.packages(
  ggplot_archive,
  repos = NULL,
  type = "source",
  lib = library_path,
  dependencies = FALSE
)
install.packages(
  "digest",
  repos = "https://cloud.r-project.org",
  type = "binary",
  lib = library_path,
  dependencies = FALSE
)

installed <- installed.packages(lib.loc = library_path)
missing <- setdiff(analysis_packages, rownames(installed))
if (length(missing) > 0) {
  stop("Packages not installed: ", paste(missing, collapse = ", "))
}
if (as.character(packageVersion("ggplot2", lib.loc = library_path)) != "4.0.3") {
  stop("ggplot2 was not pinned to 4.0.3.")
}
if (as.character(packageVersion("digest", lib.loc = library_path)) != "0.6.39") {
  stop("digest was not pinned to 0.6.39.")
}

cat("RSA_GDM analysis library:", library_path, "\n")
cat("Bioconductor release:", as.character(BiocManager::version()), "\n")
print(
  data.frame(
    Package = analysis_packages,
    Version = vapply(analysis_packages, function(package_name) {
      as.character(packageVersion(package_name, lib.loc = library_path))
    }, character(1)),
    row.names = NULL
  )
)
