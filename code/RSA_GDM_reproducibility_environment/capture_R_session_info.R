#!/usr/bin/env Rscript

out_dir <- file.path("reproducibility", "environment_2026-11-28")
dir.create(out_dir, recursive = TRUE, showWarnings = FALSE)
library_override <- Sys.getenv("RSA_GDM_R_LIB", unset = "")
if (nzchar(library_override)) {
  .libPaths(c(library_override, .libPaths()))
}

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

installed <- installed.packages()
installed_names <- rownames(installed)
missing_analysis_packages <- setdiff(analysis_packages, installed_names)

load_status <- lapply(analysis_packages, function(package_name) {
  if (!package_name %in% installed_names) {
    return(data.frame(
      package = package_name,
      version = NA_character_,
      load_status = "not_installed",
      load_message = "",
      stringsAsFactors = FALSE
    ))
  }
  message <- tryCatch(
    {
      suppressPackageStartupMessages(
        library(package_name, character.only = TRUE, quietly = TRUE, warn.conflicts = FALSE)
      )
      ""
    },
    error = function(error_object) conditionMessage(error_object)
  )
  data.frame(
    package = package_name,
    version = as.character(packageVersion(package_name)),
    load_status = if (nzchar(message)) "failed" else "loaded",
    load_message = message,
    stringsAsFactors = FALSE
  )
})
load_status <- do.call(rbind, load_status)

bioc_version <- if (requireNamespace("BiocManager", quietly = TRUE)) {
  as.character(BiocManager::version())
} else if ("BiocVersion" %in% installed_names) {
  as.character(packageVersion("BiocVersion"))
} else {
  "not_available"
}

session_lines <- capture.output(sessionInfo())
session_lines <- gsub("^", "  ", session_lines)
session_record <- c(
  "# RSA_GDM_project R sessionInfo() record",
  "# Capture date: 2026-11-28",
  paste0("# R executable: ", file.path(R.home("bin"), "Rscript.exe")),
  paste0("# Bioconductor release: ", bioc_version),
  paste0("# Analysis packages loaded or attempted: ", length(analysis_packages)),
  paste0("# Missing analysis packages: ", length(missing_analysis_packages)),
  if (length(missing_analysis_packages) > 0) {
    paste0("# Missing package names: ", paste(missing_analysis_packages, collapse = ", "))
  } else {
    "# Missing package names: none"
  },
  paste0(
    "# Failed analysis package loads: ",
    sum(load_status$load_status == "failed")
  ),
  "",
  session_lines,
  "",
  "Analysis package load status:",
  paste0(
    "  ",
    load_status$package,
    " ",
    ifelse(is.na(load_status$version), "<not installed>", load_status$version),
    " [",
    load_status$load_status,
    "]",
    ifelse(
      nzchar(load_status$load_message),
      paste0(" ", load_status$load_message),
      ""
    )
  )
)
writeLines(
  session_record,
  file.path(out_dir, "sessionInfo_R-4.5.3_2026-11-28.txt"),
  useBytes = TRUE
)

installed_frame <- as.data.frame(
  installed[
    ,
    intersect(
      c("Package", "Version", "Priority", "Repository", "LibPath", "Depends", "Imports"),
      colnames(installed)
    ),
    drop = FALSE
  ],
  stringsAsFactors = FALSE
)
for (column_name in c("Package", "Version", "Priority", "Repository", "LibPath", "Depends", "Imports")) {
  if (!column_name %in% colnames(installed_frame)) {
    installed_frame[[column_name]] <- ""
  }
}
installed_frame$Package <- rownames(installed)
installed_frame$Library <- installed_frame$LibPath
installed_frame$Bioconductor_package <- vapply(
  installed_frame$Package,
  function(package_name) {
    description <- suppressWarnings(packageDescription(package_name))
    if (is.null(description) || is.null(description$biocViews)) {
      return("FALSE")
    }
    ifelse(
      length(description$biocViews) > 0 && any(nzchar(description$biocViews)),
      "TRUE",
      "FALSE"
    )
  },
  character(1)
)
installed_frame$Analysis_role <- ifelse(
  installed_frame$Package %in% analysis_packages,
  "analysis_dependency",
  "other_installed_package"
)
installed_frame <- installed_frame[
  order(installed_frame$Package, method = "radix"),
  c(
    "Package",
    "Version",
    "Bioconductor_package",
    "Analysis_role",
    "Priority",
    "Repository",
    "Library",
    "Depends",
    "Imports"
  )
]
write.csv(
  installed_frame,
  file.path(out_dir, "installed_R_packages_2026-11-28.csv"),
  row.names = FALSE,
  na = "",
  fileEncoding = "UTF-8"
)

analysis_frame <- merge(
  data.frame(Package = analysis_packages, stringsAsFactors = FALSE),
  installed_frame,
  by = "Package",
  all.x = TRUE,
  sort = FALSE
)
analysis_frame <- merge(
  analysis_frame,
  load_status,
  by.x = "Package",
  by.y = "package",
  all.x = TRUE,
  sort = FALSE
)
analysis_frame$Version <- ifelse(
  is.na(analysis_frame$Version),
  analysis_frame$version,
  analysis_frame$Version
)
analysis_frame <- analysis_frame[
  match(analysis_packages, analysis_frame$Package),
  c(
    "Package",
    "Version",
    "Bioconductor_package",
    "load_status",
    "load_message",
    "Library",
    "Repository"
  )
]
write.csv(
  analysis_frame,
  file.path(out_dir, "analysis_R_packages_2026-11-28.csv"),
  row.names = FALSE,
  na = "",
  fileEncoding = "UTF-8"
)

cat("Wrote sessionInfo and package inventories to:", out_dir, "\n")
cat("Installed packages:", nrow(installed_frame), "\n")
cat("Analysis packages:", nrow(analysis_frame), "\n")
cat("Missing analysis packages:", length(missing_analysis_packages), "\n")
cat("Failed analysis package loads:", sum(analysis_frame$load_status == "failed"), "\n")

if (length(missing_analysis_packages) > 0 || any(analysis_frame$load_status != "loaded")) {
  stop("The reconstructed R environment is incomplete; package inventory was written for diagnosis.")
}
