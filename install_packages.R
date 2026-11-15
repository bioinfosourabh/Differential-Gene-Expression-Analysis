#!/usr/bin/env Rscript
# Install the R packages used by Scripts/differential_expression_analysis.R.
# Only missing packages are installed. Usage: Rscript install_packages.R

cran_repo <- unname(getOption("repos")["CRAN"])
if (length(cran_repo) == 0 || is.na(cran_repo) || cran_repo == "@CRAN@") {
  options(repos = c(CRAN = "https://cloud.r-project.org"))
}
packages <- c("DESeq2", "apeglm", "ggplot2", "ggrepel", "pheatmap")
missing <- packages[!vapply(packages, requireNamespace, logical(1), quietly = TRUE)]
if (length(missing) > 0) {
  if (!requireNamespace("BiocManager", quietly = TRUE)) install.packages("BiocManager")
  BiocManager::install(missing, update = FALSE, ask = FALSE,
                       Ncpus = max(1L, parallel::detectCores() - 1L))
}
still_missing <- packages[!vapply(packages, requireNamespace, logical(1), quietly = TRUE)]
if (length(still_missing) > 0) stop("Failed to install: ", paste(still_missing, collapse = ", "))
message("All packages available.")
