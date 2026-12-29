#!/usr/bin/env Rscript
# install_packages.R
# Install the R packages used by the 02_machine_learning workflow.
# Run once before the analysis scripts:
#   Rscript install_packages.R

cran_packages <- c(
  "limma",
  "sva",
  "glmnet",
  "e1071",
  "caret",
  "MASS",
  "mboost",
  "plsRglm",
  "randomForestSRC",
  "gbm",
  "xgboost",
  "pROC",
  "kernelshap",
  "shapviz",
  "shades",
  "ggplot2",
  "pheatmap",
  "RColorBrewer"
)

if (!requireNamespace("BiocManager", quietly = TRUE)) {
  install.packages("BiocManager", repos = "https://cloud.r-project.org")
}

missing <- cran_packages[!vapply(cran_packages, requireNamespace, logical(1), quietly = TRUE)]
if (length(missing) > 0L) {
  cran_only <- setdiff(missing, c("limma", "sva"))
  if (length(cran_only) > 0L) {
    install.packages(cran_only, repos = "https://cloud.r-project.org")
  }
  bioc_only <- intersect(missing, c("limma", "sva"))
  if (length(bioc_only) > 0L) {
    BiocManager::install(bioc_only, ask = FALSE, update = FALSE)
  }
}

still_missing <- cran_packages[!vapply(cran_packages, requireNamespace, logical(1), quietly = TRUE)]
if (length(still_missing) > 0L) {
  stop("Packages failed to install: ", paste(still_missing, collapse = ", "))
}

cat("All required R packages are available.\n")
cat("R version:", R.version.string, "\n")