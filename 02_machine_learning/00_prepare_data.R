#!/usr/bin/env Rscript
# 00_prepare_data.R
# Combine gene-level expression matrices, remove batch effects with ComBat,
# retain the predefined core-gene panel, and split samples into training and
# external-validation tables for the machine-learning scripts.
#
# Example:
#   Rscript 00_prepare_data.R \
#     --input-dir data/expression \
#     --genes data/core_genes.txt \
#     --output-dir data

args <- commandArgs(trailingOnly = FALSE)
file_arg <- grep("^--file=", args, value = TRUE)
script_dir <- if (length(file_arg)) {
  dirname(normalizePath(sub("^--file=", "", file_arg[[1]]), winslash = "/", mustWork = FALSE))
} else {
  normalizePath(getwd(), winslash = "/", mustWork = FALSE)
}

parse_cli <- function(defaults = list()) {
  tokens <- commandArgs(trailingOnly = TRUE)
  out <- defaults
  i <- 1L
  while (i <= length(tokens)) {
    token <- tokens[[i]]
    if (grepl("^--[^=]+=", token)) {
      key <- gsub("-", "_", sub("^--([^=]+)=.*$", "\\1", token))
      out[[key]] <- sub("^--[^=]+=", "", token)
      i <- i + 1L
    } else if (grepl("^--", token)) {
      key <- gsub("-", "_", gsub("^--", "", token))
      if (i == length(tokens) || grepl("^--", tokens[[i + 1L]])) {
        out[[key]] <- TRUE
        i <- i + 1L
      } else {
        out[[key]] <- tokens[[i + 1L]]
        i <- i + 2L
      }
    } else {
      stop("Unexpected positional argument: ", token, call. = FALSE)
    }
  }
  out
}

as_flag <- function(x) {
  if (is.logical(x)) return(x)
  tolower(as.character(x)) %in% c("true", "1", "yes", "y")
}

opts <- parse_cli(list(
  input_dir = file.path(script_dir, "data", "expression"),
  genes = file.path(script_dir, "data", "core_genes.txt"),
  output_dir = file.path(script_dir, "data"),
  train_regex = "^batch_corrected_data_",
  no_combat = FALSE
))
opts$no_combat <- as_flag(opts$no_combat)

input_dir <- normalizePath(opts$input_dir, winslash = "/", mustWork = TRUE)
genes_path <- normalizePath(opts$genes, winslash = "/", mustWork = TRUE)
output_dir <- normalizePath(opts$output_dir, winslash = "/", mustWork = FALSE)
dir.create(output_dir, recursive = TRUE, showWarnings = FALSE)

if (!requireNamespace("limma", quietly = TRUE)) stop("Package `limma` is required.")
if (!opts$no_combat && !requireNamespace("sva", quietly = TRUE)) {
  stop("Package `sva` is required unless --no-combat is used.")
}

all_files <- list.files(
  input_dir,
  pattern = "\\.csv$",
  full.names = TRUE,
  ignore.case = TRUE
)
# Never treat previously generated output tables as expression inputs.
all_files <- all_files[!grepl("^(train|test)\\.csv$", basename(all_files), ignore.case = TRUE)]
if (length(all_files) == 0L) stop("No expression CSV files found in: ", input_dir)
if (length(all_files) < 2L && !opts$no_combat) {
  warning("Only one expression file found; ComBat will be skipped.")
}

cat("Step 1/5: reading expression matrices\n")
expression_mats <- list()
for (file_path in all_files) {
  dat <- utils::read.csv(
    file_path,
    header = TRUE,
    check.names = FALSE,
    stringsAsFactors = FALSE
  )
  if (ncol(dat) < 2L) stop("Expression file has fewer than two columns: ", file_path)
  gene_ids <- as.character(dat[[1L]])
  mat <- as.matrix(dat[, -1L, drop = FALSE])
  storage.mode(mat) <- "numeric"
  rownames(mat) <- gene_ids
  # Average duplicate gene rows before intersecting across studies.
  mat <- limma::avereps(mat)
  tag <- sub("\\.csv$", "", basename(file_path), ignore.case = TRUE)
  tag <- gsub("[^A-Za-z0-9_]", "_", tag)
  colnames(mat) <- paste0(tag, "_", colnames(mat))
  expression_mats[[tag]] <- mat
}

if (any(vapply(expression_mats, function(x) any(!is.finite(x)), logical(1)))) {
  stop("Expression matrices contain NA, NaN, or infinite values. Fix these before ComBat.")
}

cat("Step 2/5: intersecting genes across studies\n")
gene_sets <- lapply(expression_mats, rownames)
common_genes <- Reduce(intersect, gene_sets)
if (length(common_genes) < 2L) stop("Fewer than two genes are shared across all expression files.")

combined <- do.call(cbind, lapply(expression_mats, function(x) x[common_genes, , drop = FALSE]))
batch <- rep(seq_along(expression_mats), times = vapply(expression_mats, ncol, integer(1)))
if (length(batch) != ncol(combined)) stop("Internal error: batch vector does not match sample columns.")
if (anyDuplicated(colnames(combined))) {
  stop("Duplicate sample names detected after adding file prefixes.")
}
cat("  combined matrix:", nrow(combined), "genes x", ncol(combined), "samples\n")

cat("Step 3/5: batch correction\n")
if (!opts$no_combat && length(unique(batch)) > 1L) {
  corrected <- sva::ComBat(dat = combined, batch = batch, par.prior = TRUE)
} else {
  corrected <- combined
  if (length(unique(batch)) == 1L) message("Only one batch detected; ComBat skipped.")
}

cat("Step 4/5: selecting core genes and splitting samples\n")
target_genes <- utils::read.table(
  genes_path,
  header = FALSE,
  sep = "\t",
  check.names = FALSE,
  stringsAsFactors = FALSE,
  fill = TRUE
)[, 1L]
target_genes <- unique(trimws(as.character(target_genes)))
target_genes <- target_genes[nzchar(target_genes)]
if (length(target_genes) > 0L && tolower(target_genes[1L]) %in% c("gene", "genes", "symbol")) {
  target_genes <- target_genes[-1L]
}
select_genes <- intersect(target_genes, rownames(corrected))
if (length(select_genes) < 2L) {
  stop("Fewer than two genes from the gene list are present in the expression matrix.")
}
missing_genes <- setdiff(target_genes, rownames(corrected))
if (length(missing_genes) > 0L) {
  warning("Genes in the list but absent from expression data: ", paste(missing_genes, collapse = ", "))
}

selected <- t(corrected[select_genes, , drop = FALSE])
sample_ids <- rownames(selected)
is_train <- grepl(opts$train_regex, sample_ids, perl = TRUE)
if (!any(is_train)) stop("No training samples matched --train-regex: ", opts$train_regex)
if (all(is_train)) stop("No external-validation samples remain after applying --train-regex.")
train_mat <- selected[is_train, , drop = FALSE]
test_mat <- selected[!is_train, , drop = FALSE]

parse_group <- function(ids) {
  group <- tolower(sub("^.*_", "", ids))
  group <- gsub("[[:space:][:cntrl:]]+", "", group)
  type <- rep(NA_integer_, length(group))
  type[group %in% c("con", "ctrl", "control")] <- 0L
  type[group %in% c("case", "disease", "patient", "vitiligo", "lesional", "tra")] <- 1L
  if (anyNA(type)) {
    bad <- unique(group[is.na(type)])
    stop("Unrecognized sample suffixes: ", paste(bad, collapse = ", "),
         ". Expected control/con/ctrl or case/vitiligo/disease/patient/lesional/tra.")
  }
  type
}

train_type <- parse_group(rownames(train_mat))
test_type <- parse_group(rownames(test_mat))

to_output_table <- function(mat, type) {
  out <- data.frame(id = rownames(mat), mat, Type = type, check.names = FALSE, stringsAsFactors = FALSE)
  out
}
train_out <- to_output_table(train_mat, train_type)
test_out <- to_output_table(test_mat, test_type)

cat("Step 5/5: writing train.csv and test.csv\n")
utils::write.csv(train_out, file.path(output_dir, "train.csv"), row.names = FALSE, quote = FALSE)
utils::write.csv(test_out, file.path(output_dir, "test.csv"), row.names = FALSE, quote = FALSE)

cat("Done.\n")
cat("  train:", nrow(train_out), "samples; Type table:\n")
print(table(train_out$Type))
cat("  test:", nrow(test_out), "samples; Type table:\n")
print(table(test_out$Type))
cat("  core genes:", paste(select_genes, collapse = ", "), "\n")
cat("  output:", normalizePath(output_dir, winslash = "/", mustWork = FALSE), "\n")