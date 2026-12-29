#!/usr/bin/env Rscript
# 01_train_models.R
# Train and evaluate the 127 machine-learning configurations described in the
# 4-tBP/vitiligo manuscript. Feature selectors before the final "+" are applied
# sequentially inside each cross-validation fold; the last component is the
# final classifier. External-validation cohorts are never used for fitting,
# feature selection, or scaling.

args_all <- commandArgs(trailingOnly = FALSE)
file_arg <- grep("^--file=", args_all, value = TRUE)
script_dir <- if (length(file_arg)) {
  dirname(normalizePath(sub("^--file=", "", file_arg[[1]]), winslash = "/", mustWork = FALSE))
} else {
  normalizePath(getwd(), winslash = "/", mustWork = FALSE)
}

source(file.path(script_dir, "R", "utils.R"))
source(file.path(script_dir, "R", "models.R"))

opts <- parse_cli(list(
  train = file.path(script_dir, "data", "train.csv"),
  test = file.path(script_dir, "data", "test.csv"),
  methods = file.path(script_dir, "model_configurations.tsv"),
  output_dir = file.path(script_dir, "results"),
  id_col = "id",
  class_col = "Type",
  seed = "123",
  cv_folds = "5",
  min_var = "2"
))

train_path <- normalizePath(opts$train, winslash = "/", mustWork = TRUE)
test_path <- normalizePath(opts$test, winslash = "/", mustWork = TRUE)
methods_path <- normalizePath(opts$methods, winslash = "/", mustWork = TRUE)
output_dir <- normalizePath(opts$output_dir, winslash = "/", mustWork = FALSE)
dir.create(output_dir, recursive = TRUE, showWarnings = FALSE)

seed <- as_integer_arg(opts$seed, "seed")
cv_folds <- as_integer_arg(opts$cv_folds, "cv-folds")
min_var <- as_integer_arg(opts$min_var, "min-var")
if (cv_folds < 2L) stop("--cv-folds must be at least 2.")
if (min_var < 1L) stop("--min-var must be at least 1.")

class_var <- opts$class_col
id_col <- opts$id_col

read_ml_table <- function(path) {
  dat <- utils::read.csv(path, check.names = FALSE, stringsAsFactors = FALSE)
  if (!id_col %in% names(dat)) stop("ID column `", id_col, "` not found in: ", path)
  ids <- as.character(dat[[id_col]])
  dat[[id_col]] <- NULL
  if (anyDuplicated(ids)) stop("Duplicate sample IDs in: ", path)
  if (!class_var %in% names(dat)) stop("Class column `", class_var, "` not found in: ", path)
  y <- as.numeric(as.character(dat[[class_var]]))
  if (anyNA(y) || !all(y %in% c(0, 1))) {
    stop("Class column `", class_var, "` must contain only 0/1 values in: ", path)
  }
  x <- as.matrix(dat[, setdiff(names(dat), class_var), drop = FALSE])
  storage.mode(x) <- "numeric"
  if (any(!is.finite(x))) stop("Expression matrix contains NA/NaN/Inf in: ", path)
  rownames(x) <- ids
  list(x = x, y = y, ids = ids)
}

train <- read_ml_table(train_path)
test <- read_ml_table(test_path)

comgene <- intersect(colnames(train$x), colnames(test$x))
if (length(comgene) < min_var) stop("Too few shared genes between training and test tables.")
train_x <- train$x[, comgene, drop = FALSE]
test_x <- test$x[, comgene, drop = FALSE]
cat("Training:", nrow(train_x), "samples x", ncol(train_x), "genes\n")
cat("External validation:", nrow(test_x), "samples x", ncol(test_x), "genes\n")
print(table(train$y))
print(table(test$y))

# Test sample naming follows the original GEO matrix convention:
# <cohort>_<sample platform suffix>_<sample>_<group>.
extract_cohort <- function(ids) {
  cohort <- sub("_[^_]+_[^_]+$", "", ids)
  cohort[cohort == ids | !nzchar(cohort)] <- "External"
  cohort
}
test_cohort <- extract_cohort(test$ids)
cat("External cohorts:\n")
print(table(test_cohort))

methods_dat <- utils::read.delim(
  methods_path,
  header = TRUE,
  sep = "\t",
  check.names = FALSE,
  stringsAsFactors = FALSE,
  fileEncoding = "UTF-8-BOM"
)
if (!"Model" %in% names(methods_dat)) stop("Model list must contain a `Model` column.")
methods <- trimws(as.character(methods_dat$Model))
methods <- unique(methods[nzchar(methods)])
if (length(methods) == 0L) stop("No model configurations found.")

# Load only packages needed for the model grid (for optional subsetting).
needed_packages <- c("caret", "pROC")
if (grepl("Enet|Lasso|Ridge", paste(methods, collapse = " "))) needed_packages <- c(needed_packages, "glmnet")
if (grepl("SVM|NaiveBayes", paste(methods, collapse = " "))) needed_packages <- c(needed_packages, "e1071")
if (grepl("LDA", paste(methods, collapse = " "))) needed_packages <- c(needed_packages, "MASS")
if (grepl("glmBoost", paste(methods, collapse = " "))) needed_packages <- c(needed_packages, "mboost")
if (grepl("plsRglm", paste(methods, collapse = " "))) needed_packages <- c(needed_packages, "plsRglm")
if (grepl("RF", paste(methods, collapse = " "))) needed_packages <- c(needed_packages, "randomForestSRC")
if (grepl("GBM", paste(methods, collapse = " "))) needed_packages <- c(needed_packages, "gbm")
if (grepl("XGBoost", paste(methods, collapse = " "))) needed_packages <- c(needed_packages, "xgboost")
for (pkg in unique(needed_packages)) {
  if (!requireNamespace(pkg, quietly = TRUE)) {
    stop("Package `", pkg, "` is required for the requested model grid. Run install_packages.R first.")
  }
}
# plsRglm resolves helper functions through the attached package path in some
# versions, so attach it explicitly when that family is requested.
if (grepl("plsRglm", paste(methods, collapse = " "))) {
  suppressPackageStartupMessages(library(plsRglm))
}

run_selector_chain <- function(selector_parts, x, y_table) {
  selected <- colnames(x)
  if (length(selector_parts) == 0L) return(selected)
  for (part in selector_parts) {
    selected_fit <- RunML(
      method = part,
      Train_set = x[, selected, drop = FALSE],
      Train_label = y_table,
      mode = "Variable",
      classVar = class_var
    )
    selected <- intersect(selected, selected_fit)
    if (length(selected) <= min_var) return(selected)
  }
  selected
}

set.seed(seed)
fold_indices <- caret::createFolds(factor(train$y), k = cv_folds, list = TRUE, returnTrain = FALSE)

# Fixed training-only scaling for the final models and external validation.
std_full <- fit_standardizer(train_x)
train_scaled <- apply_standardizer(train_x, std_full)
test_scaled <- apply_standardizer(test_x, std_full)
train_y_table <- data.frame(Type = train$y)
colnames(train_y_table) <- class_var

models <- list()
metrics_rows <- list()
failure_rows <- list()
gene_rows <- list()

for (method in methods) {
  cat(sprintf("\n[%d/%d] %s\n", match(method, methods), length(methods), method))
  result <- tryCatch({
    parts <- parse_method_chain(method)
    if (length(parts) == 0L) stop("Empty method name.")
    selector_parts <- if (length(parts) >= 2L) parts[-length(parts)] else character(0)
    final_part <- parts[length(parts)]

    # Stratified-fold cross-validation with feature selection and scaling
    # performed inside each training fold.
    oof_score <- rep(NA_real_, nrow(train_x))
    names(oof_score) <- rownames(train_x)
    fold_auc <- rep(NA_real_, length(fold_indices))
    for (k in seq_along(fold_indices)) {
      valid_idx <- fold_indices[[k]]
      train_idx <- setdiff(seq_len(nrow(train_x)), valid_idx)
      std_k <- fit_standardizer(train_x[train_idx, , drop = FALSE])
      x_train_k <- apply_standardizer(train_x[train_idx, , drop = FALSE], std_k)
      x_valid_k <- apply_standardizer(train_x[valid_idx, , drop = FALSE], std_k)
      y_train_k <- data.frame(Type = train$y[train_idx])
      colnames(y_train_k) <- class_var

      selected_k <- run_selector_chain(selector_parts, x_train_k, y_train_k)
      if (length(selected_k) <= min_var) {
        stop("Variable selection retained only ", length(selected_k), " genes in CV fold ", k, ".")
      }
      fit_k <- RunML(
        method = final_part,
        Train_set = x_train_k[, selected_k, drop = FALSE],
        Train_label = y_train_k,
        mode = "Model",
        classVar = class_var
      )
      if (is.null(get_subfeature(fit_k))) fit_k <- set_subfeature(fit_k, selected_k)
      score_k <- CalPredictScore(fit_k, x_valid_k)
      oof_score[valid_idx] <- score_k
      fold_auc[k] <- safe_auc(train$y[valid_idx], score_k)
    }

    cv_mean <- if (all(is.na(fold_auc))) NA_real_ else mean(fold_auc, na.rm = TRUE)
    cv_sd <- if (sum(!is.na(fold_auc)) > 1L) stats::sd(fold_auc, na.rm = TRUE) else NA_real_
    cv_pooled <- safe_auc(train$y, oof_score)

    # Final model fitted on all discovery samples using training-only scaling.
    selected_full <- run_selector_chain(selector_parts, train_scaled, train_y_table)
    if (length(selected_full) <= min_var) {
      stop("Variable selection retained only ", length(selected_full), " genes on the full training set.")
    }
    fit_full <- RunML(
      method = final_part,
      Train_set = train_scaled[, selected_full, drop = FALSE],
      Train_label = train_y_table,
      mode = "Model",
      classVar = class_var
    )
    if (is.null(get_subfeature(fit_full))) fit_full <- set_subfeature(fit_full, selected_full)
    final_features <- ExtractVar(fit_full)
    if (length(final_features) <= min_var) {
      stop("Final model retained only ", length(final_features), " genes.")
    }

    train_score <- CalPredictScore(fit_full, train_scaled)
    train_auc <- safe_auc(train$y, train_score)

    metric <- data.frame(
      Method = method,
      N_features = length(unique(final_features)),
      CV_AUC_mean = cv_mean,
      CV_AUC_sd = cv_sd,
      CV_AUC_pooled = cv_pooled,
      Train_AUC = train_auc,
      check.names = FALSE,
      stringsAsFactors = FALSE
    )
    for (cohort in sort(unique(test_cohort))) {
      keep <- test_cohort == cohort
      score <- CalPredictScore(fit_full, test_scaled[keep, , drop = FALSE])
      metric[[cohort]] <- safe_auc(test$y[keep], score)
    }

    list(
      model = fit_full,
      metric = metric,
      genes = data.frame(
        features = unique(final_features),
        algorithm = method,
        check.names = FALSE,
        stringsAsFactors = FALSE
      )
    )
  }, error = function(e) {
    message("  FAILED: ", conditionMessage(e))
    failure_rows[[method]] <<- data.frame(
      Method = method,
      Error = conditionMessage(e),
      stringsAsFactors = FALSE
    )
    NULL
  })

  if (!is.null(result)) {
    models[[method]] <- result$model
    metrics_rows[[method]] <- result$metric
    gene_rows[[method]] <- result$genes
  }
}

if (length(models) == 0L) stop("No model completed successfully.")

metrics <- do.call(rbind, metrics_rows)
rownames(metrics) <- NULL
write_tsv(metrics, file.path(output_dir, "model_metrics.tsv"))

failures <- if (length(failure_rows)) do.call(rbind, failure_rows) else {
  data.frame(Method = character(), Error = character(), stringsAsFactors = FALSE)
}
write_tsv(failures, file.path(output_dir, "model_failures.tsv"))

genes_out <- do.call(rbind, gene_rows)
rownames(genes_out) <- NULL
write_tsv(genes_out, file.path(output_dir, "model.genes.tsv"))

# AUC matrix in the layout used by the original manuscript figure: one row per
# configuration, one column per evaluation cohort. CV5 is the discovery-cohort
# 5-fold cross-validated mean AUC; external columns are independent cohorts.
auc_matrix <- data.frame(
  Method = metrics$Method,
  CV5 = metrics$CV_AUC_mean,
  check.names = FALSE,
  stringsAsFactors = FALSE
)
for (cohort in sort(unique(test_cohort))) {
  auc_matrix[[cohort]] <- metrics[[cohort]]
}
write_tsv(auc_matrix, file.path(output_dir, "model.AUCmatrix.tsv"))

# Save fitted models and the exact preprocessing used for prediction.
saveRDS(models, file.path(output_dir, "model.MLmodel.rds"))
preprocessing <- list(
  center = std_full$center,
  scale = std_full$scale,
  train_scaled = train_scaled,
  test_scaled = test_scaled,
  train_y = train$y,
  test_y = test$y,
  train_ids = rownames(train_x),
  test_ids = rownames(test_x),
  test_cohort = test_cohort,
  class_var = class_var,
  seed = seed,
  cv_folds = cv_folds
)
saveRDS(preprocessing, file.path(output_dir, "preprocessing.rds"))

# Risk and class matrices for all samples (training followed by external).
all_scaled <- rbind(train_scaled, test_scaled)
all_ids <- c(rownames(train_scaled), rownames(test_scaled))
risk <- data.frame(id = all_ids, check.names = FALSE, stringsAsFactors = FALSE)
class_mat <- data.frame(id = all_ids, check.names = FALSE, stringsAsFactors = FALSE)
for (method in names(models)) {
  score <- CalPredictScore(models[[method]], all_scaled)
  risk[[method]] <- as.numeric(score[all_ids])
  class_mat[[method]] <- ifelse(score[all_ids] >= 0.5, "1", "0")
}
write_tsv(risk, file.path(output_dir, "model.riskMatrix.tsv"))
write_tsv(class_mat, file.path(output_dir, "model.classMatrix.tsv"))

selection_metric <- metrics$CV_AUC_mean
if (all(!is.finite(selection_metric))) selection_metric <- metrics$CV_AUC_pooled
if (all(!is.finite(selection_metric))) {
  warning("All discovery CV AUC values are missing; best model cannot be selected.")
} else {
  best_idx <- which.max(selection_metric)
  best_method <- metrics$Method[best_idx]
  writeLines(best_method, file.path(output_dir, "best_model.txt"))
  cat("\nBest model by discovery CV AUC:", best_method,
      sprintf("(CV5 AUC = %.3f)\n", selection_metric[best_idx]))
}

cat("\nCompleted", length(models), "of", length(methods), "model configurations.\n")
cat("Results written to:", output_dir, "\n")