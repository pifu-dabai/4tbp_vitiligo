#!/usr/bin/env Rscript
# 02_run_shap.R
# Compute SHAP values for the best discovery-cohort model produced by
# 01_train_models.R. SHAP values describe model-specific contributions to the
# predicted probability of the vitiligo (Type = 1) class; they are not causal
# effects.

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
  results_dir = file.path(script_dir, "results"),
  output_dir = file.path(script_dir, "results", "shap"),
  seed = "12345"
))
results_dir <- normalizePath(opts$results_dir, winslash = "/", mustWork = TRUE)
output_dir <- normalizePath(opts$output_dir, winslash = "/", mustWork = FALSE)
dir.create(output_dir, recursive = TRUE, showWarnings = FALSE)
seed <- as_integer_arg(opts$seed, "seed")

needed <- c("kernelshap", "shapviz", "ggplot2", "pheatmap", "RColorBrewer")
for (pkg in needed) {
  if (!requireNamespace(pkg, quietly = TRUE)) {
    stop("Package `", pkg, "` is required. Run install_packages.R first.")
  }
}

# Load model namespaces so S3 prediction methods are available after reading
# the saved RDS models (for example predict.lognet for glmnet models).
model_namespaces <- c(
  "glmnet", "e1071", "caret", "mboost", "plsRglm",
  "randomForestSRC", "gbm", "xgboost", "MASS"
)
for (pkg in model_namespaces) {
  if (requireNamespace(pkg, quietly = TRUE)) {
    try(loadNamespace(pkg), silent = TRUE)
  }
}

model_path <- file.path(results_dir, "model.MLmodel.rds")
prep_path <- file.path(results_dir, "preprocessing.rds")
best_path <- file.path(results_dir, "best_model.txt")
for (path in c(model_path, prep_path, best_path)) {
  if (!file.exists(path)) stop("Missing required result file: ", path)
}

models <- readRDS(model_path)
prep <- readRDS(prep_path)
best_method <- trimws(readLines(best_path, n = 1L, warn = FALSE))
if (!best_method %in% names(models)) {
  stop("Best model `", best_method, "` was not found in model.MLmodel.rds.")
}

fit <- models[[best_method]]
features <- get_subfeature(fit)
if (is.null(features) || length(features) == 0L) stop("Best model has no stored feature list.")
features <- intersect(features, colnames(prep$train_scaled))
if (length(features) == 0L) stop("No overlap between model features and training matrix.")

x <- as.data.frame(prep$train_scaled[, features, drop = FALSE])
y <- as.numeric(prep$train_y)
group <- factor(ifelse(y == 1, "Case", "Control"), levels = c("Case", "Control"))
cat("Best model:", best_method, "\n")
cat("SHAP samples:", nrow(x), "; features:", paste(features, collapse = ", "), "\n")

predict_positive <- function(object, newdata) {
  CalPredictScore(object, as.data.frame(newdata))
}

set.seed(seed)
shap_fit <- kernelshap::kernelshap(
  object = fit,
  X = x,
  pred_fun = predict_positive,
  exact = length(features) <= 8L,
  seed = seed,
  verbose = FALSE
)
shap_obj <- shapviz::shapviz(shap_fit, X = x)
shap_matrix <- shap_obj$S

shap_importance <- sort(colMeans(abs(shap_matrix)), decreasing = TRUE)
importance_df <- data.frame(
  Gene = names(shap_importance),
  MeanAbsSHAP = as.numeric(shap_importance),
  MeanSHAP = as.numeric(colMeans(shap_matrix)[names(shap_importance)]),
  stringsAsFactors = FALSE
)
write.csv(importance_df, file.path(output_dir, "shap_importance.csv"), row.names = FALSE)
write.csv(
  data.frame(id = rownames(x), Group = as.character(group), shap_matrix, check.names = FALSE),
  file.path(output_dir, "shap_values.csv"),
  row.names = FALSE
)

custom_theme <- ggplot2::theme_bw() +
  ggplot2::theme(
    plot.title = ggplot2::element_text(hjust = 0.5),
    axis.title = ggplot2::element_text(size = 12),
    axis.text = ggplot2::element_text(size = 10),
    legend.position = "right"
  )

color_palette <- c("#A6CEE3", "#FDBF6F", "#B2DF8A", "#FB9A99", "#CAB2D6", "#FDBF6F",
                   "#FFFF99", "#B15928", "#1F78B4", "#33A02C", "#E31A1C", "#FF7F00")
options(shapviz.colors = color_palette)

# 1. Global importance bar plot.
pdf(file.path(output_dir, "shap_importance_barplot.pdf"), width = 7, height = 5)
print(shapviz::sv_importance(shap_obj, kind = "bar", show_numbers = TRUE) + custom_theme)
dev.off()

# 2. Beeswarm plot.
pdf(file.path(output_dir, "shap_importance_beeswarm.pdf"), width = 7, height = 5)
print(shapviz::sv_importance(shap_obj, kind = "bee", show_numbers = TRUE) + custom_theme)
dev.off()

# 3. Combined dependence plot for all features.
pdf(file.path(output_dir, "shap_dependence_all.pdf"), width = 10, height = 7)
print(shapviz::sv_dependence(shap_obj, v = names(shap_importance)) + custom_theme)
dev.off()

# 4. Per-feature dependence, density, and SHAP-versus-expression plots.
for (gene in names(shap_importance)) {
  safe_gene <- tolower(gsub("[^A-Za-z0-9_]", "_", gene))

  pdf(file.path(output_dir, paste0("shap_dependence_", safe_gene, ".pdf")), width = 6, height = 5)
  print(shapviz::sv_dependence(shap_obj, v = gene) + custom_theme + ggplot2::ggtitle(gene))
  dev.off()

  density_df <- data.frame(SHAP = shap_matrix[, gene], Group = group)
  pdf(file.path(output_dir, paste0("shap_density_", safe_gene, ".pdf")), width = 6, height = 5)
  print(
    ggplot2::ggplot(density_df, ggplot2::aes(x = SHAP, fill = Group)) +
      ggplot2::geom_density(alpha = 0.5) +
      custom_theme +
      ggplot2::ggtitle(paste("SHAP density for", gene))
  )
  dev.off()

  scatter_df <- data.frame(SHAP = shap_matrix[, gene], Expr = x[[gene]], Group = group)
  pdf(file.path(output_dir, paste0("shap_scatter_", safe_gene, ".pdf")), width = 6, height = 5)
  print(
    ggplot2::ggplot(scatter_df, ggplot2::aes(x = Expr, y = SHAP, color = Group)) +
      ggplot2::geom_point(alpha = 0.75) +
      custom_theme +
      ggplot2::ggtitle(paste("SHAP vs expression for", gene))
  )
  dev.off()
}

# 5. Pairwise interaction-like scatter for the top two features.
if (length(shap_importance) >= 2L) {
  gene1 <- names(shap_importance)[1L]
  gene2 <- names(shap_importance)[2L]
  safe_gene1 <- tolower(gsub("[^A-Za-z0-9_]", "_", gene1))
  safe_gene2 <- tolower(gsub("[^A-Za-z0-9_]", "_", gene2))
  inter_df <- data.frame(
    SHAP = shap_matrix[, gene1],
    Expr1 = x[[gene1]],
    Expr2 = x[[gene2]],
    Group = group
  )
  pdf(file.path(output_dir, paste0("shap_interaction_scatter_", safe_gene1, "_vs_", safe_gene2, ".pdf")),
      width = 6, height = 5)
  print(
    ggplot2::ggplot(inter_df, ggplot2::aes(x = Expr1, y = Expr2, color = SHAP)) +
      ggplot2::geom_point(size = 2, alpha = 0.8) +
      ggplot2::scale_color_gradient2(low = "blue", mid = "white", high = "red", midpoint = 0) +
      ggplot2::labs(title = paste("SHAP interaction-like plot:", gene1, "vs", gene2),
                    x = gene1, y = gene2, color = "SHAP") +
      custom_theme
  )
  dev.off()
}

# 6. Clustered heatmap and cumulative contribution curve.
pdf(file.path(output_dir, "shap_value_heatmap.pdf"), width = 7, height = 6)
pheatmap::pheatmap(
  shap_matrix,
  cluster_rows = TRUE,
  cluster_cols = TRUE,
  show_rownames = FALSE,
  show_colnames = TRUE,
  color = grDevices::colorRampPalette(rev(RColorBrewer::brewer.pal(9, "RdBu")))(100)
)
dev.off()

cum_contrib <- cumsum(abs(shap_importance)) / sum(abs(shap_importance))
pdf(file.path(output_dir, "shap_cumulative_contribution_curve.pdf"), width = 6, height = 5)
plot(
  seq_along(cum_contrib), cum_contrib,
  type = "s", lwd = 2,
  xlab = "Number of top features",
  ylab = "Cumulative SHAP contribution",
  main = "Cumulative SHAP Contribution Curve"
)
abline(h = 0.8, col = "red", lty = 2)
dev.off()

# 7. Group-wise mean absolute SHAP importance.
group_levels <- levels(group)
group_importance <- sapply(group_levels, function(grp) {
  colMeans(abs(shap_matrix[group == grp, , drop = FALSE]))
})
group_df <- data.frame(Gene = rownames(group_importance), group_importance, check.names = FALSE)
write.csv(group_df, file.path(output_dir, "shap_groupwise_importance.csv"), row.names = FALSE)
group_long <- data.frame(
  Gene = rep(rownames(group_importance), times = ncol(group_importance)),
  Group = rep(colnames(group_importance), each = nrow(group_importance)),
  SHAP_Importance = as.vector(group_importance)
)
pdf(file.path(output_dir, "shap_group_importance_barplot.pdf"), width = 9, height = 6)
print(
  ggplot2::ggplot(group_long, ggplot2::aes(x = stats::reorder(Gene, SHAP_Importance),
                                            y = SHAP_Importance, fill = Group)) +
    ggplot2::geom_bar(stat = "identity", position = "dodge") +
    ggplot2::coord_flip() +
    ggplot2::labs(title = "Group-wise SHAP feature importance", x = "Gene", y = "Mean |SHAP|") +
    custom_theme
)
dev.off()

# 8. Sample-level explanation for the most influential training sample.
sample_influence <- rowSums(abs(shap_matrix))
top_sample <- which.max(sample_influence)
influence_df <- data.frame(
  Sample = rownames(x)[order(sample_influence, decreasing = TRUE)[seq_len(min(10L, length(sample_influence)))]],
  InfluenceScore = sort(sample_influence, decreasing = TRUE)[seq_len(min(10L, length(sample_influence)))],
  stringsAsFactors = FALSE
)
write.csv(influence_df, file.path(output_dir, "influential_samples.csv"), row.names = FALSE)

waterfall_ok <- tryCatch({
  pdf(file.path(output_dir, "shap_waterfall_sample1.pdf"), width = 7, height = 5)
  print(shapviz::sv_waterfall(shap_obj, row_id = top_sample) + custom_theme)
  dev.off()
  TRUE
}, error = function(e) {
  message("Waterfall plot skipped: ", conditionMessage(e))
  try(grDevices::dev.off(), silent = TRUE)
  FALSE
})

force_ok <- tryCatch({
  pdf(file.path(output_dir, "shap_force_sample1.pdf"), width = 9, height = 4)
  print(shapviz::sv_force(shap_obj, row_id = top_sample) + custom_theme)
  dev.off()
  TRUE
}, error = function(e) {
  message("Force plot skipped: ", conditionMessage(e))
  try(grDevices::dev.off(), silent = TRUE)
  FALSE
})

cat("SHAP analysis completed.\n")
cat("Output directory:", output_dir, "\n")
cat("Waterfall:", waterfall_ok, "; force plot:", force_ok, "\n")