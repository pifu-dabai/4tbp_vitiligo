# Shared utilities for the 4-tBP vitiligo machine-learning workflow.

`%||%` <- function(x, y) {
  if (is.null(x) || length(x) == 0) y else x
}

set_subfeature <- function(fit, features) {
  attr(fit, "subFeature") <- features
  fit
}

get_subfeature <- function(fit) {
  attr(fit, "subFeature")
}

script_directory <- function() {
  args <- commandArgs(trailingOnly = FALSE)
  file_arg <- grep("^--file=", args, value = TRUE)
  if (length(file_arg) == 0) {
    return(normalizePath(getwd(), winslash = "/", mustWork = FALSE))
  }
  dirname(normalizePath(sub("^--file=", "", file_arg[[1]]), winslash = "/", mustWork = FALSE))
}

parse_cli <- function(defaults = list()) {
  args <- commandArgs(trailingOnly = TRUE)
  out <- defaults
  i <- 1L
  while (i <= length(args)) {
    token <- args[[i]]
    if (grepl("^--[^=]+=", token)) {
      key <- sub("^--([^=]+)=.*$", "\\1", token)
      value <- sub("^--[^=]+=", "", token)
      out[[gsub("-", "_", key)]] <- value
      i <- i + 1L
    } else if (grepl("^--", token)) {
      key <- gsub("^--", "", token)
      key <- gsub("-", "_", key)
      if (i == length(args) || grepl("^--", args[[i + 1L]])) {
        out[[key]] <- TRUE
        i <- i + 1L
      } else {
        out[[key]] <- args[[i + 1L]]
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

as_integer_arg <- function(x, name) {
  value <- suppressWarnings(as.integer(x))
  if (length(value) != 1L || is.na(value)) {
    stop("Argument --", name, " must be an integer.", call. = FALSE)
  }
  value
}

as_numeric_arg <- function(x, name) {
  value <- suppressWarnings(as.numeric(x))
  if (length(value) != 1L || is.na(value)) {
    stop("Argument --", name, " must be numeric.", call. = FALSE)
  }
  value
}

write_tsv <- function(x, path) {
  utils::write.table(
    x,
    file = path,
    sep = "\t",
    quote = FALSE,
    row.names = FALSE,
    col.names = TRUE,
    na = "NA"
  )
}

fit_standardizer <- function(x) {
  x <- as.matrix(x)
  center <- colMeans(x, na.rm = TRUE)
  spread <- apply(x, 2, stats::sd, na.rm = TRUE)
  spread[!is.finite(spread) | spread == 0] <- 1
  list(center = center, scale = spread)
}

apply_standardizer <- function(x, std) {
  x <- as.matrix(x)
  out <- sweep(x, 2, std$center, "-")
  sweep(out, 2, std$scale, "/")
}

positive_probability <- function(pred, positive_labels = c("1", "Case", "case", "vitiligo", "Lesional", "positive")) {
  if (is.data.frame(pred)) pred <- as.matrix(pred)
  if (is.matrix(pred)) {
    cn <- colnames(pred)
    if (!is.null(cn)) {
      for (label in positive_labels) {
        if (label %in% cn) return(as.numeric(pred[, label]))
      }
    }
    if (ncol(pred) >= 2L) return(as.numeric(pred[, ncol(pred)]))
    return(as.numeric(pred[, 1L]))
  }
  as.numeric(pred)
}

safe_auc <- function(y, score) {
  y <- as.numeric(y)
  score <- as.numeric(score)
  keep <- !is.na(y) & is.finite(score)
  if (length(unique(y[keep])) < 2L) return(NA_real_)
  roc_obj <- pROC::roc(
    response = y[keep],
    predictor = score[keep],
    levels = c(0, 1),
    direction = "<",
    quiet = TRUE
  )
  as.numeric(pROC::auc(roc_obj))
}
