# Model implementations for the 127-configuration machine-learning grid.
# Each Run* function returns an object carrying `subFeature`, the features needed
# for prediction. The original analysis code used these same base learners.

parse_method_chain <- function(method) {
  cleaned <- gsub("\\s+", "", method)
  cleaned <- gsub("-", "", cleaned)
  parts <- strsplit(cleaned, "\\+", fixed = FALSE)[[1]]
  parts[nzchar(parts)]
}

split_method_name_parameter <- function(method) {
  method <- gsub("\\s+", "", method)
  method <- gsub("-", "", method)
  if (grepl("\\[", method)) {
    method_name <- sub("\\[.*$", "", method)
    parameter <- sub("^.*\\[", "", method)
    parameter <- sub("\\]$", "", parameter)
  } else {
    method_name <- method
    parameter <- ""
  }
  list(name = method_name, parameter = parameter)
}

RunML <- function(method, Train_set, Train_label, mode = "Model", classVar) {
  parsed <- split_method_name_parameter(method)
  method_name <- parsed$name
  method_param <- parsed$parameter

  params <- switch(
    method_name,
    "Enet" = list(alpha = as.numeric(sub("^alpha=", "", method_param))),
    "Stepglm" = list(direction = method_param),
    list()
  )

  if (!nzchar(method_name)) stop("Empty model name.", call. = FALSE)
  if (method_name == "Enet" && (length(params$alpha) != 1L || is.na(params$alpha))) {
    stop("Enet requires a numeric alpha, for example Enet[alpha=0.5].", call. = FALSE)
  }
  if (method_name == "Stepglm" && !nzchar(params$direction)) {
    stop("Stepglm requires a direction: forward, backward, or both.", call. = FALSE)
  }

  fun_name <- paste0("Run", method_name)
  if (!exists(fun_name, mode = "function")) {
    stop("No implementation found for method: ", method_name, call. = FALSE)
  }

  message(
    "Run ", method_name, " for ", mode,
    if (nzchar(method_param)) paste0(" [", method_param, "]") else "",
    " using ", ncol(Train_set), " variables"
  )

  args <- c(
    list(
      Train_set = Train_set,
      Train_label = Train_label,
      mode = mode,
      classVar = classVar
    ),
    params
  )
  obj <- do.call(fun_name, args)

  if (identical(mode, "Variable")) {
    message("  retained ", length(obj), " variables")
  }
  obj
}

extract_nonzero_coef <- function(fit, exclude = c("(Intercept)", "Intercept", ".class")) {
  coefs <- stats::coef(fit)
  if (is.null(coefs)) return(character())
  if (inherits(coefs, "Matrix") || is.matrix(coefs)) {
    coef_matrix <- as.matrix(coefs)
    coefs_vec <- coef_matrix[, 1L, drop = TRUE]
    coef_names <- rownames(coef_matrix)
  } else {
    coefs_vec <- as.numeric(coefs)
    coef_names <- names(coefs)
  }
  if (is.null(coef_names)) coef_names <- paste0("V", seq_along(coefs_vec))
  keep <- !is.na(coefs_vec) & coefs_vec != 0
  setdiff(coef_names[keep], exclude)
}

ExtractVar <- function(fit) {
  cls <- class(fit)[1]
  features <- switch(
    cls,
    "lognet" = extract_nonzero_coef(fit),
    "glm" = extract_nonzero_coef(fit),
    "svm.formula" = get_subfeature(fit),
    "train" = get_subfeature(fit) %||% fit$coefnames %||% character(),
    "glmboost" = extract_nonzero_coef(fit),
    "plsRglmmodel" = {
      coefs <- fit$Coeffs
      if (is.null(coefs)) {
        character()
      } else if (is.null(dim(coefs))) {
        names(coefs)[!is.na(coefs) & coefs != 0]
      } else {
        rownames(coefs)[rowSums(abs(coefs), na.rm = TRUE) > 0]
      }
    },
    "rfsrc" = {
      imp <- fit$importance
      if (is.null(imp) || ncol(imp) < 1L) {
        get_subfeature(fit)
      } else {
        vals <- imp[, 1L]
        names(vals) <- rownames(imp)
        names(vals)[!is.na(vals) & vals > 0.01]
      }
    },
    "gbm" = {
      imp <- summary(fit, plotit = FALSE)
      as.character(imp$var[imp$rel.inf > 0])
    },
    "xgb.Booster" = get_subfeature(fit),
    "naiveBayes" = get_subfeature(fit),
    stop("Unsupported model class: ", cls, call. = FALSE)
  )
  features <- features[!is.na(features) & nzchar(features)]
  unique(setdiff(features, c("(Intercept)", "Intercept", ".class")))
}

RunEnet <- function(Train_set, Train_label, mode, classVar, alpha) {
  x <- as.matrix(Train_set)
  y <- as.numeric(as.character(Train_label[[classVar]]))
  set.seed(123)
  cv_fit <- glmnet::cv.glmnet(
    x = x,
    y = y,
    family = "binomial",
    alpha = alpha,
    nfolds = min(10L, nrow(x)),
    type.measure = "deviance"
  )
  fit <- glmnet::glmnet(
    x = x,
    y = y,
    family = "binomial",
    alpha = alpha,
    lambda = cv_fit$lambda.min
  )
  fit <- set_subfeature(fit, colnames(x))
  if (identical(mode, "Model")) return(fit)
  ExtractVar(fit)
}

RunLasso <- function(Train_set, Train_label, mode, classVar) {
  RunEnet(Train_set, Train_label, mode, classVar, alpha = 1)
}

RunRidge <- function(Train_set, Train_label, mode, classVar) {
  RunEnet(Train_set, Train_label, mode, classVar, alpha = 0)
}

RunStepglm <- function(Train_set, Train_label, mode, classVar, direction) {
  df <- as.data.frame(Train_set)
  df$.class <- as.numeric(as.character(Train_label[[classVar]]))
  fit <- stats::step(
    stats::glm(.class ~ ., family = "binomial", data = df),
    direction = direction,
    trace = 0
  )
  fit <- set_subfeature(fit, colnames(Train_set))
  if (identical(mode, "Model")) return(fit)
  ExtractVar(fit)
}

RunSVM <- function(Train_set, Train_label, mode, classVar) {
  df <- as.data.frame(Train_set)
  df$.class <- factor(as.numeric(as.character(Train_label[[classVar]])), levels = c(0, 1))
  fit <- e1071::svm(.class ~ ., data = df, probability = TRUE)
  fit <- set_subfeature(fit, colnames(Train_set))
  if (identical(mode, "Model")) return(fit)
  ExtractVar(fit)
}

RunLDA <- function(Train_set, Train_label, mode, classVar) {
  y <- factor(as.numeric(as.character(Train_label[[classVar]])), levels = c(0, 1))
  fit <- caret::train(
    x = as.data.frame(Train_set),
    y = y,
    method = "lda",
    trControl = caret::trainControl(method = "cv", number = min(5L, min(table(y))))
  )
  fit <- set_subfeature(fit, colnames(Train_set))
  if (identical(mode, "Model")) return(fit)
  ExtractVar(fit)
}

RunglmBoost <- function(Train_set, Train_label, mode, classVar) {
  df <- as.data.frame(Train_set)
  df$.class <- factor(as.numeric(as.character(Train_label[[classVar]])), levels = c(0, 1))
  fit0 <- mboost::glmboost(.class ~ ., data = df, family = mboost::Binomial())
  cv <- mboost::cvrisk(
    fit0,
    folds = mboost::cv(model.weights(fit0), type = "kfold"),
    papply = lapply
  )
  fit <- mboost::glmboost(
    .class ~ .,
    data = df,
    family = mboost::Binomial(),
    control = mboost::boost_control(mstop = max(mboost::mstop(cv), 40))
  )
  fit <- set_subfeature(fit, colnames(Train_set))
  if (identical(mode, "Model")) return(fit)
  ExtractVar(fit)
}

RunplsRglm <- function(Train_set, Train_label, mode, classVar) {
  y <- as.numeric(as.character(Train_label[[classVar]]))
  fit <- plsRglm::plsRglm(
    y,
    as.data.frame(Train_set),
    modele = "pls-glm-logistic",
    verbose = FALSE,
    sparse = TRUE
  )
  fit <- set_subfeature(fit, colnames(Train_set))
  if (identical(mode, "Model")) return(fit)
  ExtractVar(fit)
}

RunRF <- function(Train_set, Train_label, mode, classVar) {
  df <- as.data.frame(Train_set)
  df$.class <- factor(as.numeric(as.character(Train_label[[classVar]])), levels = c(0, 1))
  fit <- randomForestSRC::rfsrc(
    .class ~ .,
    data = df,
    ntree = 1000,
    nodesize = 5,
    importance = TRUE,
    proximity = TRUE,
    forest = TRUE
  )
  fit <- set_subfeature(fit, colnames(Train_set))
  if (identical(mode, "Model")) return(fit)
  ExtractVar(fit)
}

RunGBM <- function(Train_set, Train_label, mode, classVar) {
  df <- as.data.frame(Train_set)
  df$.class <- as.numeric(as.character(Train_label[[classVar]]))
  min_node <- max(1L, min(10L, floor((nrow(df) * 0.5 - 2) / 2)))
  cv_folds <- max(2L, min(10L, min(table(df$.class))))
  fit <- gbm::gbm(
    .class ~ .,
    data = df,
    distribution = "bernoulli",
    n.trees = 10000,
    interaction.depth = 3,
    n.minobsinnode = min_node,
    shrinkage = 0.001,
    bag.fraction = 0.5,
    cv.folds = cv_folds,
    n.cores = 1
  )
  best <- which.min(fit$cv.error)
  if (!is.finite(best) || best < 1L) best <- 1000L
  fit <- gbm::gbm(
    .class ~ .,
    data = df,
    distribution = "bernoulli",
    n.trees = best,
    interaction.depth = 3,
    n.minobsinnode = min_node,
    shrinkage = 0.001,
    bag.fraction = 0.5,
    n.cores = 1
  )
  fit <- set_subfeature(fit, colnames(Train_set))
  if (identical(mode, "Model")) return(fit)
  ExtractVar(fit)
}

RunXGBoost <- function(Train_set, Train_label, mode, classVar) {
  x <- as.matrix(Train_set)
  y <- as.numeric(as.character(Train_label[[classVar]]))
  indexes <- caret::createFolds(factor(y), k = min(5L, min(table(factor(y)))), list = TRUE)
  dtrain_all <- xgboost::xgb.DMatrix(data = x, label = y)
  cv <- xgboost::xgb.cv(
    data = dtrain_all,
    params = list(
      max.depth = 2,
      eta = 1,
      nthread = 1,
      objective = "binary:logistic"
    ),
    nrounds = 10,
    folds = indexes,
    verbose = FALSE
  )
  eval_log <- cv$evaluation_log
  loss_col <- grep("test_.*logloss.*mean", names(eval_log), value = TRUE)
  if (length(loss_col) >= 1L) {
    nround <- as.numeric(which.min(eval_log[[loss_col[[1L]]]]))
  } else {
    nround <- as.numeric(cv$niter %||% 10L)
  }
  if (!is.finite(nround) || nround < 1) nround <- 10

  fit <- xgboost::xgb.train(
    data = dtrain_all,
    params = list(
      max.depth = 2,
      eta = 1,
      nthread = 1,
      objective = "binary:logistic"
    ),
    nrounds = nround,
    verbose = FALSE
  )
  fit <- set_subfeature(fit, colnames(x))
  if (identical(mode, "Model")) return(fit)
  ExtractVar(fit)
}

RunNaiveBayes <- function(Train_set, Train_label, mode, classVar) {
  y <- factor(as.numeric(as.character(Train_label[[classVar]])), levels = c(0, 1))
  fit <- e1071::naiveBayes(x = as.data.frame(Train_set), y = y)
  fit <- set_subfeature(fit, colnames(Train_set))
  if (identical(mode, "Model")) return(fit)
  ExtractVar(fit)
}

CalPredictScore <- function(fit, new_data) {
  features <- get_subfeature(fit)
  if (is.null(features) || length(features) == 0) {
    stop("Model does not contain `subFeature`.", call. = FALSE)
  }
  new_data <- as.data.frame(new_data)[, features, drop = FALSE]
  cls <- class(fit)[1]

  score <- switch(
    cls,
    "lognet" = as.numeric(stats::predict(fit, newx = as.matrix(new_data), type = "response")),
    "glm" = as.numeric(stats::predict(fit, newdata = new_data, type = "response")),
    "svm.formula" = {
      pred <- stats::predict(fit, newdata = new_data, probability = TRUE)
      probs <- attr(pred, "probabilities")
      if (!is.null(probs)) positive_probability(probs) else positive_probability(pred)
    },
    "train" = positive_probability(stats::predict(fit, newdata = new_data, type = "prob")),
    "glmboost" = as.numeric(stats::predict(fit, newdata = new_data, type = "response")),
    "plsRglmmodel" = as.numeric(stats::predict(fit, type = "response", newdata = new_data)),
    "rfsrc" = {
      pred <- stats::predict(fit, newdata = new_data)
      positive_probability(pred$predicted)
    },
    "gbm" = as.numeric(stats::predict(fit, newdata = new_data, n.trees = fit$n.trees, type = "response")),
    "xgb.Booster" = as.numeric(stats::predict(fit, as.matrix(new_data))),
    "naiveBayes" = positive_probability(stats::predict(fit, newdata = new_data, type = "raw")),
    stop("Unsupported model class: ", cls, call. = FALSE)
  )
  score <- as.numeric(score)
  names(score) <- rownames(new_data)
  score
}

PredictClass <- function(fit, new_data) {
  score <- CalPredictScore(fit, new_data)
  out <- ifelse(score >= 0.5, "1", "0")
  names(out) <- names(score)
  out
}
