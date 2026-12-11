# Shared model interface. Source R/preprocessing.R first.
# Classical adapters preserve the original model families; neural networks are
# corrected, simplified Keras 3 implementations, not reproductions of old fits.

gp_metrics <- function(observed, predicted) {
  if (length(observed) != length(predicted) || any(!is.finite(observed)) ||
      any(!is.finite(predicted))) stop("Metrics require aligned, finite observations and predictions.")
  r <- if (length(observed) >= 2L && stats::sd(observed) > 0 && stats::sd(predicted) > 0)
    stats::cor(observed, predicted) else NA_real_
  data.frame(n = length(observed), correlation = r,
             rmse = sqrt(mean((observed - predicted)^2)), mae = mean(abs(observed - predicted)))
}

# Returns the backend fit and predictions with the same field names for every model.
gp_fit <- function(prepared, model = c("rrblup", "lasso", "elastic_net", "svm", "gbm",
                   "xgboost", "random_forest", "bayesian_ridge", "bayesian_lasso",
                   "dnn", "cnn", "rnn", "dnn_rnn"), seed = 123L, control = list(), score = TRUE) {
  model <- match.arg(model)
  if (!is.logical(score) || length(score)!=1L || is.na(score)) stop("score must be TRUE or FALSE.")
  p <- prepared
  if (score && any(!is.finite(p$y_test))) stop("Scoring requires observed test outcomes; use score=FALSE for unlabelled targets.")
  X <- p$X_train; T <- p$X_test; y <- as.numeric(p$y_train)
  if (!identical(colnames(X), colnames(T)) || !identical(rownames(X), names(p$y_train)) ||
      !identical(rownames(T), names(p$y_test)) || length(intersect(rownames(X), rownames(T))))
    stop("Prepared matrices, phenotypes, or split IDs are inconsistent.")
  if (nrow(X) < 10L || any(!is.finite(X)) || any(!is.finite(T)) ||
      any(!is.finite(y)) || stats::sd(y) == 0) stop("Need at least ten finite training samples and a variable trait.")
  defaults <- list(nfolds = 5L, alpha = 0.5, trees = 500L, learning_rate = 0.01,
                   depth = 3L, epochs = 100L, batch_size = 32L, patience = 15L,
                   validation_fraction = 0.2, n_iter = 6000L, burn_in = 1000L,
                   verbose = 0L, cnn_allow_unmapped = FALSE,
                   lambda = NULL, foldid = NULL, validation_ids = NULL, cost = 1, gamma = NULL, epsilon = 0.1,
                   mtry = NULL, min_node_size = 5L,
                   hidden_units = c(256L, 128L, 64L, 32L), dropout = 0.1,
                   l2 = 0.001, lstm_units = if (model == "dnn_rnn") 32L else 64L, cnn_filters = c(32L, 16L, 8L))
  .gp_validate_controls(model, control)
  unknown <- setdiff(names(control), names(defaults))
  if (length(unknown)) stop("Unknown model controls: ", paste(unknown, collapse = ", "))
  cfg <- utils::modifyList(defaults, control)
  # These transformations are fitted only on the outer training set.
  center <- colMeans(X); scale <- apply(X, 2, stats::sd)
  if (any(!is.finite(scale) | scale <= 0)) stop("Remove constant training markers first.")
  Xs <- sweep(sweep(X, 2, center, "-"), 2, scale, "/")
  Ts <- sweep(sweep(T, 2, center, "-"), 2, scale, "/")
  result <- .gp_seed(seed, {
    history <- NULL; extra <- list()
    if (model == "rrblup") {
      .gp_require("rrBLUP")
      # Center only: retain the usual equal marker-effect variance model.
      a <- sweep(X, 2, center, "-"); b <- sweep(T, 2, center, "-")
      fit <- rrBLUP::mixed.solve(y, Z = a)
      train <- as.numeric(fit$beta) + as.numeric(a %*% fit$u)
      test <- as.numeric(fit$beta) + as.numeric(b %*% fit$u)
    } else if (model %in% c("lasso", "elastic_net")) {
      .gp_require("glmnet")
      if (!is.null(cfg$lambda)) {
        fit <- glmnet::glmnet(X, y, alpha = if (model == "lasso") 1 else cfg$alpha,
          lambda = cfg$lambda, standardize = TRUE)
        train <- as.numeric(stats::predict(fit, newx = X, s = cfg$lambda))
        test <- as.numeric(stats::predict(fit, newx = T, s = cfg$lambda))
      } else {
      k <- as.integer(cfg$nfolds)
      if (k < 3L || k > nrow(X) || ncol(X) < 2L) stop("glmnet requires >=2 markers and 3..n folds.")
      foldid <- .gp_resolve_foldid(rownames(X),cfg$foldid,k)
      fit <- glmnet::cv.glmnet(X, y, alpha = if (model == "lasso") 1 else cfg$alpha,
                               foldid = foldid, standardize = TRUE)
      train <- as.numeric(stats::predict(fit, newx = X, s = "lambda.min"))
      test <- as.numeric(stats::predict(fit, newx = T, s = "lambda.min"))
      extra$inner_foldid <- foldid
      }
    } else if (model == "svm") {
      .gp_require("e1071")
      fit <- e1071::svm(x = Xs, y = y, type = "eps-regression", kernel = "radial", scale = FALSE,
        cost = cfg$cost, gamma = if (is.null(cfg$gamma)) 1/ncol(Xs) else cfg$gamma, epsilon = cfg$epsilon)
      train <- as.numeric(stats::predict(fit, Xs)); test <- as.numeric(stats::predict(fit, Ts))
    } else if (model == "random_forest") {
      .gp_require("ranger")
      fit <- ranger::ranger(x = as.data.frame(X), y = y, num.trees = cfg$trees,
                             seed = seed, num.threads = 1L, mtry = cfg$mtry, min.node.size = cfg$min_node_size)
      train <- stats::predict(fit, data = as.data.frame(X))$predictions
      test <- stats::predict(fit, data = as.data.frame(T))$predictions
    } else if (model == "gbm") {
      .gp_require("gbm")
      fit <- gbm::gbm.fit(x = X, y = y, distribution = "gaussian", n.trees = cfg$trees,
                           interaction.depth = cfg$depth, shrinkage = cfg$learning_rate,
                           n.minobsinnode = 2L, verbose = FALSE)
      train <- as.numeric(stats::predict(fit, X, n.trees = cfg$trees))
      test <- as.numeric(stats::predict(fit, T, n.trees = cfg$trees))
    } else if (model == "xgboost") {
      .gp_require("xgboost")
      d <- xgboost::xgb.DMatrix(X, label = y)
      fit <- xgboost::xgb.train(params = list(objective = "reg:squarederror",
        eta = cfg$learning_rate, max_depth = cfg$depth, seed = seed, nthread = 1L),
        data = d, nrounds = cfg$trees, verbose = 0L)
      train <- as.numeric(stats::predict(fit, d))
      test <- as.numeric(stats::predict(fit, xgboost::xgb.DMatrix(T)))
    } else if (model %in% c("bayesian_ridge", "bayesian_lasso")) {
      .gp_require("BGLR")
      if (cfg$n_iter <= cfg$burn_in || cfg$burn_in < 0) stop("Require n_iter > burn_in >= 0.")
      prefix <- tempfile("gp-bglr-")
      on.exit(unlink(Sys.glob(paste0(prefix, "*"))), add = TRUE)
      fit <- BGLR::BGLR(y = y, ETA = list(list(X = Xs,
        model = if (model == "bayesian_ridge") "BRR" else "BL")),
        nIter = cfg$n_iter, burnIn = cfg$burn_in, verbose = FALSE, saveAt = prefix)
      train <- as.numeric(fit$mu + Xs %*% fit$ETA[[1]]$b)
      test <- as.numeric(fit$mu + Ts %*% fit$ETA[[1]]$b)
    } else {
      nn <- .gp_neural(Xs, y, Ts, model, cfg, seed, p$map)
      fit <- nn$fit; train <- nn$train; test <- nn$test; history <- nn$history
      extra <- nn$extra
    }
    list(fit = fit, train = train, test = test, history = history, extra = extra)
  })
  predictions <- data.frame(sample = rownames(T), observed = as.numeric(p$y_test),
                             predicted = result$test)
  list(model = model, fit = result$fit, train_predicted = result$train,
       val_predicted = result$test, predictions = predictions,
       metrics = if (score) gp_metrics(predictions$observed, predictions$predicted) else NULL,
       history = result$history, preprocessing = p$preprocessor, markers = p$markers,
       center = center, scale = scale, split = p$split, gwas = p$gwas,
       seed = seed, control = cfg, extra = result$extra, session = utils::sessionInfo())
}

.gp_neural <- function(X, y, T, model, cfg, seed, map) {
  .gp_require("keras3")
  if (model == "cnn" && is.null(map)) {
    if (!isTRUE(cfg$cnn_allow_unmapped))
      stop("CNN requires a marker map, or explicit cnn_allow_unmapped=TRUE for exploratory column-order convolution.")
    warning("CNN uses supplied marker-column order: no physical genomic neighborhood is assumed.", call. = FALSE)
  }
  if (!is.finite(cfg$validation_fraction) || cfg$validation_fraction <= 0 || cfg$validation_fraction >= 0.5)
    stop("validation_fraction must be in (0, 0.5).")
  if (cfg$batch_size < 1L || cfg$epochs < 1L || cfg$patience < 0L) stop("Invalid neural training controls.")
  # Caller restores R's RNG afterward. Python/backend seeds remain set.
  keras3::set_random_seed(seed)
  validation <- .gp_resolve_validation(rownames(X),cfg$validation_ids,cfg$validation_fraction)
  training <- setdiff(seq_len(nrow(X)), validation)
  ym <- mean(y[training]); ys <- stats::sd(y[training])
  if (!is.finite(ys) || ys <= 0) stop("Neural fitting subset has a constant trait.")
  z <- (y - ym) / ys
  fit <- .gp_build_network(ncol(X), model, cfg, map)
  history <- keras3::fit(fit, X[training, , drop = FALSE], z[training],
    validation_data = list(X[validation, , drop = FALSE], z[validation]),
    epochs = as.integer(cfg$epochs), batch_size = as.integer(cfg$batch_size),
    verbose = cfg$verbose, callbacks = list(
      keras3::callback_early_stopping(monitor = "val_loss", patience = cfg$patience, restore_best_weights = TRUE),
      keras3::callback_reduce_lr_on_plateau(monitor = "val_loss", factor = 0.5, patience = 5L)))
  list(fit = fit, train = as.numeric(stats::predict(fit, X, verbose = 0L)) * ys + ym,
       test = as.numeric(stats::predict(fit, T, verbose = 0L)) * ys + ym,
       history = history, extra = list(y_center = ym, y_scale = ys,
         inner_training_ids = rownames(X)[training], inner_validation_ids = rownames(X)[validation],
         architecture = model,
         cnn_order = if (model != "cnn") NULL else if (is.null(map))
           "supplied_column_order_no_genomic_map" else "chromosome_position"))
}

# All requested models receive the same split and selected markers. Errors are
# recorded explicitly, not retried silently or converted into zero accuracy.
gp_compare <- function(prepared, models = c("rrblup", "lasso"), seed = 123L, controls = list()) {
  if (!length(models) || anyDuplicated(models)) stop("Supply unique model names.")
  fits <- stats::setNames(vector("list", length(models)), models)
  rows <- vector("list", length(models))
  for (i in seq_along(models)) {
    name <- models[i]
    cfg <- controls[[name]]
    if (is.null(cfg)) cfg <- list()
    outcome <- tryCatch(list(fit = gp_fit(prepared, name, seed, cfg), error = NULL),
                        error = function(e) list(fit = NULL, error = conditionMessage(e)))
    fits[i] <- list(outcome$fit)
    if (is.null(outcome$error)) {
      rows[[i]] <- cbind(model = name, outcome$fit$metrics, status = "ok", error = "")
    } else {
      rows[[i]] <- data.frame(model = name, n = nrow(prepared$X_test), correlation = NA_real_,
                              rmse = NA_real_, mae = NA_real_, status = "failed", error = outcome$error)
    }
  }
  list(metrics = do.call(rbind, rows), fits = fits, split = prepared$split,
       markers = prepared$markers)
}

.gp_resolve_foldid <- function(ids, foldid, k) {
  if(is.null(foldid)) return(sample(rep(seq_len(k),length.out=length(ids))))
  if(is.null(names(foldid)) || anyDuplicated(names(foldid)) || !setequal(names(foldid),ids))
    stop("foldid must be named by every training sample ID exactly once.")
  v <- as.integer(foldid[ids])
  if(!setequal(unique(v),seq_len(k))) stop("foldid must cover folds 1..nfolds.")
  v
}

.gp_resolve_validation <- function(ids, validation_ids, fraction) {
  if(is.null(validation_ids)) return(sample(seq_along(ids),max(2L,floor(length(ids)*fraction))))
  if(anyDuplicated(validation_ids) || !all(validation_ids %in% ids) ||
     length(validation_ids)<2L || length(setdiff(ids,validation_ids))<10L)
    stop("validation_ids must identify >=2 unique training samples and leave >=10 for fitting.")
  match(validation_ids,ids)
}

.gp_validate_controls <- function(model, control) {
  allowed <- switch(model,
    rrblup = character(), lasso = c("lambda", "nfolds", "foldid"),
    elastic_net = c("alpha", "lambda", "nfolds", "foldid"),
    svm = c("cost", "gamma", "epsilon"), random_forest = c("trees", "mtry", "min_node_size"),
    xgboost = c("trees", "depth", "learning_rate"), gbm = c("trees", "depth", "learning_rate"),
    bayesian_ridge = c("n_iter", "burn_in"), bayesian_lasso = c("n_iter", "burn_in"),
    c("epochs", "batch_size", "learning_rate", "patience", "validation_fraction", "validation_ids", "verbose",
      if (model %in% c("dnn", "dnn_rnn")) c("hidden_units", "dropout", "l2"),
      if (model %in% c("rnn", "dnn_rnn")) "lstm_units",
      if (model == "cnn") c("cnn_filters", "cnn_allow_unmapped")))
  if (!is.list(control) || (length(control) &&
      (is.null(names(control)) || any(!nzchar(names(control))) || anyDuplicated(names(control)))))
    stop("control must be a uniquely named list.")
  bad <- setdiff(names(control), allowed)
  if (length(bad)) stop("Unsupported controls for ", model, ": ", paste(bad, collapse = ", "))
  for (name in names(control)) {
    v <- control[[name]]
    if (is.null(v)) next
    if (name=="validation_ids") {
      if(!is.character(v) || anyNA(v) || any(!nzchar(v)) || anyDuplicated(v)) stop("Invalid validation_ids")
      next
    }
    if (name=="foldid") {
      if(!is.numeric(v) || any(!is.finite(v)) || any(v<1 | v!=as.integer(v))) stop("Invalid foldid")
      next
    }
    if (name == "cnn_allow_unmapped") {
      if (!is.logical(v) || length(v) != 1L || is.na(v)) stop("Invalid ", name)
      next
    }
    if (!is.numeric(v) || any(!is.finite(v)) || !length(v)) stop("Invalid ", name)
    if (!name %in% c("hidden_units", "cnn_filters") && length(v) != 1L) stop("Invalid ", name)
    if (name == "cnn_filters" && length(v) != 3L) stop("cnn_filters needs three positive integers.")
    if (name %in% c("alpha", "dropout") && (v < 0 || v > 1 || (name == "dropout" && v == 1))) stop("Invalid ", name)
    if (name == "validation_fraction" && (v <= 0 || v >= 0.5)) stop("Invalid ", name)
    if (name %in% c("l2", "epsilon", "burn_in", "patience", "verbose") && any(v < 0)) stop("Invalid ", name)
    if (!name %in% c("alpha", "dropout", "l2", "epsilon", "burn_in", "patience", "verbose") && any(v <= 0)) stop("Invalid ", name)
    if (name %in% c("nfolds", "trees", "depth", "mtry", "min_node_size", "epochs", "batch_size",
      "patience", "n_iter", "burn_in", "hidden_units", "lstm_units", "cnn_filters") && any(v != as.integer(v))) stop("Invalid integer control: ", name)
  }
  invisible(TRUE)
}

.gp_build_network <- function(p, model, cfg, map) {
  regularizer <- keras3::regularizer_l2(cfg$l2)
  input <- keras3::keras_input(shape = c(p))
  if (model %in% c("dnn", "dnn_rnn")) {
    units <- cfg$hidden_units
    if (model == "dnn_rnn" && identical(units, c(256L, 128L, 64L, 32L))) units <- c(256L, 128L, 64L)
    h <- input
    for (j in seq_along(units)) {
      h <- keras3::layer_dense(h, units = as.integer(units[j]), activation = "relu",
        kernel_regularizer = if (j <= 2L) regularizer else NULL)
      if (j == 1L) h <- keras3::layer_dropout(h, rate = cfg$dropout)
    }
    if (model == "dnn_rnn") {
      h <- keras3::layer_reshape(h, target_shape = c(1L, utils::tail(units, 1L)))
      h <- keras3::layer_lstm(h, units = cfg$lstm_units)
    }
  } else if (model == "rnn") {
    # Matches the old one-step architecture, NOT a sequence over SNPs.
    h <- keras3::layer_reshape(input, target_shape = c(1L, p))
    h <- keras3::layer_lstm(h, units = cfg$lstm_units)
    h <- keras3::layer_dense(h, units = 32L, activation = "relu")
  } else {
    # Original height-one 2D convolution expressed as a 1D marker convolution.
    # Each chromosome is handled separately so kernels cannot cross boundaries.
    # Map columns were sorted in gp_prepare().
    blocks <- if (is.null(map)) list(column_order = seq_len(p)) else
      split(seq_len(p), as.character(map$chromosome))
    sequence <- keras3::layer_reshape(input, target_shape = c(p, 1L))
    branches <- lapply(blocks, function(index) {
      if (!identical(as.integer(index), seq.int(min(index), max(index))))
        stop("CNN markers must be ordered by chromosome and position.")
      b <- if (length(index) == p) sequence else keras3::layer_cropping_1d(
        sequence, cropping = c(min(index) - 1L, p - max(index)))
      b <- keras3::layer_conv_1d(b, filters = cfg$cnn_filters[1], kernel_size = 14L, strides = 4L,
                                padding = "same", activation = "relu")
      b <- keras3::layer_dropout(b, rate = 0.2)
      b <- keras3::layer_conv_1d(b, filters = cfg$cnn_filters[2], kernel_size = 10L, strides = 3L,
                                padding = "same", activation = "relu")
      b <- keras3::layer_conv_1d(b, filters = cfg$cnn_filters[3], kernel_size = 8L, strides = 2L,
                                padding = "same", activation = "relu")
      keras3::layer_global_average_pooling_1d(b)
    })
    h <- if (length(branches) == 1L) branches[[1]] else keras3::layer_concatenate(unname(branches))
    h <- keras3::layer_dense(h, units = 64L, activation = "relu")
    h <- keras3::layer_batch_normalization(h)
    h <- keras3::layer_dense(h, units = 32L, activation = "relu")
  }
  output <- keras3::layer_dense(h, units = 1L, activation = "linear")
  fit <- keras3::keras_model(input, output)
  keras3::compile(fit, optimizer = keras3::optimizer_adamax(learning_rate = cfg$learning_rate), loss = "mse")
  fit
}
