# Predict new samples using a fitted gp_fit result and its learned preprocessing.
gp_predict <- function(object, X) {
  X <- gp_apply_preprocessor(X, object$preprocessing)[, object$markers, drop = FALSE]
  Xs <- sweep(sweep(X, 2, object$center, "-"), 2, object$scale, "/")
  f <- object$fit; m <- object$model
  if (is.null(f)) stop("The fitted backend model is required.")
  value <- switch(m,
    rrblup = as.numeric(f$beta) + as.numeric(sweep(X, 2, object$center, "-") %*% f$u),
    lasso =, elastic_net = as.numeric(stats::predict(f, newx = X,
      s = object$control$lambda %||% "lambda.min")),
    svm = as.numeric(stats::predict(f, Xs)),
    random_forest = stats::predict(f, data = as.data.frame(X))$predictions,
    xgboost = { .gp_require("xgboost"); as.numeric(stats::predict(f, xgboost::xgb.DMatrix(X))) },
    gbm = as.numeric(stats::predict(f, X, n.trees = object$control$trees)),
    bayesian_ridge =, bayesian_lasso = as.numeric(f$mu + Xs %*% f$ETA[[1]]$b),
    as.numeric(stats::predict(f, Xs, verbose = 0L)) * object$extra$y_scale + object$extra$y_center)
  stats::setNames(value, rownames(X))
}
