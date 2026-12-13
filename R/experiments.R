# Fixed default grids are deliberately small; callers can supply lists of controls.
gp_tuning_grid <- function(model) {
  switch(model,
    rrblup = list(list()),
    lasso = lapply(c(0.01, 0.1, 1), function(x) list(lambda = x)),
    elastic_net = lapply(c(0.1, 0.5, 0.9), function(x) list(alpha = x)),
    random_forest = lapply(c(3L, 5L, 10L), function(x) list(min_node_size = x)),
    svm = lapply(c(0.1, 1, 10), function(x) list(cost = x)),
    xgboost = lapply(c(2L, 3L, 5L), function(x) list(depth = x)),
    gbm = lapply(c(1L, 3L), function(x) list(depth = x)),
    bayesian_ridge = list(list()), bayesian_lasso = list(list()),
    dnn = list(list(hidden_units = c(64L, 32L)), list(hidden_units = c(128L, 64L, 32L))),
    cnn = list(list(cnn_filters = c(16L, 8L, 4L)), list(cnn_filters = c(32L, 16L, 8L))),
    rnn = list(list(lstm_units = 32L), list(lstm_units = 64L)),
    dnn_rnn = list(list(lstm_units = 32L), list(lstm_units = 64L)),
    stop("Unknown model: ", model))
}

# Build from explicit IDs: critical for refitting QC inside validation folds.
.gp_prepare_ids <- function(X, y, train, test, map, encoding, selection, preprocessing, seed) {
  if (!is.list(preprocessing) || (length(preprocessing) &&
      (is.null(names(preprocessing)) || anyDuplicated(names(preprocessing)) || any(!nzchar(names(preprocessing))))))
    stop("preprocessing must be a uniquely named list.")
  allowed <- c("missing_codes", "max_missing", "min_maf", "p_threshold", "n_pcs")
  if (length(setdiff(names(preprocessing), allowed))) stop("Unknown preprocessing parameter.")
  cfg <- utils::modifyList(list(missing_codes = -9, max_missing = 0.2,
    min_maf = 0, p_threshold = 0.05, n_pcs = 3L), preprocessing)
  prep <- gp_fit_preprocessor(X[train, , drop = FALSE], encoding,
    cfg$missing_codes, cfg$max_missing, cfg$min_maf)
  a <- gp_apply_preprocessor(X[train, , drop = FALSE], prep)
  b <- gp_apply_preprocessor(X[test, , drop = FALSE], prep)
  scan <- if (selection == "gwas") gp_select_gwas(a, y[train], map, encoding,
    cfg$p_threshold, cfg$n_pcs) else NULL
  markers <- if (is.null(scan)) colnames(a) else scan$markers
  m <- NULL
  if (!is.null(map)) {
    if (anyDuplicated(map$marker)) stop("Duplicate map markers.")
    m <- map[match(markers, map$marker), , drop = FALSE]
    if (anyNA(m$marker) || anyNA(m$chromosome) || any(!is.finite(m$position))) stop("Incomplete map.")
    cn <- suppressWarnings(as.numeric(as.character(m$chromosome)))
    o <- order(is.na(cn), cn, as.character(m$chromosome), m$position)
    m <- m[o, , drop = FALSE]; markers <- markers[o]
  }
  list(X_train = a[, markers, drop = FALSE], X_test = b[, markers, drop = FALSE],
    y_train = y[train], y_test = y[test], preprocessor = prep, markers = markers,
    map = m, gwas = scan, selection = selection,
    split = list(train_ids = train, test_ids = test, seed = seed))
}

gp_tune <- function(X, y, model, grid = gp_tuning_grid(model), map = NULL,
                    encoding = "dosage012", selection = c("all", "gwas"),
                    preprocessing = list(), control = list(), folds = 3L,
                    seed = 123L, groups = NULL) {
  selection <- match.arg(selection)
  X <- .gp_matrix(X)
  if (!is.numeric(y) || is.null(names(y)) || anyDuplicated(names(y)) ||
      any(!is.finite(y[rownames(X)]))) stop("Supply aligned observed training outcomes only.")
  ids <- rownames(X); y <- y[ids]
  if (length(folds) != 1L || !is.finite(folds) || folds < 2L || folds != as.integer(folds)) stop("Invalid folds.")
  if (!is.list(grid) || !length(grid)) stop("grid must be a nonempty list of control lists.")
  candidates <- lapply(grid, function(g) {
    .gp_validate_controls(model, g)
    cfg <- utils::modifyList(control, g); .gp_validate_controls(model, cfg); cfg
  })
  units <- if (is.null(groups)) ids else as.character(groups[ids])
  if (anyNA(units) || length(unique(units)) < folds) stop("Too few samples/groups for folds.")
  u <- unique(units)
  assignment <- .gp_seed(seed, sample(rep(seq_len(folds), length.out = length(u))))
  foldid <- stats::setNames(assignment[match(units, u)], ids)
  prepared <- lapply(seq_len(folds), function(k) {
    train <- ids[foldid != k]; test <- ids[foldid == k]
    if (length(train) < 10L || length(test) < 2L) stop("Inner folds too small.")
    .gp_prepare_ids(X, y, train, test, map, encoding, selection, preprocessing, seed)
  })
  scores <- list()
  for (j in seq_along(candidates)) for (k in seq_len(folds)) {
    result <- tryCatch({
      if (model %in% c("dnn", "cnn", "rnn", "dnn_rnn")) {
        .gp_require("keras3"); keras3::clear_session()
      }
      fit <- gp_fit(prepared[[k]], model, seed + k, candidates[[j]])
      list(rmse = fit$metrics$rmse, error = "")
    }, error = function(e) list(rmse = NA_real_, error = conditionMessage(e)))
    scores[[length(scores) + 1L]] <- data.frame(candidate = j, fold = k,
      rmse = result$rmse, error = result$error)
  }
  scores <- do.call(rbind, scores)
  means <- vapply(seq_along(candidates), function(j) {
    v <- scores$rmse[scores$candidate == j]
    if (all(is.finite(v))) mean(v) else Inf
  }, numeric(1))
  if (!any(is.finite(means))) stop("All tuning candidates failed: ", paste(unique(scores$error), collapse = "; "))
  best <- which.min(means)
  list(control = candidates[[best]], best_candidate = best,
    candidates = candidates, mean_rmse = means, scores = scores, foldid = foldid,
    training_ids = ids, seed = seed)
}

gp_benchmark <- function(X, y, map = NULL, encoding = "dosage012",
    models = c("rrblup", "elastic_net", "random_forest", "xgboost", "svm"),
    seeds = 123:127, train_fraction = 0.8, selection = c("all", "gwas"),
    preprocessing = list(), controls = list(), tune = FALSE, grids = list(),
    folds = 3L, groups = NULL, output_dir = NULL,
    ensemble = FALSE, ensemble_folds = 5L) {
  if(!is.logical(ensemble) || length(ensemble)!=1L || is.na(ensemble)) stop("Invalid ensemble flag.")
  if(ensemble && (length(models)<2 || length(models)>9 || length(ensemble_folds)!=1L ||
      !is.numeric(ensemble_folds) || !is.finite(ensemble_folds) || ensemble_folds<2 ||
      ensemble_folds!=floor(ensemble_folds))) stop("Use 2-9 models and at least two integer stacking folds.")
  stacks <- list()
  methods <- c(models,if(ensemble) "constrained")
  selection <- match.arg(selection)
  if (!length(models) || anyDuplicated(models) || !length(seeds) || anyDuplicated(seeds) ||
      any(!is.finite(seeds)) || any(seeds != as.integer(seeds))) stop("Supply unique models and integer seeds.")
  if (!is.logical(tune) || length(tune) != 1L || is.na(tune)) stop("tune must be TRUE or FALSE.")
  if (length(setdiff(names(controls), models)) || length(setdiff(names(grids), models))) stop("Controls/grids must name requested models.")
  for (model in models) { gp_tuning_grid(model); .gp_validate_controls(model, controls[[model]] %||% list()) }
  if (!is.null(output_dir)) {
    if (dir.exists(output_dir) || file.exists(output_dir)) stop("Use a new output directory.")
    if (!dir.create(output_dir, recursive = TRUE)) stop("Cannot create output directory.")
  }
  rows <- list(); predictions <- list(); splits <- list(); tuning <- list()
  for (i in seq_along(seeds)) {
    s <- gp_split(X, y, train_fraction, seeds[i], groups,
      preprocessing$missing_codes %||% -9)
    raw <- rbind(s$X_train, s$X_test); outcomes <- c(s$y_train, s$y_test)
    p <- .gp_prepare_ids(raw, outcomes, s$train_ids, s$test_ids, map, encoding,
      selection, preprocessing, seeds[i])
    splits[[i]] <- p$split
    for (model in methods) {
      key <- paste(i, model, sep = "_")
      attempt <- tryCatch({
        if(model=="constrained") {
          target <- matrix(NA_real_,length(s$test_ids),length(models),dimnames=list(s$test_ids,models))
          for(m in models) {
            pr <- predictions[[paste(i,m,sep="_")]]
            if(is.null(pr)) stop("Missing base predictions for ",m)
            target[,m] <- pr$predicted[match(s$test_ids,pr$sample)]
          }
          stacks[[key]] <- .gp_stack_split(s,target,models,map,encoding,selection,
            preprocessing,controls,seeds[i],groups,ensemble_folds,tune,grids,folds)
          z <- stacks[[key]]$predictions[s$test_ids]
          obs <- s$y_test[s$test_ids]
          f <- list(predictions=data.frame(sample=s$test_ids,observed=obs,predicted=z),
                    metrics=gp_metrics(obs,z))
        } else {
        cfg <- controls[[model]] %||% list()
        if (tune) {
          tuning[[key]] <- gp_tune(s$X_train, s$y_train, model,
            grids[[model]] %||% gp_tuning_grid(model), map, encoding, selection,
            preprocessing, cfg, folds, seeds[i], groups)
          cfg <- tuning[[key]]$control
        }
        if (model %in% c("dnn", "cnn", "rnn", "dnn_rnn")) {
          .gp_require("keras3"); keras3::clear_session()
        }
        f <- gp_fit(p, model, seeds[i], cfg)
        }
        predictions[[key]] <- cbind(split = i, seed = seeds[i], model = model, f$predictions)
        cbind(split = i, seed = seeds[i], model = model, n_markers = length(p$markers),
          f$metrics, status = "ok", error = "")
      }, error = function(e) data.frame(split = i, seed = seeds[i], model = model,
        n_markers = length(p$markers), n = length(p$y_test), correlation = NA_real_,
        rmse = NA_real_, mae = NA_real_, status = "failed", error = conditionMessage(e)))
      rows[[key]] <- attempt
      if (!is.null(output_dir)) {
        utils::write.csv(do.call(rbind, rows), file.path(output_dir, "per_split_metrics.csv"), row.names = FALSE)
        if (length(predictions)) utils::write.csv(do.call(rbind, predictions), file.path(output_dir, "test_predictions.csv"), row.names = FALSE)
        saveRDS(tuning, file.path(output_dir, "tuning.rds"))
      }
    }
  }
  per_split <- do.call(rbind, rows)
  summary <- do.call(rbind, lapply(methods, function(m) {
    d <- per_split[per_split$model == m, ]; good <- d$status == "ok"
    r <- data.frame(model = m, successful_splits = sum(good), failed_splits = sum(!good))
    for (metric in c("correlation", "rmse", "mae")) {
      v <- d[[metric]][good & is.finite(d[[metric]])]
      r[[paste0(metric, "_n")]] <- length(v)
      r[[paste0(metric, "_mean")]] <- if (length(v)) mean(v) else NA_real_
      r[[paste0(metric, "_sd")]] <- if (length(v) > 1) stats::sd(v) else NA_real_
    }
    r
  }))
  result <- list(summary = summary, per_split = per_split, predictions = do.call(rbind, predictions),
    splits = splits, tuning = tuning, ensembles = stacks, settings = list(ensemble=ensemble, ensemble_folds=ensemble_folds, models = models, seeds = seeds,
      selection = selection, encoding = encoding, preprocessing = preprocessing, controls = controls,
      tune = tune, grids = grids, folds = folds, train_fraction = train_fraction), session = utils::sessionInfo())
  if (!is.null(output_dir)) {
    utils::write.csv(summary, file.path(output_dir, "summary.csv"), row.names = FALSE)
    saveRDS(result, file.path(output_dir, "benchmark.rds"))
  }
  result
}

`%||%` <- function(x, y) if (is.null(x)) y else x

gp_maize <- function(genotype_file, phenotype_file, trait = "dpoll", preprocessing = list(min_maf = 0.05), ...) {
  data <- gp_read_hapmap(genotype_file, invalid_calls = "drop_marker")
  y <- gp_read_tassel_traits(phenotype_file, trait)
  gp_benchmark(data$X, y, map = data$map, encoding = data$encoding, preprocessing = preprocessing, ...)
}

gp_wheat <- function(environment = 1L, ...) {
  data <- gp_load_wheat(environment)
  gp_benchmark(data$X, data$y, encoding = data$encoding, ...)
}

gp_rice <- function(genotype_file, preprocessing = list(min_maf = 0.05), ...) {
  data <- gp_read_rice_c7air(genotype_file)
  gp_benchmark(data$X, data$y, map = data$map, encoding = data$encoding, preprocessing = preprocessing, ...)
}
