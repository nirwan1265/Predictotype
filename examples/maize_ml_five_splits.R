# Run from the repository root. This script fits 20 new models when sourced.
# Reuses saved all-SNP inputs and rrBLUP results; no GWAS or neural training.
source("R/preprocessing.R")
source("R/models.R")

run_maize_ml_five_splits <- function(
    baseline_dir = Sys.getenv("MAIZE_BASELINE_DIR",
      unset = "maize-five-splits-13e382ff42a3e")) {
  packages <- c("glmnet", "ranger", "xgboost", "e1071")
  for (package in packages) .gp_require(package)
  if (!dir.exists(baseline_dir)) stop("Set MAIZE_BASELINE_DIR to the saved five-split run.")
  baseline_dir <- normalizePath(baseline_dir)
  seeds <- 123:127
  models <- c("elastic_net", "random_forest", "xgboost", "svm")
  controls <- list(
    elastic_net = list(alpha = 0.5, nfolds = 5L),
    random_forest = list(trees = 500L),
    xgboost = list(trees = 500L, depth = 3L, learning_rate = 0.01),
    svm = list()
  )
  paths <- file.path(baseline_dir, sprintf("split_%02d_seed_%d", seq_along(seeds), seeds))
  required <- c(file.path(paths, "all_prepared.rds"), file.path(paths, "all_models.rds"))
  if (any(!file.exists(required))) stop("Missing saved files: ",
    paste(required[!file.exists(required)], collapse = ", "))
  # Verify ALL saved comparisons before starting any expensive fitting.
  saved <- lapply(seq_along(seeds), function(i) {
    p <- readRDS(file.path(paths[i], "all_prepared.rds"))
    baseline <- readRDS(file.path(paths[i], "all_models.rds"))$fits$rrblup
    if (is.null(baseline)) stop("No successful saved rrBLUP fit for split ", i)
    stopifnot(p$selection == "all", p$split$seed == seeds[i],
              identical(p$split, baseline$split), identical(p$markers, baseline$markers),
              identical(rownames(p$X_train), p$split$train_ids),
              identical(rownames(p$X_test), p$split$test_ids),
              identical(colnames(p$X_train), p$markers),
              identical(colnames(p$X_test), p$markers),
              identical(names(p$y_train), p$split$train_ids),
              identical(names(p$y_test), p$split$test_ids),
              !length(intersect(p$split$train_ids, p$split$test_ids)),
              identical(as.character(baseline$predictions$sample), p$split$test_ids),
              isTRUE(all.equal(baseline$predictions$observed, as.numeric(p$y_test))))
    # Recalculate metrics from saved predictions, without refitting the model.
    metrics <- gp_metrics(baseline$predictions$observed, baseline$predictions$predicted)
    list(prepared = p, predictions = baseline$predictions, metrics = metrics)
  })
  out <- tempfile("maize-ml-five-splits-", tmpdir = getwd())
  if (!dir.create(out)) stop("Could not create output directory.")
  message("Four-model comparison results: ", out)
  saveRDS(list(baseline_dir = baseline_dir, seeds = seeds, models = models,
    controls = controls, package_versions = vapply(packages,
      function(x) as.character(utils::packageVersion(x)), character(1)),
    notes = c("Elastic net: fixed alpha; lambda.min from training-only five-fold CV.",
      "Random forest: ranger regression defaults except 500 trees, seed and one thread.",
      "XGBoost: squared-error objective, 500 rounds, depth 3, eta 0.01, one thread; no early stopping.",
      "SVM: epsilon-SVR, radial kernel, e1071 defaults; inputs scaled using training statistics only.")),
    file.path(out, "config.rds"))
  utils::write.csv(data.frame(file = required, md5 = unname(tools::md5sum(required))),
    file.path(out, "baseline_checksums.csv"), row.names = FALSE)
  file.copy(c("R/preprocessing.R", "R/models.R", "examples/maize_ml_five_splits.R"), out)
  on.exit(writeLines(capture.output(utils::sessionInfo()),
    file.path(out, "sessionInfo.txt")), add = TRUE)

  metric_rows <- list(); prediction_rows <- list()
  checkpoint <- function() {
    utils::write.csv(do.call(rbind, metric_rows), file.path(out, "per_split_metrics.csv"), row.names = FALSE)
    utils::write.csv(do.call(rbind, prediction_rows), file.path(out, "test_predictions.csv"), row.names = FALSE)
  }
  for (i in seq_along(seeds)) {
    p <- saved[[i]]$prepared
    split_dir <- file.path(out, sprintf("split_%02d_seed_%d", i, seeds[i]))
    dir.create(split_dir)
    file.copy(file.path(paths[i], "all_prepared.rds"), file.path(split_dir, "all_prepared.rds"))
    metric_rows[[length(metric_rows) + 1L]] <- cbind(split = i, seed = seeds[i],
      model = "rrblup", n_snps = ncol(p$X_train), saved[[i]]$metrics, status = "ok", error = "")
    prediction_rows[[length(prediction_rows) + 1L]] <- cbind(split = i, seed = seeds[i],
      model = "rrblup", saved[[i]]$predictions)
    checkpoint()
    for (model in models) {
      message(sprintf("\nSplit %d/5, seed %d: %s (%d SNPs)", i, seeds[i], model, ncol(p$X_train)))
      attempt <- tryCatch(list(fit = gp_fit(p, model, seed = seeds[i], control = controls[[model]]),
        error = NULL), error = function(e) list(fit = NULL, error = conditionMessage(e)))
      if (!is.null(attempt$error)) {
        metric_rows[[length(metric_rows) + 1L]] <- data.frame(split = i, seed = seeds[i],
          model = model, n_snps = ncol(p$X_train), n = nrow(p$X_test), correlation = NA_real_,
          rmse = NA_real_, mae = NA_real_, status = "failed", error = attempt$error)
        writeLines(attempt$error, file.path(split_dir, paste0(model, "_error.txt")))
        message("  Failed: ", attempt$error)
        checkpoint()
        next
      }
      fit <- attempt$fit
      stopifnot(identical(fit$predictions$sample, saved[[i]]$predictions$sample),
                isTRUE(all.equal(fit$predictions$observed, saved[[i]]$predictions$observed)))
      metric_rows[[length(metric_rows) + 1L]] <- cbind(split = i, seed = seeds[i],
        model = model, n_snps = ncol(p$X_train), fit$metrics, status = "ok", error = "")
      prediction_rows[[length(prediction_rows) + 1L]] <- cbind(split = i, seed = seeds[i],
        model = model, fit$predictions)
      checkpoint()
      # XGBoost native format avoids relying on RDS persistence of its pointer.
      if (model == "xgboost") {
        xgboost::xgb.save(fit$fit, file.path(split_dir, "xgboost.ubj"))
        fit$fit <- NULL
        fit$model_file <- "xgboost.ubj"
        saveRDS(fit, file.path(split_dir, "xgboost_metadata.rds"))
      } else saveRDS(fit, file.path(split_dir, paste0(model, ".rds")))
      print(metric_rows[[length(metric_rows)]], row.names = FALSE)
      rm(fit, attempt)
    }
  }

  per_split <- do.call(rbind, metric_rows)
  summary <- do.call(rbind, lapply(c("rrblup", models), function(model) {
    d <- per_split[per_split$model == model, ]
    row <- data.frame(model = model, successful_splits = sum(d$status == "ok"),
      failed_splits = sum(d$status != "ok"))
    for (metric in c("correlation", "rmse", "mae")) {
      v <- d[[metric]][d$status == "ok" & is.finite(d[[metric]])]
      row[[paste0(metric, "_n")]] <- length(v)
      row[[paste0(metric, "_mean")]] <- if (length(v)) mean(v) else NA_real_
      row[[paste0(metric, "_sd")]] <- if (length(v) > 1L) stats::sd(v) else NA_real_
    }
    row
  }))
  rr <- per_split[per_split$model == "rrblup", ]
  candidate <- per_split[per_split$model != "rrblup", ]
  paired <- merge(candidate, rr, by = c("split", "seed"), suffixes = c("_candidate", "_rrblup"))
  paired$both_ok <- paired$status_candidate == "ok" & paired$status_rrblup == "ok"
  for (metric in c("correlation", "rmse", "mae")) {
    delta <- paired[[paste0(metric, "_candidate")]] - paired[[paste0(metric, "_rrblup")]]
    paired[[paste0(metric, "_candidate_minus_rrblup")]] <- ifelse(paired$both_ok, delta, NA_real_)
  }
  utils::write.csv(summary, file.path(out, "summary.csv"), row.names = FALSE)
  utils::write.csv(paired, file.path(out, "paired_differences.csv"), row.names = FALSE)
  message("\nFive-split all-SNP comparison (SD is descriptive, not a confidence interval):")
  print(summary, row.names = FALSE)
  message("Saved results to ", out)
  invisible(list(output_dir = out, summary = summary, per_split = per_split, paired = paired))
}

maize_ml_five_splits <- run_maize_ml_five_splits()
