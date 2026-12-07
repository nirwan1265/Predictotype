# Run from the repository root AFTER installing/configuring keras3.
# source("examples/rice_cnn_five_splits.R")
# Reuses saved all-marker matrices and rrBLUP predictions. No GWAS or rrBLUP refit.
source("R/preprocessing.R")
source("R/models.R")

run_rice_cnn_five_splits <- function(
    baseline_dir = Sys.getenv("RICE_BASELINE_DIR",
      unset = "rice-ml-five-splits-15498391d59ee")) {
  .gp_require("keras3")
  if (!dir.exists(baseline_dir))
    stop("Baseline directory not found. Set RICE_BASELINE_DIR to the saved five-split run.")
  baseline_dir <- normalizePath(baseline_dir)
  config_path <- file.path(baseline_dir, "config.rds")
  if (!file.exists(config_path)) stop("Missing rice baseline config.rds.")
  baseline_config <- readRDS(config_path)
  if (!identical(as.integer(baseline_config$seeds), 123:127) ||
      !identical(baseline_config$encoding, "dosage012") ||
      !identical(baseline_config$trait, "plant_height") ||
      !identical(baseline_config$units, "cm"))
    stop("Expected the saved rice plant-height comparison in cm with seeds 123–127 and dosage012 encoding.")
  seeds <- 123:127
  # Fixed before seeing CNN test results; do not tune these on the test sets.
  controls <- list(epochs = 100L, batch_size = 32L, learning_rate = 0.001,
                    patience = 15L, validation_fraction = 0.2, verbose = 2L)
  paths <- file.path(baseline_dir, sprintf("split_%02d_seed_%d", seq_along(seeds), seeds))
  required <- c(config_path, file.path(paths, "all_prepared.rds"), file.path(paths, "rrblup.rds"))
  if (any(!file.exists(required))) stop("Missing saved baseline files: ",
                                       paste(required[!file.exists(required)], collapse = ", "))

  # Verify ALL saved comparisons before starting any expensive fitting.
  saved <- lapply(seq_along(seeds), function(i) {
    p <- readRDS(file.path(paths[i], "all_prepared.rds"))
    baseline <- readRDS(file.path(paths[i], "rrblup.rds"))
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
    # Check that convolution sees the true ordered marker map, not arbitrary columns.
    map <- p$map
    if (is.null(map) || !all(c("marker", "chromosome", "position") %in% names(map)) ||
        !identical(as.character(map$marker), p$markers) || anyNA(map$chromosome) ||
        any(!is.finite(map$position))) stop("Invalid saved CNN marker map for split ", i)
    blocks <- split(seq_len(nrow(map)), as.character(map$chromosome))
    for (index in blocks) {
      if (!identical(as.integer(index), seq.int(min(index), max(index))) ||
          is.unsorted(map$position[index]))
        stop("CNN markers must be contiguous by chromosome and ordered by position.")
    }
    # Recalculate metrics from saved predictions, without refitting the model.
    metrics <- gp_metrics(baseline$predictions$observed, baseline$predictions$predicted)
    list(prepared = p, predictions = baseline$predictions, metrics = metrics)
  })
  # Backend failures surface here, before creating a run or training a model.
  keras3::clear_session()
  out <- tempfile("rice-cnn-five-splits-", tmpdir = getwd())
  if (!dir.create(out)) stop("Could not create output directory.")
  message("CNN comparison results: ", out)
  saveRDS(list(baseline_dir = baseline_dir, trait = baseline_config$trait, units = baseline_config$units,
    encoding = baseline_config$encoding, seeds = seeds, controls = controls,
    architecture = "Per-chromosome Conv1D: filters 32/16/8, kernels 14/10/8, strides 4/3/2, same padding, dropout 0.2; global average pooling; dense 64/32/1 with batch normalization",
    validation_note = "20% of outer training reserved for early stopping; no full-training refit"),
    file.path(out, "config.rds"))
  utils::write.csv(data.frame(file = required, md5 = unname(tools::md5sum(required))),
                    file.path(out, "baseline_checksums.csv"), row.names = FALSE)
  file.copy(c("R/preprocessing.R", "R/models.R", "examples/rice_cnn_five_splits.R"), out)
  on.exit({
    writeLines(capture.output(utils::sessionInfo()), file.path(out, "sessionInfo.txt"))
    writeLines(capture.output(reticulate::py_config()), file.path(out, "python_config.txt"))
  }, add = TRUE)

  metric_rows <- list(); prediction_rows <- list()
  for (i in seq_along(seeds)) {
    p <- saved[[i]]$prepared
    split_dir <- file.path(out, sprintf("split_%02d_seed_%d", i, seeds[i]))
    dir.create(split_dir)
    # Copy prepared data to make the new result self-contained for prediction.
    file.copy(file.path(paths[i], "all_prepared.rds"), file.path(split_dir, "all_prepared.rds"))
    metric_rows[[length(metric_rows) + 1L]] <- cbind(split = i, seed = seeds[i],
      model = "rrblup", n_markers = ncol(p$X_train), saved[[i]]$metrics, status = "ok", error = "")
    prediction_rows[[length(prediction_rows) + 1L]] <- cbind(split = i, seed = seeds[i],
      model = "rrblup", saved[[i]]$predictions)
    message(sprintf("\nSplit %d/5: CNN on %d SNPs; %d outer train / %d test", i,
                     ncol(p$X_train), nrow(p$X_train), nrow(p$X_test)))
    keras3::clear_session()
    attempt <- tryCatch(list(fit = gp_fit(p, "cnn", seed = seeds[i], control = controls), error = NULL),
                         error = function(e) list(fit = NULL, error = conditionMessage(e)))
    if (!is.null(attempt$error)) {
      metric_rows[[length(metric_rows) + 1L]] <- data.frame(split = i, seed = seeds[i],
        model = "cnn", n_markers = ncol(p$X_train), n = nrow(p$X_test), correlation = NA_real_,
        rmse = NA_real_, mae = NA_real_, status = "failed", error = attempt$error)
      utils::write.csv(do.call(rbind, metric_rows), file.path(out, "per_split_metrics.csv"), row.names = FALSE)
      utils::write.csv(do.call(rbind, prediction_rows), file.path(out, "test_predictions.csv"), row.names = FALSE)
      writeLines(attempt$error, file.path(split_dir, "error.txt"))
      stop("CNN failed on split ", i, ": ", attempt$error,
           "\nStopped without retrying. Completed outputs are saved in ", out)
    }
    fit <- attempt$fit
    stopifnot(identical(fit$predictions$sample, saved[[i]]$predictions$sample),
              isTRUE(all.equal(fit$predictions$observed, saved[[i]]$predictions$observed)))
    metric_rows[[length(metric_rows) + 1L]] <- cbind(split = i, seed = seeds[i], model = "cnn",
      n_markers = ncol(p$X_train), fit$metrics, status = "ok", error = "")
    prediction_rows[[length(prediction_rows) + 1L]] <- cbind(split = i, seed = seeds[i],
      model = "cnn", fit$predictions)
    # Save predictions first, so even an unexpected serialization error loses no scores.
    utils::write.csv(do.call(rbind, metric_rows), file.path(out, "per_split_metrics.csv"), row.names = FALSE)
    utils::write.csv(do.call(rbind, prediction_rows), file.path(out, "test_predictions.csv"), row.names = FALSE)
    history <- as.data.frame(fit$history)
    utils::write.csv(history, file.path(split_dir, "training_history.csv"), row.names = FALSE)
    keras3::save_model(fit$fit, file.path(split_dir, "model.keras"))
    # RDS contains only R metadata, never a live Python model pointer.
    metadata <- fit
    metadata$fit <- NULL; metadata$history <- NULL
    metadata$history_table <- history
    saveRDS(metadata, file.path(split_dir, "cnn_metadata.rds"))
    print(rbind(metric_rows[[length(metric_rows) - 1L]], metric_rows[[length(metric_rows)]]), row.names = FALSE)
    rm(fit, metadata, attempt)
  }

  per_split <- do.call(rbind, metric_rows)
  summary <- do.call(rbind, lapply(c("rrblup", "cnn"), function(model) {
    d <- per_split[per_split$model == model, ]
    row <- data.frame(model = model, successful_splits = sum(d$status == "ok"),
      failed_splits = sum(d$status != "ok"))
    for (metric in c("correlation", "rmse", "mae")) {
      v <- d[[metric]][is.finite(d[[metric]])]
      row[[paste0(metric, "_n")]] <- length(v)
      row[[paste0(metric, "_mean")]] <- if (length(v)) mean(v) else NA_real_
      row[[paste0(metric, "_sd")]] <- if (length(v) > 1L) stats::sd(v) else NA_real_
    }
    row
  }))
  rr <- per_split[per_split$model == "rrblup", ]
  nn <- per_split[per_split$model == "cnn", ]
  paired <- merge(rr, nn, by = c("split", "seed"), suffixes = c("_rrblup", "_cnn"))
  for (metric in c("correlation", "rmse", "mae"))
    paired[[paste0(metric, "_cnn_minus_rrblup")]] <-
      paired[[paste0(metric, "_cnn")]] - paired[[paste0(metric, "_rrblup")]]
  utils::write.csv(summary, file.path(out, "summary.csv"), row.names = FALSE)
  utils::write.csv(paired, file.path(out, "paired_differences.csv"), row.names = FALSE)
  message("\nAll-marker comparison: mean and descriptive SD across the same five splits")
  print(summary, row.names = FALSE)
  message("Saved results to ", out)
  invisible(list(output_dir = out, summary = summary, per_split = per_split, paired = paired))
}

rice_cnn_five_splits <- run_rice_cnn_five_splits()
