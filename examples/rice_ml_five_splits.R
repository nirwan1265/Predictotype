# Run from the repository root: source("examples/rice_ml_five_splits.R")
# Fits 25 models: five methods on five repeated 80/20 holdouts (not five-fold CV).
# No GWAS, neural models, or maize runs are executed.
source("R/preprocessing.R")
source("R/models.R")
source("R/rice.R")

run_rice_ml_five_splits <- function(data_file = Sys.getenv("RICE_C7AIR_FILE",
    "data/Rice_diversity/Rice_diversity_S4 Table.  SNP Genotype Data Matrix .xlsx")) {
  packages <- c("readxl", "rrBLUP", "glmnet", "ranger", "xgboost", "e1071")
  for (package in packages) .gp_require(package)
  seeds <- 123:127
  models <- c("rrblup", "elastic_net", "random_forest", "xgboost", "svm")
  controls <- list(
    rrblup = list(),
    elastic_net = list(alpha = 0.5, nfolds = 5L),
    random_forest = list(trees = 500L),
    xgboost = list(trees = 500L, depth = 3L, learning_rate = 0.01),
    svm = list()
  )
  rice <- gp_read_rice_c7air(data_file)
  message(sprintf("Imported %d SNPs / %d accessions; %d observed heights",
    ncol(rice$X), nrow(rice$X), sum(is.finite(rice$y))))
  print(table(rice$import_qc$orientation))
  out <- tempfile("rice-ml-five-splits-", tmpdir = getwd())
  if (!dir.create(out)) stop("Could not create output directory.")
  message("Rice comparison results: ", out)
  saveRDS(list(trait = rice$trait, units = rice$units,
    source_file = rice$source_file, source_md5 = rice$source_md5, seeds = seeds, models = models,
    controls = controls, train_fraction = 0.8, max_missing = 0.2, min_maf = 0.05,
    encoding = rice$encoding, already_imputed = rice$already_imputed,
    package_versions = vapply(packages,
      function(x) as.character(utils::packageVersion(x)), character(1)),
    notes = c("C7AIR rice: plant height in cm, Beaumont 2017, averaged across two replications.",
      "All SNPs passing training QC: missing <=20%, MAF >=0.05, nonconstant; no GWAS selection.",
      "Elastic net: alpha 0.5, lambda.min from training-only five-fold CV.",
      "Forest: ranger regression defaults, 500 trees, one thread.",
      "XGBoost: squared-error regression, 500 rounds, depth 3, eta 0.01, one thread.",
      "SVR: e1071 radial epsilon-regression defaults; training-based input scaling.")),
    file.path(out, "config.rds"))
  saveRDS(rice, file.path(out, "input_data.rds"))
  utils::write.csv(rice$import_qc, file.path(out, "import_qc.csv"), row.names = FALSE)
  utils::write.csv(data.frame(file = "input_data.rds",
    md5 = unname(tools::md5sum(file.path(out, "input_data.rds")))),
    file.path(out, "input_checksum.csv"), row.names = FALSE)
  file.copy(c("R/preprocessing.R", "R/models.R", "R/rice.R", "examples/rice_ml_five_splits.R"), out)
  on.exit(writeLines(capture.output(utils::sessionInfo()),
    file.path(out, "sessionInfo.txt")), add = TRUE)

  metric_rows <- list(); prediction_rows <- list()
  checkpoint <- function() {
    utils::write.csv(do.call(rbind, metric_rows), file.path(out, "per_split_metrics.csv"), row.names = FALSE)
    if (length(prediction_rows)) utils::write.csv(do.call(rbind, prediction_rows), file.path(out, "test_predictions.csv"), row.names = FALSE)
  }
  for (i in seq_along(seeds)) {
    # Refit QC and mean imputation using only each outer training split.
    p <- gp_prepare(rice$X, rice$y, map = rice$map, encoding = rice$encoding,
      selection = "all", seed = seeds[i], train_fraction = 0.8,
      max_missing = 0.2, min_maf = 0.05)
    stopifnot(!length(intersect(p$split$train_ids, p$split$test_ids)),
              identical(names(p$y_test), rownames(p$X_test)))
    split_dir <- file.path(out, sprintf("split_%02d_seed_%d", i, seeds[i]))
    dir.create(split_dir)
    saveRDS(p, file.path(split_dir, "all_prepared.rds"))
    utils::write.csv(p$preprocessor$qc, file.path(split_dir, "training_marker_qc.csv"), row.names = FALSE)
    utils::write.csv(data.frame(sample = c(p$split$train_ids, p$split$test_ids),
      set = c(rep("train", length(p$split$train_ids)), rep("test", length(p$split$test_ids)))),
      file.path(split_dir, "sample_split.csv"), row.names = FALSE)
    message(sprintf("Split %d/5: %d train / %d test; %d SNPs", i,
      nrow(p$X_train), nrow(p$X_test), ncol(p$X_train)))
    for (model in models) {
      message(sprintf("\nSplit %d/5, seed %d: %s (%d markers)", i, seeds[i], model, ncol(p$X_train)))
      attempt <- tryCatch(list(fit = gp_fit(p, model, seed = seeds[i], control = controls[[model]]),
        error = NULL), error = function(e) list(fit = NULL, error = conditionMessage(e)))
      if (!is.null(attempt$error)) {
        metric_rows[[length(metric_rows) + 1L]] <- data.frame(split = i, seed = seeds[i],
          model = model, n_markers = ncol(p$X_train), n = nrow(p$X_test), correlation = NA_real_,
          rmse = NA_real_, mae = NA_real_, status = "failed", error = attempt$error)
        writeLines(attempt$error, file.path(split_dir, paste0(model, "_error.txt")))
        message("  Failed: ", attempt$error)
        checkpoint()
        next
      }
      fit <- attempt$fit
      stopifnot(identical(fit$predictions$sample, p$split$test_ids),
                isTRUE(all.equal(fit$predictions$observed, as.numeric(p$y_test))))
      metric_rows[[length(metric_rows) + 1L]] <- cbind(split = i, seed = seeds[i],
        model = model, n_markers = ncol(p$X_train), fit$metrics, status = "ok", error = "")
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
  summary <- do.call(rbind, lapply(models, function(model) {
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
  message("\nFive-split all-marker rice comparison (SD is descriptive, not a confidence interval):")
  print(summary, row.names = FALSE)
  message("Saved results to ", out)
  invisible(list(output_dir = out, summary = summary, per_split = per_split, paired = paired))
}

rice_ml_five_splits <- run_rice_ml_five_splits()
