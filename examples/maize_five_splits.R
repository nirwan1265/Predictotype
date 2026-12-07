# Run from the repository root:
# source("examples/maize_five_splits.R")
# This script DOES run GWAS and model training when you source it.
# Five repeated 80/20 holdouts, NOT five-fold cross-validation.
source("R/preprocessing.R")
source("R/models.R")

run_maize_five_splits <- function(
    data_dir = Sys.getenv("MAIZE_DATA_DIR", unset = "../bioana-testdata/maize_tassel"),
    seeds = c(123L, 124L, 125L, 126L, 127L)) {
  .gp_require("rrBLUP")
  .gp_require("glmnet")
  if (length(seeds) != 5L || anyNA(seeds) || any(!is.finite(seeds)) ||
      any(seeds < 0 | seeds > .Machine$integer.max) ||
      any(seeds != as.integer(seeds)) || anyDuplicated(seeds))
    stop("Supply exactly five distinct nonnegative integer seeds.")

  models <- c("rrblup", "lasso")
  config <- list(trait = "dpoll", seeds = seeds, train_fraction = 0.8,
                 max_missing = 0.2, min_maf = 0.05, p_threshold = 0.05,
                 n_pcs = 3L, models = models, invalid_calls = "drop_marker")
  maize <- gp_read_hapmap(file.path(data_dir, "mdp_genotype.hmp.txt"),
                          invalid_calls = config$invalid_calls)
  y <- gp_read_tassel_traits(file.path(data_dir, "mdp_traits.txt"), config$trait)
  out <- tempfile("maize-five-splits-", tmpdir = getwd())
  if (!dir.create(out)) stop("Could not create output directory.")
  message("Results directory: ", out)
  saveRDS(config, file.path(out, "config.rds"))
  utils::write.csv(maize$import_qc, file.path(out, "hapmap_import_qc.csv"), row.names = FALSE)
  utils::write.csv(data.frame(file = c("mdp_genotype.hmp.txt", "mdp_traits.txt"),
    md5 = unname(tools::md5sum(file.path(data_dir, c("mdp_genotype.hmp.txt", "mdp_traits.txt"))))),
    file.path(out, "input_checksums.csv"), row.names = FALSE)
  # Capture versions even if the user interrupts a later split.
  on.exit(writeLines(capture.output(utils::sessionInfo()),
                     file.path(out, "sessionInfo.txt")), add = TRUE)
  # Preserve the exact functions used, since this working code is not packaged.
  file.copy(c("R/preprocessing.R", "R/models.R"), out)

  metrics <- list()
  predictions <- list()
  for (i in seq_along(seeds)) {
    seed <- seeds[i]
    message(sprintf("\nSplit %d/5 (seed %d): preparing all SNPs", i, seed))
    split_dir <- file.path(out, sprintf("split_%02d_seed_%d", i, seed))
    dir.create(split_dir)
    all_snps <- gp_prepare(maize$X, y, map = maize$map, selection = "all",
      encoding = maize$encoding, seed = seed, train_fraction = config$train_fraction,
      max_missing = config$max_missing, min_maf = config$min_maf)
    stopifnot(!length(intersect(all_snps$split$train_ids, all_snps$split$test_ids)))
    saveRDS(all_snps, file.path(split_dir, "all_prepared.rds"))
    utils::write.csv(all_snps$preprocessor$qc, file.path(split_dir, "training_marker_qc.csv"), row.names = FALSE)
    utils::write.csv(data.frame(
      sample = c(all_snps$split$train_ids, all_snps$split$test_ids),
      set = c(rep("train", length(all_snps$split$train_ids)),
              rep("test", length(all_snps$split$test_ids)))),
      file.path(split_dir, "sample_split.csv"), row.names = FALSE)
    message(sprintf("  %d train / %d test; %d usable SNPs", nrow(all_snps$X_train),
                     nrow(all_snps$X_test), ncol(all_snps$X_train)))

    # Use the same model seed for both selections: LASSO gets identical inner
    # fold IDs because training sample order and sample counts are identical.
    baseline <- gp_compare(all_snps, models, seed = seed)
    saveRDS(baseline, file.path(split_dir, "all_models.rds"))
    all_metrics <- cbind(split = i, seed = seed, selection = "all",
      n_train = nrow(all_snps$X_train), n_snps = ncol(all_snps$X_train), baseline$metrics)
    metrics[[length(metrics) + 1L]] <- all_metrics
    # Checkpoint baseline metrics before the GWAS step.
    utils::write.csv(do.call(rbind, metrics), file.path(out, "per_split_metrics.csv"), row.names = FALSE)

    message("  Running training-only GWAS, then rrBLUP and LASSO")
    attempt <- tryCatch(list(prepared = gp_prepare(maize$X, y, map = maize$map,
      selection = "gwas", encoding = maize$encoding, seed = seed,
      train_fraction = config$train_fraction, max_missing = config$max_missing,
      min_maf = config$min_maf, p_threshold = config$p_threshold, n_pcs = config$n_pcs),
      error = NULL), error = function(e) list(prepared = NULL, error = conditionMessage(e)))
    filtered <- NULL
    if (is.null(attempt$error)) {
      selected <- attempt$prepared
      stopifnot(identical(all_snps$split, selected$split),
                identical(all_snps$y_train, selected$y_train),
                identical(all_snps$y_test, selected$y_test),
                identical(all_snps$preprocessor, selected$preprocessor))
      saveRDS(selected, file.path(split_dir, "gwas_prepared.rds"))
      utils::write.csv(selected$gwas$scores, file.path(split_dir, "training_gwas.csv"), row.names = FALSE)
      utils::write.csv(selected$map, file.path(split_dir, "selected_markers.csv"), row.names = FALSE)
      filtered <- gp_compare(selected, models, seed = seed)
      saveRDS(filtered, file.path(split_dir, "gwas_models.rds"))
      if (!is.null(baseline$fits$lasso) && !is.null(filtered$fits$lasso))
        stopifnot(identical(baseline$fits$lasso$extra$inner_foldid,
                            filtered$fits$lasso$extra$inner_foldid))
      selected_metrics <- cbind(split = i, seed = seed, selection = "gwas",
        n_train = nrow(selected$X_train), n_snps = ncol(selected$X_train), filtered$metrics)
    } else {
      # No retry, no threshold adjustment, no all-SNP fallback disguised as GWAS.
      message("  GWAS preparation failed: ", attempt$error)
      writeLines(attempt$error, file.path(split_dir, "gwas_error.txt"))
      selected_metrics <- data.frame(split = i, seed = seed, selection = "gwas",
        n_train = nrow(all_snps$X_train), n_snps = NA_integer_, model = models,
        n = nrow(all_snps$X_test), correlation = NA_real_, rmse = NA_real_,
        mae = NA_real_, status = "failed", error = attempt$error)
    }
    metrics[[length(metrics) + 1L]] <- selected_metrics
    for (selection in c("all", "gwas")) {
      comparison <- if (selection == "all") baseline else filtered
      if (is.null(comparison)) next
      for (model in models) {
        fit <- comparison$fits[[model]]
        if (!is.null(fit)) predictions[[length(predictions) + 1L]] <-
          cbind(split = i, seed = seed, selection = selection, model = model, fit$predictions)
      }
    }
    utils::write.csv(do.call(rbind, metrics), file.path(out, "per_split_metrics.csv"), row.names = FALSE)
    if (length(predictions)) utils::write.csv(do.call(rbind, predictions),
      file.path(out, "test_predictions.csv"), row.names = FALSE)
    print(rbind(all_metrics, selected_metrics), row.names = FALSE)
  }

  per_split <- do.call(rbind, metrics)
  # Summary explicitly reports success and finite-metric counts; failed fits
  # cannot quietly become zero accuracy. SD describes variation across splits.
  describe <- function(x) {
    x <- x[is.finite(x)]
    c(n = length(x), mean = if (length(x)) mean(x) else NA_real_,
      sd = if (length(x) > 1L) stats::sd(x) else NA_real_)
  }
  summary_rows <- list()
  for (selection in c("all", "gwas")) for (model in models) {
    d <- per_split[per_split$selection == selection & per_split$model == model, ]
    row <- data.frame(selection = selection, model = model,
                       successful_splits = sum(d$status == "ok"), failed_splits = sum(d$status != "ok"))
    for (metric in c("correlation", "rmse", "mae", "n_snps")) {
      values <- describe(d[[metric]][d$status == "ok"])
      for (stat in names(values)) row[[paste(metric, stat, sep = "_")]] <- unname(values[stat])
    }
    summary_rows[[length(summary_rows) + 1L]] <- row
  }
  summary <- do.call(rbind, summary_rows)
  utils::write.csv(summary, file.path(out, "summary.csv"), row.names = FALSE)

  # Matched differences are more useful than unpaired averages if any fit failed.
  a <- per_split[per_split$selection == "all", ]
  g <- per_split[per_split$selection == "gwas", ]
  paired <- merge(a, g, by = c("split", "seed", "model"), suffixes = c("_all", "_gwas"))
  paired$both_ok <- paired$status_all == "ok" & paired$status_gwas == "ok"
  for (metric in c("correlation", "rmse", "mae")) {
    delta <- paired[[paste0(metric, "_gwas")]] - paired[[paste0(metric, "_all")]]
    paired[[paste0(metric, "_gwas_minus_all")]] <- ifelse(paired$both_ok, delta, NA_real_)
  }
  utils::write.csv(paired, file.path(out, "paired_differences.csv"), row.names = FALSE)
  message("\nFive-split summary (SD is descriptive, not a confidence interval):")
  print(summary, row.names = FALSE)
  message("Saved results to ", out)
  invisible(list(output_dir = out, per_split = per_split, summary = summary, paired = paired))
}

maize_five_splits <- run_maize_five_splits()
