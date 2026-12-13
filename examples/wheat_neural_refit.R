# Source from repository root AFTER selecting a Keras backend in a fresh R session.
# Reuses training-only selected controls from the completed tuning experiment.
# 15 epoch-selection fits + 15 fresh full-training fits; no rrBLUP retraining.
source("R/preprocessing.R")
source("R/models.R")
source("R/experiments.R")

run_wheat_neural_refit <- function(
    baseline_dir = Sys.getenv("WHEAT_BASELINE_DIR", "wheat-ml-five-splits-154985db99316"),
    tuning_dir = Sys.getenv("WHEAT_TUNING_DIR", "wheat-neural-tuned-1549878847c38")) {
  .gp_require("keras3"); .gp_require("BGLR")
  tuning_file <- file.path(tuning_dir, "benchmark.rds")
  tuned <- readRDS(tuning_file)
  seeds <- 123:127; models <- c("dnn", "cnn", "rnn")
  stopifnot(identical(as.integer(tuned$settings$seeds), seeds),
    identical(tuned$settings$encoding, "binary01"), isTRUE(tuned$settings$tune))
  raw <- gp_load_wheat(1L)
  paths <- file.path(baseline_dir, sprintf("split_%02d_seed_%d", 1:5, seeds))
  saved <- lapply(seq_along(seeds), function(i) {
    p <- readRDS(file.path(paths[i], "all_prepared.rds"))
    rr <- readRDS(file.path(paths[i], "rrblup.rds"))
    expected <- gp_prepare(raw$X, raw$y, encoding = "binary01", seed = seeds[i])
    for (field in c("X_train", "X_test", "y_train", "y_test", "markers"))
      stopifnot(identical(p[[field]], expected[[field]]))
    stopifnot(identical(p$split$train_ids, tuned$splits[[i]]$train_ids),
      identical(p$split$test_ids, tuned$splits[[i]]$test_ids),
      identical(rr$predictions$sample, p$split$test_ids),
      isTRUE(all.equal(rr$predictions$observed, as.numeric(p$y_test))))
    for (model in models) {
      t <- tuned$tuning[[paste(i, model, sep = "_")]]
      stopifnot(!is.null(t), identical(t$training_ids, p$split$train_ids))
      .gp_validate_controls(model, t$control)
    }
    list(p = p, rr = rr)
  })
  keras3::clear_session()
  out <- tempfile("wheat-neural-refit-", tmpdir = getwd()); dir.create(out)
  message("Full-training refit results: ", out)
  required <- c(tuning_file, file.path(paths, "all_prepared.rds"), file.path(paths, "rrblup.rds"))
  utils::write.csv(data.frame(file = required, md5 = unname(tools::md5sum(required))),
    file.path(out, "input_checksums.csv"), row.names = FALSE)
  file.copy(c("R/preprocessing.R", "R/models.R", "R/experiments.R",
    "examples/wheat_neural_refit.R"), out)
  saveRDS(list(seeds = seeds, tuning_dir = tuning_dir, baseline_dir = baseline_dir,
    epoch_rule = "Minimum validation MSE epoch (1-based), maximum 100; patience 15",
    learning_rate = "Constant selected learning rate in both selection and refit; no plateau callback",
    note = "Wheat CNN uses column order. One initialization per split/model; no test-based selection."),
    file.path(out, "config.rds"))
  on.exit(writeLines(capture.output(utils::sessionInfo()), file.path(out, "sessionInfo.txt")))
  rows <- list(); predictions <- list(); epoch_rows <- list()
  checkpoint <- function() {
    utils::write.csv(do.call(rbind, rows), file.path(out, "per_split_metrics.csv"), row.names = FALSE)
    utils::write.csv(do.call(rbind, predictions), file.path(out, "test_predictions.csv"), row.names = FALSE)
    if (length(epoch_rows)) utils::write.csv(do.call(rbind, epoch_rows), file.path(out, "selected_epochs.csv"), row.names = FALSE)
  }
  for (i in seq_along(seeds)) {
    p <- saved[[i]]$p; rr <- saved[[i]]$rr
    rows[[length(rows)+1L]] <- cbind(split=i, seed=seeds[i], model="rrblup",
      gp_metrics(rr$predictions$observed, rr$predictions$predicted), status="ok", error="")
    predictions[[length(predictions)+1L]] <- cbind(split=i, seed=seeds[i], model="rrblup", rr$predictions)
    ids <- p$split$train_ids
    # Common training-only epoch selection split for all three models.
    val_ids <- .gp_seed(seeds[i], sample(ids, floor(length(ids)*0.2)))
    fit_ids <- setdiff(ids, val_ids)
    inner <- .gp_prepare_ids(raw$X, raw$y, fit_ids, val_ids, NULL, "binary01",
      "all", list(max_missing=0.2, min_maf=0), seeds[i])
    for (model in models) {
      message(sprintf("Split %d/5: %s; select epochs on %d/%d, refit on %d", i,
        model, length(fit_ids), length(val_ids), length(ids)))
      dir <- file.path(out, sprintf("split_%02d_%s", i, model)); dir.create(dir)
      tryCatch({
        cfg <- utils::modifyList(list(epochs=100L, patience=15L, batch_size=32L,
          learning_rate=0.001, verbose=2L, hidden_units=c(256L,128L,64L,32L),
          dropout=0.1, l2=0.001, lstm_units=64L, cnn_filters=c(32L,16L,8L)),
          tuned$tuning[[paste(i,model,sep="_")]]$control)
        # Explicit training-derived scaling for the epoch-selection holdout.
        center <- colMeans(inner$X_train); scale <- apply(inner$X_train,2,stats::sd)
        a <- sweep(sweep(inner$X_train,2,center,"-"),2,scale,"/")
        b <- sweep(sweep(inner$X_test,2,center,"-"),2,scale,"/")
        ym <- mean(inner$y_train); ys <- stats::sd(inner$y_train)
        stopifnot(is.finite(ys), ys > 0, all(is.finite(a)), all(is.finite(b)))
        keras3::clear_session(); keras3::set_random_seed(seeds[i])
        selector <- .gp_build_network(ncol(a), model, cfg, NULL)
        history <- keras3::fit(selector, a, (as.numeric(inner$y_train)-ym)/ys,
          validation_data=list(b,(as.numeric(inner$y_test)-ym)/ys),
          epochs=100L, batch_size=as.integer(cfg$batch_size), verbose=2L,
          callbacks=list(keras3::callback_early_stopping(monitor="val_loss", patience=15L)))
        h <- as.data.frame(history)
        # as.data.frame(history) is long-format and may pad stopped epochs.
        # Read the actual unpadded metric vector from the history object.
        validation_loss <- as.numeric(unlist(history$metrics$val_loss))
        if (!length(validation_loss) || any(!is.finite(validation_loss)))
          stop("Invalid validation loss history.")
        epochs <- which.min(validation_loss)
        utils::write.csv(h, file.path(dir,"epoch_selection_history.csv"), row.names=FALSE)
        saveRDS(list(fit_ids=fit_ids, validation_ids=val_ids, preprocessing=inner$preprocessor,
          center=center, scale=scale, y_center=ym, y_scale=ys, control=cfg,
          epochs=epochs),file.path(dir,"epoch_selection.rds"))
        rm(selector)
        # Fresh initialization and optimizer; now EVERY outer-training sample is used.
        center <- colMeans(p$X_train); scale <- apply(p$X_train,2,stats::sd)
        a <- sweep(sweep(p$X_train,2,center,"-"),2,scale,"/")
        b <- sweep(sweep(p$X_test,2,center,"-"),2,scale,"/")
        ym <- mean(p$y_train); ys <- stats::sd(p$y_train)
        keras3::clear_session(); keras3::set_random_seed(seeds[i])
        network <- .gp_build_network(ncol(a),model,cfg,NULL)
        final_history <- keras3::fit(network,a,(as.numeric(p$y_train)-ym)/ys,
          epochs=as.integer(epochs),batch_size=as.integer(cfg$batch_size),verbose=2L)
        predicted <- as.numeric(stats::predict(network,b,verbose=0L))*ys+ym
        pred <- data.frame(sample=p$split$test_ids,observed=as.numeric(p$y_test),predicted=predicted)
        metrics <- gp_metrics(pred$observed,pred$predicted)
        keras3::save_model(network,file.path(dir,"model.keras"))
        utils::write.csv(as.data.frame(final_history),file.path(dir,"refit_history.csv"),row.names=FALSE)
        saveRDS(list(model=model,preprocessing=p$preprocessor,markers=p$markers,
          center=center,scale=scale,extra=list(y_center=ym,y_scale=ys),control=cfg,
          split=p$split,epochs=epochs,seed=seeds[i],model_file="model.keras"),file.path(dir,"metadata.rds"))
        rows[[length(rows)+1L]] <- cbind(split=i,seed=seeds[i],model=model,metrics,status="ok",error="")
        predictions[[length(predictions)+1L]] <- cbind(split=i,seed=seeds[i],model=model,pred)
        epoch_rows[[length(epoch_rows)+1L]] <- data.frame(split=i,model=model,epochs=epochs,
          selection_fit_n=length(fit_ids),selection_validation_n=length(val_ids),refit_n=length(ids))
        rm(network)
      }, error=function(e) {
        rows[[length(rows)+1L]] <<- data.frame(split=i,seed=seeds[i],model=model,n=nrow(p$X_test),
          correlation=NA_real_,rmse=NA_real_,mae=NA_real_,status="failed",error=conditionMessage(e))
        writeLines(conditionMessage(e),file.path(dir,"error.txt"))
        message("Failed: ",conditionMessage(e))
      })
      checkpoint()
    }
  }
  per_split <- do.call(rbind,rows)
  summary <- do.call(rbind,lapply(c("rrblup",models),function(model) {
    d<-per_split[per_split$model==model,]; good<-d$status=="ok"
    row<-data.frame(model=model,successful_splits=sum(good),failed_splits=sum(!good))
    for (m in c("correlation","rmse","mae")) {
      v<-d[[m]][good & is.finite(d[[m]])]
      row[[paste0(m,"_mean")]]<-if(length(v)) mean(v) else NA_real_
      row[[paste0(m,"_sd")]]<-if(length(v)>1) stats::sd(v) else NA_real_
    }; row
  }))
  paired <- merge(per_split[per_split$model!="rrblup",],per_split[per_split$model=="rrblup",],
    by=c("split","seed"),suffixes=c("_neural","_rrblup"))
  for(m in c("correlation","rmse","mae")) paired[[paste0(m,"_difference")]] <-
    paired[[paste0(m,"_neural")]]-paired[[paste0(m,"_rrblup")]]
  utils::write.csv(summary,file.path(out,"summary.csv"),row.names=FALSE)
  utils::write.csv(paired,file.path(out,"paired_differences.csv"),row.names=FALSE)
  print(summary,row.names=FALSE)
  invisible(list(summary=summary,per_split=per_split,paired=paired,output_dir=out))
}
wheat_neural_refit <- run_wheat_neural_refit()
