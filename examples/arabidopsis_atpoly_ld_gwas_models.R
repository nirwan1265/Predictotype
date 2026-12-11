# Two pre-specified SNP-selection arms, nine models each, same external test set.
# First run the selection and export Python scripts. No GWAS is launched here.
local({
  prior <- getOption("predictotype.external_define_only")
  options(predictotype.external_define_only=TRUE)
  on.exit(options(predictotype.external_define_only=prior))
  sys.source("examples/arabidopsis_atpoly_external_models.R",envir=.GlobalEnv)
})

run_atpoly_ld_gwas_models <- function(selection_dir=Sys.getenv("ATPOLY_SELECTION_DIR",paste0(
  "/Users/nirwantandukar/Documents/Research/data/Arabidopsis/1001_Genomes_Data/atpoly-ld-gwas-rrblup-comparison"))) {
  .gp_require("jsonlite")
  selection_dir <- normalizePath(selection_dir,mustWork=TRUE)
  cfg <- jsonlite::fromJSON(file.path(selection_dir,"settings.json"))
  trait <- if(is.null(cfg$trait)) "FT10" else cfg$trait
  counts <- jsonlite::fromJSON(file.path(selection_dir,"selection_summary.json"))
  train <- read.csv(file.path(selection_dir,"source_training_phenotypes.csv"),colClasses=c("character","numeric"))
  stopifnot(setequal(train$sample,cfg$train_ids),!anyDuplicated(train$sample))
  current <- read.csv(cfg$source_phenotypes,colClasses="character")
  current_y <- as.numeric(current[[trait]][match(train$sample,current$IID)])
  if(any(!is.finite(current_y)) || !isTRUE(all.equal(current_y,train[[trait]],tolerance=1e-12)))
    stop("Source phenotypes differ from the GWAS training labels")
  # Both arms fixed before target-label evaluation. No fallback to another p cutoff.
  arms <- c("ld","gwas")
  required <- c(counts$ld_pruned_snps,counts$gwas_selected_snps)>0
  for(i in which(required)) {
    if(!file.exists(file.path(selection_dir,paste0(arms[i],"_panel"),"export_complete.json")))
      stop("Export the selected panels first: scripts/export_arabidopsis_ld_gwas_panels.py")
  }
  out <- tempfile("model-comparison-",tmpdir=selection_dir);dir.create(out)
  metrics <- predictions <- list();results <- list()
  for(i in seq_along(arms)) {
    arm <- arms[i]
    if(!required[i]) {
      writeLines("No SNPs selected; arm unavailable. Threshold unchanged.",file.path(out,paste0(arm,"_unavailable.txt")))
      next
    }
    results[[arm]] <- run_atpoly_external_models(
      imputation_dir=file.path(selection_dir,paste0(arm,"_panel")),
      source_phenotypes=cfg$source_phenotypes,seed=123L,trait=trait,
      scope=paste0(if(trait=="FT10") "" else paste0(tolower(trait),"-"),"genomewide-",arm))
    # Additional guard against accidentally evaluating different target panels.
    pred <- results[[arm]]$predictions
    stopifnot(setequal(unique(pred$sample),cfg$target_ids))
    if(length(predictions)) {
      prior <- predictions[[1]];a <- prior[prior$model=="source_mean",c("sample","observed")]
      b <- pred[pred$model=="source_mean",c("sample","observed")]
      stopifnot(isTRUE(all.equal(a[order(a$sample),],b[order(b$sample),],check.attributes=FALSE)))
    }
    metrics[[arm]] <- cbind(selection=arm,results[[arm]]$summary)
    predictions[[arm]] <- cbind(selection=arm,pred)
    write.csv(do.call(rbind,metrics),file.path(out,"comparison.csv"),row.names=FALSE)
    write.csv(do.call(rbind,predictions),file.path(out,"target_predictions.csv"),row.names=FALSE)
    invisible(gc())
  }
  combined <- do.call(rbind,metrics)
  result <- list(summary=combined,runs=lapply(results,function(x)x$output_dir),output_dir=out)
  saveRDS(result,file.path(out,"comparison.rds"))
  file.copy("examples/arabidopsis_atpoly_ld_gwas_models.R",out)
  print(combined,row.names=FALSE)
  invisible(result)
}
if(!isTRUE(getOption("predictotype.selection_define_only",FALSE)))
  atpoly_ld_gwas <- run_atpoly_ld_gwas_models()
