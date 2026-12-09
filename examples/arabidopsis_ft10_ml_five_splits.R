# Run from repository root. Fits 25 classical models; no neural/rrBLUP refits.
source("R/preprocessing.R")
source("R/models.R")
source("R/experiments.R")

run_arabidopsis_ft10_ml <- function(
    data_dir = Sys.getenv("ATPOLY_DATA_DIR", path.expand("~/Downloads/predictotype-atpoly-ft10-10k")),
    baseline_dir = Sys.getenv("ATPOLY_BASELINE_DIR", "arabidopsis-ft10-five-splits-154984f324167")) {
  for (pkg in c("glmnet","ranger","xgboost","e1071")) .gp_require(pkg)
  baseline <- readRDS(file.path(baseline_dir,"benchmark.rds"))
  checksum <- utils::read.csv(file.path(baseline_dir,"input_checksums.csv"))
  required <- c("genotypes.tsv","phenotypes.tsv","map.tsv","import.json")
  old <- checksum$md5[match(required,basename(checksum$file))]
  current <- unname(tools::md5sum(file.path(data_dir,required)))
  if(anyNA(old) || anyNA(current) || !identical(old,current))
    stop("Input files differ from the original FT10 run; do not combine these comparisons.")
  X <- as.matrix(utils::read.delim(file.path(data_dir,"genotypes.tsv"),row.names=1,
    check.names=FALSE,na.strings="NA"))
  d <- utils::read.delim(file.path(data_dir,"phenotypes.tsv"),colClasses=c("character","numeric"))
  y <- stats::setNames(d$FT10,d$sample)
  map <- utils::read.delim(file.path(data_dir,"map.tsv"),colClasses=c("character","character","numeric","character"))
  seeds <- 123:127
  stopifnot(identical(as.integer(baseline$settings$seeds),seeds),
    identical(baseline$settings$encoding,"dosage012"),baseline$settings$selection=="all",
    isTRUE(all.equal(baseline$settings$preprocessing,list(max_missing=0.2,min_maf=0.05))))
  for(i in seq_along(seeds)) {
    p <- gp_prepare(X,y,map=map,seed=seeds[i],max_missing=0.2,min_maf=0.05)
    stopifnot(identical(p$split$train_ids,baseline$splits[[i]]$train_ids),
      identical(p$split$test_ids,baseline$splits[[i]]$test_ids))
    pred <- baseline$predictions[baseline$predictions$split==i & baseline$predictions$model=="rrblup",]
    stopifnot(identical(pred$sample,p$split$test_ids),
      isTRUE(all.equal(pred$observed,as.numeric(p$y_test))))
  }
  models <- c("lasso","elastic_net","random_forest","xgboost","svm")
  controls <- list(lasso=list(nfolds=5L),elastic_net=list(alpha=0.5,nfolds=5L),
    random_forest=list(trees=500L),
    xgboost=list(trees=500L,depth=3L,learning_rate=0.01),svm=list())
  out <- tempfile("arabidopsis-ft10-ml-five-splits-",tmpdir=getwd())
  message("Starting 25 classical fits. Results: ",out)
  result <- gp_benchmark(X,y,map=map,encoding="dosage012",models=models,seeds=seeds,
    preprocessing=list(max_missing=0.2,min_maf=0.05),controls=controls,tune=FALSE,output_dir=out)
  result$combined_summary <- rbind(baseline$summary,result$summary)
  result$combined_summary <- result$combined_summary[order(-result$combined_summary$correlation_mean),]
  result$combined_per_split <- rbind(baseline$per_split,result$per_split)
  result$combined_predictions <- rbind(baseline$predictions,result$predictions)
  for(name in c("combined_summary","combined_per_split","combined_predictions"))
    utils::write.csv(result[[name]],file.path(out,paste0(name,".csv")),row.names=FALSE)
  rr <- baseline$per_split[baseline$per_split$model=="rrblup",]
  candidates <- result$combined_per_split[result$combined_per_split$model!="rrblup",]
  paired <- merge(candidates,rr,by=c("split","seed"),suffixes=c("_candidate","_rrblup"))
  for(metric in c("correlation","rmse","mae")) paired[[paste0(metric,"_difference")]] <-
    paired[[paste0(metric,"_candidate")]]-paired[[paste0(metric,"_rrblup")]]
  utils::write.csv(paired,file.path(out,"paired_vs_rrblup.csv"),row.names=FALSE)
  file.copy(file.path(baseline_dir,"input_checksums.csv"),file.path(out,"input_checksums.csv"))
  saveRDS(list(baseline_dir=normalizePath(baseline_dir),
    baseline_md5=unname(tools::md5sum(file.path(baseline_dir,"benchmark.rds")))),file.path(out,"baseline_provenance.rds"))
  file.copy(c("R/preprocessing.R","R/models.R","R/experiments.R",
    "examples/arabidopsis_ft10_ml_five_splits.R"),out)
  result$output_dir <- out
  saveRDS(result,file.path(out,"combined_results.rds"))
  print(result$combined_summary,row.names=FALSE)
  invisible(result)
}
arabidopsis_ft10_ml <- run_arabidopsis_ft10_ml()
