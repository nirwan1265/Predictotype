# Regional external prediction: 868 source training / 194 AtPoly test accessions.
# Nine algorithms, one fixed external test panel. No target-label tuning.
# Start with source("scripts/use_conda_backend.R") in a fresh R session.
source("R/preprocessing.R")
source("R/models.R")
source("R/experiments.R")

# Score only observed outcomes, while retaining predictions for every target.
.external_metrics <- function(observed, predicted) {
  if(length(observed)!=length(predicted) || any(!is.finite(predicted)) || any(is.infinite(observed)))
    stop("Invalid external observations/predictions")
  known <- !is.na(observed)
  if(sum(known)<2L) stop("At least two measured targets are needed for evaluation")
  cbind(n_predicted=length(predicted),gp_metrics(observed[known],predicted[known]),
        bias=mean(predicted[known]-observed[known]))
}

run_atpoly_external_models <- function(
    imputation_dir=Sys.getenv("ATPOLY_IMPUTATION_DIR", paste0(
      "/Users/nirwantandukar/Documents/Research/data/Arabidopsis/1001_Genomes_Data/",
      "atpoly-regional-imputation-20261209-215053")),
    source_phenotypes=Sys.getenv("ARAB1001_SOURCE_PHENOTYPES",paste0(
      "/Users/nirwantandukar/Documents/Research/data/Arabidopsis/1001_Genomes_Data/",
      "1001-ft10-qc-ld-154987b92dd18/matched_FT10.csv")),
    seed=123L, scope="regional", trait="FT10") {
  for(pkg in c("data.table","rrBLUP","glmnet","ranger","xgboost","e1071","keras3","reticulate")) .gp_require(pkg)
  imputation_dir <- normalizePath(imputation_dir,mustWork=TRUE)
  out <- tempfile(paste0("atpoly-",scope,"-external-models-"),tmpdir=dirname(imputation_dir))
  if(!dir.create(out)) stop("Cannot create output directory")
  message("Results directory: ",out)
  on.exit(writeLines(capture.output(sessionInfo()),file.path(out,"sessionInfo.txt")),add=TRUE)
  inputs <- file.path(out,"inputs")
  python <- reticulate::py_config()$python
  args <- c("scripts/prepare_atpoly_external_prediction.py","--imputation",imputation_dir,
    "--source-phenotypes",normalizePath(source_phenotypes,mustWork=TRUE),"--output",inputs,"--min-dr2","0.8","--trait",trait)
  status <- system2(python,shQuote(args))
  if(status!=0) stop("Input preparation failed; no models fitted")
  d <- data.table::fread(file.path(inputs,"genotypes.tsv"),check.names=FALSE,na.strings="NA",
    colClasses=list(character=1))
  ids <- d[[1]];X <- as.matrix(d[,-1,with=FALSE]);rownames(X) <- ids;rm(d)
  ph <- read.csv(file.path(inputs,"phenotypes.csv"),colClasses=c("character","numeric","character"))
  map <- read.csv(file.path(inputs,"map.csv"),colClasses=c("character","character","numeric","character"))
  train <- ph$sample[ph$role=="source_train"];test <- ph$sample[ph$role=="target_test"]
  if(!trait %in% names(ph)) stop("Missing phenotype column: ",trait)
  y <- setNames(ph[[trait]],ph$sample)
  stopifnot(!anyDuplicated(ids),!anyDuplicated(names(y)),identical(ids,ph$sample),
    !length(intersect(train,test)),length(train)>10,length(test)>1,
    all(is.finite(y[train])),!any(is.infinite(y[test])),
    if(trait %in% c("CL","BIO12","D13C","STOMATAL_DENSITY","STOMATAL_SIZE","RAFFINOSE_32C")) sum(is.finite(y[test]))>=2L else all(is.finite(y[test])),
    identical(colnames(X),map$marker))
  # Additional QC and mean imputation learned from phenotype-training accessions only.
  p <- .gp_prepare_ids(X,y,train,test,map,"dosage012","all",
    list(max_missing=0.05,min_maf=0.01),seed)
  # Withhold every target outcome from the model adapter, even measured targets.
  observed_test <- p$y_test
  p$y_test[] <- NA_real_
  rm(X);invisible(gc())
  write.csv(p$preprocessor$qc,file.path(out,"source_training_marker_qc.csv"),row.names=FALSE)
  saveRDS(list(preprocessor=p$preprocessor,markers=p$markers,split=p$split),file.path(out,"preprocessing.rds"))
  models <- c("rrblup","lasso","elastic_net","random_forest","xgboost","svm","dnn","cnn","rnn")
  nn <- list(epochs=100L,patience=15L,batch_size=32L,learning_rate=0.001,verbose=2L)
  controls <- list(rrblup=list(),lasso=list(nfolds=5L),elastic_net=list(alpha=0.5,nfolds=5L),
    random_forest=list(trees=500L),xgboost=list(trees=500L,depth=3L,learning_rate=0.01),
    svm=list(),dnn=nn,cnn=nn,rnn=nn)
  if(trait=="BIO12") {
    cfg <- jsonlite::fromJSON(file.path(dirname(imputation_dir),"settings.json"))
    stopifnot(identical(cfg$selection_arms,"ld"),identical(cfg$cohort$trait,"BIO12"))
    folds <- unlist(cfg$cohort$source_foldid);groups <- unlist(cfg$cohort$source_groups)
    stopifnot(setequal(names(folds),train),setequal(names(groups),train),
              setequal(unique(as.integer(folds)),1:5))
    for(g in unique(groups)) stopifnot(length(unique(folds[names(groups)[groups==g]]))==1L)
    folds <- folds[train];groups <- groups[train]
    validation_ids <- train[folds==1L]
    controls$lasso$foldid <- controls$elastic_net$foldid <- folds
    for(m in c("dnn","cnn","rnn")) controls[[m]]$validation_ids <- validation_ids
    write.csv(data.frame(sample=train,geographic_group=unname(groups),fold=as.integer(folds),
      neural_role=ifelse(train %in% validation_ids,"validation","fitting")),
      file.path(out,"source_geographic_validation.csv"),row.names=FALSE)
    message("BIO12: grouped geographic lambda CV; neural validation uses source fold 1.")
  }
  saveRDS(list(trait=trait,seed=seed,models=models,controls=controls,imputation_dir=imputation_dir,
    design=paste(scope,"exploratory external comparison; no target training/fine-tuning")),file.path(out,"settings.rds"))
  file.copy(c("R/preprocessing.R","R/models.R","R/experiments.R",
    "scripts/prepare_atpoly_external_prediction.py","scripts/arabidopsis_imputation_pilot.py",
    "scripts/arabidopsis_trait_cohort.py",
    "examples/arabidopsis_atpoly_external_models.R"),out)
  baseline <- rep(mean(p$y_train),length(test))
  rows <- list(source_mean=cbind(model="source_mean",n_train=length(train),n_snps=length(p$markers),
    .external_metrics(observed_test,baseline),status="ok",error=""))
  predictions <- list(source_mean=data.frame(model="source_mean",sample=test,observed=as.numeric(observed_test),predicted=baseline))
  message(sprintf("%d source training / %d external test samples; %d SNPs. Nine models, no repeated outer splits.",
    length(train),length(test),length(p$markers)))
  message(sum(is.finite(observed_test))," targets have measured outcomes; others are predicted only.")
  for(model in models) {
    message("Fitting ",model)
    rows[[model]] <- tryCatch({
      if(model %in% c("dnn","cnn","rnn")) keras3::clear_session()
      fit <- gp_fit(p,model,seed,controls[[model]],score=FALSE)
      fit$predictions$observed <- as.numeric(observed_test)
      predictions[[model]] <- cbind(model=model,fit$predictions)
      saveRDS(list(control=fit$control,extra=fit$extra,
        history=if(is.null(fit$history)) NULL else fit$history$metrics),
        file.path(out,paste0(model,"_training_details.rds")))
      metric <- cbind(model=model,n_train=length(train),n_snps=length(p$markers),
        .external_metrics(fit$predictions$observed,fit$predictions$predicted),status="ok",error="")
      rm(fit);metric
    },error=function(e) data.frame(model=model,n_train=length(train),n_snps=length(p$markers),
      n_predicted=length(test),n=sum(is.finite(observed_test)),correlation=NA_real_,rmse=NA_real_,mae=NA_real_,bias=NA_real_,status="failed",error=conditionMessage(e)))
    write.csv(do.call(rbind,rows),file.path(out,"metrics.csv"),row.names=FALSE)
    write.csv(do.call(rbind,predictions),file.path(out,"target_predictions.csv"),row.names=FALSE)
    print(rows[[model]],row.names=FALSE)
    if(model %in% c("dnn","cnn","rnn")) keras3::clear_session()
    invisible(gc())
  }
  summary <- do.call(rbind,rows)
  summary <- summary[order(-summary$correlation,na.last=TRUE),];rownames(summary) <- NULL
  if(trait=="BIO12") {
    geo <- read.csv(cfg$cohort$target_geography,colClasses="character",na.strings=c("NA",""))
    geo <- geo[geo$sample %in% cfg$cohort$evaluation_ids,,drop=FALSE]
    geo <- geo[order(geo$sample),,drop=FALSE]
    stopifnot(!anyNA(geo$rainfall_cell))
    representatives <- geo$sample[!duplicated(geo$rainfall_cell)]
    cell_scores <- lapply(names(predictions),function(m) {
      pr <- predictions[[m]];pr <- pr[match(representatives,pr$sample),,drop=FALSE]
      cbind(model=m,.external_metrics(pr$observed,pr$predicted),status="ok")
    })
    write.csv(do.call(rbind,cell_scores),file.path(out,"one_per_rainfall_cell_metrics.csv"),row.names=FALSE)
    write.csv(data.frame(sample=representatives),file.path(out,"evaluation_cell_representatives.csv"),row.names=FALSE)
  }
  result <- list(summary=summary,predictions=do.call(rbind,predictions),output_dir=out)
  write.csv(summary,file.path(out,"summary.csv"),row.names=FALSE)
  saveRDS(result,file.path(out,"results.rds"))
  print(summary,row.names=FALSE)
  invisible(result)
}
if (!isTRUE(getOption("predictotype.external_define_only",FALSE)))
  atpoly_external_models <- run_atpoly_external_models()
