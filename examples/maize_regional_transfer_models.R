# Regional, transductive Ames -> Goodman PH comparison. No GWAS or LD pruning.
# Fresh R session: source("scripts/use_conda_backend.R") first.
source("R/preprocessing.R")
source("R/models.R")
source("R/experiments.R")

run_maize_regional_transfer <- function(
  imputation_dir=Sys.getenv("MAIZE_IMPUTATION_DIR",file.path(path.expand("~"),
    "Documents/Research/data/Maize/Ames_Goodman/maize-ames-imputation-20261211-110328")),
  audit_dir=Sys.getenv("MAIZE_SAMPLE_AUDIT",file.path(path.expand("~"),
    "Documents/Research/data/Maize/Ames_Goodman/sample-matching-20261211-094453")),
  concordance_dir=Sys.getenv("MAIZE_CONCORDANCE_DIR",file.path(path.expand("~"),
    "Documents/Research/data/Maize/Ames_Goodman/concordance-20261211-094936")),
  min_dr2=0.8, seed=123L) {
  for(pkg in c("data.table","jsonlite","rrBLUP","glmnet","ranger","xgboost","e1071","keras3","reticulate")) .gp_require(pkg)
  imputation_dir <- normalizePath(imputation_dir,mustWork=TRUE)
  out <- tempfile("maize-regional-transfer-",tmpdir=dirname(imputation_dir))
  if(!dir.create(out)) stop("Cannot create results directory")
  message("Results directory: ",out)
  on.exit(writeLines(capture.output(sessionInfo()),file.path(out,"sessionInfo.txt")),add=TRUE)
  args <- c("scripts/prepare_maize_regional_prediction.py","--imputation",imputation_dir,
    "--audit",normalizePath(audit_dir,mustWork=TRUE),"--concordance",normalizePath(concordance_dir,mustWork=TRUE),
    "--output",file.path(out,"inputs"),"--min-dr2",as.character(min_dr2))
  if(system2(reticulate::py_config()$python,shQuote(args))!=0) stop("Panel preparation failed; no models fitted")
  inputs <- file.path(out,"inputs")
  manifest <- jsonlite::fromJSON(file.path(inputs,"export_complete.json"))
  stopifnot(identical(manifest$design,"regional_transductive_Ames_to_Goodman"),identical(manifest$trait,"PH"))
  d <- data.table::fread(file.path(inputs,"genotypes.tsv"),check.names=FALSE,na.strings="NA",colClasses=list(character=1))
  ids <- d[[1]]; X <- as.matrix(d[,-1,with=FALSE]); rownames(X) <- ids; rm(d)
  ph <- read.csv(file.path(inputs,"phenotypes.csv"),stringsAsFactors=FALSE)
  map <- read.csv(file.path(inputs,"map.csv"),stringsAsFactors=FALSE)
  train <- ph$sample[ph$role=="source_train"]; test <- ph$sample[ph$role=="target_test"]
  y <- setNames(ph$PH,ph$sample)
  stopifnot(identical(ids,ph$sample),!anyDuplicated(ids),!length(intersect(train,test)),
    identical(colnames(X),map$marker),all(is.finite(y)),length(train)>10,length(test)>1)
  observed <- y[test]
  # Withhold Goodman PH before preparation as well as before fitting.
  y[test] <- NA_real_
  p <- .gp_prepare_ids(X,y,train,test,map,"dosage012","all",list(max_missing=0.05,min_maf=0.01),seed)
  rm(X); invisible(gc())
  stopifnot(all(is.na(p$y_test)),identical(names(observed),rownames(p$X_test)))
  write.csv(p$preprocessor$qc,file.path(out,"source_marker_qc.csv"),row.names=FALSE)
  saveRDS(list(preprocessor=p$preprocessor,markers=p$markers,split=p$split),file.path(out,"preprocessing.rds"))
  models <- c("rrblup","lasso","elastic_net","random_forest","xgboost","svm","dnn","cnn","rnn")
  nn <- list(epochs=100L,patience=15L,batch_size=32L,learning_rate=0.001,verbose=2L)
  controls <- list(rrblup=list(),lasso=list(nfolds=5L),elastic_net=list(alpha=0.5,nfolds=5L),
    random_forest=list(trees=500L),xgboost=list(trees=500L,depth=3L,learning_rate=0.01),
    svm=list(),dnn=nn,cnn=nn,rnn=nn)
  saveRDS(list(manifest=manifest,models=models,controls=controls,seed=seed),file.path(out,"settings.rds"))
  score <- function(model,pred) {
    cbind(model=model,n_train=length(train),n_snps=length(p$markers),gp_metrics(as.numeric(observed),pred),
      bias=mean(pred-as.numeric(observed)),status="ok",error="")
  }
  baseline <- rep(mean(p$y_train),length(test))
  metrics <- list(source_mean=score("source_mean",baseline))
  predictions <- list(source_mean=data.frame(model="source_mean",sample=test,observed=as.numeric(observed),predicted=baseline))
  checkpoint <- function() {
    write.csv(do.call(rbind,metrics),file.path(out,"metrics.csv"),row.names=FALSE)
    write.csv(do.call(rbind,predictions),file.path(out,"target_predictions.csv"),row.names=FALSE)
  }
  checkpoint()
  message(sprintf("%d Ames training / %d Goodman evaluation; %d regional SNPs. Transductive: all evaluation genotypes were imputation references.",length(train),length(test),length(p$markers)))
  for(model in models) {
    message("Fitting ",model)
    metrics[[model]] <- tryCatch({
      if(model %in% c("dnn","cnn","rnn")) keras3::clear_session()
      fit <- gp_fit(p,model,seed,controls[[model]],score=FALSE)
      stopifnot(identical(as.character(fit$predictions$sample),test))
      pred <- as.numeric(fit$predictions$predicted)
      result <- score(model,pred)
      predictions[[model]] <- data.frame(model=model,sample=test,observed=as.numeric(observed),predicted=pred)
      saveRDS(list(control=fit$control,extra=fit$extra,history=if(is.null(fit$history)) NULL else fit$history$metrics),
        file.path(out,paste0(model,"_training_details.rds")))
      rm(fit); result
    },error=function(e) data.frame(model=model,n_train=length(train),n_snps=length(p$markers),n=length(test),
      correlation=NA_real_,rmse=NA_real_,mae=NA_real_,bias=NA_real_,status="failed",error=conditionMessage(e)))
    checkpoint(); print(metrics[[model]],row.names=FALSE)
    if(model %in% c("dnn","cnn","rnn")) keras3::clear_session()
    invisible(gc())
  }
  summary <- do.call(rbind,metrics);summary <- summary[order(-summary$correlation,na.last=TRUE),];rownames(summary)<-NULL
  result <- list(summary=summary,predictions=do.call(rbind,predictions),output_dir=out,design=manifest$design)
  write.csv(summary,file.path(out,"summary.csv"),row.names=FALSE)
  saveRDS(result,file.path(out,"results.rds"))
  file.copy(c("examples/maize_regional_transfer_models.R","scripts/prepare_maize_regional_prediction.py",
    "R/preprocessing.R","R/models.R","R/experiments.R"),out)
  print(summary,row.names=FALSE)
  invisible(result)
}
if(!isTRUE(getOption("predictotype.maize_transfer_define_only",FALSE)))
  maize_regional_transfer <- run_maize_regional_transfer()
