# Source-trained lipid predictions only. Landrace outcomes are unavailable.
args <- commandArgs(TRUE)
stopifnot(length(args)>=2L)
action <- args[1]; root <- normalizePath(args[2],mustWork=TRUE)
source(file.path(root,"code/R/preprocessing.R"))
source(file.path(root,"code/R/models.R"))
json <- function(p) jsonlite::fromJSON(p,simplifyVector=TRUE)
write_json <- function(x,p) jsonlite::write_json(x,p,pretty=TRUE,auto_unbox=TRUE,na="null")
tasks <- read.csv(file.path(root,"model_tasks.csv"),stringsAsFactors=FALSE)
conditions <- c("CTL","LIN")

read_matrix <- function(path,ids,markers) {
  n <- as.double(length(ids))*length(markers)
  stopifnot(file.size(path)==4*n,n<.Machine$integer.max)
  con <- file(path,"rb");on.exit(close(con))
  x <- readBin(con,"numeric",n=n,size=4,endian="little")
  stopifnot(length(x)==n)
  matrix(x,nrow=length(ids),dimnames=list(ids,markers))
}

prepare <- function(condition) {
  ready <- json(file.path(root,"panels_ready.json"))
  ids <- json(file.path(root,paste0(condition,"_samples.json")))
  target <- json(file.path(root,"target_samples.json"))
  stopifnot(!anyDuplicated(ids),!anyDuplicated(target),!length(intersect(ids,target)))
  allmap <- list(); train <- list(); test <- list()
  for (c in 1:10) {
    out <- file.path(root,"panels",condition,sprintf("Chr%02d",c))
    done <- json(file.path(out,"complete.json"))
    stopifnot(identical(done$signature,ready$signature),done$n_train==length(ids),done$n_target==length(target))
    map <- read.csv(file.path(out,"markers.csv"),stringsAsFactors=FALSE)
    stopifnot(nrow(map)==done$ld_retained)
    allmap[[c]] <- map
    train[[c]] <- read_matrix(file.path(out,"source.f32"),ids,map$marker)
    test[[c]] <- read_matrix(file.path(out,"target.f32"),target,map$marker)
  }
  map <- do.call(rbind,allmap);X <- do.call(cbind,train);T <- do.call(cbind,test)
  rm(train,test);invisible(gc())
  stopifnot(!anyDuplicated(map$marker),identical(map$marker,colnames(X)),identical(colnames(X),colnames(T)))
  pp <- gp_fit_preprocessor(X,"dosage012",max_missing=.05,min_maf=.01)
  X <- gp_apply_preprocessor(X,pp);T <- gp_apply_preprocessor(T,pp)
  # All class outcomes use the same complete condition-specific source cohort.
  stopifnot(identical(colnames(X),pp$markers),identical(colnames(T),pp$markers),all(is.finite(X)),all(is.finite(T)))
  map <- map[match(pp$markers,map$marker),,drop=FALSE]
  list(X_train=X,X_test=T,map=map,markers=pp$markers,preprocessor=pp,
       split=list(train_ids=ids,test_ids=target),gwas=NULL)
}

worker <- function(task) {
  w <- tasks[match(task,tasks$task),,drop=FALSE];stopifnot(nrow(w)==1L,!anyNA(w))
  out <- file.path(root,"results",w$condition,w$trait,w$model)
  dir.create(out,recursive=TRUE,showWarnings=FALSE)
  sig <- tools::md5sum(c(file.path(root,"manifest.json"),file.path(root,"panels_ready.json")))
  if(file.exists(file.path(out,"complete.rds"))) {
    check <- readRDS(file.path(out,"complete.rds"))
    stopifnot(identical(check$signature,sig),identical(check$predictions_md5,tools::md5sum(file.path(out,"predictions.csv"))))
    return(invisible(NULL))
  }
  tryCatch({
    p <- prepare(w$condition)
    ph <- read.csv(file.path(root,paste0(w$condition,"_phenotypes.csv")),colClasses=c(sample="character"),check.names=FALSE)
    stopifnot(identical(ph$sample,p$split$train_ids),all(is.finite(ph[[w$trait]])),sd(ph[[w$trait]])>0)
    p$y_train <- setNames(ph[[w$trait]],ph$sample)
    p$y_test <- setNames(rep(NA_real_,length(p$split$test_ids)),p$split$test_ids)
    control <- if(w$model %in% c("dnn","cnn","rnn")) list(epochs=100L,patience=15L,batch_size=32L,learning_rate=.001,verbose=0L) else list()
    start <- proc.time()
    fit <- gp_fit(p,w$model,seed=123L,control=control,score=FALSE)
    elapsed <- unname((proc.time()-start)["elapsed"])
    pr <- fit$predictions
    stopifnot(identical(pr$sample,p$split$test_ids),all(is.na(pr$observed)),all(is.finite(pr$predicted)))
    pr <- cbind(condition=w$condition,trait=w$trait,model=w$model,pr)
    write.csv(pr,file.path(out,"predictions.csv"),row.names=FALSE)
    if(w$model %in% c("dnn","cnn","rnn")) {
      keras3::save_model(fit$fit,file.path(out,"model.keras"));fit$fit <- NULL
    }
    fit$train_predicted <- NULL
    saveRDS(fit,file.path(out,"fit.rds"))
    summary <- data.frame(condition=w$condition,trait=w$trait,model=w$model,
      n_train=length(p$y_train),n_predicted=nrow(pr),n_snps=ncol(p$X_train),
      source_mean=mean(p$y_train),predicted_mean=mean(pr$predicted),predicted_sd=sd(pr$predicted),
      predicted_min=min(pr$predicted),predicted_max=max(pr$predicted),fit_seconds=elapsed,
      scale="log10(sum of shared lipid species intensities + 1)",status="ok")
    write.csv(summary,file.path(out,"summary.csv"),row.names=FALSE)
    write_json(list(control=fit$control,extra=fit$extra,target_labels_used=FALSE,
      target_accuracy_available=FALSE,session=capture.output(sessionInfo())),file.path(out,"details.json"))
    saveRDS(list(signature=sig,predictions_md5=tools::md5sum(file.path(out,"predictions.csv"))),file.path(out,"complete.rds"))
    if(file.exists(file.path(out,"failure.json"))) unlink(file.path(out,"failure.json"))
    print(summary)
  },error=function(e) {
    write_json(list(condition=w$condition,trait=w$trait,model=w$model,error=conditionMessage(e)),file.path(out,"failure.json"))
    stop(e)
  })
}

report <- function() {
  summary <- list();predictions <- list();missing <- list()
  for(i in seq_len(nrow(tasks))) {
    w <- tasks[i,];out <- file.path(root,"results",w$condition,w$trait,w$model)
    if(!file.exists(file.path(out,"complete.rds"))) {
      reason <- if(file.exists(file.path(out,"failure.json"))) json(file.path(out,"failure.json"))$error else "No completion checkpoint"
      missing[[length(missing)+1L]] <- cbind(w,error=reason);next
    }
    summary[[length(summary)+1L]] <- read.csv(file.path(out,"summary.csv"))
    predictions[[length(predictions)+1L]] <- read.csv(file.path(out,"predictions.csv"),colClasses=c(sample="character"))
  }
  if(length(summary)) write.csv(do.call(rbind,summary),file.path(root,"prediction_summary.csv"),row.names=FALSE)
  if(length(predictions)) write.csv(do.call(rbind,predictions),file.path(root,"all_landrace_predictions.csv"),row.names=FALSE)
  if(length(missing)) write.csv(do.call(rbind,missing),file.path(root,"failed_or_missing_tasks.csv"),row.names=FALSE)
  write_json(list(requested=nrow(tasks),successful=length(summary),failed_or_missing=length(missing),
    complete=length(summary)==nrow(tasks),target_accuracy_available=FALSE,
    note="Separate trial-conditioned scores, not measured lipids or causal management responses; no GWAS run"),file.path(root,"prediction_status.json"))
}

switch(action,worker=worker(as.integer(args[3])),report=report(),stop("Unknown action"))
