# Frozen multi-trait Ames transfer and score-GWAS batch. No target labels in fits.
source("R/preprocessing.R")
source("R/models.R")
source("scripts/read_maize_panel.R")
source("scripts/arabidopsis_rrblup_gwas.R")
args <- commandArgs(TRUE)
action <- args[1]
task <- if(length(args)>1) as.integer(args[2]) else NA_integer_
models <- c("rrblup","lasso","elastic_net","random_forest","xgboost","svm","dnn","cnn","rnn")
catalog <- read.csv("trait_inputs/traits.csv",stringsAsFactors=FALSE)
experiments <- read.csv("trait_inputs/experiments.csv",stringsAsFactors=FALSE)
workers <- read.csv("trait_inputs/workers.csv",stringsAsFactors=FALSE)
root <- "trait_batch_v1"
experiment_path <- function(e) file.path(root,e$trait,e$target)
write_json <- function(x,path) jsonlite::write_json(x,path,auto_unbox=TRUE,pretty=TRUE,na="null")

prepare_trait <- function(e) {
  out <- experiment_path(e);dir.create(out,recursive=TRUE,showWarnings=FALSE)
  spec <- catalog[match(e$trait,catalog$trait),]
  sig <- tools::md5sum(c(spec$source_file,"trait_inputs/traits.csv","trait_inputs/genotype_checksums.txt",
    "scripts/maize_new_target_traits.R","R/models.R","R/preprocessing.R"))
  stopifnot(!anyNA(sig))
  if(file.exists(file.path(out,"prepare_complete.rds"))) {
    stopifnot(identical(readRDS(file.path(out,"prepare_complete.rds")),sig));return(invisible(NULL))
  }
  panel <- read_maize_panel("../maize-panel-417")
  labels <- read.csv(spec$source_file,colClasses=c(sample="character"))
  stopifnot(nrow(labels)==spec$n_train,!anyDuplicated(labels$sample),all(is.finite(labels$value)),sd(labels$value)>0)
  train <- match(labels$sample,panel$samples$sample)
  stopifnot(!anyNA(train),all(panel$samples$panel[train]=="Ames"))
  target <- file.path("genomewide",e$target)
  markers <- read.csv(file.path(target,"markers.csv"),stringsAsFactors=FALSE)
  raw_ids <- as.character(jsonlite::fromJSON(file.path(target,"samples.json")))
  ids <- raw_ids
  if(e$target=="nam") {
    meta <- read.csv("audit/nam_samples.csv",colClasses=c(sample="character",family="character"))
    stopifnot(setequal(meta$sample,raw_ids),!anyDuplicated(meta$sample))
    meta <- meta[match(raw_ids,meta$sample),]
    ids <- raw_ids[meta$population!="IBM"]
    stopifnot(length(ids)==3847)
  } else stopifnot(length(ids)==3539)
  stopifnot(!length(intersect(ids,labels$sample)))
  index <- as.integer(markers$source_index)+1L
  stopifnot(!anyDuplicated(index),identical(markers$marker,panel$markers$marker[index]))
  X <- panel$X[train,index,drop=FALSE]
  map <- panel$markers[index,];rm(panel);invisible(gc())
  stopifnot(all(is.finite(X)))
  freq <- colMeans(X)/2;variance <- apply(X,2,var)
  keep <- is.finite(variance)&variance>1e-12&pmin(freq,1-freq)>=.01
  write.csv(data.frame(marker=map$marker,source_maf=pmin(freq,1-freq),kept=keep),
    file.path(out,"source_marker_qc.csv"),row.names=FALSE)
  stopifnot(sum(keep)>1000)
  bin <- file.path(target,"matrix.f32")
  stopifnot(file.size(bin)==4*length(raw_ids)*nrow(markers))
  con <- file(bin,"rb");v <- readBin(con,"numeric",n=as.double(length(raw_ids))*nrow(markers),size=4,endian="little");close(con)
  dim(v) <- c(length(raw_ids),nrow(markers));dimnames(v) <- list(raw_ids,markers$marker)
  p <- list(X_train=X[,keep,drop=FALSE],X_test=v[ids,keep,drop=FALSE],
    y_train=setNames(labels$value,labels$sample),y_test=setNames(rep(NA_real_,length(ids)),ids),
    map=map[keep,],markers=map$marker[keep],split=list(train_ids=labels$sample,test_ids=ids))
  rm(X,v);invisible(gc())
  stopifnot(!any(is.infinite(p$X_test)),all(p$X_test[is.finite(p$X_test)]>=0 & p$X_test[is.finite(p$X_test)]<=2))
  saveRDS(p,file.path(out,"prepared.rds"),compress=FALSE)
  write.csv(p$map,file.path(out,"markers.csv"),row.names=FALSE)
  design <- list(trait=e$trait,label=spec$label,target=e$target,units=spec$units,
    n_train=nrow(p$X_train),n_predicted=length(ids),prediction_markers=ncol(p$X_train),source=spec$source_url,
    source_selection="MAF >=0.01 and variance re-estimated using this trait's source labels; frozen source-LD candidates",
    target_selection="Completed DR2>=0.8, missingness<=0.05 target-compatible panel; no new imputation",
    target_labels_in_fit=FALSE,source_signature=unname(sig))
  write_json(design,file.path(out,"design.json"))
  # Shared target genotype design is prepared before any model predictions exist.
  G <- p$X_test;map <- p$map;rm(p);invisible(gc())
  freq <- colMeans(G,na.rm=TRUE)/2;variance <- apply(G,2,var,na.rm=TRUE);miss <- colMeans(is.na(G))
  scan_keep <- is.finite(variance)&variance>1e-12&is.finite(freq)&pmin(freq,1-freq)>=.01&miss<=.05
  gwas <- file.path(out,"gwas");dir.create(gwas,showWarnings=FALSE)
  write.csv(data.frame(marker=map$marker,maf=pmin(freq,1-freq),missing=miss,kept=scan_keep),
    file.path(gwas,"marker_qc.csv"),row.names=FALSE)
  G <- G[,scan_keep,drop=FALSE];map <- map[scan_keep,]
  z <- center_observed(G);K <- tcrossprod(z$Z)/sum(2*z$p*(1-z$p));rm(z,G);invisible(gc())
  eig <- eigen(K,symmetric=TRUE)
  fixed <- cbind(intercept=1,PC1=eig$vectors[,1],PC2=eig$vectors[,2],PC3=eig$vectors[,3]);rm(eig)
  if(e$target=="nam") {
    meta <- meta[match(ids,meta$sample),]
    stopifnot(!anyNA(meta$sample),all(meta$population!="IBM"),length(unique(meta$family))==25)
    fixed <- cbind(model.matrix(~factor(meta$family)),fixed[,-1,drop=FALSE])
  }
  q <- qr(fixed);fixed <- fixed[,sort(q$pivot[seq_len(q$rank)]),drop=FALSE];rownames(fixed)<-ids
  saveRDS(list(ids=ids,map=map,keep=scan_keep,K=K,X=fixed),file.path(gwas,"shared_design.rds"),compress=FALSE)
  write_json(list(trait=e$trait,genome_build="AGPv4",target=e$target,n=length(ids),markers=nrow(map),
    predicted_scans=9,fixed_effects=colnames(fixed),kinship="Target genotype VanRaden relationship matrix",
    method="rrBLUP null covariance once per outcome, blockwise GLS F, block size 1024",
    primary_family="Nine models times retained markers within trait and target",
    interpretation="Exploratory genotype-derived score associations; no independent phenotype validation"),
    file.path(gwas,"design.json"))
  saveRDS(sig,file.path(out,"prepare_complete.rds"))
  message(e$trait," ",e$target," prepared ",design$n_train," source / ",length(ids)," targets / ",nrow(map)," scan SNPs")
}

freeze_batch <- function() {
  panels <- lapply(seq_len(nrow(experiments)),function(i) {
    e<-experiments[i,];out<-experiment_path(e)
    stopifnot(file.exists(file.path(out,"prepare_complete.rds")))
    d<-jsonlite::fromJSON(file.path(out,"gwas/design.json"))
    data.frame(experiment=e$experiment,trait=e$trait,target=e$target,n=d$n,n_markers=d$markers,requested_models=9)
  })
  panels<-do.call(rbind,panels)
  write.csv(panels,file.path(root,"prepared_panels.csv"),row.names=FALSE)
  write_json(list(traits=nrow(catalog),populations=2,requested_scans=nrow(workers),
    total_requested_marker_tests=sum(9*panels$n_markers),
    definition="Bonferroni over every requested model, trait and target-population marker test; retained untestable markers and skipped models remain in denominator"),
    file.path(root,"batch_correction.json"))
}

scan_score <- function(e,model,predicted,out) {
  gwas<-file.path(out,"gwas");s<-readRDS(file.path(gwas,"shared_design.rds"))
  y<-predicted[match(s$ids,names(predicted))];stopifnot(all(is.finite(y)))
  base<-list(model=model,n=length(y),n_snps=nrow(s$map),n_testable=0L,
    primary_hits=0L,batch_hits=0L,within_scan_bonferroni=0L,within_scan_fdr=0L,
    top_marker=NA_character_,min_p=NA_real_,status="skipped_degenerate_outcome",reason="")
  skip<-function(reason) {
    base$reason<-reason
    write.csv(as.data.frame(base),file.path(gwas,paste0(model,"_summary.csv")),row.names=FALSE)
    invisible(NULL)
  }
  residual<-qr.resid(qr(s$X),y)
  if(sum(residual^2)<=1e-12*max(1,sum((y-mean(y))^2))) return(skip("Constant or fixed-covariate-explained score"))
  null<-tryCatch(null_projection(y,s$X,s$K),error=function(e) {
    if(identical(conditionMessage(e),"Degenerate phenotype residual variance")) return(NULL)
    stop(e)
  })
  if(is.null(null)) return(skip("Degenerate phenotype residual variance"))
  p<-readRDS(file.path(out,"prepared.rds"));G<-p$X_test[,s$keep,drop=FALSE];rm(p);invisible(gc())
  stopifnot(identical(rownames(G),s$ids),identical(colnames(G),s$map$marker))
  a<-do.call(rbind,lapply(seq(1,ncol(G),by=1024),function(first)
    scan_block(G[,first:min(ncol(G),first+1023),drop=FALSE],null)))
  a$p_bonferroni_model<-p.adjust(a$p_value,"bonferroni",n=nrow(a))
  a$q_bh_model<-p.adjust(a$p_value,"BH",n=nrow(a))
  a$p_primary<-pmin(1,a$p_bonferroni_model*9)
  batch<-jsonlite::fromJSON(file.path(root,"batch_correction.json"))
  a$p_batch<-pmin(1,a$p_value*batch$total_requested_marker_tests)
  stopifnot(any(is.finite(a$p_value)))
  write.csv(cbind(s$map,a),file.path(gwas,paste0(model,"_associations.csv")),row.names=FALSE)
  base$n_testable<-sum(is.finite(a$p_value));base$primary_hits<-sum(a$p_primary<.05,na.rm=TRUE)
  base$batch_hits<-sum(a$p_batch<.05,na.rm=TRUE)
  base$within_scan_bonferroni<-sum(a$p_bonferroni_model<.05,na.rm=TRUE)
  base$within_scan_fdr<-sum(a$q_bh_model<.05,na.rm=TRUE)
  base$top_marker<-s$map$marker[which.min(a$p_value)];base$min_p<-min(a$p_value,na.rm=TRUE)
  base$status<-"ok"
  write.csv(as.data.frame(base),file.path(gwas,paste0(model,"_summary.csv")),row.names=FALSE)
  saveRDS(list(Vu=null$Vu,Ve=null$Ve,df=null$df,session=sessionInfo()),file.path(gwas,paste0(model,"_null.rds")))
}

fit_and_scan <- function(w) {
  e<-experiments[match(w$experiment,experiments$experiment),];out<-experiment_path(e)
  dest<-file.path(out,w$model);dir.create(dest,showWarnings=FALSE)
  sig<-tools::md5sum(c(file.path(out,"prepare_complete.rds"),"scripts/maize_new_target_traits.R",
    "scripts/arabidopsis_rrblup_gwas.R","R/models.R",file.path(root,"batch_correction.json")))
  stopifnot(!anyNA(sig))
  if(file.exists(file.path(dest,"complete.rds"))) {
    stopifnot(identical(readRDS(file.path(dest,"complete.rds")),sig));return(invisible(NULL))
  }
  tryCatch({
    if(file.exists(file.path(dest,"fit_complete.rds"))) {
      stopifnot(identical(readRDS(file.path(dest,"fit_complete.rds")),sig))
      pr<-read.csv(file.path(dest,"predictions.csv"),colClasses=c(sample="character"))
    } else {
      p<-readRDS(file.path(out,"prepared.rds"))
      missing<-which(is.na(p$X_test),arr.ind=TRUE)
      p$X_test[missing]<-colMeans(p$X_train)[missing[,2]]
      stopifnot(all(is.na(p$y_test)),all(is.finite(p$X_test)))
      control<-if(w$model %in% c("dnn","cnn","rnn")) list(epochs=100L,patience=15L,batch_size=32L,learning_rate=.001,verbose=0L) else list()
      start<-proc.time()
      fit<-gp_fit(p,w$model,123L,control,score=FALSE)
      pr<-fit$predictions
      stopifnot(identical(pr$sample,p$split$test_ids),all(is.na(pr$observed)),all(is.finite(pr$predicted)))
      write.csv(cbind(trait=e$trait,target=e$target,model=w$model,pr),file.path(dest,"predictions.csv"),row.names=FALSE)
      saveRDS(list(control=fit$control,extra=fit$extra,source_mean=mean(p$y_train),seed=123L,session=sessionInfo()),
        file.path(dest,"details.rds"))
      write.csv(data.frame(trait=e$trait,target=e$target,model=w$model,n_train=nrow(p$X_train),
        n_predicted=nrow(p$X_test),n_snps=ncol(p$X_train),fit_seconds=unname((proc.time()-start)["elapsed"])),
        file.path(dest,"run_summary.csv"),row.names=FALSE)
      rm(p,fit);invisible(gc())
      saveRDS(sig,file.path(dest,"fit_complete.rds"))
    }
    scan_score(e,w$model,setNames(pr$predicted,pr$sample),out)
    saveRDS(sig,file.path(dest,"complete.rds"))
  },error=function(err) {
    write_json(list(trait=e$trait,target=e$target,model=w$model,error=conditionMessage(err),
      time=as.character(Sys.time())),file.path(dest,"failure.json"))
    stop(err)
  })
}

combine_trait <- function(e) {
  out<-experiment_path(e);spec<-catalog[match(e$trait,catalog$trait),]
  predictions<-list();summaries<-list();metrics<-list();status<-list()
  observed<-NULL
  if(e$target=="nam" && nzchar(spec$nam_observed_file)) {
    observed<-read.csv(spec$nam_observed_file,colClasses=c(sample="character"))
    stopifnot(!anyDuplicated(observed$sample))
  }
  for(m in models) {
    dest<-file.path(out,m);done<-file.exists(file.path(dest,"complete.rds"))
    status[[m]]<-data.frame(model=m,complete=done,failure_record=file.exists(file.path(dest,"failure.json")))
    assoc<-file.path(out,"gwas",paste0(m,"_summary.csv"))
    if(done && file.exists(assoc)) summaries[[m]]<-read.csv(assoc)
    else summaries[[m]]<-data.frame(model=m,n=NA_integer_,n_snps=NA_integer_,n_testable=NA_integer_,
      primary_hits=NA_integer_,batch_hits=NA_integer_,within_scan_bonferroni=NA_integer_,within_scan_fdr=NA_integer_,
      top_marker=NA_character_,min_p=NA_real_,status="failed_or_incomplete",reason="Inspect model failure.json and Slurm log")
    if(file.exists(file.path(dest,"fit_complete.rds"))) {
      pr<-read.csv(file.path(dest,"predictions.csv"),colClasses=c(sample="character"))
      predictions[[m]]<-pr
      y<-if(is.null(observed)) rep(NA_real_,nrow(pr)) else observed$value[match(pr$sample,observed$sample)]
      ok<-is.finite(y)&is.finite(pr$predicted)
      metric<-if(sum(ok)>=2) gp_metrics(y[ok],pr$predicted[ok]) else data.frame(n=0L,correlation=NA_real_,rmse=NA_real_,mae=NA_real_)
      metrics[[m]]<-cbind(model=m,n_predicted=nrow(pr),metric,bias=if(any(ok)) mean(pr$predicted[ok]-y[ok]) else NA_real_)
    }
  }
  write.csv(do.call(rbind,status),file.path(out,"completion_status.csv"),row.names=FALSE)
  write.csv(do.call(rbind,summaries),file.path(out,"gwas/summary.csv"),row.names=FALSE)
  if(length(predictions)) {
    pr<-do.call(rbind,predictions);stopifnot(!anyDuplicated(pr[,c("sample","model")]))
    write.csv(pr,file.path(out,"predictions.csv"),row.names=FALSE)
    write.csv(reshape(pr[,c("sample","model","predicted")],idvar="sample",timevar="model",direction="wide"),
      file.path(out,"predictions_wide.csv"),row.names=FALSE)
    write.csv(do.call(rbind,metrics),file.path(out,"evaluation.csv"),row.names=FALSE)
    distribution<-do.call(rbind,lapply(predictions,function(p) data.frame(model=p$model[1],n=nrow(p),
      mean=mean(p$predicted),sd=sd(p$predicted),min=min(p$predicted),max=max(p$predicted),negative=sum(p$predicted<0))))
    write.csv(distribution,file.path(out,"prediction_distribution.csv"),row.names=FALSE)
  }
}

if(action %in% c("prepare","combine")) stopifnot(task %in% seq_len(nrow(experiments)))
if(action=="worker") stopifnot(task %in% seq_len(nrow(workers)))
switch(action,
  prepare=prepare_trait(experiments[task,]),
  freeze=freeze_batch(),
  worker=fit_and_scan(workers[task,]),
  combine=combine_trait(experiments[task,]),
  stop("Usage: maize_new_target_traits.R prepare|freeze|worker|combine [TASK]"))
