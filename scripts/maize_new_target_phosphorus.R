# Blind phosphorus prediction using Ames labels and the completed target panels.
source("R/preprocessing.R")
source("R/models.R")
source("scripts/read_maize_panel.R")
args <- commandArgs(TRUE)
action <- args[1];target <- args[2]
stopifnot(target %in% c("nam","landrace"))
out <- file.path("phosphorus",target)
models <- c("rrblup","lasso","elastic_net","random_forest","xgboost","svm","dnn","cnn","rnn")
if(action=="prepare") {
 stopifnot(dir.create(out,recursive=TRUE))
 panel <- read_maize_panel("../maize-panel-417")
 ph <- read.csv("../maize-phosphorus-417/sample_matches.csv",colClasses=c(sample="character"))
 stopifnot(!anyDuplicated(ph$sample),setequal(ph$sample,panel$samples$sample))
 ph <- ph[match(panel$samples$sample,ph$sample),]
 included <- ph$status=="matched_provisional"
 tr <- panel$samples$panel=="Ames" & included
 stopifnot(sum(tr)==1455,!anyDuplicated(ph$workbook_row[tr]),all(ph$match_count[tr]==1))
 m <- read.csv(file.path("genomewide",target,"markers.csv"))
 raw_ids <- as.character(jsonlite::fromJSON(file.path("genomewide",target,"samples.json")))
 ids <- raw_ids
 if(target=="nam") {
   meta <- read.csv("audit/nam_samples.csv",colClasses=c(sample="character"))
   stopifnot(setequal(meta$sample,ids),!anyDuplicated(meta$sample))
   meta <- meta[match(ids,meta$sample),]
   ids <- ids[meta$population!="IBM"]
   stopifnot(length(ids)==3847)
 }
 stopifnot(!length(intersect(ids,ph$sample[tr])))
 index <- as.integer(m$source_index)+1L
 stopifnot(identical(m$marker,panel$markers$marker[index]))
 X <- panel$X[tr,index,drop=FALSE]
 y <- setNames(ph$P[tr],ph$sample[tr])
 map <- panel$markers[index,];rm(panel)
 stopifnot(all(is.finite(X)),all(is.finite(y)),all(y>0))
 freq <- colMeans(X)/2;variance <- apply(X,2,var)
 keep <- is.finite(variance)&variance>1e-12&pmin(freq,1-freq)>=.01
 write.csv(data.frame(marker=map$marker,source_maf=pmin(freq,1-freq),kept=keep),
           file.path(out,"source_marker_qc.csv"),row.names=FALSE)
 bin <- file.path("genomewide",target,"matrix.f32")
 stopifnot(file.size(bin)==4*length(raw_ids)*nrow(m))
 con <- file(bin,"rb");v <- readBin(con,"numeric",n=as.double(length(raw_ids))*nrow(m),size=4,endian="little");close(con)
 dim(v) <- c(length(raw_ids),nrow(m));dimnames(v) <- list(raw_ids,m$marker)
 p <- list(X_train=X[,keep,drop=FALSE],X_test=v[ids,keep,drop=FALSE],
   y_train=y,y_test=setNames(rep(NA_real_,length(ids)),ids),
   map=map[keep,],markers=map$marker[keep],split=list(train_ids=names(y),test_ids=ids))
 stopifnot(ncol(p$X_train)>1000,all(is.finite(p$X_train)),!any(is.infinite(p$X_test)))
 saveRDS(p,file.path(out,"prepared.rds"),compress=FALSE)
 write.csv(p$map,file.path(out,"markers.csv"),row.names=FALSE)
 jsonlite::write_json(list(trait="grain_P",target=target,units="micrograms per gram",
   n_train=length(y),n_predicted=length(ids),markers=sum(keep),
   source="Ames matched phosphorus BLUPs; no target phenotypes read",
   target_quality="DR2 >=0.8 and missingness <=0.05 on frozen source-LD candidate panel",
   source_qc="MAF >=0.01 and nonconstant re-estimated in the 1455 source lines",
   interpretation="Blind predictions; target phosphorus measurements are unavailable"),
   file.path(out,"design.json"),auto_unbox=TRUE,pretty=TRUE)
 quit(save="no")
}
if(action=="combine") {
 pr <- do.call(rbind,lapply(models,function(m)
  read.csv(file.path(out,m,"predictions.csv"),colClasses=c(sample="character"))))
 stopifnot(length(unique(table(pr$model)))==1,all(is.na(pr$observed)),all(is.finite(pr$predicted)),
            !anyDuplicated(pr[,c("sample","model")]))
 write.csv(pr,file.path(out,"phosphorus_predictions.csv"),row.names=FALSE)
 wide <- reshape(pr[,c("sample","model","predicted")],idvar="sample",timevar="model",direction="wide")
 write.csv(wide,file.path(out,"phosphorus_predictions_wide.csv"),row.names=FALSE)
 report <- do.call(rbind,lapply(models,function(m) {
  v <- pr$predicted[pr$model==m]
  data.frame(model=m,n=length(v),mean=mean(v),sd=sd(v),min=min(v),max=max(v),negative_predictions=sum(v<0))
 }))
 write.csv(report,file.path(out,"prediction_distribution.csv"),row.names=FALSE)
 quit(save="no")
}
stopifnot(action=="predict")
i <- as.integer(args[3]);stopifnot(i%in%1:9);m <- models[i]
dest <- file.path(out,m);dir.create(dest,showWarnings=FALSE)
sig <- tools::md5sum(c(file.path(out,"prepared.rds"),"R/models.R","scripts/maize_new_target_phosphorus.R"))
if(file.exists(file.path(dest,"complete.rds"))) {
 stopifnot(identical(readRDS(file.path(dest,"complete.rds")),sig));quit(save="no")
}
p <- readRDS(file.path(out,"prepared.rds"))
missing <- which(is.na(p$X_test),arr.ind=TRUE)
p$X_test[missing] <- colMeans(p$X_train)[missing[,2]]
stopifnot(all(is.na(p$y_test)))
ctrl <- if(m %in% c("dnn","cnn","rnn")) list(epochs=100L,patience=15L,batch_size=32L,learning_rate=.001,verbose=0L) else list()
message(target," phosphorus ",m," source=",nrow(p$X_train)," target=",nrow(p$X_test)," SNPs=",ncol(p$X_train))
start <- proc.time()
fit <- gp_fit(p,m,123L,ctrl,score=FALSE)
stopifnot(all(is.na(fit$predictions$observed)),all(is.finite(fit$predictions$predicted)))
write.csv(cbind(target=target,model=m,fit$predictions),file.path(dest,"predictions.csv"),row.names=FALSE)
saveRDS(list(control=fit$control,extra=fit$extra,seed=123L,source_mean=mean(p$y_train),session=sessionInfo()),
        file.path(dest,"details.rds"))
write.csv(data.frame(target=target,model=m,n_train=nrow(p$X_train),n_target=nrow(p$X_test),
  markers=ncol(p$X_train),fit_seconds=unname((proc.time()-start)["elapsed"])),
  file.path(dest,"run_summary.csv"),row.names=FALSE)
saveRDS(sig,file.path(dest,"complete.rds"))
