# Blind Ames-to-new-target DTA prediction. No target phenotypes are read.
source("R/preprocessing.R")
source("R/models.R")
source("scripts/read_maize_panel.R")
args <- commandArgs(TRUE)
task <- args[1]
models <- c("rrblup","lasso","elastic_net","random_forest","xgboost","svm","dnn","cnn","rnn")
targets <- c("nam","landrace")
if(task %in% c("combine","combine_nam","combine_landrace")) {
  selected <- if(task=="combine") targets else sub("combine_","",task,fixed=TRUE)
  for(target in selected) {
    dest <- file.path("predictions",target)
    pr <- do.call(rbind,lapply(models,function(m)
      read.csv(file.path(dest,m,"predictions.csv"),colClasses=c(sample="character"))))
    stopifnot(length(unique(table(pr$model)))==1,all(is.na(pr$observed)),all(is.finite(pr$predicted)))
    write.csv(pr,file.path(dest,"dta_predictions.csv"),row.names=FALSE)
    wide <- reshape(pr[,c("sample","model","predicted")],idvar="sample",timevar="model",direction="wide")
    write.csv(wide,file.path(dest,"dta_predictions_wide.csv"),row.names=FALSE)
  }
  quit(save="no")
}
i <- as.integer(task);stopifnot(i>=1,i<=18)
target <- targets[(i-1)%/%9+1]
model <- models[(i-1)%%9+1]
dest <- file.path("predictions",target,model)
dir.create(dest,recursive=TRUE,showWarnings=FALSE)
signature <- list(target=target,model=model,files=tools::md5sum(c(
  "scripts/maize_new_target_dta.R","R/models.R","R/preprocessing.R",
  file.path("genomewide",target,c("summary.json","markers.csv","samples.json")))))
stopifnot(!anyNA(signature$files))
if(file.exists(file.path(dest,"complete.rds"))) {
  stopifnot(identical(readRDS(file.path(dest,"complete.rds")),signature))
  quit(save="no")
}
panel <- read_maize_panel("../maize-panel-417")
ph <- read.csv("../Ames_Goodman/maize-dta-regional-transfer-15498688458a5/phenotype_qc.csv",
  colClasses=c(sample="character"))
stopifnot(!anyDuplicated(ph$sample),setequal(ph$sample,panel$samples$sample))
ph <- ph[match(panel$samples$sample,ph$sample),]
tr <- panel$samples$panel=="Ames"
stopifnot(sum(tr)==1942,all(ph$included[tr]),all(ph$role[tr]=="source_train"))
path <- file.path("genomewide",target)
m <- read.csv(file.path(path,"markers.csv"))
ids <- as.character(jsonlite::fromJSON(file.path(path,"samples.json")))
index <- as.integer(m$source_index)+1L
stopifnot(length(index)>1,!anyDuplicated(index),identical(m$marker,panel$markers$marker[index]),
          !length(intersect(ids,ph$sample[tr])))
X <- panel$X[tr,index,drop=FALSE]
map <- panel$markers[index,]
y <- setNames(ph$DTA[tr],ph$sample[tr])
rm(panel)
bin <- file.path(path,"matrix.f32")
stopifnot(file.size(bin)==4*length(ids)*nrow(m))
con <- file(bin,"rb")
v <- readBin(con,"numeric",n=as.double(length(ids))*nrow(m),size=4,endian="little");close(con)
dim(v) <- c(length(ids),nrow(m));dimnames(v) <- list(ids,m$marker)
stopifnot(all(is.finite(X)),all(is.finite(y)),!any(is.infinite(v)),all(v[is.finite(v)]>=0 & v[is.finite(v)]<=2))
missing <- which(is.na(v),arr.ind=TRUE)
v[missing] <- colMeans(X)[missing[,2]]
p <- list(X_train=X,X_test=v,y_train=y,y_test=setNames(rep(NA_real_,length(ids)),ids),
 map=map,markers=map$marker,split=list(train_ids=names(y),test_ids=ids))
ctrl <- if(model %in% c("dnn","cnn","rnn")) list(epochs=100L,patience=15L,batch_size=32L,learning_rate=.001,verbose=0L) else list()
message("Ames DTA to ",target," ",model," ",nrow(X)," source / ",length(ids)," targets / ",ncol(X)," markers")
started <- proc.time()
fit <- gp_fit(p,model,123L,ctrl,score=FALSE)
stopifnot(identical(fit$predictions$sample,ids),all(is.na(fit$predictions$observed)),
          all(is.finite(fit$predictions$predicted)))
write.csv(cbind(target=target,model=model,fit$predictions),file.path(dest,"predictions.csv"),row.names=FALSE)
write.csv(data.frame(target=target,model=model,n_train=length(y),n_predicted=length(ids),
  n_markers=ncol(X),fit_seconds=unname((proc.time()-started)["elapsed"])),
  file.path(dest,"run_summary.csv"),row.names=FALSE)
saveRDS(list(control=fit$control,extra=fit$extra,seed=123L,source_mean=mean(y),
  session=sessionInfo(),signature=signature),file.path(dest,"details.rds"))
saveRDS(signature,file.path(dest,"complete.rds"))
