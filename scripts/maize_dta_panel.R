source("R/preprocessing.R")
source("R/models.R")
source("scripts/read_maize_panel.R")
args <- commandArgs(TRUE)
root <- normalizePath("..")
out <- normalizePath(args[1], mustWork=TRUE)
models <- c("rrblup","lasso","elastic_net","random_forest","xgboost","svm","dnn","cnn","rnn")
if (args[2]=="combine") {
  files <- file.path(out,models,"predictions.csv")
  preds <- do.call(rbind,lapply(files,read.csv,colClasses=c(sample="character")))
  metrics <- do.call(rbind,lapply(file.path(out,models,"metrics.csv"),read.csv))
  stopifnot(all(table(preds$model)==207),all(metrics$n==206),nrow(metrics)==10)
  write.csv(preds,file.path(out,"target_predictions.csv"),row.names=FALSE)
  write.csv(metrics[order(-metrics$correlation),],file.path(out,"metrics.csv"),row.names=FALSE)
  quit(save="no")
}
model <- models[as.integer(args[2])]
dest <- file.path(out,model)
stopifnot(dir.create(dest))
panel <- read_maize_panel(file.path(root,"maize-panel-417"))
ph <- read.csv(file.path(root,"Ames_Goodman/maize-dta-regional-transfer-15498688458a5/phenotype_qc.csv"),
               colClasses=c(sample="character",accession="character"))
stopifnot(!anyDuplicated(ph$sample),setequal(ph$sample,panel$samples$sample))
ph <- ph[match(panel$samples$sample,ph$sample),]
tr <- panel$samples$panel=="Ames"
stopifnot(identical(tr,ph$role=="source_train"),all(ph$role[!tr]=="target_test"),
          sum(tr)==1942,sum(!tr)==207,all(ph$included[tr]),sum(ph$included[!tr])==206,
          ncol(panel$X)==85891,identical(rownames(panel$X),ph$sample))
y <- setNames(ph$DTA[tr],ph$sample[tr])
test <- ph$sample[!tr]
X <- panel$X[tr,,drop=FALSE]
Tg <- panel$X[!tr,,drop=FALSE]
map <- panel$markers
rm(panel)
stopifnot(all(is.finite(X)),all(y>0),identical(colnames(X),map$marker))
mu <- colMeans(X)
missing <- which(is.na(Tg),arr.ind=TRUE)
Tg[missing] <- mu[missing[,2]]
p <- list(X_train=X,X_test=Tg,y_train=y,y_test=setNames(rep(NA_real_,length(test)),test),
          map=map,markers=map$marker,split=list(train_ids=names(y),test_ids=test))
rm(X,Tg,missing)
invisible(gc())
ctrl <- if(model %in% c("dnn","cnn","rnn")) list(epochs=100L,patience=15L,batch_size=32L,learning_rate=.001,verbose=2L) else list()
message("Ames to Goodman DTA: ",model," 1942 train, 207 predict, 85891 markers")
fit <- gp_fit(p,model,seed=123L,control=ctrl,score=FALSE)
stopifnot(identical(as.character(fit$predictions$sample),test))
pred <- as.numeric(fit$predictions$predicted)
ok <- ph$included[!tr]
obs <- ph$DTA[!tr]
obs[!ok] <- NA_real_
stopifnot(all(is.finite(pred)),all(is.finite(obs[ok])))
score <- function(label,v) cbind(model=label,n_train=length(y),n_snps=ncol(p$X_train),
  n_predicted=length(test),gp_metrics(obs[ok],v[ok]),bias=mean(v[ok]-obs[ok]))
metrics <- score(model,pred)
if(model=="rrblup") metrics <- rbind(metrics,score("source_mean",rep(mean(y),length(test))))
write.csv(data.frame(model=model,sample=test,observed=obs,predicted=pred),file.path(dest,"predictions.csv"),row.names=FALSE)
saveRDS(list(seed=123L,control=fit$control,extra=fit$extra,session=sessionInfo(),
             history=if(!is.null(fit$history)) fit$history$metrics),file.path(dest,"details.rds"))
write.csv(metrics,file.path(dest,"metrics.csv"),row.names=FALSE)
print(metrics)
