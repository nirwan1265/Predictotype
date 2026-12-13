source("R/preprocessing.R")
source("R/models.R")
source("scripts/read_maize_panel.R")
args <- commandArgs(TRUE)
root <- normalizePath("..")
trait <- args[3]
stopifnot(trait %in% c("Zn","Fe","Mg","Mn","PH"))
out <- normalizePath(args[1], mustWork=TRUE)
models <- c("rrblup","lasso","elastic_net","random_forest","xgboost","svm","dnn","cnn","rnn")
if (args[2]=="combine") {
  files <- file.path(out,models,"predictions.csv")
  preds <- do.call(rbind,lapply(files,read.csv,colClasses=c(sample="character")))
  metrics <- do.call(rbind,lapply(file.path(out,models,"metrics.csv"),read.csv))
  stopifnot(all(table(preds$model)==207),all(metrics$n==metrics$n[1]),length(unique(metrics$n_train))==1,length(unique(metrics$n_snps))==1,nrow(metrics)==10)
  write.csv(preds,file.path(out,"target_predictions.csv"),row.names=FALSE)
  write.csv(metrics[order(-metrics$correlation),],file.path(out,"metrics.csv"),row.names=FALSE)
  status <- system2("python",c("scripts/summarize_maize_resources.py",shQuote(out)))
  if(status!=0) stop("Resource summarization failed")
  quit(save="no")
}
model <- models[as.integer(args[2])]
dest <- file.path(out,model)
stopifnot(dir.create(dest))
panel <- read_maize_panel(file.path(root,"maize-panel-417"))
ph <- read.csv(file.path(out,"sample_matches.csv"),colClasses=c(sample="character",accession="character"))
ph$included <- as.logical(ph$included)
stopifnot(!anyDuplicated(ph$workbook_row[ph$included]),all(ph$match_count[ph$included]==1))
stopifnot(!anyDuplicated(ph$sample),setequal(ph$sample,panel$samples$sample))
ph <- ph[match(panel$samples$sample,ph$sample),]
tr <- panel$samples$panel=="Ames"
stopifnot(identical(tr,ph$role=="source_train"),all(ph$role[!tr]=="target_test"),
          sum(tr)==1942,sum(!tr)==207,sum(ph$included[tr])>100,sum(ph$included[!tr])>100,
          ncol(panel$X)==85891,identical(rownames(panel$X),ph$sample))
train <- tr & ph$included
y <- setNames(ph$value[train],ph$sample[train])
test <- ph$sample[!tr]
X <- panel$X[train,,drop=FALSE]
Tg <- panel$X[!tr,,drop=FALSE]
map <- panel$markers
rm(panel)
stopifnot(all(is.finite(X)),all(is.finite(y)),identical(colnames(X),map$marker))
mu <- colMeans(X)
# Recheck the Ames subset without using any Goodman outcomes.
maf <- pmin(mu/2,1-mu/2)
keep <- maf>=.01 & apply(X,2,var)>1e-12
if(model=="rrblup") write.csv(data.frame(marker=map$marker,maf=maf,kept=keep),
  file.path(out,"trait_marker_qc.csv"),row.names=FALSE)
X <- X[,keep,drop=FALSE]
Tg <- Tg[,keep,drop=FALSE]
map <- map[keep,,drop=FALSE]
mu <- mu[keep]
missing <- which(is.na(Tg),arr.ind=TRUE)
Tg[missing] <- mu[missing[,2]]
p <- list(X_train=X,X_test=Tg,y_train=y,y_test=setNames(rep(NA_real_,length(test)),test),
          map=map,markers=map$marker,split=list(train_ids=names(y),test_ids=test))
rm(X,Tg,missing)
invisible(gc())
ctrl <- if(model %in% c("dnn","cnn","rnn")) list(epochs=100L,patience=15L,batch_size=32L,learning_rate=.001,verbose=2L) else list()
message(trait," Ames to Goodman ",model," train=",length(y)," predict=",length(test)," markers=",ncol(p$X_train))
fit_start <- proc.time()
fit <- gp_fit(p,model,seed=123L,control=ctrl,score=FALSE)
elapsed <- proc.time()-fit_start
write.csv(data.frame(model=model,trait=trait,elapsed_seconds=unname(elapsed["elapsed"]),
          user_seconds=unname(elapsed["user.self"]),system_seconds=unname(elapsed["sys.self"]),
          n_train=length(y),n_snps=ncol(p$X_train)),
          file.path(dest,"fit_runtime.csv"),row.names=FALSE)
stopifnot(identical(as.character(fit$predictions$sample),test))
pred <- as.numeric(fit$predictions$predicted)
ok <- ph$included[!tr]
obs <- ph$value[!tr]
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
