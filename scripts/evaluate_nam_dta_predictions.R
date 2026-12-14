# Post-prediction scoring only. No fitting, tuning or marker selection.
root <- "docs/results/maize_new_target_predictions"
models <- c("rrblup","lasso","elastic_net","random_forest","xgboost","svm","dnn","cnn","rnn")
ph <- read.csv(file.path(root,"audit/nam_samples.csv"),colClasses=c(sample="character"))
stopifnot(!anyDuplicated(ph$sample))
results <- list()
for(target in c("nam","landrace")) {
 path <- file.path(root,"predictions",target)
 d <- read.csv(file.path(path,"dta_predictions.csv"),colClasses=c(sample="character"))
 meta <- jsonlite::fromJSON(file.path(root,"genomewide",target,"summary.json"))
 stopifnot(setequal(unique(d$model),models),all(table(d$model)==meta$samples),
   all(is.finite(d$predicted)),all(is.na(d$observed)),!anyDuplicated(d[,c("model","sample")]))
 for(m in models) {
  z <- d[d$model==m,]
  if(target=="nam") {
   stopifnot(setequal(z$sample,ph$sample))
   y <- ph$DTA[match(z$sample,ph$sample)]
   ok <- is.finite(y) & ph$population[match(z$sample,ph$sample)]!="IBM"
   stopifnot(sum(ok)>2)
   e <- z$predicted[ok]-y[ok]
   results[[m]] <- data.frame(model=m,n=sum(ok),n_predicted=meta$samples,n_snps=meta$markers,
     correlation=cor(z$predicted[ok],y[ok]),rmse=sqrt(mean(e^2)),mae=mean(abs(e)),bias=mean(e))
  }
 }
 write.csv(do.call(rbind,lapply(models,function(m) {
  v <- d$predicted[d$model==m]
  data.frame(model=m,n=length(v),mean=mean(v),sd=sd(v),min=min(v),max=max(v))
 })),file.path(path,"prediction_distribution.csv"),row.names=FALSE)
}
metrics <- do.call(rbind,results)
metrics <- metrics[order(-metrics$correlation),]
write.csv(metrics,file.path(root,"predictions/nam/evaluation_metrics.csv"),row.names=FALSE)
print(metrics,row.names=FALSE)
