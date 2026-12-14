# Unknown targets must retain n=0, while measured NAM labels are scored post hoc.
# Extract only the aggregation function so no preparation, fitting or GWAS runs.
source("R/models.R")
expressions <- parse("scripts/maize_new_target_traits.R")
for(expr in expressions) {
  if(is.call(expr) && identical(expr[[1]],as.name("<-")) && identical(expr[[2]],as.name("combine_trait"))) eval(expr)
}
stopifnot(exists("combine_trait"))
root <- tempfile("trait-evaluation-");dir.create(root)
models <- c("rrblup","lasso","elastic_net","random_forest","xgboost","svm","dnn","cnn","rnn")
experiment_path <- function(e) file.path(root,e$trait,e$target)
observed_file <- file.path(root,"known.csv")
write.csv(data.frame(sample=c("A","B","C"),value=c(10,11,NA)),observed_file,row.names=FALSE)
catalog <- data.frame(trait="PH",nam_observed_file=observed_file)
for(target in c("landrace","nam")) {
  e<-data.frame(trait="PH",target=target);out<-experiment_path(e)
  dir.create(file.path(out,"rrblup"),recursive=TRUE);dir.create(file.path(out,"gwas"))
  saveRDS(TRUE,file.path(out,"rrblup/fit_complete.rds"))
  saveRDS(TRUE,file.path(out,"rrblup/complete.rds"))
  write.csv(data.frame(model="rrblup",n=3,n_snps=2,n_testable=2,primary_hits=0,batch_hits=0,
    within_scan_bonferroni=0,within_scan_fdr=0,top_marker="m1",min_p=.5,status="ok",reason=""),
    file.path(out,"gwas/rrblup_summary.csv"),row.names=FALSE)
  write.csv(data.frame(trait="PH",target=target,model="rrblup",sample=c("A","B","C"),
    observed=NA_real_,predicted=c(10,11,12)),file.path(out,"rrblup/predictions.csv"),row.names=FALSE)
  combine_trait(e)
  metric<-read.csv(file.path(out,"evaluation.csv"))
  status<-read.csv(file.path(out,"completion_status.csv"))
  stopifnot(nrow(metric)==1,nrow(status)==9,sum(status$complete)==1)
  if(target=="landrace") stopifnot(metric$n==0,is.na(metric$correlation),is.na(metric$rmse))
  else stopifnot(metric$n==2,metric$correlation==1,metric$rmse==0,metric$bias==0)
}
unlink(root,recursive=TRUE)
cat("Unknown and measured target evaluation checks passed. No models fitted.\n")
