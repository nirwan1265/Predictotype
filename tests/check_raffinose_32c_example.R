# Mock the model runner: verify dispatch and measured/unmeasured outputs, no fits.
options(predictotype.raffinose_32c_define_only=TRUE)
source("examples/arabidopsis_raffinose_32c_models.R")
root <- tempfile("raffinose_32c-example-");dir.create(root)
local({
  on.exit(unlink(root,recursive=TRUE))
  dir.create(file.path(root,"ld_panel"))
  writeLines("{}",file.path(root,"ld_panel","export_complete.json"))
  jsonlite::write_json(list(trait="RAFFINOSE_32C",selection_arms=list("ld"),gwas_backend=NULL,
    source_phenotypes="unused.csv",target_ids=c("a","b","c"),
    cohort=list(trait="RAFFINOSE_32C",evaluation_ids=c("a","b"))),file.path(root,"settings.json"),auto_unbox=TRUE,null="null")
  original <- run_atpoly_external_models
  on.exit(assign("run_atpoly_external_models",original,envir=.GlobalEnv),add=TRUE)
  assign("run_atpoly_external_models",function(imputation_dir,source_phenotypes,seed,scope,trait) {
    stopifnot(trait=="RAFFINOSE_32C",seed==123L,basename(imputation_dir)=="ld_panel")
    out <- file.path(root,"output");dir.create(out)
    list(summary=data.frame(model="source_mean",n=2,n_predicted=3),output_dir=out,
      predictions=data.frame(model="source_mean",sample=c("a","b","c"),
        observed=c(128,129,NA_real_),predicted=rep(128.5,3)))
  },envir=.GlobalEnv)
  result <- run_arabidopsis_raffinose_32c_models(root)
  unknown <- read.csv(file.path(result$output_dir,"unmeasured_target_predictions.csv"))
  known <- read.csv(file.path(result$output_dir,"measured_target_predictions.csv"))
  stopifnot(nrow(unknown)==1L,unknown$sample=="c",is.na(unknown$observed),
    nrow(known)==2L,all(known$observed>=0),identical(result$summary$selection,"ld"))
})
cat("RAFFINOSE_32C example dispatch and missing-outcome files checked. No models fitted.\n")
