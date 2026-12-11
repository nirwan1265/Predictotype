# Mock the model runner: verify dispatch and measured/unmeasured outputs, no fits.
options(predictotype.stomatal_density_define_only=TRUE)
source("examples/arabidopsis_stomatal_density_models.R")
root <- tempfile("stomatal_density-example-");dir.create(root)
local({
  on.exit(unlink(root,recursive=TRUE))
  dir.create(file.path(root,"ld_panel"))
  writeLines("{}",file.path(root,"ld_panel","export_complete.json"))
  jsonlite::write_json(list(trait="STOMATAL_DENSITY",selection_arms=list("ld"),gwas_backend=NULL,
    source_phenotypes="unused.csv",target_ids=c("a","b","c"),
    cohort=list(trait="STOMATAL_DENSITY",evaluation_ids=c("a","b"))),file.path(root,"settings.json"),auto_unbox=TRUE,null="null")
  original <- run_atpoly_external_models
  on.exit(assign("run_atpoly_external_models",original,envir=.GlobalEnv),add=TRUE)
  assign("run_atpoly_external_models",function(imputation_dir,source_phenotypes,seed,scope,trait) {
    stopifnot(trait=="STOMATAL_DENSITY",seed==123L,basename(imputation_dir)=="ld_panel")
    out <- file.path(root,"output");dir.create(out)
    list(summary=data.frame(model="source_mean",n=2,n_predicted=3),output_dir=out,
      predictions=data.frame(model="source_mean",sample=c("a","b","c"),
        observed=c(128,129,NA_real_),predicted=rep(128.5,3)))
  },envir=.GlobalEnv)
  result <- run_arabidopsis_stomatal_density_models(root)
  unknown <- read.csv(file.path(result$output_dir,"unmeasured_target_predictions.csv"))
  known <- read.csv(file.path(result$output_dir,"measured_target_predictions.csv"))
  stopifnot(nrow(unknown)==1L,unknown$sample=="c",is.na(unknown$observed),
    nrow(known)==2L,all(known$observed>=0),identical(result$summary$selection,"ld"))
})
cat("STOMATAL_DENSITY example dispatch and missing-outcome files checked. No models fitted.\n")
