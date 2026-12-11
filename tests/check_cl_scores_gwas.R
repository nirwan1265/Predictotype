# Synthetic metadata and mocked statistics only: no real GWAS or models fitted.
source("scripts/arabidopsis_cl_scores_gwas.R")
local({
  ids <- paste0("s",1:16)
  pr <- rbind(data.frame(model="svm",sample=rev(ids),observed=999,
                        predicted=130+rev(seq_along(ids))/10),
              data.frame(model="rrblup",sample=ids,observed=NA_real_,
                        predicted=132+seq_along(ids)/10))
  metrics <- data.frame(model=c("svm","rrblup"),status="ok")
  y <- .d13c_prediction_outcomes(pr,metrics,ids,c("svm","rrblup"))
  stopifnot(nrow(y)==16L,identical(rownames(y),ids),
            isTRUE(all.equal(y$svm,130+seq_along(ids)/10)),all(y$svm>0))
  pr$observed <- NA_real_
  stopifnot(identical(y,.d13c_prediction_outcomes(pr,metrics,ids,c("svm","rrblup"))))
  stopifnot(inherits(try(.d13c_prediction_outcomes(rbind(pr,pr[1,]),metrics,ids,"svm"),silent=TRUE),"try-error"))
  stopifnot(inherits(try(.d13c_prediction_outcomes(pr[-1,],metrics,ids,"svm"),silent=TRUE),"try-error"))
  set.seed(41)
  G <- matrix(sample(0:2,16*12,replace=TRUE),16,12,
    dimnames=list(ids,paste0("v",1:12)))
  G[,12] <- 0
  map <- data.frame(marker=colnames(G),chromosome=1,position=1:12,counted_allele="A")
  root <- tempfile("cl-scores-gwas-mock-");dir.create(root)
  on.exit(unlink(root,recursive=TRUE))
  original_null <- null_projection;original_scan <- scan_block
  on.exit(assign("null_projection",original_null,envir=.GlobalEnv),add=TRUE)
  on.exit(assign("scan_block",original_scan,envir=.GlobalEnv),add=TRUE)
  calls <- list()
  assign("null_projection",function(y,X,K) {
    calls[[length(calls)+1L]] <<- list(X=X,K=K,y=y)
    list(Vu=1,Ve=1,df=length(y)-ncol(X)-1)
  },envir=.GlobalEnv)
  assign("scan_block",function(G,null) {
    data.frame(beta=rep(.1,ncol(G)),se=rep(.2,ncol(G)),p_value=rep(.001,ncol(G)))
  },envir=.GlobalEnv)
  # Constant third score fails explicitly and stays in the multiplicity family.
  y$cnn <- 131
  report <- .d13c_score_scans(G,y,map,root,block_size=4L)
  a <- read.csv(file.path(root,"svm_associations.csv"))
  stopifnot(nrow(report)==3L,all(report$n==16L),all(report$n_snps==11L),
    identical(report$status,c("ok","ok","failed")),
    all(abs(a$p_bonferroni_model-.011)<1e-12),
    all(abs(a$p_bonferroni_all_models-.033)<1e-12),
    identical(calls[[1]]$X,calls[[2]]$X),identical(calls[[1]]$K,calls[[2]]$K))
  # Exercise the user entry point on synthetic on-disk prediction artifacts.
  selection <- file.path(root,"selection");dir.create(selection)
  run <- file.path(selection,"models");dir.create(run);dir.create(file.path(run,"inputs"))
  cfg <- list(trait="CL",selection_arms=list("ld"),target_ids=ids,train_ids="source",
    cohort=list(trait="CL",target_ids=ids,evaluation_ids=ids[1:4]))
  jsonlite::write_json(cfg,file.path(selection,"settings.json"),auto_unbox=TRUE)
  jsonlite::write_json(list(trait="CL",imputation_directory="/synthetic/ld_panel"),file.path(run,"inputs/settings.json"),auto_unbox=TRUE)
  saveRDS(list(markers=map$marker,split=list(test_ids=ids,train_ids="source")),
    file.path(run,"preprocessing.rds"))
  write.csv(metrics,file.path(run,"summary.csv"),row.names=FALSE)
  write.csv(pr,file.path(run,"target_predictions.csv"),row.names=FALSE)
  write.csv(map,file.path(run,"inputs/map.csv"),row.names=FALSE)
  write.table(data.frame(sample=ids,G,check.names=FALSE),file.path(run,"inputs/genotypes.tsv"),
    sep="\t",row.names=FALSE,quote=FALSE)
  result <- run_cl_scores_gwas(run,models=c("svm","rrblup"),block_size=4L)
  stopifnot(all(result$summary$n==16L),all(result$summary$status=="ok"),
    file.exists(file.path(result$output_dir,"predicted_scores.csv")))
  design <- jsonlite::fromJSON(file.path(result$output_dir,"design.json"))
  stopifnot(design$trait=="CL",design$units=="leaves",
    design$n_measured_targets==4L)
  jsonlite::write_json(list(trait="CL",imputation_directory="/synthetic/gwas_panel"),
    file.path(run,"inputs/settings.json"),auto_unbox=TRUE)
  stopifnot(inherits(try(run_cl_scores_gwas(run),silent=TRUE),"try-error"))
  cfg$trait <- "D13C"
  jsonlite::write_json(cfg,file.path(selection,"settings.json"),auto_unbox=TRUE)
  stopifnot(inherits(try(run_cl_scores_gwas(run),silent=TRUE),"try-error"))
})
cat("All-target score mapping, alignment, shared design and adjustment checks passed using mocked statistics. No GWAS fitted.\n")
