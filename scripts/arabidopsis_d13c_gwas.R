# Exploratory mapping of all AtPoly predicted delta-13C scores, one scan/model.
# Sourcing defines functions only. No prediction fitting or GWAS starts on source().
source("scripts/arabidopsis_rrblup_gwas.R")

.d13c_prediction_outcomes <- function(predictions, metrics, ids, models) {
  if(anyDuplicated(ids) || anyNA(ids)) stop("Invalid target IDs")
  outcomes <- setNames(vector("list",length(models)),models)
  for(model in models) {
    score <- metrics[metrics$model==model,,drop=FALSE]
    if(nrow(score)!=1L || is.na(score$status) || score$status!="ok")
      stop("Requested prediction model did not finish successfully: ",model)
    pr <- predictions[predictions$model==model,,drop=FALSE]
    if(nrow(pr)!=length(ids) || anyDuplicated(pr$sample) || !setequal(pr$sample,ids))
      stop("Missing/duplicate prediction IDs for ",model)
    y <- pr$predicted[match(ids,pr$sample)]
    if(!is.numeric(y) || any(!is.finite(y))) stop("Invalid predicted scores for ",model)
    # Never substitute measured values, or restrict to the measured subset.
    outcomes[[model]] <- y
  }
  as.data.frame(outcomes,row.names=ids,check.names=FALSE)
}

.d13c_score_scans <- function(G,outcomes,map,out,n_pcs=3L,min_maf=.01,block_size=2048L) {
  stopifnot(identical(rownames(G),rownames(outcomes)),identical(colnames(G),map$marker),
    !anyDuplicated(rownames(G)),!anyDuplicated(map$marker),
    nrow(G)>n_pcs+3L,all(is.finite(G)),all(G>=0 & G<=2),
    all(is.finite(as.matrix(outcomes))))
  frequency <- colMeans(G)/2
  keep <- pmin(frequency,1-frequency)>=min_maf & apply(G,2,var)>1e-12
  write.csv(data.frame(marker=map$marker,maf=pmin(frequency,1-frequency),kept=keep),
    file.path(out,"target_marker_qc.csv"),row.names=FALSE)
  G <- G[,keep,drop=FALSE];map <- map[keep,,drop=FALSE]
  if(ncol(G)<n_pcs+2L) stop("Too few variable target markers")
  z <- center_observed(G)
  K <- tcrossprod(z$Z)/sum(2*z$p*(1-z$p))
  eig <- eigen(K,symmetric=TRUE)
  if(sum(eig$values>1e-8)<n_pcs) stop("Insufficient kinship rank")
  X <- cbind(intercept=1,eig$vectors[,seq_len(n_pcs),drop=FALSE])
  rownames(X) <- rownames(G);colnames(X) <- c("intercept",paste0("PC",seq_len(n_pcs)))
  saveRDS(list(K=K,X=X,ids=rownames(G),markers=map$marker),file.path(out,"shared_design.rds"))
  write.csv(data.frame(sample=rownames(outcomes),outcomes),file.path(out,"predicted_scores.csv"),row.names=FALSE)
  rm(z,eig);invisible(gc())
  # A single family across every requested model and retained marker. Failed or
  # untestable scans do not shrink this denominator. Per-model adjustment also saved.
  family_size <- as.double(ncol(G))*ncol(outcomes)
  reports <- list();nulls <- list()
  for(model in names(outcomes)) {
    message("Exploratory predicted-score GWAS: ",model,"; ",nrow(G)," targets / ",ncol(G)," SNPs")
    reports[[model]] <- tryCatch({
      y <- outcomes[[model]]
      if(sd(y)<=0) stop("Constant prediction score cannot be mapped")
      null <- null_projection(y,X,K)
      stats <- do.call(rbind,lapply(seq.int(1,ncol(G),by=block_size),function(first) {
        j <- seq.int(first,min(ncol(G),first+block_size-1L))
        scan_block(G[,j,drop=FALSE],null)
      }))
      rownames(stats) <- NULL
      stats$p_bonferroni_model <- p.adjust(stats$p_value,"bonferroni",n=ncol(G))
      stats$q_bh_model <- p.adjust(stats$p_value,"BH",n=ncol(G))
      stats$p_bonferroni_all_models <- p.adjust(stats$p_value,"bonferroni",n=family_size)
      path <- file.path(out,paste0(model,"_associations.csv"))
      write.csv(cbind(map,stats),path,row.names=FALSE)
      nulls[[model]] <- list(Vu=null$Vu,Ve=null$Ve,df=null$df)
      data.frame(model=model,n=nrow(G),n_snps=ncol(G),n_testable=sum(is.finite(stats$p_value)),
        bonferroni_model_hits=sum(stats$p_bonferroni_model<.05,na.rm=TRUE),
        bonferroni_all_models_hits=sum(stats$p_bonferroni_all_models<.05,na.rm=TRUE),
        status="ok",error="",associations_csv=path)
    },error=function(e) data.frame(model=model,n=nrow(G),n_snps=ncol(G),n_testable=NA_integer_,
      bonferroni_model_hits=NA_integer_,bonferroni_all_models_hits=NA_integer_,
      status="failed",error=conditionMessage(e),associations_csv=NA_character_))
    write.csv(do.call(rbind,reports),file.path(out,"summary.csv"),row.names=FALSE)
    saveRDS(nulls,file.path(out,"null_models.rds"))
  }
  report <- do.call(rbind,reports);rownames(report) <- NULL
  report
}

run_d13c_gwas <- function(model_dir,
    models=c("rrblup","lasso","elastic_net","random_forest","xgboost","svm","dnn","cnn","rnn"),
    block_size=2048L) {
  for(pkg in c("data.table","jsonlite","rrBLUP"))
    if(!requireNamespace(pkg,quietly=TRUE)) stop("Install R package: ",pkg)
  allowed <- c("rrblup","lasso","elastic_net","random_forest","xgboost","svm","dnn","cnn","rnn")
  if(!length(models) || anyNA(models) || anyDuplicated(models) || !all(models %in% allowed))
    stop("Choose unique models among the nine fitted predictors; source_mean is constant")
  stopifnot(length(block_size)==1L,is.finite(block_size),block_size>=1L,block_size==as.integer(block_size))
  model_dir <- normalizePath(model_dir,mustWork=TRUE)
  cfg <- jsonlite::fromJSON(file.path(dirname(model_dir),"settings.json"))
  inputs_cfg <- jsonlite::fromJSON(file.path(model_dir,"inputs","settings.json"))
  if(!identical(cfg$trait,"D13C") || !identical(cfg$selection_arms,"ld") ||
     !identical(cfg$cohort$trait,"D13C") || !identical(inputs_cfg$trait,"D13C"))
    stop("Expected the completed D13C LD prediction run")
  ids <- sort(cfg$target_ids)
  prep <- readRDS(file.path(model_dir,"preprocessing.rds"))
  stopifnot(setequal(ids,cfg$cohort$target_ids),setequal(ids,prep$split$test_ids),
    setequal(cfg$train_ids,prep$split$train_ids),!length(intersect(ids,cfg$train_ids)))
  metrics <- read.csv(file.path(model_dir,"summary.csv"))
  predictions <- read.csv(file.path(model_dir,"target_predictions.csv"),
    colClasses=c("character","character","numeric","numeric"))
  outcomes <- .d13c_prediction_outcomes(predictions,metrics,ids,models)
  # Target observed values are not read or substituted into these score scans.
  path <- file.path(model_dir,"inputs","genotypes.tsv")
  d <- data.table::fread(path,check.names=FALSE,na.strings="NA",colClasses=list(character=1))
  ix <- match(ids,d[[1]])
  if(anyNA(ix) || anyDuplicated(d[[1]])) stop("Target genotype IDs differ")
  G <- as.matrix(d[ix,-1,with=FALSE]);rownames(G) <- ids
  rm(d);invisible(gc())
  map <- read.csv(file.path(model_dir,"inputs","map.csv"),
    colClasses=c("character","character","numeric","character"))
  stopifnot(identical(colnames(G),map$marker),!anyDuplicated(prep$markers))
  j <- match(prep$markers,colnames(G));stopifnot(!anyNA(j))
  G <- G[,j,drop=FALSE];map <- map[j,,drop=FALSE]
  out <- tempfile("d13c-predicted-score-gwas-",tmpdir=model_dir)
  if(!dir.create(out)) stop("Could not create output directory")
  on.exit(writeLines(capture.output(sessionInfo()),file.path(out,"sessionInfo.txt")),add=TRUE)
  design <- list(trait="D13C",units="per mille relative to VPDB",models=models,
    n_targets=length(ids),source_prediction_run=model_dir,selection="ld",
    outcome="Predictions for every target, including the 40 with known values; no observed/predicted mixing",
    marker_scope="Actual retained source-LD prediction panel plus target MAF/variance QC; not a dense whole-genome scan",
    n_pcs=3L,min_maf=.01,block_size=block_size,
    method="Shared target kinship and three genotype PCs; rrBLUP P3D null per model; GLS F tests",
    multiplicity="Per-model Bonferroni/BH and Bonferroni over all requested models x retained markers; untestable markers remain in denominators",
    interpretation="Exploratory mapping of genotype-derived model scores, not independent evidence of delta-13C loci or validation of prediction accuracy. Standard p-value corrections do not remove this circularity or propagate prediction/imputation uncertainty.",
    limitations=c("Kinship uses the scanned panel; proximal contamination may reduce sensitivity.",
      "Model choice follows inspection of 40-target prediction scores; this is exploratory.",
      "No target GWAS phenotype measurements are used; alias/relatedness and imputation limitations remain."))
  jsonlite::write_json(design,file.path(out,"design.json"),auto_unbox=TRUE,pretty=TRUE)
  files <- c(file.path(model_dir,"target_predictions.csv"),file.path(model_dir,"summary.csv"),
    file.path(model_dir,"preprocessing.rds"),file.path(model_dir,"inputs","map.csv"),
    file.path(dirname(model_dir),"settings.json"))
  write.csv(data.frame(file=files,md5=unname(tools::md5sum(files))),file.path(out,"input_checksums.csv"),row.names=FALSE)
  file.copy(c("scripts/arabidopsis_d13c_gwas.R","scripts/arabidopsis_rrblup_gwas.R"),out)
  summary <- .d13c_score_scans(G,outcomes,map,out,block_size=block_size)
  result <- list(summary=summary,output_dir=out)
  saveRDS(result,file.path(out,"results.rds"))
  print(summary,row.names=FALSE)
  message("Saved exploratory D13C score mapping to ",out)
  invisible(result)
}
