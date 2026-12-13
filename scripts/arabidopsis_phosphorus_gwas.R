# Exploratory MLM mapping of all AtPoly predicted phosphorus scores.
# Source-only definitions: no scan or prediction fitting starts on source().
# Reuse the same validated alignment and P3D/GLS engine as the D13C scans.
source("scripts/arabidopsis_d13c_gwas.R")
source("scripts/arabidopsis_cl_gwas.R")

# Preserve completed paired outcomes after another outcome fails. Missing scans
# remain NA, never zero-hit results. This helper reads saved files only.
.p31_incomplete_pair <- function(paired, error) {
  design <- readRDS(file.path(paired,"shared_design.rds"))
  outcomes <- read.csv(file.path(paired,"outcomes.csv"),colClasses=c("character","numeric","numeric"))
  stopifnot(identical(outcomes$sample,as.character(design$ids)))
  statuses <- list();hits <- list()
  for(trait in c("observed","predicted")) {
    file <- file.path(paired,paste0(trait,"_associations.csv"))
    if(file.exists(file)) {
      a <- read.csv(file,check.names=FALSE)
      stopifnot(nrow(a)==length(design$markers),identical(as.character(a$marker),as.character(design$markers)))
      hits[[trait]] <- sum(a$p_bonferroni<.05,na.rm=TRUE)
      statuses[[trait]] <- data.frame(outcome=trait,status="ok",error="",associations_csv=file)
    } else {
      hits[[trait]] <- NA_integer_
      statuses[[trait]] <- data.frame(outcome=trait,status="failed",error=error,associations_csv=NA_character_)
    }
  }
  status <- do.call(rbind,statuses);rownames(status) <- NULL
  write.csv(status,file.path(paired,"scan_status.csv"),row.names=FALSE)
  report <- data.frame(n=length(design$ids),n_snps=length(design$markers),
    observed_bonferroni_hits=hits$observed,predicted_bonferroni_hits=hits$predicted,
    shared_bonferroni_markers=NA_integer_,p_rank_correlation=NA_real_,
    direction_agreement_at_observed_hits=NA_real_,
    observed_status=status$status[status$outcome=="observed"],
    predicted_status=status$status[status$outcome=="predicted"],
    comparison_status="incomplete",error=error)
  write.csv(report,file.path(paired,"comparison_summary.csv"),row.names=FALSE)
  report
}

run_phosphorus_gwas <- function(model_dir,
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
  if(!identical(cfg$trait,"P31") ||
     !identical(basename(inputs_cfg$imputation_directory),"ld_panel") ||
     !identical(cfg$cohort$trait,"P31") || !identical(inputs_cfg$trait,"P31"))
    stop("Expected the completed P31 LD prediction run")
  ids <- sort(cfg$target_ids)
  prep <- readRDS(file.path(model_dir,"preprocessing.rds"))
  stopifnot(setequal(ids,cfg$cohort$target_ids),setequal(ids,prep$split$test_ids),
    setequal(cfg$train_ids,prep$split$train_ids),!length(intersect(ids,cfg$train_ids)))
  metrics <- read.csv(file.path(model_dir,"summary.csv"))
  predictions <- as.data.frame(data.table::fread(file.path(model_dir,"target_predictions.csv"),
    select=c("model","sample","predicted"),
    colClasses=list(character=c("model","sample"),numeric="predicted")))
  outcomes <- .d13c_prediction_outcomes(predictions,metrics,ids,models)
  # Read measured P31 only for a separate paired comparison, never into scores.
  actual <- read.csv(cfg$cohort$target_phenotypes,colClasses=c("character","numeric"))
  stopifnot(!anyDuplicated(actual$sample),setequal(actual$sample,ids),
    all(is.finite(actual$P31)),all(actual$P31!=-9))
  observed <- actual$P31[match(ids,actual$sample)]
  all_predictions <- as.data.frame(data.table::fread(file.path(model_dir,"target_predictions.csv"),
    select=c("model","sample","observed","predicted"),colClasses=list(character=c("model","sample"))))
  baseline <- .d13c_prediction_outcomes(all_predictions,metrics,ids,"rrblup")$rrblup
  labels <- all_predictions[all_predictions$model=="rrblup",]
  stopifnot(isTRUE(all.equal(observed,labels$observed[match(ids,labels$sample)],tolerance=1e-12)))
  score_qc <- data.frame(model=names(outcomes),n=length(ids),
    n_unique=vapply(outcomes,function(y) length(unique(y)),integer(1)),
    sd=vapply(outcomes,stats::sd,numeric(1)))
  score_qc$constant <- score_qc$n_unique==1L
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
  out <- tempfile("phosphorus-predicted-score-gwas-",tmpdir=model_dir)
  if(!dir.create(out)) stop("Could not create output directory")
  write.csv(score_qc,file.path(out,"prediction_score_qc.csv"),row.names=FALSE)
  on.exit(writeLines(capture.output(sessionInfo()),file.path(out,"sessionInfo.txt")),add=TRUE)
  design <- list(trait="P31",units="original concentration units; physical unit unverified",models=models,
    n_targets=length(ids),n_measured_targets=length(ids),
    source_prediction_run=model_dir,selection="ld",
    outcome="Predictions for every target, including those with measured values; no observed/predicted mixing",
    marker_scope="Actual retained source-LD prediction panel plus target MAF/variance QC; not a dense whole-genome scan",
    n_pcs=3L,min_maf=.01,block_size=block_size,
    method="Shared target kinship and three genotype PCs; rrBLUP P3D null per model; GLS F tests",
    multiplicity="Per-model Bonferroni/BH and Bonferroni over all requested models x retained markers; untestable markers remain in denominators",
    interpretation="Exploratory mapping of genotype-derived model scores, not independent evidence of phosphorus loci or validation of prediction accuracy. Standard p-value corrections do not remove this circularity or propagate prediction/imputation uncertainty.",
    limitations=c("Kinship uses the scanned panel; proximal contamination may reduce sensitivity.",
      "Prediction performance was inspected on the measured target subset; this is exploratory.",
      "Measured target P31 values are used only in the separate paired scan, never substituted into prediction scores.",
      "P31 is present in AtPoly. All targets have measured outcomes. This is not a missing-trait prediction experiment.",
      "Source replicate means, physical concentration units and cross-study measurement provenance remain limitations."),
    paired_scan="Measured P31 versus rrBLUP-predicted P31 on the same targets; within-scan Bonferroni/BH",
    constant_score_policy="Constant predictions remain in the requested-model correction family and are reported as not_testable")
  jsonlite::write_json(design,file.path(out,"design.json"),auto_unbox=TRUE,pretty=TRUE)
  files <- c(file.path(model_dir,"target_predictions.csv"),file.path(model_dir,"summary.csv"),
    file.path(model_dir,"preprocessing.rds"),file.path(model_dir,"inputs","map.csv"),
    file.path(dirname(model_dir),"settings.json"),cfg$cohort$target_phenotypes)
  write.csv(data.frame(file=files,md5=unname(tools::md5sum(files))),file.path(out,"input_checksums.csv"),row.names=FALSE)
  file.copy(c("scripts/arabidopsis_phosphorus_gwas.R",
    "scripts/arabidopsis_d13c_gwas.R","scripts/arabidopsis_rrblup_gwas.R",
    "scripts/arabidopsis_cl_gwas.R"),out)
  summary <- .d13c_score_scans(G,outcomes,map,out,block_size=block_size)
  known_constant <- summary$model %in% score_qc$model[score_qc$constant]
  stopifnot(all(summary$status[known_constant]=="failed"))
  summary$status[known_constant] <- "not_testable"
  write.csv(summary,file.path(out,"summary.csv"),row.names=FALSE)
  paired <- file.path(out,"paired_measured_targets");dir.create(paired)
  y <- data.frame(observed=observed,predicted=baseline,row.names=ids)
  write.csv(data.frame(sample=ids,y),file.path(paired,"outcomes.csv"),row.names=FALSE)
  paired_summary <- tryCatch(
    .cl_gwas_panel(G,y,map,paired,n_pcs=3L,min_maf=.01,block_size=block_size),
    error=function(e) {
      message("Paired scan incomplete; preserving completed outcomes: ",conditionMessage(e))
      .p31_incomplete_pair(paired,conditionMessage(e))
    })
  result <- list(summary=summary,paired_summary=paired_summary,output_dir=out)
  saveRDS(result,file.path(out,"results.rds"))
  print(summary,row.names=FALSE)
  message("Saved exploratory P31 score mapping to ",out)
  invisible(result)
}

# Recover the known interrupted rrBLUP paired scan without fitting or rescanning.
recover_phosphorus_gwas <- function(gwas_dir) {
  gwas_dir <- normalizePath(gwas_dir,mustWork=TRUE)
  design <- jsonlite::fromJSON(file.path(gwas_dir,"design.json"))
  if(!identical(design$trait,"P31") || !identical(design$selection,"ld"))
    stop("Expected phosphorus LD GWAS output")
  summary <- read.csv(file.path(gwas_dir,"summary.csv"))
  stopifnot(nrow(summary)==length(design$models),setequal(summary$model,design$models))
  rr <- summary[summary$model=="rrblup",]
  if(nrow(rr)!=1L || rr$status!="failed" || rr$error!="Degenerate phenotype residual variance")
    stop("Recovery expects the recorded rrBLUP residual-variance failure; inspect this run first")
  paired <- file.path(gwas_dir,"paired_measured_targets")
  stopifnot(file.exists(file.path(paired,"observed_associations.csv")),
    !file.exists(file.path(paired,"predicted_associations.csv")))
  paired_summary <- .p31_incomplete_pair(paired,rr$error)
  result <- list(summary=summary,paired_summary=paired_summary,output_dir=gwas_dir)
  saveRDS(result,file.path(gwas_dir,"results.rds"))
  writeLines(capture.output(sessionInfo()),file.path(gwas_dir,"recovery_sessionInfo.txt"))
  file.copy("scripts/arabidopsis_phosphorus_gwas.R",file.path(gwas_dir,"recovery_script.R"),overwrite=TRUE)
  message("Recovered completed results; rrBLUP remains failed. No models or GWAS rerun.")
  invisible(result)
}

# Positional annotation only; call after a completed scan. No model fitting.
annotate_phosphorus_hits <- function(gwas_dir, python=Sys.which("python3"),
    gff=file.path(path.expand("~"),"Documents/Research/data/GFF3/Arabidopsis_thaliana.TAIR10.62.gff3")) {
  if(length(python)!=1L || !nzchar(python)) stop("Supply the path to Python 3")
  gwas_dir <- normalizePath(gwas_dir,mustWork=TRUE)
  gff <- normalizePath(gff,mustWork=TRUE)
  args <- c("scripts/annotate_phosphorus_gwas.py","--gwas-dir",gwas_dir,"--gff",gff)
  status <- system2(python,shQuote(args))
  if(status!=0L) stop("Gene annotation failed; inspect the Python error above")
  out <- file.path(gwas_dir,"gene_annotation")
  message("Saved positional gene annotations to ",out)
  invisible(out)
}
