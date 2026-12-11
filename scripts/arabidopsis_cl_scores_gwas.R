# Exploratory MLM mapping of all AtPoly predicted cauline-leaf-number scores.
# Source-only definitions: no scan or prediction fitting starts on source().
# Reuse the same validated alignment and P3D/GLS engine as the D13C scans.
source("scripts/arabidopsis_d13c_gwas.R")

run_cl_scores_gwas <- function(model_dir,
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
  if(!identical(cfg$trait,"CL") ||
     !identical(basename(inputs_cfg$imputation_directory),"ld_panel") ||
     !identical(cfg$cohort$trait,"CL") || !identical(inputs_cfg$trait,"CL"))
    stop("Expected the completed CL LD prediction run")
  ids <- sort(cfg$target_ids)
  prep <- readRDS(file.path(model_dir,"preprocessing.rds"))
  stopifnot(setequal(ids,cfg$cohort$target_ids),setequal(ids,prep$split$test_ids),
    setequal(cfg$train_ids,prep$split$train_ids),!length(intersect(ids,cfg$train_ids)))
  metrics <- read.csv(file.path(model_dir,"summary.csv"))
  predictions <- as.data.frame(data.table::fread(file.path(model_dir,"target_predictions.csv"),
    select=c("model","sample","predicted"),
    colClasses=list(character=c("model","sample"),numeric="predicted")))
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
  out <- tempfile("cauline-leaf-number-predicted-score-gwas-",tmpdir=model_dir)
  if(!dir.create(out)) stop("Could not create output directory")
  on.exit(writeLines(capture.output(sessionInfo()),file.path(out,"sessionInfo.txt")),add=TRUE)
  design <- list(trait="CL",units="leaves",models=models,
    n_targets=length(ids),n_measured_targets=length(cfg$cohort$evaluation_ids),
    source_prediction_run=model_dir,selection="ld",
    outcome="Predictions for every target, including those with measured values; no observed/predicted mixing",
    marker_scope="Actual retained source-LD prediction panel plus target MAF/variance QC; not a dense whole-genome scan",
    n_pcs=3L,min_maf=.01,block_size=block_size,
    method="Shared target kinship and three genotype PCs; rrBLUP P3D null per model; GLS F tests",
    multiplicity="Per-model Bonferroni/BH and Bonferroni over all requested models x retained markers; untestable markers remain in denominators",
    interpretation="Exploratory mapping of genotype-derived model scores, not independent evidence of cauline-leaf-number loci or validation of prediction accuracy. Standard p-value corrections do not remove this circularity or propagate prediction/imputation uncertainty.",
    limitations=c("Kinship uses the scanned panel; proximal contamination may reduce sensitivity.",
      "Prediction performance was inspected on the measured target subset; this is exploratory.",
      "No target GWAS phenotype measurements are used; alias/relatedness and imputation limitations remain."))
  jsonlite::write_json(design,file.path(out,"design.json"),auto_unbox=TRUE,pretty=TRUE)
  files <- c(file.path(model_dir,"target_predictions.csv"),file.path(model_dir,"summary.csv"),
    file.path(model_dir,"preprocessing.rds"),file.path(model_dir,"inputs","map.csv"),
    file.path(dirname(model_dir),"settings.json"))
  write.csv(data.frame(file=files,md5=unname(tools::md5sum(files))),file.path(out,"input_checksums.csv"),row.names=FALSE)
  file.copy(c("scripts/arabidopsis_cl_scores_gwas.R",
    "scripts/arabidopsis_d13c_gwas.R","scripts/arabidopsis_rrblup_gwas.R"),out)
  summary <- .d13c_score_scans(G,outcomes,map,out,block_size=block_size)
  result <- list(summary=summary,output_dir=out)
  saveRDS(result,file.path(out,"results.rds"))
  print(summary,row.names=FALSE)
  message("Saved exploratory CL score mapping to ",out)
  invisible(result)
}

# Positional annotation only; call after a completed scan. No model fitting.
annotate_cl_scores_hits <- function(gwas_dir, python=Sys.which("python3"),
    gff=file.path(path.expand("~"),"Documents/Research/data/GFF3/Arabidopsis_thaliana.TAIR10.62.gff3")) {
  if(length(python)!=1L || !nzchar(python)) stop("Supply the path to Python 3")
  gwas_dir <- normalizePath(gwas_dir,mustWork=TRUE)
  gff <- normalizePath(gff,mustWork=TRUE)
  args <- c("scripts/annotate_cl_scores_gwas.py","--gwas-dir",gwas_dir,"--gff",gff)
  status <- system2(python,shQuote(args))
  if(status!=0L) stop("Gene annotation failed; inspect the Python error above")
  out <- file.path(gwas_dir,"gene_annotation")
  message("Saved positional gene annotations to ",out)
  invisible(out)
}
