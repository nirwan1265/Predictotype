# Run from the repository root after preparing inputs and selecting a Keras backend.
# 20 fits: rrBLUP, DNN, CNN, RNN on five shared 80/20 splits. No GWAS/tuning.
source("R/preprocessing.R")
source("R/models.R")
source("R/experiments.R")

run_arabidopsis_ft10 <- function(data_dir = Sys.getenv("ATPOLY_DATA_DIR",
    path.expand("~/Downloads/predictotype-atpoly-ft10-10k"))) {
  for (pkg in c("rrBLUP", "keras3")) .gp_require(pkg)
  X <- as.matrix(utils::read.delim(file.path(data_dir,"genotypes.tsv"),
    row.names=1,check.names=FALSE,na.strings="NA"))
  d <- utils::read.delim(file.path(data_dir,"phenotypes.tsv"),colClasses=c("character","numeric"))
  y <- stats::setNames(d$FT10,d$sample)
  map <- utils::read.delim(file.path(data_dir,"map.tsv"),colClasses=c("character","character","numeric","character"))
  stopifnot(is.numeric(X),!anyDuplicated(names(y)),all(is.finite(y)),
    identical(rownames(X),names(y)),identical(colnames(X),map$marker))
  message(sprintf("FT10: %d measured accessions, %d markers before training-only QC",nrow(X),ncol(X)))
  controls <- list(
    dnn=list(epochs=100L,patience=15L,batch_size=32L,learning_rate=0.001,verbose=2L),
    cnn=list(epochs=100L,patience=15L,batch_size=32L,learning_rate=0.001,verbose=2L),
    rnn=list(epochs=100L,patience=15L,batch_size=32L,learning_rate=0.001,verbose=2L))
  out <- tempfile("arabidopsis-ft10-five-splits-",tmpdir=getwd())
  message("Results directory: ",out)
  result <- gp_benchmark(X,y,map=map,encoding="dosage012",
    models=c("rrblup","dnn","cnn","rnn"),seeds=123:127,
    preprocessing=list(max_missing=0.2,min_maf=0.05),controls=controls,tune=FALSE,output_dir=out)
  files <- file.path(data_dir,c("genotypes.tsv","phenotypes.tsv","map.tsv","import.json"))
  utils::write.csv(data.frame(file=files,md5=unname(tools::md5sum(files))),
    file.path(out,"input_checksums.csv"),row.names=FALSE)
  file.copy(c("R/preprocessing.R","R/models.R","R/experiments.R",
    "examples/arabidopsis_ft10_five_splits.R","scripts/prepare_atpoly_ft10.py"),out)
  result$output_dir <- out
  print(result$summary,row.names=FALSE)
  invisible(result)
}
arabidopsis_ft10 <- run_arabidopsis_ft10()
