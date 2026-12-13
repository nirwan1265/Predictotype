# Definitions only. Reuses the existing rrBLUP P3D / GLS association engine.
source("scripts/arabidopsis_d13c_gwas.R")

run_maize_regional_gwas <- function(model_dir,
    fingerprint_dir=path.expand("~/Documents/Research/data/Maize/Ames_Goodman/concordance-20261211-094936"),
    python=path.expand("/opt/anaconda3/envs/predictotype/bin/python"),
    gff=path.expand("~/Documents/Research/data/Maize/Zm-B73-REFERENCE-GRAMENE-4.0_Zm00001d.1.gff3.gz"),
    annotate=TRUE, window_bp=25000L, trait="PH") {
  for(pkg in c("data.table","jsonlite","rrBLUP"))
    if(!requireNamespace(pkg,quietly=TRUE)) stop("Install R package: ",pkg)
  stopifnot(length(window_bp)==1L,is.finite(window_bp),window_bp>=0,window_bp==as.integer(window_bp))
  if(!file.exists(python)) stop("Python executable missing: ",python)
  if(annotate && !file.exists(gff)) stop("GFF3 missing: ",gff)
  model_dir <- normalizePath(model_dir,mustWork=TRUE)
  if(!trait %in% c("PH","DTA")) stop("Supported traits: PH or DTA")
  if(trait=="DTA") {
    manifest_path <- file.path(model_dir,"design.json")
    manifest <- jsonlite::fromJSON(manifest_path)
    stopifnot(identical(manifest$trait,"DTA"),!is.null(manifest$previous_prediction_run))
    inputs <- file.path(normalizePath(manifest$previous_prediction_run,mustWork=TRUE),"inputs")
    phenotype_path <- file.path(model_dir,"phenotypes.csv")
    original <- jsonlite::fromJSON(file.path(inputs,"export_complete.json"))
    stopifnot(original$trait=="PH",identical(original$region,manifest$region))
  } else {
    inputs <- file.path(model_dir,"inputs")
    manifest_path <- file.path(inputs,"export_complete.json")
    manifest <- jsonlite::fromJSON(manifest_path)
    phenotype_path <- file.path(inputs,"phenotypes.csv")
  }
  stopifnot(manifest$design=="regional_transductive_Ames_to_Goodman",manifest$trait==trait,
            as.character(manifest$region$chromosome)=="1")
  prep <- readRDS(file.path(model_dir,"preprocessing.rds"))
  ids <- prep$split$test_ids
  stopifnot(!anyDuplicated(ids),!length(intersect(ids,prep$split$train_ids)))
  ph <- read.csv(phenotype_path)
  stopifnot(!anyDuplicated(ph$sample),all(ids %in% ph$sample))
  ph <- ph[match(ids,ph$sample),]
  stopifnot(all(ph$role=="target_test"),all(is.finite(ph[[trait]])))
  models <- c("rrblup","lasso","elastic_net","random_forest","xgboost","svm","dnn","cnn","rnn")
  predictions <- read.csv(file.path(model_dir,"target_predictions.csv"))
  outcomes <- .d13c_prediction_outcomes(predictions,read.csv(file.path(model_dir,"summary.csv")),ids,models)
  outcomes <- data.frame(observed=ph[[trait]],outcomes,check.names=FALSE)
  rownames(outcomes) <- ids
  d <- data.table::fread(file.path(inputs,"genotypes.tsv"),check.names=FALSE,na.strings="NA")
  stopifnot(!anyDuplicated(d[[1]]),all(ids %in% d[[1]]),!anyDuplicated(prep$markers),
            all(prep$markers %in% names(d)))
  G <- as.matrix(d[match(ids,d[[1]]),prep$markers,with=FALSE]);rm(d)
  rownames(G) <- ids
  map <- read.csv(file.path(inputs,"map.csv"),colClasses=c(marker="character",chromosome="character"))
  stopifnot(!anyDuplicated(map$marker),all(colnames(G) %in% map$marker))
  map <- map[match(colnames(G),map$marker),]
  stopifnot(all(map$chromosome=="1"),all(map$position>=manifest$region$start),
            all(map$position<=manifest$region$end))
  out <- tempfile(paste0("maize-",tolower(trait),"-regional-gwas-"),tmpdir=model_dir)
  stopifnot(dir.create(out))
  message("Results directory: ",out)
  on.exit(writeLines(capture.output(sessionInfo()),file.path(out,"sessionInfo.txt")),add=TRUE)
  writeLines(ids,file.path(out,"target_ids.txt"))
  status <- system2(python,shQuote(c("scripts/maize_gwas_fingerprints.py","--cache",fingerprint_dir,
    "--ids",file.path(out,"target_ids.txt"),"--output",file.path(out,"kinship_genotypes.tsv"))))
  if(status!=0L) stop("Fingerprint export failed; no association scan started")
  kd <- data.table::fread(file.path(out,"kinship_genotypes.tsv"),na.strings="NA",check.names=FALSE)
  stopifnot(identical(as.character(kd[[1]]),as.character(ids)))
  H <- as.matrix(kd[,-1,with=FALSE]);rm(kd)
  qc <- function(A) {
    if(any(!is.na(A) & (!is.finite(A) | A<0 | A>2))) stop("Invalid genotype dosage")
    p <- colMeans(A,na.rm=TRUE)/2
    missing <- colMeans(is.na(A)); v <- apply(A,2,var,na.rm=TRUE)
    keep <- is.finite(p) & is.finite(v) & v>1e-12 & pmin(p,1-p)>=.01 & missing<=.05
    list(keep=keep,table=data.frame(marker=colnames(A),maf=pmin(p,1-p),missing=missing,kept=keep))
  }
  q <- qc(G);write.csv(q$table,file.path(out,"target_marker_qc.csv"),row.names=FALSE)
  G <- G[,q$keep,drop=FALSE];map <- map[q$keep,,drop=FALSE]
  q <- qc(H);write.csv(q$table,file.path(out,"kinship_marker_qc.csv"),row.names=FALSE)
  H <- H[,q$keep,drop=FALSE]
  if(ncol(G)<1L || ncol(H)<10L) stop("Insufficient markers after target QC")
  z <- center_observed(H)
  K <- tcrossprod(z$Z)/sum(2*z$p*(1-z$p))
  eig <- eigen(K,symmetric=TRUE)
  if(sum(eig$values>1e-8)<3L) stop("Insufficient kinship rank")
  X <- cbind(intercept=1,eig$vectors[,1:3,drop=FALSE])
  saveRDS(list(K=K,X=X,ids=ids,kinship_markers=colnames(H),scan_markers=colnames(G)),file.path(out,"shared_design.rds"))
  write.csv(data.frame(sample=ids,outcomes),file.path(out,"outcomes.csv"),row.names=FALSE)
  design <- list(trait=trait,genome_build="AGPv4",region=manifest$region,models=models,
    source_prediction_run=model_dir,n=length(ids),n_snps=ncol(G),window_bp=window_bp,
    method="rrBLUP REML null per outcome; P3D GLS F tests; 3 PCs and kinship from chromosomes 2-10 fingerprints",
    marker_scope="Source-retained regional prediction panel, then target MAF >= 0.01, missingness <= 0.05 and variance QC. Not all variants in the region.",
    missing_genotypes="Association cohort observed means; no change to previously fitted prediction models",
    multiplicity="Observed: within-scan Bonferroni. Predicted: Bonferroni over nine models x retained SNPs. Within-scan Bonferroni and BH also exported.",
    limitations=c("Predicted-score associations are circular, exploratory model explanations, not independent phenotype discoveries.",
      "Goodman genotypes were used to impute Ames: transductive transfer, not independent external validation.",
      "Fingerprint kinship is sparse and not LD-pruned; structure adjustment is approximate.",
      "Genome build/identity and regional imputation limitations persist; uncertainty is not propagated.",
      "Positional annotation does not establish causal genes or functional effects."))
  jsonlite::write_json(design,file.path(out,"design.json"),pretty=TRUE,auto_unbox=TRUE)
  input_files <- c(file.path(model_dir,c("target_predictions.csv","preprocessing.rds")),
                   file.path(inputs,c("map.csv","genotypes.tsv")),phenotype_path,manifest_path,
                   file.path(fingerprint_dir,c("source_fingerprint.npz","target_fingerprint.npz")))
  write.csv(data.frame(file=input_files,md5=unname(tools::md5sum(input_files))),file.path(out,"input_checksums.csv"),row.names=FALSE)
  reports <- list();nulls <- list()
  for(model in names(outcomes)) {
    message(if(model=="observed") paste("Observed",trait,"GWAS") else paste("Exploratory predicted-score GWAS:",model),
            "; ",nrow(G)," targets / ",ncol(G)," SNPs")
    reports[[model]] <- tryCatch({
      y <- outcomes[[model]]
      if(sd(y)<=sqrt(.Machine$double.eps)*max(1,max(abs(y)))) stop("Constant/nearly constant outcome; scan skipped")
      null <- null_projection(y,X,K)
      stats <- do.call(rbind,lapply(seq.int(1,ncol(G),by=2048L),function(i) {
        scan_block(G[,i:min(ncol(G),i+2047L),drop=FALSE],null)
      }))
      stats$p_bonferroni_model <- p.adjust(stats$p_value,"bonferroni",n=ncol(G))
      stats$q_bh_model <- p.adjust(stats$p_value,"BH",n=ncol(G))
      stats$p_primary <- p.adjust(stats$p_value,"bonferroni",n=ncol(G)*if(model=="observed") 1 else length(models))
      path <- file.path(out,paste0(model,"_associations.csv"))
      write.csv(cbind(map,stats),path,row.names=FALSE)
      nulls[[model]] <- list(Vu=null$Vu,Ve=null$Ve,df=null$df)
      data.frame(model=model,n=length(ids),n_snps=ncol(G),primary_hits=sum(stats$p_primary<.05,na.rm=TRUE),
                 status="ok",error="",associations_csv=path)
    },error=function(e) data.frame(model=model,n=length(ids),n_snps=ncol(G),primary_hits=NA_integer_,
                                   status="failed_or_skipped",error=conditionMessage(e),associations_csv=""))
    write.csv(do.call(rbind,reports),file.path(out,"summary.csv"),row.names=FALSE)
    saveRDS(nulls,file.path(out,"null_models.rds"))
  }
  file.copy(c("scripts/maize_regional_gwas.R","scripts/maize_gwas_fingerprints.py",
    "scripts/annotate_maize_regional_gwas.py","scripts/arabidopsis_d13c_gwas.R","scripts/arabidopsis_rrblup_gwas.R"),out)
  result <- list(summary=do.call(rbind,reports),output_dir=out)
  saveRDS(result,file.path(out,"results.rds"))
  if(annotate) {
    status <- system2(python,shQuote(c("scripts/annotate_maize_regional_gwas.py","--gwas-dir",out,
      "--gff",gff,"--window-bp",as.character(window_bp))))
    if(status!=0L) warning("Annotation failed; GWAS results saved. Rerun annotation separately.")
  }
  print(result$summary,row.names=FALSE)
  invisible(result)
}
