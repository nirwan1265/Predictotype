# Run from repository root in a fresh R session with the Keras backend configured.
# 30 fits: 5 saved splits x 3 nested SNP densities x rrBLUP/RNN. No GWAS.
source("R/preprocessing.R")
source("R/models.R")
source("R/experiments.R")

# PLINK SNP-major BED: 00=A1/A1, 01=missing, 10=heterozygote, 11=A2/A2.
# Read selected columns only; return A1 dosage, with missing calls as NA.
.read_density_bed <- function(path, n_samples, columns, sample_rows, sample_ids, markers) {
  con <- file(path, "rb"); on.exit(close(con))
  if (!identical(as.integer(readBin(con, "raw", 3L)), c(108L,27L,1L)))
    stop("Expected SNP-major PLINK BED.")
  stride <- ceiling(n_samples / 4)
  X <- matrix(NA_real_, length(sample_rows), length(columns),
    dimnames=list(sample_ids, markers))
  byte <- (sample_rows-1L) %/% 4L + 1L
  shift <- 2L*((sample_rows-1L) %% 4L)
  dosage <- c(2, NA_real_, 1, 0)
  for (j in seq_along(columns)) {
    seek(con, where=3+(columns[j]-1)*stride, origin="start")
    z <- as.integer(readBin(con,"raw",stride))
    if (length(z)!=stride) stop("Truncated BED file.")
    X[,j] <- dosage[bitwAnd(bitwShiftR(z[byte],shift),3L)+1L]
  }
  X
}

run_1001_density <- function(
    qc_dir=Sys.getenv("ARAB1001_QC_DIR", paste0(
      "/Users/nirwantandukar/Documents/Research/data/Arabidopsis/1001_Genomes_Data/",
      "1001-ft10-qc-ld-154987b92dd18")),
    densities=c(10000L,50000L,100000L)) {
  for (pkg in c("rrBLUP","keras3","data.table")) .gp_require(pkg)
  stopifnot(length(densities)>0,!anyNA(densities),all(densities>=2),
    all(densities==as.integer(densities)),!anyDuplicated(densities))
  densities <- sort(as.integer(densities))
  qc_dir <- normalizePath(qc_dir,mustWork=TRUE)
  manifest <- read.csv(file.path(qc_dir,"input_files.csv"),stringsAsFactors=FALSE)
  paths <- manifest$file
  if (!all(file.exists(paths)) || any(file.info(paths)$size != manifest$bytes) ||
      any(as.character(file.info(paths)$mtime) != manifest$modified))
    stop("QC input files changed or are missing; regenerate QC before this comparison.")
  bed <- paths[endsWith(paths,".bed")]; bim <- paths[endsWith(paths,".bim")]
  famfile <- paths[endsWith(paths,".fam")]
  stopifnot(length(bed)==1,length(bim)==1,length(famfile)==1)
  fam <- read.table(famfile,colClasses="character")
  stopifnot(!anyDuplicated(fam$V2))
  map <- as.data.frame(data.table::fread(bim,header=FALSE,select=c(1,2,4),
    colClasses=list(character=c(1,2))))
  names(map) <- c("chromosome","marker","position")
  stopifnot(!anyDuplicated(map$marker),all(is.finite(map$position)))
  if(file.info(bed)$size != 3+ceiling(nrow(fam)/4)*nrow(map)) stop("BED dimensions disagree with BIM/FAM.")
  phen <- read.csv(file.path(qc_dir,"matched_FT10.csv"),colClasses=c("character","character","numeric"))
  stopifnot(!anyDuplicated(phen$IID),all(is.finite(phen$FT10)))
  y <- setNames(phen$FT10,phen$IID)
  cfg <- list(epochs=100L,patience=15L,batch_size=32L,learning_rate=0.001,
    lstm_units=64L,validation_fraction=0.2,verbose=2L)
  out <- tempfile("1001-ft10-density-",tmpdir=dirname(qc_dir)); dir.create(out)
  message("Results directory: ",out)
  saveRDS(list(qc_dir=qc_dir,densities=densities,seeds=123:127,rnn=cfg,
    selection="Nested evenly spaced indices in chromosome/position-sorted training LD pool",
    note="Single-timestep LSTM. No tuning. Outer-training preprocessing; internal early stopping holdout."),
    file.path(out,"settings.rds"))
  file.copy(c("R/preprocessing.R","R/models.R","R/experiments.R",
    "examples/arabidopsis_1001_density.R"),out)
  file.copy(file.path(qc_dir,c("qc_ld_report.csv","input_files.csv","matched_FT10.csv")),out)
  on.exit(writeLines(capture.output(sessionInfo()),file.path(out,"sessionInfo.txt")),add=TRUE)
  rows <- predictions <- list()
  for(i in 1:5) {
    seed <- 122L+i
    src <- file.path(qc_dir,sprintf("split_%02d_seed_%d",i,seed))
    split <- read.csv(file.path(src,"sample_split.csv"),colClasses="character")
    stopifnot(!anyDuplicated(split$sample),all(split$set %in% c("train","test")),
      setequal(split$sample,names(y)),all(split$sample %in% fam$V2))
    train <- split$sample[split$set=="train"]; test <- split$sample[split$set=="test"]
    stopifnot(length(train)>10,length(test)>1,!length(intersect(train,test)))
    pool <- readLines(file.path(src,"training_qc_ld.prune.in"))
    ix <- match(pool,map$marker)
    stopifnot(!anyNA(ix),!anyDuplicated(ix),length(ix)>=max(densities))
    ix <- ix[order(as.integer(map$chromosome[ix]),map$position[ix],map$marker[ix])]
    # Select largest first, then evenly thin that selection for exact nesting.
    sets <- list(); current <- ix
    for(k in rev(densities)) {
      current <- current[round(seq(1,length(current),length.out=k))]
      sets[[as.character(k)]] <- current
    }
    dest <- file.path(out,sprintf("split_%02d_seed_%d",i,seed));dir.create(dest)
    file.copy(file.path(src,"sample_split.csv"),dest)
    for(k in densities) {
      chosen <- sets[[as.character(k)]]; m <- map[chosen,,drop=FALSE]
      key <- paste(i,k,sep="_")
      write.csv(m,file.path(dest,paste0("markers_",k,".csv")),row.names=FALSE)
      message(sprintf("Split %d/5, %d SNPs: reading selected BED columns",i,k))
      ids <- c(train,test)
      X <- .read_density_bed(bed,nrow(fam),chosen,match(ids,fam$V2),ids,m$marker)
      # QC already applied in PLINK on this exact training set. Recheck constant
      # markers and impute from training means, without changing the MAF cutoff.
      p <- .gp_prepare_ids(X,y,train,test,m,"dosage012","all",
        list(max_missing=1,min_maf=0),seed)
      rm(X); invisible(gc())
      if(length(p$markers)!=k) stop("Unexpected marker loss after saved QC: ",key)
      for(model in c("rrblup","rnn")) {
        message(sprintf("Split %d/5, %d SNPs: fitting %s",i,k,model))
        id <- paste(key,model,sep="_")
        rows[[id]] <- tryCatch({
          if(model=="rnn") keras3::clear_session()
          fit <- gp_fit(p,model,seed,if(model=="rnn") cfg else list())
          predictions[[id]] <- cbind(split=i,seed=seed,n_snps=k,model=model,fit$predictions)
          saveRDS(list(control=fit$control,extra=fit$extra,
            history=if(is.null(fit$history)) NULL else fit$history$metrics),
            file.path(dest,paste0(model,"_",k,"_training.rds")))
          metric <- fit$metrics; rm(fit)
          cbind(split=i,seed=seed,n_snps=k,model=model,metric,status="ok",error="")
        },error=function(e) data.frame(split=i,seed=seed,n_snps=k,model=model,
          n=length(test),correlation=NA_real_,rmse=NA_real_,mae=NA_real_,status="failed",error=conditionMessage(e)))
        write.csv(do.call(rbind,rows),file.path(out,"per_split_metrics.csv"),row.names=FALSE)
        if(length(predictions)) write.csv(do.call(rbind,predictions),file.path(out,"test_predictions.csv"),row.names=FALSE)
        print(rows[[id]],row.names=FALSE)
        if(model=="rnn") keras3::clear_session()
        invisible(gc())
      }
      rm(p); invisible(gc())
    }
  }
  per_split <- do.call(rbind,rows)
  summary <- do.call(rbind,lapply(densities,function(k) do.call(rbind,lapply(c("rrblup","rnn"),function(model) {
    d <- per_split[per_split$n_snps==k & per_split$model==model,]; good <- d$status=="ok"
    ans <- data.frame(n_snps=k,model=model,successful_splits=sum(good),failed_splits=sum(!good))
    for(metric in c("correlation","rmse","mae")) {
      v <- d[[metric]][good & is.finite(d[[metric]])]
      ans[[paste0(metric,"_n")]] <- length(v)
      ans[[paste0(metric,"_mean")]] <- if(length(v)) mean(v) else NA_real_
      ans[[paste0(metric,"_sd")]] <- if(length(v)>1) sd(v) else NA_real_
    }
    ans
  }))))
  write.csv(summary,file.path(out,"summary.csv"),row.names=FALSE)
  result <- list(summary=summary,per_split=per_split,output_dir=out)
  saveRDS(result,file.path(out,"results.rds"));print(summary,row.names=FALSE)
  invisible(result)
}
arabidopsis_1001_density <- run_1001_density()
