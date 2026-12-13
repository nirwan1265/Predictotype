# QC and LD report only: no model fitting, GWAS, imputation or test-set selection.
# From repository root: source("examples/arabidopsis_1001_qc_ld.R")
source("R/preprocessing.R")

run_1001_qc_ld <- function(
    data_dir = Sys.getenv("ARAB1001_DATA_DIR",
      "/Users/nirwantandukar/Documents/Research/data/Arabidopsis/1001_Genomes_Data"),
    plink = Sys.getenv("PLINK_BIN", unname(Sys.which("plink"))),
    maf = 0.01, max_missing = 0.05, window_kb = 50L, step = 5L, r2 = 0.8,
    memory_mb = 8000L, threads = 2L) {
  if (!nzchar(plink) || !file.exists(plink)) stop("Set PLINK_BIN to your PLINK 1.9 executable.")
  plink <- normalizePath(plink)
  ver <- system2(plink,"--version",stdout=TRUE,stderr=TRUE)
  if (!any(grepl("PLINK v1\\.9",ver))) stop("This script requires PLINK 1.9, not PLINK 2.")
  stopifnot(length(maf)==1L,maf>0,maf<0.5,max_missing>=0,max_missing<=1,
    window_kb>0,step>0,r2>0,r2<1,memory_mb>0,threads>=1)
  prefix <- file.path(normalizePath(data_dir),"arabidopsis_1001")
  inputs <- paste0(prefix,c(".bed",".bim",".fam"))
  phenotype_file <- file.path(data_dir,"arapheno_261_FT10.csv")
  stopifnot(all(file.exists(c(inputs,phenotype_file))))
  fam <- utils::read.table(inputs[3],colClasses="character",header=FALSE)
  stopifnot(ncol(fam)==6,!anyDuplicated(fam$V2),all(nzchar(fam$V2)))
  ph <- utils::read.csv(phenotype_file,colClasses="character",check.names=FALSE)
  stopifnot(all(c("accession_id","phenotype_value") %in% names(ph)))
  v <- suppressWarnings(as.numeric(ph$phenotype_value))
  if(any(!is.finite(v) & !is.na(ph$phenotype_value) &
    !ph$phenotype_value %in% c("","NA","nan"))) stop("Unexpected phenotype values.")
  ph$value <- v
  ph <- ph[is.finite(v) & v != -9,,drop=FALSE]
  # Only identical observed values may be collapsed; never choose one conflicting replicate.
  for (id in unique(ph$accession_id[duplicated(ph$accession_id)]))
    if(length(unique(ph$value[ph$accession_id==id]))!=1L) stop("Conflicting duplicate phenotype: ",id)
  duplicate_rows <- ph[duplicated(ph$accession_id),,drop=FALSE]
  ph <- ph[!duplicated(ph$accession_id),,drop=FALSE]
  eligible <- fam[fam$V2 %in% ph$accession_id,,drop=FALSE]
  ids <- eligible$V2
  if(length(ids)<20) stop("Too few matching observed samples.")
  count_lines <- function(file) {
    con<-file(file,"r");on.exit(close(con));n<-0
    repeat {z<-readLines(con,n=100000L,warn=FALSE);if(!length(z)) break;n<-n+length(z)}
    n
  }
  total_markers <- count_lines(inputs[2])
  out <- tempfile("1001-ft10-qc-ld-",tmpdir=data_dir)
  if(!dir.create(out)) stop("Cannot create output directory.")
  message("QC/LD output: ",out)
  utils::write.csv(duplicate_rows,file.path(out,"collapsed_duplicate_phenotypes.csv"),row.names=FALSE)
  utils::write.csv(data.frame(sample=setdiff(fam$V2,ph$accession_id)),
    file.path(out,"genotypes_without_observed_FT10.csv"),row.names=FALSE)
  utils::write.csv(data.frame(sample=setdiff(ph$accession_id,fam$V2)),
    file.path(out,"phenotypes_without_genotypes.csv"),row.names=FALSE)
  matched <- data.frame(FID=eligible$V1,IID=ids,FT10=ph$value[match(ids,ph$accession_id)])
  utils::write.csv(matched,file.path(out,"matched_FT10.csv"),row.names=FALSE)
  saveRDS(list(seeds=123:127,train_fraction=0.8,phenotype="AraPheno 261 FT10",
    maf=maf,max_missing=max_missing,window_kb=window_kb,step=step,r2=r2,
    plink_version=ver,plink=plink,memory_mb=memory_mb,threads=threads,
    note="No HWE filter in this inbred panel. No imputation. LD/MAF/missingness learned on training samples only."),
    file.path(out,"config.rds"))
  info <- file.info(c(inputs,phenotype_file))
  utils::write.csv(data.frame(file=c(inputs,phenotype_file),bytes=info$size,modified=as.character(info$mtime)),
    file.path(out,"input_files.csv"),row.names=FALSE)
  writeLines(ver,file.path(out,"plink_version.txt"))
  file.copy("examples/arabidopsis_1001_qc_ld.R",out)
  on.exit(writeLines(capture.output(utils::sessionInfo()),file.path(out,"sessionInfo.txt")),add=TRUE)
  rows <- list()
  for(i in 1:5) {
    seed <- 122L+i
    train <- .gp_seed(seed,sample(ids,floor(0.8*length(ids))))
    test <- setdiff(ids,train)
    stopifnot(!length(intersect(train,test)))
    dir <- file.path(out,sprintf("split_%02d_seed_%d",i,seed));dir.create(dir)
    keep <- file.path(dir,"train.keep")
    utils::write.table(eligible[match(train,ids),1:2],keep,quote=FALSE,row.names=FALSE,col.names=FALSE)
    utils::write.table(eligible[match(test,ids),1:2],file.path(dir,"test.keep"),quote=FALSE,row.names=FALSE,col.names=FALSE)
    utils::write.csv(data.frame(sample=c(train,test),set=c(rep("train",length(train)),rep("test",length(test)))),
      file.path(dir,"sample_split.csv"),row.names=FALSE)
    output_prefix <- file.path(dir,"training_qc_ld")
    # PLINK filtering precedes pruning. --keep excludes test samples from all calculations.
    args <- c("--bfile",prefix,"--keep",keep,"--chr-set","5","--autosome",
      "--maf",as.character(maf),"--geno",as.character(max_missing),
      "--write-snplist","--indep-pairwise",paste0(window_kb,"kb"),as.character(step),as.character(r2),
      "--keep-allele-order","--memory",as.character(memory_mb),"--threads",as.character(threads),
      "--out",output_prefix)
    writeLines(paste(shQuote(plink),paste(shQuote(args),collapse=" ")),file.path(dir,"command.txt"))
    message(sprintf("Split %d/5: %d train / %d test; computing training QC and LD",i,length(train),length(test)))
    status <- system2(plink,shQuote(args),stdout=file.path(dir,"console.txt"),stderr=file.path(dir,"stderr.txt"))
    if(status!=0) stop("PLINK failed on split ",i,"; inspect console.txt, stderr.txt and .log in ",dir)
    required<-paste0(output_prefix,c(".snplist",".prune.in",".prune.out"))
    if(!all(file.exists(required))) stop("Missing PLINK output in ",dir)
    qc<-count_lines(required[1]);kept<-count_lines(required[2]);removed<-count_lines(required[3])
    if(qc!=kept+removed) stop("QC and LD counts do not reconcile; inspect ",dir)
    rows[[i]]<-data.frame(split=i,seed=seed,n_train=length(train),n_test=length(test),
      starting_markers=total_markers,qc_pass=qc,qc_removed=total_markers-qc,
      ld_retained=kept,ld_removed=removed,maf=maf,max_missing=max_missing,
      window_kb=window_kb,step=step,r2=r2)
    utils::write.csv(do.call(rbind,rows),file.path(out,"qc_ld_report.csv"),row.names=FALSE)
    print(rows[[i]],row.names=FALSE)
  }
  report<-do.call(rbind,rows)
  message("Report saved to ",out,". No prediction models fitted; no imputation performed.")
  invisible(list(report=report,output_dir=out))
}
arabidopsis_1001_qc_ld <- run_1001_qc_ld()
