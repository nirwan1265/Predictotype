# Source-only, bounded-memory P3D mixed-model GWAS.
# rrBLUP estimates the null covariance once; vectorized GLS F tests scan BED blocks.
# No target data are read. Sourcing defines functions without launching analysis.

bed_open <- function(prefix) {
  fam <- data.table::fread(paste0(prefix, ".fam"), header=FALSE, colClasses="character", data.table=FALSE)
  bim <- data.table::fread(paste0(prefix, ".bim"), header=FALSE, colClasses="character", data.table=FALSE)
  stopifnot(ncol(fam)==6L, ncol(bim)==6L, !anyDuplicated(fam[[2]]), !anyDuplicated(bim[[2]]))
  n <- nrow(fam); m <- nrow(bim); stride <- ceiling(n/4)
  path <- paste0(prefix, ".bed")
  if (file.info(path)$size != 3 + stride*m) stop("BED size mismatch: ", path)
  con <- file(path, "rb")
  if (!identical(readBin(con, "raw", 3), as.raw(c(108,27,1)))) {
    close(con); stop("SNP-major PLINK BED required")
  }
  list(con=con, fam=fam, bim=bim, n=n, m=m, stride=stride)
}

bed_block <- function(bed, first, count) {
  stopifnot(first >= 1, count >= 1, first+count-1 <= bed$m)
  seek(bed$con, where=3+(first-1)*bed$stride, origin="start")
  bytes <- as.integer(readBin(bed$con, "raw", bed$stride*count))
  if (length(bytes)!=bed$stride*count) stop("Truncated BED")
  # PLINK two-bit codes 00=A1/A1, 01=missing, 10=A1/A2, 11=A2/A2.
  decoded <- matrix(NA_real_, 4*length(bytes), 1)
  lookup <- c(2, NA_real_, 1, 0)
  for (offset in 0:3) decoded[seq.int(offset+1, length(decoded), by=4)] <-
    lookup[bitwAnd(bitwShiftR(bytes, 2L*offset), 3L)+1L]
  matrix(decoded, nrow=bed$stride*4)[seq_len(bed$n), , drop=FALSE]
}

center_observed <- function(G) {
  means <- colMeans(G, na.rm=TRUE)
  if (any(!is.finite(means))) stop("All-missing marker after source QC")
  Z <- sweep(G, 2, means, "-")
  Z[is.na(Z)] <- 0  # Impute from this source training set only.
  list(Z=Z, p=means/2)
}

source_kinship <- function(bed, block_size) {
  K <- matrix(0, bed$n, bed$n); denominator <- 0
  for (first in seq.int(1, bed$m, by=block_size)) {
    z <- center_observed(bed_block(bed, first, min(block_size, bed$m-first+1)))
    K <- K + tcrossprod(z$Z)
    denominator <- denominator + sum(2*z$p*(1-z$p))
  }
  if (!is.finite(denominator) || denominator<=0) stop("No variable kinship markers")
  K/denominator  # VanRaden/rrBLUP A.mat mean-imputation relationship matrix.
}

null_projection <- function(y, X, K) {
  if (qr(X)$rank != ncol(X) || length(y)<=ncol(X)+1 || any(!is.finite(y)))
    stop("Invalid source phenotype/covariate design")
  fit <- rrBLUP::mixed.solve(y=y, X=X, K=K, return.Hinv=TRUE)
  H <- fit$Hinv; HX <- H %*% X
  P <- H - HX %*% solve(crossprod(X,HX), t(HX))
  P <- (P+t(P))/2
  Py <- drop(P %*% y); sse <- sum(y*Py)
  if (!is.finite(sse) || sse<=0) stop("Degenerate phenotype residual variance")
  list(P=P, Py=Py, sse=sse, df=length(y)-ncol(X)-1L,
       Vu=fit$Vu, Ve=fit$Ve)
}

scan_block <- function(G, null) {
  Z <- center_observed(G)$Z
  PZ <- null$P %*% Z
  information <- colSums(Z*PZ)
  numerator <- drop(crossprod(Z,null$Py))
  tolerance <- 1e-10 * pmax(1, max(abs(null$P))) * pmax(1,colSums(Z^2))
  good <- is.finite(information) & information > tolerance
  beta <- se <- p <- rep(NA_real_, ncol(G))
  residual <- rep(NA_real_, ncol(G))
  residual[good] <- null$sse - numerator[good]^2/information[good]
  # Tiny negative roundoff at a perfect fit is treated as zero; larger errors fail.
  if (any(residual[good] < -1e-8*null$sse)) stop("Negative GLS residual sum of squares")
  residual[good] <- pmax(0,residual[good])
  beta[good] <- numerator[good]/information[good]
  se[good] <- sqrt(residual[good]/null$df/information[good])
  F <- beta[good]^2/se[good]^2
  p[good] <- stats::pf(F, 1, null$df, lower.tail=FALSE)
  data.frame(beta=beta, se=se, p_value=p)
}

run_rrblup_gwas <- function(root, block_size=2048L, trait="FT10") {
  for (pkg in c("rrBLUP","data.table"))
    if (!requireNamespace(pkg, quietly=TRUE)) stop("Install R package: ",pkg)
  stopifnot(length(block_size)==1, is.finite(block_size), block_size>=1)
  src <- bed_open(file.path(root,"source_qc")); on.exit(close(src$con), add=TRUE)
  ld <- bed_open(file.path(root,"source_ld")); on.exit(close(ld$con), add=TRUE)
  if (!identical(src$fam[1:2],ld$fam[1:2])) stop("Kinship/source sample order differs")
  pheno <- read.csv(file.path(root,"source_training_phenotypes.csv"), colClasses=c("character","numeric"))
  if (anyDuplicated(pheno$sample) || !setequal(pheno$sample,src$fam[[2]])) stop("Source phenotype IDs differ")
  if (!trait %in% names(pheno)) stop("Missing source phenotype column: ",trait)
  y <- pheno[[trait]][match(src$fam[[2]], pheno$sample)]
  X <- as.matrix(read.table(file.path(root,"covariates.txt")))
  stopifnot(nrow(X)==src$n, ncol(X)==4L, all(is.finite(X)), all(X[,1]==1))
  message("Building source kinship from ",ld$m," LD markers")
  K <- source_kinship(ld,block_size)
  saveRDS(list(K=K, ids=src$fam[[2]]),file.path(root,"kinship.rds"))
  message("Estimating source-only null mixed model with rrBLUP")
  null <- null_projection(y,X,K)
  saveRDS(list(trait=trait, Vu=null$Vu, Ve=null$Ve, df=null$df, source_ids=src$fam[[2]],
               covariates=X, method="rrBLUP P3D; blockwise GLS F tests"),file.path(root,"gwas_null.rds"))
  capture.output(sessionInfo(),file=file.path(root,"gwas_R_session.txt"))
  temporary <- file.path(root,"gwas.assoc.txt.partial")
  if (file.exists(temporary)) unlink(temporary)
  for (first in seq.int(1,src$m,by=block_size)) {
    count <- min(block_size,src$m-first+1); rows <- seq.int(first,length.out=count)
    statistics <- scan_block(bed_block(src,first,count),null)
    result <- data.frame(rs=src$bim[[2]][rows], chromosome=src$bim[[1]][rows],
      position=src$bim[[4]][rows], counted_allele=src$bim[[5]][rows],statistics)
    data.table::fwrite(result, temporary, sep="\t", append=first>1L, na="NA", quote=FALSE)
    message("Tested ",first+count-1," / ",src$m," SNPs")
  }
  if (!file.rename(temporary,file.path(root,"gwas.assoc.txt"))) stop("Could not finalize association output")
}

if (sys.nframe()==0L) {
  args <- commandArgs(trailingOnly=TRUE)
  if (length(args)<1L || length(args)>3L) stop("Usage: Rscript arabidopsis_rrblup_gwas.R OUTPUT_DIR [BLOCK_SIZE] [TRAIT]")
  run_rrblup_gwas(args[1], if(length(args)>=2L) as.integer(args[2]) else 2048L,
                  if(length(args)>=3L) args[3] else "FT10")
}
