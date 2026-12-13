# Tiny synthetic checks only: no project genotypes, PLINK, or prediction training.
source("scripts/arabidopsis_rrblup_gwas.R")
stopifnot(requireNamespace("rrBLUP",quietly=TRUE),requireNamespace("data.table",quietly=TRUE))
set.seed(28)
n <- 32L; m <- 53L
G <- matrix(rbinom(n*m,2,.35),n,m)
G[1,1] <- NA_real_
G[2,2] <- 1
ids <- paste0("id",seq_len(n))
markers <- paste0("snp",seq_len(m))
root <- tempfile("rrblup-synthetic-"); dir.create(root)
write_bed <- function(prefix, M) {
  write.table(data.frame(ids,ids,0,0,0,-9),paste0(prefix,".fam"),quote=FALSE,row.names=FALSE,col.names=FALSE)
  write.table(data.frame(1,markers[seq_len(ncol(M))],0,seq_len(ncol(M)),"A","C"),
              paste0(prefix,".bim"),quote=FALSE,row.names=FALSE,col.names=FALSE)
  con <- file(paste0(prefix,".bed"),"wb"); on.exit(close(con))
  writeBin(as.raw(c(108,27,1)),con)
  for(j in seq_len(ncol(M))) {
    codes <- ifelse(is.na(M[,j]),1L,c(3L,2L,0L)[M[,j]+1L])
    codes <- c(codes,rep(0L,ceiling(nrow(M)/4)*4-nrow(M)))
    bytes <- colSums(matrix(codes,4)*c(1L,4L,16L,64L))
    writeBin(as.raw(bytes),con)
  }
}
write_bed(file.path(root,"source_qc"),G)
write_bed(file.path(root,"source_ld"),G[,1:25])
b <- bed_open(file.path(root,"source_qc"))
stopifnot(identical(bed_block(b,1,m),G),identical(bed_block(b,9,7),G[,9:15]))
close(b$con)
# Decode non-multiple-of-four samples and padding independently.
small <- G[1:31,1:3]; saved_ids <- ids; ids <- ids[1:31]
write_bed(file.path(root,"padding"),small); ids <- saved_ids
b <- bed_open(file.path(root,"padding")); stopifnot(identical(bed_block(b,1,3),small));close(b$con)
ld <- bed_open(file.path(root,"source_ld")); K <- source_kinship(ld,7L); close(ld$con)
expected_K <- rrBLUP::A.mat(G[,1:25]-1, min.MAF=0, max.missing=1, impute.method="mean")
stopifnot(isTRUE(all.equal(unname(K),unname(expected_K),tolerance=1e-10)))
X <- cbind(1,eigen(K,symmetric=TRUE)$vectors[,1:3])
y <- rnorm(n) + .8*G[,4]
null <- null_projection(y,X,K)
Z <- center_observed(G)$Z
imputed <- sweep(Z,2,colMeans(G,na.rm=TRUE),"+")
rownames(imputed) <- ids
colnames(imputed) <- markers
geno <- data.frame(marker=markers,chrom=1,pos=seq_len(m),t(imputed-1),check.names=FALSE)
reference <- rrBLUP::GWAS(data.frame(line=ids,outcome=y),geno,K=K,n.PC=3,
                         min.MAF=0,P3D=TRUE,plot=FALSE)
scan <- scan_block(G,null)
stopifnot(max(abs(scan$p_value-10^(-reference$outcome)))<1e-7)
blocks <- rbind(scan_block(G[,1:13],null),scan_block(G[,14:m],null))
stopifnot(isTRUE(all.equal(scan,blocks,tolerance=1e-10,check.attributes=FALSE)))
stopifnot(all(is.na(scan_block(matrix(0,n,1),null)$p_value)))
# End-to-end tiny BED -> saved association, preserving marker IDs and all rows.
write.csv(data.frame(sample=ids,FT10=y),file.path(root,"source_training_phenotypes.csv"),row.names=FALSE)
write.table(X,file.path(root,"covariates.txt"),quote=FALSE,row.names=FALSE,col.names=FALSE)
run_rrblup_gwas(root,7L)
actual <- read.delim(file.path(root,"gwas.assoc.txt"))
stopifnot(identical(actual$rs,markers),nrow(actual)==m,
          max(abs(actual$p_value-scan$p_value))<1e-7)
# The same calculation must work with an explicit non-FT10 outcome column.
write.csv(data.frame(sample=ids,P31=y),file.path(root,"source_training_phenotypes.csv"),row.names=FALSE)
run_rrblup_gwas(root,11L,trait="P31")
p31 <- read.delim(file.path(root,"gwas.assoc.txt"))
stopifnot(max(abs(p31$p_value-scan$p_value))<1e-7,
          identical(readRDS(file.path(root,"gwas_null.rds"))$trait,"P31"))
unlink(root,recursive=TRUE)
cat("Synthetic BED decoding, kinship, block invariance and rrBLUP GWAS equivalence passed. No project data used.\n")
