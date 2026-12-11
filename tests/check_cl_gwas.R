# Tiny synthetic association check only: no project data or prediction training.
source("scripts/arabidopsis_cl_gwas.R")
set.seed(192)
G <- matrix(rbinom(36*45,2,.4),36,45,
            dimnames=list(paste0("s",1:36),paste0("v",1:45)))
map <- data.frame(marker=colnames(G),chromosome=1,position=1:45,counted_allele="A")
y <- G[,1]+rnorm(36)
outcomes <- data.frame(observed=y,predicted=y,row.names=rownames(G))
root <- tempfile("cl-gwas-synthetic-");dir.create(root)
r <- .cl_gwas_panel(G,outcomes,map,root,block_size=11L)
a <- read.csv(file.path(root,"paired_associations.csv"))
stopifnot(r$n==36,r$n_snps==45,
          isTRUE(all.equal(a$observed_p,a$predicted_p,tolerance=1e-12)),
          isTRUE(all.equal(a$observed_p_bonferroni,p.adjust(a$observed_p,"bonferroni",n=45))))
K <- readRDS(file.path(root,"shared_design.rds"))$K
reference <- rrBLUP::GWAS(data.frame(line=rownames(G),outcome=y),
  data.frame(marker=colnames(G),chrom=1,pos=1:45,t(G-1),check.names=FALSE),
  K=K,n.PC=3,min.MAF=0,P3D=TRUE,plot=FALSE)
stopifnot(max(abs(a$observed_p-10^(-reference$outcome)))<1e-7)
# Exercise the user-facing runner with synthetic saved predictions and missing labels.
selection_dir <- file.path(root,"selection");dir.create(selection_dir)
comparison_dir <- file.path(selection_dir,"model-comparison-synthetic");dir.create(comparison_dir)
run_dir <- file.path(selection_dir,"ld-model-run");dir.create(run_dir)
dir.create(file.path(run_dir,"inputs"))
eval_ids <- rownames(G)[1:32]
target_file <- file.path(root,"observed_CL.csv")
write.csv(data.frame(sample=eval_ids,CL=y[1:32]),target_file,row.names=FALSE)
jsonlite::write_json(list(trait="CL",target_ids=rownames(G),cohort=list(
  evaluation_ids=eval_ids,target_phenotypes=target_file,
  prespecified_association=list(selection="ld",model="rrblup",n_pcs=3L,min_maf=.01))),
  file.path(selection_dir,"settings.json"),auto_unbox=TRUE)
saveRDS(list(runs=list(ld=run_dir)),file.path(comparison_dir,"comparison.rds"))
write.csv(data.frame(model="rrblup",status="ok"),file.path(run_dir,"summary.csv"),row.names=FALSE)
write.csv(data.frame(model="rrblup",sample=rownames(G),observed=c(y[1:32],rep(NA,4)),predicted=y),
          file.path(run_dir,"target_predictions.csv"),row.names=FALSE)
write.table(data.frame(sample=rownames(G),G,check.names=FALSE),file.path(run_dir,"inputs/genotypes.tsv"),
            sep="\t",row.names=FALSE,quote=FALSE)
write.csv(map,file.path(run_dir,"inputs/map.csv"),row.names=FALSE)
saveRDS(list(markers=colnames(G)),file.path(run_dir,"preprocessing.rds"))
wrapped <- run_cl_gwas(comparison_dir,include_all_targets=TRUE,block_size=11L)
stopifnot(wrapped$summary$n==32L,wrapped$predicted_only_summary$n==36L)
unlink(root,recursive=TRUE)
cat("Paired GWAS uses identical samples, SNPs and design; matches rrBLUP and adjusts p-values.\n")
