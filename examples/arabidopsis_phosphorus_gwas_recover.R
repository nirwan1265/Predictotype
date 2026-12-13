# Recover the completed scans from the interrupted run; no model fitting/GWAS.
source("scripts/arabidopsis_phosphorus_gwas.R")
phosphorus_interrupted_dir <- file.path(Sys.getenv("ATPOLY_P31_SELECTION_DIR",unset=path.expand(
  "~/Documents/Research/data/Arabidopsis/1001_Genomes_Data/atpoly-p31-ld-gwas-comparison")),
  "atpoly-p31-genomewide-ld-external-models-154981da86d19",
  "phosphorus-predicted-score-gwas-1549867b6bfec")
phosphorus_gwas <- recover_phosphorus_gwas(phosphorus_interrupted_dir)
phosphorus_annotation <- annotate_phosphorus_hits(phosphorus_gwas$output_dir)
print(phosphorus_gwas$summary)
print(phosphorus_gwas$paired_summary)
cat("Annotations:",phosphorus_annotation,"\n")
