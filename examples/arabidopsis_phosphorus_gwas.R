# Run from the repository root. Reuse saved LD predictions; no model retraining.
source("scripts/arabidopsis_phosphorus_gwas.R")

phosphorus_selection_dir <- Sys.getenv("ATPOLY_P31_SELECTION_DIR",unset=path.expand(
  "~/Documents/Research/data/Arabidopsis/1001_Genomes_Data/atpoly-p31-ld-gwas-comparison"))
phosphorus_model_dir <- file.path(phosphorus_selection_dir,
  "atpoly-p31-genomewide-ld-external-models-154981da86d19")

phosphorus_gwas <- run_phosphorus_gwas(phosphorus_model_dir)
print(phosphorus_gwas$summary)
print(phosphorus_gwas$paired_summary)
phosphorus_annotation <- annotate_phosphorus_hits(phosphorus_gwas$output_dir)
cat("GWAS results:",phosphorus_gwas$output_dir,"\n",
    "Score and measured-target gene annotations:",phosphorus_annotation,"\n")
