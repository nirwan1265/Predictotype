# Run from the repository root. Uses saved predictions; no model retraining.
source("scripts/arabidopsis_cl_gwas.R")
source("scripts/arabidopsis_cl_scores_gwas.R")

cl_selection_dir <- Sys.getenv("ATPOLY_CL_SELECTION_DIR", unset = path.expand(
  "~/Documents/Research/data/Arabidopsis/1001_Genomes_Data/atpoly-cl-ld-gwas-comparison"))
cl_model_dir <- file.path(cl_selection_dir,
  "atpoly-cl-genomewide-ld-external-models-1549837fca68a")
cl_comparison_dir <- file.path(cl_selection_dir, "model-comparison-154986a715abe")

required <- c(file.path(cl_comparison_dir,"comparison.rds"),
  file.path(cl_model_dir,c("summary.csv","target_predictions.csv","preprocessing.rds",
    "inputs/genotypes.tsv","inputs/map.csv","inputs/settings.json")))
if (!all(file.exists(required))) stop("Missing saved CL inputs: ",
  paste(required[!file.exists(required)],collapse=", "))

# Original pre-specified comparison: measured and rrBLUP scores on the same 86 IDs.
cl_gwas <- run_cl_gwas(cl_comparison_dir, include_all_targets=FALSE)

# Separate exploratory scans: all nine model scores on all 194 targets.
cl_scores_gwas <- run_cl_scores_gwas(cl_model_dir)
cl_scores_annotation <- annotate_cl_scores_hits(cl_scores_gwas$output_dir)

print(cl_gwas$summary)
print(cl_scores_gwas$summary)
cat("Paired measured/rrBLUP scans:",cl_gwas$output_dir,"\n",
    "All-model score scans:",cl_scores_gwas$output_dir,"\n",
    "All-model gene annotations:",cl_scores_annotation,"\n")
