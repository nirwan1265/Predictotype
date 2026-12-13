# Observed DTA + all nine predicted scores; no prediction models are retrained.
source("scripts/maize_regional_gwas.R")
model_dir <- Sys.getenv("MAIZE_DTA_RUN",path.expand(
  "~/Documents/Research/data/Maize/Ames_Goodman/maize-dta-regional-transfer-15498688458a5"))
maize_dta_gwas <- run_maize_regional_gwas(model_dir,trait="DTA",window_bp=25000L)

# Add v5 identifiers if the previously downloaded mapping is available.
mapping <- path.expand("~/Downloads/B73v4_to_B73v5.tsv")
if(file.exists(mapping)) {
  status <- system2(path.expand("/opt/anaconda3/envs/predictotype/bin/python"),
    shQuote(c("scripts/add_maize_v5_gene_ids.py",
      "--annotation",file.path(maize_dta_gwas$output_dir,"gene_annotation"),
      "--mapping",mapping,"--output",file.path(maize_dta_gwas$output_dir,"gene_annotation_v5"))))
  if(status!=0L) warning("v5 mapping failed; original v4 GWAS/annotations are saved")
} else message("v5 mapping file not found; v4 gene annotation retained")
maize_dta_gwas$summary
maize_dta_gwas$output_dir
