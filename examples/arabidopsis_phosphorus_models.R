# P31 external prediction: source-only LD vs source-only GWAS; all nine models.
# First run scripts/arabidopsis_phosphorus.py prepare, select, then export.
# In a fresh R session: source("scripts/use_conda_backend.R") before this file.
local({
  prior <- getOption("predictotype.selection_define_only")
  options(predictotype.selection_define_only=TRUE)
  on.exit(options(predictotype.selection_define_only=prior))
  sys.source("examples/arabidopsis_atpoly_ld_gwas_models.R",envir=.GlobalEnv)
})

run_arabidopsis_phosphorus_models <- function(selection_dir=Sys.getenv(
    "ATPOLY_P31_SELECTION_DIR",file.path(path.expand("~"),
    "Documents/Research/data/Arabidopsis/1001_Genomes_Data/atpoly-p31-ld-gwas-comparison"))) {
  .gp_require("jsonlite")
  cfg <- jsonlite::fromJSON(file.path(selection_dir,"settings.json"))
  if(!identical(cfg$trait,"P31") || is.null(cfg$cohort))
    stop("Expected phosphorus selection output; do not use FT10 marker lists")
  message("Phosphorus: ",length(cfg$train_ids)," training / ",length(cfg$target_ids)," external test accessions")
  result <- run_atpoly_ld_gwas_models(selection_dir)
  file.copy("examples/arabidopsis_phosphorus_models.R",result$output_dir)
  result
}
if(!isTRUE(getOption("predictotype.phosphorus_define_only",FALSE)))
  phosphorus_models <- run_arabidopsis_phosphorus_models()
