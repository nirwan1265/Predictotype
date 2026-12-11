# CL prediction for all targets; scoring only on measured targets: source-only LD vs source-only GWAS; all nine models.
# First run scripts/arabidopsis_cl.py prepare, select, then export.
# In a fresh R session: source("scripts/use_conda_backend.R") before this file.
local({
  prior <- getOption("predictotype.selection_define_only")
  options(predictotype.selection_define_only=TRUE)
  on.exit(options(predictotype.selection_define_only=prior))
  sys.source("examples/arabidopsis_atpoly_ld_gwas_models.R",envir=.GlobalEnv)
})

run_arabidopsis_cl_models <- function(selection_dir=Sys.getenv(
    "ATPOLY_CL_SELECTION_DIR",file.path(path.expand("~"),
    "Documents/Research/data/Arabidopsis/1001_Genomes_Data/atpoly-cl-ld-gwas-comparison"))) {
  .gp_require("jsonlite")
  cfg <- jsonlite::fromJSON(file.path(selection_dir,"settings.json"))
  if(!identical(cfg$trait,"CL") || is.null(cfg$cohort))
    stop("Expected cl selection output; do not use FT10 marker lists")
  message("Cauline leaf number: ",length(cfg$train_ids)," training / ",length(cfg$target_ids)," external test accessions")
  result <- run_atpoly_ld_gwas_models(selection_dir)
  file.copy("examples/arabidopsis_cl_models.R",result$output_dir)
  result
}
if(!isTRUE(getOption("predictotype.cl_define_only",FALSE)))
  cl_models <- run_arabidopsis_cl_models()
