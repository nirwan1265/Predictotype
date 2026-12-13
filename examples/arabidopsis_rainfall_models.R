# BIO12: 1001 -> AtPoly, source-only LD selection; all nine models, fixed settings.
local({
  prior <- getOption("predictotype.external_define_only")
  options(predictotype.external_define_only=TRUE)
  on.exit(options(predictotype.external_define_only=prior))
  sys.source("examples/arabidopsis_atpoly_external_models.R",envir=.GlobalEnv)
})

run_arabidopsis_rainfall_models <- function(selection_dir=Sys.getenv("ATPOLY_RAINFALL_SELECTION_DIR",
    file.path(path.expand("~"),"Documents/Research/data/Arabidopsis/1001_Genomes_Data/atpoly-rainfall-ld"))) {
  .gp_require("jsonlite")
  selection_dir <- normalizePath(selection_dir,mustWork=TRUE)
  cfg <- jsonlite::fromJSON(file.path(selection_dir,"settings.json"))
  stopifnot(identical(cfg$trait,"BIO12"),identical(cfg$selection_arms,"ld"),is.null(cfg$gwas_backend))
  if(!file.exists(file.path(selection_dir,"ld_panel","export_complete.json"))) stop("Run rainfall export first")
  result <- run_atpoly_external_models(imputation_dir=file.path(selection_dir,"ld_panel"),
      source_phenotypes=cfg$source_phenotypes,seed=123L,scope="rainfall-geographic-ld",trait="BIO12")
  result$summary <- cbind(selection="ld",result$summary)
  write.csv(result$summary,file.path(result$output_dir,"summary.csv"),row.names=FALSE)
  saveRDS(result,file.path(result$output_dir,"results.rds"))
  file.copy("examples/arabidopsis_rainfall_models.R",result$output_dir)
  invisible(result)
}
if(!isTRUE(getOption("predictotype.rainfall_define_only",FALSE)))
  rainfall_models <- run_arabidopsis_rainfall_models()
