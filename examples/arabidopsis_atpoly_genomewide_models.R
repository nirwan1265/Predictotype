# Run only AFTER explicitly exporting a genome-wide prediction panel.
# No imputation is launched by this script. Nine model families, one external panel.
local({
  prior <- getOption("predictotype.external_define_only")
  options(predictotype.external_define_only=TRUE)
  on.exit(options(predictotype.external_define_only=prior))
  sys.source("examples/arabidopsis_atpoly_external_models.R",envir=.GlobalEnv)
})
panel <- Sys.getenv("ATPOLY_GENOMEWIDE_PANEL",paste0(
  "/Users/nirwantandukar/Documents/Research/data/Arabidopsis/1001_Genomes_Data/",
  "atpoly-genomewide-imputation/prediction_panel"))
if(!file.exists(file.path(panel,"imputed_dosages.npz")))
  stop("Finish genome-wide imputation, review the counts, and explicitly export a prediction panel before fitting models.")
atpoly_genomewide_models <- run_atpoly_external_models(imputation_dir=panel,scope="genomewide")
