# Stomatal density: source-only QC/LD, nine models; no GWAS or target-label fitting.
# First run scripts/arabidopsis_stomatal_density.py prepare, select, export.
# In a fresh R session, source("scripts/use_conda_backend.R") before this file.
local({
  prior <- getOption("predictotype.external_define_only")
  options(predictotype.external_define_only=TRUE)
  on.exit(options(predictotype.external_define_only=prior))
  sys.source("examples/arabidopsis_atpoly_external_models.R", envir=.GlobalEnv)
})

run_arabidopsis_stomatal_density_models <- function(selection_dir=Sys.getenv("ATPOLY_STOMATAL_DENSITY_SELECTION_DIR",
    file.path(path.expand("~"), "Documents/Research/data/Arabidopsis/1001_Genomes_Data/atpoly-stomatal-density-ld"))) {
  .gp_require("jsonlite")
  selection_dir <- normalizePath(selection_dir, mustWork=TRUE)
  cfg <- jsonlite::fromJSON(file.path(selection_dir, "settings.json"))
  stopifnot(identical(cfg$trait, "STOMATAL_DENSITY"), identical(cfg$selection_arms, "ld"),
            is.null(cfg$gwas_backend), identical(cfg$cohort$trait, "STOMATAL_DENSITY"))
  if(!file.exists(file.path(selection_dir, "ld_panel", "export_complete.json")))
    stop("Run STOMATAL_DENSITY export first")
  result <- run_atpoly_external_models(imputation_dir=file.path(selection_dir, "ld_panel"),
    source_phenotypes=cfg$source_phenotypes, seed=123L, scope="stomatal-density-genomewide-ld", trait="STOMATAL_DENSITY")
  result$summary <- cbind(selection="ld", result$summary)
  pr <- result$predictions
  stopifnot(setequal(unique(pr$sample), cfg$target_ids))
  for(m in unique(pr$model)) {
    rows <- pr[pr$model==m,,drop=FALSE]
    stopifnot(nrow(rows)==length(cfg$target_ids), !anyDuplicated(rows$sample),
              setequal(rows$sample[!is.na(rows$observed)], cfg$cohort$evaluation_ids))
  }
  # Keep unknown outcomes NA. Separate files distinguish measured evaluation
  # from estimates for targets without observations in this study.
  write.csv(pr[is.na(pr$observed),,drop=FALSE],
    file.path(result$output_dir,"unmeasured_target_predictions.csv"), row.names=FALSE)
  write.csv(pr[!is.na(pr$observed),,drop=FALSE],
    file.path(result$output_dir,"measured_target_predictions.csv"), row.names=FALSE)
  write.csv(result$summary, file.path(result$output_dir,"summary.csv"), row.names=FALSE)
  saveRDS(result, file.path(result$output_dir,"results.rds"))
  file.copy("examples/arabidopsis_stomatal_density_models.R", result$output_dir)
  print(result$summary, row.names=FALSE)
  invisible(result)
}
if(!isTRUE(getOption("predictotype.stomatal_density_define_only", FALSE)))
  stomatal_density_models <- run_arabidopsis_stomatal_density_models()
