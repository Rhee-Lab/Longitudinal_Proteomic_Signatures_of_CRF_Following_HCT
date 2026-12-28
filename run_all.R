###
# run_all.R
# Runs the full analysis, generates manuscript figures
#
# To run from the repository root:
#   Rscript run_all.R
#
# Inputs are read from input/ (see input/README.md); everything is written to output/.
# Settings exist in config.R, which common_functions.R sources.
###

source(here::here("common_functions.R"))

# Batch correction and data processing
source(here::here("proteomics_scripts", "proteomics_batch_correction_ComBat.R"))
source(here::here("proteomics_scripts", "proteomics_data_processing.R"))
# GEE longitudinal models: per-visit slopes and within/between decomposition
source(here::here("proteomics_scripts", "VO2peak_longitudinal_model_scripts", "proteomics_longitudinal_model.R"))
source(here::here("proteomics_scripts", "VO2peak_longitudinal_model_scripts", "proteomics_longitudinal_wb_model.R"))
source(here::here("proteomics_scripts", "VO2peak_longitudinal_model_scripts", "proteomics_longitudinal_model_enrichment.R"))
source(here::here("proteomics_scripts", "VO2peak_longitudinal_model_scripts", "proteomics_longitudinal_model_plots.R"))
# Baseline bioimpedance (PBF, PSMM) linear regression
source(here::here("proteomics_scripts", "bioimpedance_linear_regression_scripts", "prot_bioimp_linear_regression.R"))
source(here::here("proteomics_scripts", "bioimpedance_linear_regression_scripts", "prot_bioimp_linear_regression_enrichment.R"))
source(here::here("proteomics_scripts", "bioimpedance_linear_regression_scripts", "prot_bioimp_linear_regression_plots.R"))
# Baseline VO2peak per kg lean body mass sensitivity
source(here::here("proteomics_scripts", "VO2peak_LBM_sensitivity_scripts", "proteomics_VO2peak_LBM_sensitivity.R"))
source(here::here("proteomics_scripts", "VO2peak_LBM_sensitivity_scripts", "proteomics_VO2peak_LBM_sensitivity_enrichment.R"))
source(here::here("proteomics_scripts", "VO2peak_LBM_sensitivity_scripts", "proteomics_VO2peak_LBM_sensitivity_plots.R"))

# Each step starts from the same seed, so a step gives the same result whether it is run
# via this script or on its own
run_step <- function(label, expr) {
  cat("\n==================================================\n")
  cat(label, "\n")
  print(Sys.time())
  set.seed(random_seed)
  force(expr)
  cat("Finished:", label, "\n")
  print(Sys.time())
  invisible(NULL)
}

# Stand-alone scripts (no function wrapper) run in their own environment
run_script <- function(path) {
  set.seed(random_seed)
  source(path, local = new.env())
}

hct_types <- c("ALL", "ALLO", "AUTO")   # ALL = pooled (primary); ALLO / AUTO = stratified


###
# Save job info
###
ensure_dir(get_output_folder())
job_info <- list(
  hct_types = hct_types,
  covars = covars,
  covars_to_remove_at_baseline = covars_to_remove_at_baseline,
  proteomics_lod_filtering_cutoff = proteomics_lod_filtering_cutoff,
  proteomics_low_variance_cutoff = proteomics_low_variance_cutoff,
  gee_corstr = gee_corstr,
  gee_wb_within_method = gee_wb_within_method,
  bioimpedance_outcomes = outcome_variable_list,
  random_seed = random_seed
)
writeLines(paste0(names(job_info), ": ", sapply(job_info, paste, collapse = ", ")),
           con = file.path(get_output_folder(), "proteomics_analysis_job_info.txt"))


###
# 1. Batch correction (LOD filtering + ComBat) and data processing
###
run_step("Batch correction",
         run_proteomics_batch_correction_ComBat(lod_filtering_cutoff = proteomics_lod_filtering_cutoff))

for (job_type in hct_types) {
  run_step(paste("Data processing:", job_type),
           run_proteomics_data_processing(subset_HCT_type = job_type,
                                          low_variance_cutoff = proteomics_low_variance_cutoff))
}


###
# 2. Cohort description (needs the batch correction and data processing outputs)
###
run_step("Assess metadata", run_script(here::here("assess_metadata.R")))


###
# 3. GEE longitudinal models
###
# ALL arm: adjusted for TRANSPLANT_TYPE + TRANSPLANT_TYPE:visit (outputs in *_adj_HCTtype_x_visit
# folders). ALLO / AUTO strata: unadjusted. The ALL arm runs first: the ALLO / AUTO plots
# read its results (ALL-arm concordant protein heatmaps).
for (job_type in hct_types) {
  adj_hct <- job_type == "ALL"

  # Per-visit slopes
  run_step(paste("Per-visit GEE:", job_type), {
    run_proteomics_longitudinal_model(subset_HCT_type = job_type, covars = covars,
                                      adjust_HCT_type_by_visit = adj_hct)
    run_proteomics_longitudinal_model_enrichment(subset_HCT_type = job_type,
                                                 adjust_HCT_type_by_visit = adj_hct)
    run_proteomics_longitudinal_model_plots(subset_HCT_type = job_type,
                                            adjust_HCT_type_by_visit = adj_hct)
  })

  # Within/between decomposition
  run_step(paste("Within/between GEE:", job_type), {
    run_proteomics_longitudinal_wb_model(subset_HCT_type = job_type, covars = covars,
                                         adjust_HCT_type_by_visit = adj_hct)
    run_proteomics_longitudinal_model_enrichment(subset_HCT_type = job_type,
                                                 adjust_HCT_type_by_visit = adj_hct,
                                                 model = "within_between")
    run_proteomics_longitudinal_model_plots(subset_HCT_type = job_type,
                                            adjust_HCT_type_by_visit = adj_hct,
                                            model = "within_between")
  })
}


###
# 4. Baseline bioimpedance (PBF, PSMM) linear regression, ALL arm
###
run_step("Bioimpedance linear regression: ALL", {
  run_biomp_proteomics_linear_regression(subset_HCT_type = "ALL", covars = covars,
                                         covars_to_remove_at_baseline = covars_to_remove_at_baseline,
                                         outcome_variable_list = outcome_variable_list)
  run_bioimp_proteomics_linear_regression_enrichment(subset_HCT_type = "ALL",
                                                     outcome_variable_list = outcome_variable_list)
  run_bioimp_proteomics_linear_regression_plots(subset_HCT_type = "ALL",
                                                outcome_variable_list = outcome_variable_list)
})


###
# 5. Baseline VO2peak per kg lean body mass sensitivity (needs the ALL-arm per-visit GEE)
###
run_step("VO2peak per kg LBM sensitivity", {
  run_proteomics_VO2peak_LBM_sensitivity()
  run_proteomics_VO2peak_LBM_sensitivity_enrichment()
  run_proteomics_VO2peak_LBM_sensitivity_plots()
})


###
# 6. SASP score (needs both GEE models in all three arms)
###
run_step("SASP score analysis",
         run_script(here::here("proteomics_scripts", "proteomics_SASP_score_analysis.R")))

cat("\nAll analyses complete. Outputs in: ", get_output_folder(), "\n")