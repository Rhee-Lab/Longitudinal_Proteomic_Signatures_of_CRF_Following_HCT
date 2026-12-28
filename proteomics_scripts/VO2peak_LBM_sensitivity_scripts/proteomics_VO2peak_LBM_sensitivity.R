############################################################
## PROTEOMICS: BASELINE VO2peak PER KG LEAN BODY MASS (SENSITIVITY)
## - Rescale Baseline VO2peak from per kg total mass to per kg lean mass (bioimpedance LBM)
## - Fit per-protein OLS for both scalings on the same patients
## - Compare with the Baseline (NPX_mean) term of the primary GEE longitudinal model
##
## Bioimpedance exists at Baseline only, so a GEE with lean-mass-scaled VO2peak is not
## possible. The per-kg OLS on the same patients separates the effect of rescaling (per-kg vs
## per-LBM OLS) from the effect of changing model and covariates (GEE vs per-kg OLS).
############################################################

library(dplyr)
library(tidyr)
library(openxlsx)
source(here::here("common_functions.R"))
source(here::here("config.R"))
# Seed set in common_functions.R via config.R


###
# To run code as a function:
run_proteomics_VO2peak_LBM_sensitivity <- function(covars = lbm_sensitivity_covars,
                                                   gee_adjust_HCT_type_by_visit = TRUE,
                                                   fdr_cutoff = lbm_sensitivity_fdr_cutoff) {
###


###
# Values
###
input_folder  <- get_input_folder()
output_folder <- get_output_folder()
data_processing_folder    <- folder_data_processing
proteomics_input_filename <- "proteomics_data_processed.csv"
patient_metadata_filename <- "proteomics_patient_metadata.csv"
olink_annotations_filename <- "olink_mapped.csv"

# Primary GEE: ALL arm, adjusted for transplant type x visit
gee_folder <- paste0(folder_prot_gee_results,
                     if (isTRUE(gee_adjust_HCT_type_by_visit)) "_adj_HCTtype_x_visit" else "")
gee_file   <- file.path(output_folder, gee_folder, "Proteomics_GEE_results.xlsx")
gee_note   <- paste0("Baseline term NPX_mean; model VO2peak ~ NPX + visit + NPX:visit + ",
                     paste(covars, collapse = " + "),
                     if (isTRUE(gee_adjust_HCT_type_by_visit)) " + TRANSPLANT_TYPE + TRANSPLANT_TYPE:visit" else "",
                     "; all patients and visits, Independence working correlation, sandwich SEs")

output_script_folder <- "prot_LBM_sens"
output_dir <- file.path(output_folder, output_script_folder)
ensure_dir(output_dir)


###
# Import Data
###
prot_measurements <- read.csv(file.path(output_folder, data_processing_folder, proteomics_input_filename))
patient_meta_all  <- read.csv(file.path(output_folder, data_processing_folder, patient_metadata_filename))
olink_mapped      <- read.csv(file.path(input_folder, olink_annotations_filename)) %>%
  mutate(OlinkID = as.character(OlinkID), ENTREZID = as.character(ENTREZID))
if (!file.exists(gee_file)) stop("GEE results not found: ", gee_file, ". Run the proteomics longitudinal model first.")
gee_baseline <- read.xlsx(gee_file) %>% filter(term == "NPX_mean")


###
# Report header and lean-mass rescaling
###
report_file <- file.path(output_dir, "report.txt")
init_residual_report(report_file,
                     script_label    = "proteomics_VO2peak_LBM_sensitivity.R (protein NPX -> Baseline VO2peak per kg vs per kg LBM)",
                     covars          = covars,
                     subset_HCT_type = "ALL")
patient_meta_all <- add_lbm_scaled_vo2peak(patient_meta_all, report_file = report_file)
patient_meta_lbm <- patient_meta_all %>%
  filter(!is.na(VO2peak_Baseline), !is.na(VO2peak_LBM_Baseline))
write_lbm_sensitivity_cohort_report(patient_meta_all, patient_meta_lbm, report_file,
                                    gee_reference_path = file.path(gee_folder, "Proteomics_GEE_results.xlsx"),
                                    gee_reference_note = gee_note)


###
# Fit Baseline OLS: per kg and per kg LBM, same patients
###
prot_baseline <- prot_measurements %>% filter(visit == "Baseline", PTID %in% patient_meta_lbm$PTID)
fits <- run_lbm_sensitivity_fits(prot_baseline, patient_meta_lbm, covars,
                                 id_col = "OlinkID", measurement_col = "NPX_mean",
                                 output_dir = output_dir, report_file = report_file,
                                 script_label = "proteomics",
                                 feature_mapping = olink_mapped)


###
# Compare with the GEE Baseline term
###
names_lut <- lbm_sensitivity_feature_names(unique(c(gee_baseline$OlinkID, fits$perkg$OlinkID)),
                                           olink_mapped, id_col = "OlinkID", name_col = "SYMBOL")
comparison <- compare_baseline_sensitivity(
  gee_baseline, fits$perkg, fits$perLBM, id_col = "OlinkID", names_lut = names_lut,
  sd_outcome_kg  = sd(patient_meta_lbm$VO2peak_Baseline),
  sd_outcome_lbm = sd(patient_meta_lbm$VO2peak_LBM_Baseline),
  fdr_cutoff = fdr_cutoff, unit_names = c("proteins", "assays"))

append_lbm_sensitivity_summary(report_file, comparison)
write_lbm_sensitivity_workbook(comparison, file.path(output_dir, "Comparison_GEE_vs_LBM.xlsx"), fdr_cutoff)

message("\nProteomics VO2peak per kg LBM sensitivity complete: ", output_dir)
invisible(comparison)
}


# Only run when executed directly (not when sourced from another script)
if (sys.nframe() == 0L) {
  run_proteomics_VO2peak_LBM_sensitivity()
}