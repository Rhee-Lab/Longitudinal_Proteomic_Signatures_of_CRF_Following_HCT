###
# Proteomics linear regression pathway enrichment
# - Continue from longitudinal model fitting with glmgee from glmtoolbox
# - Perform enrichment analysis only (no plotting)
###

library(dplyr)
library(openxlsx)
library(AnnotationDbi)
library(org.Hs.eg.db)
source(here::here("common_functions.R"))
# Seed set in common_functions.R via config.R


###
# To run code as a function:
run_proteomics_longitudinal_model_enrichment <- function(subset_HCT_type, adjust_HCT_type_by_visit = FALSE,
                                                         model = c("per_visit", "within_between")) {
###
# model: "per_visit" (proteomics_longitudinal_model.R) or "within_between"
#   (proteomics_longitudinal_wb_model.R). Selects the input folder, terms and output folder.
model <- match.arg(model)


###
# GEE model terms
# Map raw term names (which contain `:`, invalid in file/folder names) to safe labels
###
gee_terms <- list(
  list(term = "NPX_mean",          label = "NPX_mean"),
  list(term = "NPX_mean:visit6m",  label = "NPX_mean_visit6m"),
  list(term = "NPX_mean:visit12m", label = "NPX_mean_visit12m"),
  # Derived: full marginal protein-VO2peak effect at each follow-up timepoint
  # (= NPX_mean beta + interaction beta; analogous to NPX_mean at Baseline)
  list(term = "abs_slope_6m",      label = "abs_slope_6m"),
  list(term = "abs_slope_12m",     label = "abs_slope_12m")
)


###
# Values
###
input_folder <- get_input_folder()
olink_annotations_filename <- "olink_mapped.csv"
msigdb_cache_folder <- file.path(input_folder, "msigdb_annotations")

output_folder <- get_output_folder()
output_model_results_folder <- folder_prot_gee_results
output_script_folder <- folder_prot_gee_enrich 
gee_results_file_stem <- "Proteomics_GEE_results"

# Within/between model: its own results folder, file and terms (no ":" in names)
if (model == "within_between") {
  gee_terms <- list(
    list(term = "NPX_within",               label = "NPX_within"),
    list(term = "NPX_between",              label = "NPX_between"),
    list(term = "NPX_within_minus_between", label = "NPX_within_minus_between")
  )
  output_model_results_folder <- folder_prot_wb_results
  output_script_folder <- folder_prot_wb_enrich
  gee_results_file_stem <- "Proteomics_GEE_WB_results"
}

summary_list <<- list() # pathway summaries per term
reg_list <<- list()     # regression tables per term


###
# Take into account HCT type subsets
###
if (subset_HCT_type == "ALLO" || subset_HCT_type == "AUTO") {
  # Adjust all relevant file paths and names for ALLO or AUTO subset
  output_model_results_folder <- paste0(subset_HCT_type, "_", output_model_results_folder)
  output_script_folder <- paste0(subset_HCT_type, "_", output_script_folder)
  filename_suffix <- paste0("_", subset_HCT_type)
} else if (subset_HCT_type == "ALL") {
  filename_suffix <- ""
} else {
  stop("Invalid subset_HCT_type specified. Please choose 'ALLO', 'AUTO', or 'ALL'.")
}

# Transplant type x visit sensitivity analysis (ALL only): read and write the
# _adj_HCTtype_x_visit folders written by the model script with the same option
if (adjust_HCT_type_by_visit) {
  if (subset_HCT_type != "ALL") stop("adjust_HCT_type_by_visit = TRUE requires subset_HCT_type = 'ALL'.")
  output_model_results_folder <- paste0(output_model_results_folder, "_adj_HCTtype_x_visit")
  output_script_folder <- paste0(output_script_folder, "_adj_HCTtype_x_visit")
}


###
# Organize Directories
###
output_dir <- file.path(output_folder, output_script_folder)
ensure_dir(output_dir)
ensure_dir(msigdb_cache_folder)


###
# Import GEE Results
###
# Single xlsx containing results for all five terms:
#   NPX_mean, NPX_mean:visit6m, NPX_mean:visit12m (from glmgee summary)
#   abs_slope_6m, abs_slope_12m (simple slopes computed via vcov inside the model script)
gee_results <- read.xlsx(file.path(output_folder, output_model_results_folder,
                                    paste0(gee_results_file_stem, filename_suffix, ".xlsx")))


###
# Import Olink-Protein Mapping
###
olink_mapped <- read.csv(file.path(input_folder, olink_annotations_filename))

olink_mapped <- olink_mapped %>%
  mutate(
    ENTREZID = as.character(ENTREZID),
    OlinkID  = as.character(OlinkID)
  )


###
# Load or download the MSigDB GO:BP (C5:BP) gene sets
###
msig_bp_raw <- get_msigdb_set("C5", "BP", msigdb_cache_folder)
gobp_sets   <<- msig_to_list(msig_bp_raw)

###
# Run Pathway Enrichment per GEE Term
###
for (term_def in gee_terms) {
  term_results <- gee_results %>% filter(term == term_def$term)
  run_pathway_enrichment(term_results, term_def$label, olink_mapped, output_dir, filename_suffix, regr_type = "GEE")
}

build_feature_summary(reg_list, file.path(output_dir, paste0("GEE_Protein_Summary_All_Terms", filename_suffix, ".csv")))

message("\n🎉 GEE LONGITUDINAL PATHWAY ANALYSES COMPLETE 🎉\n")

}


# Only run when executed directly (not when sourced from another script)
if (sys.nframe() == 0L) {
  run_proteomics_longitudinal_model_enrichment(subset_HCT_type = "ALL")
}