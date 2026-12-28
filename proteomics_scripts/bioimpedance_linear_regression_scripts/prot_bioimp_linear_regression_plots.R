###
# Proteomics vs Baseline bioimpedance (PBF, PSMM) linear regression plots
###
library(dplyr)
library(openxlsx)
library(ggplot2)
source(here::here("common_functions.R"))
# Seed set in common_functions.R via config.R

###
# To run code as a function:
run_bioimp_proteomics_linear_regression_plots <- function(subset_HCT_type, outcome_variable_list) {
###


###
# Values
###
output_folder <- get_output_folder()
# sub-folder of output folder
enrichment_output_folder <- folder_prot_bioimp_enrich

output_script_folder <- "prot_bioimp_linear_regression_plots"
volcano_subfolder <- "Volcano_Plots"
barplot_subfolder <- "Bar_Plots"
dotplot_subfolder <- "Dot_Plots"

contrasts <- list()
for (var in outcome_variable_list) {
  contrasts[[paste0("Cross_sectional_", var)]] <- paste0("Baseline_", var)
}


###
# Take into account HCT type subsets
###
if (subset_HCT_type == "ALLO" || subset_HCT_type == "AUTO") {
  # Adjust all relevant file paths and names for ALLO or AUTO subset
  enrichment_output_folder <- paste0(subset_HCT_type, "_", enrichment_output_folder)
  output_script_folder <- paste0(subset_HCT_type, "_", output_script_folder)
  filename_suffix <- paste0("_", subset_HCT_type) 
} else if (subset_HCT_type == "ALL") {
  filename_suffix <- ""
} else {
  stop("Invalid subset_HCT_type specified. Please choose 'ALLO', 'AUTO', or 'ALL'.")
}


###
# Organize Directories
###
output_dir <- file.path(output_folder, output_script_folder)
ensure_dir(output_dir)
ensure_dir(file.path(output_dir, volcano_subfolder))
ensure_dir(file.path(output_dir, barplot_subfolder))
ensure_dir(file.path(output_dir, dotplot_subfolder))


###
# Import Enrichment Results
###
# Store all linear regression results
lin_regr_results_list <- list()
# Store all enrichment results
enrichment_results_list <- list()
# Store GSEA GO:BP results extracted from Summary_Pathways
enrichment_gsea_gobp_results_list <- list()

for (contrast in contrasts) {
  contrast_folder <- file.path(output_folder, enrichment_output_folder, contrast)
  # All protein results
  lin_regr_results_list[[contrast]] <- read.xlsx(file.path(contrast_folder, paste0("Linear_Protein_Results_Annotated_", contrast, filename_suffix, ".xlsx")), sheet = "all")
  # All enrichment results
  enrichment_results_list[[contrast]] <- list(
    Enrich = read.xlsx(file.path(contrast_folder, paste0("Summary_Pathways_", contrast, filename_suffix, ".xlsx")), sheet = "all")
  )
}


###
# Clean up pathway names in enrichment results
###
# Normalize all pathway names and propagate cleaned names to both
# `pathway` and `Pathway` columns so downstream functions are consistent
for (contrast in contrasts) {
  enrich_df <- enrichment_results_list[[contrast]]$Enrich
  enrich_df <- enrich_df %>%
    mutate(
      Pathway = mapply(normalize_pathway_name, DB, Pathway),
      pathway = Pathway
    )
  enrichment_results_list[[contrast]]$Enrich <- enrich_df
}


###
# Extract GSEA GO:BP results from Summary_Pathways
###
for (contrast in contrasts) {
  enrich_all <- enrichment_results_list[[contrast]]$Enrich
  enrichment_gsea_gobp_results_list[[contrast]] <- list(GSEA_GOBP = extract_gsea_enrich(enrich_all, "GOBP"))
}


###
# GSEA Bar Plots and Dot Plots (dot size = gene set size, read from the raw GSEA csv)
###
for (contrast in contrasts) {
  plot_gsea_combined(enrichment_gsea_gobp_results_list[[contrast]]$GSEA_GOBP,
                     file.path(output_dir, barplot_subfolder),
                     contrast,
                     filename_suffix = filename_suffix,
                     font_size = font_size*1.1)
  plot_gsea_dotplot(enrichment_gsea_gobp_results_list[[contrast]]$GSEA_GOBP,
                    file.path(output_dir, dotplot_subfolder),
                    contrast,
                    gsea_csv = gsea_gobp_csv_file(file.path(output_folder, enrichment_output_folder), contrast, filename_suffix),
                    filename_suffix = filename_suffix)
}


###
# Volcano Plots with Top Points Labeled
###
volcano_plot_subfolders <- c("padj_0.05", "raw_pval")
for (subfolder in volcano_plot_subfolders) {
  ensure_dir(file.path(output_dir, volcano_subfolder, subfolder))
}
for (contrast in contrasts) {
  temp <- lin_regr_results_list[[contrast]]
  # Rename FDR column to p-adj for volcano plot function
  colnames(temp)[colnames(temp) == "FDR"] <- "p-adj"
  generate_volcano_plot(
    data = temp,
    pval_col = "p-adj",
    beta_col = "beta",
    contrast = contrast,
    p_thresh = 0.05,
    beta_thresh = 0.0,
    output_dir = file.path(output_dir, volcano_subfolder, "padj_0.05"),
    feature_type = "Protein",
    label_col = "SYMBOL",
    filename_suffix = filename_suffix,
    n_label_limit = 30,
    font_size = font_size
  )
}

# Create versions with -log10(raw p-value) on y-axis
for (contrast in contrasts) {
  temp <- lin_regr_results_list[[contrast]]
  generate_volcano_plot(
    data = temp,
    pval_col = "p",
    beta_col = "beta",
    contrast = contrast,
    p_thresh = 0.05,
    beta_thresh = 0.0,
    output_dir = file.path(output_dir, volcano_subfolder, "raw_pval"),
    feature_type = "Protein",
    label_col = "SYMBOL",
    filename_suffix = paste0(filename_suffix, "_raw_pval"),
    font_size = font_size,
    n_label_limit = 30
  )
}

}


# Only run when executed directly (not when sourced from another script)
if (sys.nframe() == 0L) {
  run_bioimp_proteomics_linear_regression_plots(subset_HCT_type = "ALL", outcome_variable_list = outcome_variable_list)
}