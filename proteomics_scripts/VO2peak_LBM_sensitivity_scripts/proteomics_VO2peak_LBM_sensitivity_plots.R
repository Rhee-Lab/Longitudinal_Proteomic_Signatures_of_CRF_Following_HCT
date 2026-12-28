###
# Proteomics VO2peak per kg lean body mass sensitivity: plots
###

library(dplyr)
library(ggplot2)
library(openxlsx)
source(here::here("common_functions.R"))
# Seed set in common_functions.R via config.R


###
# To run code as a function:
run_proteomics_VO2peak_LBM_sensitivity_plots <- function(fdr_cutoff = lbm_sensitivity_fdr_cutoff) {
###


###
# Values
###
input_folder  <- get_input_folder()
output_folder <- get_output_folder()
results_dir    <- file.path(output_folder, "prot_LBM_sens")
enrichment_dir <- file.path(output_folder, "prot_LBM_sens_enrichment")
output_dir     <- file.path(output_folder, "prot_LBM_sens_plots")
ensure_dir(output_dir)
fs <- plot_font_size()


###
# Import
###
per_feature  <- read.xlsx(file.path(results_dir, "Comparison_GEE_vs_LBM.xlsx"), sheet = "per_feature")
olink_mapped <- read.csv(file.path(input_folder, "olink_mapped.csv")) %>%
  mutate(OlinkID = as.character(OlinkID))


###
# Venn diagram of FDR hits (unique proteins)
###
as_res <- function(prefix) {
  per_feature %>%
    transmute(OlinkID, beta = .data[[paste0(prefix, "_beta")]], p = .data[[paste0(prefix, "_p")]],
              FDR = .data[[paste0(prefix, "_FDR")]]) %>%
    filter(!is.na(FDR))
}
res_list <- list(`GEE Baseline` = as_res("GEE"), `OLS per kg` = as_res("perkg"), `OLS per kg LBM` = as_res("perLBM"))
venn_dir <- file.path(output_dir, "Venn_Diagrams"); ensure_dir(venn_dir)
for (bd in c("any", "positive", "negative")) {
  generate_sig_venn_diagram(res_list, "Baseline VO2peak per kg vs per kg LBM", venn_dir,
                            beta_dir = bd, pval_col = "FDR", pval_cutoff = fdr_cutoff,
                            protein_mapping = olink_mapped, font_size = fs * 0.7)
}


# GSEA GO:BP dot plots of each OLS fit (the raw fgsea csv already carries the gene set size)
dotplot_dir <- file.path(output_dir, "Dot_Plots"); ensure_dir(dotplot_dir)
for (fit in c("Baseline_VO2peak_perkg", "Baseline_VO2peak_perLBM")) {
  gsea_csv <- gsea_gobp_csv_file(enrichment_dir, fit)
  if (file.exists(gsea_csv)) {
    plot_gsea_dotplot(read.csv(gsea_csv), dotplot_dir, fit)
  } else {
    message("GSEA GO:BP results not found (run the enrichment script first): ", gsea_csv)
  }
}

message("\nProteomics VO2peak per kg LBM sensitivity plots complete: ", output_dir)
}


# Only run when executed directly (not when sourced from another script)
if (sys.nframe() == 0L) {
  run_proteomics_VO2peak_LBM_sensitivity_plots()
}