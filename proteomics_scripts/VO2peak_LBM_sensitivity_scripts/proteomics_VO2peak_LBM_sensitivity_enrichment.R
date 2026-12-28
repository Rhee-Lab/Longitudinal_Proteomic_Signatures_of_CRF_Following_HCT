###
# Proteomics VO2peak per kg lean body mass sensitivity: pathway enrichment
# - Continue from proteomics_VO2peak_LBM_sensitivity.R
# - GSEA (GO:BP) for the per-kg and per-kg-LBM Baseline OLS, ranked the same way as the GEE
#   Baseline term (sign(beta) x -log10 p), so NES values are comparable
# - Join GO:BP NES with the GEE Baseline (NPX_mean) GSEA
###

library(dplyr)
library(openxlsx)
library(AnnotationDbi)
library(org.Hs.eg.db)
source(here::here("common_functions.R"))
# Seed set in common_functions.R via config.R


###
# To run code as a function:
run_proteomics_VO2peak_LBM_sensitivity_enrichment <- function(gee_adjust_HCT_type_by_visit = TRUE) {
###


###
# Values
###
input_folder <- get_input_folder()
olink_annotations_filename <- "olink_mapped.csv"
msigdb_cache_folder <- file.path(input_folder, "msigdb_annotations")

output_folder <- get_output_folder()
output_reg_results_folder <- "prot_LBM_sens"
output_script_folder      <- "prot_LBM_sens_enrichment"
gee_enrichment_folder <- paste0(folder_prot_gee_enrich ,
                                if (isTRUE(gee_adjust_HCT_type_by_visit)) "_adj_HCTtype_x_visit" else "")
gee_gsea_file <- file.path(output_folder, gee_enrichment_folder, "NPX_mean", "GSEA_GOBP_NPX_mean.csv")

fits <- c(perkg = "Baseline_VO2peak_perkg", perLBM = "Baseline_VO2peak_perLBM")

summary_list <<- list() # pathway summaries per contrast
reg_list <<- list()     # regression tables per contrast


###
# Organize Directories
###
output_dir <- file.path(output_folder, output_script_folder)
ensure_dir(output_dir)
ensure_dir(msigdb_cache_folder)


###
# Import Regression Results and Olink Mapping
###
res <- lapply(fits, function(lbl) {
  read.xlsx(file.path(output_folder, output_reg_results_folder, paste0("Linear_Regression_Results_", lbl, ".xlsx")))
})
olink_mapped <- read.csv(file.path(input_folder, olink_annotations_filename)) %>%
  mutate(ENTREZID = as.character(ENTREZID), OlinkID = as.character(OlinkID))


###
# Load or download the MSigDB GO:BP (C5:BP) gene sets
###
msig_bp_raw <- get_msigdb_set("C5", "BP", msigdb_cache_folder)
gobp_sets   <<- msig_to_list(msig_bp_raw)

###
# Run Pathway Enrichment per fit
###
for (nm in names(fits)) {
  run_pathway_enrichment(res[[nm]], fits[[nm]], olink_mapped, output_dir, regr_type = "Linear")
}
build_feature_summary(reg_list, file.path(output_dir, "LBM_Sensitivity_Protein_Summary.csv"))


###
# Compare GO:BP GSEA with the GEE Baseline term
###
read_gsea <- function(path, prefix) {
  read.csv(path) %>%
    dplyr::select(pathway, NES, pval, padj, size) %>%
    dplyr::rename_with(~ paste0(prefix, "_", .x), -pathway)
}
if (!file.exists(gee_gsea_file)) stop("GEE GSEA GO:BP results not found: ", gee_gsea_file)
gsea_cmp <- read_gsea(gee_gsea_file, "GEE") %>%
  full_join(read_gsea(file.path(output_dir, fits[["perkg"]],  paste0("GSEA_GOBP_", fits[["perkg"]],  ".csv")), "perkg"),  by = "pathway") %>%
  full_join(read_gsea(file.path(output_dir, fits[["perLBM"]], paste0("GSEA_GOBP_", fits[["perLBM"]], ".csv")), "perLBM"), by = "pathway") %>%
  mutate(
    curated_GEE_NPX_mean = pathway %in% gee_manuscript_gobp_pathways$NPX_mean,
    pathway_label = normalize_pathway_name("GOBP", pathway),
    status_vs_GEE = case_when(
      GEE_padj < 0.05 & perLBM_padj < 0.05 & sign(GEE_NES) == sign(perLBM_NES) ~ "Retained",
      GEE_padj < 0.05 & is.na(perLBM_padj)                                     ~ "Not tested",
      GEE_padj < 0.05 & sign(GEE_NES) == sign(perLBM_NES)                      ~ "Attenuated",
      GEE_padj < 0.05                                                          ~ "Sign flip",
      perLBM_padj < 0.05                                                       ~ "New in LBM",
      TRUE                                                                     ~ "Neither")
  ) %>%
  relocate(pathway, pathway_label, curated_GEE_NPX_mean, status_vs_GEE) %>%
  arrange(GEE_pval)

status_counts <- gsea_cmp %>% dplyr::count(status_vs_GEE, name = "n_GOBP_sets")
curated <- gsea_cmp %>% filter(curated_GEE_NPX_mean)
write.xlsx(list(curated_GEE_NPX_mean = curated, status_counts = status_counts, all_GOBP = gsea_cmp),
           file.path(output_dir, "GSEA_GOBP_Comparison_GEE_vs_LBM.xlsx"), rowNames = FALSE)
message("Saved: GSEA_GOBP_Comparison_GEE_vs_LBM.xlsx")

# Own report (rewritten each run)
report_file <- file.path(output_dir, "report.txt")
if (file.exists(report_file)) file.remove(report_file)
{
  append_report_line(report_file, paste0("Generated: ", format(Sys.time(), "%Y-%m-%d %H:%M:%S")))
  append_report_line(report_file, paste0("GEE reference: ", file.path(gee_enrichment_folder, "NPX_mean", "GSEA_GOBP_NPX_mean.csv")))
  append_report_line(report_file, strrep("=", 78))
  append_report_line(report_file, "GSEA GO:BP: GEE BASELINE TERM vs OLS PER KG LBM (p-adj < 0.05)")
  append_report_line(report_file, strrep("=", 78))
  for (i in seq_len(nrow(status_counts))) {
    append_report_line(report_file, sprintf("  %-12s %d", status_counts$status_vs_GEE[i], status_counts$n_GOBP_sets[i]))
  }
  append_report_line(report_file, sprintf("  Spearman rho of NES, GEE vs per-LBM: %.3f",
                                          cor(gsea_cmp$GEE_NES, gsea_cmp$perLBM_NES, method = "spearman", use = "complete.obs")))
  append_report_line(report_file, "  Curated GEE Baseline pathways (NES GEE / per kg / per kg LBM, p-adj):")
  for (i in seq_len(nrow(curated))) {
    r <- curated[i, ]
    append_report_line(report_file, sprintf("    %-50s %5.2f (%.2g) / %5.2f (%.2g) / %5.2f (%.2g)  %s",
                                            substr(r$pathway_label, 1, 50), r$GEE_NES, r$GEE_padj,
                                            r$perkg_NES, r$perkg_padj, r$perLBM_NES, r$perLBM_padj, r$status_vs_GEE))
  }
  append_report_line(report_file, "")
}

message("\nProteomics VO2peak per kg LBM sensitivity enrichment complete: ", output_dir)
}


# Only run when executed directly (not when sourced from another script)
if (sys.nframe() == 0L) {
  run_proteomics_VO2peak_LBM_sensitivity_enrichment()
}