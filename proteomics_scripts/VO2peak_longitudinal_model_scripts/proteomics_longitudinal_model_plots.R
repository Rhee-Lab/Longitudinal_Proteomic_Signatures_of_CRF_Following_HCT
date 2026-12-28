###
# Proteomics Longitudinal Model Plots
#
# - Continue from longitudinal model enrichment analysis
###
library(dplyr)
library(openxlsx)
library(ggplot2)
source(here::here("common_functions.R"))
# Seed set in common_functions.R via config.R

# Pathway-focused network plot
library(igraph)
library(ggraph)

###
# Functions
###
# ALL-arm concordant proteins in an ALLO/AUTO stratum
plot_all_arm_concordant_proteins_in_subset <- function(subset_results_list, contrast_groups, outputdir,
                                                       filename_suffix, timepoint_labels = NULL,
                                                       group_names = "Cross_Sectional", pval_cutoff = 0.05) {
  # Proteins with FDR < pval_cutoff in every term of a contrast group in the ALL-arm GEE (the
  # primary model, adjusted for transplant type x visit, so the _adj_HCTtype_x_visit folder) are
  # plotted with the stratum's own betas and FDR dots. (skip if inputs do not exist)
  all_enrichment_folder <- "proteomics_longitudinal_model_enrichment_adj_HCTtype_x_visit"
  all_enrichment_dir <- file.path(get_output_folder(), all_enrichment_folder)
  if (!dir.exists(all_enrichment_dir)) {
    message("ALL-arm GEE results folder not found (", all_enrichment_dir, "); skipping ALL-arm concordant protein heatmaps.")
    return(invisible(NULL))
  }

  for (group_name in intersect(group_names, names(contrast_groups))) {
    group_contrasts <- contrast_groups[[group_name]]
    order_term <- group_contrasts[1]
    all_files <- file.path(all_enrichment_dir, group_contrasts,
                           paste0("GEE_Protein_Results_Annotated_", group_contrasts, ".xlsx"))
    if (!all(file.exists(all_files))) {
      message("ALL-arm GEE results missing for ", group_name, " (", paste(all_files[!file.exists(all_files)], collapse = ", "),
              "); skipping ALL-arm concordant protein heatmaps.")
      next
    }
    all_results <- setNames(lapply(all_files, read.xlsx, sheet = "all"), group_contrasts)

    concordant <- Reduce(intersect, lapply(all_results, function(df) df$SYMBOL[!is.na(df$FDR) & df$FDR < pval_cutoff]))
    if (length(concordant) == 0) {
      message("No proteins are significant (FDR < ", pval_cutoff, ") across all ALL-arm ", group_name, " GEE terms.")
      next
    }
    # ALL-arm order: descending beta of the group's first term
    concordant <- all_results[[order_term]] %>%
      filter(SYMBOL %in% concordant) %>%
      arrange(desc(beta)) %>%
      pull(SYMBOL) %>%
      unique()
    message("ALL-arm concordant ", group_name, " proteins (n = ", length(concordant), "): ", paste(concordant, collapse = ", "))

    file_stem <- paste0("Protein_Time_Series_Heatmap_ALL_Concordant_Sig_All_Terms_", group_name,
                        "_Ordered_ALL_", order_term, "_Beta")
    for (with_dots in c(TRUE, FALSE)) {
      plot_protein_time_series_heatmap(
        results_list     = subset_results_list,
        proteins         = concordant,
        timepoints       = group_contrasts,
        outputdir        = outputdir,
        filename         = paste0(file_stem, if (with_dots) "" else "_No_Sig_Dots", ".png"),
        filename_suffix  = filename_suffix,
        sig_cutoff       = if (with_dots) pval_cutoff else NULL,
        pval_col         = "FDR",
        sort_type        = "input",
        timepoint_labels = timepoint_labels
      )
    }
  }
  invisible(NULL)
}


# Within-patient forest plot of selected proteins (within/between GEE)
plot_wb_within_forest <- function(wb_results, protein_mapping, marker_groups, output_file,
                                  term = "NPX_within", fdr_cutoff = 0.05, font_size = 20) {
  # One row per protein: within-patient beta with its 95% CI, one panel per protein group.
  # marker_groups: named list of named character vectors (names = SYMBOL, values = axis labels),
  #   e.g. config.R wb_lymphocyte_marker_proteins. Rows are ordered by beta within each panel.
  # Filled points: FDR < fdr_cutoff; open points otherwise (then a legend is added).
  symbol_map <- protein_mapping %>% dplyr::distinct(OlinkID, SYMBOL)
  marker_df <- dplyr::bind_rows(lapply(names(marker_groups), function(g) {
    data.frame(SYMBOL = names(marker_groups[[g]]), label = unname(marker_groups[[g]]), group = g)
  }))
  df <- wb_results %>%
    dplyr::filter(term == !!term) %>%
    dplyr::inner_join(symbol_map, by = "OlinkID") %>%
    dplyr::inner_join(marker_df, by = "SYMBOL")
  missing <- setdiff(marker_df$SYMBOL, df$SYMBOL)
  if (length(missing) > 0) message("Within-patient forest plot: proteins not in the results: ", paste(missing, collapse = ", "))
  if (nrow(df) == 0) return(invisible(NULL))
  # One row per symbol (keep the lowest-p assay if a symbol has several)
  df <- df %>% dplyr::group_by(SYMBOL) %>% dplyr::slice_min(p, n = 1, with_ties = FALSE) %>% dplyr::ungroup()

  df <- df %>%
    dplyr::mutate(
      group = factor(group, levels = names(marker_groups)),
      sig   = factor(ifelse(!is.na(FDR) & FDR < fdr_cutoff, paste0("FDR < ", fdr_cutoff), paste0("FDR ≥ ", fdr_cutoff)),
                     levels = c(paste0("FDR < ", fdr_cutoff), paste0("FDR ≥ ", fdr_cutoff)))
    ) %>%
    dplyr::arrange(group, beta)
  # Largest beta at the top of each panel
  df$label <- factor(df$label, levels = unique(df$label))

  p <- ggplot(df, aes(x = beta, y = label)) +
    geom_vline(xintercept = 0, linetype = "dashed", colour = "grey40", linewidth = 0.6) +
    geom_errorbar(aes(xmin = CI95_lower, xmax = CI95_upper), width = 0, orientation = "y",
                  linewidth = 0.9, colour = "black") +
    geom_point(aes(shape = sig), size = 4, fill = "black", colour = "black", stroke = 1.2) +
    scale_shape_manual(values = setNames(c(21, 1), levels(df$sig)), drop = TRUE, name = NULL) +
    facet_grid(group ~ ., scales = "free_y", space = "free_y") +
    labs(x = "Within-patient β (95% CI)<br>VO<sub>2peak</sub> (mL/kg/min) per 1 NPX", y = NULL) +
    theme_bw(base_size = font_size) +
    theme(
      text = element_text(colour = "black"),
      axis.text = element_text(colour = "black", size = font_size),
      axis.title.x = ggtext::element_markdown(colour = "black", size = font_size, lineheight = 1.2),
      strip.text.y = element_text(colour = "black", size = font_size, angle = 270),
      strip.background = element_rect(fill = "grey92", colour = "black"),
      panel.grid.major.y = element_blank(),
      panel.grid.minor = element_blank(),
      legend.text = element_text(colour = "black", size = font_size),
      legend.position = if (nlevels(droplevels(df$sig)) > 1) "bottom" else "none"
    )

  plot_height <- 1.5 + 0.45 * nrow(df) + 0.4 * nlevels(df$group)
  ggsave(output_file, p, width = 9, height = plot_height, dpi = 600)
  message("Within-patient forest plot saved to: ", output_file)
  invisible(p)
}


###
# To run code as a function:
run_proteomics_longitudinal_model_plots <- function(subset_HCT_type, adjust_HCT_type_by_visit = FALSE,
                                                    model = c("per_visit", "within_between")) {
###
model <- match.arg(model)


###
# Values
###
output_folder <- get_output_folder()
# sub-folder of output folder
enrichment_output_folder <- folder_prot_gee_enrich 

output_script_folder <- folder_prot_gee_plots
timeseries_subfolder <- "Time_Series_Heatmaps"
volcano_subfolder <- "Volcano_Plots"
barplot_subfolder <- "Bar_Plots"
dotplot_subfolder <- "Dot_Plots"

# Single approach: population-average GEE term + two interaction terms + two derived absolute-slope terms
approach_contrast_combos <- list(
  "Longitudinal_Model" = c("NPX_mean", "NPX_mean_visit6m", "NPX_mean_visit12m",
                            "abs_slope_6m", "abs_slope_12m")
)
contrasts <- unname(unlist(approach_contrast_combos))

# Time series heatmap contrast group: the cross-sectional terms, i.e. the NPX-VO2 slope at a
# single timepoint
#   NPX_mean      = slope at Baseline (visit reference level)
#   abs_slope_6m  = slope at 6m  (NPX_mean + NPX_mean:visit6m)
#   abs_slope_12m = slope at 12m (NPX_mean + NPX_mean:visit12m)
ts_contrast_groups <- list(
  Cross_Sectional = c("NPX_mean", "abs_slope_6m", "abs_slope_12m")
)

# x-axis tick labels per contrast
ts_timepoint_labels <- c(
  "NPX_mean"          = "Baseline",
  "abs_slope_6m"      = "6m",
  "abs_slope_12m"     = "12m"
)

# Within/between model (proteomics_longitudinal_wb_model.R): volcano, bar, dot and
# forest plots only (no time series heatmaps).
if (model == "within_between") {
  enrichment_output_folder <- "proteomics_longitudinal_wb_model_enrichment"
  output_script_folder <- folder_prot_wb_plots
  approach_contrast_combos <- list(
    "Longitudinal_WB_Model" = c("NPX_within", "NPX_between", "NPX_within_minus_between")
  )
  contrasts <- unname(unlist(approach_contrast_combos))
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

# Transplant type x visit sensitivity analysis (ALL only): read and write the
# _adj_HCTtype_x_visit folders written by the model script with the same option
if (adjust_HCT_type_by_visit) {
  if (subset_HCT_type != "ALL") stop("adjust_HCT_type_by_visit = TRUE requires subset_HCT_type = 'ALL'.")
  enrichment_output_folder <- paste0(enrichment_output_folder, "_adj_HCTtype_x_visit")
  output_script_folder <- paste0(output_script_folder, "_adj_HCTtype_x_visit")
}


###
# Organize Directories
###
output_dir <- file.path(output_folder, output_script_folder)
ensure_dir(output_dir)
ensure_dir(file.path(output_dir, volcano_subfolder))
ensure_dir(file.path(output_dir, barplot_subfolder))
ensure_dir(file.path(output_dir, dotplot_subfolder))

# Protein time series heatmaps (per-visit model only)
ts_proteins_subfolder <- file.path(timeseries_subfolder, "Proteins")
if (model == "per_visit") ensure_dir(file.path(output_dir, ts_proteins_subfolder))


###
# Import Enrichment Results
###
# Store all GEE regression results
gee_results_list <- list()
# Store all enrichment results
enrichment_results_list <- list()
# Store GSEA GO:BP results extracted from Summary_Pathways
enrichment_gsea_gobp_results_list <- list()

for (contrast in contrasts) {
  contrast_folder <- file.path(output_folder, enrichment_output_folder, contrast)
  # All protein results
  gee_results_list[[contrast]] <- read.xlsx(file.path(contrast_folder, paste0("GEE_Protein_Results_Annotated_", contrast, filename_suffix, ".xlsx")), sheet = "all")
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
# Time Series Heatmap — Proteins significant (FDR < 0.05) at all three cross-sectional terms
# (Baseline, 6m and 12m slopes); per-visit model only
###
if (model == "per_visit") {
  group_name <- "Cross_Sectional"
  group_contrasts <- ts_contrast_groups[[group_name]]
  # Term used to order proteins by beta: the Baseline term (NPX_mean)
  order_term <- group_contrasts[1]

  sig_in_all_terms <- Reduce(
    intersect,
    lapply(group_contrasts, function(tp) {
      gee_results_list[[tp]] %>%
        filter(FDR < 0.05) %>%
        pull(SYMBOL)
    })
  )
  if (length(sig_in_all_terms) == 0) {
    message("No proteins are significant (FDR < 0.05) across all ", group_name, " GEE terms.")
  } else {
    # Order proteins by the ordering term's beta (descending) so positive associations appear first
    sig_in_all_terms_sorted <- gee_results_list[[order_term]] %>%
      filter(SYMBOL %in% sig_in_all_terms) %>%
      arrange(desc(beta)) %>%
      pull(SYMBOL)
    plot_protein_time_series_heatmap(
      results_list   = gee_results_list,
      proteins       = sig_in_all_terms_sorted,
      timepoints     = group_contrasts,
      outputdir      = file.path(output_dir, ts_proteins_subfolder),
      filename       = paste0("Protein_Time_Series_Heatmap_Sig_All_Terms_", group_name, filename_suffix, ".png"),
      filename_suffix = filename_suffix,
      sig_cutoff     = 0.05,
      sort_type = "hierarchical clustering",
      timepoint_labels = ts_timepoint_labels
    )
    # ALL arm: proteins ordered by descending Baseline beta (manuscript Fig 3B)
    if (subset_HCT_type == "ALL") {
      plot_protein_time_series_heatmap(
        results_list   = gee_results_list,
        proteins       = sig_in_all_terms_sorted,
        timepoints     = group_contrasts,
        outputdir      = file.path(output_dir, ts_proteins_subfolder),
        filename       = paste0("Protein_Time_Series_Heatmap_Sig_All_Terms_", group_name, "_Ordered_", order_term, "_Beta", filename_suffix, ".png"),
        filename_suffix = filename_suffix,
        sig_cutoff     = 0.05,
        sort_type = order_term,
        timepoint_labels = ts_timepoint_labels
      )
    }
  }
}


###
# Time Series Heatmap — ALLO/AUTO sensitivity: the ALL-arm concordant cross-sectional proteins
# (FDR < 0.05 at Baseline, 6m and 12m in the primary ALL GEE) with this stratum's betas
###
if (model == "per_visit" && subset_HCT_type %in% c("ALLO", "AUTO")) {
  plot_all_arm_concordant_proteins_in_subset(
    subset_results_list = gee_results_list,
    contrast_groups     = ts_contrast_groups,
    outputdir           = file.path(output_dir, ts_proteins_subfolder),
    filename_suffix     = filename_suffix,
    timepoint_labels    = ts_timepoint_labels,
    group_names         = "Cross_Sectional",
    pval_cutoff         = 0.05
  )
}


###
# Volcano Plots with Top Points Labeled
###
volcano_plot_subfolders <- c("padj_0.05", "raw_pval")
for (subfolder in volcano_plot_subfolders) {
  ensure_dir(file.path(output_dir, volcano_subfolder, subfolder))
}
for (contrast in contrasts) {
  temp <- gee_results_list[[contrast]]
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
    font_size = font_size,
    y_max_cap = 10
  )
}

# Create versions with -log10(raw p-value) on y-axis
for (contrast in contrasts) {
  temp <- gee_results_list[[contrast]]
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
    n_label_limit = 30,
    y_max_cap = 10
  )
}


###
# Pathway-focused network, Baseline cross-sectional contrast (GEE slope at Baseline, NPX_mean)
###
# The curated manuscript pathways list for NPX_mean (config.R gee_manuscript_gobp_pathways), part of
# the pathways from the manuscript GSEA bar and dot plots, kept only at p-adj < 0.1:
network_exclude_gobp_pathways <- c(
  "GOBP_ACUTE_PHASE_RESPONSE",
  "GOBP_ACUTE_INFLAMMATORY_RESPONSE",
  "GOBP_INTERLEUKIN_6_PRODUCTION",
  "GOBP_IMMUNOGLOBULIN_PRODUCTION",
  "GOBP_LEUKOCYTE_DIFFERENTIATION",
  "GOBP_RESPONSE_TO_LIPID"
)
if (model == "per_visit" && "NPX_mean" %in% contrasts) {
  pathway_focus_network_subfolder <- "Pathway_Focus_Network_Plots"
  ensure_dir(file.path(output_dir, pathway_focus_network_subfolder))
  gsea_res_baseline <- enrichment_gsea_gobp_results_list[["NPX_mean"]]$GSEA_GOBP
  model_label <- if (adjust_HCT_type_by_visit) "GEE, adjusted for transplant type x visit" else "GEE"
  p_baseline <- plot_pathway_focus_network(gsea_res_baseline,
                                           gee_results_list[["NPX_mean"]],
                                           title = paste0("Baseline Cross-Sectional (", model_label, ") GSEA GO:BP, Network of Manuscript Pathways"),
                                           pathway_pval_cutoff = 0.1,
                                           select_pathways = setdiff(gee_manuscript_gobp_pathways[["NPX_mean"]],
                                                                     network_exclude_gobp_pathways))
  if (!is.null(p_baseline)) {
    ggsave(filename = file.path(output_dir, pathway_focus_network_subfolder,
                                paste0("Pathway_Focus_Network_GOBP_Baseline_Selected_Pathways", filename_suffix, ".png")),
           plot = p_baseline, width = 14, height = 10, dpi = 600)
  }
}


###
# Manuscript GSEA GO:BP bar plots: curated pathways per term (config.R).
#   Per-visit GEE, adjusted ALL arm:      gee_manuscript_gobp_pathways (visit-specific slopes)
#   Within/between GEE, adjusted ALL arm: gee_wb_manuscript_gobp_pathways (between-patient term)
#   Within/between GEE, ALLO/AUTO arms:   gee_wb_stratified_manuscript_gobp_pathways[[arm]]
###
manuscript_gobp_pathways <- NULL
if (model == "per_visit" && adjust_HCT_type_by_visit) {
  manuscript_gobp_pathways <- gee_manuscript_gobp_pathways
} else if (model == "within_between" && adjust_HCT_type_by_visit) {
  manuscript_gobp_pathways <- gee_wb_manuscript_gobp_pathways
} else if (model == "within_between" && subset_HCT_type %in% c("ALLO", "AUTO") &&
           exists("gee_wb_stratified_manuscript_gobp_pathways")) {
  manuscript_gobp_pathways <- gee_wb_stratified_manuscript_gobp_pathways[[subset_HCT_type]]
}
if (!is.null(manuscript_gobp_pathways)) {
  for (contrast in intersect(names(manuscript_gobp_pathways), contrasts)) {
    plot_gsea_combined(enrichment_gsea_gobp_results_list[[contrast]]$GSEA_GOBP,
                       file.path(output_dir, barplot_subfolder),
                       contrast,
                       filename_suffix = paste0(filename_suffix, "_Manuscript_Pathways"),
                       select_pathways = manuscript_gobp_pathways[[contrast]],
                       padj_cutoff = 0.05,
                       font_size = font_size*1.1)
    plot_gsea_dotplot(enrichment_gsea_gobp_results_list[[contrast]]$GSEA_GOBP,
                      file.path(output_dir, dotplot_subfolder),
                      contrast,
                      gsea_csv = gsea_gobp_csv_file(file.path(output_folder, enrichment_output_folder), contrast, filename_suffix),
                      filename_suffix = paste0(filename_suffix, "_Manuscript_Pathways"),
                      select_pathways = manuscript_gobp_pathways[[contrast]],
                      padj_cutoff = 0.05,
                      legend_position = "right")  # thin vertical legend to fit the manuscript figure
  }
}


###
# Within/between GEE: within-patient forest plot of the lymphocyte marker proteins
# (config.R wb_lymphocyte_marker_proteins). CIs come from the model script's results
# workbook, which sits in the same-named folder without "_enrichment".
###
if (model == "within_between" && exists("wb_lymphocyte_marker_proteins")) {
  wb_model_file <- file.path(output_folder, sub("_enrichment", "", enrichment_output_folder),
                             paste0("Proteomics_GEE_WB_results", filename_suffix, ".xlsx"))
  if (file.exists(wb_model_file)) {
    forest_subfolder <- "Forest_Plots"
    ensure_dir(file.path(output_dir, forest_subfolder))
    plot_wb_within_forest(
      wb_results      = read.xlsx(wb_model_file),
      protein_mapping = gee_results_list[["NPX_within"]],
      marker_groups   = wb_lymphocyte_marker_proteins,
      output_file     = file.path(output_dir, forest_subfolder,
                                  paste0("Forest_Plot_Within_Patient_Lymphocyte_Markers", filename_suffix, ".png")),
      font_size       = font_size * 0.8
    )
  } else {
    message("Within/between results workbook not found (", wb_model_file, "); skipping within-patient forest plot.")
  }
}

}


# Only run when executed directly (not when sourced from another script)
if (sys.nframe() == 0L) {
  # ALL arm: adjusted for transplant type x visit, as in run_all.R
  run_proteomics_longitudinal_model_plots(subset_HCT_type = "ALL", adjust_HCT_type_by_visit = TRUE)
}