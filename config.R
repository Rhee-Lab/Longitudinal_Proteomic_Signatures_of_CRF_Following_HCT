###############################################################################
# config.R — Settings for the CREST HCT longitudinal proteomics analysis
#
# The values below are the ones used for the manuscript. Individual analysis
# scripts read from this file so that changing a value here propagates
# everywhere.
#
# Sourced automatically by common_functions.R; no need to source separately.
###############################################################################


###
# Reproducibility
###
random_seed <- 1234


###
# Directory layout (relative names only; resolved by helpers in common_functions.R)
###
input_dir_name  <- "input"
output_dir_name <- "output"


###
# Folder Names
###
folder_data_processing <- "proteomics_data_processing"
folder_batch_corr <- "batch_correction_output"
folder_assess_metadata <- "assess_metadata"
folder_prot_gee_results <- "proteomics_longitudinal_model"
folder_prot_gee_enrich <- "proteomics_longitudinal_model_enrichment"
folder_prot_gee_plots <- "proteomics_longitudinal_model_plots"
folder_prot_bioimp_reg_results <- "prot_bioimp_linear_regression"
folder_prot_bioimp_enrich <- "prot_bioimp_linear_regression_enrichment"
folder_prot_wb_results <- "proteomics_longitudinal_wb_model"
folder_prot_wb_enrich <- "proteomics_longitudinal_wb_model_enrichment"
folder_prot_wb_plots <- "proteomics_longitudinal_wb_model_plots"


###
# Timepoints to consider and their order
###
timepoint_order <- c("Baseline", "6m", "12m")

###
# Covariates used in regression models (GEE and linear regression)
###
# The ALL-arm GEE models also adjust for TRANSPLANT_TYPE + TRANSPLANT_TYPE:visit (see run_all.R).
covars <- c("AgeatHCT", "gender")
covars_num <- c("AgeatHCT")
covars_cat <- c("gender")
# Covariates to drop at Baseline for certain contrasts (leave empty if none):
covars_to_remove_at_baseline <- c()


###
# Robust (HC3) standard errors for per-feature linear regression
###
# TRUE  -> p-values and t-statistics are computed from heteroscedasticity-
#          consistent (HC3) standard errors. Beta coefficients are IDENTICAL to
#          the OLS ones; only inference changes. Where variance is already
#          constant, HC3 and OLS agree closely.
# FALSE -> classical OLS standard errors.
#
# Applies to fit_one_feature() (bioimpedance and lean body mass regressions) and the
# significance counts in the residual diagnostics report, so results and report agree.
use_hc3_robust_se <- TRUE


###
# Linear regression - influence sensitivity analysis
###
# A patient flagged as influential (Cook's D > 4/n) in more than this percentage
# of a contrast's per-feature models is a global outlier rather than a
# feature-specific one. The residual report refits that contrast's significant
# features with these patients dropped and reports how many findings survive.
# Unlike the GEE tally, which samples 300 features, this percentage is over
# every model in the contrast.
# Raise toward 75 to test only the most extreme patients; lower toward 25 to
# test a wider set. Set to 100 to effectively disable the analysis.
lm_influence_pct_cutoff <- 50

# Maximum number of features refitted per contrast. The refit set is the
# features that contrast called significant; beyond this cap a seeded random
# subsample of them is used to bound runtime.
lm_sensitivity_max_features <- 300


###
# Proteomics — Batch Correction & Filtering
###
prot_id_colname <- "OlinkID"
# LOD filtering: % of samples below LOD to trigger removal (0.50 = stringent, 0.75 = lenient)
proteomics_lod_filtering_cutoff <- 0.75

# Low-variance filtering: remove proteins below this variance percentile
proteomics_low_variance_cutoff <- 0.10


###
# Proteomics - Longitudinal Model
###
# GSEA GO:BP pathways for the manuscript bar plots of the primary GEE (adjusted for transplant
# type x visit), one list per visit-specific slope. Manually curated from the pathways with
# p-adj < 0.05; the plots only draw pathways that pass p-adj < 0.05.
# abs_slope_6m lists every pathway with p-adj < 0.05 (11).
gee_manuscript_gobp_pathways <- list(
  NPX_mean = c(
    "GOBP_INFLAMMATORY_RESPONSE",
    "GOBP_CYTOKINE_MEDIATED_SIGNALING_PATHWAY",
    "GOBP_HUMORAL_IMMUNE_RESPONSE",
    "GOBP_BONE_REMODELING",
    "GOBP_MULTICELLULAR_ORGANISMAL_LEVEL_HOMEOSTASIS",
    "GOBP_LEUKOCYTE_DIFFERENTIATION",
    "GOBP_RESPONSE_TO_LIPID",
    "GOBP_ACUTE_PHASE_RESPONSE",
    "GOBP_IMMUNOGLOBULIN_PRODUCTION",
    "GOBP_INTERLEUKIN_6_PRODUCTION",
    "GOBP_CELL_PROJECTION_MORPHOGENESIS",
    "GOBP_AXON_DEVELOPMENT",
    "GOBP_ACUTE_INFLAMMATORY_RESPONSE",
    "GOBP_GLYCEROLIPID_METABOLIC_PROCESS",
    "GOBP_RESPONSE_TO_HORMONE"
  ),
  abs_slope_6m = c(
    "GOBP_TEMPERATURE_HOMEOSTASIS",
    "GOBP_POSITIVE_REGULATION_OF_COLD_INDUCED_THERMOGENESIS",
    "GOBP_DEFENSE_RESPONSE_TO_GRAM_NEGATIVE_BACTERIUM",
    "GOBP_LIPID_LOCALIZATION",
    "GOBP_ADAPTIVE_THERMOGENESIS",
    "GOBP_FAT_CELL_DIFFERENTIATION",
    "GOBP_RESPONSE_TO_NUTRIENT_LEVELS",
    "GOBP_DEFENSE_RESPONSE_TO_GRAM_POSITIVE_BACTERIUM",
    "GOBP_REPRODUCTIVE_BEHAVIOR",
    "GOBP_FEEDING_BEHAVIOR",
    "GOBP_FATTY_ACID_TRANSPORT"
  ),
  abs_slope_12m = c(
    "GOBP_MULTICELLULAR_ORGANISMAL_LEVEL_HOMEOSTASIS",
    "GOBP_ACUTE_PHASE_RESPONSE",
    "GOBP_MYOFIBRIL_ASSEMBLY",
    "GOBP_SARCOMERE_ORGANIZATION",
    "GOBP_INFLAMMATORY_RESPONSE",
    "GOBP_RESPONSE_TO_LIPID",
    "GOBP_REGULATION_OF_CELL_CELL_ADHESION",
    "GOBP_ACUTE_INFLAMMATORY_RESPONSE",
    "GOBP_TEMPERATURE_HOMEOSTASIS",
    "GOBP_REGULATION_OF_CELL_ADHESION",
    "GOBP_INTERLEUKIN_6_PRODUCTION",
    "GOBP_CYTOKINE_MEDIATED_SIGNALING_PATHWAY",
    "GOBP_REGULATION_OF_LIPID_STORAGE",
    "GOBP_TISSUE_REMODELING",
    "GOBP_NEUROINFLAMMATORY_RESPONSE"
  )
)
# Same, for the within/between GEE (adjusted for transplant type x visit): manually curated
# from the between-patient GSEA GO:BP pathways; plotted only if p-adj < 0.05.
gee_wb_manuscript_gobp_pathways <- list(
  NPX_between = c(
    "GOBP_FATTY_ACID_TRANSPORT",
    "GOBP_RESPONSE_TO_BACTERIUM",
    "GOBP_RESPONSE_TO_LIPID",
    "GOBP_LIPID_LOCALIZATION",
    "GOBP_VASCULAR_PROCESS_IN_CIRCULATORY_SYSTEM",
    "GOBP_ACUTE_INFLAMMATORY_RESPONSE",
    "GOBP_HUMORAL_IMMUNE_RESPONSE",
    "GOBP_NEUTRAL_LIPID_CATABOLIC_PROCESS",
    "GOBP_BONE_REMODELING",
    "GOBP_FAT_CELL_DIFFERENTIATION",
    "GOBP_INFLAMMATORY_RESPONSE",
    "GOBP_TRIGLYCERIDE_CATABOLIC_PROCESS",
    "GOBP_ACUTE_PHASE_RESPONSE",
    "GOBP_TEMPERATURE_HOMEOSTASIS",
    "GOBP_REGULATION_OF_CELL_CELL_ADHESION"
  )
)
# Same, for the ALLO/AUTO-stratified within/between GEE (sensitivity analysis), within-patient
# term: one list per arm, curated from each arm's GSEA GO:BP pathways with p-adj < 0.05
# (non-redundant representatives of the main themes); plotted only if p-adj < 0.05.
gee_wb_stratified_manuscript_gobp_pathways <- list(
  ALLO = list(
    NPX_within = c(
      "GOBP_LYMPHOCYTE_ACTIVATION",
      "GOBP_LYMPHOCYTE_MEDIATED_IMMUNITY",
      "GOBP_IMMUNE_EFFECTOR_PROCESS",
      "GOBP_ACTIVATION_OF_IMMUNE_RESPONSE",
      "GOBP_REGULATION_OF_ANTIGEN_RECEPTOR_MEDIATED_SIGNALING_PATHWAY",
      "GOBP_REGULATION_OF_INNATE_IMMUNE_RESPONSE",
      "GOBP_HETEROTYPIC_CELL_CELL_ADHESION"
    )
  ),
  AUTO = list(
    NPX_within = c(
      "GOBP_RESPONSE_TO_BACTERIUM",
      "GOBP_ACUTE_PHASE_RESPONSE",
      "GOBP_HUMORAL_IMMUNE_RESPONSE",
      "GOBP_CYTOKINE_MEDIATED_SIGNALING_PATHWAY",
      "GOBP_INTERLEUKIN_1_BETA_PRODUCTION",
      "GOBP_ADAPTIVE_IMMUNE_RESPONSE",
      "GOBP_T_CELL_ACTIVATION",
      "GOBP_TOLERANCE_INDUCTION",
      "GOBP_CELL_CYCLE",
      "GOBP_MACROAUTOPHAGY",
      "GOBP_CHAPERONE_MEDIATED_PROTEIN_FOLDING"
    )
  )
)
# Lymphocyte marker proteins for the within-patient forest plot of the within/between GEE
# (proteomics_longitudinal_model_plots.R). Chosen from the within-patient hits (FDR < 0.05)
# of the primary (transplant type x visit adjusted) model. Names are Olink SYMBOLs; values
# are the axis labels (common aliases added for a general audience). One panel per group.
wb_lymphocyte_marker_proteins <- list(
  "B-cell markers" = c(
    "FCRL1"     = "FCRL1",
    "TNFRSF13C" = "TNFRSF13C (BAFF-R)",
    "CR2"       = "CR2 (CD21)",
    "CD22"      = "CD22",
    "PIK3AP1"   = "PIK3AP1 (BCAP)",
    "CD79B"     = "CD79B"
  ),
  "Other lymphocyte markers" = c(
    "ITGB7"  = "ITGB7",
    "LY9"    = "LY9 (CD229)",
    "CD6"    = "CD6",
    "ITGB2"  = "ITGB2 (CD18)",
    "ADA"    = "ADA",
    "CD244"  = "CD244 (2B4)",
    "FASLG"  = "FASLG (FasL)",
    "SLAMF6" = "SLAMF6 (NTB-A)",
    "CD5"    = "CD5"
  )
)


###
# Longitudinal GEE model - working correlation structure
###
# Independence, because the feature (protein NPX) is a time-varying
# predictor. Only an independence working correlation guarantees the visit-specific
# slopes (NPX_mean, abs_slope_6m, abs_slope_12m) estimate the per-visit association
# (Pepe & Anderson 1994); its estimates closely match the per-visit linear regressions
# (small differences because age/sex effects are shared across visits), and the
# robust (sandwich) SEs still account for repeated measures within a patient.
# A non-diagonal structure also mixes in within-patient changes, which barely track
# VO2peak here: a 60-protein check (2026-11-16) found Unstructured shrank the 6m/12m
# slopes to ~0.3-0.4x of the per-visit estimates.
# Previously "Unstructured" (chosen because it was QIC-best for 70% of 100 features vs
# 1% for AR-M-dependent(1)). QIC rates efficiency, not whether the estimand is the
# per-visit slope, so the report's "QIC-preferred structure" check is expected to FLAG.
# The within/between model uses the same setting. Under Independence its within term
# equals the patient fixed-effects estimate (lm(Y ~ X + factor(patient) + time design)),
# checked by simulation 2026-11-17; the QIC check is expected to FLAG there too.
# Options: "Independence", "Exchangeable", "AR-M-dependent(1)", "Unstructured"
gee_corstr <- "Independence"

# Structures compared against each other in the report's QIC/CIC table.
gee_corstr_candidates <- c("Independence", "Exchangeable",
                           "AR-M-dependent(1)", "Unstructured")


###
# Longitudinal GEE model - influence sensitivity analysis
###
# A patient flagged as influential (cluster Cook's D > 4/n) in more than this
# percentage of the sampled diagnostic models is a global outlier rather than a
# feature-specific one. The report refits the significant features with these
# patients dropped and reports how many findings survive.
# Raise toward 75 to test only the most extreme patients; lower toward 25 to
# test a wider set. Set to 100 to effectively disable the analysis.
gee_influence_pct_cutoff <- 50

# Maximum number of features refitted in the sensitivity analysis. The refit set
# is the features the full model called significant; beyond this cap a seeded
# random subsample of them is used to bound runtime.
gee_sensitivity_max_features <- 300


###
# Longitudinal within/between (hybrid) GEE
###
# How the within component is built:
#   "fe_exact"     - residualised on the patient-centred time design; equals the
#                    patient fixed-effects estimate even with missing visits (default)
#   "visit_centre" - visit-centred value minus the patient mean; simpler, slightly
#                    biased with unbalanced visit patterns (sensitivity option)
gee_wb_within_method <- "fe_exact"


###
# VO2peak change cutoffs for the descriptive plots (mL/kg/min)
###
# Patients are split into decline (delta < -cutoff), stable (|delta| <= cutoff) and improve.
# proteomics_data_processing.R: Baseline -> 12m trend-line plot and delta VO2peak (12m - Baseline)
# histogram, in vo2_distributions/deltaVO2peak_cutoff_<cutoff>/ (3.5 = 1 MET; supplementary figure).
vo2peak_delta_cutoff <- 3.5
# assess_metadata.R: delta VO2peak histogram and trend-line panels of the composite
# Baseline/change VO2peak figure (VO2peak_baseline_and_change_panels_BCDE.png).
manuscript_delta_vo2peak_cutoff <- 1


###
# Plotting
###
font_size <- 25
font_style <- "Roboto"

# Font size that fixed figure width/height arguments were chosen against. fig_dims() in
# common_functions.R scales a canvas by font_size / this value, so text keeps its proportion
# to the panel when font_size is raised.
house_reference_font_size <- 16.5

# GO:BP category colors for enrichment plots
gobp_palette <- c(
	"Immune / Inflammation"       = "#f47a00",
	"Metabolism"                  = "#007191",
	"Endocrine / Energy Homeostasis" = "#6A51A3",
	"Cell Cycle / Proliferation"  = "#009E73",
	"Cell Death / Stress"         = "#9c5177",
	"ECM / Adhesion"              = "#999999",
	"Morphogenesis / Remodeling"  = "#E69F00",
	"Signaling"                   = "#CC79A7",
	"Muscle"                      = "#62c8d3",
	"Other"                       = "#414141"
)

# Timepoint colors
timepoint_palette <- c("Baseline" = "#0072B2", "6m" = "#E69F00", "12m" = "#CC79A7")

# Volcano plot labels: feature names longer than this many characters are drawn as "*M1",
# "*M2", ... (numbered by p-value) and written out in a footnote under the plot.
volcano_label_max_chars <- 20

blue_plot_color <- "#2166AC"
red_plot_color <- "#B2182B"

# Significance markers on heatmaps: the symbol says which test was used.
# padj = adjusted p-value cutoff (filled circle); pval = raw p-value cutoff (open circle).
sig_marker_shapes <- c(padj = 16, pval = 1)
sig_marker_stroke <- 1.2 # line width for open symbols so they stay visible on dark tiles

###
# Outcome Variable
###
# Proteomics Bioimpedance
outcome_variable_list <- c("PBF", "PSMM")

###
# VO2peak per kg lean body mass, Baseline sensitivity analysis
###
lbm_sensitivity_covars <- covars  # same covariates as the Baseline linear regression
lbm_sensitivity_fdr_cutoff <- 0.05
