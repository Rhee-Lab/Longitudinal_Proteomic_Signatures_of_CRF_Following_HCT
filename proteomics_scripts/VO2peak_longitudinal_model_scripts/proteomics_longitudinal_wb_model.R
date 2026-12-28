###
# Within/between (hybrid) decomposition GEE for longitudinal proteomics data
#
# Companion to proteomics_longitudinal_model.R (per-visit slopes). That model
# compares patients with each other at each visit; this one separates, for each
# protein, a patient's average level (between) from their visit-to-visit
# deviation around it (within):
#
#   VO2peak[i,t] ~ NPX_between[i] + NPX_within[i,t] + visit
#                  [+ TRANSPLANT_TYPE + TRANSPLANT_TYPE:visit] + covars
#
#   NPX_within  - does a patient's protein going up or down track their own
#                 VO2peak going up or down? Stable patient traits are controlled
#                 by design (equals the patient fixed-effects estimate under an
#                 independence working correlation; see decompose_within_between).
#   NPX_between - association of patient-average protein level with VO2peak.
#   NPX_within_minus_between - test that the two differ (the negative of
#                 Mundlak's contextual effect). Measurement noise attenuates the
#                 within term more than the between term, so a negative value is
#                 expected for real between-patient associations and is not by
#                 itself evidence of confounding.
#
# Using glmtoolbox package in R
# https://cran.r-project.org/web/packages/glmtoolbox/index.html
###

library(glmtoolbox)
library(openxlsx)
library(dplyr)
source(here::here("common_functions.R"))
# Seed set in common_functions.R via config.R


###
# To run code as a function:
run_proteomics_longitudinal_wb_model <- function(subset_HCT_type, covars,
                                                 adjust_HCT_type_by_visit = (subset_HCT_type == "ALL"),
                                                 within_method = gee_wb_within_method,
                                                 feature_subset = NULL) {
###

###
# Values
###
input_folder <- get_input_folder()
output_folder <- get_output_folder()
data_processing_folder <- folder_data_processing # in output_folder
output_script_folder <- folder_prot_wb_results

proteomics_input_filename <- "proteomics_data_processed.csv"
patient_metadata_filename <- "proteomics_patient_metadata.csv"

# Column names in processed proteomics data
patient_id_col_name <- "PTID"
timepoint_col_name <- "visit"
olink_id_col_name <- "OlinkID"
npx_mean_col_name <- "NPX_mean"

# Column names (relevant) in patient metadata:
metadata_patient_id_col_name <- "PTID"
metadata_hct_type_col_name <- "TRANSPLANT_TYPE"
metadata_vo2_col_names <- c("VO2peak_Baseline", "VO2peak_6m", "VO2peak_12m")

# Model terms: exact coefficient names, plus the within - between contrast
within_col  <- "NPX_within"
between_col <- "NPX_between"
contrast_label <- "NPX_within_minus_between"
wb_terms <- c(within_col, between_col)
wb_contrasts <- setNames(list(setNames(c(1, -1), c(within_col, between_col))), contrast_label)
all_terms <- c(wb_terms, contrast_label)


###
# Take into account HCT type subsets
###
if (subset_HCT_type == "ALLO" || subset_HCT_type == "AUTO") {
  data_processing_folder <- paste0(subset_HCT_type, "_", data_processing_folder)
  proteomics_input_filename <- gsub(".csv", paste0("_", subset_HCT_type, ".csv"), proteomics_input_filename)
  patient_metadata_filename <- gsub(".csv", paste0("_", subset_HCT_type, ".csv"), patient_metadata_filename)
  output_script_folder <- paste0(subset_HCT_type, "_", output_script_folder)
  filename_suffix <- paste0("_", subset_HCT_type)
} else if (subset_HCT_type == "ALL") {
  filename_suffix <- ""
} else {
  stop("Invalid subset_HCT_type specified. Please choose 'ALLO', 'AUTO', or 'ALL'.")
}

if (adjust_HCT_type_by_visit) {
  if (subset_HCT_type != "ALL") stop("adjust_HCT_type_by_visit = TRUE requires subset_HCT_type = 'ALL'.")
  output_script_folder <- paste0(output_script_folder, "_adj_HCTtype_x_visit")
}
if (!is.null(feature_subset)) output_script_folder <- paste0(output_script_folder, "_smoketest")
within_method <- match.arg(within_method, c("fe_exact", "visit_centre"))


###
# Organize Directories
###
output_dir <- file.path(output_folder, output_script_folder)
ensure_dir(output_dir)


###
# Import Data and create prot_df (same construction as the per-visit model)
###
prot_measurements <- read.csv(file.path(output_folder, data_processing_folder, proteomics_input_filename))
patient_meta <- read.csv(file.path(output_folder, data_processing_folder, patient_metadata_filename))
patient_meta <- patient_meta[, c(metadata_patient_id_col_name, metadata_hct_type_col_name,
                                 metadata_vo2_col_names, covars)]
if (!is.null(feature_subset)) {
  prot_measurements <- prot_measurements[prot_measurements[[olink_id_col_name]] %in% feature_subset, ]
}

prot_df <- merge(prot_measurements, patient_meta, by = patient_id_col_name)

vo2_col_map <- c("Baseline" = "VO2peak_Baseline", "6m" = "VO2peak_6m", "12m" = "VO2peak_12m")
prot_df$VO2peak_at_tp <- NA_real_
for (tp in names(vo2_col_map)) {
  mask <- prot_df[[timepoint_col_name]] == tp
  prot_df$VO2peak_at_tp[mask] <- prot_df[[vo2_col_map[tp]]][mask]
}
prot_df <- prot_df[, !(names(prot_df) %in% metadata_vo2_col_names)]

prot_df[[timepoint_col_name]] <- factor(prot_df[[timepoint_col_name]], levels = timepoint_order)
prot_df <- prot_df[order(prot_df[[patient_id_col_name]], prot_df[[timepoint_col_name]]), ]
wave_map <- setNames(seq_along(timepoint_order), timepoint_order)
prot_df$wave <- wave_map[as.character(prot_df[[timepoint_col_name]])]


###
# Covariates (same handling as the per-visit model)
###
for (cv in covars) {
  if (cv %in% colnames(prot_df) && is.character(prot_df[[cv]])) prot_df[[cv]] <- factor(prot_df[[cv]])
}
valid_covars <- covars[sapply(prot_df[covars], function(x) mean(is.na(x)) <= 0.5)]

report_covars <- covars
if (adjust_HCT_type_by_visit) {
  if (anyNA(prot_df[[metadata_hct_type_col_name]])) stop("Missing ", metadata_hct_type_col_name, " values.")
  prot_df[[metadata_hct_type_col_name]] <- factor(prot_df[[metadata_hct_type_col_name]])
  report_covars <- union(covars, metadata_hct_type_col_name)
}

covar_source_pre_impute <- prot_df[!duplicated(prot_df[[patient_id_col_name]]),
                                   c(patient_id_col_name, report_covars), drop = FALSE]

for (cv in valid_covars) {
  if (is.factor(prot_df[[cv]])) {
    prot_df[[cv]] <- impute_factor_mode(prot_df[[cv]])
  } else {
    prot_df[[cv]] <- impute_numeric_mean(prot_df[[cv]])
  }
}


###
# Time design, decomposition and formula
###
# Time-varying design terms. They enter the formula and are removed from the
# within component, so the within slope is net of the cohort visit trend (and of
# transplant-type-specific visit trends when adjusted).
wb_time_terms <- c(timepoint_col_name,
                   if (adjust_HCT_type_by_visit) c(metadata_hct_type_col_name,
                                                   paste0(metadata_hct_type_col_name, ":", timepoint_col_name)))
wb_time_design <- stats::reformulate(wb_time_terms)

# Per-protein decomposition. Used by the main loop and, through the report's
# prepare_subset hook, by every diagnostic refit, so a leave-patients-out refit
# rebuilds the components on the reduced cohort.
prep <- function(sub) {
  decompose_within_between(sub, npx_mean_col_name, patient_id_col_name, timepoint_col_name,
                           "VO2peak_at_tp", within_col, between_col,
                           time_design = wb_time_design, method = within_method)
}

build_wb_formula <- function(df_subset) {
  keep_covars <- if (length(valid_covars) == 0) character(0) else {
    valid_covars[sapply(df_subset[valid_covars], function(x) {
      if (is.factor(x) || is.character(x)) return(length(unique(na.omit(x))) > 1)
      stats::sd(x, na.rm = TRUE) > 0
    })]
  }
  stats::reformulate(c(between_col, within_col, wb_time_terms, keep_covars), response = "VO2peak_at_tp")
}


###
# Fit GEE Model per Protein
###
olink_ids <- unique(prot_df[[olink_id_col_name]])
results_list <- vector("list", length(olink_ids))
within_share <- rep(NA_real_, length(olink_ids))

for (i in seq_along(olink_ids)) {
  olink_id <- olink_ids[i]
  na_result <- data.frame(
    OlinkID = olink_id, term = all_terms,
    beta = NA_real_, se = NA_real_, CI95_lower = NA_real_, CI95_upper = NA_real_,
    zValue = NA_real_, p = NA_real_, row.names = NULL
  )

  sub <- prep(prot_df[prot_df[[olink_id_col_name]] == olink_id, ])

  # Pre-checks: enough rows, and both components vary
  if (nrow(sub) < 3 ||
      !isTRUE(stats::sd(sub[[within_col]]) > 1e-12) ||
      !isTRUE(stats::sd(sub[[between_col]]) > 1e-12)) {
    results_list[[i]] <- na_result
    next
  }
  within_share[i] <- stats::var(sub[[within_col]]) /
    (stats::var(sub[[within_col]]) + stats::var(sub[[between_col]]))

  results_list[[i]] <- tryCatch({
    glmgee_model <- fit_gee_safely(build_wb_formula(sub), sub,
                                   id_col = patient_id_col_name, wave_col = "wave",
                                   corstr = gee_corstr)
    data.frame(
      OlinkID = olink_id,
      gee_term_estimates(glmgee_model, terms = wb_terms, contrasts = wb_contrasts),
      row.names = NULL, stringsAsFactors = FALSE
    )
  },
  warning = function(w) {
    message(paste("Warning for OlinkID", olink_id, ":", conditionMessage(w)))
    return(na_result)
  },
  error = function(e) {
    message(paste("Error for OlinkID", olink_id, ":", conditionMessage(e)))
    return(na_result)
  })
}

# BH FDR per term
glmgee_results <- do.call(rbind, results_list) %>%
  group_by(term) %>%
  mutate(FDR = p.adjust(p, method = "BH")) %>%
  ungroup()

write.xlsx(glmgee_results, file.path(output_dir, paste0("Proteomics_GEE_WB_results", filename_suffix, ".xlsx")),
           rowNames = FALSE)


###
# Model Performance Report
###
output_dir_diagnostics <- file.path(output_dir, "Model_Diagnostics")
ensure_dir(output_dir_diagnostics)

visits_per_patient <- table(unique(prot_df[!is.na(prot_df$VO2peak_at_tp),
                                           c(patient_id_col_name, timepoint_col_name)])[[patient_id_col_name]])
model_description <- c(
  "MODEL: within/between (hybrid) decomposition of each protein.",
  paste0("  VO2peak_at_tp ~ ", between_col, " + ", within_col, " + ",
         paste(wb_time_terms, collapse = " + "),
         if (length(valid_covars)) paste0(" + ", paste(valid_covars, collapse = " + ")) else ""),
  paste0("  ", between_col, ": patient mean of the visit-centred protein level."),
  paste0("  ", within_col, ": deviation from the patient's own mean, net of the time design (method: ",
         within_method, ")."),
  paste0("  ", contrast_label, ": within minus between (negative of Mundlak's contextual effect)."),
  "  Components use only visits with both the protein and VO2peak present.",
  "  Under an independence working correlation, between-term estimates weight patients by",
  "  their number of visits.",
  paste0("  Patients with a single usable visit (inform the between term only): ",
         sum(visits_per_patient == 1), " of ", length(visits_per_patient), "."),
  paste0("  Median within-patient share of protein variance: ",
         formatC(stats::median(within_share, na.rm = TRUE), format = "f", digits = 3), ".")
)
interpretation_lines <- c(
  "    - Findings are associational. The within term is the association of a",
  "      patient's deviation from their own average with their VO2peak (stable",
  "      patient traits controlled by design); the between term is the association",
  "      of patient-average level; within_minus_between tests whether they differ.",
  "      Measurement noise attenuates the within term more than the between term.")

run_gee_model_report(
  model_df        = prot_df,
  results_df      = glmgee_results,
  feature_col     = olink_id_col_name,
  build_formula   = build_wb_formula,
  id_col          = patient_id_col_name,
  wave_col        = "wave",
  timepoint_col   = timepoint_col_name,
  outcome_col     = "VO2peak_at_tp",
  predictor_name  = NULL,
  covars          = report_covars,
  output_dir      = output_dir_diagnostics,
  report_file     = file.path(output_dir, paste0("report", filename_suffix, ".txt")),
  script_label    = paste0("proteomics_longitudinal_wb_model.R (GEE within/between: protein NPX -> VO2peak)",
                           if (adjust_HCT_type_by_visit) "; + TRANSPLANT_TYPE x visit" else ""),
  subset_HCT_type = subset_HCT_type,
  corstr          = gee_corstr,
  corstr_candidates    = gee_corstr_candidates,
  influence_pct_cutoff = gee_influence_pct_cutoff,
  n_sens_features      = gee_sensitivity_max_features,
  covar_source    = covar_source_pre_impute,
  filename_suffix = filename_suffix,
  primary_term    = within_col,
  terms           = wb_terms,
  contrasts       = wb_contrasts,
  prepare_subset  = prep,
  model_description    = model_description,
  interpretation_lines = interpretation_lines
)


###
# p-value histograms and beta distributions per term
###
ensure_dir(file.path(output_dir, "PValue_Histograms"))
subfolder_beta_distributions <- file.path(output_dir, "Beta_Distributions")
ensure_dir(subfolder_beta_distributions)
for (term in all_terms) {
  term_results <- glmgee_results[glmgee_results$term == term, ]
  pvalue_histogram(term_results$p, file.path(output_dir, "PValue_Histograms"), term, filename_suffix)
  plot_beta_distribution(term_results, subfolder_beta_distributions, term, filename_suffix)
}


###
# Venn diagrams: proteins significant for the within vs the between term
###
output_dir_venn <- file.path(output_dir, "Venn_Diagrams")
ensure_dir(output_dir_venn)
res_list <- list(Within  = glmgee_results %>% filter(term == within_col),
                 Between = glmgee_results %>% filter(term == between_col))
olink_mapped_venn <- read.csv(file.path(input_folder, "olink_mapped.csv")) %>%
  mutate(ENTREZID = as.character(ENTREZID), OlinkID = as.character(OlinkID))
for (dir_cfg in list(c("any", "Significant Proteins, Within vs Between"),
                     c("positive", "Proteins with Positive Association to VO2"),
                     c("negative", "Proteins with Negative Association to VO2"))) {
  generate_sig_venn_diagram(res_list, title = dir_cfg[2], output_dir = output_dir_venn,
                            filename_suffix = filename_suffix, beta_dir = dir_cfg[1],
                            protein_mapping = olink_mapped_venn, pval_col = "FDR", pval_cutoff = 0.05)
}

invisible(glmgee_results)
}


# Only run when executed directly (not when sourced from another script)
if (sys.nframe() == 0L) {
  run_proteomics_longitudinal_wb_model(subset_HCT_type = "ALL", covars = covars)
}