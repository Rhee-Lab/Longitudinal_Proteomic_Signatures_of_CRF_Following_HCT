###
# Generalized Esimating Equations (GEE) for longitudinal proteomics data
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
run_proteomics_longitudinal_model <- function(subset_HCT_type, covars, adjust_HCT_type_by_visit = FALSE) {
###

###
# Values
###
input_folder <- get_input_folder()
output_folder <- get_output_folder()
data_processing_folder <- folder_data_processing # in output_folder
output_script_folder <- folder_prot_gee_results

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
# Also, covars are metadata column names


###
# Take into account HCT type subsets
###
if (subset_HCT_type == "ALLO" || subset_HCT_type == "AUTO") {
  # Adjust all relevant file paths and names for ALLO or AUTO subset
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

# Transplant type x visit adjustment only makes sense when both types are present
if (adjust_HCT_type_by_visit) {
  if (subset_HCT_type != "ALL") stop("adjust_HCT_type_by_visit = TRUE requires subset_HCT_type = 'ALL'.")
  output_script_folder <- paste0(output_script_folder, "_adj_HCTtype_x_visit")
}


###
# Organize Directories
###
output_dir <- file.path(output_folder, output_script_folder)
ensure_dir(output_dir)


###
# Import Data
###
# Processed protein NPX measurements and patient metadata in proteomics dataset
prot_measurements <- read.csv(file.path(output_folder, data_processing_folder, proteomics_input_filename))
patient_meta <- read.csv(file.path(output_folder, data_processing_folder, patient_metadata_filename))

# Filter patient_meta for only columns of relevance to the analysis (patient ID, HCT type, VO2 values, covariates to adjust)
relevant_metadata_cols <- c(metadata_patient_id_col_name, metadata_hct_type_col_name, metadata_vo2_col_names, covars)
patient_meta <- patient_meta[, relevant_metadata_cols]


###
# Create prot_df
###
# Merge proteomics measurements with patient metadata
prot_df <- merge(prot_measurements, patient_meta, by = patient_id_col_name)

# Map VO2 value based on the visit timepoint
vo2_col_map <- c("Baseline" = "VO2peak_Baseline", "6m" = "VO2peak_6m", "12m" = "VO2peak_12m")
prot_df$VO2peak_at_tp <- NA_real_
for (tp in names(vo2_col_map)) {
  mask <- prot_df[[timepoint_col_name]] == tp
  prot_df$VO2peak_at_tp[mask] <- prot_df[[vo2_col_map[tp]]][mask]
}

# Remove previous VO2 columns and keep only VO2peak_at_tp
prot_df <- prot_df[, !(names(prot_df) %in% metadata_vo2_col_names)]

# Sort by patient ID and timepoint
prot_df[[timepoint_col_name]] <- factor(prot_df[[timepoint_col_name]], levels = timepoint_order)
prot_df <- prot_df[order(prot_df[[patient_id_col_name]], prot_df[[timepoint_col_name]]), ]

# Add integer wave index so glmgee can correctly compute AR lag distances even
# when patients are missing timepoints (e.g. Baseline + 12m only = lag-2, not lag-1)
wave_map <- setNames(seq_along(timepoint_order), timepoint_order)  # Baseline=1, 6m=2, 12m=3
prot_df$wave <- wave_map[as.character(prot_df[[timepoint_col_name]])]


###
# Fit GEE Model per Protein
###
# Preprocess covariates on full dataset before per-protein loop
# Factorize character covariates
for (cv in covars) {
  if (cv %in% colnames(prot_df) && is.character(prot_df[[cv]])) prot_df[[cv]] <- factor(prot_df[[cv]])
}

# Pre-filter covariates with >50% missingness across all data
valid_covars <- covars[sapply(prot_df[covars], function(x) mean(is.na(x)) <= 0.5)]

# Transplant type for the type x visit sensitivity adjustment (never imputed:
# a patient without a type cannot be placed in either arm)
report_covars <- covars
if (adjust_HCT_type_by_visit) {
  if (anyNA(prot_df[[metadata_hct_type_col_name]])) stop("Missing ", metadata_hct_type_col_name, " values.")
  prot_df[[metadata_hct_type_col_name]] <- factor(prot_df[[metadata_hct_type_col_name]])
  report_covars <- union(covars, metadata_hct_type_col_name)
}

# Snapshot per-patient covariate missingness before imputation, so the model
# performance report can state the imputation rate.
covar_source_pre_impute <- prot_df[!duplicated(prot_df[[patient_id_col_name]]),
                                   c(patient_id_col_name, report_covars), drop = FALSE]

# Impute missing covariate values
for (cv in valid_covars) {
  if (is.factor(prot_df[[cv]])) {
    prot_df[[cv]] <- impute_factor_mode(prot_df[[cv]])
  } else {
    prot_df[[cv]] <- impute_numeric_mean(prot_df[[cv]])
  }
}

# GEE model formula structure (built per protein inside the loop):
# Both VO2peak_at_tp and NPX_mean are time-varying: each row carries the values for that
# patient at that specific timepoint. glmgee fits a single population-average model across
# all rows simultaneously, using 'id' to model within-patient correlation.
#
# Terms:
#   NPX_mean              - population-average NPX-VO2 slope when visit=Baseline (the reference
#                           level). Estimated jointly from all timepoints via dummy coding.
#   visit                 - average VO2 shift at 6m and 12m relative to Baseline, independent
#                           of protein level (captures the overall post-HCT VO2 trajectory).
#   NPX_mean:visit        - how much the NPX-VO2 slope changes at 6m and 12m relative to
#                           Baseline (tests whether the protein-VO2 relationship evolves over time).
#   covars                - confounders adjusted for; not of primary interest.
#   TRANSPLANT_TYPE + TRANSPLANT_TYPE:visit - only when adjust_HCT_type_by_visit = TRUE:
#                           a separate ALLO-vs-AUTO VO2peak difference at each visit.

# Build the per-protein model formula. Defined as a function rather than inline
# so that the diagnostics pass (run_gee_model_report) refits exactly the models
# that were reported, including the per-protein covariate dropping below.
build_protein_formula <- function(df_subset) {
    # Drop zero-variance covariates for this protein's subset
    keep_covars <- if (length(valid_covars) == 0) character(0) else {
        valid_covars[sapply(df_subset[valid_covars], function(x) {
            if (is.factor(x) || is.character(x)) return(length(unique(na.omit(x))) > 1)
            stats::sd(x, na.rm = TRUE) > 0
        })]
    }

    hct_terms <- if (adjust_HCT_type_by_visit) {
        paste0(" + ", metadata_hct_type_col_name, " + ",
               metadata_hct_type_col_name, ":", timepoint_col_name)
    } else ""

    as.formula(
        if (length(keep_covars) == 0) {
            paste0("VO2peak_at_tp ~ ",
                   npx_mean_col_name, " + ",
                   timepoint_col_name, " + ",
                   paste(npx_mean_col_name, ":", timepoint_col_name, sep = ""),
                   hct_terms)
        } else {
            paste0("VO2peak_at_tp ~ ",
                   npx_mean_col_name, " + ",
                   timepoint_col_name, " + ",
                   paste(npx_mean_col_name, ":", timepoint_col_name, sep = ""), " + ",
                   paste(keep_covars, collapse = " + "),
                   hct_terms)
        }
    )
}

# Derived simple slopes: label -> the interaction term whose coefficient is added
# to the NPX_mean main effect. Absolute slope at 6m = beta(NPX_mean) +
# beta(NPX_mean:visit6m). Passed to both the fitting loop and the model report so
# the sensitivity refit produces exactly the same set of terms.
simple_slope_map <- c(
    abs_slope_6m  = paste0(npx_mean_col_name, ":visit6m"),
    abs_slope_12m = paste0(npx_mean_col_name, ":visit12m")
)

# Fetch unique olink_ids
olink_ids <- unique(prot_df[[olink_id_col_name]])
results_list <- vector("list", length(olink_ids))

# For each olink_id, fit a GEE model and store results
for (i in seq_along(olink_ids)) {
    olink_id <- olink_ids[i]
    prot_df_subset <- prot_df[prot_df[[olink_id_col_name]] == olink_id, ]

    # NA placeholder rows (one per expected term) returned on pre-check failure or model error
    na_result <- data.frame(
        OlinkID = olink_id,
        term = c(npx_mean_col_name,
                 unname(simple_slope_map),
                 names(simple_slope_map)),
        beta = NA_real_, se = NA_real_, CI95_lower = NA_real_, CI95_upper = NA_real_,
        zValue = NA_real_, p = NA_real_,
        row.names = NULL
    )

    # Pre-checks: minimum sample size and zero NPX variance
    if (nrow(prot_df_subset) < 3) {
        results_list[[i]] <- na_result
        next
    }
    if (stats::sd(prot_df_subset[[npx_mean_col_name]], na.rm = TRUE) == 0) {
        results_list[[i]] <- na_result
        next
    }

    # Build formula with covariates that passed validation for this protein
    protein_formula <- build_protein_formula(prot_df_subset)

    results_list[[i]] <- tryCatch({
        # Clusters by patient; `wave` (integer time index) gives lag-based structures
        # the correct spacing for patients with missing timepoints. fit_gee_safely()
        # drops `waves` for Independence, which glmgee rejects when it is supplied.
        # Working correlation set in config.R; family defaults to gaussian.
        glmgee_model <- fit_gee_safely(protein_formula, prot_df_subset,
                                       id_col = patient_id_col_name, wave_col = "wave",
                                       corstr = gee_corstr)

        # Coefficient table for NPX_mean, its visit interactions, and the derived
        # simple slopes at 6m and 12m. gee_term_estimates() is shared with the
        # model report's leave-influential-patients-out refit, so the sensitivity
        # analysis computes these terms exactly the way they were computed here.
        # See common_functions.R for why it bypasses summary()$coefficients.
        data.frame(
            OlinkID = olink_id,
            gee_term_estimates(glmgee_model, npx_mean_col_name, simple_slope_map),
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

# Generate BH FDR-adjusted p-values per term (grouped by term for correct BH correction)
glmgee_results <- do.call(rbind, results_list) %>%
    group_by(term) %>%
    mutate(FDR = p.adjust(p, method = "BH")) %>%
    ungroup()

# Save results to xlsx
write.xlsx(glmgee_results, file.path(output_dir, paste0("Proteomics_GEE_results", filename_suffix, ".xlsx")), rowNames = FALSE)
# NPX_mean term:         population-average NPX-VO2 slope at Baseline (visit = reference level);
#                        both NPX_mean and VO2peak_at_tp are time-varying. All Betas are estimated
#                        jointly from all timepoints, and the beta for NPX_mean applies to Baseline rows.
# NPX_mean:visit6m term: difference in the NPX-VO2 slope at 6m vs Baseline.
#                        Absolute slope at 6m = beta(NPX_mean) + beta(NPX_mean:visit6m).
# NPX_mean:visit12m term: difference in the NPX-VO2 slope at 12m vs Baseline.
#                        Absolute slope at 12m = beta(NPX_mean) + beta(NPX_mean:visit12m).


###
# Model Performance Report
###
# Writes report<suffix>.txt plus diagnostic plots and GEE_Model_Diagnostics.xlsx.
# Covers cohort/design, fit success, working-correlation choice (QIC/CIC),
# per-feature diagnostics on a seeded subsample, test-statistic calibration,
# subject-level influence, a leave-influential-patients-out sensitivity refit,
# and an advisory publication-readiness checklist.
# See the GEE diagnostics section of common_functions.R.
output_dir_diagnostics <- file.path(output_dir, "Model_Diagnostics")
ensure_dir(output_dir_diagnostics)

run_gee_model_report(
    model_df        = prot_df,
    results_df      = glmgee_results,
    feature_col     = olink_id_col_name,
    build_formula   = build_protein_formula,
    id_col          = patient_id_col_name,
    wave_col        = "wave",
    timepoint_col   = timepoint_col_name,
    outcome_col     = "VO2peak_at_tp",
    predictor_name  = npx_mean_col_name,
    covars          = report_covars,
    output_dir      = output_dir_diagnostics,
    report_file     = file.path(output_dir, paste0("report", filename_suffix, ".txt")),
    script_label    = paste0("proteomics_longitudinal_model.R (GEE: protein NPX -> VO2peak over time)",
                             if (adjust_HCT_type_by_visit) "; sensitivity: + TRANSPLANT_TYPE x visit" else ""),
    subset_HCT_type = subset_HCT_type,
    corstr          = gee_corstr,
    corstr_candidates    = gee_corstr_candidates,
    simple_slopes        = simple_slope_map,
    influence_pct_cutoff = gee_influence_pct_cutoff,
    n_sens_features      = gee_sensitivity_max_features,
    covar_source    = covar_source_pre_impute,
    filename_suffix = filename_suffix
)


###
# Generate p-value Histograms Per Term
###
ensure_dir(file.path(output_dir, "PValue_Histograms"))
for (term in c(npx_mean_col_name, paste0(npx_mean_col_name, ":visit6m"), paste0(npx_mean_col_name, ":visit12m"),
               "abs_slope_6m", "abs_slope_12m")) {

    term_results <- glmgee_results
    term_results <- term_results[term_results$term == term, ]
    # : is not a valid character for filenames, so replace with _ for histogram filename
    label <- gsub(":", "_", term)
    pvalue_histogram(term_results$p, file.path(output_dir, "PValue_Histograms"), label, filename_suffix)
}


###
# Plot beta coefficient distributions per term
###
subfolder_beta_distributions <- file.path(output_dir, "Beta_Distributions")
ensure_dir(subfolder_beta_distributions)

for (term in c(npx_mean_col_name, paste0(npx_mean_col_name, ":visit6m"), paste0(npx_mean_col_name, ":visit12m"),
               "abs_slope_6m", "abs_slope_12m")) {
    term_results <- glmgee_results[glmgee_results$term == term, ]
    label <- gsub(":", "_", term)
    plot_beta_distribution(term_results, subfolder_beta_distributions, label, filename_suffix)
}


###
# Generate Venn Diagrams of Sig. Proteins Between Contrasts
###
output_dir_venn <- file.path(output_dir, "Venn_Diagrams")
ensure_dir(output_dir_venn)

# Split results into separate dataframes for each term
baseline_results <- glmgee_results %>% filter(term == npx_mean_col_name)
abs_slope_6m_results <- glmgee_results %>% filter(term == "abs_slope_6m")
abs_slope_12m_results <- glmgee_results %>% filter(term == "abs_slope_12m")
res_list <- list(Baseline = baseline_results, `6m` = abs_slope_6m_results, `12m` = abs_slope_12m_results)

# Load Olink protein annotations for Excel summaries
olink_mapped_venn <- read.csv(file.path(input_folder, "olink_mapped.csv")) %>%
  mutate(ENTREZID = as.character(ENTREZID), OlinkID = as.character(OlinkID))

# Any beta_direction, FDR<0.05
generate_sig_venn_diagram(res_list, title = "Significant Proteins Across Timepoints", output_dir = output_dir_venn, filename_suffix = filename_suffix, beta_dir = "any", protein_mapping = olink_mapped_venn, pval_col = "FDR", pval_cutoff = 0.05, font_size = font_size)
# Positive beta_direction, FDR<0.05
generate_sig_venn_diagram(res_list, title = "Proteins with Positive Association to VO2", output_dir = output_dir_venn, filename_suffix = filename_suffix, beta_dir = "positive", protein_mapping = olink_mapped_venn, pval_col = "FDR", pval_cutoff = 0.05, font_size = font_size)
# Negative beta_direction, FDR<0.05
generate_sig_venn_diagram(res_list, title = "Proteins with Negative Association to VO2", output_dir = output_dir_venn, filename_suffix = filename_suffix, beta_dir = "negative", protein_mapping = olink_mapped_venn, pval_col = "FDR", pval_cutoff = 0.05, font_size = font_size)

# Table image of the proteins significant (FDR < 0.05) at all 3 visits (Baseline, 6m and 12m
# visit-specific slopes), with protein descriptions and the Baseline beta and adjusted p-value
generate_sig_all_contrasts_table(res_list, protein_mapping = olink_mapped_venn, pval_col = "FDR", pval_cutoff = 0.05,
                                 output_file = file.path(output_dir_venn, paste0("Table_Sig_All_CrossSectional_Contrasts", filename_suffix, ".png")))

}


# Only run when executed directly (not when sourced from another script)
if (sys.nframe() == 0L) {
  run_proteomics_longitudinal_model(subset_HCT_type = "ALL", covars = c("AgeatHCT", "gender"))
}