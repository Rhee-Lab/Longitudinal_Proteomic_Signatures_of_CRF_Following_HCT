###
# Assess sample metadata for the proteomics dataset
#
# - check for sample coverage over timepoints
# - check if any missing covariate values across patients (need to be imputed)
###

library(ggplot2)
library(gridExtra)
library(grid)
library(tidyr)
library(dplyr)
source(here::here("common_functions.R"))


###
# Functions
###
save_timepoint_table <- function(df, filename) {
  table_grob <- tableGrob(df, rows = NULL,
                          theme = ttheme_default(
                            core = list(fg_params = list(cex = 0.5),
                                        padding = unit(c(10, 10), "mm")),
                            colhead = list(fg_params = list(cex = 0.50),
                                           padding = unit(c(10, 10), "mm"))
                          ))
  png(filename, width=1000, height=1000, res=100)
  grid.arrange(table_grob, padding = unit(0.1, "line"))
  dev.off()
}

generate_transplant_type_coverage_table <- function(ptid_timepoint_cols, dataset_name, timepoint_order = c("Baseline", "6m", "12m")) {
  ptid_timepoint_df <- data.frame(PTID_timepoint = ptid_timepoint_cols, stringsAsFactors = FALSE)
  ptid_timepoint_df$PTID <- sapply(strsplit(ptid_timepoint_df$PTID_timepoint, "_"), `[`, 1)
  ptid_timepoint_df$PTID <- gsub("^X", "", ptid_timepoint_df$PTID)
  ptid_timepoint_df$Timepoint <- sapply(strsplit(ptid_timepoint_df$PTID_timepoint, "_"), `[`, 2)
  
  ptid_timepoint_df <- merge(ptid_timepoint_df, patient_metadata[, c("PTID", "TRANSPLANT_TYPE")], by = "PTID", all.x = TRUE)
  ptid_timepoint_df <- ptid_timepoint_df[!is.na(ptid_timepoint_df$TRANSPLANT_TYPE), ]
  
  coverage_counts <- ptid_timepoint_df %>%
    group_by(TRANSPLANT_TYPE, Timepoint) %>%
    summarise(Count = n()) %>%
    ungroup()
  coverage_counts$Timepoint <- gsub("_", "", coverage_counts$Timepoint)
  coverage_counts$TRANSPLANT_TYPE <- factor(coverage_counts$TRANSPLANT_TYPE, levels = c("AUTO", "ALLO"))
  coverage_counts$Timepoint <- factor(coverage_counts$Timepoint, levels = timepoint_order)
  coverage_counts <- coverage_counts[order(coverage_counts$TRANSPLANT_TYPE, coverage_counts$Timepoint), ]
  colnames(coverage_counts)[colnames(coverage_counts) == "TRANSPLANT_TYPE"] <- "HCT Type"
  save_timepoint_table(coverage_counts, file.path(output_folder, output_script_folder, paste0(dataset_name, "_PTID-HCTtype-timepoint_counts.png")))
}

generate_transplant_type_coverage_barplot <- function(ptid_timepoint_cols, dataset_name, font_size = plot_font_size(), timepoint_order = c("Baseline", "6m", "12m")) {
  ptid_timepoint_df <- data.frame(PTID_timepoint = ptid_timepoint_cols, stringsAsFactors = FALSE)
  ptid_timepoint_df$PTID <- sapply(strsplit(ptid_timepoint_df$PTID_timepoint, "_"), `[`, 1)
  ptid_timepoint_df$PTID <- gsub("^X", "", ptid_timepoint_df$PTID)
  ptid_timepoint_df$Timepoint <- sapply(strsplit(ptid_timepoint_df$PTID_timepoint, "_"), `[`, 2)
  
  ptid_timepoint_df <- merge(ptid_timepoint_df, patient_metadata[, c("PTID", "TRANSPLANT_TYPE")], by = "PTID", all.x = TRUE)
  ptid_timepoint_df <- ptid_timepoint_df[!is.na(ptid_timepoint_df$TRANSPLANT_TYPE), ]
  
  coverage_counts <- ptid_timepoint_df %>%
    group_by(TRANSPLANT_TYPE, Timepoint) %>%
    summarise(Count = n()) %>%
    ungroup()
  coverage_counts$Timepoint <- gsub("_", "", coverage_counts$Timepoint)
  coverage_counts$TRANSPLANT_TYPE <- factor(coverage_counts$TRANSPLANT_TYPE, levels = c("AUTO", "ALLO"))
  coverage_counts$Timepoint <- factor(coverage_counts$Timepoint, levels = timepoint_order)
  
  p <- ggplot(coverage_counts, aes(x = Timepoint, y = Count, fill = TRANSPLANT_TYPE)) +
    geom_bar(stat = "identity", position = "dodge", width = 0.7) +
    geom_text(aes(label = Count), position = position_dodge(width = 0.7), vjust = -0.5,
              size = font_size / .pt, colour = "black", family = font_style) +
    scale_fill_manual(values = c("AUTO" = "#4c488d", "ALLO" = "#5fa2b6")) +
    scale_y_continuous(expand = expansion(mult = c(0, 0.12))) +   # bars start at 0; room for count labels
    labs(title = paste0(dataset_name, ": Sample Coverage by HCT Type"),
         x = "Timepoint",
         y = "Number of Samples",
         fill = "HCT Type") +
    theme_house(font_size) +
    theme(legend.position = "top")

  ggsave(file.path(output_folder, output_script_folder, paste0(dataset_name, "_PTID-HCTtype-timepoint_barplot.png")),
         p, width = 9, height = 7, dpi = 600, bg = "white")
}

predict_sedentary_vo2 <- function(age, sex, ref_df, sex_cols = pred_sex_cols) {
  # Sedentary predicted VO2peak (ml/kg/min) for each age/sex from the reference table.
  # Ages between table rows are linearly interpolated; ages outside the table range are
  # linearly extrapolated from the two end rows (the table is linear in age).
  out <- rep(NA_real_, length(age))
  x <- ref_df$Age
  n <- length(x)
  for (s in names(sex_cols)) {
    idx <- which(sex == s & !is.na(age))
    if (length(idx) == 0) next
    y <- ref_df[[sex_cols[[s]]]]
    a <- age[idx]
    val <- approx(x, y, xout = a)$y
    lo <- a < x[1]
    hi <- a > x[n]
    val[lo] <- y[1] + (a[lo] - x[1]) * (y[2] - y[1]) / (x[2] - x[1])
    val[hi] <- y[n] + (a[hi] - x[n]) * (y[n] - y[n - 1]) / (x[n] - x[n - 1])
    out[idx] <- val
  }
  out
}

summarise_vs_predicted <- function(d) {
  # Actual vs predicted VO2peak summary for one group of PTID-visits
  n <- nrow(d)
  if (n < 3) return(NULL)
  tt <- t.test(d$VO2peak_actual, d$VO2peak_predicted, paired = TRUE)
  wt <- wilcox.test(d$VO2peak_actual, d$VO2peak_predicted, paired = TRUE, exact = FALSE)
  n_below <- sum(d$Below_prediction)
  bt <- binom.test(n_below, n)
  pct <- d$Percent_of_predicted
  data.frame(
    n = n,
    mean_actual = mean(d$VO2peak_actual), sd_actual = sd(d$VO2peak_actual),
    mean_predicted = mean(d$VO2peak_predicted), sd_predicted = sd(d$VO2peak_predicted),
    mean_difference = unname(tt$estimate), se = unname(tt$stderr),
    CI.L = tt$conf.int[1], CI.R = tt$conf.int[2],
    mean_pct_predicted = mean(pct), median_pct_predicted = median(pct),
    Q1_pct_predicted = unname(quantile(pct, 0.25)), Q3_pct_predicted = unname(quantile(pct, 0.75)),
    n_below_predicted = n_below, pct_below_predicted = 100 * n_below / n,
    pct_below_CI.L = 100 * bt$conf.int[1], pct_below_CI.R = 100 * bt$conf.int[2],
    paired_t_p = tt$p.value, wilcoxon_signed_rank_p = wt$p.value
  )
}


###
# Values
###
input_folder <- get_input_folder()
output_folder <- get_output_folder()
output_script_folder <- folder_assess_metadata
timepoints <- c("_Baseline", "_6m", "_12m")
patient_metadata_filename <- "Patient_data.csv"
colors <- timepoint_palette

# Proteomics
batch_correction_subfolder <- folder_batch_corr
prot_filename <- "proteomics_wide_corrected.csv"

# VO2 data
vo2_data_filename <- "CRESTpfizer_VO2peak_100125_filtered.csv"

# VO2 predictions data (based on age, sex)
vo2_predictions_filename <- "Age-predicted_VO2s.xlsx"
# Only the Sedentary reference columns are used (ml/kg/min), keyed by Patient_data gender
pred_sex_cols <- c("F" = "Female.Sedentary", "M" = "Male.Sedentary")
sex_labels <- c("F" = "Female", "M" = "Male")
sex_palette <- c("Female" = "#D55E00", "Male" = "#009E73")
# Age used for the prediction at each visit = AgeatHCT + offset (years)
pred_age_offset <- c("Baseline" = 0, "6m" = 0.5, "12m" = 1)

# Baseline PFT/CPET export (REDCap): one row per patient, record_id_num = PTID, peak RER in cpet_rer
baseline_cpet_filename <- "Baseline_PFT_CPET_Cleaned_SC_032725.xlsx"
rer_cutoff <- 1.10   # peak RER > 1.10 taken as a maximal effort
rer_cutoff_label <- sprintf("%.2f", rer_cutoff)


###
# Organize Directories
###
ensure_dir(output_folder)
ensure_dir(file.path(output_folder, output_script_folder))


###
# Import data
###
prot_df <- read.csv(file.path(output_folder, batch_correction_subfolder, prot_filename))
patient_metadata <- read.csv(file.path(input_folder, patient_metadata_filename))
vo2_data_df <- read.csv(file.path(output_folder, batch_correction_subfolder, vo2_data_filename))
vo2_predictions_data_df <- openxlsx::read.xlsx(file.path(input_folder, vo2_predictions_filename))
vo2_predictions_data_df <- vo2_predictions_data_df[order(vo2_predictions_data_df$Age), ]
baseline_cpet_df <- openxlsx::read.xlsx(file.path(input_folder, baseline_cpet_filename))


###
# Assess metadata and sample coverage
###
# From patient_metadata, remove rows with NA cpet_vo2_adjusted_num
patient_metadata <- patient_metadata[!is.na(patient_metadata$cpet_vo2_adjusted_num), ]

# For prot_df, keep only PTIDs that are present in patient_metadata (after removing those with NA cpet_vo2_adjusted_num)
valid_ptids <- patient_metadata$PTID
# Create all combinations of valid PTIDs with timepoints
valid_ptid_timepoint_cols <- c(outer(valid_ptids, timepoints, paste0))
# Add leading "X" to valid_ptid_timepoint_cols to match the format in the dataframes
valid_ptid_timepoint_cols <- paste0("X", valid_ptid_timepoint_cols)
prot_df <- prot_df %>%
  dplyr::select(OlinkID, any_of(valid_ptid_timepoint_cols))

# Remove PTID_visit entries for PTID_visits that are not in vo2_data_df (use PTID and visit columns)
vo2_ptid_visit_cols <- paste0("X", vo2_data_df$PTID, "_", vo2_data_df$visit)
prot_df <- prot_df %>%
  dplyr::select(OlinkID, any_of(vo2_ptid_visit_cols))

# PTID_visit labels are the columns
prot_ptid_visit_cols <- colnames(prot_df)[-1] # after "OlinkID"

# Extract PTID from PTID_timepoint
prot_ptid_extracted <- sapply(strsplit(prot_ptid_visit_cols, "_"), `[`, 1)
print(paste("Number of PTIDs in proteomics data:", length(unique(prot_ptid_extracted))))

# Print # PTIDs per timepoints (_Baseline, _6m, _12m)
for (tp in timepoints) {
  num_ptids <- sum(grepl(tp, prot_ptid_visit_cols))
  print(paste("Number of PTIDs at timepoint for proteomics", tp, ":", num_ptids))
}


###
# Create a figure with number of unique PTIDs per timepoint.
###
# Format for PTID timepoint info: colnam is "PTID_timepoint"
timepoint_counts <- data.frame(
  Timepoint = timepoints,
  Proteomics = sapply(timepoints, function(tp) sum(grepl(tp, prot_ptid_visit_cols)))
)

# Clean up timepoint labels for display
timepoint_counts$Timepoint <- gsub("_", "", timepoint_counts$Timepoint)

# Save table
save_timepoint_table(timepoint_counts, file.path(output_folder, output_script_folder, "PTID_timepoint_counts.png"))


###
# Assess TRANSPLANT_TYPE distribution across timepoints
###
# Remove any blank TRANSPLANT_TYPE valued rows
patient_metadata <- patient_metadata[!is.na(patient_metadata$TRANSPLANT_TYPE) & patient_metadata$TRANSPLANT_TYPE != "", ]


generate_transplant_type_coverage_table(prot_ptid_visit_cols, "Proteomics", timepoint_order = timepoint_order)

generate_transplant_type_coverage_barplot(prot_ptid_visit_cols, "Proteomics", timepoint_order = timepoint_order)


###
# Proteomics PTIDs by timepoint
###
prot_ptids_by_tp <- list()
for (tp in timepoints) {
  tp_label <- gsub("_", "", tp)
  # Get PTID_timepoint strings that contain this timepoint
  matching_strings <- prot_ptid_visit_cols[grepl(tp, prot_ptid_visit_cols, fixed = TRUE)]
  # Extract PTID by removing the timepoint suffix
  ptids_raw <- unique(gsub(tp, "", matching_strings, fixed = TRUE))
  # Remove leading "X" from PTIDs
  prot_ptids_by_tp[[tp_label]] <- gsub("^X", "", ptids_raw)
}

###
# Proteomics-only PTID presence heatmap
###
# Proteomics samples whose PTID-visit has a VO2peak (CPET) value, so a visit missing CPET shows as Absent.
prot_presence_df <- data.frame(PTID = unique(unlist(prot_ptids_by_tp)), stringsAsFactors = FALSE)
for (tp in timepoint_order) {
  prot_presence_df[[tp]] <- prot_presence_df$PTID %in% prot_ptids_by_tp[[tp]]
}

# Group patients by which follow-up samples are missing (Baseline is present for everyone
# with proteomics + CPET), so each missingness pattern forms one labelled band
fu_tps <- setdiff(timepoint_order, timepoint_order[1])   # 6m, 12m
miss_6m  <- !prot_presence_df[[fu_tps[1]]]
miss_12m <- !prot_presence_df[[fu_tps[2]]]
prot_presence_df$Pattern <- ifelse(miss_6m & miss_12m, paste0("Missing ", fu_tps[1], " and ", fu_tps[2]),
                            ifelse(miss_6m, paste0("Missing ", fu_tps[1], " only"),
                            ifelse(miss_12m, paste0("Missing ", fu_tps[2], " only"), "All timepoints")))
pattern_levels <- c(paste0("Missing ", fu_tps[1], " and ", fu_tps[2]), paste0("Missing ", fu_tps[1], " only"),
                    paste0("Missing ", fu_tps[2], " only"), "All timepoints")   # top to bottom
pattern_n <- table(factor(prot_presence_df$Pattern, levels = pattern_levels))
pattern_labels <- setNames(paste0(pattern_levels, "\n(n = ", as.integer(pattern_n), ")"), pattern_levels)

prot_presence_long <- prot_presence_df %>%
  pivot_longer(cols = all_of(timepoint_order), names_to = "Timepoint", values_to = "Present") %>%
  mutate(Present = ifelse(Present, "Present", "Absent"),
         Timepoint = factor(Timepoint, levels = timepoint_order),
         Pattern = factor(Pattern, levels = pattern_levels))
prot_presence_long$PTID <- factor(prot_presence_long$PTID, levels = sort(unique(prot_presence_df$PTID)))

# Sample count per timepoint, shown in the x-axis labels
prot_tp_counts <- sapply(timepoint_order, function(tp) length(prot_ptids_by_tp[[tp]]))

# One text size for every label in the figure
prot_hm_text_size <- 55

# Each timepoint column is as wide as its widest x-axis label line (plus a little padding),
# so the figure width follows from the text size instead of being set by hand
prot_x_labels <- paste0(timepoint_order, "\n(n = ", prot_tp_counts, ")")
prot_col_width_in <- max(sapply(unlist(strsplit(prot_x_labels, "\n")), function(txt) {
  convertWidth(grobWidth(textGrob(txt, gp = gpar(fontsize = prot_hm_text_size, fontfamily = font_style))),
               "in", valueOnly = TRUE)
})) + 0.3
prot_panel_width <- unit(prot_col_width_in * length(timepoint_order), "in")

# Heatmap: x-axis labels move to the timepoint colour bar below; the Status legend sits in
# the empty strip column beside the bottom ("All timepoints") band
p_prot_main <- ggplot(prot_presence_long, aes(x = Timepoint, y = PTID, fill = Present)) +
  geom_tile(color = "white", linewidth = 0.5) +
  facet_grid(Pattern ~ ., scales = "free_y", space = "free_y", labeller = as_labeller(pattern_labels)) +
  scale_x_discrete(expand = c(0, 0)) +
  scale_fill_manual(values = c("Present" = "#2E7D32", "Absent" = "#BDBDBD"),
                    breaks = c("Absent", "Present")) +
  labs(x = NULL,
       y = paste0("Patient ID (n = ", nrow(prot_presence_df), ")"),
       fill = "Status") +
  theme_minimal(base_size = prot_hm_text_size) +
  theme(text            = element_text(size = prot_hm_text_size, colour = "black"),
        axis.title.y    = element_text(size = prot_hm_text_size, colour = "black"),
        axis.text.y     = element_blank(),
        axis.ticks.y    = element_blank(),
        axis.text.x     = element_blank(),
        strip.text.y    = element_text(size = prot_hm_text_size, colour = "black", angle = 0, hjust = 0, vjust = 0.5),
        strip.clip      = "off",   # the 2-line label is taller than the thin "Missing 6m and 12m" band
        panel.spacing.y = unit(2, "lines"),
        panel.widths    = prot_panel_width,
        legend.position = "inside",
        legend.position.inside      = c(1, 0),
        legend.justification.inside = c(0, 0),
        legend.title    = element_text(size = prot_hm_text_size, colour = "black"),
        legend.text     = element_text(size = prot_hm_text_size, colour = "black"),
        legend.key.size = unit(2, "lines"),
        legend.margin   = margin(l = 15),
        panel.grid      = element_blank(),
        plot.margin     = margin(t = 30, r = 8, b = 0, l = 8))

# Timepoint colour bar (Baseline / 6m / 12m) with the per-timepoint sample counts
p_prot_bar <- ggplot(data.frame(Timepoint = factor(timepoint_order, levels = timepoint_order), y = 1),
                     aes(x = Timepoint, y = y, fill = Timepoint)) +
  geom_tile(color = "white", linewidth = 0.5) +
  scale_fill_manual(values = setNames(colors[seq_along(timepoint_order)], timepoint_order), guide = "none") +
  scale_x_discrete(labels = prot_x_labels, expand = c(0, 0)) +
  theme_void(base_size = prot_hm_text_size) +
  theme(axis.text.x  = element_text(size = prot_hm_text_size, colour = "black", hjust = 0.5,
                                    lineheight = 0.9, margin = margin(t = 10)),
        panel.widths = prot_panel_width,
        plot.margin  = margin(t = 0, r = 8, b = 10, l = 8))

p_prot <- patchwork::wrap_plots(p_prot_main, p_prot_bar, ncol = 1, heights = c(60, 1))

# All widths are now absolute (fixed panel width + text), so the figure is exactly as wide as its content
prot_fig_width_in <- convertWidth(sum(patchwork::patchworkGrob(p_prot)$widths), "in", valueOnly = TRUE)
ggsave(file.path(output_folder, output_script_folder, "PTID_presence_heatmap_proteomics.png"), p_prot,
       width = prot_fig_width_in, height = 30, dpi = 600, bg = "white")


###
# Proteomics-only PTID presence heatmap, coloured by reason for absence
###
# An absent visit either has no proteomics sample, or has a sample but no VO2peak (CPET)
# value and was removed before batch correction. The CPET file (CRESTpfizer_VO2_100125.csv)
# only has rows for visits that have a proteomics sample, so for visits without a sample
# it cannot tell whether CPET was done: "missing both" is not distinguishable from
# "missing proteomics only" and both appear as "No proteomics sample".
#
# Proteomics samples before the VO2peak filter: read from the raw Olink files, with the
# same control/bridging removal and SampleID parsing as proteomics_batch_correction_ComBat.R
raw_olink_dir <- file.path(input_folder, "Raw_Olink_NPX_data")
raw_olink_files <- list.files(raw_olink_dir, pattern = "EXTENDED_NPX.*\\.csv$", full.names = TRUE)
raw_samples <- unique(do.call(rbind, lapply(raw_olink_files, function(f) {
  unique(data.table::fread(f, select = c("SampleID", "Sample_Type"), data.table = FALSE))
})))
raw_samples <- raw_samples[!grepl("CTRL|CONTROL|Pool|Bridging", raw_samples$SampleID, ignore.case = TRUE) &
                           !grepl("Control", raw_samples$Sample_Type, ignore.case = TRUE), ]
raw_split <- strsplit(trimws(raw_samples$SampleID), "_")
raw_samples$PTID  <- sapply(raw_split, function(x) if (length(x) >= 2) x[2] else NA_character_)
raw_samples$visit <- trimws(sapply(raw_split, function(x) if (length(x) >= 3) x[3] else NA_character_))
raw_samples$visit <- dplyr::case_when(raw_samples$visit %in% c("Year 1", "Year1") ~ "12m",
                                      raw_samples$visit %in% c("Month 6", "Month6", "month 6") ~ "6m",
                                      TRUE ~ raw_samples$visit)
raw_prot_ptid_visits <- unique(paste(raw_samples$PTID, raw_samples$visit, sep = "_"))

reason_levels <- c("Present", "Missing CPET (sample removed)", "No proteomics sample")
reason_long <- prot_presence_long %>%
  mutate(PTID_visit = paste(PTID, Timepoint, sep = "_"),
         Reason = case_when(Present == "Present" ~ reason_levels[1],
                            PTID_visit %in% raw_prot_ptid_visits ~ reason_levels[2],
                            TRUE ~ reason_levels[3]),
         Reason = factor(Reason, levels = reason_levels))

# Within each pattern band, order patients by reason at 6m then 12m so colours cluster
reason_rank <- reason_long %>%
  mutate(r = as.integer(Reason)) %>%
  dplyr::select(PTID, Timepoint, r) %>%
  pivot_wider(names_from = Timepoint, values_from = r)
reason_order <- reason_rank %>%
  arrange(desc(.data[[fu_tps[1]]]), desc(.data[[fu_tps[2]]]), desc(as.character(PTID))) %>%
  pull(PTID) %>% as.character()
reason_long$PTID <- factor(as.character(reason_long$PTID), levels = rev(reason_order))

# Counts per timepoint and reason, for the x-axis labels
reason_counts <- reason_long %>% dplyr::count(Timepoint, Reason) %>%
  pivot_wider(names_from = Reason, values_from = n, values_fill = 0)
reason_x_labels <- sapply(timepoint_order, function(tp) {
  r <- reason_counts[reason_counts$Timepoint == tp, ]
  paste0(tp, "\n(n = ", r[[reason_levels[1]]], ")")
})
reason_legend_n <- reason_long %>% dplyr::count(Reason, .drop = FALSE)
reason_legend_labels <- setNames(paste0(reason_levels, " (", reason_legend_n$n[match(reason_levels, reason_legend_n$Reason)], ")"),
                                 reason_levels)

p_prot_reason <- ggplot(reason_long, aes(x = Timepoint, y = PTID, fill = Reason)) +
  geom_tile(color = "white", linewidth = 0.5) +
  facet_grid(Pattern ~ ., scales = "free_y", space = "free_y", labeller = as_labeller(pattern_labels)) +
  scale_fill_manual(values = c("Present" = "#2E7D32", "Missing CPET (sample removed)" = "#E07B39",
                               "No proteomics sample" = "#BDBDBD"),
                    labels = reason_legend_labels, drop = FALSE) +
  scale_x_discrete(labels = reason_x_labels) +
  labs(x = NULL,
       y = paste0("Patient ID (n = ", nrow(prot_presence_df), ")"),
       fill = NULL) +
  guides(fill = guide_legend(ncol = 1)) +
  theme_minimal(base_size = 14) +
  theme(axis.title.y   = element_text(size = 50),
        axis.text.y    = element_blank(),
        axis.ticks.y   = element_blank(),
        axis.text.x    = element_text(size = 40, hjust = 0.5, colour = "black", margin = margin(t = 10)),
        strip.text.y   = element_text(size = 34, angle = 0, hjust = 0),
        panel.spacing.y = unit(1.2, "lines"),
        legend.position = "top",
        legend.text    = element_text(size = 40),
        legend.key.size = unit(2, "lines"),
        panel.grid     = element_blank(),
        plot.margin    = margin(t = 8, r = 8, b = 10, l = 8))

ggsave(file.path(output_folder, output_script_folder, "PTID_presence_heatmap_proteomics_by_reason.png"), p_prot_reason,
       width = 20, height = 31, dpi = 600, bg = "white")


###
# Spreadsheet: missing CPET and proteomics data per patient and visit
###
# One row per cohort patient x visit. CPET status comes from the raw CPET file (before the
# NA filter in proteomics_batch_correction_ComBat.R), so a missing VO2peak is split into
# "no CPET record" (no row for that visit) and "VO2peak NA" (row with an empty value).
# Proteomics status: a raw Olink sample exists, and whether it is in the analysed data
# (samples without VO2peak are removed before batch correction).
cpet_raw <- read.csv(file.path(input_folder, "CRESTpfizer_VO2_100125.csv"), check.names = FALSE)
names(cpet_raw)[1] <- "PTID"   # drop the BOM from the first header
cpet_visit_map <- setNames(timepoint_order, seq_along(timepoint_order) - 1)
cpet_raw <- cpet_raw %>%
  mutate(PTID = as.character(PTID),
         visit = unname(cpet_visit_map[as.character(visit)])) %>%
  group_by(PTID, visit) %>%
  summarise(cpet_record = TRUE, VO2peak = suppressWarnings(max(cpet_vo2_adjusted_num, na.rm = TRUE)), .groups = "drop") %>%
  mutate(VO2peak = ifelse(is.finite(VO2peak), VO2peak, NA_real_))

missing_cpet_prot_df <- tidyr::expand_grid(
    patient_metadata %>% transmute(PTID = as.character(PTID), TRANSPLANT_TYPE),
    visit = timepoint_order) %>%
  left_join(cpet_raw, by = c("PTID", "visit")) %>%
  mutate(cpet_record = cpet_record %in% TRUE,
         CPET_status = case_when(!is.na(VO2peak) ~ "Present",
                                 cpet_record     ~ "Missing (VO2peak NA)",
                                 TRUE            ~ "Missing (no CPET record)"),
         Missing_CPET = CPET_status != "Present",
         Proteomics_sample = paste(PTID, visit, sep = "_") %in% raw_prot_ptid_visits,
         Proteomics_in_analysis = mapply(function(p, v) p %in% prot_ptids_by_tp[[v]], PTID, visit),
         Proteomics_status = case_when(Proteomics_in_analysis ~ "Present",
                                       Proteomics_sample      ~ "Sample removed (no VO2peak)",
                                       TRUE                   ~ "No proteomics sample"),
         # Missing = no sample collected; a collected sample without VO2peak counts as present
         # here (otherwise every missing-CPET visit would also be missing proteomics)
         Missing_proteomics = !Proteomics_sample,
         Missing_category = case_when(!Missing_CPET & !Missing_proteomics ~ "Complete",
                                      Missing_CPET & Missing_proteomics   ~ "Missing CPET and proteomics",
                                      Missing_CPET                        ~ "Missing CPET only",
                                      TRUE                                ~ "Missing proteomics only"),
         visit = factor(visit, levels = timepoint_order)) %>%
  arrange(PTID, visit) %>%
  dplyr::select(PTID, TRANSPLANT_TYPE, visit, Missing_category, Missing_CPET, CPET_status, VO2peak,
                Missing_proteomics, Proteomics_status, Proteomics_sample, Proteomics_in_analysis)

if (any(missing_cpet_prot_df$Proteomics_in_analysis & missing_cpet_prot_df$Missing_CPET)) {
  warning("Some analysed proteomics samples have no VO2peak in the raw CPET file; check the CPET input.")
}

missing_only_df <- missing_cpet_prot_df %>%
  filter(Missing_category != "Complete") %>%
  dplyr::select(PTID, TRANSPLANT_TYPE, visit, Missing_category, Missing_CPET, Missing_proteomics)

wb_missing <- openxlsx::createWorkbook()
openxlsx::addWorksheet(wb_missing, "Missing_visits")
openxlsx::writeData(wb_missing, "Missing_visits", missing_only_df, headerStyle = openxlsx::createStyle(textDecoration = "bold"))
openxlsx::freezePane(wb_missing, "Missing_visits", firstRow = TRUE)
openxlsx::setColWidths(wb_missing, "Missing_visits", cols = seq_len(ncol(missing_only_df)), widths = "auto")
openxlsx::saveWorkbook(wb_missing, file.path(output_folder, output_script_folder, "PTID_missing_CPET_proteomics_by_visit.xlsx"),
                       overwrite = TRUE)


############################################################
# Actual vs predicted VO2peak
############################################################
# Each patient-visit's measured VO2peak is compared with the sedentary VO2peak predicted from
# age and sex (Sedentary columns of Age-predicted_VO2s.xlsx). Age at each visit = AgeatHCT +
# 0 / 0.5 / 1 year for Baseline / 6m / 12m, sex from Patient_data. Actual VO2peak
# (cpet_vo2_adjusted_num, ml/kg/min) comes from the filtered CPET table, so every CREST
# patient-visit with a VO2peak value is included, whether or not it has omics data. The file
# names carry the method name.
ref_age_range <- range(vo2_predictions_data_df$Age)

# Shared spreadsheet notes (method-specific notes come first)
shared_pred_notes <- c(
  paste0("VO2peak_actual = cpet_vo2_adjusted_num from ", vo2_data_filename, "; NA where no CPET at that visit."),
  "Percent_of_predicted = 100 * actual / predicted; VO2peak_minus_predicted = actual - predicted.",
  "Statistics: mean_difference with paired t-test 95% CI (CI.L, CI.R) and SE; Wilcoxon signed-rank test of actual vs predicted (BH-adjusted across all rows; Bonferroni-adjusted across the Sex = All rows shown in the percent-of-predicted figure); pct_below_predicted with exact binomial 95% CI.")

# predict(d) returns predicted VO2peak (ml/kg/min) for each row of the per-visit table d.
# age_col: column used as Age_for_prediction. visit_extra_cols: per-visit inputs written to the
# spreadsheets. pred_col / below_col: names of the predicted and below-prediction columns.
pred_methods <- list(
  sedentary = list(
    name = "sedentary",
    predict = function(d) predict_sedentary_vo2(d$Age_for_prediction, d$gender, vo2_predictions_data_df),
    age_col = "Age_HCT_offset",
    age_range = ref_age_range,
    pred_col = "VO2peak_predicted_sedentary", below_col = "Below_sedentary_prediction",
    visit_extra_cols = character(0),
    notes = c(
      paste0("Predicted VO2peak (ml/kg/min) = Sedentary reference value for the patient's sex and age, from ",
             vo2_predictions_filename, " (columns '", pred_sex_cols[["F"]], "' and '", pred_sex_cols[["M"]], "')."),
      paste0("Sex from ", patient_metadata_filename, ". Age_for_prediction = AgeatHCT (Baseline), AgeatHCT + 0.5 (6m), AgeatHCT + 1 (12m)."),
      paste0("Ages between table rows are linearly interpolated; ages outside ", ref_age_range[1], "-", ref_age_range[2],
             " are linearly extrapolated and flagged in Age_outside_reference_table.")),
    xlsx_file      = "Predicted_sedentary_VO2peak_by_PTID.xlsx",
    age_fig_file   = "VO2peak_actual_vs_sedentary_predicted_by_age.png",
    pct_file       = "VO2peak_percent_of_sedentary_predicted.png",
    base_pct_file  = "VO2peak_baseline_percent_of_sedentary_predicted.png",
    composite_file = "VO2peak_baseline_and_change_panels_BCDE.png",
    pct_title      = "VO<sub>2peak</sub> as a percentage of sedentary age- and sex-predicted VO<sub>2peak</sub>",
    pct_y_title    = "% of Age- and Sex-Predicted VO<sub>2peak</sub>",
    base_y_title   = "% of Age- and Sex-Predicted\nBaseline VO2peak",
    composite_y_title = "% of Age- and Sex-\nPredicted Baseline VO2peak")
)

# One row per PTID x visit: everything that does not depend on the prediction method
vo2_visits_long <- tidyr::expand_grid(
    patient_metadata %>% dplyr::select(PTID, gender, AgeatHCT, TRANSPLANT_TYPE),
    visit = timepoint_order) %>%
  left_join(vo2_data_df %>% dplyr::select(PTID, visit, VO2peak_actual = cpet_vo2_adjusted_num),
            by = c("PTID", "visit")) %>%
  mutate(Sex = unname(sex_labels[gender]),
         Age_HCT_offset = AgeatHCT + unname(pred_age_offset[visit]),
         visit = factor(visit, levels = timepoint_order)) %>%
  arrange(PTID, visit)

hct_levels <- c("All", sort(unique(vo2_visits_long$TRANSPLANT_TYPE)))
hct_facet_labels <- c("All" = "All Patients", "ALLO" = "Allogeneic Transplants", "AUTO" = "Autologous Transplants")
pct_font_size <- 14   # every text element except the title and subtitle
pct_base_colours <- c("All Patients" = "#494c4e", "AUTO" = "#4c488d", "ALLO" = "#5fa2b6")

# Baseline violin panel, styled to match VO2peak_violin_baseline_all_auto_allo.png
# (proteomics_data_processing/vo2_distributions). d_all has one row per patient per group
# ("All Patients", "AUTO", "ALLO"); the x-axis n labels are counted from it.
plot_base_violin_panel <- function(d_all, groups, yvar, ylim, y_breaks, axis_side = c("left", "right", "none"),
                                   y_title = NULL, hline = NULL, top_labels = NULL, bracket_label = NULL,
                                   show_n = TRUE) {
  axis_side <- match.arg(axis_side)
  show_y <- axis_side != "none"
  n_by_group <- table(d_all$group)
  x_labels <- setNames(paste0(names(n_by_group), "\nn = ", as.integer(n_by_group)), names(n_by_group))
  d <- d_all %>% filter(group %in% groups) %>% mutate(group = factor(group, levels = groups))
  p <- ggplot(d, aes(x = group, y = .data[[yvar]], fill = group, colour = group))
  p <- p +
    geom_violin(trim = FALSE, alpha = 0.5) +
    geom_jitter(width = 0.1, height = 0, alpha = 0.6, size = 1.4) +
    geom_boxplot(width = 0.15, outlier.shape = NA, linewidth = 0.8, fill = "white", colour = "black", alpha = 0.3)
  # Reference line drawn last so it sits on top of the violins, points and boxes
  if (!is.null(hline)) p <- p + geom_hline(yintercept = hline, linetype = "dashed", colour = "red", linewidth = 0.6)
  if (!is.null(top_labels)) {
    lab <- top_labels %>% filter(group %in% groups) %>% mutate(group = factor(group, levels = groups))
    p <- p + geom_text(data = lab, aes(y = ylim[2] * 0.95, label = label), colour = "black",
                       size = font_size / .pt, vjust = 1)
  }
  if (!is.null(bracket_label)) {
    y_br <- ylim[2] * 0.88; h_br <- ylim[2] * 0.02
    p <- p +
      annotate("segment", x = 1, xend = 2, y = y_br, yend = y_br, linewidth = 0.4) +
      annotate("segment", x = c(1, 2), xend = c(1, 2), y = y_br, yend = y_br - h_br, linewidth = 0.4) +
      annotate("text", x = 1.5, y = y_br + h_br * 1.5, label = bracket_label,
               size = font_size / .pt, vjust = 0, lineheight = 0.9)
  }
  p +
    scale_fill_manual(values = pct_base_colours) +
    scale_colour_manual(values = pct_base_colours) +
    scale_x_discrete(labels = if (show_n) x_labels else function(x) x) +
    scale_y_continuous(breaks = y_breaks, position = if (axis_side == "right") "right" else "left") +
    coord_cartesian(ylim = ylim) +
    labs(x = NULL, y = if (show_y) y_title else NULL) +
    theme_bw(base_size = font_size) +
    theme(axis.title          = element_text(size = font_size, colour = "black"),
          axis.text.x         = element_text(size = font_size, colour = "black", lineheight = 0.9),
          axis.text.y         = if (show_y) element_text(size = font_size, colour = "black") else element_blank(),
          axis.ticks.x        = element_line(colour = "black", linewidth = 0.5),
          axis.ticks.y        = if (show_y) element_line(colour = "black", linewidth = 0.5) else element_blank(),
          axis.ticks.length.x = unit(5, "pt"),
          axis.ticks.length.y = unit(if (show_y) 5 else 0, "pt"),
          panel.border        = element_rect(colour = "black", fill = NA, linewidth = 0.5),
          panel.grid          = element_blank(),
          legend.position     = "none",
          plot.margin         = switch(axis_side, left = margin(5, 0, 5, 5), right = margin(5, 5, 5, 0),
                                       none = margin(5, 0, 5, 0)))
}

save_with_note <- function(plots, note, file) {
  ggsave(file.path(output_folder, output_script_folder, file),
         patchwork::wrap_plots(plots, nrow = 1, widths = c(1, 2)) +
           patchwork::plot_annotation(subtitle = note,
                                      theme = theme(plot.subtitle = element_text(hjust = 0.5, size = 11,
                                                                                 family = font_style))),
         width = 7, height = 7, dpi = 600, bg = "white")
}


###
# Panel B (method-independent): measured Baseline VO2peak, all patients and by HCT type,
# AUTO vs ALLO one-sided Wilcoxon rank-sum (H_a: ALLO < AUTO)
###
base_actual_df <- vo2_visits_long %>% filter(visit == "Baseline", !is.na(VO2peak_actual))
base_actual_df <- bind_rows(base_actual_df %>% mutate(group = "All Patients"),
                            base_actual_df %>% mutate(group = TRANSPLANT_TYPE))
base_wt_p <- wilcox.test(base_actual_df$VO2peak_actual[base_actual_df$group == "ALLO"],
                         base_actual_df$VO2peak_actual[base_actual_df$group == "AUTO"],
                         alternative = "less", exact = FALSE)$p.value
vo2_base_ylim <- c(0, 54)
base_test_note_B <- "One-sided Wilcoxon rank-sum test, ALLO < AUTO."

# bracket_sep: the compact composite needs a one-line bracket label to fit its shorter panels
make_panel_b <- function(bracket_sep = "\n") list(
  plot_base_violin_panel(base_actual_df, "All Patients", "VO2peak_actual", vo2_base_ylim, seq(0, 50, 10), "left",
                         y_title = vo2_label("Baseline VO2peak")),
  plot_base_violin_panel(base_actual_df, c("AUTO", "ALLO"), "VO2peak_actual", vo2_base_ylim, seq(0, 50, 10), "none",
                         bracket_label = paste0(p_to_signif_symbol(base_wt_p), bracket_sep, "p=", signif(base_wt_p, 2))))
set.seed(1)
save_with_note(make_panel_b(), base_test_note_B, "VO2peak_baseline_actual.png")


###
# Panels D and E (method-independent) for the composite figures: delta VO2peak (12m - Baseline)
# histogram and Baseline -> 12m trend lines, rebuilt from the proteomics data processing patient
# metadata at config.R's manuscript_delta_vo2peak_cutoff.
###
prot_meta_path <- file.path(output_folder, folder_data_processing, "proteomics_patient_metadata.csv")
have_prot_meta <- file.exists(prot_meta_path)
if (have_prot_meta) {
  prot_meta <- read.csv(prot_meta_path)
  cut_val   <- manuscript_delta_vo2peak_cutoff
  panel_d <- plot_delta_outcome_var_histogram(prot_meta, NULL, "", font_size,
                                              cutoff_labels = data.frame(cutoff = c(-cut_val, cut_val)),
                                              outcome_var = "VO2peak")[["_delta_12m"]]
  panel_e <- plot_outcome_var_trendlines(prot_meta, NULL, "", font_size, delta_cutoff = cut_val,
                                         outcome_var = "VO2peak")
  fig_row2 <- patchwork::wrap_plots(panel_d, panel_e, nrow = 1, widths = c(1, 1.5))

  # Text report of the change distribution shown in panels D and E (same patients and cutoff)
  change_report_file <- file.path(output_folder, output_script_folder, "VO2peak_change_report.txt")
  if (file.exists(change_report_file)) file.remove(change_report_file)
  append_report_line(change_report_file, paste0("VO2peak change report (assess_metadata.R), run date: ", Sys.time()))
  append_report_line(change_report_file, paste0("Source: ", prot_meta_path))
  # The figure's cutoff first, then 1 MET (3.5 mL/kg/min) if different
  for (rc in unique(c(cut_val, 3.5))) {
    report_delta_outcome_var_summary(prot_meta, change_report_file, cutoff = rc, followup = "12m",
                                     outcome_var = "VO2peak",
                                     cutoff_label = if (rc == 3.5) "1 MET" else paste(rc, "mL/kg/min"))
  }
} else {
  message("Skipping composite VO2peak figures: ", prot_meta_path, " not found (run proteomics_data_processing.R).")
}


for (pm in pred_methods) {
  message("Predicted VO2peak method: ", pm$name)

  vo2_pred_long <- vo2_visits_long
  vo2_pred_long$Age_for_prediction <- vo2_pred_long[[pm$age_col]]
  vo2_pred_long$VO2peak_predicted <- pm$predict(vo2_pred_long)
  vo2_pred_long <- vo2_pred_long %>%
    mutate(Age_outside_reference_table = Age_for_prediction < pm$age_range[1] | Age_for_prediction > pm$age_range[2],
           VO2peak_minus_predicted = VO2peak_actual - VO2peak_predicted,
           Percent_of_predicted = 100 * VO2peak_actual / VO2peak_predicted,
           Below_prediction = VO2peak_actual < VO2peak_predicted) %>%
    dplyr::select(PTID, Sex, TRANSPLANT_TYPE, AgeatHCT, visit, Age_for_prediction, all_of(pm$visit_extra_cols),
                  Age_outside_reference_table, VO2peak_predicted, VO2peak_actual, VO2peak_minus_predicted,
                  Percent_of_predicted, Below_prediction)

  no_pred <- !is.na(vo2_pred_long$VO2peak_actual) & is.na(vo2_pred_long$VO2peak_predicted)
  if (any(no_pred)) message(pm$name, ": ", sum(no_pred), " PTID-visits with a VO2peak have no prediction (missing sex, age or weight): ",
                            paste(vo2_pred_long$PTID[no_pred], vo2_pred_long$visit[no_pred], collapse = ", "))
  n_outside <- length(unique(vo2_pred_long$PTID[vo2_pred_long$Age_outside_reference_table %in% TRUE]))
  print(paste0(pm$name, ": PTIDs with an age outside ", pm$age_range[1], "-", pm$age_range[2], ": ", n_outside))

  # PTID-visits with both actual and predicted VO2peak
  vo2_compare <- vo2_pred_long %>% filter(!is.na(VO2peak_actual), !is.na(VO2peak_predicted))

  # Spreadsheet columns carry the method name
  vo2_pred_long_out <- vo2_pred_long %>%
    dplyr::rename(all_of(setNames(c("VO2peak_predicted", "Below_prediction"), c(pm$pred_col, pm$below_col))))

  # Wide: one row per PTID, visit-specific columns grouped by visit
  visit_value_cols <- c("Age_for_prediction", pm$visit_extra_cols, pm$pred_col, "VO2peak_actual",
                        "VO2peak_minus_predicted", "Percent_of_predicted")
  id_cols <- c("PTID", "Sex", "TRANSPLANT_TYPE", "AgeatHCT")
  vo2_pred_wide <- vo2_pred_long_out %>%
    dplyr::select(all_of(id_cols), visit, all_of(visit_value_cols)) %>%
    pivot_wider(names_from = visit, values_from = all_of(visit_value_cols), names_glue = "{.value}_{visit}")
  vo2_pred_wide <- vo2_pred_wide[, c(id_cols,
                                     as.vector(t(outer(timepoint_order, visit_value_cols, function(tp, v) paste0(v, "_", tp)))))]

  # Statistics: actual vs predicted per visit, for all patients and by HCT type and sex
  vo2_stat_groups <- list()
  for (hct in c("All", sort(unique(vo2_compare$TRANSPLANT_TYPE)))) {
    for (sx in c("All", unname(sex_labels))) {
      for (tp in timepoint_order) {
        d <- vo2_compare %>% filter(visit == tp,
                                    hct == "All" | TRANSPLANT_TYPE == hct,
                                    sx == "All" | Sex == sx)
        s <- summarise_vs_predicted(d)
        if (!is.null(s)) vo2_stat_groups[[length(vo2_stat_groups) + 1]] <- cbind(HCT_type = hct, Sex = sx, Timepoint = tp, s)
      }
    }
  }
  vo2_pred_stats <- do.call(rbind, vo2_stat_groups)
  vo2_pred_stats$wilcoxon_signed_rank_p_BH <- p.adjust(vo2_pred_stats$wilcoxon_signed_rank_p, method = "BH")
  # Bonferroni across the tests shown in the percent-of-predicted figure (Sex = All: 3 HCT groups x 3 visits)
  plot_test_rows <- vo2_pred_stats$Sex == "All"
  vo2_pred_stats$wilcoxon_signed_rank_p_Bonferroni_figure <- NA_real_
  vo2_pred_stats$wilcoxon_signed_rank_p_Bonferroni_figure[plot_test_rows] <-
    p.adjust(vo2_pred_stats$wilcoxon_signed_rank_p[plot_test_rows], method = "bonferroni")

  # Write spreadsheet
  vo2_pred_notes <- data.frame(Note = c(pm$notes[1], shared_pred_notes[1], pm$notes[-1], shared_pred_notes[-1]))
  wb <- openxlsx::createWorkbook()
  for (sh in list(list("Predicted_VO2peak_by_PTID", vo2_pred_wide),
                  list("Predicted_VO2peak_long", vo2_pred_long_out),
                  list("Actual_vs_predicted_stats", vo2_pred_stats),
                  list("Notes", vo2_pred_notes))) {
    openxlsx::addWorksheet(wb, sh[[1]])
    openxlsx::writeData(wb, sh[[1]], sh[[2]], headerStyle = openxlsx::createStyle(textDecoration = "bold"))
    openxlsx::freezePane(wb, sh[[1]], firstRow = TRUE)
  }
  openxlsx::saveWorkbook(wb, file.path(output_folder, output_script_folder, pm$xlsx_file), overwrite = TRUE)


  ###
  # Figure: actual VO2peak against the prediction, by visit
  ###
  tp_n <- table(vo2_compare$visit)
  tp_strip_labels <- setNames(paste0(timepoint_order, " (n = ", as.integer(tp_n[timepoint_order]), ")"), timepoint_order)

  # Sedentary prediction depends on age and sex only: one prediction line per sex against age
  ref_line_ages <- seq(floor(min(vo2_compare$Age_for_prediction)), ceiling(max(vo2_compare$Age_for_prediction)), by = 0.5)
  ref_lines_df <- do.call(rbind, lapply(names(sex_labels), function(s) {
    data.frame(Sex = sex_labels[[s]], Age_for_prediction = ref_line_ages,
               VO2peak_predicted = pm$predict(data.frame(Age_for_prediction = ref_line_ages,
                                                         gender = rep(s, length(ref_line_ages)))))
  }))

  p_vo2_age <- ggplot(vo2_compare, aes(x = Age_for_prediction, y = VO2peak_actual, colour = Sex)) +
    geom_point(size = 1.8, alpha = 0.6) +
    geom_line(data = ref_lines_df, aes(y = VO2peak_predicted), linewidth = 1.1) +
    facet_wrap(~ visit, nrow = 1, labeller = as_labeller(tp_strip_labels)) +
    scale_colour_manual(values = sex_palette) +
    labs(title = "CREST VO2peak vs sedentary age- and sex-predicted VO2peak",
         subtitle = "Points: measured VO2peak. Lines: sedentary predicted VO2peak for each sex.",
         x = "Age at visit (years; age at HCT + 0 / 0.5 / 1)",
         y = "VO2peak (ml/kg/min)", colour = "Sex") +
    theme_minimal(base_size = 14) +
    theme(plot.title = element_text(face = "bold", hjust = 0.5),
          plot.subtitle = element_text(hjust = 0.5),
          strip.text = element_text(face = "bold", size = 13),
          panel.grid.minor = element_blank(),
          legend.position = "top")
  ggsave(file.path(output_folder, output_script_folder, pm$age_fig_file), p_vo2_age,
         width = 14, height = 5.5, dpi = 600, bg = "white")


  ###
  # Figure: percent of predicted VO2peak by visit, all patients and by HCT type
  ###
  pct_plot_df <- bind_rows(vo2_compare %>% mutate(HCT_type = "All"),
                           vo2_compare %>% mutate(HCT_type = TRANSPLANT_TYPE))
  pct_plot_df$HCT_type <- factor(pct_plot_df$HCT_type, levels = hct_levels)

  pct_label_y <- max(pct_plot_df$Percent_of_predicted) * 1.03
  pct_labels_df <- vo2_pred_stats %>%
    filter(Sex == "All") %>%
    mutate(HCT_type = factor(HCT_type, levels = hct_levels),
           visit = factor(Timepoint, levels = timepoint_order),
           label = paste0("n = ", n, "\n", p_to_signif_symbol(wilcoxon_signed_rank_p_Bonferroni_figure)),
           y = pct_label_y)

  p_vo2_pct <- ggplot(pct_plot_df, aes(x = visit, y = Percent_of_predicted)) +
    geom_hline(yintercept = 100, linetype = "dashed", colour = "red", linewidth = 0.6) +
    geom_jitter(aes(colour = visit), width = 0.18, height = 0, size = 1.3, alpha = 0.45) +
    geom_boxplot(aes(fill = visit), width = 0.5, alpha = 0.35, outlier.shape = NA, linewidth = 0.6) +
    geom_text(data = pct_labels_df, aes(y = y, label = label), size = pct_font_size / .pt, colour = "black",
              vjust = 0, lineheight = 0.95) +
    facet_wrap(~ HCT_type, nrow = 1, labeller = as_labeller(hct_facet_labels)) +
    scale_fill_manual(values = timepoint_palette, guide = "none") +
    scale_colour_manual(values = timepoint_palette, guide = "none") +
    scale_y_continuous(breaks = seq(25, 150, by = 25), expand = expansion(mult = c(0.03, 0.10))) +
    labs(title = pm$pct_title,
         subtitle = paste0("Red dashed line = 100% of predicted. Wilcoxon signed-rank test, actual vs predicted, ",
                           "Bonferroni-corrected for ", sum(plot_test_rows), " tests:\n", signif_symbol_legend),
         x = NULL, y = pm$pct_y_title) +
    theme_minimal(base_size = pct_font_size) +
    theme(text = element_text(colour = "black"),
          plot.title = ggtext::element_markdown(face = "bold", hjust = 0.5, colour = "black"),
          plot.subtitle = element_text(hjust = 0.5, size = 11, colour = "black"),
          axis.title.y = ggtext::element_markdown(size = pct_font_size, colour = "black"),
          axis.text = element_text(size = pct_font_size, colour = "black"),
          strip.text = element_text(face = "bold", size = pct_font_size, colour = "black"),
          panel.grid.minor = element_blank(),
          panel.grid.major.x = element_blank())

  ggsave(file.path(output_folder, output_script_folder, pm$pct_file), p_vo2_pct,
         width = 13, height = 7, dpi = 600, bg = "white")


  ###
  # Figure (panel C): Baseline-only percent of predicted VO2peak, all patients and by HCT type,
  # signed-rank test vs 100%. Not a dual axis with panel B: % of predicted is not a fixed
  # transform of VO2peak (the prediction varies by patient).
  ###
  # Bonferroni across the 3 tests shown in this figure (Baseline: All, ALLO, AUTO)
  pct_base_df <- pct_plot_df %>%
    filter(visit == "Baseline") %>%
    mutate(group = ifelse(HCT_type == "All", "All Patients", as.character(HCT_type)))
  pct_base_labels_df <- pct_labels_df %>%
    filter(visit == "Baseline") %>%
    mutate(p_bonf_base = p.adjust(wilcoxon_signed_rank_p, method = "bonferroni"),
           group = ifelse(HCT_type == "All", "All Patients", as.character(HCT_type)),
           label = p_to_signif_symbol(p_bonf_base))
  pct_base_ylim <- c(0, max(pct_base_df$Percent_of_predicted) * 1.32)
  base_test_note_C <- paste0("Red dashed line = 100% of predicted. Wilcoxon signed-rank test, actual vs predicted,\n",
                             "Bonferroni-corrected for ", nrow(pct_base_labels_df), " tests. ", signif_symbol_legend)

  # y_title_text: the compact composite needs a three-line y-axis title to fit its shorter panels
  make_panel_c <- function(show_n, y_title_text = pm$base_y_title) list(
    plot_base_violin_panel(pct_base_df, "All Patients", "Percent_of_predicted", pct_base_ylim, seq(0, 150, 50), "left",
                           y_title = vo2_label(y_title_text),
                           hline = 100, top_labels = pct_base_labels_df, show_n = show_n),
    plot_base_violin_panel(pct_base_df, c("AUTO", "ALLO"), "Percent_of_predicted", pct_base_ylim, seq(0, 150, 50), "none",
                           hline = 100, top_labels = pct_base_labels_df, show_n = show_n))
  set.seed(2)
  save_with_note(make_panel_c(show_n = TRUE), base_test_note_C, pm$base_pct_file)


  ###
  # Composite figure: B = Baseline VO2peak, C = % of predicted, D = delta VO2peak (12m - Baseline)
  # histogram, E = Baseline -> 12m trend lines
  ###
  if (have_prot_meta) {
    set.seed(2)
    panel_b_fig <- make_panel_b(bracket_sep = " ")
    # n is shown under panel B's x-axis labels; repeat it under C only where C has fewer
    # patients (no prediction for patients missing an input)
    same_n_as_b <- identical(as.vector(table(pct_base_df$group)[names(table(base_actual_df$group))]),
                             as.vector(table(base_actual_df$group)))
    panel_c_fig <- make_panel_c(show_n = !same_n_as_b, y_title_text = pm$composite_y_title)
    fig_row1 <- patchwork::wrap_plots(panel_b_fig[[1]], panel_b_fig[[2]], patchwork::plot_spacer(),
                                      panel_c_fig[[1]], panel_c_fig[[2]],
                                      nrow = 1, widths = c(1, 2, 0.3, 1, 2))
    ggsave(file.path(output_folder, output_script_folder, pm$composite_file),
           patchwork::wrap_plots(fig_row1, fig_row2, ncol = 1),
           width = 17.5, height = 12.5, dpi = 600, bg = "white")   # 7:5, i.e. 7 x 5 in when placed
  }
}


############################################################
# Baseline peak RER (effort criterion)
############################################################
# Peak respiratory exchange ratio (cpet_rer) from the baseline PFT/CPET export, for the CREST
# patients with a Baseline VO2peak (the 270-patient cohort). record_id_num in the export is the
# PTID; the export has one row per patient (baseline or repeat-baseline test), and its
# cpet_vo2_adjusted matches cpet_vo2_adjusted_num for every cohort patient.
crest_baseline_df <- vo2_visits_long %>%
  filter(visit == "Baseline", !is.na(VO2peak_actual)) %>%
  dplyr::select(PTID, Sex, TRANSPLANT_TYPE, VO2peak_actual)
if (anyDuplicated(baseline_cpet_df$record_id_num)) stop(baseline_cpet_filename, " has more than one row per PTID")
rer_df <- crest_baseline_df %>%
  left_join(baseline_cpet_df %>%
              dplyr::select(PTID = record_id_num, redcap_event_name, cpet_vo2_adjusted, Peak_RER = cpet_rer) %>%
              mutate(cpet_vo2_adjusted = suppressWarnings(as.numeric(cpet_vo2_adjusted))),
            by = "PTID") %>%
  mutate(RER_above_cutoff = Peak_RER > rer_cutoff)

n_not_in_export <- sum(!crest_baseline_df$PTID %in% baseline_cpet_df$record_id_num)
if (n_not_in_export > 0) warning(n_not_in_export, " CREST baseline PTIDs are not in ", baseline_cpet_filename)
n_vo2_mismatch <- sum(abs(rer_df$cpet_vo2_adjusted - rer_df$VO2peak_actual) >= 0.05, na.rm = TRUE)
if (n_vo2_mismatch > 0) warning(n_vo2_mismatch, " PTIDs have a different baseline VO2peak in ", baseline_cpet_filename)
rer_obs <- rer_df %>% filter(!is.na(Peak_RER))
print(paste0("Baseline peak RER: ", nrow(rer_obs), " of ", nrow(crest_baseline_df),
             " CREST baseline PTIDs have a value; ", sum(rer_obs$RER_above_cutoff), " have RER > ", rer_cutoff_label))

# Summary statistics, all patients and by HCT type
summarise_rer <- function(d, group) {
  r <- d$Peak_RER
  n_above <- sum(r > rer_cutoff)
  n_at_least_1 <- sum(r >= 1.00)
  bt <- binom.test(n_above, length(r))
  data.frame(Group = group, n = length(r),
             mean = mean(r), sd = sd(r), median = median(r),
             Q1 = unname(quantile(r, 0.25)), Q3 = unname(quantile(r, 0.75)), min = min(r), max = max(r),
             n_RER_above_1.10 = n_above, pct_RER_above_1.10 = 100 * n_above / length(r),
             pct_RER_above_1.10_CI.L = 100 * bt$conf.int[1], pct_RER_above_1.10_CI.R = 100 * bt$conf.int[2],
             n_RER_equal_1.10 = sum(r == rer_cutoff),
             n_RER_at_least_1.00 = n_at_least_1, pct_RER_at_least_1.00 = 100 * n_at_least_1 / length(r))
}
rer_stats <- bind_rows(summarise_rer(rer_obs, "All Patients"),
                       lapply(sort(unique(rer_obs$TRANSPLANT_TYPE)),
                              function(h) summarise_rer(rer_obs %>% filter(TRANSPLANT_TYPE == h), h)))
# AUTO vs ALLO: two-sided Wilcoxon rank-sum on RER, Fisher's exact test on the proportion > 1.10
rer_stats$HCT_type_wilcoxon_p <- c(wilcox.test(Peak_RER ~ TRANSPLANT_TYPE, data = rer_obs, exact = FALSE)$p.value,
                                   rep(NA_real_, nrow(rer_stats) - 1))
rer_stats$HCT_type_fisher_p_above_1.10 <- c(fisher.test(table(rer_obs$TRANSPLANT_TYPE, rer_obs$RER_above_cutoff))$p.value,
                                            rep(NA_real_, nrow(rer_stats) - 1))

rer_notes <- data.frame(Note = c(
  paste0("Peak_RER = cpet_rer from ", baseline_cpet_filename, " (record_id_num = PTID); one test per patient, ",
         "either the baseline or the repeat-baseline event (redcap_event_name)."),
  paste0("Cohort: the ", nrow(crest_baseline_df), " CREST PTIDs with a Baseline VO2peak in ", vo2_data_filename,
         "; cpet_vo2_adjusted in the export matches it for ", nrow(rer_df) - n_vo2_mismatch, " of ", nrow(rer_df), "."),
  paste0("RER_above_cutoff = Peak_RER > ", rer_cutoff, " (strictly greater; n_RER_equal_1.10 counts tests at exactly ",
         rer_cutoff, "). pct_RER_above_1.10 has an exact binomial 95% CI."),
  "HCT_type_wilcoxon_p: two-sided Wilcoxon rank-sum test of Peak_RER, AUTO vs ALLO; HCT_type_fisher_p_above_1.10: Fisher's exact test of the proportion > 1.10, AUTO vs ALLO."))
wb_rer <- openxlsx::createWorkbook()
for (sh in list(list("Peak_RER_stats", rer_stats), list("Peak_RER_by_PTID", rer_df), list("Notes", rer_notes))) {
  openxlsx::addWorksheet(wb_rer, sh[[1]])
  openxlsx::writeData(wb_rer, sh[[1]], sh[[2]], headerStyle = openxlsx::createStyle(textDecoration = "bold"))
  openxlsx::freezePane(wb_rer, sh[[1]], firstRow = TRUE)
}
openxlsx::saveWorkbook(wb_rer, file.path(output_folder, output_script_folder, "Baseline_peak_RER.xlsx"), overwrite = TRUE)

# Figure: distribution of baseline peak RER. Bins end on the cutoff, so each bar is wholly at or
# below it or wholly above it (bins are closed on the right: 1.10 falls at or below the cutoff).
rer_all <- rer_stats[rer_stats$Group == "All Patients", ]
rer_fill <- setNames(c("#BDBDBD", "#2E7D32"),   # grey and green as in the PTID presence (sample coverage) heatmaps
                      c(paste0("\u2264 ", rer_cutoff_label), paste0("> ", rer_cutoff_label)))
rer_plot_df <- rer_obs %>%
  mutate(RER_group = factor(ifelse(RER_above_cutoff, names(rer_fill)[2], names(rer_fill)[1]), levels = names(rer_fill)))
p_rer <- ggplot(rer_plot_df, aes(x = Peak_RER, fill = RER_group)) +
  geom_histogram(binwidth = 0.025, boundary = rer_cutoff, closed = "right", colour = "grey30", linewidth = 0.3) +
  geom_vline(xintercept = rer_cutoff, linetype = "dashed", colour = "red", linewidth = 0.6) +
  scale_fill_manual(values = rer_fill, name = "Peak RER") +
  scale_y_continuous(expand = expansion(mult = c(0, 0.05))) +
  labs(title = "Baseline peak RER",
       subtitle = paste0("n = ", rer_all$n, "; RER > ", rer_cutoff_label, ": ", rer_all$n_RER_above_1.10, "/", rer_all$n,
                         " (", sprintf("%.1f", rer_all$pct_RER_above_1.10), "%)"),
       x = expression("Peak RER (" * VCO[2] * "/" * VO[2] * ")"), y = "Number of Patients") +
  theme_house(plot_font_size()) +
  theme(plot.title = element_text(hjust = 0.5),
        plot.subtitle = element_text(hjust = 0.5),
        legend.position = "top")
ggsave(file.path(output_folder, output_script_folder, "Baseline_peak_RER_distribution.png"), p_rer,
       width = 9, height = 7, dpi = 600, bg = "white")