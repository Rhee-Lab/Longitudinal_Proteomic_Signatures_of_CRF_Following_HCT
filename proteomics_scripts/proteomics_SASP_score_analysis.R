###
# proteomics_SASP_score_analysis.R
#
# - Run after the proteomics GEE longitudinal models (per-visit and within/between)
# - SASP = senescence-associated secretory phenotype
# - Compute per-sample Plasma SASP-related Proteomic Score
# - Cite: Mistry, J. J. et al. Stromal cell senescence augments
# haematopoietic cell fitness in clonal haematopoiesis. Nat Cell Biol. (2026)
# https://doi.org/10.1038/s41556-026-02025-4
#   - Used supplementary table 2 for secretory human SASP genes list
# - Scores ("PC-based" sub-folder): PC1 and PC2 of the SASP proteins. In CREST, PC1 tracks the
#   platelet-release axis (EGF, PDGFA/B, CCL5); PC2 is the inflammatory/aging SASP axis
#   (TNFRSF1A/B, GDF15, IL6).
# - Each score is related to VO2peak with the two proteomics GEE models, the score taking the
#   place of a protein's NPX (same terms, covariates, working correlation and robust SEs):
#   1. Primary per-visit GEE (proteomics_longitudinal_model.R):
#        VO2peak ~ score + visit + score:visit + covars [+ TRANSPLANT_TYPE + TRANSPLANT_TYPE:visit]
#      Cross-sectional contrasts: the score slope at Baseline, 6m and 12m.
#   2. Within/between decomposition GEE (proteomics_longitudinal_wb_model.R):
#        VO2peak ~ score_between + score_within + visit [+ TRANSPLANT_TYPE + TRANSPLANT_TYPE:visit] + covars
#      Contrasts: within-patient, between-patient, and within minus between.
#   Each model is fitted pooled (ALL, primary; with TRANSPLANT_TYPE x visit),
#   stratified by HCT type (sensitivity), and with a score x HCT type interaction.
# - Also collects the per-protein GEE results of the SASP proteins themselves.
###

library(openxlsx)
library(glmtoolbox)
source(here::here("common_functions.R")) # also loads dplyr, tidyr, ggplot2, patchwork, config.R


###
# Functions
###
hct_prefix_suffix <- function(hct_type) {
    # Folder prefix and filename suffix used by the proteomics pipeline for each HCT subset
    if (hct_type == "ALL") {
        list(prefix = "", suffix = "")
    } else {
        list(prefix = paste0(hct_type, "_"), suffix = paste0("_", hct_type))
    }
}

score_label_from_col <- function(score_col) {
    # "SASP_PC1_score" -> "PC1"
    sub("^SASP_(.+)_score$", "\\1", score_col)
}

init_report <- function(report_file, title) {
    if (file.exists(report_file)) file.remove(report_file)
    append_report_line(report_file, paste0(title, " — ", format(Sys.time(), "%Y-%m-%d %H:%M")))
    append_report_line(report_file, "")
}

gee_adjusts_hct_by_visit <- function(hct_type, model) {
    # Mirrors run_all.R: both GEE models (per-visit and within/between) adjust for
    # TRANSPLANT_TYPE x visit in the ALL arm only.
    hct_type == "ALL"
}

gee_results_paths <- function(output_folder, hct_types) {
    # Per-protein results written by proteomics_longitudinal_model.R and
    # proteomics_longitudinal_wb_model.R, one row per (HCT subset, model)
    do.call(rbind, lapply(hct_types, function(hct) {
        ps <- hct_prefix_suffix(hct)
        adj_pv <- gee_adjusts_hct_by_visit(hct, "per_visit")
        adj_wb <- gee_adjusts_hct_by_visit(hct, "within_between")
        data.frame(
            hct_type = hct,
            model = c("per_visit", "within_between"),
            adjusted_HCT_type_by_visit = c(adj_pv, adj_wb),
            file = c(
                file.path(output_folder,
                          paste0(ps$prefix, folder_prot_gee_results,
                                 if (adj_pv) "_adj_HCTtype_x_visit" else ""),
                          paste0("Proteomics_GEE_results", ps$suffix, ".xlsx")),
                file.path(output_folder,
                          paste0(ps$prefix, folder_prot_wb_results,
                                 if (adj_wb) "_adj_HCTtype_x_visit" else ""),
                          paste0("Proteomics_GEE_WB_results", ps$suffix, ".xlsx"))),
            stringsAsFactors = FALSE)
    }))
}

check_gee_results_exist <- function(gee_paths, other_required_files, report_file) {
    all_files <- c(gee_paths$file, other_required_files)
    missing <- all_files[!file.exists(all_files)]
    if (length(missing) > 0) {
        stop("Required input(s) missing. Run the proteomics pipeline ",
             "(run_all.R) with the per-visit and within/between GEE models first:\n  ",
             paste(missing, collapse = "\n  "))
    }
    append_report_line(report_file, paste0(
        "GEE results found: ", nrow(gee_paths), "/", nrow(gee_paths), " (",
        paste(unique(gee_paths$hct_type), collapse = ", "), " x per-visit, within/between)."))
    for (i in seq_len(nrow(gee_paths))) {
        append_report_line(report_file, paste0("  ", gee_paths$hct_type[i], " ", gee_paths$model[i], ": ",
                                               basename(dirname(gee_paths$file[i])), "/",
                                               basename(gee_paths$file[i])))
    }
    append_report_line(report_file, paste0(
        "Other required inputs found: ", length(other_required_files), "/",
        length(other_required_files), "."))
}

load_sasp_genes <- function(sasp_filepath, aliases, report_file) {
    # Import SASP gene info
    raw <- read.xlsx(sasp_filepath, sheet = "SASP", colNames = FALSE)[[1]]
    raw <- trimws(as.character(raw))
    raw <- raw[!is.na(raw) & raw != ""]

    upper <- toupper(raw)
    resolved <- ifelse(upper %in% names(aliases), unname(aliases[upper]), upper)
    genes <- unique(resolved)

    append_report_line(report_file, paste0("SASP genes in ", basename(sasp_filepath), ": ",
                                           length(raw), " entries."))
    alias_used <- unique(upper[upper %in% names(aliases)])
    if (length(alias_used) > 0) {
        append_report_line(report_file, paste0(
            "  Alias substitutions: ",
            paste0(alias_used, " -> ", aliases[alias_used], collapse = ", "), "."))
    }
    append_report_line(report_file, paste0("  Unique human gene symbols after aliasing: ",
                                           length(genes), "."))
    genes
}

match_sasp_to_olink <- function(sasp_genes, olink_map, prot_wide, report_file) {
    # Returns list(mat = genes x samples matrix collapsed to one row per gene,
    #              matching = per-gene matching table)
    matching <- do.call(rbind, lapply(sasp_genes, function(g) {
        ids_panel <- rownames(olink_map)[olink_map$SYMBOL == g]
        ids_data  <- intersect(ids_panel, rownames(prot_wide))
        data.frame(
            gene                 = g,
            on_olink_panel       = length(ids_panel) > 0,
            in_processed_data    = length(ids_data) > 0,
            olink_ids_panel      = paste(ids_panel, collapse = ";"),
            olink_ids_in_data    = paste(ids_data, collapse = ";"),
            n_assays_in_data     = length(ids_data),
            stringsAsFactors     = FALSE
        )
    }))

    not_on_panel <- matching$gene[!matching$on_olink_panel]
    filtered_out <- matching$gene[matching$on_olink_panel & !matching$in_processed_data]
    used         <- matching$gene[matching$in_processed_data]

    append_report_line(report_file, "")
    append_report_line(report_file, "Matching SASP genes to CREST Olink data:")
    append_report_line(report_file, paste0("  On the Olink Explore panel: ",
                                           sum(matching$on_olink_panel), " of ",
                                           nrow(matching), " genes."))
    append_report_line(report_file, paste0("  Not on the panel (", length(not_on_panel), "): ",
                                           paste(not_on_panel, collapse = ", ")))
    append_report_line(report_file, paste0(
        "  On the panel but removed by upstream QC/LOD/low-variance filtering (",
        length(filtered_out), "): ", paste(filtered_out, collapse = ", ")))
    append_report_line(report_file, paste0("  In the processed data and used for the score: ",
                                           length(used), " genes."))

    sasp_ids <- unlist(strsplit(matching$olink_ids_in_data[matching$in_processed_data], ";"))
    sub_df <- prot_wide[sasp_ids, , drop = FALSE]
    append_report_line(report_file, paste0("  Olink assays for those genes: ", length(sasp_ids), "."))

    # Average assays measuring the same gene across Olink panels
    mat <- collapse_to_feature_id(sub_df, olink_map, "SYMBOL", "SASP proteins", report_file,
                                  "olink_mapped.csv")
    multi <- matching$gene[matching$n_assays_in_data > 1]
    if (length(multi) > 0) {
        append_report_line(report_file, paste0(
            "  Genes averaged across multiple assays: ",
            paste0(multi, " (", matching$n_assays_in_data[matching$n_assays_in_data > 1], ")",
                   collapse = ", "), "."))
    }

    list(mat = as.matrix(mat), matching = matching, olink_ids = sasp_ids)
}

compute_sasp_pc_scores <- function(sasp_mat, report_file, n_pcs_report = 5) {
    # sasp_mat: genes x samples. PCA on samples x genes, each protein standardised so
    # high-variance proteins do not dominate PC1.
    if (anyNA(sasp_mat)) {
        stop("SASP matrix has missing values; prcomp() needs a complete matrix.")
    }
    X <- t(sasp_mat)
    pca <- prcomp(X, center = TRUE, scale. = TRUE)

    # PC signs are arbitrary.
    # PC1: orient so a higher score means higher overall SASP abundance (positive
    #      correlation with the per-sample mean z-score).
    # PC2: roughly orthogonal to the mean z-score, so that rule is unstable; instead orient
    #      so its largest-loading protein loads positively.
    mean_z <- rowMeans(scale(X))
    pc1 <- pca$x[, 1]
    loadings <- pca$rotation[, 1]
    if (cor(pc1, mean_z) < 0) {
        pc1 <- -pc1
        loadings <- -loadings
    }
    pc2 <- pca$x[, 2]
    loadings2 <- pca$rotation[, 2]
    if (loadings2[which.max(abs(loadings2))] < 0) {
        pc2 <- -pc2
        loadings2 <- -loadings2
    }

    var_pct <- 100 * pca$sdev^2 / sum(pca$sdev^2)
    var_df <- data.frame(PC = paste0("PC", seq_along(var_pct)),
                         pct_variance = var_pct,
                         cumulative_pct_variance = cumsum(var_pct))
    loadings_df <- data.frame(gene = names(loadings), PC1_loading = unname(loadings),
                              PC2_loading = unname(loadings2[names(loadings)])) %>%
        arrange(desc(PC1_loading))

    append_report_line(report_file, paste0(
        "PCA on ", ncol(X), " SASP proteins x ", nrow(X),
        " samples (pooled across timepoints and HCT types; centred and scaled)."))
    k <- min(n_pcs_report, length(var_pct))
    append_report_line(report_file, paste0(
        "  % variance PC1-PC", k, ": ",
        paste(sprintf("%.1f", var_pct[seq_len(k)]), collapse = ", ")))
    append_report_line(report_file, paste0(
        "  PC1 loadings positive after orientation: ", sum(loadings > 0), " of ",
        length(loadings), "."))
    append_report_line(report_file, sprintf(
        "  Correlation of SASP PC1 score with per-sample mean z-score of SASP proteins: r = %.3f",
        cor(pc1, mean_z)))
    top_n <- min(10, nrow(loadings_df))
    append_report_line(report_file, paste0(
        "  Top ", top_n, " PC1 loadings: ",
        paste0(loadings_df$gene[1:top_n], " (", sprintf("%.3f", loadings_df$PC1_loading[1:top_n]),
               ")", collapse = ", ")))
    pc2_sorted <- sort(loadings2, decreasing = TRUE)
    append_report_line(report_file, paste0(
        "  PC2 orientation: largest-|loading| protein (", names(pc2_sorted)[1],
        ") set positive. PC2 loadings positive: ", sum(loadings2 > 0), " of ",
        length(loadings2), "."))
    append_report_line(report_file, paste0(
        "  Top ", top_n, " positive PC2 loadings: ",
        paste0(names(pc2_sorted)[1:top_n], " (", sprintf("%.3f", pc2_sorted[1:top_n]), ")",
               collapse = ", ")))
    pc2_neg <- rev(pc2_sorted)
    append_report_line(report_file, paste0(
        "  Top ", top_n, " negative PC2 loadings: ",
        paste0(names(pc2_neg)[1:top_n], " (", sprintf("%.3f", pc2_neg[1:top_n]), ")",
               collapse = ", ")))

    list(scores = list(PC1 = pc1, PC2 = pc2), loadings = loadings_df, var_df = var_df,
         var_pct = var_pct)
}

###
# GEE models with a SASP score as the predictor
###
# Each function below is the per-protein model of the GEE scripts with the protein's NPX
# replaced by score_z (the score divided by its SD over all samples)
gee_wb_term_labels <- c(score_within               = "Within-patient",
                        score_between              = "Between-patient",
                        score_within_minus_between = "Within - between")

prepare_gee_data <- function(score_df, stratum, gee_covars) {
    # Prepare data, impute missing values
    d <- if (stratum == "ALL") score_df else score_df[score_df$TRANSPLANT_TYPE == stratum, , drop = FALSE]
    d$visit <- factor(as.character(d$Timepoint), levels = timepoint_order)
    d$VO2peak_at_tp <- d$VO2peak
    d$wave <- match(as.character(d$visit), timepoint_order)
    d$TRANSPLANT_TYPE <- factor(d$TRANSPLANT_TYPE)
    d <- d[order(d$PTID, d$visit), , drop = FALSE]

    for (cv in gee_covars) if (is.character(d[[cv]])) d[[cv]] <- factor(d[[cv]])
    valid <- gee_covars[sapply(d[gee_covars], function(x) mean(is.na(x)) <= 0.5)]
    for (cv in valid) {
        d[[cv]] <- if (is.factor(d[[cv]])) impute_factor_mode(d[[cv]]) else impute_numeric_mean(d[[cv]])
    }
    list(data = d, covars = valid)
}

keep_varying_covars <- function(d, covars) {
    # Drop covariates constant in the rows being fitted (same rule as the GEE scripts)
    if (length(covars) == 0) return(character(0))
    covars[vapply(d[covars], function(x) {
        if (is.factor(x) || is.character(x)) return(length(unique(na.omit(x))) > 1)
        isTRUE(stats::sd(x, na.rm = TRUE) > 0)
    }, logical(1))]
}

gee_coef_name <- function(coef_names, parts) {
    # The coefficient whose ":"-separated parts are exactly `parts`, in any order
    # (R orders interaction parts by formula term order).
    hit <- coef_names[vapply(strsplit(coef_names, ":", fixed = TRUE),
                             function(p) setequal(p, parts), logical(1))]
    if (length(hit) != 1) {
        stop("Expected one coefficient made of {", paste(parts, collapse = ", "), "}; found ",
             length(hit), ".")
    }
    hit
}

fit_score_gee <- function(rhs, d) {
    fit_gee_safely(stats::reformulate(rhs, response = "VO2peak_at_tp"), d,
                   id_col = "PTID", wave_col = "wave", corstr = gee_corstr)
}

fit_sasp_gee_per_visit <- function(d, covars, adjust_hct) {
    # Primary per-visit GEE, as proteomics_longitudinal_model.R:
    #   VO2peak ~ score_z + visit + score_z:visit + covars [+ TRANSPLANT_TYPE + TRANSPLANT_TYPE:visit]
    # Cross-sectional contrasts: Baseline = score_z; 6m and 12m = score_z + score_z:visit<tp>.
    # Slope changes vs Baseline (score_z:visit<tp>) are kept as well.
    d <- d[!is.na(d$VO2peak_at_tp) & !is.na(d$score_z), , drop = FALSE]
    keep <- keep_varying_covars(d, covars)
    rhs <- c("score_z", "visit", "score_z:visit", keep,
             if (adjust_hct) c("TRANSPLANT_TYPE", "TRANSPLANT_TYPE:visit"))
    fit <- fit_score_gee(rhs, d)

    slopes <- setNames(paste0("score_z:visit", timepoint_order[-1]),
                       paste0("abs_slope_", timepoint_order[-1]))
    est <- gee_term_estimates(fit, "score_z", slopes)

    contrast_map <- c(setNames(timepoint_order, c("score_z", names(slopes))),
                      setNames(paste0(timepoint_order[-1], " - ", timepoint_order[1]), unname(slopes)))
    est$contrast <- unname(contrast_map[est$term])
    est$family <- ifelse(est$term %in% c("score_z", names(slopes)), "cross_sectional", "slope_change")
    visit_n <- table(factor(d$visit, levels = timepoint_order))
    est$n_visit <- ifelse(est$family == "cross_sectional", as.integer(visit_n[est$contrast]), NA_integer_)
    est$n_obs <- nrow(d)
    est$n_patients <- length(unique(d$PTID))
    est$model_terms <- paste(rhs, collapse = " + ")
    est
}

fit_sasp_gee_per_visit_interaction <- function(d, covars, ref_level = "ALLO", other_level = "AUTO") {
    # Asks "Do the per-visit score slopes differ between HCT types?" One pooled model:
    #   VO2peak ~ score_z * visit * TRANSPLANT_TYPE + covars
    # It is the adjusted primary ALL model plus score_z:TRANSPLANT_TYPE and
    # score_z:visit:TRANSPLANT_TYPE. Covariate effects are shared across arms, unlike the
    # stratified fits, so per-arm slopes can differ slightly from the stratified ones.
    d <- d[!is.na(d$VO2peak_at_tp) & !is.na(d$score_z), , drop = FALSE]
    d$TRANSPLANT_TYPE <- factor(as.character(d$TRANSPLANT_TYPE), levels = c(ref_level, other_level))
    keep <- keep_varying_covars(d, covars)
    rhs <- c("score_z * visit * TRANSPLANT_TYPE", keep)
    fit <- fit_score_gee(rhs, d)

    cn <- rownames(vcov(fit))
    tt <- paste0("TRANSPLANT_TYPE", other_level)
    out <- lapply(timepoint_order, function(tp) {
        vis <- if (tp == timepoint_order[1]) character(0) else paste0("visit", tp)
        ref_terms <- c("score_z", if (length(vis)) gee_coef_name(cn, c("score_z", vis)))
        diff_terms <- c(gee_coef_name(cn, c("score_z", tt)),
                        if (length(vis)) gee_coef_name(cn, c("score_z", vis, tt)))
        ones <- function(x) setNames(rep(1, length(x)), x)
        est <- gee_term_estimates(fit, terms = character(0), contrasts = list(
            ref = ones(ref_terms), other = ones(c(ref_terms, diff_terms)), diff = ones(diff_terms)))
        est <- split(est, est$term)
        data.frame(Timepoint = tp, n = nrow(d),
                   n_ref = sum(d$TRANSPLANT_TYPE == ref_level),
                   n_other = sum(d$TRANSPLANT_TYPE == other_level),
                   slope_ref_per_SD = est$ref$beta, slope_other_per_SD = est$other$beta,
                   interaction_beta = est$diff$beta, interaction_se = est$diff$se,
                   interaction_CI95_lower = est$diff$CI95_lower,
                   interaction_CI95_upper = est$diff$CI95_upper,
                   interaction_p = est$diff$p,
                   contrast = paste0(other_level, " slope - ", ref_level, " slope"),
                   model_terms = paste(rhs, collapse = " + "),
                   stringsAsFactors = FALSE)
    })
    do.call(rbind, out)
}

decompose_score <- function(d, time_terms) {
    # Within/between split of score_z, as proteomics_longitudinal_wb_model.R's prep()
    decompose_within_between(d, "score_z", "PTID", "visit", "VO2peak_at_tp",
                             "score_within", "score_between",
                             time_design = stats::reformulate(time_terms),
                             method = gee_wb_within_method)
}

fit_sasp_gee_wb <- function(d, covars, adjust_hct) {
    # Within/between GEE, as proteomics_longitudinal_wb_model.R:
    #   VO2peak ~ score_between + score_within + visit [+ TRANSPLANT_TYPE + TRANSPLANT_TYPE:visit] + covars
    time_terms <- c("visit", if (adjust_hct) c("TRANSPLANT_TYPE", "TRANSPLANT_TYPE:visit"))
    sub <- decompose_score(d, time_terms)
    keep <- keep_varying_covars(sub, covars)
    rhs <- c("score_between", "score_within", time_terms, keep)
    fit <- fit_score_gee(rhs, sub)

    est <- gee_term_estimates(fit, terms = c("score_within", "score_between"),
                              contrasts = list(score_within_minus_between =
                                                   c(score_within = 1, score_between = -1)))
    visits <- table(sub$PTID)
    est$n_obs <- nrow(sub)
    est$n_patients <- length(visits)
    est$n_patients_single_visit <- sum(visits == 1)
    est$within_share_of_score_variance <- stats::var(sub$score_within) /
        (stats::var(sub$score_within) + stats::var(sub$score_between))
    est$model_terms <- paste(rhs, collapse = " + ")
    list(est = est, data = sub)
}

fit_sasp_gee_wb_interaction <- function(d, covars, ref_level = "ALLO", other_level = "AUTO") {
    # Asks "Do the within and between slopes differ between HCT types?" One pooled model:
    #   VO2peak ~ (score_between + score_within) * TRANSPLANT_TYPE + visit + TRANSPLANT_TYPE:visit + covars
    # The within component is built on the TRANSPLANT_TYPE x visit time design, which equals
    # per-arm visit residualisation, so each arm's within slope matches its own stratified fit
    # apart from the shared covariate effects.
    d$TRANSPLANT_TYPE <- factor(as.character(d$TRANSPLANT_TYPE), levels = c(ref_level, other_level))
    time_terms <- c("visit", "TRANSPLANT_TYPE", "TRANSPLANT_TYPE:visit")
    sub <- decompose_score(d, time_terms)
    keep <- keep_varying_covars(sub, covars)
    rhs <- c("score_between", "score_within",
             "score_between:TRANSPLANT_TYPE", "score_within:TRANSPLANT_TYPE", time_terms, keep)
    fit <- fit_score_gee(rhs, sub)

    cn <- rownames(vcov(fit))
    tt <- paste0("TRANSPLANT_TYPE", other_level)
    out <- lapply(c("score_within", "score_between"), function(term) {
        int <- gee_coef_name(cn, c(term, tt))
        est <- gee_term_estimates(fit, terms = c(term, int),
                                  contrasts = list(other = setNames(c(1, 1), c(term, int))))
        est <- split(est, est$term)
        data.frame(term = term, n = nrow(sub),
                   n_ref = length(unique(sub$PTID[sub$TRANSPLANT_TYPE == ref_level])),
                   n_other = length(unique(sub$PTID[sub$TRANSPLANT_TYPE == other_level])),
                   slope_ref_per_SD = est[[term]]$beta, slope_other_per_SD = est$other$beta,
                   interaction_beta = est[[int]]$beta, interaction_se = est[[int]]$se,
                   interaction_CI95_lower = est[[int]]$CI95_lower,
                   interaction_CI95_upper = est[[int]]$CI95_upper,
                   interaction_p = est[[int]]$p,
                   contrast = paste0(other_level, " slope - ", ref_level, " slope (patients)"),
                   model_terms = paste(rhs, collapse = " + "),
                   stringsAsFactors = FALSE)
    })
    do.call(rbind, out)
}

run_sasp_gee_models <- function(score_df, score_cols, strata, gee_covars) {
    # Every score x stratum through both GEE models, plus the pooled interaction models.
    # Scores are divided by their SD over ALL samples, so betas are comparable between scores,
    # strata and models: VO2peak (mL/kg/min) per SD of the score.
    pv <- list(); pv_int <- list(); wb <- list(); wb_int <- list(); wb_data <- list()
    for (sc in score_cols) {
        lab <- score_label_from_col(sc)
        score_sd <- sd(score_df[[sc]])
        wb_data[[lab]] <- list()
        for (st in strata) {
            prep <- prepare_gee_data(score_df, st, gee_covars)
            d <- prep$data
            d$score_z <- d[[sc]] / score_sd

            pv[[length(pv) + 1]] <- data.frame(
                score = lab, stratum = st,
                adjusted_HCT_type_by_visit = gee_adjusts_hct_by_visit(st, "per_visit"),
                fit_sasp_gee_per_visit(d, prep$covars, gee_adjusts_hct_by_visit(st, "per_visit")),
                stringsAsFactors = FALSE)

            wb_fit <- fit_sasp_gee_wb(d, prep$covars, gee_adjusts_hct_by_visit(st, "within_between"))
            wb[[length(wb) + 1]] <- data.frame(
                score = lab, stratum = st,
                adjusted_HCT_type_by_visit = gee_adjusts_hct_by_visit(st, "within_between"),
                wb_fit$est, stringsAsFactors = FALSE)
            wb_data[[lab]][[st]] <- wb_fit$data

            if (st == "ALL") {
                pv_int[[length(pv_int) + 1]] <- data.frame(
                    score = lab, fit_sasp_gee_per_visit_interaction(d, prep$covars),
                    stringsAsFactors = FALSE)
                wb_int[[length(wb_int) + 1]] <- data.frame(
                    score = lab, fit_sasp_gee_wb_interaction(d, prep$covars),
                    stringsAsFactors = FALSE)
            }
        }
    }

    # BH within stratum: across scores x the three cross-sectional contrasts (per-visit; slope
    # changes are a separate family) and across scores x the three within/between terms.
    pv <- do.call(rbind, pv) %>%
        group_by(stratum, family) %>% mutate(FDR = p.adjust(p, method = "BH")) %>% ungroup() %>%
        dplyr::rename(beta_per_SD = beta) %>% as.data.frame()
    pv$stratum <- factor(pv$stratum, levels = strata)
    pv$Timepoint <- factor(ifelse(pv$family == "cross_sectional", pv$contrast, NA), levels = timepoint_order)
    pv <- pv[order(pv$score, pv$family, pv$stratum, pv$Timepoint), ]

    wb <- do.call(rbind, wb) %>%
        group_by(stratum) %>% mutate(FDR = p.adjust(p, method = "BH")) %>% ungroup() %>%
        dplyr::rename(beta_per_SD = beta) %>% as.data.frame()
    wb$stratum <- factor(wb$stratum, levels = strata)
    wb$term_label <- factor(gee_wb_term_labels[wb$term], levels = gee_wb_term_labels)
    wb <- wb[order(wb$score, wb$stratum, wb$term_label), ]

    pv_int <- do.call(rbind, pv_int)
    pv_int$interaction_FDR <- p.adjust(pv_int$interaction_p, method = "BH")
    pv_int$Timepoint <- factor(pv_int$Timepoint, levels = timepoint_order)
    pv_int <- pv_int[order(pv_int$score, pv_int$Timepoint), ]

    wb_int <- do.call(rbind, wb_int)
    wb_int$interaction_FDR <- p.adjust(wb_int$interaction_p, method = "BH")
    wb_int$term_label <- factor(gee_wb_term_labels[wb_int$term], levels = gee_wb_term_labels)

    list(per_visit = pv, per_visit_interaction = pv_int,
         wb = wb, wb_interaction = wb_int, wb_data = wb_data)
}

check_score_gee_reproduces_pipeline <- function(prot_wide, base_df, olink_ids, gee_paths,
                                                gee_covars, report_file, tol = 1e-6) {
    # Refit SASP proteins through the score functions above (NPX unscaled in place of score_z)
    # and compare with the pipeline's per-protein workbooks.
    append_report_line(report_file, "")
    append_report_line(report_file, paste0(
        "Check: score GEE functions reproduce the pipeline's per-protein GEE fits (",
        paste(olink_ids, collapse = ", "), "; tolerance ", tol, " on beta and SE):"))
    for (i in seq_len(nrow(gee_paths))) {
        hct <- gee_paths$hct_type[i]; model <- gee_paths$model[i]
        ref <- read.xlsx(gee_paths$file[i])
        d_all <- base_df
        max_diff <- 0
        for (oid in olink_ids) {
            d_all$npx <- as.numeric(unlist(prot_wide[oid, d_all$sample_id]))
            prep <- prepare_gee_data(d_all, hct, gee_covars)
            d <- prep$data
            d$score_z <- d$npx
            est <- if (model == "per_visit") {
                fit_sasp_gee_per_visit(d, prep$covars, gee_adjusts_hct_by_visit(hct, model))
            } else {
                fit_sasp_gee_wb(d, prep$covars, gee_adjusts_hct_by_visit(hct, model))$est
            }
            # score_z -> NPX_mean (per-visit), score_within -> NPX_within (within/between)
            pipeline_term <- sub("^score_", "NPX_", sub("^score_z", "NPX_mean", est$term))
            r <- ref[ref$OlinkID == oid, ]
            r <- r[match(pipeline_term, r$term), ]
            if (anyNA(r$beta)) stop("Pipeline result for ", oid, " (", hct, " ", model, ") is missing or NA.")
            max_diff <- max(max_diff, abs(est$beta - r$beta), abs(est$se - r$se))
        }
        append_report_line(report_file, sprintf("  %-4s %-14s max |difference| = %.2g", hct, model, max_diff))
        if (max_diff > tol) {
            stop("Score GEE for ", hct, " ", model, " does not reproduce the pipeline's per-protein fit ",
                 "(max |difference| ", signif(max_diff, 3), "). The model specification here has ",
                 "drifted from the GEE script, or the GEE results are out of date: rerun the GEE first.")
        }
    }
}


###
# Per-protein GEE results for the SASP proteins
###
collect_sasp_protein_gee_results <- function(gee_paths, sasp_olink_ids, olink_map) {
    # Rows of the pipeline's per-protein GEE workbooks for the SASP assays. FDR is the
    # pipeline's proteome-wide BH.
    contrast_map <- c(NPX_mean = "Baseline", abs_slope_6m = "6m", abs_slope_12m = "12m",
                      `NPX_mean:visit6m` = "6m - Baseline", `NPX_mean:visit12m` = "12m - Baseline",
                      NPX_within = "Within-patient", NPX_between = "Between-patient",
                      NPX_within_minus_between = "Within - between")
    res <- do.call(rbind, lapply(seq_len(nrow(gee_paths)), function(i) {
        r <- read.xlsx(gee_paths$file[i])
        r <- r[r$OlinkID %in% sasp_olink_ids, ]
        data.frame(hct_type = gee_paths$hct_type[i], model = gee_paths$model[i],
                   adjusted_HCT_type_by_visit = gee_paths$adjusted_HCT_type_by_visit[i],
                   SYMBOL = olink_map[r$OlinkID, "SYMBOL"], r,
                   contrast = unname(contrast_map[r$term]), stringsAsFactors = FALSE)
    }))
    res$hct_type <- factor(res$hct_type, levels = unique(gee_paths$hct_type))
    res[order(res$model, res$hct_type, match(res$term, names(contrast_map)), res$p), ]
}

report_sasp_protein_gee_hits <- function(sasp_prot_gee, n_genes, report_file, fdr_cutoff = 0.05) {
    # Proteins counted as unique gene symbols, Olink assays in brackets
    key_contrasts <- c("Baseline", "6m", "12m", "Within-patient", "Between-patient", "Within - between")
    append_report_line(report_file, "")
    append_report_line(report_file, paste0(
        "Per-protein GEE results of the SASP proteins (", n_genes, " proteins): FDR < ", fdr_cutoff,
        " by the pipeline's proteome-wide BH; proteins (assays), split by beta direction."))
    for (model in unique(sasp_prot_gee$model)) {
        for (hct in levels(sasp_prot_gee$hct_type)) {
            for (ct in key_contrasts) {
                r <- sasp_prot_gee[sasp_prot_gee$model == model & sasp_prot_gee$hct_type == hct &
                                       sasp_prot_gee$contrast %in% ct, ]
                if (nrow(r) == 0) next
                sig <- r[!is.na(r$FDR) & r$FDR < fdr_cutoff, ]
                up <- sig[sig$beta > 0, ]; dn <- sig[sig$beta < 0, ]
                append_report_line(report_file, sprintf(
                    "  %-14s %-4s %-16s %2d (%2d) significant: %2d (%2d) positive, %2d (%2d) negative%s",
                    model, hct, ct, length(unique(sig$SYMBOL)), nrow(sig),
                    length(unique(up$SYMBOL)), nrow(up), length(unique(dn$SYMBOL)), nrow(dn),
                    if (nrow(sig) > 0) paste0("  [", paste(unique(sig$SYMBOL[order(sig$p)]), collapse = ", "), "]") else ""))
            }
        }
    }
}

report_weights_vs_protein_gee <- function(weights, weight_label, sasp_prot_gee, report_file,
                                          hct_type = "ALL") {
    # Asks "Does the score's protein weighting line up with the per-protein GEE associations?"
    # Pearson r across proteins between the weight (PC loading or protein-score correlation)
    # and the protein's GEE z value, averaged over its assays.
    contrasts <- c("Baseline", "6m", "12m", "Within-patient", "Between-patient")
    z <- sasp_prot_gee %>%
        dplyr::filter(hct_type == !!hct_type, contrast %in% contrasts) %>%
        group_by(contrast, SYMBOL) %>%
        summarise(z = mean(zValue, na.rm = TRUE), .groups = "drop")
    rs <- sapply(contrasts, function(ct) {
        zz <- z[z$contrast == ct, ]
        g <- intersect(names(weights), zz$SYMBOL)
        cor(weights[g], zz$z[match(g, zz$SYMBOL)], use = "complete.obs")
    })
    append_report_line(report_file, paste0(
        "  ", weight_label, " vs per-protein GEE z (", hct_type, " arm), r across proteins: ",
        paste0(contrasts, " ", sprintf("%.2f", rs), collapse = ", ")))
}


###
# Generate Plots
###
# ALLO / AUTO colours used in the other manuscript figures (assess_metadata.R)
hct_type_palette <- c(ALLO = "#5fa2b6", AUTO = "#4c488d")

# Plots label the pooled stratum "All Patients" (results tables keep "ALL")
all_patients_label <- "All Patients"
stratum_palette <- c(setNames("black", all_patients_label), hct_type_palette)
stratum_linetypes <- c(setNames("dashed", all_patients_label), ALLO = "solid", AUTO = "solid")
stratum_display <- function(x) {
    x <- as.character(x)
    factor(ifelse(x == "ALL", all_patients_label, x), levels = names(stratum_palette))
}

stat_text <- function(stratum, beta, lo, hi, p) {
    # "<stratum>: β = b [lo, hi], p = x *" for in-panel stat blocks. p < 0.001 is shown as such.
    p_txt <- ifelse(p < 0.001, "p < 0.001", paste0("p = ", formatC(p, format = "g", digits = 2)))
    star <- p_to_signif_symbol(p, ns_label = "")
    sprintf("%s: β = %.2f [%.2f, %.2f], %s%s", as.character(stratum), beta, lo, hi, p_txt,
            ifelse(star == "", "", paste0(" ", star)))
}
# Text size (mm) of the in-panel stat blocks; matches the forest plots' p_int labels
stat_text_size <- function() font_size / 3.5

plot_sasp_score_boxplots <- function(score_df, score_col, y_label, subtitle, filename) {
    score_df$score_plot <- score_df[[score_col]]
    n_df <- score_df %>%
        dplyr::count(TRANSPLANT_TYPE, Timepoint) %>%
        mutate(y = max(score_df$score_plot) + 0.08 * diff(range(score_df$score_plot)),
               label = paste0("n=", n))

    p <- ggplot(score_df, aes(x = Timepoint, y = score_plot, fill = Timepoint)) +
        geom_boxplot(outlier.shape = NA, alpha = 0.6, width = 0.6) +
        geom_jitter(aes(color = Timepoint), width = 0.15, size = 1.5, alpha = 0.6,
                    show.legend = FALSE) +
        geom_text(data = n_df, aes(x = Timepoint, y = y, label = label), inherit.aes = FALSE,
                  size = font_size / 3.5, family = font_style) +
        facet_wrap(~ TRANSPLANT_TYPE) +
        scale_fill_manual(values = timepoint_palette, guide = "none") +
        scale_color_manual(values = timepoint_palette) +
        labs(title = "Plasma SASP-related Proteomic Score", subtitle = subtitle,
             x = "Timepoint", y = y_label) +
        theme_house(font_size)
    ggsave_scaled(filename, p, width = 9, height = 6)
}

plot_sasp_score_trajectories <- function(score_df, score_col, y_label, subtitle, filename) {
    score_df$score_plot <- score_df[[score_col]]
    med_df <- score_df %>%
        group_by(TRANSPLANT_TYPE, Timepoint) %>%
        summarise(score_plot = median(score_plot), .groups = "drop")

    p <- ggplot(score_df, aes(x = Timepoint, y = score_plot)) +
        geom_line(aes(group = PTID), color = "grey50", alpha = 0.25, linewidth = 0.4) +
        geom_point(aes(color = Timepoint), size = 1.2, alpha = 0.5) +
        geom_line(data = med_df, aes(group = 1), color = "black", linewidth = 1.2) +
        geom_point(data = med_df, aes(fill = Timepoint), shape = 21, color = "black", size = 4) +
        facet_wrap(~ TRANSPLANT_TYPE) +
        scale_color_manual(values = timepoint_palette, guide = "none") +
        scale_fill_manual(values = timepoint_palette, guide = "none") +
        labs(title = "Plasma SASP-related Proteomic Score per patient",
             subtitle = paste0(subtitle, "; black = median"),
             x = "Timepoint", y = y_label) +
        theme_house(font_size)
    ggsave_scaled(filename, p, width = 9, height = 6)
}

plot_sasp_protein_bars <- function(df, value_col, title, x_label, filename) {
    # Horizontal bar chart of one value per protein (PC loadings or protein-score correlations)
    plot_df <- df %>%
        mutate(value = .data[[value_col]]) %>%
        arrange(desc(value)) %>%
        mutate(gene = factor(gene, levels = rev(gene)),
               direction = ifelse(value >= 0, "Positive", "Negative"))
    p <- ggplot(plot_df, aes(x = value, y = gene, fill = direction)) +
        geom_col() +
        geom_vline(xintercept = 0, linewidth = 0.4) +
        scale_fill_manual(values = c(Positive = red_plot_color, Negative = blue_plot_color),
                          guide = "none") +
        labs(title = title, x = x_label, y = NULL) +
        theme_house(font_size)
    ggsave_scaled(filename, p, width = 6, height = max(6, 0.18 * nrow(plot_df) + 1.5))
}

pc_axis_title <- function(k, var_pct) sprintf("PC%d: %.1f%% expl. var", k, var_pct[k])

plot_sasp_pca_scores <- function(score_df, var_pct, n_proteins, filename) {
    # PC1 vs PC2 sample scores (as used for the score, i.e. after sign orientation), in
    # three panels coloured by timepoint, HCT type and VO2peak at that visit.
    d <- score_df
    d$TRANSPLANT_TYPE <- factor(as.character(d$TRANSPLANT_TYPE), levels = names(hct_type_palette))
    base <- function(dd) {
        ggplot(dd, aes(x = SASP_PC1_score, y = SASP_PC2_score)) +
            geom_hline(yintercept = 0, linewidth = 0.3, colour = "grey60") +
            geom_vline(xintercept = 0, linewidth = 0.3, colour = "grey60") +
            labs(x = pc_axis_title(1, var_pct), y = pc_axis_title(2, var_pct)) +
            theme_house(font_size) +
            theme(legend.position = "bottom")
    }
    big_keys <- guides(fill = guide_legend(override.aes = list(size = 4)))
    p_tp <- base(d) +
        geom_point(aes(fill = Timepoint), shape = 21, colour = "grey30", size = 2, alpha = 0.8) +
        scale_fill_manual(values = timepoint_palette, name = "Timepoint") +
        labs(title = "Timepoint") + big_keys
    p_hct <- base(d) +
        geom_point(aes(fill = TRANSPLANT_TYPE), shape = 21, colour = "grey30", size = 2, alpha = 0.8) +
        scale_fill_manual(values = hct_type_palette, name = "HCT type") +
        labs(title = "HCT type") + big_keys
    p_vo2 <- base(d[order(!is.na(d$VO2peak), d$VO2peak), ]) +
        geom_point(aes(fill = VO2peak), shape = 21, colour = "grey30", size = 2, alpha = 0.8) +
        scale_fill_viridis_c(name = vo2_label("VO2peak"), na.value = "grey85") +
        labs(title = vo2_label("VO2peak at visit")) +
        theme(legend.key.width = unit(1.5, "cm"))
    p <- (p_tp | p_hct | p_vo2) +
        plot_annotation(title = sprintf("PCA of %d SASP proteins (%d samples)", n_proteins, nrow(d)),
                        theme = theme_house(font_size))
    ggsave_scaled(filename, p, width = 18, height = 7)
}

plot_sasp_pca_loadings <- function(loadings_df, var_pct, filename, n_label = Inf) {
    # Loading plot: one arrow per protein from the origin to its (PC1, PC2) loading.
    # Arrows that point right load on PC1 (overall / platelet axis); up/down on PC2.
    d <- loadings_df
    d$dominant <- ifelse(abs(d$PC1_loading) >= abs(d$PC2_loading), "PC1", "PC2")
    rank_mag <- rank(-sqrt(d$PC1_loading^2 + d$PC2_loading^2), ties.method = "first")
    d$label <- ifelse(rank_mag <= n_label, d$gene, "")
    # Axes span the data and the origin (all PC1 loadings can be positive), with room for labels
    pad <- 0.08 * max(abs(c(d$PC1_loading, d$PC2_loading)))
    xlim <- range(c(0, d$PC1_loading)) + c(-pad, pad)
    ylim <- range(c(0, d$PC2_loading)) + c(-pad, pad)
    p <-ggplot(d, aes(x = PC1_loading, y = PC2_loading, colour = dominant)) +
        geom_hline(yintercept = 0, linewidth = 0.3, colour = "grey60") +
        geom_vline(xintercept = 0, linewidth = 0.3, colour = "grey60") +
        geom_segment(aes(x = 0, y = 0, xend = PC1_loading, yend = PC2_loading),
                     arrow = arrow(length = unit(0.15, "cm")), linewidth = 0.4, alpha = 0.8) +
        ggrepel::geom_text_repel(aes(label = label), size = font_size / 4, family = font_style,
                                 max.overlaps = Inf, min.segment.length = 0.2,
                                 segment.colour = "grey60", show.legend = FALSE) +
        scale_colour_manual(values = c(PC1 = "grey35", PC2 = red_plot_color),
                            name = "Larger loading on") +
        guides(colour = guide_legend(override.aes = list(linewidth = 1))) +
        coord_equal(xlim = xlim, ylim = ylim) +
        labs(title = "SASP protein loadings",
             x = paste("Loading on", pc_axis_title(1, var_pct)),
             y = paste("Loading on", pc_axis_title(2, var_pct))) +
        theme_house(font_size) +
        theme(legend.position = "bottom")
    aspect <- diff(ylim) / diff(xlim)
    ggsave_scaled(filename, p, width = 8, height = min(14, 8 * aspect + 2))
}

plot_sasp_pca_scree <- function(var_df, filename, n_pcs = 10) {
    d <- head(var_df, n_pcs)
    d$PC <- factor(d$PC, levels = d$PC)
    d$used <- ifelse(d$PC %in% c("PC1", "PC2"), "Used as score", "Not used")
    p <- ggplot(d, aes(x = PC)) +
        geom_col(aes(y = pct_variance, fill = used), colour = "black", linewidth = 0.3) +
        geom_line(aes(y = cumulative_pct_variance, group = 1), linewidth = 0.6) +
        geom_point(aes(y = cumulative_pct_variance), size = 2) +
        scale_fill_manual(values = c(`Used as score` = "grey35", `Not used` = "grey85"),
                          breaks = c("Used as score", "Not used"), name = NULL) +
        scale_y_continuous(limits = c(0, 100), expand = expansion(mult = c(0, 0.02))) +
        labs(title = "SASP PCA variance explained",
             subtitle = "Bars: % per PC; line: cumulative %",
             x = NULL, y = "% variance explained") +
        theme_house(font_size) +
        theme(legend.position = "bottom")
    ggsave_scaled(filename, p, width = 8, height = 6)
}

plot_sasp_gee_forest <- function(assoc_df, x_col, x_label, interaction_df, title, subtitle,
                                 filename) {
    # Betas per SD of score with 95% CI, one colour per stratum, faceted by score. The
    # score x HCT type interaction p is printed above each x position.
    assoc_df$x_plot <- assoc_df[[x_col]]
    assoc_df$stratum <- stratum_display(assoc_df$stratum)
    ci_range <- range(c(assoc_df$CI95_lower, assoc_df$CI95_upper))
    lab_df <- interaction_df
    lab_df$x_plot <- lab_df[[x_col]]
    lab_df$y <- ci_range[2] + 0.12 * diff(ci_range)
    lab_df$label <- paste0("p[int]==", formatC(lab_df$interaction_p, format = "g", digits = 2))

    p <- ggplot(assoc_df, aes(x = x_plot, y = beta_per_SD, color = stratum)) +
        geom_hline(yintercept = 0, linetype = "dashed", linewidth = 0.4) +
        geom_pointrange(aes(ymin = CI95_lower, ymax = CI95_upper),
                        position = position_dodge(width = 0.6), size = 0.6, linewidth = 0.9) +
        geom_text(data = lab_df, aes(x = x_plot, y = y, label = label),
                  inherit.aes = FALSE, parse = TRUE, size = font_size / 3.5, family = font_style) +
        facet_wrap(~ score) +
        # Two-line category labels ("Within-\npatient") so the within/between labels do not overlap
        scale_x_discrete(labels = function(x) sub(" - ", " -\n", sub("-patient", "-\npatient", x))) +
        scale_color_manual(values = stratum_palette, name = "HCT type") +
        labs(title = vo2_label(title),
             subtitle = paste0(subtitle, "; 95% CI\nTop: score x HCT type interaction p"),
             x = x_label, y = vo2_label("VO2peak (mL/kg/min) per SD of score")) +
        theme_house(font_size)
    n_scores <- length(unique(assoc_df$score))
    ggsave_scaled(filename, p, width = 4 + 3.5 * n_scores, height = 6)
}

plot_sasp_vo2_scatter <- function(score_df, score_col, x_label, assoc_df, filename) {
    # Each stratum's per-visit GEE slope is drawn through that stratum's mean at the
    # visit, and the estimates are listed inside each panel (same layout as plot_sasp_wb_scatter).
    score_label <- score_label_from_col(score_col)
    score_sd <- sd(score_df[[score_col]]) # same scaling as run_sasp_gee_models()
    d <- score_df[!is.na(score_df$VO2peak), ]
    d$x <- d[[score_col]] / score_sd
    d$TRANSPLANT_TYPE <- as.character(d$TRANSPLANT_TYPE)
    a <- assoc_df[assoc_df$score == score_label, ]
    a$stratum <- stratum_display(a$stratum)

    line_df <- do.call(rbind, lapply(seq_len(nrow(a)), function(i) {
        st <- as.character(a$stratum[i]); tp <- as.character(a$Timepoint[i])
        s <- d[d$Timepoint == tp & (st == all_patients_label | d$TRANSPLANT_TYPE == st), ]
        xr <- range(s$x)
        data.frame(stratum = st, Timepoint = tp, x = xr[1], xend = xr[2],
                   y = mean(s$VO2peak) + a$beta_per_SD[i] * (xr[1] - mean(s$x)),
                   yend = mean(s$VO2peak) + a$beta_per_SD[i] * (xr[2] - mean(s$x)))
    }))
    text_df <- data.frame(Timepoint = as.character(a$Timepoint), stratum = as.character(a$stratum),
                          rank = as.integer(a$stratum),
                          label = stat_text(a$stratum, a$beta_per_SD, a$CI95_lower, a$CI95_upper, a$p))

    # Shared axes across visits
    x_lim <- range(d$x)
    y_lim <- range(d$VO2peak)
    tps <- intersect(timepoint_order, unique(as.character(d$Timepoint)))
    # Text 1.5x the house size on the same canvas (the wide 3-panel canvas makes base-size text
    # look small); ggsave_scaled() below keeps the canvas sized for the base font_size.
    fs <- font_size * 1.5

    panel <- function(tp, i) {
        ggplot(d[d$Timepoint == tp, ], aes(x = x, y = VO2peak)) +
            geom_point(aes(color = TRANSPLANT_TYPE), size = 3, alpha = 0.5) +
            geom_segment(data = line_df[line_df$Timepoint == tp, ],
                         aes(x = x, xend = xend, y = y, yend = yend, color = stratum, linetype = stratum),
                         linewidth = 1.8) +
            geom_text(data = text_df[text_df$Timepoint == tp, ],
                      aes(x = -Inf, y = Inf, label = label, color = stratum, vjust = 1.5 * rank),
                      hjust = -0.03, size = stat_text_size() * 1.5, family = font_style, show.legend = FALSE) +
            facet_wrap(~ Timepoint) +
            scale_color_manual(values = stratum_palette, breaks = names(stratum_palette),
                               name = "HCT type", drop = FALSE) +
            scale_linetype_manual(values = stratum_linetypes, breaks = names(stratum_palette),
                                  name = "HCT type", drop = FALSE) +
            scale_x_continuous(limits = x_lim) +
            scale_y_continuous(limits = y_lim, expand = expansion(mult = c(0.05, 0.45))) +
            labs(x = if (i == ceiling(length(tps) / 2)) x_label else NULL,
                 y = if (i == 1) vo2_label("VO2peak") else NULL) +
            theme_house(fs) +
            theme(legend.key.width = unit(1.5, "cm"), legend.direction = "horizontal", plot.margin = margin(0, 5.5, 5.5, 5.5)) # strip sits directly under the colour bar
    }
    # Visit colour as a bar on top of each panel (black strip text stays on white). patchwork
    # aligns the bar's panel area with the scatter's, so the bar spans exactly the panel width.
    top_bar <- function(tp) {
        ggplot() +
            annotate("rect", xmin = 0, xmax = 1, ymin = 0, ymax = 1, fill = timepoint_palette[[tp]],
                     colour = "black", linewidth = 0.5) +
            scale_x_continuous(limits = c(0, 1), expand = c(0, 0)) +
            scale_y_continuous(limits = c(0, 1), expand = c(0, 0)) +
            theme_void() +
            theme(plot.margin = margin(0, 0, 0, 0))
    }
    p <- wrap_plots(c(lapply(tps, top_bar),
                      lapply(seq_along(tps), function(i) panel(tps[i], i))),
                    nrow = 2, heights = c(0.04, 1)) +
        plot_layout(guides = "collect") +
        plot_annotation(
            title = vo2_label(paste0("SASP ", score_label, " score vs VO2peak: per-visit GEE")),
            subtitle = vo2_label(paste0(
                "Score in SD units; lines: GEE slopes through each group's mean at the visit; ",
                "β = VO2peak (mL/kg/min) per SD, 95% CI")),
            # Collected legend at the bottom (set here, at the patchwork level), freeing width
            # so the stat lines fit in the panels
            theme = theme_house(fs) + theme(legend.position = "bottom", legend.direction = "horizontal"))
    ggsave_scaled(filename, p, width = 25, height = 9.5, font_size = font_size)
}

plot_sasp_wb_scatter <- function(wb_data, wb_df, score_label, x_label, filename) {
    # Two panels from the pooled (ALL) decomposition, in units of SD of the score:
    #   Between-patient: one point per patient, patient-mean VO2peak vs score_between; each
    #     stratum's GEE between slope drawn through its patients' means.
    #   Within-patient: VO2peak and score both as within-patient deviations (patient-centred and
    #     residualised on the same time design). Under an Independence working correlation the
    #     GEE within slope is exactly the no-intercept slope of these points, so the lines pass
    #     through the origin. The within component of each arm equals its stratified one.
    d <- wb_data[[score_label]][["ALL"]]
    adj <- gee_adjusts_hct_by_visit("ALL", "within_between")
    time_terms <- c("visit", if (adj) c("TRANSPLANT_TYPE", "TRANSPLANT_TYPE:visit"))
    vo2_w <- decompose_within_between(d, "VO2peak_at_tp", "PTID", "visit", "VO2peak_at_tp",
                                      "vo2_within", "vo2_between",
                                      time_design = stats::reformulate(time_terms),
                                      method = gee_wb_within_method)
    d$vo2_within <- vo2_w$vo2_within

    between_pts <- d %>%
        group_by(PTID, TRANSPLANT_TYPE) %>%
        summarise(x = dplyr::first(score_between), y = mean(VO2peak_at_tp), .groups = "drop")
    within_pts <- data.frame(PTID = d$PTID, TRANSPLANT_TYPE = d$TRANSPLANT_TYPE,
                             x = d$score_within, y = d$vo2_within)
    panels <- c(between = "Between-patient", within = "Within-patient")
    pts <- rbind(cbind(panel = panels[["between"]], between_pts[, c("PTID", "TRANSPLANT_TYPE", "x", "y")]),
                 cbind(panel = panels[["within"]], within_pts))
    pts$panel <- factor(pts$panel, levels = panels)
    pts$TRANSPLANT_TYPE <- as.character(pts$TRANSPLANT_TYPE)

    a <- wb_df[wb_df$score == score_label, ]
    a$stratum <- stratum_display(a$stratum)
    line_df <- do.call(rbind, lapply(as.character(unique(a$stratum)), function(st) {
        do.call(rbind, lapply(c("between", "within"), function(comp) {
            beta <- a$beta_per_SD[a$stratum == st & a$term == paste0("score_", comp)]
            s <- pts[pts$panel == panels[[comp]] & (st == all_patients_label | pts$TRANSPLANT_TYPE == st), ]
            xr <- range(s$x)
            x0 <- if (comp == "within") 0 else mean(s$x)
            y0 <- if (comp == "within") 0 else mean(s$y)
            data.frame(panel = panels[[comp]], stratum = st, x = xr[1], xend = xr[2],
                       y = y0 + beta * (xr[1] - x0), yend = y0 + beta * (xr[2] - x0))
        }))
    }))
    line_df$panel <- factor(line_df$panel, levels = panels)

    txt <- a[a$term %in% c("score_between", "score_within"), ]
    text_df <- data.frame(
        panel = factor(panels[sub("^score_", "", txt$term)], levels = panels),
        stratum = as.character(txt$stratum),
        rank = as.integer(txt$stratum),
        label = stat_text(txt$stratum, txt$beta_per_SD, txt$CI95_lower, txt$CI95_upper, txt$p))

    p <- ggplot(pts, aes(x = x, y = y)) +
        geom_hline(data = data.frame(panel = factor(panels[["within"]], levels = panels), y0 = 0),
                   aes(yintercept = y0), linewidth = 0.3, colour = "grey60") +
        geom_point(aes(color = TRANSPLANT_TYPE), size = 1.5, alpha = 0.5) +
        geom_segment(data = line_df, aes(x = x, xend = xend, y = y, yend = yend,
                                         color = stratum, linetype = stratum), linewidth = 1.2) +
        geom_text(data = text_df,
                  aes(x = -Inf, y = Inf, label = label, color = stratum, vjust = 1.5 * rank),
                  hjust = -0.03, size = stat_text_size(), family = font_style, show.legend = FALSE) +
        facet_wrap(~ panel, scales = "free") +
        # Same breaks on both scales so points and lines share one legend
        scale_color_manual(values = stratum_palette, breaks = names(stratum_palette), name = "HCT type") +
        scale_linetype_manual(values = stratum_linetypes, breaks = names(stratum_palette), name = "HCT type") +
        scale_y_continuous(expand = expansion(mult = c(0.05, 0.5))) +
        labs(title = vo2_label(paste0("SASP ", score_label, " score vs VO2peak: within/between GEE")),
             subtitle = vo2_label(paste0(
                 "Score in SD units; lines: GEE slopes (within: through the origin; between: ",
                 "through each group's mean); β = VO2peak (mL/kg/min) per SD, 95% CI")),
             x = x_label, y = vo2_label("VO2peak")) +
        theme_house(font_size)
    ggsave_scaled(filename, p, width = 16, height = 8)
}


###
# Score downstream: descriptive summary and both GEE models
###
run_sasp_score_downstream <- function(score_df, score_cols, axis_labels, subtitles, out_dir,
                                      report_file, strata, gee_covars) {
    # Everything after a score is computed: descriptive summary, timepoint plots, the per-visit and
    # within/between GEE models (pooled + stratified + score x HCT type interaction),
    # forest and scatter plots. axis_labels / subtitles are named by score column.
    # Plot scores by timepoint, separated by HCT type
    for (sc in score_cols) {
        lab <- score_label_from_col(sc)
        plot_sasp_score_boxplots(score_df, sc, axis_labels[[sc]], subtitles[[sc]],
                                 file.path(out_dir, paste0("SASP_", lab, "_score_by_timepoint_HCT_type.png")))
        plot_sasp_score_trajectories(score_df, sc, axis_labels[[sc]], subtitles[[sc]],
                                     file.path(out_dir, paste0("SASP_", lab, "_score_trajectories_HCT_type.png")))
    }

    # Descriptive summary only
    summary_df <- score_df %>%
        pivot_longer(all_of(score_cols), names_to = "score", values_to = "value") %>%
        mutate(score = score_label_from_col(score)) %>%
        group_by(score, TRANSPLANT_TYPE, Timepoint) %>%
        summarise(n = n(),
                  mean = mean(value), sd = sd(value),
                  median = median(value),
                  q25 = quantile(value, 0.25), q75 = quantile(value, 0.75),
                  .groups = "drop")
    write.csv(summary_df, file.path(out_dir, "SASP_score_summary_by_group.csv"), row.names = FALSE)

    append_report_line(report_file, "")
    append_report_line(report_file, "SASP scores by HCT type and timepoint (median [IQR]):")
    for (i in seq_len(nrow(summary_df))) {
        append_report_line(report_file, sprintf("  %-4s  %s %s (n=%d): %.2f [%.2f, %.2f]",
                                                summary_df$score[i],
                                                summary_df$TRANSPLANT_TYPE[i], summary_df$Timepoint[i],
                                                summary_df$n[i], summary_df$median[i],
                                                summary_df$q25[i], summary_df$q75[i]))
    }

    # GEE models
    gee <- run_sasp_gee_models(score_df, score_cols, strata, gee_covars)
    pv <- gee$per_visit
    pv_cs <- pv[pv$family == "cross_sectional", ]
    write.csv(pv, file.path(out_dir, "SASP_score_VO2peak_GEE_per_visit.csv"), row.names = FALSE)
    write.csv(gee$per_visit_interaction,
              file.path(out_dir, "SASP_score_VO2peak_GEE_per_visit_HCT_type_interaction.csv"),
              row.names = FALSE)
    write.csv(gee$wb, file.path(out_dir, "SASP_score_VO2peak_GEE_within_between.csv"), row.names = FALSE)
    write.csv(gee$wb_interaction,
              file.path(out_dir, "SASP_score_VO2peak_GEE_within_between_HCT_type_interaction.csv"),
              row.names = FALSE)

    adj_note <- function(model) {
        if (gee_adjusts_hct_by_visit("ALL", model)) " [+ TRANSPLANT_TYPE + TRANSPLANT_TYPE:visit in ALL]" else ""
    }
    covar_txt <- paste(gee_covars, collapse = " + ")
    common_txt <- paste0("GEE clustered on patient, ", gee_corstr,
                         " working correlation, robust SEs; score in units of its SD over all samples.")

    append_report_line(report_file, "")
    append_report_line(report_file, paste0(
        "Primary per-visit GEE (as proteomics_longitudinal_model.R): VO2peak ~ score + visit + score:visit + ",
        covar_txt, adj_note("per_visit"), "."))
    append_report_line(report_file, paste0("  ", common_txt))
    append_report_line(report_file, paste0(
        "  Cross-sectional contrasts: Baseline = score main effect; 6m / 12m = score + score:visit (derived ",
        "slopes). FDR = BH within stratum across ", length(score_cols), " score(s) x ",
        length(timepoint_order), " contrasts."))
    append_report_line(report_file, "  ALL = primary analysis; ALLO / AUTO = sensitivity analysis stratified by HCT type.")
    for (i in seq_len(nrow(pv_cs))) {
        r <- pv_cs[i, ]
        append_report_line(report_file, sprintf(
            "  %-4s  %-4s %-8s n=%3d (%3d patients, %3d samples)  beta/SD=%6.2f [%6.2f, %6.2f]  p=%.2g  FDR=%.2g",
            r$score, r$stratum, r$Timepoint, r$n_visit, r$n_patients, r$n_obs, r$beta_per_SD,
            r$CI95_lower, r$CI95_upper, r$p, r$FDR))
    }
    pv_ch <- pv[pv$family == "slope_change", ]
    append_report_line(report_file, "  Slope change vs Baseline (score:visit terms; FDR within stratum across scores x 2 terms):")
    for (i in seq_len(nrow(pv_ch))) {
        r <- pv_ch[i, ]
        append_report_line(report_file, sprintf(
            "  %-4s  %-4s %-14s beta/SD=%6.2f [%6.2f, %6.2f]  p=%.2g  FDR=%.2g",
            r$score, r$stratum, r$contrast, r$beta_per_SD, r$CI95_lower, r$CI95_upper, r$p, r$FDR))
    }

    pv_int <- gee$per_visit_interaction
    append_report_line(report_file, "")
    append_report_line(report_file, paste0(
        "Per-visit score x HCT type interaction: VO2peak ~ score * visit * TRANSPLANT_TYPE + ", covar_txt,
        " (pooled), ALLO = reference; interaction = AUTO slope - ALLO slope at each visit; FDR = BH across ",
        nrow(pv_int), " tests."))
    for (i in seq_len(nrow(pv_int))) {
        r <- pv_int[i, ]
        append_report_line(report_file, sprintf(
            "  %-4s  %-8s n=%3d  slope ALLO=%6.2f  AUTO=%6.2f  diff=%6.2f [%6.2f, %6.2f]  p=%.2g  FDR=%.2g",
            r$score, r$Timepoint, r$n, r$slope_ref_per_SD, r$slope_other_per_SD,
            r$interaction_beta, r$interaction_CI95_lower, r$interaction_CI95_upper,
            r$interaction_p, r$interaction_FDR))
    }

    wb <- gee$wb
    append_report_line(report_file, "")
    append_report_line(report_file, paste0(
        "Within/between GEE (as proteomics_longitudinal_wb_model.R, within method ", gee_wb_within_method,
        "): VO2peak ~ score_between + score_within + visit + ", covar_txt, adj_note("within_between"), "."))
    append_report_line(report_file, paste0("  ", common_txt))
    append_report_line(report_file, paste0(
        "  Within-patient: a patient's visit-to-visit deviation from their own average score, net of the ",
        "time design (stable patient traits controlled by design). Between-patient: patient-average score. ",
        "Within - between: test that they differ; measurement noise attenuates the within term more."))
    append_report_line(report_file, paste0(
        "  FDR = BH within stratum across ", length(score_cols), " score(s) x 3 terms."))
    for (i in seq_len(nrow(wb))) {
        r <- wb[i, ]
        append_report_line(report_file, sprintf(
            "  %-4s  %-4s %-16s beta/SD=%6.2f [%6.2f, %6.2f]  p=%.2g  FDR=%.2g",
            r$score, r$stratum, r$term_label, r$beta_per_SD, r$CI95_lower, r$CI95_upper, r$p, r$FDR))
    }
    wb_n <- wb[!duplicated(wb[, c("score", "stratum")]), ]
    for (i in seq_len(nrow(wb_n))) {
        r <- wb_n[i, ]
        append_report_line(report_file, sprintf(
            "  %-4s  %-4s %3d patients (%d with a single visit, between term only), %3d samples; within-patient share of score variance %.2f",
            r$score, r$stratum, r$n_patients, r$n_patients_single_visit, r$n_obs,
            r$within_share_of_score_variance))
    }

    wb_int <- gee$wb_interaction
    append_report_line(report_file, "")
    append_report_line(report_file, paste0(
        "Within/between score x HCT type interaction: VO2peak ~ (score_between + score_within) * TRANSPLANT_TYPE + ",
        "visit + TRANSPLANT_TYPE:visit + ", covar_txt, " (pooled), ALLO = reference; FDR = BH across ",
        nrow(wb_int), " tests."))
    for (i in seq_len(nrow(wb_int))) {
        r <- wb_int[i, ]
        append_report_line(report_file, sprintf(
            "  %-4s  %-16s slope ALLO=%6.2f  AUTO=%6.2f  diff=%6.2f [%6.2f, %6.2f]  p=%.2g  FDR=%.2g",
            r$score, r$term_label, r$slope_ref_per_SD, r$slope_other_per_SD,
            r$interaction_beta, r$interaction_CI95_lower, r$interaction_CI95_upper,
            r$interaction_p, r$interaction_FDR))
    }

    # Figures
    pv_note <- paste0(paste(gee_covars, collapse = ", "),
                      if (gee_adjusts_hct_by_visit("ALL", "per_visit")) paste0("; ", all_patients_label, " also TRANSPLANT_TYPE x visit") else "")
    wb_note <- paste0(paste(gee_covars, collapse = ", "),
                      if (gee_adjusts_hct_by_visit("ALL", "within_between")) paste0("; ", all_patients_label, " also TRANSPLANT_TYPE x visit") else "")
    plot_sasp_gee_forest(pv_cs, "Timepoint", "Timepoint", pv_int,
                         "SASP scores vs VO2peak: per-visit GEE",
                         paste0("Adjusted for ", pv_note),
                         file.path(out_dir, "SASP_scores_VO2peak_GEE_per_visit_forest.png"))
    plot_sasp_gee_forest(wb, "term_label", NULL, wb_int,
                         "SASP scores vs VO2peak: within/between GEE",
                         paste0("Adjusted for ", wb_note),
                         file.path(out_dir, "SASP_scores_VO2peak_GEE_within_between_forest.png"))
    for (sc in score_cols) {
        lab <- score_label_from_col(sc)
        plot_sasp_vo2_scatter(score_df, sc, axis_labels[[sc]], pv_cs,
                              file.path(out_dir, paste0("SASP_", lab, "_score_vs_VO2peak_GEE_per_visit_scatter.png")))
        plot_sasp_wb_scatter(gee$wb_data, wb, lab, axis_labels[[sc]],
                             file.path(out_dir, paste0("SASP_", lab, "_score_vs_VO2peak_GEE_within_between_scatter.png")))
    }

    invisible(c(gee, list(summary = summary_df)))
}

report_proteome_pc1_correlation <- function(scores, proteome_pc1, n_proteins, report_file) {
    # How much of each score is the dominant whole-proteome axis
    # (previously found to track a platelet signature)?
    for (lab in names(scores)) {
        s <- scores[[lab]]
        append_report_line(report_file, sprintf(
            "  Correlation of SASP %s score with whole-proteome PC1 (%d proteins): r = %.3f (sign arbitrary)",
            lab, n_proteins, cor(s, proteome_pc1[names(s)])))
    }
}


###
# Values
###
sasp_prots_list_filename <- "Mistry_SASP_75_prots.xlsx"

# GEE results checked and collected for each HCT subset
sasp_hct_types <- c("ALL", "ALLO", "AUTO")

# Map old/alias symbols in the SASP list to the official human symbols used by Olink.
# IL8 and MCP1 duplicate CXCL8 and CCL2, which are already on the list.
sasp_symbol_aliases <- c(IL8 = "CXCL8", MCP1 = "CCL2", PIGF = "PGF", WNT16B = "WNT16")

# VO2peak GEE models
sasp_vo2_strata <- c("ALL", "ALLO", "AUTO") # ALL = primary; ALLO / AUTO = sensitivity
sasp_vo2_covars <- covars                   # config.R: AgeatHCT, gender (as the GEE scripts)

# SASP assays refitted to check the score models reproduce the pipeline's GEE fits
sasp_n_check_assays <- 2

input_folder  <- get_input_folder()
output_folder <- get_output_folder()

# Score uses the pooled (ALL) processed matrix; ALLO/AUTO files are subsets of it.
data_processing_dir   <- file.path(output_folder, folder_data_processing)
prot_wide_filepath    <- file.path(data_processing_dir, "proteomics_data_processed_wide.csv")
patient_meta_filepath <- file.path(data_processing_dir, "proteomics_patient_metadata.csv")
olink_map_filepath    <- file.path(input_folder, "olink_mapped.csv")
sasp_filepath         <- file.path(input_folder, sasp_prots_list_filename)
gee_paths             <- gee_results_paths(output_folder, sasp_hct_types)

output_dir    <- file.path(output_folder, "proteomics_senescence_score_analysis")
pc_output_dir <- file.path(output_dir, "PC-based")
for (dd in c(output_dir, pc_output_dir)) ensure_dir(dd)

report_file    <- file.path(output_dir, "senescence_score_report.txt")
pc_report_file <- file.path(pc_output_dir, "senescence_score_report_PC-based.txt")
init_report(report_file, "Plasma SASP-related Proteomic Score analysis (shared steps)")
init_report(pc_report_file, "Plasma SASP-related Proteomic Score analysis — PC-based")


###
# Check GEE results exist
###
check_gee_results_exist(
    gee_paths,
    other_required_files = c(prot_wide_filepath, patient_meta_filepath, olink_map_filepath,
                             sasp_filepath),
    report_file = report_file)


###
# Load SASP Genes
###
append_report_line(report_file, "")
sasp_genes <- load_sasp_genes(sasp_filepath, sasp_symbol_aliases, report_file)


###
# Match and deduplicate to IDs used in CREST data
###
olink_map <- read.csv(olink_map_filepath, row.names = 1, stringsAsFactors = FALSE)
prot_wide <- read.csv(prot_wide_filepath, check.names = FALSE, stringsAsFactors = FALSE)
rownames(prot_wide) <- prot_wide$OlinkID
prot_wide$OlinkID <- NULL

sasp_match <- match_sasp_to_olink(sasp_genes, olink_map, prot_wide, report_file)
sasp_mat <- sasp_match$mat
write.csv(sasp_match$matching, file.path(output_dir, "SASP_protein_matching.csv"),
          row.names = FALSE)

# Sample metadata
patient_meta <- read.csv(patient_meta_filepath, row.names = 1, stringsAsFactors = FALSE)
sample_meta <- build_sample_metadata(sasp_mat, patient_meta)
assert_sample_alignment(sasp_mat, sample_meta, "SASP score")
if (anyNA(sample_meta$TRANSPLANT_TYPE)) {
    stop("Some samples have no TRANSPLANT_TYPE in ", basename(patient_meta_filepath))
}
append_report_line(report_file, paste0(
    "  Samples: ", nrow(sample_meta), " (",
    paste0(timepoint_order, " ", table(factor(sample_meta$Timepoint, levels = timepoint_order)),
           collapse = ", "),
    "); with VO2peak: ", sum(!is.na(sample_meta$VO2peak)), "."))

base_df <- data.frame(sample_id = rownames(sample_meta), sample_meta, stringsAsFactors = FALSE)
base_df$Timepoint <- factor(base_df$Timepoint, levels = timepoint_order)

# Whole-proteome PC1, for the per-score sanity check
proteome_pc1 <- prcomp(t(as.matrix(prot_wide)), center = TRUE, scale. = TRUE, rank. = 1)$x[, 1]


###
# Check the score GEE models are the pipeline's models
###
check_score_gee_reproduces_pipeline(prot_wide, base_df, head(sasp_match$olink_ids, sasp_n_check_assays),
                                    gee_paths, sasp_vo2_covars, report_file)


###
# Per-protein GEE results of the SASP proteins
###
sasp_prot_gee <- collect_sasp_protein_gee_results(gee_paths, sasp_match$olink_ids, olink_map)
write.xlsx(split(sasp_prot_gee, sasp_prot_gee$model),
           file.path(output_dir, "SASP_protein_GEE_results.xlsx"), rowNames = FALSE)
report_sasp_protein_gee_hits(sasp_prot_gee, nrow(sasp_mat), report_file)


###
# PC-based: PC1 and PC2 of SASP proteins (=Plasma SASP-related Proteomic Score)
###
sasp_pca <- compute_sasp_pc_scores(sasp_mat, pc_report_file)
report_proteome_pc1_correlation(sasp_pca$scores, proteome_pc1, nrow(prot_wide), pc_report_file)
for (k in 1:2) {
    report_weights_vs_protein_gee(setNames(sasp_pca$loadings[[paste0("PC", k, "_loading")]],
                                           sasp_pca$loadings$gene),
                                  paste0("PC", k, " loading"), sasp_prot_gee, pc_report_file)
}

pc_score_df <- base_df
pc_score_df$SASP_PC1_score <- unname(sasp_pca$scores$PC1[pc_score_df$sample_id])
pc_score_df$SASP_PC2_score <- unname(sasp_pca$scores$PC2[pc_score_df$sample_id])

write.csv(sasp_pca$loadings, file.path(pc_output_dir, "SASP_PC1_PC2_loadings.csv"),
          row.names = FALSE)
write.csv(sasp_pca$var_df, file.path(pc_output_dir, "SASP_PCA_variance_explained.csv"),
          row.names = FALSE)
for (k in 1:2) {
    pc <- paste0("PC", k)
    plot_sasp_protein_bars(sasp_pca$loadings, paste0(pc, "_loading"),
                           paste("SASP score", pc, "loadings"), paste(pc, "loading"),
                           file.path(pc_output_dir, paste0("SASP_", pc, "_loadings.png")))
}
plot_sasp_pca_scores(pc_score_df, sasp_pca$var_pct, nrow(sasp_mat),
                     file.path(pc_output_dir, "SASP_PCA_scores_PC1_PC2.png"))
plot_sasp_pca_loadings(sasp_pca$loadings, sasp_pca$var_pct,
                       file.path(pc_output_dir, "SASP_PCA_loadings_PC1_PC2.png"))
plot_sasp_pca_scree(sasp_pca$var_df, file.path(pc_output_dir, "SASP_PCA_scree.png"))

pc_score_cols <- c("SASP_PC1_score", "SASP_PC2_score")
pc_axis_labels <- setNames(paste0("SASP score (PC", 1:2, ")"), pc_score_cols)
pc_subtitles <- setNames(sprintf("PC%d of SASP proteins (%.1f%% of variance)", 1:2,
                                 sasp_pca$var_pct[1:2]), pc_score_cols)
run_sasp_score_downstream(pc_score_df, pc_score_cols, pc_axis_labels, pc_subtitles,
                          pc_output_dir, pc_report_file, sasp_vo2_strata, sasp_vo2_covars)

message("Done. Outputs in: ", output_dir)