###
# common_functions.R
#
# - holds functions shared between scripts
###

###
# Functions
###
library(dplyr)
library(tidyr)
library(ggplot2)
library(fgsea)
library(msigdbr)
library(org.Hs.eg.db)
library(stringr)
library(AnnotationDbi)
library(viridis)
library(ggrepel)
library(patchwork)
library(gridExtra)
library(openxlsx)
library(ggVennDiagram)
library(showtext)
library(sysfonts)


###
# Setup and Figure Style
###
# Load user-editable configuration file, config.R
source(here::here("config.R"))

set.seed(random_seed)

# Load font from Google Fonts and activate showtext for all plots
font_add_google(font_style, font_style)
showtext_auto()
showtext_opts(dpi = 600)

# Override theme_bw so all calls inherit font_style as base_family by default
theme_bw <- function(base_size = 11, base_family = font_style, base_line_size = base_size / 22,
                     base_rect_size = base_size / 22) {
  ggplot2::theme_bw(base_size = base_size, base_family = base_family,
                    base_line_size = base_line_size, base_rect_size = base_rect_size)
}

# House figure style: one font size, black font, a black panel border, black tick
# marks, no grid lines.
theme_house <- function(base_size = plot_font_size()) {
  theme_bw(base_size = base_size) +
    theme(
      text              = element_text(colour = "black"),
      axis.title        = element_text(size = base_size, colour = "black"),
      axis.text         = element_text(size = base_size, colour = "black"),
      legend.title      = element_text(size = base_size, colour = "black"),
      legend.text       = element_text(size = base_size, colour = "black"),
      strip.text        = element_text(size = base_size, colour = "black"),
      strip.background  = element_rect(fill = "white", colour = "black", linewidth = 0.5),
      plot.title        = element_text(size = base_size, colour = "black", hjust = 0.5),
      plot.subtitle     = element_text(size = base_size * 0.8, colour = "black", hjust = 0.5),
      plot.caption      = element_text(size = base_size * 0.8, colour = "black", hjust = 0.5),
      panel.border      = element_rect(colour = "black", fill = NA, linewidth = 0.5),
      panel.grid        = element_blank(),
      axis.ticks        = element_line(colour = "black", linewidth = 0.5),
      axis.ticks.length = unit(5, "pt")
    )
}


###
# Figure sizing
###
plot_font_size <- function() {
    # config.R's font_size. Looked up in globalenv()
    get0("font_size", envir = globalenv(), ifnotfound = 12)
}

fig_dims <- function(width, height, font_size = plot_font_size()) {
    # Scale the canvas with the type: text-to-panel proportion holds at the density the
    # width/height arguments assume
    scale <- max(1, font_size / house_reference_font_size)
    list(width = width * scale, height = height * scale)
}

ggsave_scaled <- function(filename, plot, width, height, font_size = plot_font_size(),
                          dpi = 600, ...) {
    # Passes font_size
    d <- fig_dims(width, height, font_size)
    ggsave(filename, plot = plot, width = d$width, height = d$height, limitsize = FALSE,
           dpi = dpi, ...)
}


vo2_label <- function(text) {
  # plotmath label helper for VO2peak subscript
  if (!any(grepl("VO2", text, fixed = TRUE))) return(text)

  one_line <- function(s) {
    m <- regexpr("VO2(peak)?", s)
    if (m == -1L) return(s)
    hit  <- regmatches(s, m)
    pre  <- substr(s, 1, m - 1)
    post <- substr(s, m + attr(m, "match.length"), nchar(s))
    out  <- if (identical(hit, "VO2peak")) quote(VO[2 * peak]) else quote(VO[2])
    if (nzchar(pre))  out <- bquote(.(pre) * .(out))
    if (nzchar(post)) out <- bquote(.(out) * .(post))
    out
  }

  parts <- lapply(strsplit(text, "\n", fixed = TRUE)[[1]], one_line)
  # Nested atop() shrinks every line after the first; displaystyle() on the nested part keeps
  # 3+ line labels at full size (2-line labels are unchanged)
  Reduce(function(a, b) {
    if (is.call(b) && identical(b[[1]], as.name("atop"))) b <- bquote(displaystyle(.(b)))
    bquote(atop(.(a), .(b)))
  }, parts, right = TRUE)
}


###
# Centralised path helpers
###
# Input/output folder loctions
get_input_folder  <- function() here::here(input_dir_name)
get_output_folder <- function() here::here(output_dir_name)

append_report_line <- function(report_file, text = "") {
  # Add text to .txt report
  write(text, file = report_file, append = TRUE)
}

assign_gobp_group <- function(path_name) {
  # Define functional GO:BP groups to color by group
  nm <- toupper(path_name)
  dplyr::case_when(
    # Immune / Inflammation
    grepl(paste0("IMMUNE|INFLAMM|LEUKOCYTE|LYMPHOCYTE|NEUTROPHIL|",
                 "MACROPHAGE|\\bT CELL|\\bB CELL|INTERLEUKIN|INTERFERON|",
                 "CYTOKINE|IMMUNOGLOBULIN|MONONUCLEAR CELL DIFFERENTIATION|",
                 "CELL ACTIVATION|ACUTE PHASE RESPONSE|DEFENSE|BACTERI|",
                 "ANTIGEN RECEPTOR|TOLERANCE INDUCTION"), nm, perl = TRUE) ~ "Immune / Inflammation",
    # Metabolism
    grepl("METABOLI|MITOCHONDR|GLYCOLYS|OXIDAT|LIPID|FATTY ACID|CHOLESTEROL|TRIGLYCERIDE", nm) ~ "Metabolism",
    # Endocrine / Energy Homeostasis
    grepl(paste0("RESPONSE TO HORMONE|ORGANISMAL[ -]LEVEL HOMEOSTASIS|TEMPERATURE HOMEOSTASIS|",
                 "THERMOGENESIS|FEEDING BEHAVIOR|RESPONSE TO NUTRIENT|FAT CELL DIFFERENTIATION"), nm) ~ "Endocrine / Energy Homeostasis",
    # Cell cycle/ proliferation
    grepl("CELL CYCLE|MITOTIC|DIVISION|DNA REPLICATION|PROLIFERAT", nm)             ~ "Cell Cycle / Proliferation",
    # Cell Death / Stress
    grepl("APOPTO|CELL DEATH|NECRO|AUTOPHAG|CHAPERONE|PROTEIN FOLDING|PROTEASOM", nm) ~ "Cell Death / Stress",
    # ECM / Adhesion
    grepl("ECM|EXTRACELLULAR MATRIX|ADHESION|INTEGRIN|FOCAL ADHESION", nm)          ~ "ECM / Adhesion",
    # Morphogenesis / Remodeling
    grepl(paste0("ANGIOGEN|VASCULATURE|VASCULAR PROCESS|TUBE DEVELOPMENT|MORPHOGENESIS",
                 "|REMODELING|CARTILAGE DEVELOPMENT|DEVELOPMENTAL PROCESS",
                 "|AXON|NEURON PROJECTION"), nm)                                     ~ "Morphogenesis / Remodeling",
    # Signaling
    grepl("SIGNALING|SIGNALLING", nm)                                               ~ "Signaling",
    # Muscle
    grepl("MUSCLE|SARCOMERE|MYOFIBRIL", nm)                                         ~ "Muscle",
    # Other, if fits none of the above
    TRUE                                                                            ~ "Other"
  )
}

build_feature_summary <- function(reg_list,
                                         file_path) {
  if (length(reg_list) == 0) return(NULL)
  
  df <- bind_rows(
    lapply(names(reg_list), function(lbl) {
      reg_list[[lbl]] %>% mutate(Contrast = lbl)
    })
  )
  
  write.csv(
    df,
    file.path(file_path),
    row.names = FALSE
  )
}

ensure_dir <- function(dir_path) {
  # Create directory if does not exist
  if (!dir.exists(dir_path)) {
    dir.create(dir_path, recursive = TRUE)
    message("Directory created: ", dir_path)
  }
}

p_to_signif_symbol <- function(p, ns_label = "ns", na_label = "NA") {
  # Define significance symbols for (adjusted) p-values, for figure annotations:
  #   "***" p < 0.001, "**" p < 0.01, "*" p < 0.05, otherwise ns_label.
  dplyr::case_when(
    is.na(p)  ~ na_label,
    p < 0.001 ~ "***",
    p < 0.01  ~ "**",
    p < 0.05  ~ "*",
    TRUE      ~ ns_label
  )
}
signif_symbol_legend <- "* p < 0.05, ** p < 0.01, *** p < 0.001, ns = not significant"


generate_pca_plot <- function(data_df, sample_meta, color_by, filename,
                              id_colname = "OlinkID", text_size = 14,
                              point_size = 3, width = 8, height = 6,
                              dramatic_color_scale = FALSE,
                              colors = NULL, legend_title = NULL) {
  # PCA plot generation

  # Transpose
  pca_data <- data_df %>%
    dplyr::select(-all_of(id_colname)) %>%
    as.matrix() %>%
    t()

  pca_result <- prcomp(pca_data, center = TRUE, scale. = TRUE)

  pca_df <- data.frame(
    sample_id = rownames(pca_result$x),
    PC1 = pca_result$x[, 1],
    PC2 = pca_result$x[, 2]
  ) %>%
    dplyr::left_join(sample_meta, by = "sample_id")

  if (!color_by %in% colnames(pca_df)) {
    stop("color_by not found in PCA metadata: ", color_by)
  }
  pc1_var <- round((pca_result$sdev[1]^2 / sum(pca_result$sdev^2)) * 100, 1)
  pc2_var <- round((pca_result$sdev[2]^2 / sum(pca_result$sdev^2)) * 100, 1)

  p <- ggplot(pca_df, aes(x = PC1, y = PC2, color = .data[[color_by]])) +
    geom_point(size = point_size, alpha = 0.8) +
    labs(x = paste0("PC1 (", pc1_var, "%)"), y = paste0("PC2 (", pc2_var, "%)"), color = if (!is.null(legend_title)) legend_title else color_by) +
    theme_house(text_size) +
    theme(
      plot.title = element_blank(),
      axis.title.x = element_text(size = text_size, margin = margin(t = 15)),
      axis.title.y = element_text(size = text_size, margin = margin(r = 15)),
      plot.margin = margin(20, 20, 20, 20)
    )
  
  # Color scale for continuous variables
  if (is.numeric(pca_df[[color_by]]) && dramatic_color_scale) {
    p <- p + scale_color_gradient2(
      low = "#2166AC",
      mid = "#F7F7F7",
      high = "#B2182B",
      midpoint = median(pca_df[[color_by]], na.rm = TRUE),
      na.value = "gray50"
    )
  }

  # Add custom colors if provided (for categorical variables)
  if (!is.null(colors) && is.character(colors)) {
    p <- p + scale_color_manual(values = colors)
  }

  ggsave(filename, plot = p, width = width, height = height, dpi = 600)
  message("PCA plot saved: ", filename)
}

generate_sig_venn_diagram <- function(res_list, title, output_dir, filename_suffix = "", beta_dir = "any", pval_col = "FDR", pval_cutoff = 0.05, protein_mapping = NULL, font_size = 14, id_col = "OlinkID") {
  # Generate venn diagrams for signficiant protein associations between contrasts
  # Filter each contrast for significant features by FDR cutoff and optional beta direction,
  # then deduplicate to unique gene SYMBOLs (keep lowest p per SYMBOL when multiple OlinkIDs map to same gene)
  use_symbols <- !is.null(protein_mapping) && "SYMBOL" %in% colnames(protein_mapping)

  sig_df_list <- lapply(res_list, function(res) {
    if (is.null(res) || nrow(res) == 0) return(NULL)

    # Step 1: filter by FDR only (determines Venn region membership, same for all beta_dir variants)
    filtered <- res %>% filter(!!rlang::sym(pval_col) < pval_cutoff & !is.na(!!rlang::sym(pval_col)))

    if (use_symbols) {
      filtered <- filtered %>%
        left_join(protein_mapping %>% dplyr::select(OlinkID, SYMBOL) %>% distinct(), by = "OlinkID") %>%
        filter(!is.na(SYMBOL) & SYMBOL != "") %>%
        group_by(SYMBOL) %>%
        arrange(p, .by_group = TRUE) %>%
        dplyr::filter(dplyr::row_number() == 1L) %>%
        ungroup()
    }

    # Step 2: apply beta direction filter
    if (beta_dir == "positive") filtered <- filtered %>% filter(beta > 0)
    else if (beta_dir == "negative") filtered <- filtered %>% filter(beta < 0)

    filtered
  })
  sig_lists <- lapply(sig_df_list, function(df) {
    if (is.null(df) || nrow(df) == 0) return(character(0))
    if (use_symbols && "SYMBOL" %in% colnames(df)) unique(df$SYMBOL)
    else unique(df[[id_col]])
  })

  # Skip if no significant features found in any set
  if (all(sapply(sig_lists, length) == 0)) {
    message("No significant features (", pval_col, " < ", pval_cutoff, ", beta_dir = ", beta_dir, ") found for: ", title)
    return(invisible(NULL))
  }

  beta_label <- switch(beta_dir,
    "any"      = "Any Beta",
    "positive" = "Positive Beta",
    "negative" = "Negative Beta"
  )
  plot_title <- if (is.null(title)) {
    paste0(pval_col, " < ", pval_cutoff, " | ", beta_label)
  } else {
    # Wrap long titles
    title_wrap_chars <- floor(7 * 72 / ((font_size + 2) * 0.62))
    paste0(stringr::str_wrap(title, width = title_wrap_chars), "\n", pval_col, " < ", pval_cutoff, " | ", beta_label)
  }

  # Build Venn diagram:
  n_sets <- length(sig_lists)
  venn_obj       <- ggVennDiagram::Venn(sig_lists)
  venn_data      <- ggVennDiagram::process_data(venn_obj)
  region_edge_df <- ggVennDiagram::venn_regionedge(venn_data)
  setedge_df     <- ggVennDiagram::venn_setedge(venn_data)
  setlabel_df    <- ggVennDiagram::venn_setlabel(venn_data)
  regionlabel_df <- ggVennDiagram::venn_regionlabel(venn_data)

  # All-overlap region id: "1/2" for 2 sets, "1/2/3" for 3 sets, etc.
  all_overlap_id <- paste(seq_len(n_sets), collapse = "/")

  region_edge_df <- region_edge_df %>%
    dplyr::mutate(fill_color = ifelse(id == all_overlap_id, "#a4caa6", "white"))

  regionlabel_df <- regionlabel_df %>%
    dplyr::mutate(label_face = ifelse(id == all_overlap_id, "bold", "plain"))

  p <- ggplot2::ggplot() +
    ggplot2::geom_polygon(ggplot2::aes(x = X, y = Y, fill = fill_color, group = id),
                          data = region_edge_df, show.legend = FALSE) +
    ggplot2::scale_fill_identity() +
    ggplot2::geom_path(ggplot2::aes(x = X, y = Y, group = id),
                       data = setedge_df, color = "black", linewidth = 0.5) +
    ggplot2::geom_text(ggplot2::aes(x = X, y = Y, label = name),
                       data = setlabel_df, size = font_size / ggplot2::.pt) +
    ggplot2::geom_text(ggplot2::aes(x = X, y = Y, label = count, fontface = label_face),
                       data = regionlabel_df, size = font_size / ggplot2::.pt) +
    ggplot2::coord_equal(clip = "off") +
    ggplot2::theme_void() +
    ggplot2::theme(
      plot.title       = ggplot2::element_text(hjust = 0.5, size = font_size + 2, face = "bold"),
      plot.background  = ggplot2::element_rect(fill = "white", color = NA),
      panel.background = ggplot2::element_rect(fill = "white", color = NA),
      plot.margin      = ggplot2::margin(t = 20, r = 90, b = 20, l = 90, unit = "pt"),
      legend.position  = "none"
    )

  if (!is.null(title)) {
    p <- p + ggplot2::ggtitle(plot_title)
  }

  # Save plot
  beta_file_label <- switch(beta_dir,
    "any"      = "AnyBeta",
    "positive" = "PosBeta",
    "negative" = "NegBeta"
  )
  filename_tag <- gsub("[^A-Za-z0-9_]", "_", if (is.null(title)) paste(names(res_list), collapse = "_") else title)
  out_file <- file.path(output_dir, paste0("VennDiagram_", filename_tag, "_", beta_file_label, filename_suffix, ".png"))
  ggplot2::ggsave(out_file, p, width = 7, height = 7, dpi = 600, bg = "white")
  message("Saved Venn diagram: ", basename(out_file))

  # Generate Excel summary of significant proteins
  all_sig_ids <- unique(unlist(sig_lists))  # SYMBOLs if use_symbols, else OlinkIDs
  if (length(all_sig_ids) > 0) {
    # Build annotation table
    if (use_symbols) {
      annot <- protein_mapping %>%
        filter(SYMBOL %in% all_sig_ids) %>%
        dplyr::select(any_of(c("SYMBOL", "OlinkID", "UniProt", "ENTREZID"))) %>%
        group_by(SYMBOL) %>%
        dplyr::filter(dplyr::row_number() == 1L) %>%
        ungroup() %>%
        distinct()

      # Fetch gene descriptions via ENTREZID
      if ("ENTREZID" %in% colnames(annot) && any(!is.na(annot$ENTREZID))) {
        gene_desc <- get_gene_descriptions(as.character(annot$ENTREZID))
        annot <- annot %>%
          mutate(
            ENTREZID    = as.character(ENTREZID),
            Description = gene_desc[ENTREZID],
            Description = ifelse(is.na(Description), "", Description)
          ) %>%
          dplyr::select(any_of(c("SYMBOL", "Description", "OlinkID", "UniProt", "ENTREZID")))
      }
    } else {
      annot <- tibble(x = all_sig_ids)
      names(annot) <- id_col
    }

    # Append per-contrast sig flag + beta/p/FDR columns (SYMBOL-deduplicated values)
    join_col <- if (use_symbols) "SYMBOL" else id_col
    for (cname in names(sig_df_list)) {
      df <- sig_df_list[[cname]]
      sig_ids_this <- sig_lists[[cname]]

      if (!is.null(df) && nrow(df) > 0) {
        id_col_vals <- if (use_symbols && "SYMBOL" %in% colnames(df)) df$SYMBOL else df[[id_col]]
        contrast_cols <- df %>%
          mutate(.join_id = id_col_vals) %>%
          filter(.join_id %in% all_sig_ids) %>%
          dplyr::select(.join_id, beta, p, FDR) %>%
          dplyr::rename(
            !!join_col                    := .join_id,
            !!paste0(cname, "_beta") := beta,
            !!paste0(cname, "_p")    := p,
            !!paste0(cname, "_FDR")  := FDR
          ) %>%
          mutate(!!paste0(cname, "_sig") := .data[[join_col]] %in% sig_ids_this)
        annot <- annot %>% left_join(contrast_cols, by = join_col)
      } else {
        annot <- annot %>%
          mutate(
            !!paste0(cname, "_beta") := NA_real_,
            !!paste0(cname, "_p")    := NA_real_,
            !!paste0(cname, "_FDR")  := NA_real_,
            !!paste0(cname, "_sig")  := FALSE
          )
      }
    }

    # Sort: features significant in more contrasts first
    sig_cols <- paste0(names(res_list), "_sig")
    valid_sig_cols <- intersect(sig_cols, colnames(annot))
    if (length(valid_sig_cols) > 0) {
      annot <- annot %>%
        mutate(n_sig_contrasts = rowSums(dplyr::select(., all_of(valid_sig_cols)), na.rm = TRUE)) %>%
        arrange(desc(n_sig_contrasts)) %>%
        dplyr::select(-n_sig_contrasts)
    }

    # Second sheet: only features significant in ALL contrasts
    if (length(valid_sig_cols) > 0) {
      annot_sig_all <- annot %>%
        filter(rowSums(dplyr::select(., all_of(valid_sig_cols)), na.rm = TRUE) == length(valid_sig_cols))
    } else {
      annot_sig_all <- annot
    }

    xlsx_file <- file.path(output_dir, paste0("VennSummary_", filename_tag, "_", beta_file_label, filename_suffix, ".xlsx"))
    write.xlsx(list("all_sig" = annot, "sig_all_contrasts" = annot_sig_all), xlsx_file, rowNames = FALSE)
    message("Saved Venn summary Excel: ", basename(xlsx_file))
  }

  invisible(p)
}

generate_sig_all_contrasts_table <- function(res_list, protein_mapping, output_file,
                                             pval_col = "FDR", pval_cutoff = 0.05,
                                             ref_contrast = names(res_list)[1]) {
  ###
  # Table image of the proteins significant (pval_col < pval_cutoff) in every contrast of res_list:
  # gene symbol, description, and beta and adjusted p-value from ref_contrast, sorted by decreasing
  # beta (beta coloured red/blue by sign). OlinkIDs are collapsed to unique SYMBOLs, keeping the
  # lowest raw p per SYMBOL, as in generate_sig_venn_diagram().
  # res_list:        named list of results data frames with OlinkID, beta, p and pval_col columns.
  # protein_mapping: olink_mapped.csv data frame (OlinkID, SYMBOL, ENTREZID).
  # output_file:     full path of the PNG to write.
  # Returns the table data frame, or NULL when no protein is significant in every contrast.
  ###
  get_sig_symbols <- function(res) {
    res %>%
      filter(!is.na(.data[[pval_col]]), .data[[pval_col]] < pval_cutoff) %>%
      left_join(protein_mapping %>% dplyr::select(OlinkID, SYMBOL) %>% distinct(), by = "OlinkID") %>%
      filter(!is.na(SYMBOL), SYMBOL != "") %>%
      group_by(SYMBOL) %>%
      arrange(p, .by_group = TRUE) %>%
      dplyr::filter(dplyr::row_number() == 1L) %>%
      ungroup()
  }
  sig_sym_list <- lapply(res_list, get_sig_symbols)
  common_symbols <- Reduce(intersect, lapply(sig_sym_list, function(d) d$SYMBOL))

  if (length(common_symbols) == 0) {
    message("No proteins significant (", pval_col, " < ", pval_cutoff, ") in all ", length(res_list),
            " contrasts: ", paste(names(res_list), collapse = ", "))
    return(invisible(NULL))
  }

  table_df <- sig_sym_list[[ref_contrast]] %>%
    filter(SYMBOL %in% common_symbols) %>%
    left_join(protein_mapping %>% dplyr::select(OlinkID, ENTREZID) %>% distinct(), by = "OlinkID") %>%
    mutate(ENTREZID = as.character(ENTREZID))

  descs <- get_gene_descriptions(table_df$ENTREZID)
  beta_col_nm <- paste0("β (", ref_contrast, ")")
  p_col_nm    <- paste0("p-adj (", ref_contrast, ")")
  table_df <- table_df %>%
    mutate(Description = ifelse(!is.na(ENTREZID) & ENTREZID %in% names(descs), descs[ENTREZID], "")) %>%
    mutate(Description = ifelse(is.na(Description), "", Description)) %>%
    transmute(
      Protein        = SYMBOL,
      Description    = Description,
      !!beta_col_nm := round(beta, 1),
      !!p_col_nm    := formatC(.data[[pval_col]], format = "e", digits = 1)
    ) %>%
    arrange(desc(.data[[beta_col_nm]]))

  # Per-cell text colour:
  beta_col_idx <- which(colnames(table_df) == beta_col_nm)
  fg_matrix <- matrix("black", nrow = nrow(table_df), ncol = ncol(table_df))
  fg_matrix[, beta_col_idx] <- ifelse(table_df[[beta_col_nm]] > 0, "#B2182B", "#2166AC")
  row_bg <- rep(c("white", "gray94"), length.out = nrow(table_df))
  fill_matrix <- matrix(row_bg, nrow = nrow(table_df), ncol = ncol(table_df))

  tbl_theme <- gridExtra::ttheme_minimal(
    base_size = 11,
    core    = list(
      bg_params = list(fill = fill_matrix, col = NA),
      fg_params = list(col = fg_matrix, hjust = 0, x = 0.05)
    ),
    colhead = list(fg_params = list(hjust = 0, x = 0.05))
  )

  tbl_grob <- gridExtra::tableGrob(table_df, rows = NULL, theme = tbl_theme)
  nat_w <- as.numeric(grid::convertWidth(tbl_grob$widths, "mm", valueOnly = TRUE))
  tbl_grob$widths <- unit(nat_w, "null")
  h <- max(2, nrow(table_df) * 0.35 + 1)
  grDevices::png(output_file, width = 8, height = h, units = "in", res = 300, bg = "white")
  grid::grid.draw(tbl_grob)
  grDevices::dev.off()
  message("Table image saved: ", basename(output_file))
  invisible(table_df)
}


shorten_volcano_labels <- function(labels, max_chars = 20, prefix = "*P", wrap_width = 110) {
  ###
  # Replace labels longer than max_chars with "*P1", "*P2", ...
  ###
  labels <- as.character(labels)
  long <- !is.na(labels) & nchar(labels) > max_chars
  if (!any(long)) return(list(labels = labels, footnote = NULL, n_lines = 0))
  codes <- paste0(prefix, seq_len(sum(long)))
  entries <- paste0(codes, ": ", labels[long])
  labels[long] <- codes
  footnote_lines <- strwrap(paste(entries, collapse = "; "), width = wrap_width)
  list(labels = labels, footnote = paste(footnote_lines, collapse = "\n"), n_lines = length(footnote_lines))
}

generate_volcano_plot <- function(data, pval_col, beta_col, contrast,
                         p_thresh=0.1, beta_thresh=0.0, output_dir="output", feature_type="Protein", font_size=20, line_width=3, tick_length=10, point_size=4, label_col=NULL, n_label_limit = 50, filename_suffix="", y_top_padding=0.1, y_max_cap=NULL, label_max_chars = volcano_label_max_chars) {
    ###
    # Generate a volcano plot for feature association analysis.
    # Parameters:
    # - data: DataFrame containing the association data
    # - pval_col: Column name for p-values
    # - beta_col: Column name for beta coefficients
    # - contrast: String for contrast name
    # - p_thresh: Threshold for p-value significance
    # - beta_thresh: Threshold for beta coefficient significance
    # - output_dir: Directory to save the plot
    # - feature_type: Type of feature being plotted (e.g., "Gene", "Protein", "Compound")
    # - font_size: Font size for plot text
    # - line_width: Line width for plot
    # - tick_length: Tick length for plot
    # - point_size: Size of points in the plot
    # - label_col: Column name for labels (e.g., "SYMBOL"). If NULL, no labels are added.
    # - n_label_limit: Maximum number of labels to display
    # - y_max_cap: Optional numeric value to cap the y-axis at for visualization
    # - label_max_chars: labels longer than this are drawn as "*M#" and written out in a footnote
    ###
    
    # Calculate -log10 p-values, with optional y-axis capping
    data <- data %>%
      mutate(
        neg_log10_p = -log10(pmax(.data[[pval_col]], .Machine$double.xmin)),
        beta_val = .data[[beta_col]]
      )
    
    if (!is.null(y_max_cap)) {
      data <- data %>%
        mutate(neg_log10_p = pmin(neg_log10_p, y_max_cap))
    }
    
    data <- data %>%
      filter(is.finite(neg_log10_p), is.finite(beta_val))
    
    if (nrow(data) == 0) {
      message("No valid data points for volcano plot")
      return(NULL)
    }

    pval_display_label <- switch(pval_col,
      "FDR"  = "p-adj",
      "padj" = "p-adj",
      pval_col
    )
    y_axis_label <- paste0("-log10(", pval_display_label, ")")

    # Create data point categories
    data <- data %>%
      mutate(
        Significance = case_when(
          .data[[pval_col]] < p_thresh & abs(beta_val) > beta_thresh & beta_val > 0 ~ "Up",
          .data[[pval_col]] < p_thresh & abs(beta_val) > beta_thresh & beta_val < 0 ~ "Down",
          TRUE ~ "Not Sig."
        ),
        Significance = factor(Significance, 
                            levels = c("Up", "Down", "Not Sig."))
      )
    
    # Count features in each category
    counts <- data %>%
      dplyr::count(Significance) %>%
      arrange(Significance)
    
    n_sig_up <- counts %>% filter(Significance == "Up") %>% pull(n) %>% sum()
    n_sig_down <- counts %>% filter(Significance == "Down") %>% pull(n) %>% sum()
    n_not_sig <- counts %>% filter(Significance == "Not Sig.") %>% pull(n) %>% sum()
    
    if (length(n_sig_up) == 0) n_sig_up <- 0
    if (length(n_sig_down) == 0) n_sig_down <- 0
    if (length(n_not_sig) == 0) n_not_sig <- 0
    
    # Define colors
    colors <- c(
      "Up" = "#B2182B",
      "Down" = "#2166AC", 
      "Not Sig." = "lightgray"
    )
    
    # Plot points by category
    title <- paste0(feature_type, " Volcano Plot - ", contrast)
    p <- ggplot(data, aes(x = beta_val, y = neg_log10_p, color = Significance)) +
      geom_point(alpha = 0.6, size = point_size) +
      scale_color_manual(values = colors, drop = FALSE) +
      scale_x_continuous(expand = expansion(mult = c(0.08, 0.18))) +
      scale_y_continuous(expand = expansion(mult = c(0.05, 0.20))) +
      
      # Add threshold lines
      geom_hline(yintercept = -log10(p_thresh), linetype = "dashed", 
                 color = "black", linewidth = line_width / 3) +
      geom_vline(xintercept = c(-beta_thresh, beta_thresh), linetype = "dashed",
                 color = "black", linewidth = line_width / 3) +
      coord_cartesian(clip = "off") +
      
      # Customize Plot: labels
      labs(
        title = title,
        x = "Beta",
        y = paste0("-log10(", pval_col, ")"),
        color = NULL
      ) +
      
      # Customize Plot: theme
      theme_bw(base_size = font_size) +
      theme(
        plot.title = element_text(hjust = 0.5, size = font_size),
        axis.title = element_text(size = font_size),
        axis.text = element_text(size = font_size),
        legend.title = element_text(size = font_size),
        legend.text = element_text(size = font_size),
        legend.position = "right",
        panel.grid.major = element_blank(),
        panel.grid.minor = element_blank(),
        panel.border = element_rect(color = "black", linewidth = line_width / 2),
        axis.ticks = element_line(linewidth = line_width / 3),
        axis.ticks.length = unit(tick_length, "pt"),
        plot.margin = margin(t = 12, r = 36, b = 12, l = 12)
      )
    
    # Add labels for top n significant points by pval_col if label_col is provided.
    # Labels longer than label_max_chars are drawn as "*M1", "*M2", ... and written out in a
    # footnote, so long names do not crowd out the other labels.
    footnote_height <- 0
    if (!is.null(label_col) && label_col %in% colnames(data)) {
      data_sig <- data %>%
        filter(Significance != "Not Sig.") %>%
        arrange(.data[[pval_col]]) %>%  # Sort by p-value
        slice_head(n = n_label_limit)     # Select top n_label_limit
      short_labels <- shorten_volcano_labels(data_sig[[label_col]], max_chars = label_max_chars)
      data_sig$label <- short_labels$labels

      if (!is.null(short_labels$footnote)) {
        p <- p + labs(caption = short_labels$footnote) +
          theme(plot.caption = element_text(hjust = 0, size = font_size * 0.55, lineheight = 1.1))
        footnote_height <- 0.35 * short_labels$n_lines
      }

      if (nrow(data_sig) > 0) {
        p <- p + ggrepel::geom_text_repel(
          data = data_sig,
          aes(label = label),
          color = "black",
          size = font_size * 0.3,
          box.padding = 0.7,
          point.padding = 0.5,
          max.overlaps = Inf,  # draw every selected label; long ones are already shortened to *M#
          force = 2,
          force_pull = 0.2,
          min.segment.length = 0,
          max.iter = 20000,
          max.time = 2,
          seed = 42,
          segment.color = "gray50",
          segment.size = 0.3,
          bg.color = "white",
          bg.r = 0.15
        )
      }
    }
    
    # Save the plot
    output_file <- file.path(output_dir, paste0(feature_type, "_Volcano_Plot_", contrast, filename_suffix,
                                                ".png"))
    
    ggsave(
      filename = output_file,
      plot = p,
      width = 12,
      height = 10 + footnote_height,
      dpi = 600
    )
    
    return(p)
}

get_gene_descriptions <- function(entrez_ids) {
  # Try to get gene descriptions from org.Hs.eg.db
  descriptions <- tryCatch({
    # Get gene names (full names/descriptions)
    gene_names <- AnnotationDbi::select(
      org.Hs.eg.db,
      keys = as.character(entrez_ids),
      columns = c("GENENAME"),
      keytype = "ENTREZID"
    )
    
    # Create a named vector for easy matching
    desc_vec <- gene_names$GENENAME
    names(desc_vec) <- gene_names$ENTREZID
    desc_vec
  }, error = function(e) {
    message("Warning: Could not fetch gene descriptions: ", e$message)
    return(NULL)
  })
  
  if (!is.null(descriptions)) {
    return(descriptions)
  } else {
    # Return empty descriptions if fetch failed
    empty_desc <- rep(NA_character_, length(entrez_ids))
    names(empty_desc) <- as.character(entrez_ids)
    return(empty_desc)
  }
}

get_msigdb_set <- function(collection, subcollection = NULL, cache_folder) {
  # Create filename
  if (is.null(subcollection)) {
    cache_file <- file.path(cache_folder, paste0("msigdb_", collection, ".rds"))
    set_name <- paste(collection)
  } else {
    safe_subname <- gsub(":", "_", subcollection)
    cache_file <- file.path(cache_folder, paste0("msigdb_", collection, "_", safe_subname, ".rds"))
    set_name <- paste(collection, subcollection, sep = "_")
  }
  
  # Check if file exists
  if (file.exists(cache_file)) {
    message("Loading ", set_name, " from cache: ", cache_file)
    msig_data <- readRDS(cache_file)
  } else {
    message("Downloading ", set_name, " from MSigDB...")
    if (is.null(subcollection)) {
      msig_data <- safe_msig(species = "Homo sapiens", collection = collection)
    } else {
      msig_data <- safe_msig(species = "Homo sapiens", collection = collection, 
                            subcollection = subcollection)
    }
    
    if (!is.null(msig_data)) {
      message("Saving ", set_name, " to cache: ", cache_file)
      saveRDS(msig_data, cache_file)
    } else {
      warning("Failed to download ", set_name)
    }
  }
  
  return(msig_data)
}

impute_numeric_mean <- function(x) {
  if (all(is.na(x))) return(x)
  x[is.na(x)] <- mean(x, na.rm = TRUE)
  x
}

impute_factor_mode <- function(x) {
  if (all(is.na(x))) return(x)
  tab <- table(x, useNA = "no")
  if (length(tab) == 0) return(x)
  x[is.na(x)] <- names(which.max(tab))
  x
}

msig_to_list <- function(df) {
  if (is.null(df) || nrow(df) == 0) return(list())
  # Handle different possible column names in msigdbr versions
  gene_col <- if ("ncbi_gene" %in% names(df)) {
    "ncbi_gene"
  } else if ("entrez_gene" %in% names(df)) {
    "entrez_gene"
  } else {
    stop("Cannot find entrez gene column in msigdbr output. Available columns: ", 
         paste(names(df), collapse = ", "))
  }
  tmp <- df %>% transmute(term = gs_name, gene = as.character(.data[[gene_col]]))
  split(tmp$gene, tmp$term)
}

normalize_pathway_name <- function(DB, Pathway) {
  x <- toupper(Pathway)
  x <- gsub("^GO[_ ]*BP[_ ]", "", x)  # remove GOBP prefix
  x <- gsub(" SIGNALING PATHWAY$", "", x)
  x <- gsub(" PATHWAY$", "", x)
  x <- gsub(" PATHWAYS$", "", x)
  x <- gsub("_", " ", x)
  x <- gsub("\\s+", " ", x)
  trimws(x)
}

normalize_pathway_name_publish <- function(DB, Pathway, drop_pathway_suffix = TRUE) {
  # Upper-case first letter and manually defined acronyms/phrases.
  # Otherwise, lower-case all letters.
  # drop_pathway_suffix: drop a trailing "SIGNALING PATHWAY" / "PATHWAY(S)" (shorter labels);
  #   FALSE keeps the full GO term name (e.g. "Cytokine-Mediated Signaling Pathway").

  # --- Edit this vector to add/remove always-uppercase terms ---
  uppercase_terms <- c("IL", "IFN", "TNF", "TGF", "VEGF", "MAPK",
                       "PI3K", "AKT", "MTOR", "JAK", "STAT",
                       "DNA", "RNA", "MAPK", "TOR")
  lowercase_terms <- c("and", "of", "in", "on", "with", "by", "for", "to", "from", "at", "as", "via")
  phrases_to_substitute <- c(
    "INTERLEUKIN 6" = "Interleukin-6",
    "INTERLEUKIN 1" = "Interleukin-1",
    "INTERLEUKIN 2" = "Interleukin-2",
    "INTERLEUKIN 10" = "Interleukin-10",
    "INTERLEUKIN 12" = "Interleukin-12",
    "INTERLEUKIN 17" = "Interleukin-17",
    "CELL CELL" = "Cell-Cell",
    "INSULIN LIKE" = "Insulin-like",
    " MEDIATED" = "-Mediated",
    "COLD INDUCED" = "Cold-Induced",
    "GRAM NEGATIVE" = "Gram-Negative",
    "GRAM POSITIVE" = "Gram-Positive",
    "ORGANISMAL LEVEL" = "Organismal-Level"
  )

  x <- toupper(Pathway)
  x <- gsub("^GO[_ ]*BP[_ ]", "", x)  # remove GOBP prefix
  x <- gsub("_", " ", x)
  if (drop_pathway_suffix) {
    x <- gsub(" SIGNALING PATHWAY$", "", x)
    x <- gsub(" PATHWAY$", "", x)
    x <- gsub(" PATHWAYS$", "", x)
  }
  x <- gsub("\\s+", " ", x)
  x <- trimws(x)
  x <- tolower(x)
  # Restore uppercase for each listed term's words (space-separated)
  pattern_upper <- paste0("\\b(", paste(uppercase_terms, collapse = "|"), ")\\b")
  x <- gsub(pattern_upper, "\\U\\1", x, perl = TRUE, ignore.case = TRUE)
  # Capitalize the first letter of each word in the result
  x <- gsub("\\b([a-z])", "\\U\\1", x, perl = TRUE)
  # Handle phrases to substitute
  for (phrase in names(phrases_to_substitute)) {
    x <- gsub(phrase, phrases_to_substitute[[phrase]], x, ignore.case = TRUE)
  }
  # Ensure lowercase for common short words (case-insensitive match after title-casing)
  pattern_lower <- paste0("\\b(", paste(lowercase_terms, collapse = "|"), ")\\b")
  x <- gsub(pattern_lower, "\\L\\1", x, perl = TRUE, ignore.case = TRUE)
  # Always capitalize the first character of the full string
  substr(x, 1, 1) <- toupper(substr(x, 1, 1))
  x
}

plot_beta_distribution <- function(reg_result, output_dir, contrast_label, filename_suffix="", feat_type="Protein") {
  # Plot distribution of beta coefficients
  p <- ggplot(reg_result, aes(x = beta)) +
    geom_histogram(bins = 30, fill = "#2166AC", color = "black") +
    theme_minimal() +
    labs(x = "\u03B2", y = paste0(feat_type, " Count"))
  
  ggsave(file.path(output_dir, paste0("Beta_Distribution_", contrast_label, filename_suffix, ".png")), p, width = 6, height = 4)
}

plot_distribution_histogram <- function(data, title, xlab, filename,
                                       text_size = 14,
                                       fill_color = "#ffffff",
                                       border_color = "#525252",
                                       width = 8,
                                       height = 6, bin_num = 100, vertical_cutoff_labels = NULL,
                                       region_colors = NULL, y_label = "Count") {
  # Create histogram plot with ggplot2
  # Remove NA values before plotting
  data <- data[!is.na(data)]

  if (length(data) == 0) {
    stop("No valid data to plot after removing NAs")
  }

  use_region_colors <- !is.null(region_colors) &&
    !is.null(vertical_cutoff_labels) &&
    nrow(vertical_cutoff_labels) >= 2

  if (use_region_colors) {
    sorted_cuts <- sort(vertical_cutoff_labels$cutoff)
    lower_cut   <- sorted_cuts[1]
    upper_cut   <- sorted_cuts[length(sorted_cuts)]

    hist_obj   <- hist(data, breaks = bin_num, plot = FALSE)
    bin_widths <- diff(hist_obj$breaks)
    bin_df <- data.frame(
      mid    = hist_obj$mids,
      count  = hist_obj$counts,
      bwidth = bin_widths,
      region = dplyr::case_when(
        hist_obj$mids < lower_cut ~ "below",
        hist_obj$mids > upper_cut ~ "above",
        TRUE                      ~ "between"
      )
    )
    bin_df$region <- factor(bin_df$region, levels = c("below", "between", "above"))

    rc <- if (!is.null(names(region_colors))) region_colors else
      c("below" = region_colors[1], "between" = region_colors[2], "above" = region_colors[3])

    p <- ggplot(bin_df, aes(x = mid, y = count, fill = region, width = bwidth)) +
      geom_col(color = border_color, alpha = 0.8) +
      scale_fill_manual(values = rc, guide = "none") +
      labs(x = xlab, y = y_label)
  } else {
    p <- ggplot(data.frame(value = data), aes(x = value)) +
      geom_histogram(bins = bin_num, fill = fill_color, color = border_color, alpha = 0.8) +
      labs(x = xlab, y = y_label)
  }

  if (max(abs(data)) >= 1e4) {
    p <- p + scale_x_continuous(labels = scales::label_number(scale_cut = scales::cut_short_scale()))
  }

  p <- p +
    theme_house(text_size) +
    theme(
      plot.title       = element_blank(),
      axis.title.x     = element_text(size = text_size, margin = margin(t = 15)),
      axis.title.y     = element_text(size = text_size, margin = margin(r = 15)),
      plot.margin      = margin(20, 20, 20, 20)
    )

  # Add dashed vertical lines for cutoffs if provided
  if (!is.null(vertical_cutoff_labels) && nrow(vertical_cutoff_labels) > 0) {
    p <- p + geom_vline(
      data = vertical_cutoff_labels,
      aes(xintercept = cutoff),
      linetype = "dashed", color = "#000000", linewidth = 1.5
    )
  }

  # Save plot (filename = NULL builds the plot without saving); return it for composite figures
  if (!is.null(filename)) {
    ggsave(filename, plot = p, width = width, height = height, dpi = 600)
    message("Plot saved: ", filename)
  }
  invisible(p)
}


plot_outcome_var_trendlines <- function(patient_meta, output_dir, filename_suffix, font_size, delta_cutoff = 2, y_range=c(5,48), outcome_var = "VO2peak", file_tag = "") {
  # Baseline -> 12m trend lines split into decline / stable / improve panels. Returns the
  # patchwork invisibly; output_dir = NULL builds it without saving (e.g. for composite figures).
  # file_tag: inserted after "_trendlines" in the file name (e.g. "_2.5" for a 2.5 cutoff version)
  # Determine trend direction per patient using delta (Baseline -> 12m only)
  # Up: delta > delta_cutoff, Static: -delta_cutoff <= delta <= delta_cutoff, Down: delta < -delta_cutoff
  trend_df <- patient_meta %>%
    dplyr::select(PTID, dplyr::starts_with(paste0(outcome_var, "_Baseline")), dplyr::starts_with(paste0(outcome_var, "_12m"))) %>%
    dplyr::mutate(
      delta = dplyr::case_when(
        !is.na(!!sym(paste0(outcome_var, "_Baseline"))) & !is.na(!!sym(paste0(outcome_var, "_12m"))) ~ !!sym(paste0(outcome_var, "_12m")) - !!sym(paste0(outcome_var, "_Baseline")),
        TRUE ~ NA_real_
      ),
      trend_group = dplyr::case_when(
        !is.na(delta) & delta < -delta_cutoff ~ "down",
        !is.na(delta) & delta >= -delta_cutoff & delta <= delta_cutoff ~ "static",
        !is.na(delta) & delta >  delta_cutoff ~ "up",
        TRUE ~ NA_character_
      )
    ) %>%
    dplyr::select(PTID, trend_group)

  # Only show Baseline and 12m (exclude 6m)
  plot_visits <- c("Baseline", "12m")

  outcome_var_long_all <- patient_meta %>%
    dplyr::select(PTID, dplyr::starts_with(paste0(outcome_var, "_Baseline")), dplyr::starts_with(paste0(outcome_var, "_12m"))) %>%
    tidyr::pivot_longer(cols = dplyr::starts_with(paste0(outcome_var, "_")), names_to = "visit", values_to = outcome_var) %>%
    mutate(visit = sub(paste0(outcome_var, "_"), "", visit)) %>%
    dplyr::filter(!is.na(!!sym(outcome_var)), visit %in% plot_visits) %>%
    mutate(visit = factor(visit, levels = plot_visits)) %>%
    dplyr::left_join(trend_df, by = "PTID")

  group_configs <- list(
    list(group = "down",   color = "#2166AC", panel_title = vo2_label(paste0("\u0394", outcome_var, " < ", -delta_cutoff))),
    list(group = "static", color = "gray",      panel_title = vo2_label(paste0("|\u0394", outcome_var, "| \u2264 ", delta_cutoff))),
    list(group = "up",     color = "indianred", panel_title = vo2_label(paste0("\u0394", outcome_var, " > ", delta_cutoff)))
  )

  plot_list <- list()
  for (i in seq_along(group_configs)) {
    cfg <- group_configs[[i]]
    outcome_var_long_subset <- outcome_var_long_all %>% dplyr::filter(trend_group == cfg$group)
    n_patients <- sum(trend_df$trend_group == cfg$group, na.rm = TRUE)

    p <- ggplot(outcome_var_long_all, aes(x = visit, y = !!sym(outcome_var))) +
      geom_line(data = outcome_var_long_subset, aes(group = PTID), color = cfg$color, alpha = 0.5, linewidth = 1.2) +
      geom_point(data = outcome_var_long_subset, alpha = 0.5, size = 3, color = "black") +
      coord_cartesian(ylim = y_range) +
      annotate("text", x = -Inf, y = Inf, label = paste0("n=", n_patients),
               hjust = -0.1, vjust = 1.5, size = font_size / ggplot2::.pt, color = "black") +
      labs(x="",
      y = if (i == 1) vo2_label(outcome_var) else NULL,
           title = cfg$panel_title) +
      theme_bw(base_size = font_size) +
      theme(
               plot.title    = element_text(size = font_size, hjust = 0.5, color = "black"),
        panel.border  = element_rect(color = "black", fill = NA, linewidth = 0.5),
        panel.grid    = element_blank(),
        axis.title    = element_text(size = font_size, color = "black"),
        axis.text     = element_text(size = font_size, color = "black"),
        axis.text.y        = if (i == 1) element_text(size = font_size, color = "black") else element_blank(),
        axis.ticks         = element_line(color = "black", linewidth = 0.5),
        axis.ticks.y       = if (i == 1) element_line(color = "black", linewidth = 0.5) else element_blank(),
        axis.ticks.length  = unit(5, "pt"),
        plot.margin        = if (i == 1) margin(5, 0, 5, 5) else if (i == length(group_configs)) margin(5, 5, 5, 0) else margin(5, 0, 5, 0)
      )

    plot_list[[i]] <- p
  }

  combined_plot <- patchwork::wrap_plots(plot_list, nrow = 1)

  if (!is.null(output_dir)) {
    dir.create(output_dir, recursive = TRUE, showWarnings = FALSE)
    ggsave(
      file.path(output_dir, paste0(outcome_var, "_trendlines", file_tag, filename_suffix, ".png")),
      combined_plot, width = 9, height = 6, dpi = 600
    )
  }
  invisible(combined_plot)
}

report_delta_outcome_var_summary <- function(patient_metadata_df, report_file, cutoff = 3.5, followup = "12m",
                                             outcome_var = "VO2peak", group_col = "TRANSPLANT_TYPE",
                                             unit_label = "mL/kg/min", cutoff_label = "1 MET") {
  ###
  # Append the distribution of change in an outcome (follow_up - Baseline) to a text report, for all
  # patients and per level of group_col: median (IQR), mean (SD), and the number and % of patients
  # (exact binomial 95% CI) whose change is below -cutoff, within +/-cutoff, or above +cutoff. 
  # Uses one row per PTID and the patients with both visits (non-missing delta column).
  ###
  delta_col <- paste0("delta_", outcome_var, "_", followup, "_Baseline")
  df <- patient_metadata_df[!duplicated(patient_metadata_df$PTID), , drop = FALSE]
  df <- df[!is.na(df[[delta_col]]), , drop = FALSE]
  fmt_n_pct <- function(k, n) {
    ci <- 100 * stats::binom.test(k, n)$conf.int
    sprintf("%d (%.1f%%; 95%% CI %.1f-%.1f%%)", k, 100 * k / n, ci[1], ci[2])
  }
  groups <- c(list(`All patients` = df), split(df, df[[group_col]]))

  append_report_line(report_file, "")
  append_report_line(report_file, paste0("--- Change in ", outcome_var, " (", followup, " - Baseline), ",
                                         cutoff_label,
                                         if (cutoff_label != paste(cutoff, unit_label)) paste0(" = ", cutoff, " ", unit_label),
                                         " ---"))
  for (g in names(groups)) {
    x <- groups[[g]][[delta_col]]
    n <- length(x)
    q <- stats::quantile(x, c(0.25, 0.75))
    append_report_line(report_file, paste0(g, " (n = ", n, " with both visits)"))
    append_report_line(report_file, sprintf("  Change, median (IQR): %.2f (%.2f to %.2f) %s", stats::median(x), q[1], q[2], unit_label))
    append_report_line(report_file, sprintf("  Change, mean (SD): %.2f (%.2f) %s", mean(x), stats::sd(x), unit_label))
    append_report_line(report_file, paste0("  Decrease > ", cutoff_label, " (< -", cutoff, "): ", fmt_n_pct(sum(x < -cutoff), n)))
    append_report_line(report_file, paste0("  Within +/-", cutoff_label, ": ", fmt_n_pct(sum(abs(x) <= cutoff), n)))
    append_report_line(report_file, paste0("  Increase > ", cutoff_label, " (> ", cutoff, "): ", fmt_n_pct(sum(x > cutoff), n)))
  }
  invisible(NULL)
}

plot_delta_outcome_var_histogram <- function(patient_metadata_df, output_dir, filename_suffix, font_size, plot_title = "", cutoff_labels = data.frame(cutoff = c(-2,2)), outcome_var = "VO2peak", deltas = c("6m", "12m")) {
  # Generate delta (change-in-outcome) histogram
  if (!is.null(output_dir)) dir.create(output_dir, recursive = TRUE, showWarnings = FALSE)
  plots <- list()

  delta_configs <- list(
    list(col = paste0("delta_", outcome_var, "_6m_Baseline"),  label = "6m - Baseline",  file_tag = "_delta_6m", border_color = "#000000"),
    list(col = paste0("delta_", outcome_var, "_12m_Baseline"), label = "12m - Baseline", file_tag = "_delta_12m", border_color = "#000000")
  )
  delta_configs <- Filter(function(cfg) sub("^_delta_", "", cfg$file_tag) %in% deltas, delta_configs)

  for (cfg in delta_configs) {
    vals <- patient_metadata_df[[cfg$col]]
    if (is.null(vals) || all(is.na(vals))) next

    # Bin edges so every bar lies on one side of each
    # dashed line (bars are coloured by bin).
    cut_val <- max(abs(cutoff_labels$cutoff))
    bin_w   <- cut_val / max(1, round(cut_val / 2))
    v       <- vals[!is.na(vals)]
    lo      <- -cut_val - bin_w * max(0, ceiling((-cut_val - min(v)) / bin_w))
    hi      <-  cut_val + bin_w * max(0, ceiling((max(v) - cut_val) / bin_w))
    hist_breaks <- seq(lo, hi, by = bin_w)

    plots[[cfg$file_tag]] <- plot_distribution_histogram(
      data         = vals,
      title        = plot_title,
      xlab         = vo2_label(paste0("\u0394", outcome_var, " (", cfg$label, ")")),
      filename     = if (is.null(output_dir)) NULL else
                       file.path(output_dir, paste0("delta_", tolower(outcome_var), cfg$file_tag, filename_suffix, ".png")),
      text_size    = font_size,
      bin_num = hist_breaks,   # passed to hist(breaks = ...)
      vertical_cutoff_labels = cutoff_labels,
      region_colors = c("below" = "#2166AC", "between" = "gray", "above" = "indianred"),
      width = 6,
      height = 6,
      y_label = "Number of Patients"
    )
  }
  invisible(plots)
}

prepare_gsea_plot_df <- function(gsea_sig, label, max_num_pathways = 20, select_pathways = NULL,
                                 padj_cutoff = 0.1) {
  # Select GSEA rows (for the GSEA GO:BP bar plots (plot_gsea_combined) and dot plots
  # (plot_gsea_dotplot)), so both figures of a contrast always show the same pathways.
  # padj_cutoff:     only pathways with adjusted p < padj_cutoff are kept.
  # select_pathways: keep only these pathways (all that pass padj_cutoff) instead of the top
  #   max_num_pathways. Given as MSigDB names (GOBP_..._SIGNALING_PATHWAY), full names, or names
  #   already cleaned by normalize_pathway_name(); matched through normalize_pathway_name().
  #   Rows are then labelled with the full GO term name. Selected pathways that are missing or
  #   fail padj_cutoff are reported and left out.
  if (is.null(gsea_sig) || nrow(gsea_sig) == 0) return(NULL)

  # Handle both 'padj' (from fgsea) and 'FDR' column names
  fdr_col <- if ("padj" %in% names(gsea_sig)) "padj" else if ("FDR" %in% names(gsea_sig)) "FDR" else NULL
  pval_col <- if ("pval" %in% names(gsea_sig)) "pval" else if ("PValue" %in% names(gsea_sig)) "PValue" else NULL
  pathway_col <- if ("pathway" %in% names(gsea_sig)) "pathway" else if ("Pathway" %in% names(gsea_sig)) "Pathway" else NULL
  nes_col <- if ("NES" %in% names(gsea_sig)) "NES" else if ("Stat" %in% names(gsea_sig)) "Stat" else NULL
  size_col <- if ("size" %in% names(gsea_sig)) "size" else if ("Size" %in% names(gsea_sig)) "Size" else NULL

  if (is.null(fdr_col) || is.null(pval_col) || is.null(pathway_col) || is.null(nes_col)) {
    message("  [GSEA GOBP] Missing required columns for ", label)
    return(NULL)
  }
  
  # Filter by FDR < padj_cutoff first
  df_filtered <- gsea_sig %>%
    filter(!is.na(.data[[fdr_col]]), .data[[fdr_col]] < padj_cutoff)

  # Check if any pathways pass FDR threshold
  if (nrow(df_filtered) == 0) {
    message("  [GSEA GOBP] No pathways with FDR < ", padj_cutoff, " for ", label)
    return(NULL)
  }

  # Bar/dot labels: publication-style names, or for selected pathways the full GO term name
  if (!is.null(select_pathways)) {
    path_key <- function(x) unname(vapply(gsub("_", " ", x), function(y) normalize_pathway_name("GOBP", y), character(1)))
    sel_key   <- path_key(select_pathways)
    sel_label <- setNames(normalize_pathway_name_publish("GOBP", gsub("_", " ", select_pathways), drop_pathway_suffix = FALSE),
                          sel_key)
    all_keys  <- path_key(gsea_sig[[pathway_col]])
    sig_keys  <- path_key(df_filtered[[pathway_col]])
    missing_sel <- select_pathways[!sel_key %in% all_keys]
    not_sig_sel <- select_pathways[sel_key %in% all_keys & !sel_key %in% sig_keys]
    if (length(missing_sel) > 0) message("  [GSEA GOBP] Selected pathways not in results for ", label, ": ",
                                         paste(missing_sel, collapse = ", "))
    if (length(not_sig_sel) > 0) message("  [GSEA GOBP] Selected pathways with FDR >= ", padj_cutoff, " left out for ",
                                         label, ": ", paste(not_sig_sel, collapse = ", "))
    df_filtered <- df_filtered[sig_keys %in% sel_key, , drop = FALSE]
    if (nrow(df_filtered) == 0) {
      message("  [GSEA GOBP] No selected pathways found in results for ", label)
      return(NULL)
    }
    bar_labels <- unname(sel_label[path_key(df_filtered[[pathway_col]])])
  } else {
    bar_labels <- normalize_pathway_name_publish("GOBP", df_filtered[[pathway_col]])
  }

  df <- df_filtered %>%
    mutate(
      PathwayClean = bar_labels,
      GOBP_Group   = assign_gobp_group(PathwayClean),
      NES          = as.numeric(.data[[nes_col]]),
      PValue       = .data[[pval_col]],
      FDR          = .data[[fdr_col]],
      Size         = if (is.null(size_col)) NA_real_ else as.numeric(.data[[size_col]])
    ) %>%
    filter(!is.na(GOBP_Group), !is.na(NES), is.finite(NES)) %>%  # Filter out missing/invalid values
    group_by(PathwayClean) %>%
    summarise(
      NES        = NES[which.min(PValue)],
      Size       = Size[which.min(PValue)],
      PValue     = min(PValue, na.rm = TRUE),
      FDR        = min(FDR, na.rm = TRUE),
      GOBP_Group = dplyr::first(GOBP_Group),
      .groups = "drop"
    ) %>%
    filter(is.finite(PValue), is.finite(NES)) %>%  # Remove any Inf/NA values from aggregation
    arrange(PValue)

  if (nrow(df) == 0) {
    message("  [GSEA GOBP] No pathways remain after GOBP group/NES filtering for ", label)
    return(NULL)
  }

  if (is.null(select_pathways)) {
    df <- df %>% slice_head(n = max_num_pathways) # Limit to top max_num_pathways # of pathways
  }
  
  df$PathwayClean <- factor(df$PathwayClean,
                            levels = df$PathwayClean[order(df$NES)])
  df
}

plot_gsea_combined <- function(gsea_sig, outdir, label, font_size=20, max_num_pathways=20, filename_suffix="",
                               select_pathways=NULL, padj_cutoff=0.1) {
  # Generate GSEA GO:BP bar plot (NES per pathway, coloured by GO:BP category).

  # Row selection (padj_cutoff, select_pathways, max_num_pathways): see prepare_gsea_plot_df().
  df <- prepare_gsea_plot_df(gsea_sig, label, max_num_pathways = max_num_pathways,
                             select_pathways = select_pathways, padj_cutoff = padj_cutoff)
  if (is.null(df)) return(NULL)

  # dynamic plot height — allow as short as 3in for few pathways
  n_paths <- nrow(df)
  plot_height <- max(3, min(24, n_paths * 0.65))
  
  # Plot GSEA bar plot
  p <- ggplot(df,
              aes(x = PathwayClean, y = NES, fill = GOBP_Group)) +
    geom_col(width = 0.55) +
    coord_flip(expand = FALSE, clip = "off") +
    scale_fill_manual(values = gobp_palette, drop = FALSE) +
    scale_y_continuous(breaks = function(x) { b <- pretty(x, n = 5); b[b == floor(b)] }) +
    
    theme_bw(base_size = font_size) +
    theme(
      plot.margin  = margin(15, 20, 15, 40),
      axis.text.y  = element_text(size = font_size, color="black"),
      axis.text.x  = element_text(size = font_size, color="black"),
      legend.text  = element_text(size = font_size, color="black"),
      panel.grid.major = element_blank(),
      panel.grid.minor = element_blank()
    ) +
    
    scale_x_discrete(
      labels = function(x) stringr::str_wrap(x, width = 60)
    ) +
    
    labs(
      x     = NULL,
      y     = "NES",
      fill  = "GO:BP Category"
    )
  
  # Calculate plot width
  effective_label_length <- min(max(nchar(as.character(df$PathwayClean)), na.rm = TRUE), 60)
  label_area_width <- effective_label_length * (font_size / 72) * 0.6  # char width ≈ 0.6× font height
  # Handle wide legend
  legend_area_width <- max(nchar(as.character(df$GOBP_Group)), nchar("GO:BP Category")) * (font_size / 72) * 0.6 + 1
  panel_area_width <- 4  # fixed inches for bars and the NES axis
  plot_width <- max(14, min(30, label_area_width + panel_area_width + legend_area_width))

  ggsave(
    filename = file.path(outdir, paste0("GSEA_GOBP_Grouped_", label, "_FDRadj", filename_suffix, ".png")),
    plot     = p,
    width    = plot_width,
    height   = plot_height,
    dpi = 600
  )
}

gsea_gobp_csv_file <- function(enrichment_dir, contrast, filename_suffix = "") {
  # Generate raw fgsea GO:BP table written by the proteomics enrichment scripts:
  # <enrichment folder>/<contrast>/GSEA_GOBP_<contrast><filename_suffix>.csv
  file.path(enrichment_dir, contrast, paste0("GSEA_GOBP_", contrast, filename_suffix, ".csv"))
}

attach_gsea_set_size <- function(gsea_sig, gsea_csv) {
  # Add the gene set size (fgsea 'size': members of the gene set present in the ranked protein
  # list) to GSEA results, e.g. results taken from the Summary_Pathways workbooks by
  # extract_gsea_enrich(). gsea_csv: the raw fgsea table (see gsea_gobp_csv_file()).
  # Pathways are matched through normalize_pathway_name() after replacing underscores, so raw
  # MSigDB names (GOBP_X_SIGNALING_PATHWAY) and already-cleaned names (X) both match.
  if (is.null(gsea_sig) || nrow(gsea_sig) == 0 || any(c("size", "Size") %in% names(gsea_sig))) return(gsea_sig)
  if (is.null(gsea_csv) || !file.exists(gsea_csv)) {
    message("  [GSEA GOBP] Gene set size file not found: ", if (is.null(gsea_csv)) "none given" else gsea_csv)
    return(gsea_sig)
  }
  raw <- read.csv(gsea_csv, check.names = FALSE)
  if (!all(c("pathway", "size") %in% names(raw))) {
    message("  [GSEA GOBP] No pathway/size columns in ", gsea_csv)
    return(gsea_sig)
  }
  path_key <- function(x) normalize_pathway_name("GOBP", gsub("_", " ", x))
  pathway_col <- if ("pathway" %in% names(gsea_sig)) "pathway" else "Pathway"
  sizes <- data.frame(.key = path_key(raw$pathway), size = as.numeric(raw$size)) %>%
    distinct(.key, .keep_all = TRUE)
  gsea_sig %>%
    mutate(.key = path_key(.data[[pathway_col]])) %>%
    left_join(sizes, by = ".key") %>%
    dplyr::select(-.key)
}

plot_gsea_dotplot <- function(gsea_sig, outdir, label, gsea_csv = NULL, font_size = 7, width = 3.5,
                              max_num_pathways = 20, filename_suffix = "", select_pathways = NULL,
                              padj_cutoff = 0.1, color_by = c("padj", "pval"), log_p_cap = 4,
                              size_limits = c(5, 500), size_breaks = c(5, 50, 200, 500),
                              size_range = c(1.5, 4.2), legend_position = c("bottom", "right")) {
  # Generate GSEA GO:BP dot plot. x = NES, one row per pathway, rows
  # grouped into GO:BP category panels labelled on the left with a bracket spanning each category's
  # rows (assign_gobp_group(), ordered as in config.R gobp_palette), dot colour = -log10 p-value,
  # dot size = gene set size.
  # font_size / width: text size (pt; one size for all text) and figure width (in). The height
  #   follows from the number of rows. Legends sit below the panel to leave the width for labels.
  # Colour and size scales are fixed so dot plots can be compared with each other:
  #   log_p_cap:   colour runs from white at p = 1 (-log10 p = 0) to muted red at -log10 p = log_p_cap;
  #                smaller p-values are drawn in the cap colour (legend label ">=cap").
  #   size_limits: gene set sizes mapped to dot area (fgsea minSize/maxSize: 5 and 500);
  #   size_range:  dot sizes (ggplot size units) at the two size_limits; dot area is linear in between;
  #   size_breaks: legend markers, including the 5-gene minimum for reference.
  # legend_position: "bottom" (legends side by side under the panel) or "right" (a thin vertical
  #   column on the right: vertical colour bar above a one-column size legend, titles on two lines),
  #   used for the manuscript figures. width is the figure without the right-hand legend column;
  #   that column is measured and added, so the panel keeps the same width in both layouts.
  # gsea_csv: raw fgsea table supplying gene set sizes when gsea_sig has no size column
  #   (gsea_gobp_csv_file()). Without sizes all dots are drawn the same size.
  # color_by: "padj" (adjusted p-value, the default, as rows are selected by padj_cutoff) or "pval".
  color_by <- match.arg(color_by)
  legend_position <- match.arg(legend_position)
  legend_right <- legend_position == "right"
  gsea_sig <- attach_gsea_set_size(gsea_sig, gsea_csv)
  df <- prepare_gsea_plot_df(gsea_sig, label, max_num_pathways = max_num_pathways,
                             select_pathways = select_pathways, padj_cutoff = padj_cutoff)
  if (is.null(df)) return(NULL)
  ensure_dir(outdir)

  # Category panels top to bottom in gobp_palette order; within a panel, highest NES at the top
  group_levels <- c(intersect(names(gobp_palette), unique(df$GOBP_Group)),
                    setdiff(sort(unique(df$GOBP_Group)), names(gobp_palette)))
  df <- df %>%
    mutate(GOBP_Group = factor(GOBP_Group, levels = group_levels),
           LogP       = -log10(if (color_by == "padj") FDR else PValue)) %>%
    arrange(GOBP_Group, NES)
  df$PathwayClean <- factor(as.character(df$PathwayClean), levels = unique(as.character(df$PathwayClean)))

  color_title <- if (color_by == "padj") quote(-log[10] * "(adj. p)") else quote(-log[10] * "(p)")
  # Legend
  if (legend_right) color_title <- paste0("\u2212log\u2081\u2080\n", if (color_by == "padj") "(adj. p)" else "(p)")
  has_size <- any(!is.na(df$Size))
  if (!has_size) message("  [GSEA GOBP] No gene set sizes for ", label, "; dots drawn at a fixed size")
  if (any(df$Size < size_limits[1] | df$Size > size_limits[2], na.rm = TRUE)) {
    message("  [GSEA GOBP] Gene set sizes outside ", size_limits[1], "-", size_limits[2], " for ", label,
            "; drawn at the nearest limit")
  }
  df$Size <- pmin(pmax(df$Size, size_limits[1]), size_limits[2])
  color_breaks <- seq_len(floor(log_p_cap))
  color_labels <- ifelse(color_breaks == log_p_cap, paste0("\u2265", color_breaks), color_breaks)
  label_wrap <- 30  # wrap long labels
  group_wrap <- 16  
  # Two-line wrap at the space that best balances the lines. Rows within a panel are evenly spaced,
  # so a three-line label would run into its neighbours.
  wrap2 <- function(x, w) vapply(x, function(s) {
    sp <- gregexpr(" ", s, fixed = TRUE)[[1]]
    if (nchar(s) <= w || sp[1] < 0) return(s)
    k <- sp[which.min(pmax(sp - 1, nchar(s) - sp))]
    paste0(substr(s, 1, k - 1), "\n", substr(s, k + 1, nchar(s)))
  }, character(1), USE.NAMES = FALSE)
  line_w     <- 0.3

  p <- ggplot(df, aes(x = NES, y = PathwayClean)) +
    geom_vline(xintercept = 0, linetype = "dashed", colour = "grey40", linewidth = line_w) +
    (if (has_size) {
      geom_point(aes(size = Size, fill = LogP), shape = 21, colour = "black", stroke = 0.25)
    } else {
      geom_point(aes(fill = LogP), size = 2.5, shape = 21, colour = "black", stroke = 0.25)
    }) +
    scale_fill_gradient(name = color_title, low = "white", high = "#C0392B",
                        limits = c(0, log_p_cap), oob = scales::squish,
                        breaks = color_breaks, labels = color_labels,
                        guide = if (legend_right) {
                          guide_colourbar(order = 1, title.position = "top",
                                          barwidth = grid::unit(0.09, "in"), barheight = grid::unit(0.9, "in"),
                                          frame.colour = "black", frame.linewidth = line_w,
                                          ticks.colour = "black", ticks.linewidth = line_w,
                                          theme = theme(legend.text = element_text(
                                                          margin = margin(0, 0, 0, font_size * 0.5)),
                                                        legend.title = element_text(
                                                          margin = margin(0, 0, font_size * 0.9, 0))))
                        } else {
                          guide_colourbar(order = 1, title.position = "top",
                                          barwidth = grid::unit(0.9, "in"), barheight = grid::unit(0.09, "in"),
                                          frame.colour = "black", frame.linewidth = line_w,
                                          ticks.colour = "black", ticks.linewidth = line_w,
                                          theme = theme(legend.text = element_text(
                                            margin = margin(font_size * 0.8, 0, 0, 0))))
                        }) +
    scale_y_discrete(labels = function(x) wrap2(x, label_wrap)) +
    scale_x_continuous(breaks = function(x) { b <- pretty(x, n = 4); b[b == floor(b)] },
                       minor_breaks = function(x) seq(floor(x[1] * 2) / 2, ceiling(x[2] * 2) / 2, by = 0.5),
                       expand = expansion(mult = 0.06)) +
    expand_limits(x = 0) +
    facet_grid(GOBP_Group ~ ., scales = "free_y", space = "free_y", switch = "y",
               labeller = labeller(GOBP_Group = label_wrap_gen(width = group_wrap))) +
    labs(x = "NES", y = NULL) +
    theme_house(base_size = font_size) +
    theme(
      strip.placement    = "outside",
      # Draw group brackets
      strip.background   = element_blank(),
      strip.text.y.left  = element_text(angle = 0, hjust = 1, size = font_size, colour = "black",
                                        lineheight = 0.9, margin = margin(0, font_size * 1.1, 0, 0)),
      strip.switch.pad.grid = grid::unit(1, "pt"),
      axis.text.y        = element_text(lineheight = 0.9),
      panel.border       = element_rect(colour = "black", fill = NA, linewidth = line_w),
      axis.ticks         = element_line(colour = "black", linewidth = line_w),
      axis.ticks.length  = grid::unit(2, "pt"),
      panel.grid.major   = element_line(colour = "grey88", linewidth = line_w * 0.6),
      panel.grid.minor.x = element_line(colour = "grey94", linewidth = line_w * 0.5),
      panel.grid.minor.y = element_blank(),
      panel.spacing.y    = grid::unit(3, "pt"),
      legend.position    = "bottom",
      legend.box         = "horizontal",
      legend.box.just    = "bottom",
      legend.location    = "plot",
      legend.spacing.x   = grid::unit(10, "pt"),
      legend.margin      = margin(0, 0, 0, 0),
      legend.box.margin  = margin(2, 0, 0, 0),
      legend.key         = element_blank(),
      legend.key.size    = grid::unit(0.14, "in"),
      legend.key.spacing.x = grid::unit(1, "pt"),
      legend.title       = element_text(size = font_size, colour = "black", margin = margin(0, 0, 2, 0)),
      legend.text        = element_text(size = font_size, colour = "black", margin = margin(0, 0, 0, 1)),
      plot.margin        = margin(4, 6, 3, 2)
    )
  if (legend_right) {
    p <- p + theme(
      legend.position    = "right",
      legend.box         = "vertical",
      legend.box.just    = "left",
      legend.justification = "center",
      legend.spacing.y   = grid::unit(8, "pt"),
      legend.box.margin  = margin(0, 0, 0, 3),
      legend.key.spacing.y = grid::unit(1, "pt")
    )
  }
  if (has_size) {
    p <- p + scale_size(name = if (legend_right) "Gene set\nsize" else "Gene set size",
                        limits = size_limits, range = size_range, breaks = size_breaks,
                        guide = guide_legend(order = 2, title.position = "top",
                                             nrow = if (legend_right) NULL else 1,
                                             ncol = if (legend_right) 1 else NULL,
                                             override.aes = list(fill = "grey70")))
  }

  # Size panels by the number of rows
  wrap_lines   <- function(x, w) lengths(strsplit(stringr::str_wrap(x, w), "\n"))
  group_rows   <- vapply(group_levels, function(g) {
    labs_g <- as.character(df$PathwayClean[df$GOBP_Group == g])
    sum(1 + 0.7 * grepl("\n", wrap2(labs_g, label_wrap), fixed = TRUE))
  }, numeric(1))
  strip_rows   <- 0.6 * wrap_lines(group_levels, group_wrap) + 0.3
  panel_units  <- pmax(group_rows, strip_rows)

  tmp_png <- tempfile(fileext = ".png")
  grDevices::png(tmp_png, width = width, height = 5, units = "in", res = 600)
  showtext::showtext_begin()

  tryCatch({
    g <- ggplotGrob(p)
    panel_rows <- sort(unique(g$layout$t[grepl("^panel", g$layout$name)]))
    fixed_in   <- sum(grid::convertHeight(g$heights[-panel_rows], "in", valueOnly = TRUE))
    legend_in  <- 0
    legend_h_in <- 0
    if (legend_right) {
      gb <- g$layout[g$layout$name == "guide-box-right", ]
      if (nrow(gb) == 1) {
        legend_in <- sum(grid::convertWidth(g$widths[gb$l:(gb$l + 1)], "in", valueOnly = TRUE))
        # Natural height of the stacked legends, so a short plot can be made tall enough for them
        legend_h_in <- grid::convertHeight(grid::grobHeight(g$grobs[[which(g$layout$name == "guide-box-right")]]),
                                           "in", valueOnly = TRUE)
      }
    }
  }, finally = { grDevices::dev.off(); unlink(tmp_png) })
  if (length(panel_rows) == length(panel_units)) g$heights[panel_rows] <- grid::unit(panel_units, "null")

  # Category brackets: a "[" at the right edge of each left strip, spanning its panel's rows, with
  # the ticks pointing at the pathway labels (black, like the rest of the figure's lines)
  tick_len <- grid::unit(font_size * 0.35, "pt")
  edge_gap <- grid::unit(font_size * 0.25, "pt")
  inset    <- grid::unit(font_size * 0.15, "pt")
  x_tick   <- grid::unit(1, "npc") - edge_gap
  x_line   <- x_tick - tick_len
  bracket  <- grid::polylineGrob(
    x  = grid::unit.c(x_tick, x_line, x_line, x_tick),
    y  = grid::unit.c(grid::unit(1, "npc") - inset, grid::unit(1, "npc") - inset, inset, inset),
    gp = grid::gpar(col = "black", lwd = 0.8, lineend = "square", linejoin = "mitre"))
  for (i in grep("^strip-l", g$layout$name)) g$grobs[[i]] <- grid::grobTree(g$grobs[[i]], bracket)

  row_in     <- 0.19 * font_size / 7
  plot_height <- fixed_in + sum(panel_units) * row_in
  plot_height <- max(plot_height, legend_h_in + 0.1)

  ggsave(
    filename = file.path(outdir, paste0("GSEA_GOBP_Dot_Plot_", label, "_FDRadj", filename_suffix, ".png")),
    plot     = patchwork::wrap_elements(full = g) + theme(plot.margin = margin(0, 0, 0, 0)),
    width    = width + legend_in,
    height   = plot_height,
    dpi      = 600
  )
  invisible(p)
}

resolve_timepoint_labels <- function(timepoints, timepoint_labels = NULL) {
  # Map time series heatmap contrast names to display labels
  if (is.null(timepoint_labels)) return(timepoints)
  ifelse(timepoints %in% names(timepoint_labels),
         unname(timepoint_labels[timepoints]),
         timepoints)
}

sig_marker_metric <- function(col) {
  # Classify a significance column as adjusted ("padj") or raw ("pval"), to pick the heatmap
  # marker symbol from config.R sig_marker_shapes.
  if (!is.null(col) && length(col) == 1 && !is.na(col) && col %in% c("FDR", "padj", "p-adj", "adj.P.Val")) "padj" else "pval"
}

plot_protein_time_series_heatmap <- function(results_list,
                                      proteins,
                                      timepoints,
                                      outputdir,
                                      filename = "Protein_Time_Series_Heatmap.png", font_size=20, filename_suffix="", sig_cutoff = 0.05, metric_col = "beta", pval_col = NULL, sort_type = "hierarchical clustering", timepoint_labels = NULL,
                                      legend_title = NULL, color_limits = NULL, padj_overlay_col = NULL) {
  # Generate protein-level time series heatmap

  # results_list: list of data frames per timepoint contrast
  # Use columns SYMBOL and beta (or value given by metric_col)
  # legend_title: fill legend title; NULL keeps the default (beta symbol or metric_col)
  # color_limits: fixed fill scale limits (e.g. c(-1, 1) for correlations); NULL scales to the data
  # padj_overlay_col: adjusted p-value column (e.g. "FDR") whose markers are drawn on top of
  #   raw-p markers, so a raw-p heatmap also shows p-adj; NULL draws a single marker type

  # x-axis tick labels (e.g. "Baseline", "6m", "12m" or "6m-Baseline", "12m-Baseline")
  timepoint_display <- resolve_timepoint_labels(timepoints, timepoint_labels)

  # Check for timepoints as contrasts in results_list
  missing_timepoints <- setdiff(timepoints, names(results_list))
  if (length(missing_timepoints) > 0) {
    message("Warning: Missing timepoints in results_list: ", paste(missing_timepoints, collapse = ", "))
  }

  # Check for specified proteins in each results_list dataframe
  all_missing_proteins <- c()
  for (tp in timepoints) {
    if (!tp %in% names(results_list)) {
      message("Warning: Timepoint contrast '", tp, "' not found in results_list.")
      next
    }
    df <- results_list[[tp]]
    missing_proteins <- setdiff(proteins, df$SYMBOL)
    all_missing_proteins <- union(all_missing_proteins, missing_proteins)
    if (length(missing_proteins) > 0) {
      message("Warning: Missing proteins for timepoint '", tp, "': ", paste(missing_proteins, collapse = ", "))
    }
  }

  # Remove proteins missing in all timepoints
  proteins <- setdiff(proteins, all_missing_proteins)
  
  if (length(proteins) == 0) {
    message("Error: No valid proteins found across timepoints.")
    return(NULL)
  }
  
  get_sig_col <- function(df, preferred_col = NULL) {
    if (!is.null(preferred_col) && preferred_col %in% names(df)) return(preferred_col)
    candidates <- c("FDR", "padj", "p")
    found <- candidates[candidates %in% names(df)]
    if (length(found) == 0) return(NA_character_)
    found[1]
  }

  # Extract metric values and significance values for each protein at each timepoint
  metric_matrix <- matrix(NA, nrow = length(proteins), ncol = length(timepoints),
                        dimnames = list(proteins, timepoints))
  sig_matrix <- matrix(NA_real_, nrow = length(proteins), ncol = length(timepoints),
                       dimnames = list(proteins, timepoints))
  adj_overlay_matrix <- sig_matrix
  used_sig_cols <- character(0)  # significance column actually used, for the marker symbol and legend

  for (tp in timepoints) {
    if (!tp %in% names(results_list)) next

    df <- results_list[[tp]]
    sig_col <- get_sig_col(df, preferred_col = pval_col)
    if (is.na(sig_col)) {
      message("Warning: No significance column found for timepoint '", tp, "'. Expected one of: FDR, padj, p")
    } else {
      used_sig_cols <- union(used_sig_cols, sig_col)
    }

    for (protein in proteins) {
      protein_data <- df %>% filter(SYMBOL == protein)
      if (nrow(protein_data) > 0) {
        metric_matrix[protein, tp] <- protein_data[[metric_col]][1]
        if (!is.na(sig_col)) {
          sig_matrix[protein, tp] <- as.numeric(protein_data[[sig_col]][1])
        }
        if (!is.null(padj_overlay_col) && padj_overlay_col %in% names(protein_data)) {
          adj_overlay_matrix[protein, tp] <- as.numeric(protein_data[[padj_overlay_col]][1])
        }
      }
    }
  }
  
  # Remove proteins with all NA values
  valid_rows <- rowSums(!is.na(metric_matrix)) > 0
  if (sum(valid_rows) == 0) {
    message("Error: No proteins with valid ", metric_col, " values.")
    return(NULL)
  }
  metric_matrix <- metric_matrix[valid_rows, , drop = FALSE]
  sig_matrix <- sig_matrix[valid_rows, , drop = FALSE]
  adj_overlay_matrix <- adj_overlay_matrix[valid_rows, , drop = FALSE]

  if (sort_type == "hierarchical clustering") {
    # Order proteins by hierarchical clustering across selected timepoints
    if (nrow(metric_matrix) > 1) {
      metric_for_clustering <- metric_matrix
      for (j in seq_len(ncol(metric_for_clustering))) {
        col_vals <- metric_for_clustering[, j]
        col_mean <- mean(col_vals, na.rm = TRUE)
        if (!is.finite(col_mean)) {
          col_mean <- 0
        }
        col_vals[is.na(col_vals)] <- col_mean
        metric_for_clustering[, j] <- col_vals
      }

      protein_order <- hclust(dist(metric_for_clustering), method = "complete")$order
    } else {
      protein_order <- 1
    }
  # else if sort_type is a timepoint, order by lowest to highest NES for that timepoint
  } else if (sort_type %in% timepoints) {
    if (nrow(metric_matrix) > 1) {
      protein_order <- order(metric_matrix[, sort_type], decreasing = TRUE, na.last = TRUE)
    } else {
      protein_order <- 1
    }
  } else if (sort_type == "input") {
    # Preserve the order of the proteins argument as supplied
    protein_order <- seq_len(nrow(metric_matrix))
  } else {
    stop("Warning: Invalid sort_type '", sort_type, "' for time series heatmap.")
  }

  metric_matrix <- metric_matrix[protein_order, , drop = FALSE]
  sig_matrix <- sig_matrix[protein_order, , drop = FALSE]
  adj_overlay_matrix <- adj_overlay_matrix[protein_order, , drop = FALSE]
  proteins_ordered <- rownames(metric_matrix)
  
  # Convert to long format for ggplot
  heatmap_df <- as.data.frame(metric_matrix) %>%
    tibble::rownames_to_column("Protein") %>%
    tidyr::pivot_longer(cols = -Protein, names_to = "Timepoint", values_to = metric_col) %>%
    mutate(Timepoint = factor(Timepoint, levels = timepoints, labels = timepoint_display),
           Protein = factor(Protein, levels = rev(proteins_ordered)))

  sig_df <- as.data.frame(sig_matrix) %>%
    tibble::rownames_to_column("Protein") %>%
    tidyr::pivot_longer(cols = -Protein, names_to = "Timepoint", values_to = "SigVal") %>%
    mutate(
      Timepoint = factor(Timepoint, levels = timepoints, labels = timepoint_display),
      Protein = factor(Protein, levels = rev(proteins_ordered))
    )

  adj_overlay_df <- as.data.frame(adj_overlay_matrix) %>%
    tibble::rownames_to_column("Protein") %>%
    tidyr::pivot_longer(cols = -Protein, names_to = "Timepoint", values_to = "AdjSigVal") %>%
    mutate(
      Timepoint = factor(Timepoint, levels = timepoints, labels = timepoint_display),
      Protein = factor(Protein, levels = rev(proteins_ordered))
    )

  heatmap_df <- heatmap_df %>%
    left_join(sig_df, by = c("Protein", "Timepoint")) %>%
    left_join(adj_overlay_df, by = c("Protein", "Timepoint")) %>%
    mutate(
      Significant    = if (is.null(sig_cutoff)) FALSE else (!is.na(SigVal) & SigVal < sig_cutoff),
      SignificantAdj = if (is.null(sig_cutoff) || is.null(padj_overlay_col)) FALSE else
        (!is.na(AdjSigVal) & AdjSigVal < sig_cutoff)
    )

  # Create heatmap
  # Legend label and marker symbol follow the column actually used (adjusted vs raw p-value)
  sig_metric <- sig_marker_metric(if (length(used_sig_cols) > 0) used_sig_cols[1] else pval_col)
  sig_col_display <- if (sig_metric == "padj") "p-adj" else "p"
  sig_dot_label <- paste0(sig_col_display, " < ", sig_cutoff)
  # Overlay only applies to a raw-p heatmap; p-adj markers are drawn on top of raw-p markers
  # and both symbols are always listed in the legend
  overlay_padj <- !is.null(padj_overlay_col) && sig_metric == "pval"
  adj_dot_label <- paste0("p-adj < ", sig_cutoff)
  marker_labels <- if (overlay_padj) c(sig_dot_label, adj_dot_label) else sig_dot_label
  marker_shapes <- if (overlay_padj) {
    c(sig_marker_shapes[[sig_metric]], sig_marker_shapes[["padj"]])
  } else {
    sig_marker_shapes[[sig_metric]]
  }
  marker_df <- bind_rows(
    subset(heatmap_df, Significant) %>% mutate(marker = sig_dot_label),
    if (overlay_padj) subset(heatmap_df, SignificantAdj) %>% mutate(marker = adj_dot_label)
  )
  if (nrow(marker_df) > 0) marker_df$marker <- factor(marker_df$marker, levels = marker_labels)

  p <- ggplot(heatmap_df, aes(x = Timepoint, y = Protein, fill = !!sym(metric_col))) +
    geom_tile(color = "white", linewidth = 0.5) +
     scale_fill_gradient2(
      low = "#2166AC",
      mid = "white",
      high = "#B2182B",
      midpoint = 0,
      na.value = "gray80",
      limits = color_limits,
      name = if (!is.null(legend_title)) legend_title else if (metric_col == "beta") "\u03b2" else metric_col
    ) +
    theme_minimal(base_size = font_size) +
    theme(
      axis.text.x = element_text(angle = 45, hjust = 1, size = font_size, color = "black"),
      axis.text.y = element_text(size = font_size, color = "black"),
      axis.title = element_blank(),
      panel.grid = element_blank(),
      legend.position = "right"
    )

  if (nrow(marker_df) > 0) {
    p <- p +
      geom_point(
        data = marker_df,
        aes(x = Timepoint, y = Protein, shape = marker),
        inherit.aes = FALSE,
        size = 2,
        stroke = sig_marker_stroke,
        color = "black"
      ) +
      scale_shape_manual(
        values = setNames(marker_shapes, marker_labels),  # config.R: p-adj vs raw p symbol
        limits = marker_labels,
        drop = FALSE,
        name = "Significance"
      )
  }
  
  # Dynamic height based on number of proteins
  plot_height <- max(6, min(20, length(proteins_ordered) * 0.4))
  
  ggsave(
    filename = file.path(outputdir, gsub(".png$", paste0(filename_suffix, ".png"), filename)),
    plot = p,
    width = 8,
    height = plot_height,
    dpi = 600
  )
  
  message("Time series heatmap saved to: ", file.path(outputdir, gsub(".png$", paste0(filename_suffix, ".png"), filename)))
}

pvalue_histogram <- function(pvalues, # vector of p-values
                             outputdir,
                             label,
                             filename_suffix="",
                             b=0.05, # bin width
                             alpha = 0.05, # significance threshold
                             font_size = 16
                             ) {
  # Filter out NA values and invalid p-values
  pvalues <- pvalues[!is.na(pvalues) & is.finite(pvalues)]
  pvalues <- pvalues[pvalues > 0 & pvalues <= 1]
  
  if (length(pvalues) == 0) {
    message("No valid p-values for histogram: ", label)
    return(NULL)
  }
  
  stopifnot(all(is.numeric(pvalues)) & all(pvalues > 0) & all(pvalues <= 1));
  stopifnot(length(b) == 1 & is.numeric(b) & b >= 0 & b <= 0.2);

  p.df <- data.frame(p = pvalues);
  m <- sum(!is.na(pvalues));
  signal.cutoff <- qbinom(
      p = 1 - alpha,
      size = m,
      prob = b
      );
  qc.cutoff <- qbinom(
      p = 1 - alpha / (1 / b),
      size = m,
      prob = b
      );
  
  p <- ggplot(p.df, aes(x = p)) +
    geom_histogram(binwidth = b, boundary = 0, fill = "skyblue", color = "black") +
    # Option 1:
    # geom_hline(yintercept = c(signal.cutoff, qc.cutoff), 
    #            color = c("#5a6bca", "#1d2f96"), linewidth = 1) +
    # annotate("text", x = 0.98, y = signal.cutoff, label = "Signal cutoff", 
    #          vjust = -0.5, hjust = 1, color = "#5a6bca", size = font_size * 0.25) +
    # annotate("text", x = 0.98, y = qc.cutoff, label = "QC cutoff (Bonferroni)", 
    #          vjust = -0.5, hjust = 1, color = "#1d2f96", size = font_size * 0.25) +
    # Option 2:
    geom_hline(yintercept = qc.cutoff, color = "#1d2f96", linewidth = 1) +
    annotate("text", x = 0.98, y = qc.cutoff, label = "QC cutoff (Bonferroni)", 
             vjust = -0.5, hjust = 1, color = "#1d2f96", size = font_size * 0.25) +
    labs(
      x = "P-values",
      y = "Frequency"
    ) +
    theme_minimal(base_size = font_size)
  ggsave(
    filename = file.path(outputdir, paste0("Pvalue_Histogram_", label, ".png")),
    plot = p,
    width = 7,
    height = 5,
    dpi = 600
  )
}

###
# Pathway enrichment functions: GSEA on MSigDB GO:BP gene sets
###
run_pathway_enrichment <- function(res_df, label, mapping,
                                   base_dir, filename_suffix="", regr_type="Linear",
                                   use_t_statistic = FALSE) {
  # Perform GSEA pathway enrichment
  
  if (is.null(res_df)) return(NULL)
  outdir <- file.path(base_dir, label) # create subfolder per contrast
  dir.create(outdir, recursive = TRUE, showWarnings = FALSE)
  
  message("\n=== PATHWAY ANALYSIS: ", label, " ===")
  
  # Use OlinkID if present; fallback to Protein for backward compatibility
  id_col <- if ("OlinkID" %in% names(res_df)) "OlinkID" else "Protein"
  
  reg <- res_df %>%
    left_join(mapping, by = setNames("OlinkID", id_col)) %>%
    filter(!is.na(ENTREZID)) %>%
    mutate(
      ENTREZID = as.character(ENTREZID),
      beta     = as.numeric(beta),
      p        = as.numeric(p),
      FDR      = as.numeric(FDR)
    ) %>%
    group_by(ENTREZID) %>%
    summarise(
      beta    = mean(beta, na.rm = TRUE),
      p       = suppressWarnings(min(p, na.rm = TRUE)),
      FDR     = suppressWarnings(min(FDR, na.rm = TRUE)),
      SYMBOL  = dplyr::first(SYMBOL),
      UniProt = dplyr::first(UniProt),
      OlinkID = dplyr::first(OlinkID),
      .groups = "drop"
    ) %>%
    filter(is.finite(beta), is.finite(p))
  
  if (nrow(reg) < 10) {
    message("  Too few mapped genes – skipping enrichment.")
    return(NULL)
  }
  
  # Add gene descriptions
  message("  Fetching gene descriptions...")
  gene_desc <- get_gene_descriptions(reg$ENTREZID)
  reg <- reg %>%
    mutate(
      Description = gene_desc[ENTREZID],
      Description = ifelse(is.na(Description), "", Description)
    )
  
  reg_list[[label]] <<- reg
  
  # Sort reg by ascending p-value and reorder columns for better readability
  reg <- reg %>% 
    arrange(p) %>%
    dplyr::select(SYMBOL, Description, ENTREZID, UniProt, OlinkID, beta, p, FDR)
  
  # Write Excel file with two sheets: all results and significant results (FDR < 0.1)
  reg_sig <- reg %>% 
    filter(FDR < 0.1) %>%
    mutate(
      beta = signif(beta, 2),
      p = signif(p, 2),
      FDR = signif(FDR, 2)
    ) %>%
    dplyr::select(SYMBOL, Description, beta, p, FDR)
  
  write.xlsx(
    list(
      all = reg,
      sig = reg_sig
    ),
    file = file.path(outdir, paste0(regr_type, "_Protein_Results_Annotated_", label, filename_suffix, ".xlsx"))
  )
  
  # Create ranked gene list for GSEA: sign(beta) * -log10(p)
  # Positive ranks = upregulated genes with low p-values
  # Negative ranks = downregulated genes with low p-values
  ranks <- if (use_t_statistic) {
    setNames(reg$statistic, reg$ENTREZID)
  } else {
    setNames(sign(reg$beta) * -log10(pmax(reg$p, .Machine$double.xmin)), reg$ENTREZID)
  }
  
  # Verify ranks are valid (no NA, NaN, or Inf values)
  if (any(!is.finite(ranks))) {
    message("  Warning: Some ranks are not finite. Filtering...")
    valid_ranks <- is.finite(ranks)
    ranks <- ranks[valid_ranks]
  }
  
  # Filter out genes with no rank
  if (length(ranks) == 0) {
    message("  No genes with valid ranks – skipping GSEA.")
    return(NULL)
  }
  
  # Create ENTREZID to SYMBOL mapping for leadingEdge conversion
  entrez_to_symbol <- setNames(reg$SYMBOL, reg$ENTREZID)
  
  # GSEA on MSigDB GO:BP (C5:BP) gene sets only. gobp_sets is set by the calling
  # enrichment script from get_msigdb_set("C5", "BP", ...).
  gsea_db <- list(
    GOBP     = gobp_sets
  )

  all_summaries <- list()

  for (db in names(gsea_db)) {
    message("  → ", db)

    path_sets <- gsea_db[[db]]

    if (length(path_sets) == 0) {
      message("    no gene sets for ", db)
      next
    }
    
    ## ---------- GSEA ----------
    valid_sets <- lapply(path_sets, function(g) intersect(g, names(ranks)))
    valid_sets <- valid_sets[lengths(valid_sets) > 1]
    
    # use fgsea
    if (length(valid_sets) > 0) {
      set.seed(random_seed)
      gsea_res <- try(
        suppressWarnings(
          fgsea::fgseaMultilevel(
            pathways    = valid_sets,
            stats       = ranks,
            minSize     = 5,
            maxSize     = 500,
            nPermSimple = 5000,
            eps         = 1e-10,   # Set minimum p-value threshold to prevent underestimation
            nproc       = 1 # control random state
          )
        ),
        silent = TRUE
      )
      
      if (!inherits(gsea_res, "try-error")) {
        gsea_res <- as.data.frame(gsea_res)
        
        # Filter out pathways with NA log2err (unreliable p-values)
        if ("log2err" %in% colnames(gsea_res)) {
          n_total <- nrow(gsea_res)
          gsea_res <- gsea_res %>% filter(!is.na(log2err))
          n_filtered <- n_total - nrow(gsea_res)
          if (n_filtered > 0) {
            message("    Filtered ", n_filtered, " pathways with unreliable p-values")
          }
        }
        
        # Convert leadingEdge ENTREZ IDs to gene symbols
        if ("leadingEdge" %in% colnames(gsea_res)) {
          gsea_res$leadingEdge <- vapply(
            gsea_res$leadingEdge,
            function(x) {
              symbols <- entrez_to_symbol[x]
              symbols <- symbols[!is.na(symbols)]
              paste(symbols, collapse = ", ")
            },
            FUN.VALUE = character(1)
          )
        }
        
        # Save GSEA result per annotation type (db)
        # Sort by ascending p-value
        gsea_res <- gsea_res %>% arrange(pval)
        # Only save GOBP results to reduce clutter, since GOBP is used in GSEA GOBP bar plotting
        if (db == "GOBP") {
          write.csv(gsea_res,
                    file.path(outdir, paste0("GSEA_", db, "_", label, filename_suffix, ".csv")),
                    row.names = FALSE)
        }
        
        sig <- gsea_res %>%
          mutate(
            NES  = as.numeric(NES),
            pval = as.numeric(pval)
          )
        
        gsea_summary <- sig %>%
          mutate(
            Pathway   = pathway,
            Direction = ifelse(NES > 0, "UP", "DOWN")
          ) %>%
          transmute(
            Source      = "GSEA",
            DB          = db,
            Pathway_raw = pathway,
            Pathway,
            Direction,
            PValue      = pval,
            FDR         = padj,
            Stat        = NES,
            Genes       = leadingEdge
          )
        
        if (db == "GOBP" && nrow(gsea_summary) > 0) {
          gsea_summary <- gsea_summary %>%
            mutate(
              Pathway    = normalize_pathway_name(db, Pathway),
              GOBP_Group = assign_gobp_group(Pathway)
            )
        } else if (nrow(gsea_summary) > 0) {
          gsea_summary <- gsea_summary %>%
            mutate(Pathway = normalize_pathway_name(db, Pathway))
        }
        
        if (nrow(gsea_summary) > 0)
          all_summaries <- append(all_summaries, list(gsea_summary))
      }
    }
  }
  
  ## ---------- Save summaries ----------
  all_summaries <- all_summaries[!sapply(all_summaries, is.null)]
  
  if (length(all_summaries) > 0) {
    final <- bind_rows(all_summaries)
    summary_list[[label]] <<- final
    
    # Summary_Pathways_<label>.xlsx saves all GSEA GO:BP pathways
    # Sort by ascending PValue
    final <- final %>% arrange(PValue)
    
    # Write Excel file with two sheets: all results and significant results (FDR < 0.1)
    # Filter sig sheet to GSEA GOBP only, rename and format columns
    final_sig <- final %>% 
      filter(FDR < 0.1, Source == "GSEA", DB == "GOBP") %>%
      mutate(
        NES = signif(Stat, 2),
        PValue = signif(PValue, 2),
        FDR = signif(FDR, 2)
      ) %>%
      dplyr::select(Pathway, NES, PValue, FDR)
      
    write.xlsx(
      list(
        all = final,
        sig = final_sig
      ),
      file = file.path(outdir, paste0("Summary_Pathways_", label, filename_suffix, ".xlsx"))
    )
    
    gsea_gobp_sig <- final %>%
      filter(Source == "GSEA", DB == "GOBP", PValue < 0.05, !is.na(GOBP_Group))
  }
  
  message("Completed contrast: ", label)
}

safe_msig <- function(...) {
  out <- try(msigdbr(...), silent = TRUE)
  if (inherits(out, "try-error")) return(NULL)
  out
}

extract_gsea_enrich <- function(enrich_all, db) {
  # NES is stored in the Stat column; pval from PValue
  enrich_all %>%
    filter(Source == "GSEA", DB == db) %>%
    transmute(pathway = Pathway, pval = PValue, padj = FDR, NES = Stat, Genes = Genes)
}


config_value <- function(name, default) {
  # Read a setting from config.R, falling back to `default` when config.R has
  # not been sourced, so library functions never hard-depend on it.
  if (!exists(name, inherits = TRUE)) return(default)
  get(name, inherits = TRUE)
}


###
# Robust (HC3) standard error functions
###
use_hc3_robust_se_enabled <- function() {
  # Reads the config.R toggle. Falls back to FALSE (classical OLS) if config.R
  # has not been sourced, so the functions below never depend on it existing.
  if (!exists("use_hc3_robust_se", inherits = TRUE)) return(FALSE)
  isTRUE(get("use_hc3_robust_se", inherits = TRUE))
}


hc3_coef_test <- function(fit, term) {
  # Test heteroscedasticity-consistent (HC3) inference for a single model term.
   est <- stats::coef(fit)
  if (!term %in% names(est) || anyNA(est)) return(NULL)

  X <- stats::model.matrix(fit)
  if (!identical(colnames(X), names(est))) return(NULL)

  e <- stats::residuals(fit)
  h <- stats::hatvalues(fit)
  if (any(!is.finite(h)) || any(h >= 1)) return(NULL)

  bread <- try(solve(crossprod(X)), silent = TRUE)
  if (inherits(bread, "try-error")) return(NULL)

  meat <- crossprod(X * (e / (1 - h)))
  v    <- diag(bread %*% meat %*% bread)[which(names(est) == term)]
  if (!is.finite(v) || v <= 0) return(NULL)

  se    <- unname(sqrt(v))
  dfr   <- stats::df.residual(fit)
  t_val <- unname(est[[term]] / se)

  list(
    estimate  = unname(est[[term]]),
    std_error = se,
    statistic = t_val,
    p_value   = 2 * stats::pt(abs(t_val), dfr, lower.tail = FALSE)
  )
}


lm_term_estimate <- function(fit, term = "PREDICTOR",
                             robust_se = use_hc3_robust_se_enabled()) {
  # Generate estimate, standard error, 95% CI, p-value and t-statistic for one term of a
  # fitted lm().
  cf <- summary(fit)$coefficients
  if (!term %in% rownames(cf)) return(NULL)

  out <- list(
    beta          = cf[term, "Estimate"],
    se            = cf[term, "Std. Error"],
    p             = cf[term, "Pr(>|t|)"],
    statistic     = cf[term, "t value"],
    statistic_ols = cf[term, "t value"]
  )

  # HC3 toggle on leaves beta untouched and replaces only the inference
  if (robust_se) {
    rob <- hc3_coef_test(fit, term)
    if (!is.null(rob)) {
      out$se        <- rob$std_error
      out$p         <- rob$p_value
      out$statistic <- rob$statistic
    }
  }

  half_width   <- stats::qt(0.975, stats::df.residual(fit)) * out$se
  out$ci_lower <- out$beta - half_width
  out$ci_upper <- out$beta + half_width
  out
}


lm_feature_result <- function(est, return_statistic) {
  # Generate per-feature results row written to the regression output tables.
  if (is.null(est)) {
    est <- list(beta = NA_real_, se = NA_real_, ci_lower = NA_real_,
                ci_upper = NA_real_, p = NA_real_, statistic = NA_real_)
  }
  out <- tibble(beta = est$beta, se = est$se, CI95_lower = est$ci_lower,
                CI95_upper = est$ci_upper, p = est$p)
  if (return_statistic) out$statistic <- est$statistic
  out
}


fit_one_feature <- function(df, outcome_var, covars,
                            measurement_col    = "feature_value",
                            impute_measurement = FALSE,
                            return_statistic   = FALSE,
                            robust_se          = use_hc3_robust_se_enabled()) {
  na_ret <- lm_feature_result(NULL, return_statistic)

  # Check minimum sample size
  if (nrow(df) < 3) return(na_ret)

  # Create outcome and feature value variables
  df <- df %>%
    mutate(
      OUTCOME     = .data[[outcome_var]],
      feature_use = .data[[measurement_col]]
    )

  if (impute_measurement) {
    # Impute missing measurement values with per-feature min
    if (any(is.na(df$feature_use))) {
      df$feature_use[is.na(df$feature_use)] <- min(df$feature_use, na.rm = TRUE)
    }
  } else {
    # Measurement must be pre-imputed upstream
    if (any(is.na(df$feature_use))) {
      stop("Missing measurement values in fit_one_feature(). Check data processing.")
    }
  }

  # Check for zero variance
  if (stats::sd(df$feature_use) == 0) return(na_ret)

  # Define covariates to keep - remove zero-variance ones for this feature's subset
  keep <- covars[sapply(df[covars], function(x) {
    if (is.factor(x) || is.character(x)) return(length(unique(na.omit(x))) > 1)
    stats::sd(x, na.rm = TRUE) > 0
  })]

  # Create formula with kept covariates
  form <- as.formula(
    if (length(keep) == 0) "OUTCOME ~ feature_use"
    else paste("OUTCOME ~ feature_use +", paste(keep, collapse = " + "))
  )

  # Fit linear regression model
  fit <- try(stats::lm(form, data = df), silent = TRUE)
  if (inherits(fit, "try-error")) return(na_ret)

  # Extract coefficient, SE, 95% CI, p-value and optionally t-statistic for
  # feature_use
  lm_feature_result(lm_term_estimate(fit, "feature_use", robust_se = robust_se),
                    return_statistic)
}

fit_one_protein <- function(df, outcome_var, covars, return_statistic = TRUE) {
  # Wrapper around fit_one_feature() for proteomics NPX data.
  # Imputes missing NPX with per-protein min.
  fit_one_feature(df, outcome_var, covars,
                  measurement_col    = "NPX_mean",
                  impute_measurement = TRUE,
                  return_statistic   = return_statistic)
}

run_regression_contrast <- function(df, patient_meta, label, outcome_var, covars,
                                    id_col, measurement_col,
                                    visit_filter     = NULL,
                                    impute_covars    = FALSE,
                                    return_statistic = FALSE) {
  # Run a linear regression contrast.
  # id_col          : grouping identifier column (ie: "OlinkID")
  # measurement_col : predictor column in df (ie: "NPX_mean")
  # impute_covars   : TRUE → impute missing covariates;
  #                   FALSE → stop if covariates are missing
  # return_statistic: TRUE → also return t-statistic column

  message("Running regression for: ", label)

  # Filter by visit if specified
  if (!is.null(visit_filter)) {
    d <- df %>% filter(visit == visit_filter)
  } else {
    d <- df
  }

  if (nrow(d) == 0) return(NULL)

  # Join patient metadata and prepare data
  d <- d %>%
    left_join(patient_meta, by = "PTID") %>%
    mutate(across(any_of(c("gender", "Diabetes", "Hypertension")), factor)) %>%
    filter(!is.na(.data[[outcome_var]]))

  # Convert any remaining character covariates to factors
  for (cv in covars) {
    if (cv %in% colnames(d) && is.character(d[[cv]])) d[[cv]] <- factor(d[[cv]])
  }

  if (nrow(d) == 0) return(NULL)

  # Pre-filter covariates: remove those with >50% missing
  valid_covars <- covars[sapply(d[covars], function(x) mean(is.na(x)) <= 0.5)]

  if (impute_covars) {
    for (cv in valid_covars) {
      if (is.factor(d[[cv]])) {
        d[[cv]] <- impute_factor_mode(d[[cv]])
      } else {
        d[[cv]] <- impute_numeric_mean(d[[cv]])
      }
    }
  } else {
    if (length(valid_covars) > 0 && any(sapply(d[valid_covars], function(x) any(is.na(x))))) {
      stop("Missing covariate values in run_regression_contrast(). Check data processing.")
    }
  }

  # Standardise measurement column name for fit_one_feature()
  names(d)[names(d) == measurement_col] <- "feature_value"

  # Group by id_col and fit models
  result <- d %>%
    group_by(!!sym(id_col)) %>%
    group_modify(~fit_one_feature(.x, outcome_var, valid_covars,
                                  measurement_col    = "feature_value",
                                  impute_measurement = impute_covars,
                                  return_statistic   = return_statistic)) %>%
    ungroup()

  # Backward-compatible Protein alias for proteomics downstream scripts
  if (id_col == "OlinkID") result <- result %>% mutate(Protein = OlinkID)

  result <- result %>% mutate(contrast = label)

  # Add FDR correction (Benjamini-Hochberg)
  if (nrow(result) > 0) {
    result <- result %>% mutate(FDR = p.adjust(p, method = "BH"))
  }

  result %>% arrange(p)
}

remove_ptids_without_transplant_type <- function(patient_metadata_df, data_df, ptid_visit_colnames, report_file, id_colname="OlinkID") {
  patients_before <- nrow(patient_metadata_df)
  patient_metadata_df <- patient_metadata_df %>%
    dplyr::filter(!is.na(TRANSPLANT_TYPE) & TRANSPLANT_TYPE != "" & trimws(TRANSPLANT_TYPE) != "")
  patients_after <- nrow(patient_metadata_df)
  if (patients_before != patients_after) {
    message(paste0("Removed ", patients_before - patients_after, " patients without TRANSPLANT_TYPE (",
                  round((patients_before - patients_after) / patients_before * 100, 2), "% of patients)."))
  }
  append_report_line(report_file, "")
  append_report_line(report_file, "--- Patient Metadata Filtering (missing TRANSPLANT_TYPE) ---")
  append_report_line(report_file, paste0("Patients before: ", patients_before, ", after: ", patients_after, ", removed: ", patients_before - patients_after))
  # Check only ALLO and AUTO remain
  remaining_HCT_types <- unique(patient_metadata_df$TRANSPLANT_TYPE)
  if (!all(remaining_HCT_types %in% c("ALLO", "AUTO"))) {
    stop(paste0("Found unexpected transplant types in patient metadata: ", paste(remaining_HCT_types, collapse = ", ")))
  }

  # Filter data_df sample columns to only include patients present in metadata
  valid_ptids <- unique(patient_metadata_df$PTID)
  keep_cols <- c(id_colname, ptid_visit_colnames[
    sub("^X", "", sub("_.*$", "", ptid_visit_colnames)) %in% as.character(valid_ptids)
  ])
  samples_removed <- length(ptid_visit_colnames) - (length(keep_cols) - 1)
  if (samples_removed > 0) {
    message(paste0("Removed ", samples_removed, " samples from patients without TRANSPLANT_TYPE."))
    data_df <- data_df[, keep_cols, drop = FALSE]
    ptid_visit_colnames <- setdiff(colnames(data_df), id_colname)
  }
  append_report_line(report_file, "For metadata and data:")
  append_report_line(report_file, paste0("Samples removed (no TRANSPLANT_TYPE): ", samples_removed))
  append_report_line(report_file, paste0("Samples remaining after patient filtering: ", length(ptid_visit_colnames)))
  return(list(patient_metadata_df = patient_metadata_df, data_df = data_df, ptid_visit_colnames = ptid_visit_colnames))
}

generate_sample_wise_feature_distribution_plots <- function(data_df, output_dir, filename_stem, filename_suffix = "", id_colname = "OlinkID", sample_colnames = NULL, timepoint_labels = c("Baseline", "6m", "12m"), font_size = plot_font_size(), bin_size = 50, y_axis_label = "Normalized Abundance", single_plot = TRUE, sample_label_size = 4.5) {
  ###
  # Generate feature distribution plots for data QC.
  # data_df:         Data frame with rows as features and columns as samples (PTID_visit), plus an ID column.
  # output_dir:      Directory to save plots.
  # filename_stem:   Stem for plot filenames (e.g. "protein_distribution_samples_all_timepoints").
  # filename_suffix: Suffix appended to output plot filenames (e.g. "_ALLO", "_prefiltering", or "").
  # id_colname:      Name of the column in data_df that contains feature IDs (default "OlinkID").
  # sample_colnames: Optional vector of column names that correspond to sample measurements.
  #                  If NULL (default), derived as setdiff(colnames(data_df), id_colname).
  # timepoint_labels: Vector of timepoint labels to include in plots (default c("Baseline", "6m", "12m")).
  # font_size:       Base font size for plots.
  # bin_size:        Number of samples per plot when single_plot = FALSE (default 50).
  # y_axis_label:    Label for the y-axis.
  # single_plot:     If TRUE (default), create one combined faceted plot across all timepoints
  #                  instead of separate binned per-timepoint plots.
  # sample_label_size: Font size (pt) of the per-sample x-axis labels, kept small so the
  #                  labels of every sample fit without overlapping.
  ###
  if (is.null(sample_colnames)) {
    sample_colnames <- setdiff(colnames(data_df), id_colname)
  }

  if (length(sample_colnames) == 0) {
    message("Warning: No sample columns available for sample-wise feature distribution plots.")
    return(invisible(NULL))
  }

  sample_distribution_df <- data_df %>%
    dplyr::select(all_of(c(id_colname, sample_colnames))) %>%
    tidyr::pivot_longer(
      cols = all_of(sample_colnames),
      names_to = "sample_id",
      values_to = "feature_abundance"
    ) %>%
    tidyr::separate("sample_id", into = c("PTID", "visit"), sep = "_", remove = FALSE, extra = "merge", fill = "right")

  if (single_plot) {
    plot_df <- sample_distribution_df %>%
      dplyr::filter(.data$visit %in% timepoint_labels) %>%
      dplyr::mutate(
        visit = factor(.data$visit, levels = timepoint_labels),
        PTID_num = as.integer(sub("^X", "", .data$PTID))
      )

    if (nrow(plot_df) == 0) {
      message("Warning: No rows available to plot sample-wise feature distributions.")
      return(invisible(NULL))
    }

    ordered_samples <- plot_df %>%
      dplyr::distinct(.data$visit, .data$sample_id, .data$PTID_num) %>%
      dplyr::arrange(.data$visit, .data$PTID_num, .data$sample_id) %>%
      dplyr::pull(.data$sample_id)

    plot_df <- plot_df %>%
      dplyr::mutate(sample_id = factor(.data$sample_id, levels = ordered_samples))

    n_timepoints <- length(unique(plot_df$visit))
    plot_height <- max(7, 3.5 * n_timepoints)

    p <- ggplot(plot_df, aes(x = .data$sample_id, y = .data$feature_abundance)) +
      geom_boxplot(outlier.size = 0.2, linewidth = 0.3, na.rm = TRUE) +
      facet_wrap(~visit, scales = "free_x", ncol = 1) +
      labs(
        x = "Sample",
        y = y_axis_label
      ) +
      theme_house(font_size) +
      theme(
        axis.text.x = element_text(angle = 90, vjust = 0.5, hjust = 1, size = sample_label_size),
        axis.ticks.length.x = unit(2, "pt"),
        plot.title = element_blank()
      )

    dir.create(output_dir, recursive = TRUE, showWarnings = FALSE)
    ggsave(
      filename = file.path(output_dir, paste0(filename_stem, filename_suffix, ".png")),
      plot = p,
      width = 18,
      height = plot_height,
      dpi = 600
    )

    return(invisible(NULL))
  }

  for (current_timepoint in timepoint_labels) {
    timepoint_df <- sample_distribution_df %>%
      dplyr::filter(.data$visit == current_timepoint)

    if (nrow(timepoint_df) == 0) {
      next
    }

    timepoint_folder <- file.path(output_dir, current_timepoint)
    dir.create(timepoint_folder, recursive = TRUE, showWarnings = FALSE)

    ordered_samples <- timepoint_df %>%
      dplyr::distinct(.data$sample_id, .data$PTID) %>%
      dplyr::mutate(PTID_num = as.integer(sub("^X", "", .data$PTID))) %>%
      dplyr::arrange(.data$PTID_num, .data$sample_id) %>%
      dplyr::pull(.data$sample_id)

    sample_bins <- split(ordered_samples, ceiling(seq_along(ordered_samples) / bin_size))

    for (bin_idx in seq_along(sample_bins)) {
      bin_samples <- sample_bins[[bin_idx]]

      if (length(bin_samples) == 0) {
        next
      }

      bin_df <- timepoint_df %>%
        dplyr::filter(.data$sample_id %in% bin_samples) %>%
        dplyr::mutate(sample_id = factor(.data$sample_id, levels = bin_samples))

      sample_start_idx <- (bin_idx - 1) * bin_size + 1
      sample_end_idx <- sample_start_idx + length(bin_samples) - 1

      p <- ggplot(bin_df, aes(x = .data$sample_id, y = .data$feature_abundance)) +
        geom_boxplot(outlier.size = 0.2, linewidth = 0.3, na.rm = TRUE) +
        labs(
          x = "Sample",
          y = y_axis_label
        ) +
        theme_house(font_size) +
        theme(
          axis.text.x = element_text(angle = 90, vjust = 0.5, hjust = 1, size = sample_label_size),
          axis.ticks.length.x = unit(2, "pt"),
          plot.title = element_blank()
        )

      ggsave(
        filename = file.path(timepoint_folder, paste0(filename_stem, "_", sprintf("%03d", sample_start_idx), "_", sprintf("%03d", sample_end_idx), filename_suffix, ".png")),
        plot = p,
        width = 16,
        height = 7,
        dpi = 600
      )
    }
  }
}

generate_sample_median_variability_plots <- function(data_df, output_dir, filename_stem, filename_suffix = "", id_colname = "OlinkID", timepoint_labels = c("Baseline", "6m", "12m"), font_size = 12, y_axis_label = "Sample Median NPX", add_stats = FALSE) {
  # Generate sample median variability plot for data QC
  # data_df: rows = proteins, cols = samples (PTID_visit)
  # add_stats: if TRUE, run Friedman test (overall) + pairwise paired Wilcoxon (BH-corrected)
  #            and annotate the distribution plot with significance brackets
  sample_data_cols <- setdiff(colnames(data_df), id_colname)
  if (length(sample_data_cols) == 0) {
    message("Warning: No sample columns available for sample-median variability plots.")
    return(invisible(NULL))
  }
  data_matrix <- as.matrix(data_df[, sample_data_cols])
  sample_medians <- matrixStats::colMedians(data_matrix, na.rm = TRUE)
  visit_labels <- sub("^X?[^_]+_", "", sample_data_cols)
  sample_median_df <- tibble::tibble(
    sample_id = sample_data_cols,
    visit = visit_labels,
    sample_median = sample_medians
  ) %>%
    dplyr::filter(.data$visit %in% timepoint_labels, is.finite(.data$sample_median)) %>%
    dplyr::mutate(
      visit = factor(.data$visit, levels = timepoint_labels),
      PTID  = sub("^X?([^_]+)_.*", "\\1", .data$sample_id)
    )
  if (nrow(sample_median_df) == 0) {
    message("Warning: No finite sample medians available for timepoint variability plots.")
    return(invisible(NULL))
  }
  summary_df <- sample_median_df %>%
    dplyr::group_by(.data$visit) %>%
    dplyr::summarise(
      n = dplyr::n(),
      median = stats::median(.data$sample_median, na.rm = TRUE),
      q1 = stats::quantile(.data$sample_median, probs = 0.25, na.rm = TRUE),
      q3 = stats::quantile(.data$sample_median, probs = 0.75, na.rm = TRUE),
      sd = stats::sd(.data$sample_median, na.rm = TRUE),
      .groups = "drop"
    )
  p_distribution <- ggplot(sample_median_df, aes(x = .data$visit, y = .data$sample_median)) +
    geom_boxplot(outlier.shape = NA, linewidth = 0.4, fill = "#CFE3F2") +
    geom_jitter(width = 0.15, height = 0, alpha = 0.8, size = 1.6, color = "#2E5C8A") +
    labs(x = "Timepoint", y = y_axis_label) +
    theme_house(font_size) +
    theme(plot.title = element_blank())
  p_summary <- ggplot(summary_df, aes(x = .data$visit, y = .data$median)) +
    geom_pointrange(aes(ymin = .data$q1, ymax = .data$q3), color = "#7A1F59", linewidth = 0.6) +
    geom_text(aes(label = paste0("n=", .data$n, ", SD=", round(.data$sd, 3))), vjust = -0.8, size = (font_size * 0.8) / ggplot2::.pt) +
    labs(x = "Timepoint", y = y_axis_label) +
    theme_house(font_size) +
    theme(plot.title = element_blank())

  if (add_stats && dplyr::n_distinct(sample_median_df$visit) >= 2) {
    visit_levels <- levels(sample_median_df$visit)

    # --- Friedman test (paired, repeated measures across timepoints) ---
    friedman_p <- NA_real_
    complete_ptids <- sample_median_df %>%
      dplyr::group_by(.data$PTID) %>%
      dplyr::filter(dplyr::n_distinct(.data$visit) == length(visit_levels)) %>%
      dplyr::pull(.data$PTID) %>%
      unique()
    wide_df <- sample_median_df %>%
      dplyr::filter(.data$PTID %in% complete_ptids) %>%
      dplyr::select("PTID", "visit", "sample_median") %>%
      tidyr::pivot_wider(names_from = "visit", values_from = "sample_median") %>%
      tidyr::drop_na()
    if (nrow(wide_df) >= 3 && length(visit_levels) >= 3) {
      friedman_p <- friedman.test(as.matrix(wide_df[, visit_levels]))$p.value
    }

    # --- Pairwise paired Wilcoxon signed-rank tests (BH-corrected) ---
    visit_pairs <- utils::combn(visit_levels, 2, simplify = FALSE)
    pairwise_results <- dplyr::bind_rows(lapply(visit_pairs, function(pair) {
      common_ptids <- intersect(
        sample_median_df %>% dplyr::filter(.data$visit == pair[1]) %>% dplyr::pull(.data$PTID),
        sample_median_df %>% dplyr::filter(.data$visit == pair[2]) %>% dplyr::pull(.data$PTID)
      )
      v1 <- sample_median_df %>% dplyr::filter(.data$visit == pair[1], .data$PTID %in% common_ptids) %>% dplyr::arrange(.data$PTID) %>% dplyr::pull(.data$sample_median)
      v2 <- sample_median_df %>% dplyr::filter(.data$visit == pair[2], .data$PTID %in% common_ptids) %>% dplyr::arrange(.data$PTID) %>% dplyr::pull(.data$sample_median)
      p_val <- if (length(v1) >= 3) wilcox.test(v1, v2, paired = TRUE, exact = FALSE)$p.value else NA_real_
      tibble::tibble(group1 = pair[1], group2 = pair[2], p_raw = p_val, n_pairs = length(v1))
    }))
    pairwise_results <- pairwise_results %>%
      dplyr::mutate(
        p_adj = stats::p.adjust(.data$p_raw, method = "BH"),
        sig_label = p_to_signif_symbol(.data$p_adj)
      )

    # --- Add Friedman p as caption ---
    friedman_caption <- if (!is.na(friedman_p)) {
      paste0("Friedman test: p = ", signif(friedman_p, 3),
             " (n = ", nrow(wide_df), " complete-case patients)")
    } else {
      "Friedman test: insufficient data (needs \u22653 complete-case patients across all timepoints)"
    }
    p_distribution <- p_distribution +
      labs(caption = friedman_caption)

    # --- Add significance brackets to distribution plot ---
    y_vals  <- sample_median_df$sample_median
    y_max   <- max(y_vals, na.rm = TRUE)
    y_range <- diff(range(y_vals, na.rm = TRUE))
    y_step  <- y_range * 0.2
    bracket_height <- y_step * 0.15

    for (i in seq_len(nrow(pairwise_results))) {
      x1 <- match(pairwise_results$group1[i], visit_levels)
      x2 <- match(pairwise_results$group2[i], visit_levels)
      y_bracket <- y_max + y_step * i
      # Significance symbol from p_to_signif_symbol(); the adjusted p is added unless it is ***
      label_text <- if (pairwise_results$sig_label[i] == "***") "***" else
        paste0(pairwise_results$sig_label[i], " p.adj=", signif(pairwise_results$p_adj[i], 2))
      p_distribution <- p_distribution +
        annotate("segment", x = x1, xend = x2, y = y_bracket, yend = y_bracket, linewidth = 0.4) +
        annotate("segment", x = x1, xend = x1, y = y_bracket, yend = y_bracket - bracket_height, linewidth = 0.4) +
        annotate("segment", x = x2, xend = x2, y = y_bracket, yend = y_bracket - bracket_height, linewidth = 0.4) +
        annotate("text", x = (x1 + x2) / 2, y = y_bracket + bracket_height * 0.6,
                 label = label_text, size = (font_size * 0.8) / ggplot2::.pt, vjust = 0, lineheight = 0.9)
    }
  }

  dir.create(output_dir, recursive = TRUE, showWarnings = FALSE)
  ggsave(file.path(output_dir, paste0(filename_stem, "_distribution", filename_suffix, ".png")), p_distribution, width = 9, height = 7, dpi = 600)
  ggsave(file.path(output_dir, paste0(filename_stem, "_summary", filename_suffix, ".png")), p_summary, width = 9, height = 6, dpi = 600)
  invisible(NULL)
}

data_processing_generate_outcome_var_deltas <- function(vo2_data_df, outcome_var_colname="cpet_vo2_adjusted_num"){
  # Ensure visits vector is available (from config.R)
  # Map numeric visits (0, 1, 2) to strings ("Baseline", "6m", "12m") if they are numeric
  vo2_data_df <- vo2_data_df %>%
    mutate(visit = as.character(visit)) %>%
    mutate(visit = case_when(
      visit == "0" ~ "Baseline",
      visit == "1" ~ "6m",
      visit == "2" ~ "12m",
      TRUE ~ visit
    ))

  # Transform vo2_data_df from long to wide format
  vo2_wide <- vo2_data_df %>%
    dplyr::select(PTID, visit, !!sym(outcome_var_colname)) %>%
    filter(!is.na(PTID) & !is.na(visit) & !is.na(!!sym(outcome_var_colname))) %>%
    group_by(PTID, visit) %>%
    summarise(VO2peak = mean(!!sym(outcome_var_colname), na.rm = TRUE), .groups = "drop") %>%
    tidyr::pivot_wider(names_from = visit, values_from = VO2peak) %>%
    # Calculate deltas for later visits relative to first visit (Baseline)
    mutate(
      vo2_delta_6m_Baseline  = if_else(!is.na(Baseline) & !is.na(`6m`), `6m` - Baseline, NA_real_),
      vo2_delta_12m_Baseline = if_else(!is.na(Baseline) & !is.na(`12m`), `12m` - Baseline, NA_real_)
    ) %>%
    dplyr::select(
      PTID,
      VO2peak_Baseline = Baseline,
      VO2peak_6m = `6m`,
      VO2peak_12m = `12m`,
      delta_VO2peak_6m_Baseline = vo2_delta_6m_Baseline,
      delta_VO2peak_12m_Baseline = vo2_delta_12m_Baseline
    )
    return(vo2_wide)
}

impute_covariates_patient_metadata <- function(patient_metadata_df, report_file, covars_num, covars_cat) {
  # Use median for numerical and mode for categorical
  # Add to report which patients needed imputation
  
  # Impute numerical covariates with median value if NA
  covars_num <- covars_num[covars_num %in% colnames(patient_metadata_df)]
  append_report_line(report_file, paste0("Imputing numerical covariates with median value if NA: ", paste(covars_num, collapse = ", ")))
  for (v in covars_num) {
    missing_idx <- which(is.na(patient_metadata_df[[v]]))
    if (length(missing_idx) > 0) {
      ptids <- patient_metadata_df$PTID[missing_idx]
      append_report_line(report_file, paste0("  - ", v, ": Imputed for PTID# ", paste(ptids, collapse = ", ")))
      med <- median(patient_metadata_df[[v]], na.rm = TRUE)
      patient_metadata_df[[v]][missing_idx] <- med
    } else {
      append_report_line(report_file, paste0("  - ", v, ": No missing values to impute."))
    }
  }

  # Impute categorical covariates with mode if NA
  covars_cat <- covars_cat[covars_cat %in% colnames(patient_metadata_df)]
  append_report_line(report_file, paste0("Imputing categorical covariates with mode if NA: ", paste(covars_cat, collapse = ", ")))
  for (v in covars_cat) {
    missing_idx <- which(is.na(patient_metadata_df[[v]]))
    if (length(missing_idx) > 0) {
      ptids <- patient_metadata_df$PTID[missing_idx]
      append_report_line(report_file, paste0("  - ", v, ": Imputed for PTID# ", paste(ptids, collapse = ", ")))
      mode_val <- names(sort(table(patient_metadata_df[[v]], useNA = "no"), decreasing = TRUE))[1]
      patient_metadata_df[[v]][missing_idx] <- mode_val
    } else {
      append_report_line(report_file, paste0("  - ", v, ": No missing values to impute."))
    }
  }

  return(patient_metadata_df)
}

join_patient_metadata_with_bioimpedance <- function(patient_metadata_df, bioimp_data_df)
{
  # Add bioimpedance data as patient metadata
  bioimp_data_df <- bioimp_data_df %>%
    dplyr::select(PTID, BFM, LBM, SMM, BMI, PBF) %>%
    mutate(PTID = as.integer(PTID))
  colnames(bioimp_data_df)[colnames(bioimp_data_df) == "BMI"] <- "bioimp_BMI"
  bioimp_data_df$PSMM <- round(bioimp_data_df$SMM / (bioimp_data_df$BFM + bioimp_data_df$LBM) * 100, 1)
  patient_metadata_df <- patient_metadata_df %>%
    dplyr::left_join(bioimp_data_df, by = "PTID")
  # Note, some patients lack bioimpedance data; downstream, drop NAs to handle this.

  return(patient_metadata_df)
}


###
# VO2peak per kg lean body mass (Baseline sensitivity analysis)
###
lb_to_kg <- 0.45359237

add_lbm_scaled_vo2peak <- function(patient_meta, report_file = NULL) {
  # Rescale Baseline VO2peak from mL/kg total body mass/min to mL/kg lean body mass/min:
  #   absolute VO2peak (mL/min) = VO2peak_Baseline (mL/kg/min) x Weight_KG
  #   VO2peak_LBM_Baseline       = absolute VO2peak / LBM (kg)
  # Bioimpedance masses (LBM, BFM) are in POUNDS: (LBM + BFM) x 0.4536 equals Weight_KG for
  # every patient.
  needed <- c("VO2peak_Baseline", "Weight_KG", "LBM", "BFM", "PBF")
  missing_cols <- setdiff(needed, colnames(patient_meta))
  if (length(missing_cols) > 0) {
    stop("add_lbm_scaled_vo2peak: patient metadata lacks ", paste(missing_cols, collapse = ", "))
  }

  out <- patient_meta %>%
    mutate(
      LBM_kg               = LBM * lb_to_kg,
      VO2peak_abs_Baseline = VO2peak_Baseline * Weight_KG,       # mL/min
      VO2peak_LBM_Baseline = VO2peak_abs_Baseline / LBM_kg      # mL/kg LBM/min
    )

  # Guard 1: units. If the bioimpedance export ever switches to kg, this ratio drops to ~0.45
  ok <- !is.na(out$LBM) & !is.na(out$BFM) & !is.na(out$Weight_KG)
  unit_ratio <- (out$LBM[ok] + out$BFM[ok]) * lb_to_kg / out$Weight_KG[ok]
  med_ratio <- stats::median(unit_ratio)
  if (med_ratio < 0.98 || med_ratio > 1.02) {
    stop(sprintf(paste0("add_lbm_scaled_vo2peak: median (LBM + BFM) x 0.4536 / Weight_KG = %.3f, not ~1. ",
                        "Bioimpedance masses may no longer be in pounds; check units before rescaling."), med_ratio))
  }

  # Guard 2: identity with the percent-body-fat form
  vo2_from_pbf <- out$VO2peak_Baseline / (1 - out$PBF / 100)
  rel_diff <- abs(out$VO2peak_LBM_Baseline / vo2_from_pbf - 1)
  max_rel_diff <- suppressWarnings(max(rel_diff, na.rm = TRUE))
  if (is.finite(max_rel_diff) && max_rel_diff > 0.005) {
    warning(sprintf(paste0("add_lbm_scaled_vo2peak: VO2peak_LBM_Baseline differs from ",
                           "VO2peak_Baseline / (1 - PBF/100) by up to %.2f%%; Weight_KG may not be the bioimpedance weight."),
                    100 * max_rel_diff))
  }

  if (!is.null(report_file)) {
    append_report_line(report_file, "Lean-mass rescaling of Baseline VO2peak")
    append_report_line(report_file, "  VO2peak_abs_Baseline (mL/min) = VO2peak_Baseline x Weight_KG")
    append_report_line(report_file, "  VO2peak_LBM_Baseline (mL/kg LBM/min) = VO2peak_abs_Baseline / (LBM [lb] x 0.45359237)")
    append_report_line(report_file, sprintf("  Unit guard: (LBM + BFM) x 0.4536 / Weight_KG, median %.4f, range %.4f-%.4f (n = %d)",
                                            med_ratio, min(unit_ratio), max(unit_ratio), length(unit_ratio)))
    append_report_line(report_file, sprintf("  Identity check vs VO2peak_Baseline / (1 - PBF/100): max relative difference %.3f%%",
                                            100 * max_rel_diff))
    append_report_line(report_file, "")
  }

  out
}

lbm_sensitivity_feature_names <- function(ids, mapping = NULL, id_col = "OlinkID", name_col = "SYMBOL") {
  # Display name per feature id
  if (is.null(mapping) || !(name_col %in% colnames(mapping))) return(setNames(ids, ids))
  lut <- mapping %>%
    dplyr::select(dplyr::all_of(c(id_col, name_col))) %>%
    dplyr::distinct(.data[[id_col]], .keep_all = TRUE)
  nm <- lut[[name_col]][match(ids, lut[[id_col]])]
  setNames(ifelse(is.na(nm) | nm == "", ids, nm), ids)
}

lbm_sensitivity_count_label <- function(ids, names_lut, unit_names = c("proteins", "assays")) {
  # "274 proteins (277 assays)": unique names first, feature count in brackets
  ids <- unique(ids)
  n_names <- dplyr::n_distinct(names_lut[ids])
  if (n_names == length(ids)) return(paste0(n_names, " ", unit_names[1]))
  paste0(n_names, " ", unit_names[1], " (", length(ids), " ", unit_names[2], ")")
}

compare_baseline_sensitivity <- function(gee_df, ols_kg_df, ols_lbm_df, id_col, names_lut,
                                         sd_outcome_kg, sd_outcome_lbm,
                                         fdr_cutoff = 0.05, unit_names = c("proteins", "assays")) {
  # Join the Baseline association of each feature across three fits:
  #   GEE      - primary longitudinal GEE, Baseline term (VO2peak per kg total mass, all patients)
  #   perkg    - OLS, VO2peak per kg total mass, patients with bioimpedance
  #   perLBM   - OLS, VO2peak per kg lean mass, same patients and covariates as perkg
  # Betas are in different outcome units, so each is also given per outcome SD (beta_std).
  # GEE and perkg share an outcome, so both are scaled by the perkg SD.
  pick <- function(df, prefix, stat_col) {
    df %>%
      dplyr::transmute(
        id    = as.character(.data[[id_col]]),
        beta  = as.numeric(beta),
        se    = as.numeric(se),
        stat  = as.numeric(.data[[stat_col]]),
        p     = as.numeric(p),
        FDR   = as.numeric(FDR)
      ) %>%
      dplyr::rename_with(~ paste0(prefix, "_", .x), -id)
  }
  per_feature <- pick(gee_df, "GEE", "zValue") %>%
    dplyr::full_join(pick(ols_kg_df, "perkg", "statistic"), by = "id") %>%
    dplyr::full_join(pick(ols_lbm_df, "perLBM", "statistic"), by = "id") %>%
    dplyr::mutate(
      name            = unname(names_lut[id]),
      name            = ifelse(is.na(name), id, name),
      GEE_beta_std    = GEE_beta / sd_outcome_kg,
      GEE_se_std      = GEE_se / sd_outcome_kg,
      perkg_beta_std  = perkg_beta / sd_outcome_kg,
      perkg_se_std    = perkg_se / sd_outcome_kg,
      perLBM_beta_std = perLBM_beta / sd_outcome_lbm,
      perLBM_se_std   = perLBM_se / sd_outcome_lbm,
      # Share of the per-kg standardised effect left after rescaling to lean mass
      LBM_over_perkg_std_beta = perLBM_beta_std / perkg_beta_std
    )

  classify <- function(ref_fdr, ref_beta, new_fdr, new_beta) {
    ref_hit <- !is.na(ref_fdr) & ref_fdr < fdr_cutoff
    new_hit <- !is.na(new_fdr) & new_fdr < fdr_cutoff
    same_sign <- sign(ref_beta) == sign(new_beta)
    dplyr::case_when(
      ref_hit & new_hit & same_sign  ~ "Retained",
      ref_hit & is.na(new_beta)      ~ "Not tested",
      ref_hit & same_sign            ~ "Attenuated",
      ref_hit                        ~ "Sign flip",
      new_hit                        ~ "New in LBM",
      TRUE                           ~ "Neither"
    )
  }
  per_feature <- per_feature %>%
    dplyr::mutate(
      status_vs_GEE   = classify(GEE_FDR, GEE_beta, perLBM_FDR, perLBM_beta),
      status_vs_perkg = classify(perkg_FDR, perkg_beta, perLBM_FDR, perLBM_beta)
    ) %>%
    dplyr::relocate(id, name) %>%
    dplyr::arrange(GEE_p)
  colnames(per_feature)[colnames(per_feature) == "id"] <- id_col

  hits <- function(prefix) {
    fdr <- per_feature[[paste0(prefix, "_FDR")]]
    per_feature[[id_col]][!is.na(fdr) & fdr < fdr_cutoff]
  }
  h <- list(GEE = hits("GEE"), perkg = hits("perkg"), perLBM = hits("perLBM"))
  lbl <- function(ids) lbm_sensitivity_count_label(ids, setNames(per_feature$name, per_feature[[id_col]]), unit_names)
  spearman <- function(a, b) {
    x <- per_feature[[a]]; y <- per_feature[[b]]
    ok <- is.finite(x) & is.finite(y)
    stats::cor(x[ok], y[ok], method = "spearman")
  }
  sign_agree <- function(ref, new) {
    ids <- h[[ref]]
    rows <- per_feature[per_feature[[id_col]] %in% ids, ]
    mean(sign(rows[[paste0(ref, "_beta")]]) == sign(rows[[paste0(new, "_beta")]]), na.rm = TRUE)
  }
  med_ratio <- function(ref) {
    rows <- per_feature[per_feature[[id_col]] %in% h[[ref]], ]
    stats::median(abs(rows$perLBM_beta_std) / abs(rows[[paste0(ref, "_beta_std")]]), na.rm = TRUE)
  }

  summary_df <- tibble::tribble(
    ~Measure, ~Value,
    paste0("Hits, FDR < ", fdr_cutoff, ": GEE Baseline term"),        lbl(h$GEE),
    paste0("Hits, FDR < ", fdr_cutoff, ": OLS VO2peak per kg"),       lbl(h$perkg),
    paste0("Hits, FDR < ", fdr_cutoff, ": OLS VO2peak per kg LBM"),   lbl(h$perLBM),
    "GEE hits also significant per kg LBM",                            lbl(intersect(h$GEE, h$perLBM)),
    "GEE hits not significant per kg LBM",                             lbl(setdiff(h$GEE, h$perLBM)),
    "Per-kg OLS hits also significant per kg LBM",                     lbl(intersect(h$perkg, h$perLBM)),
    "Per-kg OLS hits lost per kg LBM",                                 lbl(setdiff(h$perkg, h$perLBM)),
    "Per kg LBM hits that are not GEE hits",                           lbl(setdiff(h$perLBM, h$GEE)),
    "Spearman rho, GEE z vs per-kg OLS t",                             sprintf("%.3f", spearman("GEE_stat", "perkg_stat")),
    "Spearman rho, GEE z vs per-LBM OLS t",                            sprintf("%.3f", spearman("GEE_stat", "perLBM_stat")),
    "Spearman rho, per-kg OLS t vs per-LBM OLS t",                     sprintf("%.3f", spearman("perkg_stat", "perLBM_stat")),
    "Sign agreement of GEE hits, per-LBM vs GEE",                      sprintf("%.1f%%", 100 * sign_agree("GEE", "perLBM")),
    "Median |beta_std| per-LBM / GEE, among GEE hits",                 sprintf("%.2f", med_ratio("GEE")),
    "Median |beta_std| per-LBM / per-kg, among per-kg hits",           sprintf("%.2f", med_ratio("perkg"))
  )

  status_counts <- dplyr::bind_rows(
    per_feature %>% dplyr::count(comparison = "per-LBM OLS vs GEE Baseline", status = status_vs_GEE),
    per_feature %>% dplyr::count(comparison = "per-LBM OLS vs per-kg OLS",   status = status_vs_perkg)
  ) %>% dplyr::rename(n_features = n)

  list(per_feature = per_feature, summary = summary_df, status_counts = status_counts, hits = h)
}

run_lbm_sensitivity_fits <- function(df, patient_meta, covars, id_col, measurement_col,
                                     output_dir, report_file, script_label,
                                     feature_mapping = NULL) {
  # Fit the two Baseline OLS models of the lean-mass sensitivity analysis on the same patients:
  #   VO2peak_Baseline     ~ feature + covars  (per kg total mass)
  #   VO2peak_LBM_Baseline ~ feature + covars  (per kg lean mass)
  # patient_meta must already be restricted to patients with VO2peak_LBM_Baseline.
  fits <- list(
    perkg  = list(label = "Baseline_VO2peak_perkg",  outcome = "VO2peak_Baseline"),
    perLBM = list(label = "Baseline_VO2peak_perLBM", outcome = "VO2peak_LBM_Baseline")
  )

  out_resid <- file.path(output_dir, "Residual_Diagnostics"); ensure_dir(out_resid)
  out_phist <- file.path(output_dir, "PValue_Histograms");    ensure_dir(out_phist)
  out_beta  <- file.path(output_dir, "Beta_Distributions");   ensure_dir(out_beta)

  results <- list(); residual_summaries <- list()
  for (nm in names(fits)) {
    f <- fits[[nm]]
    res <- run_regression_contrast(df, patient_meta, f$label, f$outcome, covars,
                                   id_col = id_col, measurement_col = measurement_col,
                                   visit_filter = "Baseline", impute_covars = FALSE,
                                   return_statistic = TRUE)
    results[[nm]] <- res
    residual_summaries[[f$label]] <- run_contrast_residual_diagnostics(
      df, patient_meta, f$label, f$outcome, covars,
      output_dir = out_resid, report_file = report_file,
      id_col = id_col, measurement_col = measurement_col, visit_filter = "Baseline",
      impute_covars = FALSE, feature_mapping = feature_mapping)
    pvalue_histogram(res$p, out_phist, f$label)
    plot_beta_distribution(res, out_beta, f$label,
                           feat_type = if (id_col == "OlinkID") "Protein" else "Metabolite")
    write.xlsx(res, file.path(output_dir, paste0("Linear_Regression_Results_", f$label, ".xlsx")),
               sheetName = "Baseline", rowNames = FALSE)
  }
  append_residual_summary_table(report_file, residual_summaries)
  results
}

write_lbm_sensitivity_cohort_report <- function(patient_meta_all, patient_meta_lbm, report_file,
                                                gee_reference_path, gee_reference_note) {
  # Cohort and outcome description for the lean-mass sensitivity report
  arm_counts <- function(m) paste(names(table(m$TRANSPLANT_TYPE)), table(m$TRANSPLANT_TYPE), sep = " ", collapse = ", ")
  sex_counts <- function(m) paste(names(table(m$gender)), table(m$gender), sep = " ", collapse = ", ")
  with_bl <- patient_meta_all %>% dplyr::filter(!is.na(VO2peak_Baseline))
  dropped <- with_bl %>% dplyr::filter(is.na(VO2peak_LBM_Baseline))
  desc <- function(x) sprintf("mean %.2f, SD %.2f, range %.1f-%.1f", mean(x), stats::sd(x), min(x), max(x))

  append_report_line(report_file, "Cohort")
  append_report_line(report_file, sprintf("  Patients with Baseline VO2peak: %d (%s)", nrow(with_bl), arm_counts(with_bl)))
  append_report_line(report_file, sprintf("  With bioimpedance LBM and weight (analysed): %d (%s; %s)",
                                          nrow(patient_meta_lbm), arm_counts(patient_meta_lbm), sex_counts(patient_meta_lbm)))
  append_report_line(report_file, sprintf("  Excluded for missing LBM or weight: %d (%s)", nrow(dropped),
                                          if (nrow(dropped) > 0) arm_counts(dropped) else "none"))
  append_report_line(report_file, "")
  append_report_line(report_file, "Outcomes in the analysed patients")
  append_report_line(report_file, paste0("  VO2peak per kg total mass (mL/kg/min): ", desc(patient_meta_lbm$VO2peak_Baseline)))
  append_report_line(report_file, paste0("  VO2peak per kg lean mass (mL/kg LBM/min): ", desc(patient_meta_lbm$VO2peak_LBM_Baseline)))
  append_report_line(report_file, paste0("  Absolute VO2peak (mL/min): ", desc(patient_meta_lbm$VO2peak_abs_Baseline)))
  append_report_line(report_file, sprintf("  Pearson r, per-kg vs per-LBM VO2peak: %.3f",
                                          stats::cor(patient_meta_lbm$VO2peak_Baseline, patient_meta_lbm$VO2peak_LBM_Baseline)))
  append_report_line(report_file, "")
  append_report_line(report_file, paste0("GEE reference: ", gee_reference_path))
  append_report_line(report_file, paste0("  ", gee_reference_note))
  append_report_line(report_file, "")
}

append_lbm_sensitivity_summary <- function(report_file, comparison) {
  append_report_line(report_file, strrep("=", 78))
  append_report_line(report_file, "COMPARISON: GEE BASELINE TERM vs OLS PER KG vs OLS PER KG LEAN MASS")
  append_report_line(report_file, strrep("=", 78))
  w <- max(nchar(comparison$summary$Measure))
  for (i in seq_len(nrow(comparison$summary))) {
    append_report_line(report_file, sprintf(paste0("  %-", w, "s  %s"),
                                            comparison$summary$Measure[i], comparison$summary$Value[i]))
  }
  append_report_line(report_file, "")
  append_report_line(report_file, "Status counts (features):")
  for (i in seq_len(nrow(comparison$status_counts))) {
    r <- comparison$status_counts[i, ]
    append_report_line(report_file, sprintf("  %-30s %-12s %d", r$comparison, r$status, r$n_features))
  }
  append_report_line(report_file, "")
}

write_lbm_sensitivity_workbook <- function(comparison, file, fdr_cutoff = 0.05) {
  gee_hits <- comparison$per_feature %>%
    dplyr::filter(!is.na(GEE_FDR), GEE_FDR < fdr_cutoff) %>%
    dplyr::arrange(status_vs_GEE, GEE_p)
  write.xlsx(list(summary       = comparison$summary,
                  status_counts = comparison$status_counts,
                  GEE_hits_status = gee_hits,
                  per_feature   = comparison$per_feature),
             file, rowNames = FALSE)
  message("Saved: ", file)
}


build_data_for_pca <- function(data_df, patient_metadata_df_final, id_colname="OlinkID") {
  # Build sample metadata from PTID_visit column names and join TRANSPLANT_TYPE, for PCAs
  sample_cols <- setdiff(names(data_df), id_colname)
  sample_meta <- tibble::tibble(sample_id = sample_cols) %>%
    tidyr::separate(sample_id, into = c("PTID", "visit"), sep = "_", remove = FALSE, extra = "merge", fill = "right") %>%
    mutate(PTID = sub("^X", "", PTID)) %>%  # Remove leading X if present
    mutate(PTID = as.integer(PTID)) %>%
    dplyr::left_join(
      patient_metadata_df_final %>% dplyr::select(PTID, TRANSPLANT_TYPE, gender, VO2peak_Baseline, VO2peak_6m, VO2peak_12m, delta_VO2peak_6m_Baseline, delta_VO2peak_12m_Baseline, BMI, PBF, PSMM),
      by = "PTID"
    ) %>%
    dplyr::mutate(
      gender = dplyr::recode(gender, "M" = "Male", "F" = "Female"),
      VO2peak_visit_specific = dplyr::case_when(
        visit == "Baseline" ~ VO2peak_Baseline,
        visit == "6m"       ~ VO2peak_6m,
        visit == "12m"      ~ VO2peak_12m,
        TRUE ~ NA_real_
      ),
      delta_VO2peak_visit_specific = dplyr::case_when(
        visit == "Baseline" ~ 0,
        visit == "6m"       ~ delta_VO2peak_6m_Baseline,
        visit == "12m"      ~ delta_VO2peak_12m_Baseline,
        TRUE ~ NA_real_
      )
    )

    return(sample_meta)
}


run_all_pca_plot_generation <- function(data_df, sample_meta, output_dir, filename_suffix, subset_HCT_type, font_size, outcome_var = "VO2peak", id_colname = "OlinkID", file_prefix = "proteomics_pca") {
  # Run generation of PCA plots

  # Color points by visit
  generate_pca_plot(
    data_df = data_df,
    sample_meta = sample_meta,
    color_by = "visit",
    filename = file.path(output_dir, paste0(file_prefix, "_postfiltering_by_visit", filename_suffix, ".png")),
    text_size = font_size*0.6,
    point_size = 3,
    colors = timepoint_palette,
    legend_title = "Timepoint",
    id_colname = id_colname
  )

  # Color points by TRANSPLANT_TYPE
  if (subset_HCT_type == "ALL") {
  generate_pca_plot(
    data_df = data_df,
    sample_meta = sample_meta,
    color_by = "TRANSPLANT_TYPE",
    filename = file.path(output_dir, paste0(file_prefix, "_postfiltering_by_transplant_type", filename_suffix, ".png")),
    text_size = font_size*0.6,
    point_size = 3,
    colors = c("ALLO" = "#5fa2b6", "AUTO" = "#0a3468"),
    legend_title = "HCT Type",
    id_colname = id_colname
  )
  }

  # Color points by outcome_var_Baseline
  generate_pca_plot(
    data_df = data_df,
    sample_meta = sample_meta,
    color_by = paste0(outcome_var, "_Baseline"),
    legend_title = vo2_label(paste0("Baseline ", outcome_var)),
    filename = file.path(output_dir, paste0(file_prefix, "_postfiltering_by_", tolower(outcome_var), "_baseline", filename_suffix, ".png")),
    text_size = font_size*0.6,
    point_size = 3,
    dramatic_color_scale = TRUE,
    id_colname = id_colname
  )

  # Color points by gender
  generate_pca_plot(
    data_df = data_df,
    sample_meta = sample_meta,
    color_by = "gender",
    filename = file.path(output_dir, paste0(file_prefix, "_postfiltering_by_gender", filename_suffix, ".png")),
    text_size = font_size*0.6,
    point_size = 3,
    legend_title = "Sex",
    id_colname = id_colname
  )
}


###
# Residual Diagnostic functions
###
prepare_regression_model_data <- function(df, patient_meta, outcome_var, covars,
                                          measurement_col = "NPX_mean",
                                          visit_filter    = NULL,
                                          impute_covars   = FALSE) {
  # Model frame construction

  if (!is.null(visit_filter)) {
    d <- df %>% filter(visit == visit_filter)
  } else {
    d <- df
  }

  if (nrow(d) == 0) return(NULL)

  d <- d %>%
    left_join(patient_meta, by = "PTID") %>%
    mutate(across(any_of(c("gender", "Diabetes", "Hypertension")), factor)) %>%
    filter(!is.na(.data[[outcome_var]]))

  for (cv in covars) {
    if (cv %in% colnames(d) && is.character(d[[cv]])) d[[cv]] <- factor(d[[cv]])
  }

  if (nrow(d) == 0) return(NULL)

  valid_covars <- covars[sapply(d[covars], function(x) mean(is.na(x)) <= 0.5)]

  if (impute_covars) {
    for (cv in valid_covars) {
      if (is.factor(d[[cv]])) {
        d[[cv]] <- impute_factor_mode(d[[cv]])
      } else {
        d[[cv]] <- impute_numeric_mean(d[[cv]])
      }
    }
  }

  names(d)[names(d) == measurement_col] <- "feature_value"

  list(data = d, covars = valid_covars)
}


prepare_regression_model_data_delta <- function(deltas_df, patient_meta, outcome_var,
                                                covars, delta_col) {
  # Mirrors run_regression_contrast_delta(). Covariates are always imputed here,
  # matching the delta pipeline.

  d <- deltas_df %>%
    left_join(patient_meta, by = "PTID") %>%
    mutate(across(any_of(c("gender", "Diabetes", "Hypertension")), factor)) %>%
    filter(!is.na(.data[[outcome_var]]))

  for (cv in covars) {
    if (cv %in% colnames(d) && is.character(d[[cv]])) d[[cv]] <- factor(d[[cv]])
  }

  if (nrow(d) == 0) return(NULL)

  valid_covars <- covars[sapply(d[covars], function(x) mean(is.na(x)) <= 0.5)]

  for (cv in valid_covars) {
    if (is.factor(d[[cv]])) {
      d[[cv]] <- impute_factor_mode(d[[cv]])
    } else {
      d[[cv]] <- impute_numeric_mean(d[[cv]])
    }
  }

  names(d)[names(d) == delta_col] <- "feature_value"

  list(data = d, covars = valid_covars)
}


build_feature_model <- function(df, outcome_var, covars,
                                predictor_col      = "feature_value",
                                impute_measurement = FALSE) {
  # Fits the same model as fit_one_feature() / fit_one_feature_delta() and
  # returns the fit alongside the rows actually used, so that residuals stay
  # aligned with patient IDs.
  # Returns list(fit=, data=, covars_used=, n_imputed=) or NULL.

  if (nrow(df) < 3) return(NULL)

  d <- df
  d$OUTCOME   <- d[[outcome_var]]
  d$PREDICTOR <- d[[predictor_col]]

  n_imputed <- sum(is.na(d$PREDICTOR))
  if (impute_measurement && n_imputed > 0) {
    if (all(is.na(d$PREDICTOR))) return(NULL)
    d$PREDICTOR[is.na(d$PREDICTOR)] <- min(d$PREDICTOR, na.rm = TRUE)
  }

  keep <- character(0)
  if (length(covars) > 0) {
    keep <- covars[sapply(d[covars], function(x) {
      if (is.factor(x) || is.character(x)) return(length(unique(stats::na.omit(x))) > 1)
      stats::sd(x, na.rm = TRUE) > 0
    })]
  }

  ok <- stats::complete.cases(d[, c("OUTCOME", "PREDICTOR", keep), drop = FALSE])
  d  <- d[ok, , drop = FALSE]
  if (nrow(d) < 3) return(NULL)
  if (stats::sd(d$PREDICTOR) == 0) return(NULL)

  form <- stats::as.formula(
    if (length(keep) == 0) "OUTCOME ~ PREDICTOR"
    else paste("OUTCOME ~ PREDICTOR +", paste(keep, collapse = " + "))
  )

  fit <- try(stats::lm(form, data = d), silent = TRUE)
  if (inherits(fit, "try-error")) return(NULL)
  if (stats::df.residual(fit) < 2) return(NULL)

  list(fit = fit, data = d, covars_used = keep, n_imputed = n_imputed)
}


###
# Self-contained assumption tests (avoids adding lmtest / car dependencies)
###
breusch_pagan_p <- function(fit) {
  # Koenker's studentised Breusch-Pagan test. H0: constant residual variance.
  X <- stats::model.matrix(fit)
  if (ncol(X) < 2) return(NA_real_)
  aux_df <- as.data.frame(X[, -1, drop = FALSE])
  colnames(aux_df) <- paste0("v", seq_len(ncol(aux_df)))
  aux_df$u2 <- stats::residuals(fit)^2
  aux <- try(stats::lm(u2 ~ ., data = aux_df), silent = TRUE)
  if (inherits(aux, "try-error")) return(NA_real_)
  r2 <- summary(aux)$r.squared
  if (!is.finite(r2)) return(NA_real_)
  stats::pchisq(nrow(X) * r2, df = ncol(X) - 1, lower.tail = FALSE)
}


reset_test_p <- function(fit) {
  # Ramsey RESET (powers = 2). H0: model is linear in the predictors.
  md <- fit$model
  if (is.null(md) || nrow(md) < (length(stats::coef(fit)) + 3)) return(NA_real_)
  md$.fit2 <- stats::fitted(fit)^2
  fit2 <- try(stats::lm(stats::update(stats::formula(fit), . ~ . + .fit2), data = md),
              silent = TRUE)
  if (inherits(fit2, "try-error")) return(NA_real_)
  a <- try(stats::anova(fit, fit2), silent = TRUE)
  if (inherits(a, "try-error")) return(NA_real_)
  a[["Pr(>F)"]][2]
}


vif_for_term <- function(fit, term = "PREDICTOR") {
  # Variance inflation factor for a single model term.
  X <- stats::model.matrix(fit)
  X <- X[, colnames(X) != "(Intercept)", drop = FALSE]
  if (ncol(X) < 2 || !(term %in% colnames(X))) return(NA_real_)
  j <- which(colnames(X) == term)
  aux <- try(stats::lm(X[, j] ~ X[, -j, drop = FALSE]), silent = TRUE)
  if (inherits(aux, "try-error")) return(NA_real_)
  r2 <- summary(aux)$r.squared
  if (!is.finite(r2) || r2 >= 1) return(Inf)
  1 / (1 - r2)
}


moment_skewness <- function(x) {
  x <- x[is.finite(x)]
  n <- length(x)
  if (n < 3) return(NA_real_)
  m <- mean(x)
  s <- sqrt(sum((x - m)^2) / n)
  if (s == 0) return(NA_real_)
  sum((x - m)^3) / (n * s^3)
}


moment_kurtosis <- function(x) {
  # Excess kurtosis (0 = normal).
  x <- x[is.finite(x)]
  n <- length(x)
  if (n < 4) return(NA_real_)
  m <- mean(x)
  s <- sqrt(sum((x - m)^2) / n)
  if (s == 0) return(NA_real_)
  sum((x - m)^4) / (n * s^4) - 3
}

###
# Per-model diagnostics
###
diagnose_one_model <- function(df, outcome_var, covars,
                               predictor_col      = "feature_value",
                               subject_col        = "PTID",
                               impute_measurement = FALSE,
                               cooks_multiplier   = 4,
                               robust_se          = use_hc3_robust_se_enabled()) {
  # One row of residual / assumption / influence metrics for a single feature.

  na_ret <- data.frame(
    n = NA_integer_, df_residual = NA_integer_, beta = NA_real_, p = NA_real_,
    partial_r2 = NA_real_, shapiro_p = NA_real_,
    resid_skewness = NA_real_, resid_kurtosis = NA_real_,
    bp_p = NA_real_, reset_p = NA_real_, vif_predictor = NA_real_,
    max_cooks = NA_real_, n_influential = NA_integer_,
    loo_sign_flip = NA, influential_subjects = NA_character_,
    stringsAsFactors = FALSE
  )

  bm <- build_feature_model(df, outcome_var, covars,
                            predictor_col      = predictor_col,
                            impute_measurement = impute_measurement)
  if (is.null(bm)) return(na_ret)

  fit <- bm$fit
  d   <- bm$data
  cf  <- summary(fit)$coefficients
  if (!"PREDICTOR" %in% rownames(cf)) return(na_ret)

  n   <- nrow(d)
  dfr <- stats::df.residual(fit)
  r   <- stats::residuals(fit)

  sh_p <- if (n >= 3 && n <= 5000 && stats::sd(r) > 0) {
    tryCatch(stats::shapiro.test(r)$p.value, error = function(e) NA_real_)
  } else NA_real_

  cd <- tryCatch(stats::cooks.distance(fit), error = function(e) rep(NA_real_, n))

  # Record WHICH patients are influential, so influence can be tallied across
  # features afterwards: a patient flagged in many models is a global outlier
  # rather than feature-specific noise.
  infl_idx <- which(is.finite(cd) & cd > cooks_multiplier / n)
  subj <- if (subject_col %in% colnames(d)) as.character(d[[subject_col]]) else as.character(seq_len(n))

  # partial R2 stays on the classical t: t^2 / (t^2 + df) is an OLS
  # variance-decomposition identity, not an inferential quantity, so it is not
  # affected by the choice of standard error. The p-value, which IS inferential,
  # follows the same HC3 setting as fit_one_feature() so that the significance
  # counts in this report match the exported results tables.
  est <- lm_term_estimate(fit, "PREDICTOR", robust_se = robust_se)
  if (is.null(est)) return(na_ret)
  beta  <- est$beta
  t_val <- est$statistic_ols
  p_val <- est$p

  # dfbeta(fit) = beta - beta_(i), so leave-one-out coefficients are available
  # without refitting: this detects associations driven by a single patient.
  dfb  <- tryCatch(stats::dfbeta(fit), error = function(e) NULL)
  sign_flip <- if (!is.null(dfb) && "PREDICTOR" %in% colnames(dfb)) {
    any(sign(beta - dfb[, "PREDICTOR"]) != sign(beta), na.rm = TRUE)
  } else NA

  data.frame(
    n              = n,
    df_residual    = dfr,
    beta           = beta,
    p              = p_val,
    partial_r2     = if (is.finite(t_val)) t_val^2 / (t_val^2 + dfr) else NA_real_,
    shapiro_p      = sh_p,
    resid_skewness = moment_skewness(r),
    resid_kurtosis = moment_kurtosis(r),
    bp_p           = breusch_pagan_p(fit),
    reset_p        = reset_test_p(fit),
    vif_predictor  = vif_for_term(fit, "PREDICTOR"),
    max_cooks      = suppressWarnings(max(cd, na.rm = TRUE)),
    n_influential  = length(infl_idx),
    loo_sign_flip  = sign_flip,
    influential_subjects = if (length(infl_idx) > 0) paste(subj[infl_idx], collapse = ";") else "",
    stringsAsFactors = FALSE
  )
}


run_residual_diagnostics <- function(model_data, outcome_var, covars, label,
                                     id_col             = "OlinkID",
                                     predictor_col      = "feature_value",
                                     subject_col        = "PTID",
                                     impute_measurement = FALSE) {
  # Per-feature diagnostics across all features in a contrast.

  if (is.null(model_data) || nrow(model_data) == 0) return(NULL)

  message("Running residual diagnostics for: ", label)

  model_data %>%
    group_by(across(all_of(id_col))) %>%
    group_modify(~diagnose_one_model(.x, outcome_var, covars,
                                     predictor_col      = predictor_col,
                                     subject_col        = subject_col,
                                     impute_measurement = impute_measurement)) %>%
    ungroup() %>%
    mutate(
      contrast    = label,
      p_FDR       = p.adjust(p,         method = "BH"),
      shapiro_FDR = p.adjust(shapiro_p, method = "BH"),
      bp_FDR      = p.adjust(bp_p,      method = "BH"),
      reset_FDR   = p.adjust(reset_p,   method = "BH")
    )
}


summarise_residual_diagnostics <- function(diag_df, label) {
  # One row per contrast: the "Summary_All_Contrasts" statistics.
  if (is.null(diag_df) || nrow(diag_df) == 0) return(NULL)

  frac <- function(x, thr = 0.05) 100 * mean(x < thr, na.rm = TRUE)

  data.frame(
    contrast              = label,
    n_models              = nrow(diag_df),
    n_models_fitted       = sum(!is.na(diag_df$beta)),
    median_n              = stats::median(diag_df$n, na.rm = TRUE),
    median_df_residual    = stats::median(diag_df$df_residual, na.rm = TRUE),
    pct_nonnormal_raw     = frac(diag_df$shapiro_p),
    pct_nonnormal_FDR     = frac(diag_df$shapiro_FDR),
    pct_heterosced_raw    = frac(diag_df$bp_p),
    pct_heterosced_FDR    = frac(diag_df$bp_FDR),
    pct_nonlinear_raw     = frac(diag_df$reset_p),
    pct_nonlinear_FDR     = frac(diag_df$reset_FDR),
    median_resid_skew     = stats::median(diag_df$resid_skewness, na.rm = TRUE),
    median_resid_kurtosis = stats::median(diag_df$resid_kurtosis, na.rm = TRUE),
    median_max_cooks      = stats::median(diag_df$max_cooks, na.rm = TRUE),
    pct_max_cooks_gt_1    = 100 * mean(diag_df$max_cooks > 1, na.rm = TRUE),
    # Deliberately NOT summarised: the fraction of models with any Cook's D
    # above the 4/n rule of thumb. At n ~ 220-270 that threshold is ~0.017, so
    # essentially every model contains some point above it and the figure is
    # ~100% regardless of whether influence is a real problem. Cook's D > 1 is
    # the interpretable absolute threshold; per-patient influence is reported
    # relative to the cohort baseline in the subject-influence plot instead.
    pct_vif_gt_5          = 100 * mean(diag_df$vif_predictor > 5, na.rm = TRUE),
    n_sig_FDR05           = sum(diag_df$p_FDR < 0.05, na.rm = TRUE),
    # Sign flips are only meaningful for features that are actually significant:
    # a near-zero coefficient flips sign trivially, so an all-feature figure is
    # dominated by null features and reads as instability where none exists.
    # That is why only the significant-subset version is reported.
    pct_loo_sign_flip_sig = if (sum(diag_df$p_FDR < 0.05, na.rm = TRUE) > 0) {
                              100 * mean(diag_df$loo_sign_flip[which(diag_df$p_FDR < 0.05)], na.rm = TRUE)
                            } else NA_real_,
    median_partial_r2     = stats::median(diag_df$partial_r2, na.rm = TRUE),
    stringsAsFactors      = FALSE
  )
}


run_lm_influence_sensitivity <- function(model_data, outcome_var, covars,
                                         diag_df, subject_tally,
                                         id_col             = "OlinkID",
                                         predictor_col      = "feature_value",
                                         subject_col        = "PTID",
                                         impute_measurement = FALSE,
                                         pct_cutoff         = 50,
                                         fdr_cutoff         = 0.05,
                                         max_features       = 300,
                                         seed               = random_seed) {
  # Leave-patients-out sensitivity analysis for one linear-regression contrast.
  #
  # A patient flagged as influential (Cook's D > 4/n) in most of the per-feature
  # models is influential through the outcome or the covariates, not through any
  # one feature. This drops every patient above pct_cutoff, refits the features
  # the full analysis called significant, and reports how many of those findings
  # survive.
  #
  # Only significant features are refitted: whether null features stay null is
  # not informative, and refitting all of them would multiply runtime for no
  # added evidence.
  #
  # The refit reuses build_feature_model() and lm_term_estimate(), the same
  # model builder and estimator the diagnostics used, so the comparison is
  # like-for-like and follows the HC3 toggle automatically.

  if (is.null(subject_tally) || nrow(subject_tally) == 0) return(NULL)
  if (is.null(diag_df) || nrow(diag_df) == 0) return(NULL)

  subjects   <- unique(as.character(model_data[[subject_col]]))
  n_subjects <- length(subjects)
  excluded   <- as.character(subject_tally$PTID[subject_tally$pct_of_models > pct_cutoff])

  # Computed before any early return so the report is correct even when no
  # feature is significant and nothing is refitted.
  out <- list(
    pct_cutoff            = pct_cutoff,
    fdr_cutoff            = fdr_cutoff,
    excluded              = excluded,
    n_excluded            = length(excluded),
    n_subjects            = n_subjects,
    n_subjects_remaining  = sum(!subjects %in% excluded),
    excluded_detail       = subject_tally[subject_tally$pct_of_models > pct_cutoff, , drop = FALSE],
    n_sig_full            = 0L,
    n_features_refit      = 0L,
    subsampled            = FALSE,
    pct_retained          = NA_real_,
    pct_sign_flip         = NA_real_,
    median_abs_pct_change = NA_real_,
    beta_cor              = NA_real_,
    per_feature           = NULL
  )

  # Nothing above the cutoff is a pass, not a failure: influence is spread
  # across the cohort and there is no concentrated dependence to test.
  if (length(excluded) == 0) return(out)

  if (!"p_FDR" %in% colnames(diag_df)) return(out)
  sig   <- diag_df[!is.na(diag_df$p_FDR) & diag_df$p_FDR < fdr_cutoff, , drop = FALSE]
  feats <- unique(as.character(sig[[id_col]]))
  out$n_sig_full <- length(feats)
  if (length(feats) == 0) return(out)   # nothing significant, nothing to test

  if (length(feats) > max_features) {
    set.seed(seed)
    feats <- sort(sample(feats, max_features))
    out$subsampled <- TRUE
  }

  reduced <- model_data[!(as.character(model_data[[subject_col]]) %in% excluded), , drop = FALSE]

  message("Influence sensitivity: refitting ", length(feats), " features without ",
          length(excluded), " high-influence patient(s)...")

  rows <- list()
  for (fid in feats) {
    sub <- reduced[as.character(reduced[[id_col]]) == fid, , drop = FALSE]
    if (nrow(sub) < 3) next
    bm <- build_feature_model(sub, outcome_var, covars,
                              predictor_col      = predictor_col,
                              impute_measurement = impute_measurement)
    if (is.null(bm)) next
    est <- lm_term_estimate(bm$fit, "PREDICTOR")
    if (is.null(est)) next
    rows[[length(rows) + 1]] <- data.frame(
      feature_id = as.character(fid), n_excl = nrow(bm$data),
      beta_excl = est$beta, p_excl = est$p,
      stringsAsFactors = FALSE, row.names = NULL)
  }

  if (length(rows) == 0) return(out)
  red_df <- do.call(rbind, rows)

  full_df <- data.frame(
    feature_id = as.character(diag_df[[id_col]]),
    beta_full  = diag_df$beta,
    p_full     = diag_df$p,
    FDR_full   = diag_df$p_FDR,
    stringsAsFactors = FALSE, row.names = NULL)

  cmp <- merge(full_df, red_df, by = "feature_id")
  cmp <- cmp[is.finite(cmp$beta_full) & is.finite(cmp$beta_excl) & is.finite(cmp$p_excl), , drop = FALSE]
  if (nrow(cmp) == 0) return(out)

  names(cmp)[names(cmp) == "feature_id"] <- id_col
  out$per_feature      <- cmp
  out$n_features_refit <- nrow(cmp)

  # Retention is judged on raw p < 0.05, not FDR: the refit covers only the
  # significant subset, so a BH correction over it is not comparable to the
  # full-scan FDR that selected the subset in the first place.
  out$pct_retained  <- 100 * mean(cmp$p_excl < 0.05, na.rm = TRUE)
  out$pct_sign_flip <- 100 * mean(sign(cmp$beta_excl) != sign(cmp$beta_full), na.rm = TRUE)
  out$median_abs_pct_change <- 100 * stats::median(
    abs(cmp$beta_excl - cmp$beta_full) / pmax(abs(cmp$beta_full), .Machine$double.eps),
    na.rm = TRUE)
  out$beta_cor <- if (nrow(cmp) >= 3) {
    suppressWarnings(stats::cor(cmp$beta_full, cmp$beta_excl))
  } else NA_real_

  out
}


###
# Subject-level influence
###
tally_subject_influence <- function(diag_df, n_subjects = NULL) {
  # How often is each patient flagged as influential (Cook's D > 4/n) across all
  # feature models? A patient standing well above the cohort average is a global
  # outlier and warrants a sensitivity analysis, not a per-protein explanation.
  if (is.null(diag_df) || nrow(diag_df) == 0) return(NULL)

  ids <- diag_df$influential_subjects
  ids <- ids[!is.na(ids) & nzchar(ids)]
  if (length(ids) == 0) return(NULL)

  n_fitted <- sum(!is.na(diag_df$beta))
  if (n_fitted == 0) return(NULL)

  tally <- data.frame(PTID = unlist(strsplit(ids, ";")), stringsAsFactors = FALSE) %>%
    dplyr::count(PTID, name = "n_models_influential") %>%
    mutate(pct_of_models = 100 * n_models_influential / n_fitted) %>%
    arrange(desc(n_models_influential))

  # Cohort baseline: average over every patient in the contrast, including those
  # never flagged. Averaging over flagged patients only would inflate the
  # reference and hide a single genuine outlier.
  if (is.null(n_subjects) || !is.finite(n_subjects) || n_subjects < 1) n_subjects <- nrow(tally)
  attr(tally, "baseline_pct") <- sum(tally$n_models_influential) / (n_subjects * n_fitted) * 100
  attr(tally, "n_subjects") <- n_subjects
  tally
}


plot_subject_influence <- function(subject_tally, output_dir, label,
                                   filename_suffix = "",
                                   font_size       = 14,
                                   top_n           = 25) {
  # Horizontal bar chart of the most frequently influential patients. The dashed
  # line marks the cohort mean, which matters because the Cook's D > 4/n rule
  # flags points readily at large n: what identifies a problem patient is
  # standing well ABOVE the cohort baseline, not the absolute percentage.
  if (is.null(subject_tally) || nrow(subject_tally) == 0) return(NULL)

  baseline <- attr(subject_tally, "baseline_pct")
  if (is.null(baseline)) baseline <- mean(subject_tally$pct_of_models, na.rm = TRUE)

  d <- head(subject_tally, top_n) %>%
    mutate(PTID = factor(PTID, levels = rev(PTID)))

  p <- ggplot(d, aes(x = PTID, y = pct_of_models)) +
    geom_col(fill = blue_plot_color) +
    geom_hline(yintercept = baseline, linetype = "dashed", color = red_plot_color) +
    coord_flip() +
    labs(
      title    = paste0("Subject influence: ", label),
      subtitle = paste0("Dashed line = cohort mean (",
                        formatC(baseline, format = "f", digits = 1), "%)"),
      x = "Patient ID",
      y = "% of feature models where patient is influential (Cook's D > 4/n)"
    ) +
    theme_minimal(base_size = font_size)

  fname <- file.path(output_dir,
                     paste0("Diagnostic_Subject_Influence_", label, filename_suffix, ".png"))
  ggsave(filename = fname, plot = p, width = 8,
         height = max(4, nrow(d) * 0.25 + 2), dpi = 600)
  invisible(fname)
}


append_subject_influence_stats <- function(report_file, subject_tally, top_n = 10) {
  # Lists the patients furthest above the cohort baseline.
  if (is.null(subject_tally) || nrow(subject_tally) == 0) {
    append_report_line(report_file, "  Subject influence        : no influential patients flagged")
    return(invisible(NULL))
  }

  baseline <- attr(subject_tally, "baseline_pct")
  if (is.null(baseline)) baseline <- mean(subject_tally$pct_of_models, na.rm = TRUE)
  n_subjects <- attr(subject_tally, "n_subjects")
  top <- head(subject_tally, top_n)

  append_report_line(report_file, "  Subject influence (Cook's D > 4/n, tallied across features)")
  append_report_line(report_file, paste0("    Patients flagged >=1x  : ", nrow(subject_tally),
                                         if (!is.null(n_subjects)) paste0(" of ", n_subjects) else ""))
  append_report_line(report_file, paste0("    Cohort mean            : ",
                                         formatC(baseline, format = "f", digits = 2), "% of models"))
  append_report_line(report_file, paste0("    Most influential patients (top ", nrow(top), "):"))
  for (i in seq_len(nrow(top))) {
    append_report_line(report_file, paste0(
      "      ", formatC(top$PTID[i], width = -12),
      formatC(top$pct_of_models[i], format = "f", digits = 2), "% of models  (",
      top$n_models_influential[i], " models, ",
      formatC(top$pct_of_models[i] / baseline, format = "f", digits = 1), "x cohort mean)"))
  }
  append_report_line(report_file,
                     "    Patients far above the cohort mean warrant a sensitivity analysis.")
  invisible(NULL)
}


###
# QQ plots
###
qq_plot_residuals <- function(residuals_vec, output_dir, label,
                              filename_suffix = "",
                              title           = NULL,
                              subtitle        = NULL,
                              envelope        = FALSE,
                              n_sim           = 500,
                              font_size       = 10,
                              filename_stem   = "QQ_Residuals") {
  # Normal QQ plot of standardised residuals. When envelope = TRUE a 95%
  # pointwise simulation band is drawn, which prevents over-reading the
  # ordinary wobble in the extreme order statistics.

  r <- residuals_vec[is.finite(residuals_vec)]
  if (length(r) < 5) {
    message("Too few residuals for QQ plot: ", label)
    return(NULL)
  }

  n  <- length(r)
  qq <- stats::qqnorm(r, plot.it = FALSE)
  df <- data.frame(theoretical = qq$x, sample = qq$y)[order(qq$x), ]

  p <- ggplot(df, aes(x = theoretical, y = sample))

  if (envelope && n <= 5000) {
    sim <- replicate(n_sim, sort(stats::rnorm(n)))
    band <- data.frame(
      theoretical = sort(qq$x),
      lo = apply(sim, 1, stats::quantile, probs = 0.025),
      hi = apply(sim, 1, stats::quantile, probs = 0.975)
    )
    p <- p +
      geom_ribbon(data = band, aes(x = theoretical, ymin = lo, ymax = hi),
                  inherit.aes = FALSE, fill = "grey80", alpha = 0.6)
  }

  p <- p +
    geom_abline(slope = 1, intercept = 0, color = blue_plot_color, linewidth = 1) +
    geom_point(size = 1.4, alpha = 0.6, color = "grey20") +
    labs(
      title    = title,
      subtitle = subtitle,
      x        = "Theoretical quantiles",
      y        = "Standardized residuals"
    ) +
    theme_minimal(base_size = font_size) +
    theme(
      plot.title    = element_text(face = "bold", size = font_size),
      plot.subtitle = element_text(size = font_size),
      axis.title.x  = element_text(size = font_size),
      axis.title.y  = element_text(size = font_size)
    )

  fname <- file.path(output_dir, paste0(filename_stem, "_", label, filename_suffix, ".png"))
  ggsave(filename = fname, plot = p, width = 6, height = 5.5, dpi = 600)
  invisible(fname)
}


qq_plot_top_features <- function(model_data, feature_ids, outcome_var, covars,
                                 output_dir, label,
                                 id_col             = "OlinkID",
                                 predictor_col      = "feature_value",
                                 impute_measurement = FALSE,
                                 filename_suffix    = "",
                                 font_size          = 8,
                                 feature_mapping    = NULL) {
  # Faceted QQ plots for a handful of individual feature models (typically the
  # strongest associations), so that per-model residual behaviour can be shown
  # alongside the pooled QQ plot.

  if (length(feature_ids) == 0) return(NULL)

  qq_list <- list()
  for (fid in feature_ids) {
    d <- model_data[model_data[[id_col]] == fid, , drop = FALSE]
    bm <- build_feature_model(d, outcome_var, covars,
                              predictor_col      = predictor_col,
                              impute_measurement = impute_measurement)
    if (is.null(bm)) next
    r <- stats::rstandard(bm$fit)
    r <- r[is.finite(r)]
    if (length(r) < 5) next
    qq <- stats::qqnorm(r, plot.it = FALSE)

    nm <- fid
    if (!is.null(feature_mapping) && all(c(id_col, "SYMBOL") %in% colnames(feature_mapping))) {
      sym <- feature_mapping$SYMBOL[match(fid, feature_mapping[[id_col]])]
      if (!is.na(sym) && nzchar(sym)) nm <- paste0(sym, " (", fid, ")")
    }

    qq_list[[length(qq_list) + 1]] <- data.frame(
      feature = nm, theoretical = qq$x, sample = qq$y, stringsAsFactors = FALSE
    )
  }

  if (length(qq_list) == 0) return(NULL)
  qq_df <- bind_rows(qq_list)

  p <- ggplot(qq_df, aes(x = theoretical, y = sample)) +
    geom_abline(slope = 1, intercept = 0, color = blue_plot_color, linewidth = 0.8) +
    geom_point(size = 1.2, alpha = 0.7, color = "grey20") +
    facet_wrap(~feature, scales = "free") +
    labs(x = "Theoretical quantiles", y = "Standardized residuals") +
    theme_minimal(base_size = font_size)

  fname <- file.path(output_dir,
                     paste0("QQ_Residuals_TopFeatures_", label, filename_suffix, ".png"))
  ggsave(filename = fname, plot = p, width = 10, height = 7, dpi = 600)
  invisible(fname)
}


collect_pooled_standardized_residuals <- function(model_data, outcome_var, covars,
                                                  id_col             = "OlinkID",
                                                  predictor_col      = "feature_value",
                                                  impute_measurement = FALSE,
                                                  max_features       = 200) {
  # Pools standardised residuals across feature models. Standardisation makes
  # residuals comparable across features with different error variances.
  # A random subset of features is used to keep the plot and memory tractable.

  ids <- unique(model_data[[id_col]])
  if (length(ids) > max_features) ids <- sample(ids, max_features)

  out <- vector("list", length(ids))
  for (i in seq_along(ids)) {
    d <- model_data[model_data[[id_col]] == ids[i], , drop = FALSE]
    bm <- build_feature_model(d, outcome_var, covars,
                              predictor_col      = predictor_col,
                              impute_measurement = impute_measurement)
    if (is.null(bm)) next
    out[[i]] <- stats::rstandard(bm$fit)
  }

  r <- unlist(out, use.names = FALSE)
  r[is.finite(r)]
}


fit_backbone_model <- function(model_data, outcome_var, covars, subject_col = "PTID") {
  # The covariate-only model (outcome ~ covariates), one row per patient.
  # Every feature model shares this backbone, so residual structure here is
  # inherited by all of them.

  vars <- unique(c(subject_col, outcome_var, covars))
  vars <- vars[vars %in% colnames(model_data)]
  pat <- model_data %>%
    distinct(across(all_of(vars))) %>%
    filter(!is.na(.data[[outcome_var]]))

  if (nrow(pat) < 5) return(NULL)

  pat$OUTCOME <- pat[[outcome_var]]
  keep <- covars[covars %in% colnames(pat)]
  ok <- stats::complete.cases(pat[, c("OUTCOME", keep), drop = FALSE])
  pat <- pat[ok, , drop = FALSE]
  if (nrow(pat) < 5) return(NULL)

  form <- stats::as.formula(
    if (length(keep) == 0) "OUTCOME ~ 1"
    else paste("OUTCOME ~", paste(keep, collapse = " + "))
  )
  fit <- try(stats::lm(form, data = pat), silent = TRUE)
  if (inherits(fit, "try-error")) return(NULL)
  list(fit = fit, data = pat, covars_used = keep)
}


###
# report.txt writing
###
init_residual_report <- function(report_file, script_label, covars,
                                 subset_HCT_type = "ALL", overwrite = TRUE,
                                 se_description  = NULL) {
  # se_description: inference method named in the header. NULL describes the per-feature lm()
  # setting (HC3 or classical OLS).
  if (overwrite && file.exists(report_file)) file.remove(report_file)
  append_report_line(report_file, strrep("=", 78))
  append_report_line(report_file, "RESIDUAL ANALYSIS REPORT")
  append_report_line(report_file, script_label)
  append_report_line(report_file, strrep("=", 78))
  append_report_line(report_file, paste0("Generated: ", format(Sys.time(), "%Y-%m-%d %H:%M:%S")))
  append_report_line(report_file, paste0("HCT subset: ", subset_HCT_type))
  append_report_line(report_file, paste0("Covariates: ", paste(covars, collapse = ", ")))
  append_report_line(report_file, paste0("Standard errors: ",
    if (!is.null(se_description))    se_description
    else if (use_hc3_robust_se_enabled()) "heteroscedasticity-consistent (HC3)"
    else                             "classical OLS"))
  append_report_line(report_file, "")
  append_report_line(report_file, "One multivariable linear model is fitted per feature. Assumption")
  append_report_line(report_file, "statistics are therefore summarised across the feature set: with many")
  append_report_line(report_file, "models, ~5% are expected to yield p < 0.05 for any given test under the")
  append_report_line(report_file, "null, so percentages near 5 indicate the assumption holds.")
  append_report_line(report_file, "")
  append_report_line(report_file, "Compare each contrast against its covariate-only (backbone) model at the")
  append_report_line(report_file, "end of the block: where the backbone shows the same residual shape as the")
  append_report_line(report_file, "median feature model, the departure comes from the outcome and covariates")
  append_report_line(report_file, "rather than from the features, and no per-feature remedy applies.")
  append_report_line(report_file, "")
  invisible(report_file)
}


append_backbone_residual_stats <- function(report_file, backbone, label) {
  # Residual statistics for the covariate-only model.
  if (is.null(backbone)) return(invisible(NULL))
  fit <- backbone$fit
  r <- stats::residuals(fit)
  append_report_line(report_file, paste0("  Covariate-only (backbone) model: ",
                                         "n = ", nrow(backbone$data),
                                         ", R2 = ", round(summary(fit)$r.squared, 3)))
  append_report_line(report_file, paste0("    Shapiro-Wilk p     : ",
    if (length(r) >= 3 && length(r) <= 5000) signif(stats::shapiro.test(r)$p.value, 3) else NA))
  append_report_line(report_file, paste0("    Breusch-Pagan p    : ", signif(breusch_pagan_p(fit), 3)))
  append_report_line(report_file, paste0("    RESET p            : ", signif(reset_test_p(fit), 3)))
  append_report_line(report_file, paste0("    Residual skewness  : ", round(moment_skewness(r), 3)))
  append_report_line(report_file, paste0("    Residual kurtosis  : ", round(moment_kurtosis(r), 3)))
  invisible(NULL)
}


append_contrast_residual_block <- function(report_file, summary_row) {
  # Human-readable per-contrast block.
  if (is.null(summary_row)) return(invisible(NULL))
  s <- summary_row
  fmt <- function(x, d = 2) if (is.na(x)) "NA" else formatC(x, format = "f", digits = d)

  append_report_line(report_file, strrep("-", 78))
  append_report_line(report_file, paste0("CONTRAST: ", s$contrast))
  append_report_line(report_file, strrep("-", 78))
  append_report_line(report_file, paste0("  Models fitted            : ", s$n_models_fitted, " of ", s$n_models))
  append_report_line(report_file, paste0("  Median n (patients)      : ", s$median_n))
  append_report_line(report_file, paste0("  Median residual df       : ", s$median_df_residual))
  append_report_line(report_file, "")
  append_report_line(report_file, "  Assumption checks (% of models; ~5% expected by chance for raw p)")
  append_report_line(report_file, paste0("    Non-normal residuals   : ", fmt(s$pct_nonnormal_raw), "% raw / ",
                                         fmt(s$pct_nonnormal_FDR), "% FDR   (Shapiro-Wilk)"))
  append_report_line(report_file, paste0("    Heteroscedastic        : ", fmt(s$pct_heterosced_raw), "% raw / ",
                                         fmt(s$pct_heterosced_FDR), "% FDR   (Breusch-Pagan)"))
  append_report_line(report_file, paste0("    Non-linear             : ", fmt(s$pct_nonlinear_raw), "% raw / ",
                                         fmt(s$pct_nonlinear_FDR), "% FDR   (RESET)"))
  append_report_line(report_file, "")
  append_report_line(report_file, "  Residual shape (approximate normality)")
  append_report_line(report_file, paste0("    Median skewness        : ", fmt(s$median_resid_skew, 3),
                                         "   (|.|<0.5 approx. normal, >1 substantial)"))
  append_report_line(report_file, paste0("    Median excess kurtosis : ", fmt(s$median_resid_kurtosis, 3),
                                         "   (<1 approx. normal, >3 substantial)"))
  append_report_line(report_file, "")
  append_report_line(report_file, "  Influence and collinearity")
  append_report_line(report_file, paste0("    Median max Cook's D    : ", fmt(s$median_max_cooks, 4)))
  append_report_line(report_file, paste0("    Max Cook's D > 1       : ", fmt(s$pct_max_cooks_gt_1), "%   (substantial influence)"))
  append_report_line(report_file, paste0("    VIF > 5                : ", fmt(s$pct_vif_gt_5), "%"))
  append_report_line(report_file, paste0("    Significant (FDR<0.05) : ", s$n_sig_FDR05, " features"))
  append_report_line(report_file, paste0("    LOO sign flip, sig only: ", fmt(s$pct_loo_sign_flip_sig), "%",
                                         if (is.na(s$pct_loo_sign_flip_sig)) "   (no significant features)" else ""))
  append_report_line(report_file, paste0("    Median partial R2      : ", fmt(s$median_partial_r2, 4)))
  append_report_line(report_file, "")
  invisible(NULL)
}


append_lm_influence_sensitivity_block <- function(report_file, sens) {
  # Sub-block of a contrast: did the significant findings survive dropping the
  # patients that dominate this contrast's influence tally?
  if (is.null(sens)) return(invisible(NULL))
  fmt <- function(x, d = 2) if (is.null(x) || is.na(x)) "NA" else formatC(x, format = "f", digits = d)

  append_report_line(report_file, paste0("  Influence sensitivity (patients influential in >",
                                         sens$pct_cutoff, "% of models excluded)"))

  if (sens$n_excluded == 0) {
    append_report_line(report_file, paste0("    Patients excluded      : 0 of ", sens$n_subjects,
                                           "   (none above the cutoff; influence is spread"))
    append_report_line(report_file, "                               across the cohort, nothing to test)")
    return(invisible(NULL))
  }

  append_report_line(report_file, paste0("    Patients excluded      : ", sens$n_excluded,
                                         " of ", sens$n_subjects))
  det <- sens$excluded_detail
  if (!is.null(det) && nrow(det) > 0) {
    for (i in seq_len(nrow(det))) {
      append_report_line(report_file, paste0(
        "      ", formatC(as.character(det$PTID[i]), width = -12),
        formatC(det$pct_of_models[i], format = "f", digits = 2), "% of models  (",
        det$n_models_influential[i], " models)"))
    }
  }
  append_report_line(report_file, paste0("    Patients remaining     : ", sens$n_subjects_remaining))

  if (sens$n_sig_full == 0) {
    append_report_line(report_file,
      "    Features refitted      : 0   (no feature reached FDR significance;")
    append_report_line(report_file,
      "                               there is no finding to test)")
    return(invisible(NULL))
  }

  append_report_line(report_file, paste0("    Features refitted      : ", sens$n_features_refit,
                                         " of ", sens$n_sig_full, " significant (FDR<",
                                         sens$fdr_cutoff, ")",
                                         if (isTRUE(sens$subsampled)) "  [subsampled]" else ""))
  append_report_line(report_file, paste0("    Retained (raw p<0.05)  : ", fmt(sens$pct_retained), "%"))
  append_report_line(report_file, paste0("    Sign flips             : ", fmt(sens$pct_sign_flip),
                                         "%   <- the one that matters"))
  append_report_line(report_file, paste0("    Median |beta| change   : ", fmt(sens$median_abs_pct_change), "%"))
  append_report_line(report_file, paste0("    r(beta) full vs reduced: ", fmt(sens$beta_cor, 3)))
  invisible(NULL)
}


append_residual_summary_table <- function(report_file, summary_list) {
  # Combined "Summary_All_Contrasts" table, transposed so that contrasts are
  # columns (readable as fixed-width text).
  summary_list <- Filter(Negate(is.null), summary_list)
  if (length(summary_list) == 0) return(invisible(NULL))

  s <- bind_rows(summary_list)
  metrics <- setdiff(colnames(s), "contrast")

  w_lab <- 24
  w_col <- max(14, max(nchar(s$contrast)) + 2)

  pad <- function(x, w, right = TRUE) {
    x <- as.character(x)
    if (nchar(x) > w) x <- substr(x, 1, w)
    if (right) formatC(x, width = w, flag = "-") else formatC(x, width = w)
  }

  append_report_line(report_file, strrep("=", 78))
  append_report_line(report_file, "SUMMARY - ALL CONTRASTS")
  append_report_line(report_file, strrep("=", 78))

  header <- paste0(pad("Metric", w_lab), paste(sapply(s$contrast, pad, w = w_col, right = FALSE), collapse = ""))
  append_report_line(report_file, header)
  append_report_line(report_file, strrep("-", nchar(header)))

  for (m in metrics) {
    vals <- s[[m]]
    digits <- if (grepl("^pct_", m)) 2
              else if (grepl("skew|kurtosis|beta_cor", m)) 3
              else if (grepl("partial_r2|max_cooks", m)) 4
              else 0
    vals_fmt <- sapply(vals, function(v) if (is.na(v)) "NA" else formatC(v, format = "f", digits = digits))
    append_report_line(report_file,
                       paste0(pad(m, w_lab), paste(sapply(vals_fmt, pad, w = w_col, right = FALSE), collapse = "")))
  }
  append_report_line(report_file, "")
  append_report_line(report_file, "Thresholds: raw percentages near 5 indicate the assumption holds;")
  append_report_line(report_file, "non-trivial FDR percentages indicate systematic violation. Shapiro-Wilk")
  append_report_line(report_file, "is highly sensitive at these sample sizes, so judge normality from the")
  append_report_line(report_file, "skewness and kurtosis magnitudes: |skew|>1 or excess kurtosis >3 indicates")
  append_report_line(report_file, "a substantial departure, and milder values are tolerated by least squares")
  append_report_line(report_file, "at n in the hundreds.")
  append_report_line(report_file, "")
  append_report_line(report_file, "Influence: pct_max_cooks_gt_1 uses the interpretable absolute threshold.")
  append_report_line(report_file, "pct_loo_sign_flip_sig identifies FDR-significant associations that reverse")
  append_report_line(report_file, "direction when a single patient is dropped, and is NA when a contrast has")
  append_report_line(report_file, "no significant features.")
  append_report_line(report_file, "")
  append_report_line(report_file, "Influence sensitivity (n_patients_excluded, pct_sens_*, sens_beta_cor):")
  append_report_line(report_file, "patients influential in most models were dropped and the significant")
  append_report_line(report_file, "features refitted. pct_sens_retained is the share still at raw p<0.05")
  append_report_line(report_file, "(a lenient check - FDR is not recomputed over a subset selected by FDR).")
  append_report_line(report_file, "pct_sens_sign_flip is the decisive number: a lost p-value can be power,")
  append_report_line(report_file, "a reversed coefficient cannot. NA means no patient exceeded the cutoff")
  append_report_line(report_file, "or the contrast had no significant features to retest.")
  append_report_line(report_file, "")
  invisible(s)
}


###
# One-call driver used by the linear regression scripts
###
run_contrast_residual_diagnostics <- function(df, patient_meta, label, outcome_var, covars,
                                              output_dir, report_file,
                                              id_col          = "OlinkID",
                                              measurement_col = "NPX_mean",
                                              visit_filter    = NULL,
                                              impute_covars   = FALSE,
                                              filename_suffix = "",
                                              font_size       = 8,
                                              qq_max_features = 200,
                                              qq_top_n        = 6,
                                              feature_mapping = NULL,
                                              influence_pct_cutoff = config_value("lm_influence_pct_cutoff", 50),
                                              n_sens_features      = config_value("lm_sensitivity_max_features", 300)) {
  # Runs residual diagnostics for one contrast: writes QQ plots to output_dir,
  # appends a summary block to report_file, and returns the one-row summary.
  #
  # Cross-sectional: pass df + visit_filter. 
  prep <- prepare_regression_model_data(df, patient_meta, outcome_var, covars,
                                        measurement_col = measurement_col,
                                        visit_filter    = visit_filter,
                                        impute_covars   = impute_covars)
  # fit_one_feature() min-imputes missing measurements only when the calling
  # pipeline imputes; mirror that here.
  impute_measurement <- impute_covars

  if (is.null(prep)) {
    message("No data available for residual diagnostics: ", label)
    return(NULL)
  }

  diag_df <- run_residual_diagnostics(prep$data, outcome_var, prep$covars, label,
                                      id_col             = id_col,
                                      impute_measurement = impute_measurement)
  if (is.null(diag_df)) return(NULL)

  summary_row <- summarise_residual_diagnostics(diag_df, label)

  # QQ plot 1: pooled standardised residuals across feature models
  pooled <- collect_pooled_standardized_residuals(prep$data, outcome_var, prep$covars,
                                                  id_col             = id_col,
                                                  impute_measurement = impute_measurement,
                                                  max_features       = qq_max_features)
  qq_plot_residuals(pooled, output_dir, label,
                    filename_suffix = filename_suffix,
                    title    = paste0("Pooled residuals: ", label),
                    subtitle = paste0("Standardized residuals pooled across up to ",
                                      qq_max_features, " feature models"),
                    envelope = FALSE, font_size = font_size)

  # QQ plot 2: covariate-only backbone model (shared by every feature model)
  backbone <- fit_backbone_model(prep$data, outcome_var, prep$covars)
  if (!is.null(backbone)) {
    qq_plot_residuals(stats::rstandard(backbone$fit), output_dir, label,
                      filename_suffix = filename_suffix,
                      title    = paste0("Covariate-only model: ", label),
                      subtitle = paste0(outcome_var, " ~ ",
                                        paste(backbone$covars_used, collapse = " + "),
                                        "  (grey band = 95% simulation envelope)"),
                      envelope = TRUE, font_size = font_size,
                      filename_stem = "QQ_Residuals_Backbone")
  }

  # QQ plot 3: strongest individual associations
  top_ids <- diag_df %>% filter(!is.na(p)) %>% arrange(p) %>% head(qq_top_n) %>% pull(!!sym(id_col))
  qq_plot_top_features(prep$data, top_ids, outcome_var, prep$covars,
                       output_dir, label,
                       id_col             = id_col,
                       impute_measurement = impute_measurement,
                       filename_suffix    = filename_suffix,
                       font_size          = font_size,
                       feature_mapping    = feature_mapping)

  # Subject-level influence
  subject_tally <- tally_subject_influence(
    diag_df,
    n_subjects = dplyr::n_distinct(prep$data$PTID)
  )
  plot_subject_influence(subject_tally, output_dir, label,
                         filename_suffix = filename_suffix,
                         font_size       = font_size)

  # Refit the significant features without the patients that dominate the
  # influence tally, so the report states whether the findings depend on them.
  sens <- run_lm_influence_sensitivity(
    prep$data, outcome_var, prep$covars, diag_df, subject_tally,
    id_col             = id_col,
    impute_measurement = impute_measurement,
    pct_cutoff         = influence_pct_cutoff,
    max_features       = n_sens_features)

  # Carry the sensitivity results into the summary row so they appear as their
  # own metrics in the combined "Summary - All Contrasts" table.
  if (!is.null(sens) && !is.null(summary_row)) {
    summary_row$n_patients_excluded <- sens$n_excluded
    summary_row$pct_sens_retained   <- sens$pct_retained
    summary_row$pct_sens_sign_flip  <- sens$pct_sign_flip
    summary_row$sens_beta_cor       <- sens$beta_cor
  }

  # report.txt
  append_contrast_residual_block(report_file, summary_row)
  append_lm_influence_sensitivity_block(report_file, sens)
  append_report_line(report_file, "")
  append_backbone_residual_stats(report_file, backbone, label)
  append_report_line(report_file, "")

  attr(summary_row, "sensitivity") <- sens
  summary_row
}


###############################################################################
# GEE model diagnostics (longitudinal model scripts)
###############################################################################
# The longitudinal scripts fit one GEE per feature via glmgee(). GEE is a
# population-average, semi-parametric method, so the lm() diagnostics above do
# not transfer: there is no likelihood, residuals are not assumed normal, and
# inference rests on the robust (sandwich) variance estimator rather than on
# the working correlation being correct. Instead assess:
#   1. if models converge
#   2. if there are enough independent clusters (patients) for the sandwich
#      estimator to be trustworthy
#   3. if the working correlation structure is a defensible choice (QIC/CIC)
#   4. if robust and model-based SEs agree; disagreement means the
#      working correlation is misspecified
#   5. if the test statistics calibrated, i.e. is the bulk of the null
#      distribution the correct shape
#   6. if individual patients drive the results (cluster-level Cook's D)
###############################################################################
gee_working_rho <- function(fit) {
  # From, the estimated working correlation matrix:
  cm <- fit$corr
  if (is.null(cm) || !is.matrix(cm) || nrow(cm) < 2) return(NA_real_)
  cm[1, 2]
}


gee_se_ratio <- function(fit, term) {
  # Robust SE / model-based SE for one term. A ratio near 1 means the working structure captures
  # the within-patient correlation well.
  vr <- try(vcov(fit, type = "robust"), silent = TRUE)
  vm <- try(vcov(fit, type = "model"),  silent = TRUE)
  if (inherits(vr, "try-error") || inherits(vm, "try-error")) return(NA_real_)
  if (!(term %in% rownames(vr)) || !(term %in% rownames(vm))) return(NA_real_)
  se_r <- sqrt(vr[term, term])
  se_m <- sqrt(vm[term, term])
  if (!is.finite(se_m) || se_m <= 0) return(NA_real_)
  se_r / se_m
}


gee_heterosced_p <- function(fit) {
  # Auxiliary Breusch-Pagan-style test on the GEE Pearson residuals:
  # regress squared residuals on the fitted values. H0: constant variance.
  r <- try(as.numeric(residuals(fit, type = "pearson", plot.it = FALSE)), silent = TRUE)
  if (inherits(r, "try-error")) return(NA_real_)
  fv <- as.numeric(fit$fitted.values)
  ok <- is.finite(r) & is.finite(fv)
  if (sum(ok) < 10 || stats::sd(fv[ok]) == 0) return(NA_real_)
  aux <- try(stats::lm(I(r[ok]^2) ~ fv[ok]), silent = TRUE)
  if (inherits(aux, "try-error")) return(NA_real_)
  f <- summary(aux)$fstatistic
  if (is.null(f)) return(NA_real_)
  stats::pf(f[1], f[2], f[3], lower.tail = FALSE)
}


gee_max_vif <- function(fit) {
  # Largest VIF among the non-intercept design columns. Computed from the
  # design matrix, so it is a property of the covariate set, not of the GEE
  # working correlation. (Interaction terms are excluded)
  X <- try(stats::model.matrix(fit), silent = TRUE)
  if (inherits(X, "try-error") || is.null(X)) return(NA_real_)
  X <- X[, colnames(X) != "(Intercept)", drop = FALSE]
  X <- X[, !grepl(":", colnames(X), fixed = TRUE), drop = FALSE]
  if (ncol(X) < 2) return(NA_real_)
  keep <- apply(X, 2, function(v) stats::sd(v, na.rm = TRUE) > 0)
  X <- X[, keep, drop = FALSE]
  if (ncol(X) < 2) return(NA_real_)
  vifs <- sapply(seq_len(ncol(X)), function(j) {
    aux <- try(stats::lm(X[, j] ~ X[, -j, drop = FALSE]), silent = TRUE)
    if (inherits(aux, "try-error")) return(NA_real_)
    r2 <- summary(aux)$r.squared
    if (!is.finite(r2) || r2 >= 1) return(Inf)
    1 / (1 - r2)
  })
  if (all(is.na(vifs))) return(NA_real_)
  max(vifs, na.rm = TRUE)
}


fit_gee_safely <- function(fml, sub, id_col, wave_col, corstr) {
  # Fit one glmgee, working around two glmtoolbox behaviors:
  #
  # 1. glmgee resolves `id` and `waves` by non-standard evaluation, falling back
  #    to environment(formula) rather than to the caller. A formula built inside
  #    a helper function therefore cannot see the caller's local variables and
  #    the fit dies with "object 'wave_col' not found". Re-pointing the formula
  #    environment at this frame makes the vectors below resolvable.
  # 2. corstr = "Independence" errors out when `waves` is supplied
  #    ("missing value where TRUE/FALSE needed"). Waves only exist to give the
  #    lag structure a correct time index, and independence has no lag
  #    structure, so dropping the argument there changes nothing about the fit.
  id_vec   <- sub[[id_col]]
  wave_vec <- sub[[wave_col]]
  environment(fml) <- environment()

  if (identical(corstr, "Independence")) {
    invisible(capture.output(
      fit <- glmgee(formula = fml, id = id_vec, data = sub, corstr = corstr)
    ))
  } else {
    invisible(capture.output(
      fit <- glmgee(formula = fml, id = id_vec, waves = wave_vec,
                    data = sub, corstr = corstr)
    ))
  }
  fit
}


gee_corstr_default <- function() {
  # Working correlation structure from config.R, with a fallback
  if (!exists("gee_corstr", inherits = TRUE)) return("Independence")
  as.character(get("gee_corstr", inherits = TRUE))[1]
}


gee_term_estimates <- function(fit, predictor_name = NULL, simple_slopes = NULL,
                               terms = NULL, contrasts = NULL) {
  # Coefficient table for the predictor's main effect, each of its interactions,
  # and any requested simple slopes, in the shape the longitudinal model scripts
  # write out: term / beta / se / CI95_lower / CI95_upper / zValue / p.
  #
  # Two ways to choose the reported coefficients:
  #   predictor_name (per-visit model): every coefficient whose name starts with it.
  #   terms (within/between model): these exact coefficient names, in this order;
  #     a name the fit does not contain gives an NA row.
  # contrasts: named list of named weight vectors, one derived row per element,
  #   e.g. list(NPX_within_minus_between = c(NPX_within = 1, NPX_between = -1)).
  #   Estimate w'b, SE sqrt(w'Vw) from the robust covariance.
  # The 95% CI is Wald (beta +/- 1.96 * robust SE), on the same normal reference
  # as the p-value, so CI excludes 0 exactly when p < 0.05.
  #
  # simple_slopes: named character vector mapping derived label -> interaction
  #   term, e.g. c(abs_slope_6m = "NPX_mean:visit6m"). Each derived slope is
  #   beta(main) + beta(interaction), with the covariance carried through:
  #   Var(a + b) = Var(a) + Var(b) + 2*Cov(a, b).
  #
  # Built from the unrounded model object rather than summary(fit)$coefficients,
  # which returns round(TAB, digits = 5) and so floors any p < 5e-6 to exactly 0,
  # propagating to FDR = 0 and -log10(p) = Inf in the volcano plots.
  # vcov.glmgee defaults to type = "robust", matching summary()'s varest
  # default, so the standard errors are identical to summary()'s.
  #
  # Shared by the main analysis loop and by run_gee_influence_sensitivity(), so
  # that a sensitivity refit is guaranteed comparable to the reported estimates.
  if (is.null(terms) && is.null(predictor_name)) stop("gee_term_estimates needs predictor_name or terms.")

  vcov_mat <- vcov(fit)
  beta_hat <- drop(coef(fit))[rownames(vcov_mat)]   # subsetting drops aliased terms
  se_hat   <- sqrt(diag(vcov_mat))
  z_hat    <- beta_hat / se_hat
  coeff <- cbind(Estimate    = beta_hat,
                 "Std.Error" = se_hat,
                 "z-value"   = z_hat,
                 "Pr(>|z|)"  = 2 * stats::pnorm(-abs(z_hat)))

  z_crit  <- stats::qnorm(0.975)
  term_df <- function(term, beta, se, z, p) {
    data.frame(term = term, beta = beta, se = se,
               CI95_lower = beta - z_crit * se, CI95_upper = beta + z_crit * se,
               zValue = z, p = p, row.names = NULL, stringsAsFactors = FALSE)
  }

  if (is.null(terms)) {
    pred_rows <- coeff[startsWith(rownames(coeff), predictor_name), , drop = FALSE]
    out <- term_df(rownames(pred_rows), pred_rows[, "Estimate"], pred_rows[, "Std.Error"],
                   pred_rows[, "z-value"], pred_rows[, "Pr(>|z|)"])
  } else {
    out <- do.call(rbind, lapply(terms, function(t) {
      if (t %in% rownames(coeff)) {
        term_df(t, coeff[t, "Estimate"], coeff[t, "Std.Error"], coeff[t, "z-value"], coeff[t, "Pr(>|z|)"])
      } else {
        term_df(t, NA_real_, NA_real_, NA_real_, NA_real_)
      }
    }))
  }

  for (lbl in names(simple_slopes)) {
    int_term <- simple_slopes[[lbl]]
    if (!all(c(predictor_name, int_term) %in% rownames(vcov_mat))) {
      out <- rbind(out, term_df(lbl, NA_real_, NA_real_, NA_real_, NA_real_))
      next
    }
    beta_d <- coeff[predictor_name, "Estimate"] + coeff[int_term, "Estimate"]
    var_d  <- vcov_mat[predictor_name, predictor_name] +
              vcov_mat[int_term, int_term] +
              2 * vcov_mat[predictor_name, int_term]
    se_d   <- sqrt(max(var_d, 0))   # guard against floating-point negatives near zero
    z_d    <- if (se_d > 0) beta_d / se_d else NA_real_
    p_d    <- if (!is.na(z_d)) 2 * stats::pnorm(-abs(z_d)) else NA_real_
    out <- rbind(out, term_df(lbl, beta_d, se_d, z_d, p_d))
  }

  for (lbl in names(contrasts)) {
    w <- contrasts[[lbl]]
    if (is.null(names(w)) || !all(names(w) %in% rownames(vcov_mat))) {
      out <- rbind(out, term_df(lbl, NA_real_, NA_real_, NA_real_, NA_real_))
      next
    }
    beta_c <- sum(w * beta_hat[names(w)])
    var_c  <- drop(crossprod(w, vcov_mat[names(w), names(w), drop = FALSE] %*% w))
    se_c   <- sqrt(max(var_c, 0))
    z_c    <- if (se_c > 0) beta_c / se_c else NA_real_
    p_c    <- if (!is.na(z_c)) 2 * stats::pnorm(-abs(z_c)) else NA_real_
    out <- rbind(out, term_df(lbl, beta_c, se_c, z_c, p_c))
  }
  out
}


gee_feature_diagnostics <- function(fit, feature_label, predictor_name,
                                    compute_influence = TRUE) {
  # One diagnostics row for a single fitted glmgee model.
  n_clusters <- length(unique(fit$id))
  r <- try(as.numeric(residuals(fit, type = "pearson", plot.it = FALSE)), silent = TRUE)
  if (inherits(r, "try-error")) r <- NA_real_

  max_cooks <- NA_real_; n_influential <- NA_integer_; infl_ids <- NA_character_
  if (compute_influence) {
    cd <- try(cooks.distance(fit, level = "clusters", plot.it = FALSE),
              silent = TRUE)
    if (!inherits(cd, "try-error") && length(cd) > 0) {
      cdv <- stats::setNames(as.numeric(cd), rownames(cd))
      # 4/n is a conventional liberal cutoff
      thr <- 4 / max(n_clusters, 1)
      max_cooks     <- max(cdv, na.rm = TRUE)
      n_influential <- sum(cdv > thr, na.rm = TRUE)
      infl <- names(cdv)[which(cdv > thr)]
      infl_ids <- if (length(infl)) paste(infl, collapse = ";") else NA_character_
    }
  }

  beta_vec <- drop(coef(fit))

  data.frame(
    feature_label        = as.character(feature_label),
    converged            = isTRUE(fit$converged),
    n_obs                = length(fit$y),
    n_clusters           = n_clusters,
    median_cluster_size  = stats::median(as.numeric(table(fit$id))),
    beta                 = if (predictor_name %in% names(beta_vec)) unname(beta_vec[predictor_name]) else NA_real_,
    rho                  = gee_working_rho(fit),
    phi                  = if (is.null(fit$phi)) NA_real_ else as.numeric(fit$phi),
    cic                  = if (is.null(fit$CIC)) NA_real_ else as.numeric(fit$CIC),
    rjc                  = if (is.null(fit$RJC)) NA_real_ else as.numeric(fit$RJC),
    se_ratio             = gee_se_ratio(fit, predictor_name),
    resid_skewness       = moment_skewness(r),
    resid_kurtosis       = moment_kurtosis(r),
    heterosced_p         = gee_heterosced_p(fit),
    max_vif              = gee_max_vif(fit),
    max_cooks            = max_cooks,
    n_influential        = n_influential,
    influential_subjects = infl_ids,
    stringsAsFactors     = FALSE,
    row.names            = NULL
  )
}


run_gee_diagnostics <- function(model_df, feature_col, feature_ids, build_formula,
                                id_col, wave_col, predictor_name,
                                corstr            = "AR-M-dependent(1)",
                                n_features        = 300,
                                compute_influence = TRUE,
                                seed              = random_seed,
                                prepare_subset    = NULL) {
  # Refit a seeded random subsample of features and collect per-feature
  # diagnostics.
  # prepare_subset: optional function(sub) -> sub applied to each feature's rows
  #   before fitting (e.g. building within/between predictors); NULL = as is.
  if (length(feature_ids) == 0) return(NULL)

  set.seed(seed)
  sampled <- if (length(feature_ids) > n_features) {
    sort(sample(feature_ids, n_features))
  } else {
    feature_ids
  }

  message("Running GEE diagnostics on ", length(sampled), " of ",
          length(feature_ids), " features...")

  rows <- list()
  for (fid in sampled) {
    sub <- model_df[model_df[[feature_col]] == fid, ]
    if (!is.null(prepare_subset)) sub <- prepare_subset(sub)
    if (nrow(sub) < 3) next
    fml <- build_formula(sub)
    if (is.null(fml)) next

    r <- tryCatch({
      fit <- fit_gee_safely(fml, sub, id_col, wave_col, corstr)
      gee_feature_diagnostics(fit, fid, predictor_name,
                              compute_influence = compute_influence)
    },
    warning = function(w) NULL,
    error   = function(e) NULL)
    if (!is.null(r)) rows[[length(rows) + 1]] <- r
  }

  if (length(rows) == 0) return(NULL)
  out <- do.call(rbind, rows)
  attr(out, "n_sampled")  <- length(sampled)
  attr(out, "n_features") <- length(feature_ids)
  out
}


compare_gee_corstr <- function(model_df, feature_col, feature_ids, build_formula,
                               id_col, wave_col,
                               corstrs    = c("Independence", "Exchangeable",
                                              "AR-M-dependent(1)"),
                               n_features = 100,
                               seed       = random_seed,
                               prepare_subset = NULL) {
  # Refit a subsample of features under each candidate working correlation
  # structure and compare QIC (structure selection) and CIC (the QIC penalty
  # term alone, which is the more stable criterion when the quasi-likelihood
  # is dominated by fit rather than correlation). Lower is better for both.
  if (length(feature_ids) == 0) return(NULL)

  set.seed(seed)
  sampled <- if (length(feature_ids) > n_features) {
    sort(sample(feature_ids, n_features))
  } else {
    feature_ids
  }

  message("Comparing working correlation structures on ", length(sampled),
          " features...")

  rows <- list()
  for (fid in sampled) {
    sub <- model_df[model_df[[feature_col]] == fid, ]
    if (!is.null(prepare_subset)) sub <- prepare_subset(sub)
    if (nrow(sub) < 3) next
    fml <- build_formula(sub)
    if (is.null(fml)) next

    for (cs in corstrs) {
      r <- tryCatch({
        fit <- fit_gee_safely(fml, sub, id_col, wave_col, cs)
        data.frame(feature_label = as.character(fid), corstr = cs,
                   qic  = as.numeric(QIC(fit)),
                   cic  = if (is.null(fit$CIC)) NA_real_ else as.numeric(fit$CIC),
                   rho  = gee_working_rho(fit),
                   converged = isTRUE(fit$converged),
                   stringsAsFactors = FALSE, row.names = NULL)
      }, warning = function(w) NULL, error = function(e) NULL)
      if (!is.null(r)) rows[[length(rows) + 1]] <- r
    }
  }

  if (length(rows) == 0) return(NULL)
  fits <- do.call(rbind, rows)

  # Compare features
  complete <- fits %>%
    group_by(feature_label) %>%
    filter(dplyr::n() == length(corstrs)) %>%
    ungroup()
  if (nrow(complete) == 0) return(NULL)

  # "Wins" = the structure with the lowest QIC for that feature.
  winners <- complete %>%
    group_by(feature_label) %>%
    slice_min(qic, n = 1, with_ties = FALSE) %>%
    ungroup() %>%
    dplyr::count(corstr, name = "n_best")

  out <- complete %>%
    group_by(corstr) %>%
    summarise(
      n_features  = dplyr::n(),
      median_qic  = stats::median(qic, na.rm = TRUE),
      median_cic  = stats::median(cic, na.rm = TRUE),
      median_rho  = stats::median(rho, na.rm = TRUE),
      pct_converged = 100 * mean(converged, na.rm = TRUE),
      .groups = "drop"
    ) %>%
    left_join(winners, by = "corstr") %>%
    mutate(n_best = ifelse(is.na(n_best), 0L, n_best),
           pct_best = 100 * n_best / dplyr::n_distinct(complete$feature_label)) %>%
    arrange(median_qic)

  attr(out, "n_compared") <- dplyr::n_distinct(complete$feature_label)
  out
}


run_gee_influence_sensitivity <- function(model_df, results_df, feature_col, build_formula,
                                          id_col, wave_col, predictor_name,
                                          subject_tally,
                                          simple_slopes = NULL,
                                          corstr        = gee_corstr_default(),
                                          pct_cutoff    = 50,
                                          fdr_col       = "FDR",
                                          fdr_cutoff    = 0.05,
                                          max_features  = 300,
                                          seed          = random_seed,
                                          terms          = NULL,
                                          contrasts      = NULL,
                                          prepare_subset = NULL) {
  # Leave-patients-out sensitivity analysis.
  # terms / contrasts are passed to gee_term_estimates() so the refit reports the
  # same rows as the main loop. prepare_subset rebuilds any derived predictors on
  # the reduced cohort (e.g. within/between components) before each refit.
  #
  # A patient flagged as influential in most of the sampled models is influential
  # through the outcome or the covariates, not through any one feature, so the
  # question the report needs to answer is whether the reported findings depend
  # on that handful of patients. This drops every patient above pct_cutoff,
  # refits the features the full model called significant, and reports how many
  # of those findings survive.
  #
  # Only significant features are refitted: whether null features stay null is
  # not informative, and refitting all of them would multiply runtime for no
  # added evidence.

  if (is.null(subject_tally) || nrow(subject_tally) == 0) return(NULL)

  n_subjects <- dplyr::n_distinct(model_df[[id_col]])
  excluded   <- as.character(subject_tally$PTID[subject_tally$pct_of_models > pct_cutoff])

  out <- list(
    pct_cutoff           = pct_cutoff,
    excluded             = excluded,
    n_excluded           = length(excluded),
    n_subjects           = n_subjects,
    n_clusters_remaining = n_subjects,
    corstr               = corstr,
    fdr_cutoff           = fdr_cutoff,
    n_features_refit     = 0L,
    selection            = NA_character_,
    excluded_detail      = subject_tally[subject_tally$pct_of_models > pct_cutoff, , drop = FALSE],
    per_term             = NULL,
    per_feature          = NULL
  )

  # Nothing above the cutoff is a pass
  if (length(excluded) == 0) return(out)

  # Refit set: features significant for ANY reported term in the full model.
  if (!fdr_col %in% colnames(results_df)) return(out)
  sig_rows <- results_df[!is.na(results_df[[fdr_col]]) & results_df[[fdr_col]] < fdr_cutoff, ]
  feats <- unique(as.character(sig_rows[[feature_col]]))
  out$selection <- paste0("FDR < ", fdr_cutoff, " in the full model (any reported term)")

  if (length(feats) == 0) {
    # No significant features: fall back to a random subsample so the section can
    # still report whether the coefficients themselves move.
    all_feats <- unique(as.character(model_df[[feature_col]]))
    set.seed(seed)
    feats <- if (length(all_feats) > max_features) sort(sample(all_feats, max_features)) else all_feats
    out$selection <- "random subsample (no feature reached FDR significance)"
  } else if (length(feats) > max_features) {
    set.seed(seed)
    feats <- sort(sample(feats, max_features))
    out$selection <- paste0(out$selection, "; subsampled to ", max_features)
  }

  reduced <- model_df[!(as.character(model_df[[id_col]]) %in% excluded), , drop = FALSE]
  out$n_clusters_remaining <- dplyr::n_distinct(reduced[[id_col]])

  message("Influence sensitivity: refitting ", length(feats), " features without ",
          length(excluded), " high-influence patient(s)...")

  rows <- list()
  for (fid in feats) {
    sub <- reduced[as.character(reduced[[feature_col]]) == fid, , drop = FALSE]
    if (!is.null(prepare_subset)) sub <- prepare_subset(sub)
    if (nrow(sub) < 3) next
    fml <- build_formula(sub)
    if (is.null(fml)) next

    est <- tryCatch({
      fit <- fit_gee_safely(fml, sub, id_col, wave_col, corstr)
      gee_term_estimates(fit, predictor_name, simple_slopes, terms, contrasts)
    }, warning = function(w) NULL, error = function(e) NULL)

    if (is.null(est) || nrow(est) == 0) next
    est[[feature_col]] <- as.character(fid)
    rows[[length(rows) + 1]] <- est
  }

  if (length(rows) == 0) return(out)
  red_df <- do.call(rbind, rows)
  out$n_features_refit <- dplyr::n_distinct(red_df[[feature_col]])

  full_df <- results_df[as.character(results_df[[feature_col]]) %in% feats, , drop = FALSE]
  full_df[[feature_col]] <- as.character(full_df[[feature_col]])

  cmp <- dplyr::inner_join(
    full_df %>% dplyr::transmute(
      !!feature_col := .data[[feature_col]], term = term,
      beta_full = beta, p_full = p, FDR_full = .data[[fdr_col]]),
    red_df %>% dplyr::transmute(
      !!feature_col := .data[[feature_col]], term = term,
      beta_excl = beta, p_excl = p),
    by = c(feature_col, "term")
  )
  if (nrow(cmp) == 0) return(out)
  out$per_feature <- as.data.frame(cmp)

  # Summarize per term over the features that were significant.
  # Retention is judged on raw p < 0.05, not FDR: the refit covers only the
  # significant subset, so a BH correction over it is not comparable to the
  # full-scan FDR that defined the subset in the first place.
  out$per_term <- cmp %>%
    dplyr::filter(!is.na(FDR_full), FDR_full < fdr_cutoff,
                  is.finite(beta_full), is.finite(beta_excl), is.finite(p_excl)) %>%
    dplyr::group_by(term) %>%
    dplyr::summarise(
      n_sig_full    = dplyr::n(),
      pct_retained  = 100 * mean(p_excl < 0.05, na.rm = TRUE),
      pct_sign_flip = 100 * mean(sign(beta_excl) != sign(beta_full), na.rm = TRUE),
      median_abs_pct_change = 100 * stats::median(
        abs(beta_excl - beta_full) / pmax(abs(beta_full), .Machine$double.eps), na.rm = TRUE),
      beta_cor = if (dplyr::n() >= 3) suppressWarnings(stats::cor(beta_full, beta_excl)) else NA_real_,
      .groups = "drop"
    ) %>%
    as.data.frame()

  if (nrow(out$per_term) == 0) out$per_term <- NULL
  out
}


gee_inflation_factor <- function(z) {
  # Genomic-control-style inflation factor. lambda = median(z^2) / qchisq(0.5, 1).
  # lambda ~ 1 means the bulk of the test statistics behaves like the null;
  # lambda > 1 indicates anti-conservative standard errors (or, in a study with
  # widespread true signal, genuine enrichment) and lambda < 1 conservative
  # ones. It is a calibration check on the sandwich estimator, not a test.
  z <- z[is.finite(z)]
  if (length(z) < 10) return(NA_real_)
  stats::median(z^2) / stats::qchisq(0.5, df = 1)
}


summarise_gee_term_calibration <- function(results_df, term_col = "term",
                                           z_col = "zValue", p_col = "p",
                                           fdr_col = "FDR") {
  # Per-term calibration and yield, computed from the full results table.
  if (is.null(results_df) || nrow(results_df) == 0) return(NULL)
  results_df %>%
    group_by(term = .data[[term_col]]) %>%
    summarise(
      n_tests    = dplyr::n(),
      n_fitted   = sum(!is.na(.data[[p_col]])),
      lambda     = gee_inflation_factor(.data[[z_col]]),
      pct_p_lt_05 = 100 * mean(.data[[p_col]] < 0.05, na.rm = TRUE),
      min_p      = suppressWarnings(min(.data[[p_col]], na.rm = TRUE)),
      n_sig_FDR05 = sum(.data[[fdr_col]] < 0.05, na.rm = TRUE),
      n_sig_FDR10 = sum(.data[[fdr_col]] < 0.10, na.rm = TRUE),
      .groups = "drop"
    ) %>%
    as.data.frame()
}


###
# Diagnostic plot functions
###
plot_gee_pvalue_qq <- function(results_df, output_dir, filename_suffix = "",
                               term_col = "term", p_col = "p", z_col = "zValue",
                               font_size = 14) {
  # QQ plot of observed vs expected -log10(p) per term. A curve that tracks the
  # Well-calibrated / real = diagonal through the bulk and lifts only in the extreme tail 
  # Inflation = a curve lifted along its whole length 
  d <- results_df[!is.na(results_df[[p_col]]), ]
  if (nrow(d) == 0) return(NULL)

  # Drop any p == 0 to avoid an arbitrary celing; count in the subtitle of the plot
  n_zero <- sum(d[[p_col]] <= 0, na.rm = TRUE)
  d <- d[d[[p_col]] > 0, ]
  if (nrow(d) == 0) return(NULL)

  qq <- d %>%
    group_by(term = .data[[term_col]]) %>%
    arrange(.data[[p_col]], .by_group = TRUE) %>%
    mutate(expected = -log10(ppoints(dplyr::n())),
           observed = -log10(.data[[p_col]])) %>%
    ungroup()

  # lambda comes from the z-statistics
  lambdas <- d %>%
    group_by(term = .data[[term_col]]) %>%
    summarise(lambda = if (z_col %in% names(d)) gee_inflation_factor(.data[[z_col]])
                       else gee_inflation_factor(stats::qnorm(.data[[p_col]] / 2)),
              .groups = "drop") %>%
    mutate(lab = paste0(term, " (lambda = ", formatC(lambda, format = "f", digits = 2), ")"))

  qq <- qq %>% left_join(lambdas[, c("term", "lab")], by = "term")

  sub <- "Dashed line = uniform null. lambda = median(z^2) / qchisq(0.5, 1)"
  if (n_zero > 0) {
    sub <- paste0(sub, "\n", n_zero,
                  " test(s) with p rounded to exactly 0 were excluded - see the report.")
  }

  p <- ggplot(qq, aes(x = expected, y = observed)) +
    geom_abline(slope = 1, intercept = 0, linetype = "dashed", color = red_plot_color) +
    geom_point(alpha = 0.5, size = 1, color = blue_plot_color) +
    facet_wrap(~ lab, scales = "free") +
    labs(title = "GEE p-value calibration by term",
         subtitle = sub,
         x = "Expected -log10(p)", y = "Observed -log10(p)") +
    theme_bw(base_size = font_size)

  ggsave(file.path(output_dir, paste0("Diagnostic_PValue_QQ", filename_suffix, ".png")),
         p, width = 11, height = 7, dpi = 600)
  invisible(p)
}


plot_gee_diagnostic_distributions <- function(diag_df, output_dir,
                                              filename_suffix = "",
                                              font_size = 14) {
  # Distributions of the per-feature diagnostics across the sampled features:
  # working correlation, robust/model SE ratio, Pearson residual shape, and
  # cluster-level influence.
  if (is.null(diag_df) || nrow(diag_df) == 0) return(NULL)

  panels <- list(
    data.frame(value = diag_df$rho,            panel = "Working correlation (lag-1 rho)"),
    data.frame(value = diag_df$se_ratio,       panel = "Robust SE / model-based SE"),
    data.frame(value = diag_df$resid_skewness, panel = "Pearson residual skewness"),
    data.frame(value = diag_df$resid_kurtosis, panel = "Pearson residual excess kurtosis"),
    data.frame(value = diag_df$max_cooks,      panel = "Max cluster Cook's distance"),
    data.frame(value = diag_df$max_vif,        panel = "Max VIF (covariates)")
  )
  d <- do.call(rbind, panels)
  d <- d[is.finite(d$value), ]
  if (nrow(d) == 0) return(NULL)
  d$panel <- factor(d$panel, levels = sapply(panels, function(x) x$panel[1]))

  # Reference value per panel: what the diagnostic should be near if the model
  # is behaving (rho is descriptive, so no reference line).
  refs <- data.frame(
    panel = factor(c("Robust SE / model-based SE", "Pearson residual skewness",
                     "Pearson residual excess kurtosis", "Max VIF (covariates)"),
                   levels = levels(d$panel)),
    ref   = c(1, 0, 0, 5)
  )

  p <- ggplot(d, aes(x = value)) +
    geom_histogram(bins = 40, fill = blue_plot_color, color = "white", linewidth = 0.2) +
    geom_vline(data = refs, aes(xintercept = ref), linetype = "dashed",
               color = red_plot_color) +
    facet_wrap(~ panel, scales = "free") +
    labs(title = "GEE per-feature diagnostics",
         subtitle = paste0("Sampled features: n = ", nrow(diag_df),
                           ". Dashed line = reference value where applicable."),
         x = NULL, y = "Feature count") +
    theme_bw(base_size = font_size)

  ggsave(file.path(output_dir, paste0("Diagnostic_GEE_Distributions", filename_suffix, ".png")),
         p, width = 11, height = 7, dpi = 600)
  invisible(p)
}


###
# Report writer functions
###
init_gee_report <- function(report_file, script_label, covars,
                            subset_HCT_type = "ALL", corstr = "AR-M-dependent(1)",
                            overwrite = TRUE, model_description = NULL) {
  if (overwrite && file.exists(report_file)) file.remove(report_file)
  append_report_line(report_file, strrep("=", 78))
  append_report_line(report_file, "GEE LONGITUDINAL MODEL - PERFORMANCE REPORT")
  append_report_line(report_file, script_label)
  append_report_line(report_file, strrep("=", 78))
  append_report_line(report_file, paste0("Generated: ", format(Sys.time(), "%Y-%m-%d %H:%M:%S")))
  append_report_line(report_file, paste0("HCT subset          : ", subset_HCT_type))
  append_report_line(report_file, paste0("Working correlation : ", corstr))
  append_report_line(report_file, paste0("Covariates          : ", paste(covars, collapse = ", ")))
  append_report_line(report_file, "")
  append_report_line(report_file, "One population-average GEE is fitted per feature, clustered on patient.")
  append_report_line(report_file, "Inference uses the robust (sandwich) variance estimator, so the working")
  append_report_line(report_file, "correlation does not have to be correct for the SEs to be valid - it only")
  append_report_line(report_file, "has to be reasonable for them to be efficient. The checks below therefore")
  append_report_line(report_file, "target cluster count, convergence, correlation-structure choice, and")
  append_report_line(report_file, "test-statistic calibration rather than the residual normality assumptions")
  append_report_line(report_file, "that apply to the cross-sectional lm() scripts.")
  append_report_line(report_file, "")
  if (!is.null(model_description)) {
    for (ln in model_description) append_report_line(report_file, ln)
    append_report_line(report_file, "")
  }
  invisible(report_file)
}


append_gee_cohort_block <- function(report_file, model_df, id_col, timepoint_col,
                                    outcome_col, feature_col, covars,
                                    covar_source = NULL) {
  # Cohort and design description: the numbers a methods section needs.
  # covar_source is a one-row-per-patient frame captured BEFORE imputation; the
  # model_df reaching this point has already been imputed, so reading
  # missingness from it would always report zero.
  append_report_line(report_file, strrep("-", 78))
  append_report_line(report_file, "1. COHORT AND DESIGN")
  append_report_line(report_file, strrep("-", 78))

  per_patient <- if (!is.null(covar_source)) covar_source else
                   model_df[!duplicated(model_df[[id_col]]), ]
  obs <- model_df[!duplicated(paste(model_df[[id_col]], model_df[[timepoint_col]])), ]
  sizes <- as.numeric(table(obs[[id_col]]))

  append_report_line(report_file, paste0("  Patients (clusters)      : ", nrow(per_patient)))
  append_report_line(report_file, paste0("  Features tested          : ",
                                         dplyr::n_distinct(model_df[[feature_col]])))
  append_report_line(report_file, paste0("  Patient-visit rows/feature: ", nrow(obs)))
  append_report_line(report_file, paste0("  Cluster size (visits/patient): min ", min(sizes),
                                         ", median ", stats::median(sizes),
                                         ", max ", max(sizes)))
  append_report_line(report_file, "")
  append_report_line(report_file, "  Observations per timepoint (complete outcome + feature):")
  tp <- table(obs[[timepoint_col]], useNA = "no")
  for (nm in names(tp)) {
    n_out <- sum(!is.na(obs[[outcome_col]][obs[[timepoint_col]] == nm]))
    append_report_line(report_file, paste0("    ", formatC(nm, width = -10), ": ", tp[[nm]],
                                           " rows, ", n_out, " with non-missing ", outcome_col))
  }
  append_report_line(report_file, "")
  append_report_line(report_file, "  Covariate missingness before imputation:")
  for (cv in covars) {
    if (!cv %in% colnames(per_patient)) {
      append_report_line(report_file, paste0("    ", formatC(cv, width = -20), ": column absent"))
      next
    }
    n_miss <- sum(is.na(per_patient[[cv]]))
    append_report_line(report_file, paste0("    ", formatC(cv, width = -20), ": ", n_miss,
                                           " of ", nrow(per_patient), " patients (",
                                           formatC(100 * n_miss / nrow(per_patient),
                                                   format = "f", digits = 1), "%)"))
  }
  append_report_line(report_file, "")
  append_report_line(report_file,
    "  Note: >=40 clusters is the conventional minimum for the sandwich variance")
  append_report_line(report_file,
    "  estimator to be reliable; below that it is anti-conservative.")
  append_report_line(report_file, "")
  invisible(NULL)
}


append_gee_convergence_block <- function(report_file, results_df, feature_col,
                                         primary_term) {
  # Fit success across ALL features, taken from the results table (the main
  # loop writes NA rows for features whose model errored or warned).
  append_report_line(report_file, strrep("-", 78))
  append_report_line(report_file, "2. MODEL FITTING")
  append_report_line(report_file, strrep("-", 78))

  prim <- results_df[results_df$term == primary_term, ]
  n_total  <- nrow(prim)
  n_fitted <- sum(!is.na(prim$p))
  append_report_line(report_file, paste0("  Features attempted       : ", n_total))
  append_report_line(report_file, paste0("  Models returning estimates: ", n_fitted,
                                         "  (", formatC(100 * n_fitted / max(n_total, 1),
                                                        format = "f", digits = 2), "%)"))
  append_report_line(report_file, paste0("  Failed / warned (NA rows) : ", n_total - n_fitted))
  append_report_line(report_file, "")
  append_report_line(report_file,
    "  The analysis loop discards a feature on any glmgee warning as well as on")
  append_report_line(report_file,
    "  error, so this figure is conservative: some NA rows are non-convergence")
  append_report_line(report_file,
    "  warnings rather than hard failures. A failure rate above ~5% warrants")
  append_report_line(report_file,
    "  inspecting the messages emitted during the run.")
  append_report_line(report_file, "")
  invisible(NULL)
}


append_gee_corstr_block <- function(report_file, corstr_cmp, chosen_corstr) {
  append_report_line(report_file, strrep("-", 78))
  append_report_line(report_file, "3. WORKING CORRELATION STRUCTURE")
  append_report_line(report_file, strrep("-", 78))
  if (is.null(corstr_cmp)) {
    append_report_line(report_file, "  Comparison not available.")
    append_report_line(report_file, "")
    return(invisible(NULL))
  }

  append_report_line(report_file, paste0("  Structures compared on ", attr(corstr_cmp, "n_compared"),
                                         " features that fitted under all candidates."))
  append_report_line(report_file, "  Lower QIC / CIC is better. 'Best' = lowest QIC for that feature.")
  append_report_line(report_file, "")
  hdr <- paste0(formatC("Structure", width = -22), formatC("MedianQIC", width = -12),
                formatC("MedianCIC", width = -12), formatC("MedianRho", width = -12),
                formatC("Best%", width = -8), "Converged%")
  append_report_line(report_file, paste0("  ", hdr))
  append_report_line(report_file, paste0("  ", strrep("-", nchar(hdr))))
  for (i in seq_len(nrow(corstr_cmp))) {
    r <- corstr_cmp[i, ]
    append_report_line(report_file, paste0("  ",
      formatC(r$corstr, width = -22),
      formatC(formatC(r$median_qic, format = "f", digits = 2), width = -12),
      formatC(formatC(r$median_cic, format = "f", digits = 3), width = -12),
      formatC(formatC(r$median_rho, format = "f", digits = 3), width = -12),
      formatC(formatC(r$pct_best,   format = "f", digits = 1), width = -8),
      formatC(r$pct_converged, format = "f", digits = 1)))
  }
  append_report_line(report_file, "")
  best <- corstr_cmp$corstr[which.min(corstr_cmp$median_qic)]
  append_report_line(report_file, paste0("  Structure used in the analysis : ", chosen_corstr))
  append_report_line(report_file, paste0("  Lowest median QIC              : ", best))
  if (!identical(best, chosen_corstr)) {
    append_report_line(report_file,
      "  -> These differ. The robust SEs remain valid either way, but consider")
    append_report_line(report_file,
      "     reporting a sensitivity analysis under the lower-QIC structure.")
  } else {
    append_report_line(report_file,
      "  -> The structure used is also the QIC-preferred one.")
  }
  append_report_line(report_file, "")
  invisible(NULL)
}


append_gee_diagnostics_block <- function(report_file, diag_df) {
  append_report_line(report_file, strrep("-", 78))
  append_report_line(report_file, "4. PER-FEATURE MODEL DIAGNOSTICS (sampled features)")
  append_report_line(report_file, strrep("-", 78))
  if (is.null(diag_df) || nrow(diag_df) == 0) {
    append_report_line(report_file, "  Diagnostics not available.")
    append_report_line(report_file, "")
    return(invisible(NULL))
  }
  fmt <- function(x, d = 3) if (all(is.na(x))) "NA" else formatC(stats::median(x, na.rm = TRUE), format = "f", digits = d)
  rng <- function(x, d = 2) {
    if (all(is.na(x))) return("NA")
    q <- stats::quantile(x, c(0.05, 0.95), na.rm = TRUE)
    paste0("[", formatC(q[1], format = "f", digits = d), ", ",
           formatC(q[2], format = "f", digits = d), "]")
  }

  append_report_line(report_file, paste0("  Features sampled         : ", nrow(diag_df),
                                         " of ", attr(diag_df, "n_features")))
  append_report_line(report_file, paste0("  Converged                : ",
                                         formatC(100 * mean(diag_df$converged, na.rm = TRUE),
                                                 format = "f", digits = 2), "%"))
  append_report_line(report_file, paste0("  Median clusters per model: ",
                                         stats::median(diag_df$n_clusters, na.rm = TRUE)))
  append_report_line(report_file, "")
  append_report_line(report_file, "  Within-patient correlation")
  append_report_line(report_file, paste0("    Median lag-1 rho       : ", fmt(diag_df$rho),
                                         "   5-95% ", rng(diag_df$rho, 3)))
  append_report_line(report_file, "")
  append_report_line(report_file, "  Variance estimator agreement")
  append_report_line(report_file, paste0("    Median robust/model SE : ", fmt(diag_df$se_ratio),
                                         "   5-95% ", rng(diag_df$se_ratio)))
  append_report_line(report_file, paste0("    Outside [0.5, 2]       : ",
                                         formatC(100 * mean(diag_df$se_ratio < 0.5 |
                                                            diag_df$se_ratio > 2, na.rm = TRUE),
                                                 format = "f", digits = 2), "%"))
  append_report_line(report_file,
    "    Ratio ~1 = working correlation captures the within-patient structure.")
  append_report_line(report_file,
    "    Robust SEs stay valid when it does not; they are just less efficient.")
  append_report_line(report_file, "")
  append_report_line(report_file, "  Pearson residual shape (descriptive; GEE assumes no residual distribution)")
  append_report_line(report_file, paste0("    Median skewness        : ", fmt(diag_df$resid_skewness),
                                         "   (|.|<0.5 approx. symmetric)"))
  append_report_line(report_file, paste0("    Median excess kurtosis : ", fmt(diag_df$resid_kurtosis),
                                         "   (<1 approx. normal-tailed)"))
  append_report_line(report_file, paste0("    Heteroscedastic (p<.05): ",
                                         formatC(100 * mean(diag_df$heterosced_p < 0.05, na.rm = TRUE),
                                                 format = "f", digits = 2),
                                         "%   (~5% expected by chance)"))
  append_report_line(report_file,
    "    Skew, heavy tails and non-constant variance do NOT invalidate a GEE:")
  append_report_line(report_file,
    "    the estimating equations are quasi-likelihood and the sandwich SEs are")
  append_report_line(report_file,
    "    heteroscedasticity-consistent. These lines are here so residual")
  append_report_line(report_file,
    "    behaviour can be described in the manuscript, and because strong skew")
  append_report_line(report_file,
    "    is worth an outcome-transformation check. They are not pass/fail")
  append_report_line(report_file,
    "    criteria, which is why no checklist item is derived from them.")
  append_report_line(report_file, "")
  append_report_line(report_file, "  Influence and collinearity")
  append_report_line(report_file, paste0("    Median max Cook's D    : ", fmt(diag_df$max_cooks, 4),
                                         "   (cluster-level, Preisser-Qaqish)"))
  append_report_line(report_file, paste0("    Models w/ max D > 1    : ",
                                         formatC(100 * mean(diag_df$max_cooks > 1, na.rm = TRUE),
                                                 format = "f", digits = 2), "%   (substantial influence)"))
  append_report_line(report_file, paste0("    Median max VIF         : ", fmt(diag_df$max_vif, 2)))
  append_report_line(report_file, paste0("    Models w/ max VIF > 5  : ",
                                         formatC(100 * mean(diag_df$max_vif > 5, na.rm = TRUE),
                                                 format = "f", digits = 2), "%"))
  append_report_line(report_file, "")
  invisible(NULL)
}


append_gee_calibration_block <- function(report_file, calib_df) {
  append_report_line(report_file, strrep("-", 78))
  append_report_line(report_file, "5. TEST-STATISTIC CALIBRATION AND YIELD (all features)")
  append_report_line(report_file, strrep("-", 78))
  if (is.null(calib_df) || nrow(calib_df) == 0) {
    append_report_line(report_file, "  Not available.")
    append_report_line(report_file, "")
    return(invisible(NULL))
  }

  hdr <- paste0(formatC("Term", width = -22), formatC("Fitted", width = -9),
                formatC("lambda", width = -9), formatC("%p<.05", width = -9),
                formatC("min p", width = -12), formatC("FDR<.05", width = -10), "FDR<.10")
  append_report_line(report_file, paste0("  ", hdr))
  append_report_line(report_file, paste0("  ", strrep("-", nchar(hdr))))
  for (i in seq_len(nrow(calib_df))) {
    r <- calib_df[i, ]
    append_report_line(report_file, paste0("  ",
      formatC(r$term, width = -22),
      formatC(r$n_fitted, width = -9),
      formatC(formatC(r$lambda, format = "f", digits = 3), width = -9),
      formatC(formatC(r$pct_p_lt_05, format = "f", digits = 1), width = -9),
      formatC(format(r$min_p, digits = 3, scientific = TRUE), width = -12),
      formatC(r$n_sig_FDR05, width = -10),
      r$n_sig_FDR10))
  }
  append_report_line(report_file, "")
  append_report_line(report_file,
    "  lambda = median(z^2)/qchisq(0.5,1), the genomic-control inflation factor.")
  append_report_line(report_file,
    "  lambda ~ 1.0 : test statistics are calibrated.")
  append_report_line(report_file,
    "  lambda > 1.1 : SEs likely anti-conservative, OR genuine widespread signal;")
  append_report_line(report_file,
    "                 distinguish via the QQ plot - inflation lifts the whole")
  append_report_line(report_file,
    "                 curve, real signal lifts only the tail.")
  append_report_line(report_file,
    "  lambda < 0.9 : conservative; the scan is losing power.")
  append_report_line(report_file, "")
  append_report_line(report_file,
    "  min p is the smallest raw p-value. If it is exactly 0, the coefficient")
  append_report_line(report_file,
    "  table was rounded somewhere upstream and -log10(p) will be infinite.")
  append_report_line(report_file, "")
  invisible(NULL)
}


append_gee_influence_sensitivity_block <- function(report_file, sens) {
  append_report_line(report_file, strrep("-", 78))
  append_report_line(report_file, "7. INFLUENCE SENSITIVITY ANALYSIS (high-influence patients excluded)")
  append_report_line(report_file, strrep("-", 78))

  if (is.null(sens)) {
    append_report_line(report_file, "  Not available (no subject-influence tally).")
    append_report_line(report_file, "")
    return(invisible(NULL))
  }

  append_report_line(report_file, paste0("  Exclusion cutoff         : influential in > ",
                                         sens$pct_cutoff, "% of sampled models"))

  if (sens$n_excluded == 0) {
    append_report_line(report_file, paste0("  Patients excluded        : 0 of ", sens$n_subjects))
    append_report_line(report_file, "")
    append_report_line(report_file,
      "  No patient exceeded the cutoff, so influence is spread across the cohort")
    append_report_line(report_file,
      "  rather than concentrated in a few patients and there is nothing for a")
    append_report_line(report_file,
      "  leave-them-out refit to test. No sensitivity analysis was run.")
    append_report_line(report_file, "")
    return(invisible(NULL))
  }

  append_report_line(report_file, paste0("  Patients excluded        : ", sens$n_excluded,
                                         " of ", sens$n_subjects))
  det <- sens$excluded_detail
  if (!is.null(det) && nrow(det) > 0) {
    for (i in seq_len(nrow(det))) {
      append_report_line(report_file, paste0(
        "      ", formatC(as.character(det$PTID[i]), width = -12),
        formatC(det$pct_of_models[i], format = "f", digits = 2), "% of models  (",
        det$n_models_influential[i], " models)"))
    }
  }
  append_report_line(report_file, paste0("  Clusters remaining       : ", sens$n_clusters_remaining))
  append_report_line(report_file, paste0("  Working correlation      : ", sens$corstr))
  append_report_line(report_file, paste0("  Features refitted        : ", sens$n_features_refit))
  append_report_line(report_file, paste0("  Refit set                : ", sens$selection))
  append_report_line(report_file, "")

  pt <- sens$per_term
  if (is.null(pt) || nrow(pt) == 0) {
    append_report_line(report_file,
      "  No term had features to compare (nothing significant, or no refit converged).")
    append_report_line(report_file, "")
    return(invisible(NULL))
  }

  w_term <- max(20, max(nchar(pt$term)) + 2)
  append_report_line(report_file, paste0(
    "  ", formatC("Term", width = -w_term),
    formatC("nSig", width = 6), formatC("Retained", width = 11),
    formatC("SignFlip", width = 11), formatC("MedBetaChg", width = 13),
    formatC("r(beta)", width = 10)))
  append_report_line(report_file, paste0("  ", strrep("-", w_term + 51)))
  for (i in seq_len(nrow(pt))) {
    append_report_line(report_file, paste0(
      "  ", formatC(pt$term[i], width = -w_term),
      formatC(pt$n_sig_full[i], width = 6),
      formatC(paste0(formatC(pt$pct_retained[i],  format = "f", digits = 1), "%"), width = 11),
      formatC(paste0(formatC(pt$pct_sign_flip[i], format = "f", digits = 1), "%"), width = 11),
      formatC(paste0(formatC(pt$median_abs_pct_change[i], format = "f", digits = 1), "%"), width = 13),
      formatC(if (is.na(pt$beta_cor[i])) "NA" else formatC(pt$beta_cor[i], format = "f", digits = 3),
              width = 10)))
  }
  append_report_line(report_file, "")
  append_report_line(report_file,
    "  nSig       = features significant for that term in the full model.")
  append_report_line(report_file,
    "  Retained   = of those, the % still at raw p < 0.05 after exclusion. FDR is")
  append_report_line(report_file,
    "               NOT recomputed: the refit covers only the significant subset,")
  append_report_line(report_file,
    "               so a BH correction over it is not comparable to the full-scan")
  append_report_line(report_file,
    "               FDR that selected the subset. Retention is therefore a")
  append_report_line(report_file,
    "               deliberately lenient check - it asks whether the association")
  append_report_line(report_file,
    "               persists at all, not whether it survives the full correction.")
  append_report_line(report_file,
    "  SignFlip   = % whose coefficient reversed direction. This matters more than")
  append_report_line(report_file,
    "               retention: a lost p-value can be power, a reversed sign cannot.")
  append_report_line(report_file,
    "  MedBetaChg = median |change| in the coefficient, as a % of its full-data value.")
  append_report_line(report_file,
    "  r(beta)    = correlation between full-data and reduced-data coefficients.")
  append_report_line(report_file, "")
  append_report_line(report_file,
    "  High retention with r(beta) near 1 and no sign flips means the findings are")
  append_report_line(report_file,
    "  a cohort-level signal that these patients happened to sit at the edge of.")
  append_report_line(report_file,
    "  Low retention means they were carrying the result; report the reduced-cohort")
  append_report_line(report_file,
    "  estimates, or report both and say which patients were dropped and why.")
  append_report_line(report_file, "")
  invisible(NULL)
}


append_gee_quality_checklist <- function(report_file, diag_df, calib_df,
                                         results_df, primary_term,
                                         n_clusters, corstr_cmp = NULL,
                                         chosen_corstr = NULL, sens = NULL,
                                         interpretation_lines = NULL) {
  append_report_line(report_file, strrep("=", 78))
  append_report_line(report_file, "8. QUALITY CHECKLIST")
  append_report_line(report_file, strrep("=", 78))
  append_report_line(report_file, "  Advisory thresholds - a FLAG means 'address or justify', not 'invalid'.")
  append_report_line(report_file, "")

  checks <- list()
  add <- function(name, ok, detail) {
    checks[[length(checks) + 1]] <<- list(name = name, ok = ok, detail = detail)
  }

  add("Clusters >= 40 (sandwich validity)",
      isTRUE(n_clusters >= 40),
      paste0(n_clusters, " patients"))

  prim <- results_df[results_df$term == primary_term, ]
  fit_rate <- 100 * sum(!is.na(prim$p)) / max(nrow(prim), 1)
  add("Model fit rate >= 95%",
      isTRUE(fit_rate >= 95),
      paste0(formatC(fit_rate, format = "f", digits = 2), "% of features"))

  if (!is.null(diag_df) && nrow(diag_df) > 0) {
    conv <- 100 * mean(diag_df$converged, na.rm = TRUE)
    add("Convergence >= 99% (sampled)", isTRUE(conv >= 99),
        paste0(formatC(conv, format = "f", digits = 2), "%"))

    se_out <- 100 * mean(diag_df$se_ratio < 0.5 | diag_df$se_ratio > 2, na.rm = TRUE)
    add("Robust/model SE ratio in [0.5,2] for >= 95%",
        isTRUE(se_out <= 5),
        paste0(formatC(100 - se_out, format = "f", digits = 2), "% within range"))

    infl <- 100 * mean(diag_df$max_cooks > 1, na.rm = TRUE)
    add("Cluster Cook's D > 1 in < 5% of models",
        isTRUE(infl < 5),
        paste0(formatC(infl, format = "f", digits = 2), "% of sampled models"))

    vif <- 100 * mean(diag_df$max_vif > 5, na.rm = TRUE)
    add("Max VIF <= 5 for >= 95% of models",
        isTRUE(vif <= 5),
        paste0(formatC(vif, format = "f", digits = 2), "% exceed VIF 5"))
  }

  if (!is.null(calib_df) && nrow(calib_df) > 0) {
    lam <- calib_df$lambda[calib_df$term == primary_term]
    if (length(lam) == 1 && is.finite(lam)) {
      add("Inflation lambda in [0.9, 1.1] (primary term)",
          isTRUE(lam >= 0.9 && lam <= 1.1),
          paste0("lambda = ", formatC(lam, format = "f", digits = 3)))
    }
    mp <- calib_df$min_p[calib_df$term == primary_term]
    if (length(mp) == 1) {
      add("Smallest p-value is non-zero (no upstream rounding)",
          isTRUE(is.finite(mp) && mp > 0),
          paste0("min p = ", format(mp, digits = 3, scientific = TRUE)))
    }
  }

  if (!is.null(corstr_cmp) && !is.null(chosen_corstr)) {
    best <- corstr_cmp$corstr[which.min(corstr_cmp$median_qic)]
    add("Working correlation is the QIC-preferred structure",
        identical(best, chosen_corstr),
        paste0("used ", chosen_corstr, "; QIC prefers ", best))
  }

  # Influence sensitivity. Judged on the worst-performing term, since a single
  # term collapsing is the finding that would need reporting.
  if (!is.null(sens)) {
    if (isTRUE(sens$n_excluded == 0)) {
      add("Findings robust to high-influence patient exclusion", TRUE,
          paste0("no patient above the ", sens$pct_cutoff, "% influence cutoff"))
    } else if (!is.null(sens$per_term) && nrow(sens$per_term) > 0) {
      ret <- min(sens$per_term$pct_retained,  na.rm = TRUE)
      flp <- max(sens$per_term$pct_sign_flip, na.rm = TRUE)
      add("Findings robust to high-influence patient exclusion",
          isTRUE(ret >= 80 && flp <= 5),
          paste0(formatC(ret, format = "f", digits = 1), "% retained, ",
                 formatC(flp, format = "f", digits = 1), "% sign flips (worst term); ",
                 sens$n_excluded, " patient(s) dropped"))
    }
  }

  w <- 52
  for (ck in checks) {
    append_report_line(report_file, paste0("  [", if (isTRUE(ck$ok)) "PASS" else "FLAG", "]  ",
                                           formatC(ck$name, width = -w), ck$detail))
  }

  n_flag <- sum(!sapply(checks, function(x) isTRUE(x$ok)))
  append_report_line(report_file, "")
  append_report_line(report_file, paste0("  ", length(checks) - n_flag, " of ", length(checks),
                                         " checks passed."))
  append_report_line(report_file, "")
  if (n_flag == 0) {
    append_report_line(report_file,
      "  No advisory threshold was crossed. The model is behaving as a GEE of")
    append_report_line(report_file,
      "  this design should; publication readiness still depends on the")
    append_report_line(report_file,
      "  scientific questions below, which no diagnostic can answer.")
  } else {
    append_report_line(report_file,
      "  Address each FLAG above, or justify it explicitly in the manuscript.")
  }
  append_report_line(report_file, "")
  append_report_line(report_file, "  Not checked here, and still required before publication:")
  append_report_line(report_file,
    "    - Missing outcome data are assumed missing-completely-at-random. GEE")
  append_report_line(report_file,
    "      with the sandwich estimator is NOT robust to MAR dropout; if patients")
  append_report_line(report_file,
    "      with lower VO2peak dropped out differentially, estimates are biased.")
  append_report_line(report_file,
    "      Compare baseline characteristics of completers vs non-completers.")
  append_report_line(report_file,
    "    - Covariates are mean/mode-imputed without uncertainty propagation;")
  append_report_line(report_file,
    "      report the imputation rate and, if non-trivial, run a complete-case")
  append_report_line(report_file,
    "      sensitivity analysis.")
  append_report_line(report_file,
    "    - Confounding by indication, treatment exposure, and comorbidity is")
  append_report_line(report_file,
    "      addressed only by the covariates listed at the top of this report.")
  if (is.null(interpretation_lines)) {
    interpretation_lines <- c(
      "    - Findings are associational; the interaction terms describe how the",
      "      feature-VO2peak relationship changes over time, not causation.")
  }
  for (ln in interpretation_lines) append_report_line(report_file, ln)
  append_report_line(report_file,
    "    - External replication in an independent cohort.")
  append_report_line(report_file, "")
  invisible(NULL)
}


###
# One-call driver used by the longitudinal model scripts
###
run_gee_model_report <- function(model_df, results_df, feature_col, build_formula,
                                 id_col, wave_col, timepoint_col, outcome_col,
                                 predictor_name, covars,
                                 output_dir, report_file, script_label,
                                 subset_HCT_type   = "ALL",
                                 corstr            = gee_corstr_default(),
                                 corstr_candidates = c("Independence", "Exchangeable",
                                                       "AR-M-dependent(1)", "Unstructured"),
                                 n_diag_features   = 300,
                                 n_corstr_features = 100,
                                 simple_slopes     = NULL,
                                 influence_pct_cutoff = 50,
                                 n_sens_features      = 300,
                                 covar_source      = NULL,
                                 filename_suffix   = "",
                                 font_size         = 12,
                                 primary_term      = predictor_name,
                                 terms             = NULL,
                                 contrasts         = NULL,
                                 prepare_subset    = NULL,
                                 model_description = NULL,
                                 interpretation_lines = NULL) {
  # Writes the full GEE performance report plus its diagnostic plots
  ensure_dir(output_dir)

  feature_ids <- unique(model_df[[feature_col]])

  init_gee_report(report_file, script_label, covars,
                  subset_HCT_type = subset_HCT_type, corstr = corstr,
                  model_description = model_description)

  append_gee_cohort_block(report_file, model_df, id_col, timepoint_col,
                          outcome_col, feature_col, covars,
                          covar_source = covar_source)
  append_gee_convergence_block(report_file, results_df, feature_col, primary_term)

  corstr_cmp <- compare_gee_corstr(model_df, feature_col, feature_ids, build_formula,
                                   id_col, wave_col,
                                   corstrs    = corstr_candidates,
                                   n_features = n_corstr_features,
                                   prepare_subset = prepare_subset)
  append_gee_corstr_block(report_file, corstr_cmp, corstr)

  diag_df <- run_gee_diagnostics(model_df, feature_col, feature_ids, build_formula,
                                 id_col, wave_col, primary_term,
                                 corstr     = corstr,
                                 n_features = n_diag_features,
                                 prepare_subset = prepare_subset)
  append_gee_diagnostics_block(report_file, diag_df)

  calib_df <- summarise_gee_term_calibration(results_df)
  append_gee_calibration_block(report_file, calib_df)

  subject_tally <- NULL
  if (!is.null(diag_df)) {
    subject_tally <- tally_subject_influence(
      diag_df, n_subjects = dplyr::n_distinct(model_df[[id_col]]))
    if (!is.null(subject_tally)) {
      append_report_line(report_file, strrep("-", 78))
      append_report_line(report_file, "6. SUBJECT-LEVEL INFLUENCE (sampled features)")
      append_report_line(report_file, strrep("-", 78))
      append_subject_influence_stats(report_file, subject_tally)
      append_report_line(report_file, "")
      plot_subject_influence(subject_tally, output_dir, "GEE",
                             filename_suffix = filename_suffix,
                             font_size       = font_size)
    }
  }

  # Refit the significant features without the patients that dominate the
  # influence tally, so the report states whether the findings depend on them.
  sens <- run_gee_influence_sensitivity(
    model_df, results_df, feature_col, build_formula,
    id_col, wave_col, predictor_name,
    subject_tally = subject_tally,
    simple_slopes = simple_slopes,
    corstr        = corstr,
    pct_cutoff    = influence_pct_cutoff,
    max_features  = n_sens_features,
    terms          = terms,
    contrasts      = contrasts,
    prepare_subset = prepare_subset)
  append_gee_influence_sensitivity_block(report_file, sens)

  append_gee_quality_checklist(report_file, diag_df, calib_df, results_df,
                               primary_term,
                               n_clusters    = dplyr::n_distinct(model_df[[id_col]]),
                               corstr_cmp    = corstr_cmp,
                               chosen_corstr = corstr,
                               sens          = sens,
                               interpretation_lines = interpretation_lines)

  # Plots
  plot_gee_pvalue_qq(results_df, output_dir, filename_suffix = filename_suffix,
                     font_size = font_size + 2)
  plot_gee_diagnostic_distributions(diag_df, output_dir,
                                    filename_suffix = filename_suffix,
                                    font_size = font_size + 2)

  # Numerical outputs
  sheets <- list(Calibration = calib_df)
  if (!is.null(corstr_cmp)) sheets$Correlation_Structures <- as.data.frame(corstr_cmp)
  if (!is.null(diag_df))    sheets$Feature_Diagnostics    <- as.data.frame(diag_df)
  if (!is.null(subject_tally)) sheets$Subject_Influence   <- as.data.frame(subject_tally)
  if (!is.null(sens)) {
    if (!is.null(sens$per_term))    sheets$Sensitivity_By_Term    <- as.data.frame(sens$per_term)
    if (!is.null(sens$per_feature)) sheets$Sensitivity_By_Feature <- as.data.frame(sens$per_feature)
  }
  sheets <- Filter(function(x) !is.null(x) && nrow(x) > 0, sheets)
  if (length(sheets) > 0) {
    write.xlsx(sheets, file.path(output_dir,
                                 paste0("GEE_Model_Diagnostics", filename_suffix, ".xlsx")))
  }

  message("GEE performance report written to: ", report_file)
  invisible(diag_df)
}


###
# Sample metadata and feature preparation functions
###
build_sample_metadata <- function(df, patient_metadata_df) {
    sample_ids <- sub("^X", "", colnames(df))

    # Sample IDs are "{PTID}_{timepoint}"
    ptid_vec <- sub("_[^_]+$", "", sample_ids)
    timepoint_vec <- sub("^.*_",    "", sample_ids)

    # Baseline -> VO2peak_Baseline, 6m -> VO2peak_6m, 12m -> VO2peak_12m
    VO2peak_vec <- mapply(function(ptid, tp) {
        patient_metadata_df[ptid, paste0("VO2peak_", tp)]
    }, ptid_vec, timepoint_vec)

    extra_cols <- c("TRANSPLANT_TYPE", covars)
    covar_data <- patient_metadata_df[ptid_vec, extra_cols, drop = FALSE]
    rownames(covar_data) <- sample_ids

    data.frame(
        PTID   = ptid_vec,
        Timepoint   = timepoint_vec,
        VO2peak = unname(VO2peak_vec),
        covar_data,
        row.names        = sample_ids,
        stringsAsFactors = FALSE
    )
}

assert_sample_alignment <- function(df, sample_metadata_df, context) {
    # Check sample metadata alignment
    data_ids <- sub("^X", "", colnames(df))
    meta_ids <- rownames(sample_metadata_df)
    if (length(data_ids) != length(meta_ids)) {
        stop(context, "(): feature matrix has ", length(data_ids),
             " sample columns but the sample metadata has ", length(meta_ids),
             " rows. X and Y would be misaligned.")
    }
    if (!identical(data_ids, meta_ids)) {
        bad <- which(data_ids != meta_ids)
        stop(context, "(): sample order differs between the feature matrix and the sample ",
             "metadata at ", length(bad), " position(s). First mismatch at index ", bad[1],
             ": data has '", data_ids[bad[1]], "', metadata has '", meta_ids[bad[1]], "'. ",
             "Re-subset both sides with the same index, or reorder the metadata with ",
             "match() before calling ", context, "().")
    }
    invisible(TRUE)
}


###
# Feature identifier collapsing (OlinkID -> gene symbol)
###
collapse_to_feature_id <- function(df, feature_metadata_df, id_col, label, report_file,
                                   map_name) {
    # Rename features from the processed-data identifier to the reporting identifier
    # (OlinkID -> SYMBOL), averaging any features that collapse onto the same name. Falls
    # back to the original identifiers when nothing matches.
    ids       <- feature_metadata_df[rownames(df), id_col]
    n_matched <- sum(!is.na(ids))

    if (n_matched == 0L) {
        append_report_line(report_file, paste0(
            "WARNING: ", label, ": 0 of ", nrow(df), " identifiers matched ", map_name,
            " (first ID in data: '", rownames(df)[1], "'; first ID in map: '",
            rownames(feature_metadata_df)[1], "'). Keeping the original identifiers as ",
            "feature labels. Verify that ", map_name, " uses the same identifier scheme as ",
            "the processed data."))
        return(df)
    }

    append_report_line(report_file, paste0(
        label, ": ", n_matched, " of ", nrow(df), " identifiers mapped to a ", id_col, "; ",
        nrow(df) - n_matched, " dropped (no match)."))

    df <- df[!is.na(ids), , drop = FALSE]
    df[["FEATURE_ID_COLLAPSE_KEY"]] <- ids[!is.na(ids)]
    n_before <- nrow(df)
    out <- df %>%
        group_by(across(all_of("FEATURE_ID_COLLAPSE_KEY"))) %>%
        summarise(across(everything(), \(x) mean(x, na.rm = TRUE)), .groups = "drop") %>%
        tibble::column_to_rownames("FEATURE_ID_COLLAPSE_KEY") %>%
        as.data.frame()
    if (nrow(out) < n_before) {
        append_report_line(report_file, paste0(
            label, ": ", n_before - nrow(out), " duplicate ", id_col,
            " value(s) averaged across features (timepoint- and patient-specific)."))
    }
    out
}


###
# Within/between decomposition for the within/between GEE
###
subject_center <- function(M, Subjects) {
    # Subtract each subject's mean from every column. Works on any numeric matrix,
    # including dummy columns.
    M <- as.matrix(M)
    s <- as.character(Subjects)
    sums <- rowsum(M, s, reorder = FALSE)
    cnt  <- as.vector(table(factor(s, levels = rownames(sums))))
    out  <- M - (sums / cnt)[s, , drop = FALSE]
    dimnames(out) <- dimnames(M)
    out
}

decompose_within_between <- function(df, value_col, id_col, timepoint_col, outcome_col,
                                     within_col, between_col,
                                     time_design = stats::reformulate(timepoint_col),
                                     method = c("fe_exact", "visit_centre")) {
    # Split one feature's repeated measurements into a between-patient and a
    # within-patient component for the within/between (hybrid) GEE.
    #
    # Rows kept: those with the feature, outcome, patient ID and every variable in
    # time_design present, i.e. the rows the GEE will fit, so the components
    # describe exactly the fitted data. Row order is preserved.
    #
    # between: the feature centred on each visit's cohort mean, then averaged per
    #   patient. Visit-centring keeps patients with different visit sets comparable.
    # within, method "fe_exact" (default): the patient-centred feature residualised
    #   on the patient-centred time design (visit, plus e.g. TRANSPLANT_TYPE:visit).
    #   It is orthogonal to every other regressor, so under an independence working
    #   correlation its coefficient equals the patient fixed-effects estimate,
    #   lm(Y ~ X + factor(patient) + <time design>), even with missing visits.
    # within, method "visit_centre": visit-centred feature minus the patient mean.
    #   Simpler, but with unbalanced visit patterns some between-patient variation
    #   leaks into it. Kept as a sensitivity option.
    # Patients with a single visit get within = 0 (they inform the between term only).
    #
    # Any time-varying covariate added to the model must also be in time_design.
    method <- match.arg(method)
    need <- unique(c(value_col, outcome_col, id_col, all.vars(time_design)))
    d <- df[stats::complete.cases(df[, need, drop = FALSE]), , drop = FALSE]
    if (nrow(d) == 0) {
        d[[between_col]] <- numeric(0); d[[within_col]] <- numeric(0)
        return(d)
    }

    x  <- d[[value_col]]
    id <- as.character(d[[id_col]])
    xc <- x - stats::ave(x, as.character(d[[timepoint_col]]))   # visit-centred
    xb <- stats::ave(xc, id)                                     # patient mean

    if (method == "visit_centre") {
        xw <- xc - xb
    } else {
        D  <- stats::model.matrix(time_design, d)[, -1, drop = FALSE]
        Dw <- subject_center(D, id)
        Dw <- Dw[, colSums(abs(Dw)) > 1e-10, drop = FALSE]      # drop patient-constant columns
        xw <- as.numeric(subject_center(xc, id))
        if (ncol(Dw) > 0) xw <- as.numeric(qr.resid(qr(Dw), xw))
    }

    d[[between_col]] <- xb
    d[[within_col]]  <- xw
    d
}


###
# Pathway-focused network plot (GSEA pathways and their leading-edge proteins)
###
# Used by the linear-regression and longitudinal GEE proteomics plot scripts.
plot_pathway_focus_network <- function(gsea_res, prot_assoc_df, n_top = 10, pathway_pval_col = "padj",
                                       pathway_pval_cutoff = 0.1, gene_pval_col = "FDR",
                                       gene_pval_cutoff = 0.05, title = "", font_size = 16,
                                       category_color = "black", category_fontface = "bold",
                                       item_color = "grey10", select_pathways = NULL,
                                       repel_force = 25, repel_force_pull = 0.5, repel_seed = 42, repel_max_time = 10, repel_box_padding = 0.6,
                                       panel_expand = 0.08) {
  ###
  # Plot networks with a focus on pathway results, showing associated protein connectedness.
  # Inputs:
  # - gsea_res: Dataframe of GSEA results with columns for pathway name, p-value, NES, and leading-edge genes
  # - prot_assoc_df: Dataframe of association results with columns for gene symbol, beta, and p-value
  # - n_top: Number of top pathways to include based on pathway_pval_col
  # - pathway_pval_col: Column name in gsea_res to use for pathway significance filtering
  # - pathway_pval_cutoff: P-value cutoff for including pathways
  # - gene_pval_col: Column name in prot_assoc_df to use for gene significance filtering
  # - gene_pval_cutoff: P-value cutoff for labeling genes
  # - title: Plot title
  # - font_size: Base font size for plot
  # - category_color: Color for pathway text
  # - category_fontface: Font face for pathway text
  # - item_color: Color for gene node text
  # - repel_force, repel_force_pull, repel_seed, repel_max_time, repel_box_padding: ggrepel push,
  #   pull to anchor, padding around each label (lines), seed and time limit (s) for the labels
  #   (box padding was 1 line until 2026-12-14; with ~50 labels that left no free space near dense
  #   hubs and labels piled up, overlapping, at the panel edge)
  # - panel_expand: fractional margin around the nodes, so outer labels are not squeezed at the edge
  # - select_pathways: Optional vector of specific pathway names to include (overrides n_top; the
  #   pathway_pval_cutoff still applies, and curated pathways that fail it are dropped with a message).
  #   Give the full GO term names (e.g. "GOBP_CYTOKINE_MEDIATED_SIGNALING_PATHWAY"): they are matched
  #   to gsea_res through normalize_pathway_name() and also used, uncut, as the pathway node labels
  ###
  path_key <- function(x) unname(vapply(gsub("_", " ", x), function(y) normalize_pathway_name("GOBP", y), character(1)))
  sel_label <- NULL
  if (!is.null(select_pathways)) {
    # Full GO term names for the labels: gsea_res names were shortened by normalize_pathway_name()
    # (e.g. "CYTOKINE MEDIATED SIGNALING PATHWAY" -> "CYTOKINE MEDIATED")
    sel_label <- setNames(normalize_pathway_name_publish("GOBP", gsub("_", " ", select_pathways),
                                                         drop_pathway_suffix = FALSE),
                          path_key(select_pathways))
    missing_sel <- select_pathways[!path_key(select_pathways) %in% path_key(gsea_res$pathway)]
    if (length(missing_sel) > 0) {
      message("Pathway network: selected pathways not in the GSEA results: ", paste(missing_sel, collapse = ", "))
    }
    top_paths <- gsea_res %>%
      filter(path_key(pathway) %in% names(sel_label))
    failing <- top_paths$pathway[is.na(top_paths[[pathway_pval_col]]) |
                                   top_paths[[pathway_pval_col]] > pathway_pval_cutoff]
    if (length(failing) > 0) {
      message("Pathway network: dropping selected pathways with ", pathway_pval_col, " > ", pathway_pval_cutoff,
              ": ", paste(failing, collapse = ", "))
    }
    top_paths <- top_paths %>% filter(!(pathway %in% failing))
  } else {
    top_paths <- gsea_res %>%
      filter(!is.na(.data[[pathway_pval_col]]), !is.na(Genes), Genes != "") %>%
      filter(.data[[pathway_pval_col]] <= pathway_pval_cutoff) %>%
      arrange(.data[[pathway_pval_col]]) %>%
      slice_head(n = n_top)
  }

  if (nrow(top_paths) == 0) return(NULL)

  # Build pathway -> gene edge list from leading-edge gene strings
  edges <- top_paths %>%
    rowwise() %>%
    mutate(gene = list(trimws(strsplit(Genes, ",\\s*")[[1]]))) %>%
    unnest(gene) %>%
    filter(nchar(gene) > 0) %>%
    ungroup() %>%
    dplyr::select(from = pathway, to = gene)

  if (nrow(edges) == 0) return(NULL)

  # Pathway nodes: coloured by NES, sized by -log10(padj)
  # Gene nodes: coloured by regression beta, sized by -log10(FDR); label those meeting p-adj cutoff
  pathway_nodes <- top_paths %>%
    transmute(name = pathway, node_type = "Pathway", value = NES,
              node_size = -log10(pmax(.data[[pathway_pval_col]], 1e-300)),
              sig_label = FALSE)

  gene_nodes <- tibble(name = unique(edges$to), node_type = "Protein") %>%
    left_join(
      prot_assoc_df %>% dplyr::select(all_of(c("SYMBOL", "beta", gene_pval_col))) %>% distinct(),
      by = c("name" = "SYMBOL")
    ) %>%
    dplyr::rename(value = beta) %>%
    mutate(
      node_size = ifelse(is.na(.data[[gene_pval_col]]), 1, -log10(pmax(.data[[gene_pval_col]], 1e-300))),
      sig_label = !is.na(.data[[gene_pval_col]]) & .data[[gene_pval_col]] <= gene_pval_cutoff
    )

  nodes <- bind_rows(pathway_nodes, gene_nodes)

  nodes <- nodes %>%
    mutate(label_wrapped = ifelse(node_type == "Pathway",
           stringr::str_wrap(if (is.null(sel_label)) normalize_pathway_name_publish(NULL, name)
                             else unname(sel_label[path_key(name)]), width = 25),
           name))

  g <- igraph::graph_from_data_frame(edges, directed = FALSE, vertices = nodes)

  set.seed(random_seed)
  layout_coords <- create_layout(g, layout = "fr", niter = 1500,
                                 start.temp = sqrt(igraph::vcount(g)) * 3)
  layout_coords$x <- layout_coords$x * 1.7
  layout_coords$y <- layout_coords$y * 1.7

  node_size_range <- c(3, 10)

  label_data <- as.data.frame(layout_coords) %>%
    dplyr::mutate(
      has_label      = node_type == "Pathway" | (node_type == "Protein" & sig_label),
      display_label  = dplyr::case_when(
        node_type == "Pathway"             ~ label_wrapped,
        node_type == "Protein" & sig_label ~ name,
        TRUE                               ~ ""
      ),
      label_fontface = ifelse(node_type == "Pathway", category_fontface, "plain"),
      label_size     = ifelse(has_label, font_size * 0.3, font_size * 0.3),
      point.size     = scales::rescale(node_size, to = node_size_range,
                                       from = range(node_size, na.rm = TRUE))
    )

  p <- suppressWarnings(
    ggraph(layout_coords) +
      geom_edge_link(alpha = 0.2, color = "#383838", width = 0.6) +
      geom_node_point(aes(filter = node_type == "Pathway", shape = node_type, size = node_size), fill = "darkgoldenrod1", color = "black") +
      geom_node_point(aes(filter = node_type == "Protein", fill = value, shape = node_type, size = node_size), color = "black") +
      ggrepel::geom_text_repel(
        data               = label_data,
        aes(x = x, y = y, label = display_label, fontface = label_fontface, point.size = point.size),
        size               = I(label_data$label_size),
        color              = scales::alpha("black", 0.7),
        bg.color           = scales::alpha("white", 0.5),
        bg.r               = 0.15,
        # handle label-on-label overlaps near dense hubs:
        force              = repel_force, force_pull   = repel_force_pull,
        box.padding        = repel_box_padding, point.padding = 0.4,
        max.overlaps       = Inf,
        max.iter           = 1e5, max.time         = repel_max_time,
        segment.color      = "#2b2b2b", segment.size = 0.3,
        min.segment.length = 0.2,
        seed               = repel_seed,
        lineheight         = 0.85,
        show.legend        = FALSE
      ) +
      scale_fill_gradient2(low = "#2166AC", mid = "white", high = "#B2182B",
                           midpoint = 0, na.value = "grey70", name = expression(beta)) +
      scale_shape_manual(values = c("Pathway" = 23, "Protein" = 21), name = "Node Type", guide = guide_legend(override.aes = list(size = 5, color = "black", fill = c("darkgoldenrod1", "white")))) +
      scale_size_continuous(name = "-log10(p-adj)", range = node_size_range) +
      # Extra room around the nodes: ggrepel keeps labels inside the panel, so without it the
      # labels of outer nodes pile up against the panel edge and overlap
      scale_x_continuous(expand = expansion(mult = panel_expand)) +
      scale_y_continuous(expand = expansion(mult = panel_expand)) +
      theme_graph(base_family = font_style) +
      theme(
        legend.text      = element_text(size = font_size),
        legend.title     = element_text(size = font_size),
        legend.key.size  = unit(1.2, "lines"),
        legend.spacing.y = unit(0.3, "lines")
      )
  )
  return(p)
}