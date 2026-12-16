# ==============================================================================
# paper_fig.R
# Purpose: Build every multi-panel manuscript figure (300 DPI PNG + LZW TIFF)
#   from the finished panel images. Output file names match the manuscript
#   figure numbers. Figure 1 (workflow) is drawn separately and is not made here.
#
# Input:   panel images in plots1/ (written by the analysis and figure scripts)
# Output:  plots1/paper_fig/Figure2 ... Figure14 (.png and .tiff)
# ==============================================================================

# --- Setup --------------------------------------------------------------------
for (p in c("magick", "pdftools")) {
  if (!requireNamespace(p, quietly = TRUE)) {
    install.packages(p)
  }
}
library(magick)
library(pdftools)

getwd()   # should be E:/TCGA_UCEC_Project

OUT_DIR <- "plots1/paper_fig"
dir.create(OUT_DIR, showWarnings = FALSE, recursive = TRUE)

# --- Functions ----------------------------------------------------------------

# Stops early, with a clear message, if any input image is missing
check_inputs <- function(paths) {
  paths <- unlist(paths)
  missing <- paths[!file.exists(paths)]
  if (length(missing) > 0) {
    stop("Missing input file(s):\n  ", paste(missing, collapse = "\n  "), call. = FALSE)
  }
  invisible(TRUE)
}

# Panels fill their row completely; labels are added last at a fixed size.
combine_figure <- function(row_paths, row_labels, output_basename,
                           output_dir = OUT_DIR,
                           target_height = 1320,
                           label_size = 85,
                           top_pad = 120,
                           quantize_png = TRUE,
                           outer_border = "40x40",
                           row_gap = 0,
                           height_weights = NULL) {   # e.g. c(1, 1, 2) = row 3 twice as tall
  
  stopifnot(length(row_paths) == length(row_labels))
  if (is.null(height_weights)) height_weights <- rep(1, length(row_paths))
  stopifnot(length(height_weights) == length(row_paths))
  check_inputs(row_paths)
  
  prep_panel_unlabeled <- function(path, th, top_pad, border_size = "20x20", pdf_density = 300) {
    if (grepl("\\.pdf$", path, ignore.case = TRUE)) {
      img <- image_read_pdf(path, density = pdf_density)
    } else {
      img <- image_read(path)
    }
    img <- tryCatch(image_trim(img), error = function(e) img)
    img <- image_border(img, "white", border_size)
    img <- image_resize(img, paste0("x", th))
    info <- image_info(img)
    canvas <- image_blank(width = info$width, height = info$height + top_pad, color = "white")
    image_composite(canvas, img, offset = paste0("+0+", top_pad))
  }
  
  rows_raw <- list()
  for (i in seq_along(row_paths)) {
    row_target_height <- round(target_height * height_weights[i])
    imgs <- lapply(row_paths[[i]], function(p) prep_panel_unlabeled(p, row_target_height, top_pad))
    
    if (row_gap > 0 && length(imgs) > 1) {
      spacer <- image_blank(width = row_gap, height = image_info(imgs[[1]])$height, color = "white")
      imgs_with_gaps <- list(imgs[[1]])
      for (j in 2:length(imgs)) imgs_with_gaps <- c(imgs_with_gaps, list(spacer), list(imgs[[j]]))
      imgs <- imgs_with_gaps
    }
    rows_raw[[i]] <- image_append(do.call(c, imgs))
  }
  
  widths <- sapply(rows_raw, function(r) image_info(r)$width)
  max_w <- max(widths)
  rows_scaled <- lapply(rows_raw, function(r) image_resize(r, paste0(max_w, "x")))
  
  panel_positions <- list()
  y_cursor <- 0
  for (i in seq_along(row_paths)) {
    scale_factor <- max_w / widths[i]
    row_target_height <- round(target_height * height_weights[i])
    imgs_unscaled <- lapply(row_paths[[i]], function(p) prep_panel_unlabeled(p, row_target_height, top_pad))
    panel_widths <- sapply(imgs_unscaled, function(im) image_info(im)$width)
    panel_widths_scaled <- panel_widths * scale_factor
    
    if (row_gap > 0 && length(panel_widths_scaled) > 1) {
      gap_scaled <- row_gap * scale_factor
      x_offsets <- cumsum(c(0, panel_widths_scaled[-length(panel_widths_scaled)] + gap_scaled))
    } else {
      x_offsets <- cumsum(c(0, panel_widths_scaled[-length(panel_widths_scaled)]))
    }
    
    panel_positions[[i]] <- data.frame(x = x_offsets, y = y_cursor,
                                       label = row_labels[[i]], stringsAsFactors = FALSE)
    y_cursor <- y_cursor + image_info(rows_scaled[[i]])$height
  }
  
  figure_final <- image_append(do.call(c, rows_scaled), stack = TRUE)
  
  all_positions <- do.call(rbind, panel_positions)
  for (k in seq_len(nrow(all_positions))) {
    figure_final <- image_annotate(
      figure_final, all_positions$label[k],
      size = label_size, weight = 700, color = "black",
      location = paste0("+", round(all_positions$x[k]) + 15, "+", round(all_positions$y[k]) + 20)
    )
  }
  
  figure_final <- image_border(figure_final, "white", outer_border)
  figure_final_flat <- image_flatten(image_background(figure_final, "white"))
  figure_final_flat <- image_background(figure_final_flat, "white", flatten = TRUE)
  
  dir.create(output_dir, showWarnings = FALSE, recursive = TRUE)
  png_path  <- file.path(output_dir, paste0(output_basename, ".png"))
  tiff_path <- file.path(output_dir, paste0(output_basename, ".tiff"))
  png_out <- if (quantize_png) image_quantize(figure_final_flat, max = 256, colorspace = "sRGB") else figure_final_flat
  
  image_write(png_out, png_path, format = "png", density = "300x300")
  image_write(figure_final_flat, tiff_path, format = "tiff", density = "300x300", compression = "LZW")
  
  cat("Saved:", png_path, "\nSaved:", tiff_path, "\n")
  print(figure_final_flat)
  invisible(figure_final_flat)
}

# For an already-finished single-panel image: 300 DPI, no alpha, LZW TIFF.
standardize_figure <- function(input_path, output_basename, output_dir = OUT_DIR,
                               quantize_png = TRUE) {
  check_inputs(input_path)
  img <- image_read(input_path)
  img_flat <- image_flatten(image_background(img, "white"))
  img_flat <- image_background(img_flat, "white", flatten = TRUE)
  
  dir.create(output_dir, showWarnings = FALSE, recursive = TRUE)
  png_path  <- file.path(output_dir, paste0(output_basename, ".png"))
  tiff_path <- file.path(output_dir, paste0(output_basename, ".tiff"))
  
  png_out <- if (quantize_png) image_quantize(img_flat, max = 256, colorspace = "sRGB") else img_flat
  
  image_write(png_out, png_path, format = "png", density = "300x300")
  image_write(img_flat, tiff_path, format = "tiff", density = "300x300", compression = "LZW")
  
  cat("Saved:", png_path, "\nSaved:", tiff_path, "\n")
  print(img_flat)
  invisible(img_flat)
}

# --- Figure 2: derivation of the stromal-associated prognostic signature ------
#   A volcano plot (stromal DEGs)   B LASSO cross-validation curve
#   C LASSO coefficient path        D final signature bar plot
combine_figure(
  row_paths  = list(
    c("plots1/Stromal-Associated Differentially Expressed Genes.png",
      "plots1/Cross Validation Curve lasso.png"),
    c("plots1/LASSO Coefficient Path.png",
      "plots1/lasso gene Prognostic Signature.png")
  ),
  row_labels = list(c("A", "B"), c("C", "D")),
  output_basename = "Figure2"
)

# --- Figure 3: discrimination of the risk score across cohorts ----------------
#   A risk score distribution   B survival status
#   C-E Kaplan-Meier (train, test, full)
#   F-H time-dependent AUROC (train, test, full)
combine_figure(
  row_paths  = list(
    c("plots1/Risk Score Distr.png", "plots1/survival status.png"),
    c("plots1/Train KM.png", "plots1/Test KM.png", "plots1/Full KM.png"),
    c("plots1/Train AUROC.png", "plots1/Test AUROC.png", "plots1/Full AUROC.png")
  ),
  row_labels = list(c("A", "B"), c("C", "D", "E"), c("F", "G", "H")),
  output_basename = "Figure3"
)

# --- Figure 4: multivariable Cox models ---------------------------------------
#   A age + stage adjusted   B molecular subtype adjusted
combine_figure(
  row_paths  = list(
    c("plots1/multicox age+stage.png", "plots1/multicox subtype-adjusted.png")
  ),
  row_labels = list(c("A", "B")),
  output_basename = "Figure4"
)

# --- Figure 5: calibration and clinical utility -------------------------------
#   A-C calibration (1, 3, 5 years)   D nomogram   E decision curve
combine_figure(
  row_paths  = list(
    c("plots1/cal1.png", "plots1/cal3.png", "plots1/cal5.png"),
    c("plots1/Nomogram1.png", "plots1/DCA.png")
  ),
  row_labels = list(c("A", "B", "C"), c("D", "E")),
  output_basename = "Figure5",
  row_gap = 60
)

# --- Figure 6: GSVA Hallmark pathways and CIBERSORT immune infiltration -------
#   A GSVA bar plot   B GSVA heatmap
#   C CIBERSORT differences   D CIBERSORT heatmap
combine_figure(
  row_paths  = list(
    c("plots1/GSVA BARPLOT (ALL SIGNIFICANT PATHWAYS).png",
      "plots1/GSVA HEATMAP (ALL SIGNIFICANT PATHWAYS).png"),
    c("plots1/IMMUNE CELL DIFFERENCES ACROSS RISK GROUPS.png",
      "plots1/IMMUNE HEATMAP.png")
  ),
  row_labels = list(c("A", "B"), c("C", "D")),
  output_basename = "Figure6",
  row_gap = 60
)

# --- Figure 7: single-cell analysis (5 primary tumours; one finished image) ---
standardize_figure(
  input_path = "plots1/scRNA/Figure7_scRNA.png",
  output_basename = "Figure7"
)

# --- Figure 8: molecular subtype, TMB and HRD ---------------------------------
#   A subtype composition   B significance summary
#   C TMB within subtype    D HRD within subtype
combine_figure(
  row_paths  = list(
    c("plots1/tmb_hrd_figures_clean/A3_panelA_subtype.png",
      "plots1/tmb_hrd_figures_clean/A3_panelD_significance.png"),
    c("plots1/tmb_hrd_figures_clean/A3_panelB_TMB.png"),
    c("plots1/tmb_hrd_figures_clean/A3_panelC_HRD.png")
  ),
  row_labels = list(c("A", "B"), c("C"), c("D")),
  output_basename = "Figure8"
)

# --- Figure 9: immunotherapy response (TIDE, responder rate, IPS) -------------
combine_figure(
  row_paths  = list(
    c("plots1/tide_figures_clean/TIDE.png",
      "plots1/tide_figures_clean/Responder_Rate_Barplot.png",
      "plots1/tide_figures_clean/IPS_Boxplot.png")
  ),
  row_labels = list(c("A", "B", "C")),
  output_basename = "Figure9"
)

# --- Figure 10: exclusion mechanism decomposition -----------------------------
combine_figure(
  row_paths  = list(
    c("plots1/tide_figures_clean/DysfunctionExclusion.png",
      "plots1/tide_figures_clean/CellTypes.png"),
    c("plots1/tide_figures_clean/Mechanism.png",
      "plots1/tide_figures_clean/Checkpoints.png")
  ),
  row_labels = list(c("A", "B"), c("C", "D")),
  output_basename = "Figure10"
)

# --- Figure 11: drug sensitivity across risk groups ---------------------------
#   A forest plot   B box plots
combine_figure(
  row_paths  = list(
    c("plots1/drug_figures_clean/drug_panelA_forest.png"),
    c("plots1/drug_figures_clean/drug_panelB_boxplots.png")
  ),
  row_labels = list(c("A"), c("B")),
  output_basename = "Figure11"
)

# --- Figure 12: CPTAC-UCEC checkpoints and tumour microenvironment ------------
combine_figure(
  row_paths  = list(
    c("plots1/cptac_figures/Figure12A_checkpoints.png"),
    c("plots1/cptac_figures/Figure12B_TME.png")
  ),
  row_labels = list(c("A"), c("B")),
  output_basename = "Figure12"
)

# --- Figure 13: CPTAC-UCEC TIDE, responder rate and GSVA ----------------------
#   A TIDE   B responder rate   C GSVA
combine_figure(
  row_paths  = list(
    c("plots1/cptac_figures/Figure13A_TIDE.png",
      "plots1/cptac_figures/Figure13B_responders.png"),
    c("plots1/cptac_figures/Figure13C_GSVA.png")
  ),
  row_labels = list(c("A", "B"), c("C")),
  output_basename = "Figure13"
)

# --- Figure 14: CRISPR essentiality (DepMap; one finished image) --------------
standardize_figure(
  input_path = "plots1/depmap_figures/DepMap_signature_gene_essentiality.png",
  output_basename = "Figure14"
)

# --- Final check: list what was written ---------------------------------------
expected <- c(paste0("Figure", 2:14, ".png"), paste0("Figure", 2:14, ".tiff"))
found <- file.exists(file.path(OUT_DIR, expected))
cat("\nWritten:", sum(found), "of", length(expected), "files\n")
if (!all(found)) cat("Missing:", paste(expected[!found], collapse = ", "), "\n")

