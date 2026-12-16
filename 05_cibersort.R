# ==============================================================================
# 05_cibersort.R
# Purpose: Estimate 22 immune cell fractions per patient (CIBERSORT, LM22) and
#          test their association with risk group (Wilcoxon) and risk score
#          (Spearman).
# Input:   results1/expr_tumor_vst_genesymbol.rds, results1/full_survival_with_risk.rds,
#          LM22.txt and CIBERSORT.R (CIBERSORT website; placed in the project folder)
# Output:  results1/ (CIBERSORT results, group and correlation tables), plots1/
# ==============================================================================

set.seed(123)

library(dplyr)
library(ggplot2)
library(ggpubr)
library(reshape2)
library(pheatmap)
library(tidyr)
library(ggsignif)
library(rstatix)
library(coin)     # required by rstatix::wilcox_effsize()
library(corrplot)

dir.create("results1", showWarnings = FALSE, recursive = TRUE)
dir.create("plots1", showWarnings = FALSE, recursive = TRUE)

# Colours
col_low            <- "#3B6FB6"
col_high           <- "#D73027"
col_diverging_mid  <- "white"

col_categorical_8 <- c(
  "#2a78d6",  # blue
  "#eb6834",  # orange
  "#1baf7a",  # aqua
  "#eda100",  # yellow
  "#e87ba4",  # magenta
  "#008300",  # green
  "#4a3aa7",  # violet
  "#e34948"   # red
)

# --- Load expression and risk data --------------------------------------------
expr_tumor_ciber <- readRDS("results1/expr_tumor_vst_genesymbol.rds")
survival_patient_ciber <- readRDS("results1/full_survival_with_risk.rds")
dim(expr_tumor_ciber)           # 19,616 x 545
dim(survival_patient_ciber)     # 541 x 9

# --- Match patients -----------------------------------------------------------
colnames(expr_tumor_ciber) <- substr(colnames(expr_tumor_ciber), 1, 12)

common_patients_ciber <- intersect(colnames(expr_tumor_ciber), survival_patient_ciber$patient_id)
length(common_patients_ciber)   # 541

expr_tumor_ciber <- expr_tumor_ciber[, common_patients_ciber]

survival_patient_ciber <- survival_patient_ciber[
  survival_patient_ciber$patient_id %in% common_patients_ciber,
]
survival_patient_ciber <- survival_patient_ciber[
  match(colnames(expr_tumor_ciber), survival_patient_ciber$patient_id),
]

stopifnot(all(colnames(expr_tumor_ciber) == survival_patient_ciber$patient_id))

# --- Restrict to LM22 signature genes, write CIBERSORT input ------------------
lm22_ciber <- read.table("LM22.txt", header = TRUE, sep = "\t", row.names = 1)
dim(lm22_ciber)   # 547 x 22

common_genes_ciber <- intersect(rownames(expr_tumor_ciber), rownames(lm22_ciber))
length(common_genes_ciber)

tumor_filtered_ciber <- expr_tumor_ciber[common_genes_ciber, ]
dim(tumor_filtered_ciber)

write.table(
  tumor_filtered_ciber,
  file = "CIBERSORT_tumor_filtered_updated1.txt",
  sep = "\t", quote = FALSE, col.names = NA
)

# --- Run CIBERSORT (no quantile normalisation, appropriate for RNA-seq) -------
source("CIBERSORT.R")

cibersort_res_risk <- CIBERSORT(
  "LM22.txt",
  "CIBERSORT_tumor_filtered_updated1.txt",
  perm = 100,
  QN = FALSE
)
dim(cibersort_res_risk)   # 541 x 25 (22 cell types + P-value, Correlation, RMSE)

saveRDS(cibersort_res_risk, "results1/cibersort_res_risk.rds")

cibersort_df_risk <- as.data.frame(cibersort_res_risk)

# --- Deconvolution quality ----------------------------------------------------
table(cibersort_df_risk$`P-value` < 0.05)
mean(cibersort_df_risk$`P-value` < 0.05)
summary(cibersort_df_risk$RMSE)
summary(cibersort_df_risk$Correlation)

cibersort_df_risk$patient_id <- rownames(cibersort_df_risk)

# --- Merge with risk data -----------------------------------------------------
ciber_merged_risk <- merge(survival_patient_ciber, cibersort_df_risk, by = "patient_id")
dim(ciber_merged_risk)
table(ciber_merged_risk$risk_group)
sum(is.na(ciber_merged_risk))   # 0

saveRDS(ciber_merged_risk, "results1/ciber_merged_risk.rds")

immune_cols_risk <- colnames(cibersort_df_risk)[1:22]
length(immune_cols_risk)   # 22

# --- Risk-group comparison: Wilcoxon, effect size, BH FDR (22 cells) ----------
pvals_risk <- sapply(immune_cols_risk, function(cell) {
  wilcox.test(ciber_merged_risk[[cell]] ~ ciber_merged_risk$risk_group)$p.value
})
p_adj_risk <- p.adjust(pvals_risk, method = "BH")

effect_sizes <- sapply(immune_cols_risk, function(cell) {
  rstatix::wilcox_effsize(
    data = ciber_merged_risk,
    formula = as.formula(paste0("`", cell, "` ~ risk_group"))
  )$effsize
})
effect_sizes <- unname(effect_sizes)

results_risk <- data.frame(
  Cell = immune_cols_risk,
  Effect_size = effect_sizes,
  P_value = pvals_risk,
  FDR = p_adj_risk,
  row.names = NULL
) %>% arrange(FDR)

results_risk
cat("Significant immune cells (FDR < 0.05):", sum(results_risk$FDR < 0.05), "\n")

write.csv(results_risk, "results1/CIBERSORT_group_comparison.csv", row.names = FALSE)

# --- Correlation with continuous risk score: Spearman (22 cells) --------------
cor_results_risk <- data.frame()
for (cell in immune_cols_risk) {
  test <- cor.test(ciber_merged_risk[[cell]], ciber_merged_risk$risk_score, method = "spearman")
  cor_results_risk <- rbind(cor_results_risk,
                            data.frame(Cell = cell, Correlation = test$estimate, P_value = test$p.value))
}
cor_results_risk$FDR <- p.adjust(cor_results_risk$P_value, method = "BH")
cor_results_risk <- cor_results_risk[order(cor_results_risk$FDR), ]

cor_results_risk
cat("Risk-score correlated immune cells (FDR < 0.05):", sum(cor_results_risk$FDR < 0.05), "\n")

write.csv(cor_results_risk, "results1/CIBERSORT_risk_correlations.csv", row.names = FALSE)

# --- Cells significant in both analyses ---------------------------------------
sig_group_cells <- results_risk$Cell[results_risk$FDR < 0.05]
sig_cor_cells <- cor_results_risk$Cell[cor_results_risk$FDR < 0.05]
overlap_cells <- intersect(sig_group_cells, sig_cor_cells)

length(overlap_cells)
overlap_cells
# The overlap set feeds the heatmap and the correlation scatterplots below.

# --- Immune heatmap (overlap cells, patients ordered by risk score) -------------
col_risk_low  <- "#6BBFB0"   # RiskGroup annotation, Low
col_risk_high <- "salmon"    # RiskGroup annotation, High

mat_risk <- cibersort_df_risk[, overlap_cells]
rownames(mat_risk) <- cibersort_df_risk$patient_id

order_idx_risk <- order(ciber_merged_risk$risk_score)
mat_risk <- mat_risk[order_idx_risk, ]
mat_risk <- t(mat_risk)

annotation_col_risk <- data.frame(
  RiskGroup = ciber_merged_risk$risk_group[order_idx_risk],
  RiskScore = ciber_merged_risk$risk_score[order_idx_risk]
)
rownames(annotation_col_risk) <- colnames(mat_risk)

ann_colors <- list(
  RiskGroup = c(Low = col_risk_low, High = col_risk_high),
  RiskScore = colorRampPalette(c("white", "maroon"))(100)
)
heatmap_colors_ciber <- colorRampPalette(c(col_low, col_diverging_mid, col_high))(100)

pheatmap(
  mat_risk, scale = "row", cluster_rows = TRUE, cluster_cols = FALSE,
  annotation_col = annotation_col_risk, annotation_colors = ann_colors,
  show_colnames = FALSE, fontsize_row = 9, border_color = NA,
  color = heatmap_colors_ciber,
  breaks = seq(-2.5, 2.5, length.out = 101),
  main = "Immune Landscape Ordered by Risk Score"
)

dev.copy(pdf, "plots1/IMMUNE HEATMAP.pdf", width = 8, height = 5)
dev.off()
dev.copy(png, filename = "plots1/IMMUNE HEATMAP.png",
         width = 8, height = 5, units = "in", res = 300)
dev.off()

# --- Immune cell differences across risk groups (violin + box) ----------------
# Cells are listed by hand in a set order; they must all be in `overlap_cells`.
cells_use_risk <- c(
  "Dendritic cells activated",
  "T cells regulatory (Tregs)",
  "T cells CD8",
  "Dendritic cells resting",
  "T cells CD4 memory activated",
  "NK cells resting",
  "Plasma cells"
)

col_low            <- "#6BBFB0"   # Low risk
col_high           <- "salmon"    # High risk
col_diverging_mid  <- "white"

immune_plot_data_risk <- ciber_merged_risk %>%
  dplyr::select(risk_group, all_of(cells_use_risk)) %>%
  pivot_longer(-risk_group, names_to = "Cell", values_to = "Fraction")

immune_plot_data_risk$Cell <- factor(immune_plot_data_risk$Cell, levels = cells_use_risk)

ggplot(immune_plot_data_risk, aes(x = risk_group, y = Fraction, fill = risk_group)) +
  geom_violin(trim = FALSE, alpha = 0.65, color = NA) +
  geom_boxplot(width = 0.18, outlier.shape = NA, linewidth = 0.5, alpha = 0.9) +
  geom_jitter(width = 0.12, alpha = 0.1, size = 0.9, color = "black") +
  facet_wrap(~Cell, scales = "free_y", ncol = 4) +
  stat_compare_means(method = "wilcox.test", label = "p.format",
                     label.y.npc = 0.92, label.x = 1.25, size = 3) +
  scale_fill_manual(values = c(Low = col_low, High = col_high)) +
  theme_classic(base_size = 12) +
  theme(legend.position = "none",
        strip.text = element_text(face = "plain", size = 7),
        axis.text = element_text(color = "black")) +
  labs(x = "Risk Group", y = "Estimated Cell Fraction")

dev.copy(pdf, "plots1/IMMUNE CELL DIFFERENCES ACROSS RISK GROUPS.pdf", width = 7, height = 5)
dev.off()
dev.copy(png, filename = "plots1/IMMUNE CELL DIFFERENCES ACROSS RISK GROUPS.png",
         width = 7, height = 5, units = "in", res = 300)
dev.off()

# --- Correlation scatterplots (overlap cells vs risk score) -------------------
top_cor_cells_risk <- overlap_cells
colors_use <- col_categorical_8[((seq_along(top_cor_cells_risk) - 1) %% length(col_categorical_8)) + 1]

plot_list <- list()
for (i in seq_along(top_cor_cells_risk)) {
  cell <- top_cor_cells_risk[i]
  p <- ggplot(ciber_merged_risk, aes(x = risk_score, y = .data[[cell]])) +
    geom_point(color = "grey30", alpha = 0.25, size = 1.2) +
    geom_smooth(method = "lm", se = TRUE, color = colors_use[i], fill = colors_use[i],
                alpha = 0.18, linewidth = 1.3) +
    stat_cor(method = "spearman", size = 3.5, label.x.npc = "left", label.y.npc = "top") +
    theme_classic(base_size = 12) +
    labs(title = cell, x = "Risk Score", y = NULL)
  plot_list[[i]] <- p
}

ggarrange(plotlist = plot_list, ncol = 2, nrow = ceiling(length(plot_list) / 2))

dev.copy(pdf, "plots1/CORRELATION SCATTERPLOTS.pdf", width = 6, height = 5)
dev.off()
dev.copy(png, filename = "plots1/CORRELATION SCATTERPLOTS.png",
         width = 6, height = 5, units = "in", res = 300)
dev.off()

# --- Immune cell correlation matrix (all 22 cells) ----------------------------
corr_mat <- cor(cibersort_df_risk[, immune_cols_risk], method = "spearman")

corrplot(
  corr_mat, method = "color", type = "upper", order = "hclust",
  tl.col = "black", tl.cex = 0.8, cl.cex = 0.8, cl.ratio = 0.2,
  col = colorRampPalette(c(col_high, col_diverging_mid, col_low))(100),
  mar = c(0, 0, 1, 0)
)

dev.copy(pdf, "plots1/Immune Cell Correlation Matrix.pdf", width = 7, height = 6)
dev.off()
dev.copy(png, filename = "plots1/Immune Cell Correlation Matrix.png",
         width = 7, height = 6, units = "in", res = 300)
dev.off()

