# ==============================================================================
# cptac_figures.R
# Purpose: CPTAC-UCEC figures.
#   Figure 12A: immune checkpoint genes, TCGA vs CPTAC subtype-adjusted effects
#   Figure 12B: CPTAC tumour-microenvironment scores by risk group
#
# Input:   results1/checkpoint_gene_results.csv
#          cptac_r/checkpoints/cptac_checkpoint_102.csv
#          cptac_r/tme/cptac_tme_results.csv, cptac_r/tme/cptac_tme_scores.csv
# Output:  plots1/cptac_figures/Figure12A_checkpoints.png
#          plots1/cptac_figures/Figure12B_TME.png   (300 dpi)
# ==============================================================================

# --- Setup --------------------------------------------------------------------
setwd("E:/TCGA_UCEC_Project")
for (p in c("ggplot2", "scales"))
  if (!requireNamespace(p, quietly = TRUE)) install.packages(p)
suppressPackageStartupMessages(library(ggplot2))

dir.create("plots1/cptac_figures", recursive = TRUE, showWarnings = FALSE)
cols_rg <- c(Low = "#6BBFB0", High = "salmon")

png300 <- function(file, w, h, p) {
  png(file.path("plots1/cptac_figures", file), width = w, height = h, units = "in", res = 300)
  print(p); dev.off()
}

# --- Figure 12A: checkpoint genes, TCGA vs CPTAC ------------------------------
tcga <- read.csv("results1/checkpoint_gene_results.csv")
res  <- read.csv("cptac_r/checkpoints/cptac_checkpoint_102.csv")
stopifnot(nrow(res) == 10, all(res$gene %in% tcga$variable),
          all(c("adj_estimate", "adj_p_fdr") %in% names(tcga)))

tc <- tcga[match(res$gene, tcga$variable), ]
labs_gene <- c(PDCD1 = "PDCD1 (PD-1)", CTLA4 = "CTLA4", LAG3 = "LAG3", TIGIT = "TIGIT",
               HAVCR2 = "HAVCR2 (TIM-3)", CD274 = "CD274 (PD-L1)", PDCD1LG2 = "PDCD1LG2 (PD-L2)",
               CD27 = "CD27", ICOS = "ICOS", IDO1 = "IDO1")
ord <- res$gene[order(tc$adj_estimate, decreasing = TRUE)]

df <- rbind(data.frame(gene = res$gene, cohort = "TCGA-UCEC", est = tc$adj_estimate,
                       lo = NA, hi = NA, fdr = tc$adj_p_fdr),
            data.frame(gene = res$gene, cohort = "CPTAC-UCEC (n = 94)", est = res$adj_estimate,
                       lo = res$adj_CI_low, hi = res$adj_CI_high, fdr = res$adj_fdr))
df$gene   <- factor(df$gene, levels = ord, labels = labs_gene[ord])
df$cohort <- factor(df$cohort, levels = c("TCGA-UCEC", "CPTAC-UCEC (n = 94)"))
df$sig    <- factor(ifelse(df$fdr < 0.05, "FDR < 0.05", "FDR >= 0.05"),
                    levels = c("FDR < 0.05", "FDR >= 0.05"))

pA <- ggplot(df, aes(est, gene, colour = cohort)) +
  geom_vline(xintercept = 0, linetype = "dashed", colour = "grey50") +
  geom_segment(data = df[!is.na(df$lo), ], aes(x = lo, xend = hi, y = gene, yend = gene),
               linewidth = 0.6) +
  geom_point(aes(shape = sig), size = 3, stroke = 1) +
  facet_wrap(~ cohort, scales = "free_x") +
  scale_colour_manual(values = c("TCGA-UCEC" = "#2166AC", "CPTAC-UCEC (n = 94)" = "#B2182B"),
                      guide = "none") +
  scale_shape_manual(values = c("FDR < 0.05" = 16, "FDR >= 0.05" = 1), name = NULL, drop = FALSE) +
  scale_x_continuous(breaks = scales::breaks_pretty(n = 4)) +
  labs(x = "Subtype-adjusted difference (High vs Low risk)", y = NULL) +
  theme_bw(base_size = 11) +
  theme(legend.position = "top", panel.grid.minor = element_blank(),
        strip.text = element_text(face = "bold"))
png300("Figure12A_checkpoints.png", 8, 5, pA)
cat("[SAVED] Figure12A_checkpoints.png | CPTAC genes with adjusted FDR < 0.05:",
    sum(res$adj_fdr < 0.05), "/ 10\n")

# --- Figure 12B: tumour microenvironment scores by risk group (CPTAC) ---------
tme <- read.csv("cptac_r/tme/cptac_tme_results.csv")
d   <- read.csv("cptac_r/tme/cptac_tme_scores.csv")
d$risk_group <- factor(d$risk_group, levels = c("Low", "High"))

vars2  <- c("ESTIMATE_Stromal", "ESTIMATE_Immune", "EPIC_CAFs", "CIBERSORT_M2")
titles <- c("ESTIMATE Stromal Score", "ESTIMATE Immune Score", "EPIC CAF fraction",
            "CIBERSORT M2 (absolute)")
stopifnot(all(vars2 %in% tme$score), all(vars2 %in% names(d)), nrow(d) == 102)

lab <- sapply(seq_along(vars2), function(i) {
  x <- tme[tme$score == vars2[i], ]
  sprintf("%s\nUnadjusted FDR = %.3f (n = %d)\nAdjusted FDR = %.3f (n = %d)",
          titles[i], x$unadj_fdr, x$n_unadj, x$adj_fdr, x$n_adj)
})
long <- do.call(rbind, lapply(seq_along(vars2), function(i)
  data.frame(risk_group = d$risk_group, value = d[[vars2[i]]], panel = lab[i])))
long <- long[!is.na(long$value), ]
long$panel <- factor(long$panel, levels = lab)

set.seed(123)
pB <- ggplot(long, aes(risk_group, value, fill = risk_group)) +
  geom_boxplot(width = 0.6, alpha = 0.7, outlier.shape = NA) +
  geom_jitter(width = 0.15, height = 0, size = 0.8, alpha = 0.6) +
  facet_wrap(~ panel, scales = "free_y", nrow = 2) +
  scale_fill_manual(values = cols_rg, guide = "none") +
  labs(x = "Risk group", y = "Score or estimated fraction") +
  theme_bw(base_size = 11) +
  theme(panel.grid.minor = element_blank(), strip.text = element_text(size = 9))
png300("Figure12B_TME.png", 7, 7, pB)
cat("[SAVED] Figure12B_TME.png | TME scores with adjusted FDR < 0.05:",
    sum(tme$adj_fdr < 0.05), "/ 4\n")

cat("\nFIGURE SCRIPT DONE\n")

