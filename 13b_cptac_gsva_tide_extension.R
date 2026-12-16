# ==============================================================================
# 13b_cptac_gsva_tide_extension.R
# Purpose: Extend the CPTAC-UCEC analysis of script 13 to Hallmark pathways
#          (GSVA) and to the TIDE and IPS immunotherapy-response scores, on the
#          same 102 patients (94 with a subtype for the adjusted models).
#
# Parts:   E  GSVA Hallmark pathways (+ Figure 13C)
#          F  TIDE (+ Figures 13A, 13B and the TIDE component figure)
#          G  IPS
#
# Notes:   CPTAC expression is already log2(x + 1) and is not logged again.
#          TIDE needs median-centred input and is run with TIDEpy (conda
#          environment "tide_env").
#          IPS has lower confidence here: it uses per-sample z-scores on an
#          RNA-seq matrix from a different pipeline than TCGA.
#          All p-values labelled "FDR" are Benjamini-Hochberg within each family.
#
# Input:   cptac_r/cptac_ucec_102.rds, cptac_r/checkpoints/cptac_groups_subtype.csv
#          (from 13_cptac_external_validation.R)
#          results1/pathway_results.rds (from 04_gsva.R), ips_calc/IPS_genes.txt
# Output:  cptac_r/gsva, cptac_r/tide, cptac_r/ips
#          plots1/cptac_figures/   (figures, 300 dpi)
# ==============================================================================

# --- Setup --------------------------------------------------------------------
setwd("E:/TCGA_UCEC_Project")
options(timeout = 1200, width = 170)
set.seed(123)

for (p in c("ggplot2", "reticulate", "msigdbr", "scales"))
  if (!requireNamespace(p, quietly = TRUE)) install.packages(p)
if (!requireNamespace("BiocManager", quietly = TRUE)) install.packages("BiocManager")
if (!requireNamespace("GSVA", quietly = TRUE)) BiocManager::install("GSVA", update = FALSE, ask = FALSE)
suppressPackageStartupMessages({ library(ggplot2); library(GSVA); library(msigdbr) })

for (dr in c("cptac_r/gsva", "cptac_r/tide", "cptac_r/ips", "plots1/cptac_figures"))
  dir.create(dr, recursive = TRUE, showWarnings = FALSE)

sig9 <- c("TIMP3", "PTGIS", "IHH", "PPP1R16B", "CTSW", "ZNF683", "DIO2", "SPN", "GZMK")
cols_rg <- c(Low = "#6BBFB0", High = "salmon")

# --- Helper functions (same as script 13) -------------------------------------
collapse <- function(m, symbol) {
  keep <- !is.na(symbol) & symbol != ""
  m <- m[keep, ]; symbol <- symbol[keep]
  o <- order(apply(m, 1, var), decreasing = TRUE)
  m <- m[o, ]; symbol <- symbol[o]
  m <- m[!duplicated(symbol), ]
  rownames(m) <- symbol[!duplicated(symbol)]
  m
}
load_groups <- function() {
  d <- read.csv("cptac_r/checkpoints/cptac_groups_subtype.csv")
  d$risk_group <- factor(d$risk_group, levels = c("Low", "High"))
  d$subtype[d$subtype %in% ""] <- NA
  d
}
png300 <- function(file, w, h, p) {
  png(file.path("plots1/cptac_figures", file), width = w, height = h, units = "in", res = 300)
  print(p); dev.off()
}
test_score <- function(d, y, label) {
  d$y <- y
  full <- d[!is.na(d$y), ]
  sub  <- full[!is.na(full$subtype), ]
  m  <- lm(y ~ risk_group + subtype, data = sub)
  cf <- summary(m)$coefficients["risk_groupHigh", ]
  ci <- confint(m)["risk_groupHigh", ]
  data.frame(score = label, n_unadj = nrow(full),
             median_Low  = median(full$y[full$risk_group == "Low"]),
             median_High = median(full$y[full$risk_group == "High"]),
             unadj_p = wilcox.test(y ~ risk_group, data = full, exact = FALSE)$p.value,
             n_adj = nobs(m), adj_estimate = unname(cf["Estimate"]),
             adj_CI_low = unname(ci[1]), adj_CI_high = unname(ci[2]),
             adj_p = unname(cf["Pr(>|t|)"]))
}
# Expression matrix with gene symbols (already log2(x + 1); not logged again)
expr_symbols <- function(obj, ids) {
  m <- obj$expr[, ids]
  stopifnot(ncol(m) == 102, !anyNA(m), max(m) < 30)
  collapse(m, obj$gene_map$gene_name[match(rownames(m), obj$gene_map$gene)])
}

obj <- readRDS("cptac_r/cptac_ucec_102.rds")

# --- Part E. GSVA Hallmark pathways (+ Figure 13C) ----------------------------
d <- load_groups()
m <- expr_symbols(obj, d$case_id)
cat("[CHECK] CPTAC expression matrix for GSVA:", dim(m), "\n")
h <- if ("collection" %in% names(formals(msigdbr))) msigdbr(species = "Homo sapiens", collection = "H") else
  msigdbr(species = "Homo sapiens", category = "H")
sets <- lapply(split(h$gene_symbol, h$gs_name), unique); stopifnot(length(sets) == 50)
scores <- gsva(gsvaParam(exprData = m, geneSets = sets, kcdf = "Gaussian"))
stopifnot(nrow(scores) == 50, identical(colnames(scores), d$case_id))
saveRDS(scores, "cptac_r/gsva/cptac_gsva_scores.rds")

# Test the pathways that were significant in TCGA (the number is taken from the file)
tcga <- readRDS("results1/pathway_results.rds")
tcga <- tcga[tcga$adj.P.Val < 0.05, ]; paths <- as.character(tcga$Pathway)
cat("[CHECK]", length(paths), "TCGA Hallmark pathways significant (FDR<0.05) -- tested in CPTAC\n")
stopifnot(length(paths) > 0, all(paths %in% rownames(scores)))
res <- do.call(rbind, lapply(paths, function(v) {
  r <- test_score(d, as.numeric(scores[v, d$case_id]), v)
  r$unadj_median_diff <- r$median_High - r$median_Low
  names(r)[1] <- "pathway"; r
}))
res$unadj_fdr <- p.adjust(res$unadj_p, "BH"); res$adj_fdr <- p.adjust(res$adj_p, "BH")
res$TCGA_logFC <- tcga$logFC[match(res$pathway, paths)]
res$same_dir_unadj <- sign(res$unadj_median_diff) == sign(res$TCGA_logFC)
res$same_dir_adj   <- sign(res$adj_estimate) == sign(res$TCGA_logFC)
res <- res[order(res$adj_fdr), ]
cat("\n=== CPTAC: GSVA pathways (of TCGA's FDR-significant pathways) ===\n")
print(res, digits = 4, row.names = FALSE)
cat("[CHECK] Adjusted FDR < 0.05:", sum(res$adj_fdr < 0.05), "/", nrow(res),
    "| AND same direction:", sum(res$adj_fdr < 0.05 & res$same_dir_adj), "\n")
write.csv(res, "cptac_r/gsva/cptac_gsva_results.csv", row.names = FALSE)

# Signature genes that are members of the Hallmark sets
hit <- unique(as.data.frame(h[h$gs_name %in% res$pathway & h$gene_symbol %in% sig9, c("gs_name", "gene_symbol")]))
hit$RNA_adj_fdr <- res$adj_fdr[match(hit$gs_name, res$pathway)]
print(hit[order(hit$gs_name), ], row.names = FALSE)

# Figure 13C
tc <- readRDS("results1/pathway_results.rds"); tc <- tc[match(res$pathway, as.character(tc$Pathway)), ]
stopifnot(nrow(res) == 32, !anyNA(tc$logFC))
lv <- c("TCGA-UCEC\n(log fold change)", "CPTAC unadjusted, n = 102\n(median difference)",
        "CPTAC adjusted, n = 94\n(model estimate)")
df <- rbind(data.frame(pathway = res$pathway, panel = lv[1], est = tc$logFC, fdr = tc$adj.P.Val),
            data.frame(pathway = res$pathway, panel = lv[2], est = res$unadj_median_diff, fdr = res$unadj_fdr),
            data.frame(pathway = res$pathway, panel = lv[3], est = res$adj_estimate, fdr = res$adj_fdr))
df$panel <- factor(df$panel, levels = lv)
ord <- as.character(tc$Pathway)[order(tc$logFC)]
df$pathway <- factor(df$pathway, levels = ord, labels = gsub("_", " ", sub("HALLMARK_", "", ord)))
df$sig <- factor(ifelse(df$fdr < 0.05, "FDR < 0.05", "FDR >= 0.05"), levels = c("FDR < 0.05", "FDR >= 0.05"))
p <- ggplot(df, aes(est, pathway, colour = panel, shape = sig)) +
  geom_vline(xintercept = 0, linetype = "dashed", colour = "grey50") +
  geom_point(size = 2.4, stroke = 0.9) +
  facet_wrap(~ panel, nrow = 1, scales = "free_x") +
  scale_colour_manual(values = setNames(c("#2166AC", "#B2182B", "#B2182B"), lv), guide = "none") +
  scale_shape_manual(values = c("FDR < 0.05" = 16, "FDR >= 0.05" = 1), name = NULL, drop = FALSE) +
  scale_x_continuous(breaks = scales::breaks_pretty(n = 4)) +
  labs(x = "High vs Low risk", y = NULL) + theme_bw(base_size = 10) +
  theme(legend.position = "top", panel.grid.minor = element_blank(),
        strip.text = element_text(size = 9, face = "bold"), axis.text.y = element_text(size = 8))
png300("Figure13C_GSVA.png", 11, 8, p)
cat("[SAVED] cptac_r/gsva/ + Figure13C_GSVA.png | Part E finished.\n")

# --- Part F. TIDE (TIDEpy through reticulate), statistics and figures ---------
Sys.setenv(CONDA_SOLVER = "classic")
library(reticulate); use_condaenv("tide_env", required = TRUE)
d <- load_groups()
m  <- expr_symbols(obj, d$case_id)
mc <- sweep(m, 1, apply(m, 1, median), "-")                 # TIDE needs median-centred input
stopifnot(max(abs(apply(mc, 1, median))) < 1e-8)
cat("[CHECK] Gene-wise median after centering (expect ~0): OK\n")
inp <- "cptac_r/tide/tide_input_cptac_n102.txt"; res_file <- "cptac_r/tide/tide_scores_cptac_n102.csv"
write.table(data.frame(GeneSymbol = rownames(mc), mc, check.names = FALSE),
            inp, sep = "\t", quote = FALSE, row.names = FALSE)
py_run_string(sprintf("
import pandas as pd
from importlib.metadata import version
from tidepy.pred import TIDE
df = pd.read_csv(r'%s', sep='\\t', index_col=0)
print('Python input shape:', df.shape)
result = TIDE(df, cancer='Other', pretreat=False, ignore_norm=True, vthres=0.)
result.to_csv(r'%s')
print('tidepy version:', version('tidepy'))
", normalizePath(inp, winslash = "/"),
                      file.path(normalizePath("cptac_r/tide", winslash = "/"), "tide_scores_cptac_n102.csv")))
stopifnot(file.exists(res_file))
tide <- read.csv(res_file, row.names = 1, check.names = FALSE)
cat("[CHECK] TIDE output columns:", names(tide), "\n")

# TIDE statistics
tide$case_id <- rownames(tide)
x <- merge(d, tide, by = "case_id"); stopifnot(nrow(x) == 102)
main <- test_score(x, x$TIDE, "TIDE")
vars <- c("Exclusion", "Dysfunction", "CAF", "MDSC", "TAM M2")
comp <- do.call(rbind, lapply(vars, function(v) test_score(x, x[[v]], v)))
comp$unadj_fdr <- p.adjust(comp$unadj_p, "BH")
comp$adj_fdr   <- p.adjust(comp$adj_p, "BH")
stopifnot(main$n_adj == 94)
cat("\n=== CPTAC: TIDE ===\n"); print(main); print(comp)
write.csv(x,    "cptac_r/tide/cptac_tide_merged_102.csv", row.names = FALSE)
write.csv(main, "cptac_r/tide/cptac_tide_main.csv", row.names = FALSE)
write.csv(comp, "cptac_r/tide/cptac_tide_components.csv", row.names = FALSE)

# Figures 13A, 13B and the TIDE component figure
base_th <- theme_bw(base_size = 11) + theme(panel.grid.minor = element_blank(), plot.subtitle = element_text(size = 9))
set.seed(123)
pA <- ggplot(x, aes(risk_group, TIDE, fill = risk_group)) +
  geom_boxplot(width = 0.6, alpha = 0.7, outlier.shape = NA) +
  geom_jitter(width = 0.15, height = 0, size = 0.9, alpha = 0.6) +
  scale_fill_manual(values = cols_rg, guide = "none") +
  labs(x = "Risk group", y = "TIDE score",
       subtitle = sprintf("Unadjusted p = %.2g (n = 102)\nSubtype-adjusted p = %.2g (n = 94)",
                          main$unadj_p, main$adj_p)) + base_th
png300("Figure13A_TIDE.png", 4.5, 4.5, pA)

resp <- as.character(x$Responder) %in% c("True", "TRUE")
tab <- table(x$risk_group, factor(resp, levels = c(FALSE, TRUE)))
stopifnot(tab["Low", "TRUE"] == 28, tab["High", "TRUE"] == 9)
b <- data.frame(risk_group = factor(c("Low", "High"), levels = c("Low", "High")),
                yes = as.vector(tab[c("Low", "High"), "TRUE"]),
                n = as.vector(rowSums(tab)[c("Low", "High")]))
b$pct <- 100 * b$yes / b$n
pB <- ggplot(b, aes(risk_group, pct, fill = risk_group)) + geom_col(width = 0.6) +
  geom_text(aes(label = sprintf("%.1f%%\n(%d/%d)", pct, yes, n)), vjust = -0.3, size = 3.5) +
  scale_fill_manual(values = cols_rg, guide = "none") +
  scale_y_continuous(limits = c(0, 75), expand = c(0, 0)) +
  labs(x = "Risk group", y = "Predicted responders (%)",
       subtitle = sprintf("Unadjusted chi-square p = %.2g", chisq.test(tab)$p.value)) + base_th
png300("Figure13B_responders.png", 4.5, 4.5, pB)

lab <- sapply(vars, function(v) {
  z <- comp[comp$score == v, ]
  sprintf("%s\nUnadjusted FDR = %.2g\nAdjusted FDR = %.2g", v, z$unadj_fdr, z$adj_fdr)
})
long <- do.call(rbind, lapply(vars, function(v)
  data.frame(risk_group = x$risk_group, value = x[[v]], panel = lab[[v]])))
long$panel <- factor(long$panel, levels = unname(lab))
set.seed(123)
pS <- ggplot(long, aes(risk_group, value, fill = risk_group)) +
  geom_boxplot(width = 0.6, alpha = 0.7, outlier.shape = NA) +
  geom_jitter(width = 0.15, height = 0, size = 0.7, alpha = 0.55) +
  facet_wrap(~ panel, scales = "free_y", ncol = 3) +
  scale_fill_manual(values = cols_rg, guide = "none") +
  labs(x = "Risk group", y = "TIDE component score") + base_th + theme(strip.text = element_text(size = 9))
png300("FigureS_CPTAC_TIDE_components.png", 8, 6.5, pS)
cat("[SAVED] cptac_r/tide/ + TIDE figures | Part F finished.\n")

# --- Part G. Immunophenoscore (lower confidence, see header) ------------------
d <- load_groups(); m <- expr_symbols(obj, d$case_id)
stopifnot(file.exists("ips_calc/IPS_genes.txt"))
G <- read.delim("ips_calc/IPS_genes.txt", check.names = FALSE)
stopifnot(all(c("GENE", "NAME", "WEIGHT") %in% names(G)))
G$GENE <- as.character(G$GENE); G$NAME <- as.character(G$NAME)
groups <- unique(G$NAME); stopifnot(length(groups) == 26)
miss <- setdiff(G$GENE, rownames(m))
cat("[CHECK] IPS genes:", length(unique(G$GENE)), "| missing from CPTAC:", length(miss), "\n")
if (length(miss)) print(miss)
ipsmap <- function(x) if (x <= 0) 0 else if (x >= 3) 10 else round(x * 10 / 3)
ips <- do.call(rbind, lapply(colnames(m), function(s) {
  ge <- m[, s]
  z  <- (ge[match(G$GENE, rownames(m))] - mean(ge)) / sd(ge)
  wg <- sapply(groups, function(g) mean(z[G$NAME == g], na.rm = TRUE) * mean(G$WEIGHT[G$NAME == g]))
  stopifnot(all(is.finite(wg)))
  p <- c(MHC = mean(wg[1:10]), CP = mean(wg[11:20]), EC = mean(wg[21:24]), SC = mean(wg[25:26]))
  data.frame(case_id = s, t(p), AZ = sum(p), IPS = ipsmap(sum(p)))
}))
x <- merge(d, ips, by = "case_id"); stopifnot(nrow(x) == 102, all(x$IPS >= 0 & x$IPS <= 10))
res <- test_score(x, x$IPS, "IPS")
cat("\n=== CPTAC: IPS ===\n")
print(res, digits = 4, row.names = FALSE); print(table(x$risk_group, x$IPS))
write.csv(res, "cptac_r/ips/cptac_ips_results.csv", row.names = FALSE)
write.csv(x,   "cptac_r/ips/cptac_ips_scores_102.csv", row.names = FALSE)
cat("[SAVED] cptac_r/ips/ | Part G finished.\n")

writeLines(capture.output(sessionInfo()), "cptac_r/sessionInfo_13b.txt")
cat("\nSCRIPT 13b DONE (next: 13c_cptac_proteomics.R)\n")
