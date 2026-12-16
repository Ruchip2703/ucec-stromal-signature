# ==============================================================================
# 13_cptac_external_validation.R
# Purpose: Apply the 9-gene signature to an independent cohort, CPTAC-UCEC
#          (Dou et al. 2020, Cell; no patient overlap with TCGA-UCEC).
#
# Data:    Zenodo record 8394329. Expression is BCM RNA, already log2(x + 1);
#          it is not logged again.
#
# Parts:   A  data (RNA + clinical, 102 patients with survival)
#          B  survival (Cox on the continuous risk score; median split as secondary)
#          C  immune checkpoint genes (+ Figure 12A)
#          D  tumour microenvironment: EPIC, CIBERSORT, ESTIMATE (+ Figure 12B)
#
# Scope:   Survival is testable in this release (102 patients, 12 deaths), but
#          the number of events is small, so the Cox result is inconclusive.
#          Checkpoint and microenvironment scores are tested unadjusted and
#          subtype-adjusted, with Benjamini-Hochberg FDR within each family.
#          Subtype labels (94 of 102 patients) come from
#          cptac_validation/cptac_subtype_labels.csv, column GENOMICS_SUBTYPE
#          (cBioPortal study ucec_cptac_2020).
#
# Input:   results1/lasso_coefficients_dataframe.rds, results1/risk_score_cutoff.rds
#          results1/checkpoint_gene_results.csv     (from 09_checkpoint_exclusion.R)
#          cptac_validation/cptac_subtype_labels.csv   (subtype labels)
# Output:  cptac_r/   (survival, checkpoints, tme tables)
#          plots1/cptac_figures/   (figures, 300 dpi)
#          Read by 13b and 13c: cptac_r/cptac_ucec_102.rds,
#          cptac_r/checkpoints/cptac_groups_subtype.csv
# ==============================================================================

# --- Setup --------------------------------------------------------------------
setwd("E:/TCGA_UCEC_Project")
options(timeout = 1200, width = 170)
set.seed(123)

for (p in c("survival", "ggplot2", "remotes", "scales"))
  if (!requireNamespace(p, quietly = TRUE)) install.packages(p)
if (!requireNamespace("BiocManager", quietly = TRUE)) install.packages("BiocManager")
if (!requireNamespace("EPIC", quietly = TRUE)) remotes::install_github("GfellerLab/EPIC", upgrade = "never")
if (!requireNamespace("estimate", quietly = TRUE))
  install.packages("estimate", repos = "http://r-forge.r-project.org", type = "source")
suppressPackageStartupMessages({
  library(survival); library(ggplot2); library(EPIC); library(estimate)
})

raw <- "cptac_r/raw"
for (dr in c(raw, "cptac_r/survival", "cptac_r/checkpoints", "cptac_r/tme", "plots1/cptac_figures"))
  dir.create(dr, recursive = TRUE, showWarnings = FALSE)
sig9 <- c("TIMP3", "PTGIS", "IHH", "PPP1R16B", "CTSW", "ZNF683", "DIO2", "SPN", "GZMK")
cp10 <- c("PDCD1", "CTLA4", "LAG3", "TIGIT", "HAVCR2", "CD274", "PDCD1LG2", "CD27", "ICOS", "IDO1")
cols_rg <- c(Low = "#6BBFB0", High = "salmon")

# --- Helper functions ---------------------------------------------------------

# One row per gene symbol: keep the highest-variance entry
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
# Same test for every score: Wilcoxon (unadjusted) and lm with subtype (adjusted)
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
# Download once, with protection against partial files
get_file <- function(url, dest) {
  if (!file.exists(dest)) {
    tmp <- paste0(dest, ".part")
    stopifnot(download.file(url, tmp, mode = "wb") == 0, file.rename(tmp, dest))
  }
}

# --- Part A. Data (Zenodo 8394329) --------------------------------------------
base <- "https://zenodo.org/records/8394329/files/"
files <- c(
  clinical = "mssm-all_cancers-clinical-clinical_Pan-cancer.May2022.tsv.gz",
  rna      = "bcm-ucec-transcriptomics-UCEC-gene_rsem_removed_circRNA_tumor_normal_UQ_log2(x+1)_BCM.txt.gz",
  mapping  = "bcm-ucec-mapping-gencode.v34.basic.annotation-mapping.txt.gz",
  washu_fpkm = "washu-ucec-transcriptomics-EC_tumor_RNA-Seq_Expr_WashU_FPKM.tsv.gz",
  cibersort  = "washu-ucec-cibersort-CIBERSORT.Output_Abs_EC.txt.gz")
local <- setNames(file.path(raw, paste0(names(files), ".tsv.gz")), names(files))
for (k in names(files)) get_file(paste0(base, files[k], "?download=1"), local[k])
cat("\n=== File checksums ===\n"); print(tools::md5sum(local))

clin <- read.delim(local["clinical"], check.names = FALSE,
                   na.strings = c("", "NA"), comment.char = "")
names(clin) <- sub(".*/", "", names(clin))
clin <- clin[clin$tumor_code == "UCEC" &
               (is.na(clin$discovery_study) | clin$discovery_study != "No"), ]
clin <- clin[, !duplicated(names(clin))]
stopifnot(!anyDuplicated(clin$case_id))

x <- read.delim(local["rna"], check.names = FALSE)
if (is.character(x[[1]])) { gene_id <- x[[1]]; x <- x[, -1] } else gene_id <- rownames(x)
expr <- as.matrix(x); rownames(expr) <- gene_id
stopifnot(is.numeric(expr))
colnames(expr) <- gsub("_A", ".N", gsub("_T", "", colnames(expr)))
expr <- expr[, !grepl("\\.N$", colnames(expr))]          # tumours only
stopifnot(!anyDuplicated(colnames(expr)))

map <- unique(read.delim(local["mapping"], check.names = FALSE)[, c("gene", "gene_name")])
map <- map[map$gene %in% rownames(expr), ]
hits <- map[map$gene_name %in% sig9, ]
stopifnot(all(sig9 %in% hits$gene_name), !anyDuplicated(hits$gene_name))
sig <- expr[hits$gene[match(sig9, hits$gene_name)], ]; rownames(sig) <- sig9
cat("\n[CHECK] RNA tumours:", ncol(expr), "\n")
print(data.frame(non_missing = rowSums(!is.na(sig)), zeros = rowSums(sig == 0, na.rm = TRUE),
                 min = round(apply(sig, 1, min, na.rm = TRUE), 2),
                 median = round(apply(sig, 1, median, na.rm = TRUE), 2),
                 max = round(apply(sig, 1, max, na.rm = TRUE), 2)))

time   <- suppressWarnings(as.numeric(clin[["Overall survival, days"]]))
status <- suppressWarnings(as.numeric(clin[["Survival status (1, dead; 0, alive)"]]))
usable <- !is.na(time) & time > 0 & status %in% c(0, 1)
ids <- intersect(colnames(expr), clin$case_id[usable])
d <- clin[match(ids, clin$case_id), ]
d$os_days  <- as.numeric(d[["Overall survival, days"]])
d$os_event <- as.numeric(d[["Survival status (1, dead; 0, alive)"]])
cat("[CHECK] Clinical patients:", nrow(clin), "| RNA + survival:", length(ids),
    "| Deaths:", sum(d$os_event), "\n")
cat("[CHECK] Median follow-up, living (days):", median(d$os_days[d$os_event == 0]), "\n")
print(table(d$histologic_type, useNA = "ifany"))
print(table(d$tumor_stage_pathological, useNA = "ifany"))
saveRDS(list(clinical = d, expr = expr[, ids], gene_map = map), "cptac_r/cptac_ucec_102.rds")
stopifnot(nrow(clin) == 103, ncol(expr) == 104, length(ids) == 102, sum(d$os_event) == 12)
cat("[SAVED] cptac_r/cptac_ucec_102.rds | Part A finished: cohort counts match.\n")

# --- Part B. Survival ---------------------------------------------------------
# Primary: Cox model on the continuous risk score (per SD).
# Secondary: median split. CPTAC uses its own median, because the TCGA cutoff
# does not transfer across platforms.
obj   <- readRDS("cptac_r/cptac_ucec_102.rds")
coefs <- readRDS("results1/lasso_coefficients_dataframe.rds")
cutoff <- readRDS("results1/risk_score_cutoff.rds")
cat("\n[CHECK] Coefficients:\n"); print(coefs, digits = 10)
cat("[CHECK] TCGA cutoff (not used here):\n"); print(cutoff, digits = 10)

d <- obj$clinical; expr <- obj$expr; map <- obj$gene_map
hits <- map[map$gene_name %in% coefs$Gene, ]
stopifnot(nrow(coefs) == 9, setequal(hits$gene_name, coefs$Gene),
          !anyDuplicated(hits$gene_name), identical(colnames(expr), d$case_id))
sg <- expr[hits$gene[match(coefs$Gene, hits$gene_name)], ]
stopifnot(!anyNA(sg))
d$risk_score <- as.vector(t(sg) %*% coefs$Coefficient)
d$risk_z     <- as.numeric(scale(d$risk_score))
d$risk_group <- factor(ifelse(d$risk_score >= median(d$risk_score), "High", "Low"),
                       levels = c("Low", "High"))
stopifnot(nrow(d) == 102, sum(d$os_event) == 12)
print(summary(d$risk_score)); cat("SD:", sd(d$risk_score), "\n")

fit <- coxph(Surv(os_days, os_event) ~ risk_z, data = d)
s <- summary(fit); cidx <- concordance(fit); cse <- sqrt(as.numeric(cidx$var))
primary <- data.frame(
  n = fit$n, deaths = fit$nevent,
  HR_per_SD = s$conf.int[1, "exp(coef)"], CI_low = s$conf.int[1, "lower .95"],
  CI_high = s$conf.int[1, "upper .95"], Wald_p = s$coefficients[1, "Pr(>|z|)"],
  C_index = as.numeric(cidx$concordance),
  C_low = as.numeric(cidx$concordance) - 1.96 * cse,
  C_high = as.numeric(cidx$concordance) + 1.96 * cse)
cat("\n=== PRIMARY: Cox, continuous risk score ===\n"); print(primary, digits = 4)
print(cox.zph(fit))

km <- survfit(Surv(os_days / 365.25, os_event) ~ risk_group, data = d)
lr <- survdiff(Surv(os_days, os_event) ~ risk_group, data = d)
lr_p <- pchisq(lr$chisq, df = 1, lower.tail = FALSE)
cat("\n=== SECONDARY: median split ===\n")
print(table(Group = d$risk_group, Death = d$os_event)); cat("Log-rank p:", signif(lr_p, 4), "\n")
yrs <- 0:4
sm <- summary(km, times = yrs, extend = TRUE)
at_risk <- matrix(sm$n.risk, nrow = 2, byrow = TRUE,
                  dimnames = list(c("Low", "High"), paste0("Year_", yrs)))
print(at_risk)

cols <- c("#6BBFB0", "salmon")
png("plots1/cptac_figures/CPTAC_KM_OS.png", width = 6, height = 5.5, units = "in", res = 300)
par(mar = c(8, 5.5, 3, 1))
plot(km, col = cols, lwd = 2, mark.time = TRUE, xlim = c(0, 5), ylim = c(0, 1),
     xlab = "", ylab = "Overall survival probability", xaxt = "n",
     main = "CPTAC-UCEC: overall survival")
axis(1, at = 0:5); mtext("Time (years)", side = 1, line = 2.2)
legend("bottomleft", c("Low risk", "High risk"), col = cols, lwd = 2, bty = "n")
text(2.2, 0.15, paste("Log-rank p =", signif(lr_p, 3)), adj = 0)
mtext("At risk", side = 1, line = 3.6, at = -0.7, cex = 0.8)
for (i in 1:2) {
  mtext(rownames(at_risk)[i], side = 1, line = 3.6 + i, at = -0.7, cex = 0.8, col = cols[i])
  mtext(at_risk[i, ], side = 1, line = 3.6 + i, at = yrs, cex = 0.8)
}
dev.off()
write.csv(primary, "cptac_r/survival/cptac_primary_cox.csv", row.names = FALSE)
write.csv(d[, c("case_id", "os_days", "os_event", "risk_score", "risk_z", "risk_group")],
          "cptac_r/survival/cptac_risk_scores_102.csv", row.names = FALSE)
cat("[SAVED] cptac_r/survival/ | Part B finished.\n")

# --- Part C. Immune checkpoint genes (+ Figure 12A) ---------------------------
risk <- read.csv("cptac_r/survival/cptac_risk_scores_102.csv")
old  <- read.csv("cptac_validation/cptac_subtype_labels.csv")
tcga <- read.csv("results1/checkpoint_gene_results.csv")
d <- obj$clinical; expr <- obj$expr; map <- obj$gene_map
d$risk_group <- factor(risk$risk_group[match(d$case_id, risk$case_id)], levels = c("Low", "High"))
d$subtype <- as.character(old$GENOMICS_SUBTYPE[match(d$case_id, old$patient_id)])
d$subtype[d$subtype %in% ""] <- NA
stopifnot(nrow(d) == 102, identical(colnames(expr), d$case_id),
          all(table(d$risk_group) == 51), sum(!is.na(d$subtype)) == 94)
hits <- map[map$gene_name %in% cp10, ]
stopifnot(all(cp10 %in% hits$gene_name), !anyDuplicated(hits$gene_name),
          all(cp10 %in% tcga$variable))
cat("[CHECK] Subtype x risk group:\n"); print(table(d$subtype, d$risk_group))

res <- do.call(rbind, lapply(cp10, function(g) {
  r <- test_score(d, as.numeric(expr[hits$gene[match(g, hits$gene_name)], ]), g)
  names(r)[1] <- "gene"; r
}))
res$unadj_fdr <- p.adjust(res$unadj_p, "BH"); res$adj_fdr <- p.adjust(res$adj_p, "BH")
res$TCGA_adj_estimate <- tcga$adj_estimate[match(res$gene, tcga$variable)]
res$same_direction_adj <- sign(res$adj_estimate) == sign(res$TCGA_adj_estimate)
cat("\n=== CPTAC-UCEC: checkpoint genes by risk group ===\n")
print(res, digits = 3, row.names = FALSE)
cat("[CHECK] Adjusted FDR < 0.05:", sum(res$adj_fdr < 0.05), "/ 10\n")
write.csv(res, "cptac_r/checkpoints/cptac_checkpoint_102.csv", row.names = FALSE)
write.csv(d[, c("case_id", "risk_group", "subtype")],
          "cptac_r/checkpoints/cptac_groups_subtype.csv", row.names = FALSE)

# Figure 12A
tc <- tcga[match(res$gene, tcga$variable), ]
stopifnot("adj_p_fdr" %in% names(tc))
labs_gene <- c(PDCD1 = "PDCD1 (PD-1)", CTLA4 = "CTLA4", LAG3 = "LAG3", TIGIT = "TIGIT",
               HAVCR2 = "HAVCR2 (TIM-3)", CD274 = "CD274 (PD-L1)", PDCD1LG2 = "PDCD1LG2 (PD-L2)",
               CD27 = "CD27", ICOS = "ICOS", IDO1 = "IDO1")
ord <- res$gene[order(tc$adj_estimate, decreasing = TRUE)]
df <- rbind(data.frame(gene = res$gene, cohort = "TCGA-UCEC", est = tc$adj_estimate,
                       lo = NA, hi = NA, fdr = tc$adj_p_fdr),
            data.frame(gene = res$gene, cohort = "CPTAC-UCEC (n = 94)", est = res$adj_estimate,
                       lo = res$adj_CI_low, hi = res$adj_CI_high, fdr = res$adj_fdr))
df$gene <- factor(df$gene, levels = ord, labels = labs_gene[ord])
df$cohort <- factor(df$cohort, levels = c("TCGA-UCEC", "CPTAC-UCEC (n = 94)"))
df$sig <- factor(ifelse(df$fdr < 0.05, "FDR < 0.05", "FDR >= 0.05"),
                 levels = c("FDR < 0.05", "FDR >= 0.05"))
p <- ggplot(df, aes(est, gene, colour = cohort)) +
  geom_vline(xintercept = 0, linetype = "dashed", colour = "grey50") +
  geom_segment(data = df[!is.na(df$lo), ], aes(x = lo, xend = hi, y = gene, yend = gene), linewidth = 0.6) +
  geom_point(aes(shape = sig), size = 3, stroke = 1) +
  facet_wrap(~ cohort, scales = "free_x") +
  scale_colour_manual(values = c("TCGA-UCEC" = "#2166AC", "CPTAC-UCEC (n = 94)" = "#B2182B"), guide = "none") +
  scale_shape_manual(values = c("FDR < 0.05" = 16, "FDR >= 0.05" = 1), name = NULL, drop = FALSE) +
  scale_x_continuous(breaks = scales::breaks_pretty(n = 4)) +
  labs(x = "Subtype-adjusted difference (High vs Low risk)", y = NULL) +
  theme_bw(base_size = 11) +
  theme(legend.position = "top", panel.grid.minor = element_blank(), strip.text = element_text(face = "bold"))
png300("Figure12A_checkpoints.png", 8, 5, p)
cat("[SAVED] Figure12A_checkpoints.png | Part C finished.\n")

# --- Part D. Tumour microenvironment (+ Figure 12B) ---------------------------
# EPIC on WashU FPKM; ESTIMATE on BCM RNA; CIBERSORT absolute scores (WashU,
# precomputed)
grp <- load_groups(); ids <- obj$clinical$case_id
stopifnot(length(ids) == 102, setequal(ids, grp$case_id))

f <- read.delim(local["washu_fpkm"], check.names = FALSE)
fm <- as.matrix(f[, !(names(f) %in% c("gene_id", "gene_name"))])
colnames(fm) <- sub("-T$", "", colnames(fm))
fm <- fm[, intersect(ids, colnames(fm))]
stopifnot(ncol(fm) == 94, !anyNA(fm), min(fm) >= 0)
ep <- EPIC(bulk = collapse(fm, f$gene_name))
cat("[CHECK] EPIC convergence codes:\n"); print(table(ep$fit.gof$convergeCode, useNA = "ifany"))

bm <- collapse(obj$expr[, ids], obj$gene_map$gene_name[match(rownames(obj$expr), obj$gene_map$gene)])
inp <- "cptac_r/tme/estimate_input.txt"; com <- "cptac_r/tme/estimate_common.gct"
sco <- "cptac_r/tme/estimate_scores.gct"
write.table(bm, inp, sep = "\t", quote = FALSE)
filterCommonGenes(inp, com, id = "GeneSymbol")
estimateScore(com, sco, platform = "illumina")
es <- read.delim(sco, skip = 2, row.names = 1, check.names = FALSE)[, -1]
stopifnot(all(make.names(ids) %in% make.names(colnames(es))))
colnames(es) <- make.names(colnames(es))

cb <- read.delim(local["cibersort"], check.names = FALSE)
cb$id <- sub("-T$", "", cb[["Input Sample"]])

d <- grp
d$EPIC_CAFs <- ep$cellFractions[match(d$case_id, rownames(ep$cellFractions)), "CAFs"]
d$CIBERSORT_M2 <- cb[["Macrophages M2"]][match(d$case_id, cb$id)]
k <- match(make.names(d$case_id), colnames(es))
d$ESTIMATE_Stromal <- as.numeric(unlist(es["StromalScore", ])[k])
d$ESTIMATE_Immune  <- as.numeric(unlist(es["ImmuneScore", ])[k])
cat("[CHECK] CIBERSORT p < 0.05:", sum(cb[["P-value"]][cb$id %in% d$case_id] < 0.05), "/",
    sum(cb$id %in% d$case_id), "\n")

vars <- c("EPIC_CAFs", "CIBERSORT_M2", "ESTIMATE_Stromal", "ESTIMATE_Immune")
res <- do.call(rbind, lapply(vars, function(v) test_score(d, d[[v]], v)))
res$unadj_fdr <- p.adjust(res$unadj_p, "BH"); res$adj_fdr <- p.adjust(res$adj_p, "BH")
cat("\n=== CPTAC-UCEC: TME scores by risk group ===\n")
print(res, digits = 4, row.names = FALSE)
write.csv(res, "cptac_r/tme/cptac_tme_results.csv", row.names = FALSE)
write.csv(d,   "cptac_r/tme/cptac_tme_scores.csv", row.names = FALSE)

# EPIC sensitivity analysis: drop the 8 samples that did not converge
bad <- c("C3L-00139", "C3L-00771", "C3L-01246", "C3N-00383", "C3N-00389", "C3N-00734", "C3N-00848", "C3N-01211")
s <- d[!is.na(d$EPIC_CAFs) & !(d$case_id %in% bad), ]
m <- lm(EPIC_CAFs ~ risk_group + subtype, data = s)
cat("\n[CHECK] EPIC CAFs without non-converged samples, n =", nrow(s), "\n")
print(tapply(s$EPIC_CAFs, s$risk_group, median))
cat("Unadjusted raw p:", wilcox.test(EPIC_CAFs ~ risk_group, data = s, exact = FALSE)$p.value, "\n")
print(summary(m)$coefficients["risk_groupHigh", ])

# Figure 12B
titles <- c("ESTIMATE Stromal Score", "ESTIMATE Immune Score", "EPIC CAF fraction", "CIBERSORT M2 (absolute)")
vars2 <- c("ESTIMATE_Stromal", "ESTIMATE_Immune", "EPIC_CAFs", "CIBERSORT_M2")
lab <- sapply(seq_along(vars2), function(i) {
  x <- res[res$score == vars2[i], ]
  sprintf("%s\nUnadjusted FDR = %.3f (n = %d)\nAdjusted FDR = %.3f (n = %d)",
          titles[i], x$unadj_fdr, x$n_unadj, x$adj_fdr, x$n_adj)
})
long <- do.call(rbind, lapply(seq_along(vars2), function(i)
  data.frame(risk_group = d$risk_group, value = d[[vars2[i]]], panel = lab[i])))
long <- long[!is.na(long$value), ]; long$panel <- factor(long$panel, levels = lab)
set.seed(123)
p <- ggplot(long, aes(risk_group, value, fill = risk_group)) +
  geom_boxplot(width = 0.6, alpha = 0.7, outlier.shape = NA) +
  geom_jitter(width = 0.15, height = 0, size = 0.8, alpha = 0.6) +
  facet_wrap(~ panel, scales = "free_y", nrow = 2) +
  scale_fill_manual(values = cols_rg, guide = "none") +
  labs(x = "Risk group", y = "Score or estimated fraction") +
  theme_bw(base_size = 11) + theme(panel.grid.minor = element_blank(), strip.text = element_text(size = 9))
png300("Figure12B_TME.png", 7, 7, p)
cat("[SAVED] Figure12B_TME.png | Part D finished.\n")

writeLines(capture.output(sessionInfo()), "cptac_r/sessionInfo_13.txt")
cat("\nSCRIPT 13 DONE (next: 13b_cptac_gsva_tide_extension.R)\n")

