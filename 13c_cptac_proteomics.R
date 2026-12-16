# ==============================================================================
# 13c_cptac_proteomics.R
# Purpose: Protein-level analysis in CPTAC-UCEC (BCM proteomics, tumours;
#          Zenodo record 8394329), using the same risk groups as script 13.
#          Every protein or score is tested the same way: Wilcoxon test
#          (unadjusted) and a linear model with subtype (adjusted), with
#          Benjamini-Hochberg FDR within each family.
#
# Parts:   H1  protein availability (no testing)
#          H2  single proteins
#          H3  protein GSVA (Hallmark pathways)
#          H4  RNA vs protein pathway figure
#
# Notes:   A protein is eligible for testing if fewer than 50% of its values are
#          missing among the 94 patients with a subtype.
#          Eligible proteins here: TIMP3, PTGIS, IHH, SPN, GZMK, HAVCR2, IDO1.
#          Protein GSVA uses only proteins with no missing values (n = 94).
#
# Input:   cptac_r/cptac_ucec_102.rds, cptac_r/checkpoints/cptac_groups_subtype.csv
#          (from 13_cptac_external_validation.R)
#          cptac_r/gsva/cptac_gsva_results.csv (from 13b_cptac_gsva_tide_extension.R)
#          results1/pathway_results.rds (from 04_gsva.R)
# Output:  cptac_r/proteomics/
#          plots1/cptac_figures/   (figure, 300 dpi)
# ==============================================================================

# --- Setup --------------------------------------------------------------------
setwd("E:/TCGA_UCEC_Project")
options(timeout = 1200, width = 170)
set.seed(123)

for (p in c("ggplot2", "msigdbr"))
  if (!requireNamespace(p, quietly = TRUE)) install.packages(p)
if (!requireNamespace("BiocManager", quietly = TRUE)) install.packages("BiocManager")
if (!requireNamespace("GSVA", quietly = TRUE)) BiocManager::install("GSVA", update = FALSE, ask = FALSE)
suppressPackageStartupMessages({ library(ggplot2); library(GSVA); library(msigdbr) })

for (dr in c("cptac_r/raw", "cptac_r/proteomics", "plots1/cptac_figures"))
  dir.create(dr, recursive = TRUE, showWarnings = FALSE)

sig9 <- c("TIMP3", "PTGIS", "IHH", "PPP1R16B", "CTSW", "ZNF683", "DIO2", "SPN", "GZMK")
cp10 <- c("PDCD1", "CTLA4", "LAG3", "TIGIT", "HAVCR2", "CD274", "PDCD1LG2", "CD27", "ICOS", "IDO1")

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

obj <- readRDS("cptac_r/cptac_ucec_102.rds")

# --- Part H1. Protein availability (no testing) -------------------------------
# "Testable" = at least 50% of patients have a value (fewer than 50% missing)
f <- "cptac_r/raw/proteomics_bcm_tumor.tsv.gz"
if (!file.exists(f)) download.file(paste0("https://zenodo.org/api/records/8394329/files/",
                                          "bcm-ucec-proteomics-UCEC_proteomics_gene_abundance_log2_reference_intensity_normalized_Tumor.txt.gz/content"),
                                   f, mode = "wb")
cat("[CHECK] MD5:", unname(tools::md5sum(f)), "\n")
p <- read.delim(f, check.names = FALSE)
stopifnot("idx" %in% names(p), !anyDuplicated(p$idx))
P <- as.matrix(p[, names(p) != "idx"]); stopifnot(is.numeric(P))
rownames(P) <- p$idx; colnames(P) <- sub("_T$", "", colnames(P))
stopifnot(!anyDuplicated(colnames(P)))
d <- load_groups()
id102 <- d$case_id; id94 <- d$case_id[!is.na(d$subtype)]
have102 <- intersect(id102, colnames(P)); have94 <- intersect(id94, colnames(P))
cat("[CHECK] Tumours in protein file:", ncol(P), "| matched 102:", length(have102),
    "| matched 94:", length(have94), "\n")
psym <- obj$gene_map$gene_name[match(rownames(P), obj$gene_map$gene)]
stopifnot(length(have102) > 0, length(have94) > 0)
M <- P[, have102, drop = FALSE]
cat("[CHECK] Value range:", range(M, na.rm = TRUE), "| missing %:", round(100 * mean(is.na(M)), 1), "\n")

avail <- function(g, set) {
  i <- which(psym == g)
  if (!length(i)) return(data.frame(set = set, gene = g, protein_id = NA, n_of_102 = 0, pct_102 = 0,
                                    n_of_94 = 0, pct_94 = 0, testable_102 = FALSE, testable_94 = FALSE))
  do.call(rbind, lapply(i, function(j) {
    n102 <- sum(!is.na(P[j, have102])); n94 <- sum(!is.na(P[j, have94]))
    data.frame(set = set, gene = g, protein_id = rownames(P)[j],
               n_of_102 = n102, pct_102 = round(100 * n102 / length(have102), 1),
               n_of_94 = n94, pct_94 = round(100 * n94 / length(have94), 1),
               testable_102 = n102 / length(have102) >= 0.5, testable_94 = n94 / length(have94) >= 0.5)
  }))
}
A <- rbind(do.call(rbind, lapply(sig9, avail, set = "Signature")),
           do.call(rbind, lapply(cp10, avail, set = "Checkpoint")))
print(A, row.names = FALSE)
write.csv(A, "cptac_r/proteomics/protein_availability.csv", row.names = FALSE)
saveRDS(list(protein = P, symbol = psym), "cptac_r/proteomics/cptac_protein_bcm.rds")
cat("[SAVED] cptac_r/proteomics/protein_availability.csv | Part H1 finished.\n")

# --- Part H2. Single proteins (eligible if < 50% missing among the 94) --------
pr <- readRDS("cptac_r/proteomics/cptac_protein_bcm.rds")
x <- d[d$case_id %in% colnames(pr$protein) & !is.na(d$subtype), ]; stopifnot(nrow(x) == 94)
miss_frac <- sapply(c(sig9, cp10), function(g) {
  i <- which(pr$symbol == g); if (!length(i)) return(1)
  stopifnot(length(i) == 1); mean(is.na(pr$protein[i, x$case_id])) })
genes <- names(miss_frac)[miss_frac < 0.5]
cat("[CHECK] Eligible proteins:", genes, "\n")
stopifnot(setequal(genes, c("TIMP3", "PTGIS", "IHH", "SPN", "GZMK", "HAVCR2", "IDO1")))
rsym <- obj$gene_map$gene_name[match(rownames(obj$expr), obj$gene_map$gene)]
res <- do.call(rbind, lapply(genes, function(g) {
  i <- which(pr$symbol == g); y <- x
  y$protein <- unname(pr$protein[i, y$case_id])
  j <- which(rsym == g); j <- j[which.max(apply(obj$expr[j, d$case_id, drop = FALSE], 1, var))]
  y$rna <- unname(obj$expr[j, y$case_id]); y <- y[!is.na(y$protein), ]
  fit <- lm(protein ~ risk_group + subtype, data = y)
  cf <- summary(fit)$coefficients["risk_groupHigh", ]; ci <- confint(fit)["risk_groupHigh", ]
  ct <- cor.test(y$rna, y$protein, method = "spearman", exact = FALSE)
  data.frame(gene = g, set = ifelse(g %in% sig9, "Signature", "Checkpoint"), n = nrow(y),
             pct_missing = round(100 * miss_frac[[g]], 1),
             n_Low = sum(y$risk_group == "Low"), n_High = sum(y$risk_group == "High"),
             median_Low = median(y$protein[y$risk_group == "Low"]),
             median_High = median(y$protein[y$risk_group == "High"]),
             unadj_p = wilcox.test(protein ~ risk_group, data = y, exact = FALSE)$p.value,
             adj_estimate = unname(cf["Estimate"]), adj_CI_low = unname(ci[1]), adj_CI_high = unname(ci[2]),
             adj_p = unname(cf["Pr(>|t|)"]), rna_protein_rho = unname(ct$estimate), rho_p = ct$p.value)
}))
res$unadj_FDR <- p.adjust(res$unadj_p, "BH"); res$adj_FDR <- p.adjust(res$adj_p, "BH")
cat("\n=== CPTAC proteomics: single proteins by risk group ===\n")
print(res, digits = 3, row.names = FALSE)
write.csv(res, "cptac_r/proteomics/cptac_protein_results.csv", row.names = FALSE)
cat("[SAVED] cptac_r/proteomics/cptac_protein_results.csv | Part H2 finished.\n")

# --- Part H3. Protein GSVA (complete proteins, n = 94) ------------------------
h <- if ("collection" %in% names(formals(msigdbr))) msigdbr(species = "Homo sapiens", collection = "H") else
  msigdbr(species = "Homo sapiens", category = "H")
sets <- lapply(split(h$gene_symbol, h$gs_name), unique); stopifnot(length(sets) == 50)

dd <- x
m <- pr$protein[, dd$case_id]
keep <- !is.na(pr$symbol) & pr$symbol != "" & rowSums(is.na(m)) == 0
m <- collapse(m[keep, ], pr$symbol[keep])
cat("[CHECK] Complete-protein matrix:", dim(m), "\n")
tcga <- readRDS("results1/pathway_results.rds"); tcga <- tcga[tcga$adj.P.Val < 0.05, ]
paths <- as.character(tcga$Pathway); stopifnot(length(paths) == 32, all(paths %in% names(sets)))
n_found <- sapply(sets, function(s) sum(s %in% rownames(m)))
test <- paths[n_found[paths] >= 10]
cat("[CHECK] Pathways tested:", length(test), "of 32 | excluded:", setdiff(paths, test), "\n")
scores <- gsva(gsvaParam(exprData = m, geneSets = sets[n_found >= 10], kcdf = "Gaussian"))
stopifnot(all(test %in% rownames(scores)), identical(colnames(scores), dd$case_id))
saveRDS(scores, "cptac_r/proteomics/cptac_protein_gsva_scores.rds")
resP <- do.call(rbind, lapply(test, function(v) {
  r <- test_score(dd, as.numeric(scores[v, dd$case_id]), v)
  r$unadj_median_diff <- r$median_High - r$median_Low
  r$n_proteins <- n_found[[v]]
  r$sig_genes <- paste(intersect(sig9, intersect(sets[[v]], rownames(m))), collapse = ",")
  names(r)[1] <- "pathway"; r
}))
resP$unadj_fdr <- p.adjust(resP$unadj_p, "BH"); resP$adj_fdr <- p.adjust(resP$adj_p, "BH")
resP$TCGA_logFC <- tcga$logFC[match(resP$pathway, paths)]
resP$same_dir_unadj <- sign(resP$unadj_median_diff) == sign(resP$TCGA_logFC)
resP$same_dir_adj   <- sign(resP$adj_estimate) == sign(resP$TCGA_logFC)
rna <- read.csv("cptac_r/gsva/cptac_gsva_results.csv")
resP$RNA_adj_fdr <- rna$adj_fdr[match(resP$pathway, rna$pathway)]
resP <- resP[order(resP$adj_fdr), ]
cat("[CHECK] Protein GSVA adjusted FDR < 0.05:", sum(resP$adj_fdr < 0.05), "/", nrow(resP), "\n")
write.csv(resP, "cptac_r/proteomics/cptac_protein_gsva_results.csv", row.names = FALSE)
cat("[SAVED] cptac_r/proteomics/cptac_protein_gsva_results.csv | Part H3 finished.\n")

# --- Part H4. RNA vs protein pathway figure -----------------------------------
stopifnot(nrow(rna) == 32, nrow(resP) == 32, sum(rna$adj_fdr < 0.05) == 5, sum(resP$adj_fdr < 0.05) == 8)
cc <- c("pathway", "adj_estimate", "adj_CI_low", "adj_CI_high", "adj_fdr", "TCGA_logFC")
rna2 <- rna[match(resP$pathway, rna$pathway), ]
df <- rbind(cbind(rna2[, cc], layer = "RNA"), cbind(resP[, cc], layer = "Protein"))
df$layer <- factor(df$layer, levels = c("RNA", "Protein"))
pretty_name <- function(x) {
  x <- tools::toTitleCase(tolower(gsub("_", " ", sub("HALLMARK_", "", x))))
  fix <- c("Tgf" = "TGF", "Kras" = "KRAS", "Myc" = "MYC", "E2f" = "E2F", "G2m" = "G2M", "P53" = "p53",
           "Il2" = "IL2", "Il6" = "IL6", "Jak" = "JAK", "Stat3" = "STAT3", "Stat5" = "STAT5",
           "Uv " = "UV ", " Dn" = " DN", " Up" = " UP", " v1" = " V1", " v2" = " V2")
  for (k in names(fix)) x <- gsub(k, fix[[k]], x, ignore.case = TRUE)
  x <- gsub("TGF Beta", "TGF-\u03b2", x); x <- gsub("IL6 JAK STAT3", "IL6/JAK/STAT3", x)
  gsub("IL2 STAT5", "IL2/STAT5", x)
}
ord <- resP$pathway[order(resP$adj_estimate)]; lab <- pretty_name(ord)
dag <- ord %in% c("HALLMARK_EPITHELIAL_MESENCHYMAL_TRANSITION", "HALLMARK_MYOGENESIS", "HALLMARK_APOPTOSIS")
lab[dag] <- paste0(lab[dag], " \u2020")
df$name <- factor(df$pathway, levels = ord, labels = lab)
df$tcga <- factor(ifelse(df$TCGA_logFC > 0, "Higher in high risk", "Lower in high risk"),
                  levels = c("Higher in high risk", "Lower in high risk"))
df$sig <- factor(ifelse(df$adj_fdr < 0.05, "FDR < 0.05", "FDR \u2265 0.05"), levels = c("FDR < 0.05", "FDR \u2265 0.05"))
p <- ggplot(df, aes(adj_estimate, name, colour = tcga)) +
  geom_vline(xintercept = 0, linetype = "dashed", colour = "grey45") +
  geom_linerange(aes(xmin = adj_CI_low, xmax = adj_CI_high), linewidth = 0.45) +
  geom_point(aes(shape = sig), size = 2.3, stroke = 0.8) + facet_wrap(~ layer) +
  scale_colour_manual(name = "TCGA direction",
                      values = c("Higher in high risk" = "#D55E00", "Lower in high risk" = "#5E3C99")) +
  scale_shape_manual(name = "CPTAC", drop = FALSE, values = c("FDR < 0.05" = 16, "FDR \u2265 0.05" = 1)) +
  labs(x = "Subtype-adjusted difference in GSVA score (high - low risk)", y = NULL) +
  theme_bw(base_size = 10) +
  theme(panel.grid.minor = element_blank(), strip.text = element_text(face = "bold"),
        axis.text.y = element_text(colour = "black"), legend.position = "bottom", legend.box = "vertical")
png("plots1/cptac_figures/FigureS_CPTAC_RNA_protein_pathways.png", width = 7.5, height = 8.5,
    units = "in", res = 300, type = "cairo"); print(p); dev.off()
cat("[SAVED] FigureS_CPTAC_RNA_protein_pathways.png | Part H4 finished.\n")

writeLines(capture.output(sessionInfo()), "cptac_r/sessionInfo_13c.txt")
cat("\nSCRIPT 13c DONE\n")

