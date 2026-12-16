# ==============================================================================
# 15_tf_collectri.R
# Purpose: Transcription factor (TF) activity by risk group in TCGA-UCEC and
#   CPTAC-UCEC. Network: CollecTRI (OmniPath); method: decoupleR ULM.
#   Exploratory. The 9 signature genes are removed before inference.
#   Test: subtype-adjusted linear model (risk group + subtype), BH across TFs;
#   unadjusted Wilcoxon test reported alongside.
#   Only single-gene TFs with >= 10 targets in the matrix are scored.
#
# Input:   results1/expr_tumor_vst_genesymbol.rds
#          results1/lasso_coefficients_train.rds
#          results1/risk_score_cutoff.rds
#          results1/checkpoint_11a_risk_subtype.rds
#          cptac_r/tide/tide_input_cptac_n102.txt
#          cptac_r/checkpoints/cptac_groups_subtype.csv
# Output:  tf/*.csv, tf/collectri_human.rds, tf/sessionInfo_tf.txt
#          plots1/tf/*.png (300 dpi)
# ==============================================================================

# --- Setup --------------------------------------------------------------------
setwd("E:/TCGA_UCEC_Project")
set.seed(123)

for (p in c("BiocManager", "dplyr", "tibble", "tidyr", "ggplot2", "curl"))
  if (!requireNamespace(p, quietly = TRUE)) install.packages(p)
if (!requireNamespace("decoupleR", quietly = TRUE))
  BiocManager::install("decoupleR", ask = FALSE, update = FALSE)
suppressPackageStartupMessages({
  library(dplyr); library(tibble); library(tidyr); library(ggplot2); library(decoupleR)
})
dir.create("tf", showWarnings = FALSE)
dir.create("plots1/tf", recursive = TRUE, showWarnings = FALSE)

sig_genes <- c("TIMP3", "PTGIS", "IHH", "PPP1R16B", "CTSW", "ZNF683", "DIO2", "SPN", "GZMK")
MIN_TARGETS <- 10

# --- 1. TCGA: expression, score, group, subtype -------------------------------
expr_t <- readRDS("results1/expr_tumor_vst_genesymbol.rds")
stopifnot(is.matrix(expr_t), all(sig_genes %in% rownames(expr_t)))

cf <- readRDS("results1/lasso_coefficients_train.rds")
if (is.data.frame(cf)) {
  chr <- names(cf)[sapply(cf, function(z) is.character(z) || is.factor(z))]
  num <- names(cf)[sapply(cf, is.numeric)]
  genes <- if (length(chr) > 0) as.character(cf[[chr[1]]]) else rownames(cf)
  cf <- setNames(cf[[num[length(num)]]], genes)
} else if (is.matrix(cf) || inherits(cf, "Matrix")) {
  m <- as.matrix(cf); cf <- setNames(m[, 1], rownames(m))
}
cf <- cf[names(cf) != "(Intercept)" & !is.na(cf) & cf != 0]
stopifnot(setequal(names(cf), sig_genes))
cutoff <- as.numeric(unlist(readRDS("results1/risk_score_cutoff.rds")))[1]
stopifnot(abs(cutoff - (-0.8009306722)) < 1e-6)

score_t <- colSums(expr_t[names(cf), , drop = FALSE] * cf)
grp_t   <- factor(ifelse(score_t > cutoff, "High", "Low"), levels = c("Low", "High"))

meta_t <- readRDS("results1/checkpoint_11a_risk_subtype.rds")
pid <- substr(colnames(expr_t), 1, 12)
idx <- match(pid, meta_t$patient_id)
keep_t <- !is.na(idx)
cat("[CHECK] TCGA tumours matched to the survival cohort:", sum(keep_t), "of", ncol(expr_t), "\n")
expr_t <- expr_t[, keep_t]; score_t <- score_t[keep_t]; grp_t <- grp_t[keep_t]; idx <- idx[keep_t]
sub_t <- meta_t$Subtype_Selected[idx]
cat("[CHECK] TCGA recomputed group vs saved group disagreements:",
    sum(as.character(grp_t) != meta_t$risk_group[idx]), "\n")
cat("[CHECK] TCGA n =", ncol(expr_t), "| Low", sum(grp_t == "Low"), "High", sum(grp_t == "High"),
    "| with subtype:", sum(!is.na(sub_t)), "\n")
print(table(sub_t, grp_t, useNA = "ifany"))

# --- 2. CPTAC: expression, group, subtype -------------------------------------
tide_in <- read.delim("cptac_r/tide/tide_input_cptac_n102.txt", check.names = FALSE,
                      stringsAsFactors = FALSE)
gs <- tide_in$GeneSymbol
mat_c <- as.matrix(tide_in[, -1]); rownames(mat_c) <- gs
if (anyDuplicated(gs)) {
  v <- apply(mat_c, 1, var, na.rm = TRUE)
  o <- order(gs, -v); keep <- !duplicated(gs[o]); mat_c <- mat_c[o[keep], , drop = FALSE]
}
expr_c <- mat_c[rowSums(is.na(mat_c)) == 0, , drop = FALSE]
gc <- read.csv("cptac_r/checkpoints/cptac_groups_subtype.csv", stringsAsFactors = FALSE)
j <- match(colnames(expr_c), gc$case_id)
stopifnot(!anyNA(j))
grp_c <- factor(gc$risk_group[j], levels = c("Low", "High"))
sub_c <- gc$subtype[j]
cat("[CHECK] CPTAC expression:", nrow(expr_c), "genes x", ncol(expr_c), "| Low", sum(grp_c == "Low"),
    "High", sum(grp_c == "High"), "| with subtype:", sum(!is.na(sub_c)), "\n")
stopifnot(all(sig_genes %in% rownames(expr_c)))

# --- 3. CollecTRI network (OmniPath web service) ------------------------------
net_file <- "tf/collectri_human.rds"
if (file.exists(net_file)) {
  net <- readRDS(net_file)
} else {
  url <- paste0("https://omnipathdb.org/interactions?datasets=collectri",
                "&genesymbols=yes&organisms=9606&license=academic&format=tsv")
  raw_file <- "tf/collectri_omnipath_raw.tsv"
  options(timeout = 600)
  ok <- file.exists(raw_file) && file.size(raw_file) > 1e5
  if (!ok) try({ download.file(url, raw_file, mode = "wb", quiet = TRUE, method = "libcurl")
    ok <- file.exists(raw_file) && file.size(raw_file) > 1e5 }, silent = TRUE)
  if (!ok) try({ curl::curl_download(url, raw_file)
    ok <- file.exists(raw_file) && file.size(raw_file) > 1e5 }, silent = TRUE)
  if (!ok) stop("Could not download CollecTRI from OmniPath")
  x <- read.delim(raw_file, stringsAsFactors = FALSE, quote = "", check.names = FALSE)
  tf01 <- function(v) as.character(v) %in% c("True", "TRUE", "true", "1")
  s <- tf01(x$is_stimulation); i <- tf01(x$is_inhibition)
  cs <- tf01(x$consensus_stimulation); ci <- tf01(x$consensus_inhibition)
  # Inhibition only = -1; stimulation only = +1; both flagged -> consensus decides, else +1
  x$mor <- ifelse(i & !s, -1, ifelse(s & !i, 1, ifelse(ci & !cs, -1, 1)))
  net <- x %>%
    filter(!is.na(source_genesymbol), !is.na(target_genesymbol),
           source_genesymbol != "", target_genesymbol != "") %>%
    group_by(source = source_genesymbol, target = target_genesymbol) %>%
    summarise(mor = ifelse(mean(mor) < 0, -1, 1), .groups = "drop") %>%
    as.data.frame()
  saveRDS(net, net_file)
}
cat("[CHECK] CollecTRI:", nrow(net), "edges | activating", sum(net$mor == 1),
    "| repressing", sum(net$mor == -1), "|", n_distinct(net$source), "TFs (incl. complexes)\n")
net <- net %>% filter(!grepl("_", source))              # single-gene TFs only
cat("[CHECK] single-gene TFs:", n_distinct(net$source), "\n")

sig_tf <- net %>% filter(target %in% sig_genes) %>% arrange(target, source)
write.csv(sig_tf, "tf/collectri_tfs_of_signature_genes.csv", row.names = FALSE)
cat("[CHECK] signature genes with >=1 CollecTRI TF:", n_distinct(sig_tf$target),
    "of 9 | distinct single-gene TFs:", n_distinct(sig_tf$source), "\n")

# --- 4. TF activity (ULM), signature genes removed ----------------------------
run_tf <- function(mat) {
  mat <- mat[!rownames(mat) %in% sig_genes, , drop = FALSE]
  res <- decoupleR::run_ulm(mat = mat, network = net, .source = "source",
                            .target = "target", .mor = "mor", minsize = MIN_TARGETS)
  res %>% filter(statistic == "ulm") %>%
    dplyr::select(source, condition, score) %>%
    pivot_wider(names_from = source, values_from = score) %>%
    column_to_rownames("condition") %>% as.matrix()
}
act_t <- run_tf(expr_t)[colnames(expr_t), , drop = FALSE]
act_c <- run_tf(expr_c)[colnames(expr_c), , drop = FALSE]
tfs <- intersect(colnames(act_t), colnames(act_c))
cat("[CHECK] TFs scored: TCGA", ncol(act_t), "| CPTAC", ncol(act_c), "| both", length(tfs), "\n")

# --- 5. Tests: unadjusted Wilcoxon and subtype-adjusted model -----------------
test_cohort <- function(act, grp, sub, tfs, tag) {
  ok <- !is.na(sub)
  out <- lapply(tfs, function(tf) {
    v <- act[, tf]
    pw <- suppressWarnings(wilcox.test(v[grp == "High"], v[grp == "Low"])$p.value)
    d  <- median(v[grp == "High"]) - median(v[grp == "Low"])
    df <- data.frame(y = v[ok], g = grp[ok], s = factor(sub[ok]))
    fit <- lm(y ~ g + s, data = df)
    cc <- summary(fit)$coefficients["gHigh", ]
    ci <- suppressWarnings(confint(fit)["gHigh", ])
    data.frame(TF = tf, unadj_diff = d, unadj_p = pw,
               adj_est = unname(cc["Estimate"]), adj_lo = ci[1], adj_hi = ci[2], adj_p = unname(cc["Pr(>|t|)"]))
  })
  out <- bind_rows(out)
  out$unadj_FDR <- p.adjust(out$unadj_p, "BH")
  out$adj_FDR   <- p.adjust(out$adj_p, "BH")
  names(out)[-1] <- paste0(tag, "_", names(out)[-1])
  out
}
rt <- test_cohort(act_t, grp_t, sub_t, tfs, "tcga")
rc <- test_cohort(act_c, grp_c, sub_c, tfs, "cptac")
res <- inner_join(rt, rc, by = "TF") %>%
  mutate(direct_regulator = TF %in% sig_tf$source,
         same_direction = sign(tcga_adj_est) == sign(cptac_adj_est),
         replicated = tcga_adj_FDR < 0.05 & cptac_adj_FDR < 0.05 & same_direction) %>%
  arrange(desc(replicated), tcga_adj_FDR)
write.csv(res, "tf/tf_activity_tcga_cptac.csv", row.names = FALSE)
write.csv(data.frame(sample = rownames(act_t), risk_group = grp_t, subtype = sub_t, act_t),
          "tf/tf_activity_matrix_tcga.csv", row.names = FALSE)
write.csv(data.frame(sample = rownames(act_c), risk_group = grp_c, subtype = sub_c, act_c),
          "tf/tf_activity_matrix_cptac.csv", row.names = FALSE)

# --- 6. Summary ---------------------------------------------------------------
n_t <- sum(res$tcga_adj_FDR < 0.05); n_c <- sum(res$cptac_adj_FDR < 0.05)
cat("\n[CHECK] TCGA unadjusted FDR<0.05:", sum(res$tcga_unadj_FDR < 0.05), "of", nrow(res), "\n")
cat("[CHECK] TCGA subtype-adjusted FDR<0.05:", n_t,
    "| higher in High:", sum(res$tcga_adj_FDR < 0.05 & res$tcga_adj_est > 0),
    "| lower:", sum(res$tcga_adj_FDR < 0.05 & res$tcga_adj_est < 0), "\n")
cat("[CHECK] CPTAC unadjusted FDR<0.05:", sum(res$cptac_unadj_FDR < 0.05), "\n")
cat("[CHECK] CPTAC subtype-adjusted FDR<0.05:", n_c, "\n")
sg <- res %>% filter(tcga_adj_FDR < 0.05)
cat("[CHECK] same direction in CPTAC among TCGA-significant TFs:", sum(sg$same_direction), "of", nrow(sg), "\n")
cat("[CHECK] Spearman of adjusted estimates, TCGA vs CPTAC (all TFs):",
    round(cor(res$tcga_adj_est, res$cptac_adj_est, method = "spearman"), 3), "\n")
cat("[CHECK] FDR<0.05 in both cohorts, same direction:", sum(res$replicated),
    "| of which direct regulators of a signature gene:", sum(res$replicated & res$direct_regulator), "\n")
cat("[CHECK] FDR<0.05 in both cohorts, higher in high risk:\n")
print(res %>% filter(replicated, tcga_adj_est > 0) %>% arrange(desc(tcga_adj_est)) %>% head(15) %>%
        dplyr::select(TF, tcga_adj_est, tcga_adj_FDR, cptac_adj_est, cptac_adj_FDR) %>% as.data.frame(), digits = 3)
cat("[CHECK] FDR<0.05 in both cohorts, lower in high risk:\n")
print(res %>% filter(replicated, tcga_adj_est < 0) %>% arrange(tcga_adj_est) %>% head(15) %>%
        dplyr::select(TF, tcga_adj_est, tcga_adj_FDR, cptac_adj_est, cptac_adj_FDR) %>% as.data.frame(), digits = 3)

# --- 7. Sensitivity: signature genes kept (TCGA, unadjusted) ------------------
act_ts <- decoupleR::run_ulm(mat = expr_t, network = net, .source = "source", .target = "target",
                             .mor = "mor", minsize = MIN_TARGETS) %>%
  filter(statistic == "ulm") %>% dplyr::select(source, condition, score) %>%
  pivot_wider(names_from = source, values_from = score) %>%
  column_to_rownames("condition") %>% as.matrix()
d_s <- sapply(tfs, function(tf) median(act_ts[colnames(expr_t), tf][grp_t == "High"]) -
                median(act_ts[colnames(expr_t), tf][grp_t == "Low"]))
cat("[CHECK] TCGA unadjusted effect, with vs without signature genes (Spearman):",
    round(cor(d_s, res$tcga_unadj_diff[match(tfs, res$TF)], method = "spearman"), 3), "\n")

# --- 8. Figures ---------------------------------------------------------------
p1 <- ggplot(res, aes(tcga_adj_est, cptac_adj_est)) +
  geom_hline(yintercept = 0, colour = "grey60", linetype = "dashed") +
  geom_vline(xintercept = 0, colour = "grey60", linetype = "dashed") +
  geom_point(data = filter(res, !replicated), colour = "grey70", size = 1.6) +
  geom_point(data = filter(res, replicated), colour = "#B2182B", size = 2.2) +
  labs(x = "TCGA-UCEC: subtype-adjusted transcription factor\nactivity difference (high - low risk)",
       y = "CPTAC-UCEC: subtype-adjusted transcription factor\nactivity difference (high - low risk)") +
  theme_bw(base_size = 12)
ggsave("plots1/tf/FigureS_TF_TCGA_vs_CPTAC.png", p1, width = 7, height = 6.5, dpi = 300)

top <- res %>% filter(replicated) %>% mutate(a = abs(tcga_adj_est)) %>% arrange(desc(a)) %>% head(30)
if (nrow(top) > 0) {
  lv <- top$TF[order(top$tcga_adj_est)]
  long <- bind_rows(
    top %>% transmute(TF, cohort = "TCGA-UCEC", est = tcga_adj_est, lo = tcga_adj_lo, hi = tcga_adj_hi, fdr = tcga_adj_FDR),
    top %>% transmute(TF, cohort = "CPTAC-UCEC", est = cptac_adj_est, lo = cptac_adj_lo, hi = cptac_adj_hi, fdr = cptac_adj_FDR)) %>%
    mutate(TF = factor(TF, levels = lv), cohort = factor(cohort, levels = c("TCGA-UCEC", "CPTAC-UCEC")))
  p2 <- ggplot(long, aes(est, TF)) +
    geom_vline(xintercept = 0, linetype = "dashed", colour = "grey40") +
    geom_linerange(aes(xmin = lo, xmax = hi), colour = "grey30") +
    geom_point(size = 2.6, colour = "#B2182B") +
    facet_wrap(~cohort, scales = "free_x") +
    labs(x = "Subtype-adjusted difference in transcription factor activity\n(high - low risk, 95% CI)", y = NULL) +
    theme_bw(base_size = 12)
  ggsave("plots1/tf/FigureS_TF_replicated.png", p2, width = 8, height = 8, dpi = 300)
}

writeLines(capture.output(sessionInfo()), "tf/sessionInfo_tf.txt")
cat("\nTF SCRIPT DONE\n")

