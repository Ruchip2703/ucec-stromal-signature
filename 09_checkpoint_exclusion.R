# ==============================================================================
# 09_checkpoint_exclusion.R
# Purpose: Mechanistic breakdown of the TIDE result. Tests (a) whether risk group
#          is associated with the 10 immune checkpoint genes of the Charoentong
#          et al. 2017 "CP" panel (the same source as the IPS gene list), and
#          (b) whether the TIDE signal is driven by T-cell dysfunction or
#          T-cell exclusion (Dysfunction, Exclusion, CAF, TAM.M2, MDSC, CTL.flag).
#
# Input:   results1/survival_with_tide_ips.rds      (from 08_tide_ips.R)
#          results1/expr_tumor_vst_genesymbol.rds   (from 02_stromal_deg.R)
#          ips_calc/IPS_genes.txt                   (from 08_tide_ips.R)
# Output:  results1/survival_with_checkpoints.rds
#          results1/checkpoint_gene_results.csv
#          results1/tide_component_results.csv
# ==============================================================================

library(dplyr)

set.seed(123)

dir.create("results1", showWarnings = FALSE, recursive = TRUE)

# --- 1. Load inputs -----------------------------------------------------------
survival_full <- readRDS("results1/survival_with_tide_ips.rds")
expr_vst <- readRDS("results1/expr_tumor_vst_genesymbol.rds")
colnames(expr_vst) <- substr(colnames(expr_vst), 1, 12)

stopifnot(nrow(survival_full) == 541)
stopifnot(all(c("Dysfunction", "Exclusion", "CAF", "TAM.M2", "MDSC", "CTL.flag") %in% colnames(survival_full)))

# --- 2. Immune checkpoint gene panel ------------------------------------------
# Charoentong et al. 2017, "CP" (checkpoint) class of the IPS gene list
ips_genes <- read.table("ips_calc/IPS_genes.txt", header = TRUE, sep = "\t", check.names = FALSE)
checkpoint_panel <- ips_genes %>% dplyr::filter(CLASS == "CP")
checkpoint_genes <- checkpoint_panel$GENE

# Check: 10 checkpoint genes, all present in the expression matrix
stopifnot(length(checkpoint_genes) == 10)
cat("[CHECK] Checkpoint panel (n=10):", paste(checkpoint_genes, collapse = ", "), "\n")

missing_cp <- setdiff(checkpoint_genes, rownames(expr_vst))
stopifnot(length(missing_cp) == 0)

common_patients <- intersect(colnames(expr_vst), survival_full$patient_id)
cp_expr <- as.data.frame(t(expr_vst[checkpoint_genes, common_patients]))
cp_expr$patient_id <- rownames(cp_expr)

# Drop columns with the same name as a checkpoint gene (for example CD274 from
# the TIDE output), which would otherwise split into .x/.y columns on merge
dup_names <- intersect(checkpoint_genes, colnames(survival_full))
if (length(dup_names) > 0) {
  cat("[CHECK] Dropping pre-existing columns to avoid merge collision:", paste(dup_names, collapse = ", "), "\n")
  survival_full <- survival_full %>% dplyr::select(-all_of(dup_names))
}

survival_cp <- merge(survival_full, cp_expr, by = "patient_id")
stopifnot(nrow(survival_cp) == 541)
stopifnot(!any(grepl("\\.x$|\\.y$", colnames(survival_cp))))   # no merge collision

saveRDS(survival_cp, "results1/checkpoint_13a_survival_cp.rds")
cat("[SAVED] results1/checkpoint_13a_survival_cp.rds\n\n")

# --- 3. Risk group vs each checkpoint gene (unadjusted and subtype-adjusted) --
survival_cp <- readRDS("results1/checkpoint_13a_survival_cp.rds")

run_risk_group_test <- function(data, var, adjust_for_subtype = TRUE) {
  formula_unadj <- as.formula(paste(var, "~ risk_group"))
  wt <- wilcox.test(formula_unadj, data = data)
  out <- data.frame(
    variable    = var,
    unadj_p     = wt$p.value,
    median_Low  = median(data[[var]][data$risk_group == "Low"],  na.rm = TRUE),
    median_High = median(data[[var]][data$risk_group == "High"], na.rm = TRUE)
  )
  if (adjust_for_subtype) {
    formula_adj <- as.formula(paste(var, "~ risk_group + Subtype_Selected"))
    lm_adj <- lm(formula_adj, data = data)
    adj_coef <- summary(lm_adj)$coefficients["risk_groupHigh", ]
    out$adj_estimate <- adj_coef["Estimate"]
    out$adj_p        <- adj_coef["Pr(>|t|)"]
  }
  out
}

checkpoint_results <- do.call(rbind, lapply(checkpoint_genes, run_risk_group_test, data = survival_cp))
checkpoint_results$unadj_p_fdr <- p.adjust(checkpoint_results$unadj_p, method = "fdr")
checkpoint_results$adj_p_fdr   <- p.adjust(checkpoint_results$adj_p, method = "fdr")

cat("\n=== Checkpoint gene results (FDR-corrected across 10 genes) ===\n")
print(checkpoint_results, digits = 4)

# Number of checkpoint genes with a lower median in the High-risk group
n_lower_in_high <- sum(checkpoint_results$median_High < checkpoint_results$median_Low)
cat("[CHECK]", n_lower_in_high, "/ 10 checkpoint genes lower in High-risk (expect 10)\n")

# --- 4. Dysfunction vs exclusion ----------------------------------------------
tide_components <- c("Dysfunction", "Exclusion", "CAF", "TAM.M2", "MDSC")
component_results <- do.call(rbind, lapply(tide_components, run_risk_group_test, data = survival_cp))
component_results$unadj_p_fdr <- p.adjust(component_results$unadj_p, method = "fdr")
component_results$adj_p_fdr   <- p.adjust(component_results$adj_p, method = "fdr")

cat("\n=== TIDE sub-component results ===\n")
print(component_results, digits = 4)

# Primary mechanism (CTL.flag TRUE = dysfunction; FALSE = exclusion) by risk group
ctl_flag_table <- table(survival_cp$risk_group, survival_cp$CTL.flag)
ctl_flag_chisq <- chisq.test(ctl_flag_table)
cat("\n=== Primary mechanism (CTL.flag) by risk group ===\n")
print(ctl_flag_table)
print(ctl_flag_chisq)

# --- 5. Save ------------------------------------------------------------------
saveRDS(survival_cp, "results1/survival_with_checkpoints.rds")
write.csv(checkpoint_results, "results1/checkpoint_gene_results.csv", row.names = FALSE)
write.csv(component_results, "results1/tide_component_results.csv", row.names = FALSE)

cat("\n[SAVED] results1/survival_with_checkpoints.rds\n")
cat("[SAVED] results1/checkpoint_gene_results.csv\n")
cat("[SAVED] results1/tide_component_results.csv\n")
