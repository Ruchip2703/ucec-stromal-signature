# ==============================================================================
# 10_oncopredict.R
# Purpose: Predict per-patient drug sensitivity (IC50) with oncoPredict (ridge
#          regression trained on GDSC2 cell-line screens), then test whether
#          predicted sensitivity to endometrial-cancer drugs differs by risk group.
#
# Input:   results1/expr_tumor_vst_genesymbol.rds    (from 02_stromal_deg.R)
#          results1/survival_with_checkpoints.rds    (from 09_checkpoint_exclusion.R)
# External data:
#          GDSC2 training data (DataFiles.zip, ~600 MB), downloaded manually from
#          https://osf.io/c6tfx/ and unzipped into oncopredict_data/
# Output:  results/checkpoint_09a_drug_predictions.rds   (expression-only)
#          results1/survival_with_drug_sensitivity.rds
#          results1/drug_sensitivity_results.csv
#
# Notes:   Predictions come from cell-line data and are not compared with
#          measured drug response in UCEC patients; they are hypothesis-generating.
#          GDSC2 expression is microarray (RMA-normalised), so the batch is
#          corrected with ComBat (batchCorrect = "eb").
#          calcPhenotype is slow (ridge regression for 198 drugs) and uses
#          expression only; it is skipped when its output file already exists.
# ==============================================================================

# --- 0. Setup -----------------------------------------------------------------
# oncoPredict needs the Bioconductor package GenomicFeatures
if (!requireNamespace("BiocManager", quietly = TRUE)) install.packages("BiocManager")
if (!requireNamespace("GenomicFeatures", quietly = TRUE)) {
  BiocManager::install("GenomicFeatures", update = FALSE, ask = FALSE)
}
if (!requireNamespace("oncoPredict", quietly = TRUE)) install.packages("oncoPredict")

library(oncoPredict)
library(dplyr)

set.seed(123)

dir.create("results1", showWarnings = FALSE, recursive = TRUE)

# --- 1. GDSC2 training data ---------------------------------------------------
# OSF has no stable direct-download link, so the automatic download below usually
# fails. If so, download DataFiles.zip from https://osf.io/c6tfx/ in a browser,
# place it in the working directory and re-run.
train_dir <- "oncopredict_data/DataFiles/Training Data/"

if (!dir.exists(train_dir)) {
  if (!file.exists("DataFiles.zip")) {
    tryCatch(
      download.file("https://osf.io/c6tfx/files/osfstorage",
                    destfile = "DataFiles.zip", mode = "wb"),
      error = function(e) NULL
    )
  }
  
  valid_zip <- file.exists("DataFiles.zip") &&
    tryCatch({ unzip("DataFiles.zip", list = TRUE); TRUE }, error = function(e) FALSE)
  
  if (!valid_zip) {
    stop(
      "GDSC2 training data not found or not a valid zip.\n",
      "Manually download 'DataFiles.zip' from https://osf.io/c6tfx/ in your\n",
      "browser, place it in the working directory, and re-run this script."
    )
  }
  
  unzip("DataFiles.zip", exdir = "oncopredict_data")
}

stopifnot(dir.exists(train_dir))

GDSC2_Expr <- readRDS(file.path(train_dir, "GDSC2_Expr (RMA Normalized and Log Transformed).rds"))
GDSC2_Res  <- readRDS(file.path(train_dir, "GDSC2_Res.rds"))
GDSC2_Res  <- exp(GDSC2_Res)   # stored log-transformed; calcPhenotype expects raw IC50

# Check: training data shape
stopifnot(dim(GDSC2_Expr)[1] > 15000, dim(GDSC2_Res)[2] > 150)
cat("[CHECK] GDSC2_Expr:", paste(dim(GDSC2_Expr), collapse = " x "), "\n")
cat("[CHECK] GDSC2_Res:",  paste(dim(GDSC2_Res),  collapse = " x "), "(cell lines x drugs)\n")

# --- 2. Test expression data --------------------------------------------------
expr_vst <- readRDS("results1/expr_tumor_vst_genesymbol.rds")
colnames(expr_vst) <- substr(colnames(expr_vst), 1, 12)

survival_cp <- readRDS("results1/survival_with_checkpoints.rds")
common_patients <- intersect(colnames(expr_vst), survival_cp$patient_id)
stopifnot(length(common_patients) == 541)

testExpr <- as.matrix(expr_vst[, common_patients])
cat("[CHECK] testExpr:", paste(dim(testExpr), collapse = " x "), "\n")

# --- 3. calcPhenotype (slow; skipped if the output exists) --------------------
if (!file.exists("results/checkpoint_09a_drug_predictions.rds")) {
  dir.create("results/oncopredict_out", showWarnings = FALSE)
  
  calcPhenotype(
    trainingExprData         = GDSC2_Expr,
    trainingPtype             = GDSC2_Res,
    testExprData              = testExpr,
    batchCorrect               = "eb",
    powerTransformPhenotype   = TRUE,
    removeLowVaryingGenes     = 0.2,
    minNumSamples              = 10,
    printOutput                = TRUE,
    removeLowVaringGenesFrom  = "rawData"
  )
  
  # calcPhenotype writes its own output file rather than returning an object
  pred_path <- "calcPhenotype_Output/DrugPredictions.csv"
  stopifnot(file.exists(pred_path))
  
  drug_predictions <- read.csv("calcPhenotype_Output/DrugPredictions.csv", row.names = 1, check.names = FALSE)
  
  # Check: prediction output
  stopifnot(nrow(drug_predictions) == 541)
  cat("[CHECK] Drug predictions:", nrow(drug_predictions), "patients x", ncol(drug_predictions), "drugs\n")
  
  drug_predictions$patient_id <- rownames(drug_predictions)
  
  saveRDS(drug_predictions, "results/checkpoint_09a_drug_predictions.rds")
  cat("[SAVED] results/checkpoint_09a_drug_predictions.rds\n\n")
} else {
  cat("[CHECK] Drug predictions loaded from cache (calcPhenotype skipped)\n\n")
}

# --- 4. Test endometrial-cancer drugs by risk group ---------------------------
# Drugs with clinical evidence in endometrial cancer:
#   Paclitaxel   GOG0209, first-line standard of care
#   Cisplatin    GOG122, TAP regimen
#   Docetaxel    three phase II trials
#   Oxaliplatin  GOG Protocol 129-K, phase II, recurrent EC
#   Epirubicin   phase II and carboplatin-combination studies
#   Olaparib     DUO-E phase III trial
#   Talazoparib  phase II, talazoparib + avelumab, MMRP EC
#   Niraparib    phase II (niraparib +/- dostarlimab) and RUBY Part 2 phase III
#   Tamoxifen    GOG phase II, advanced or recurrent EC
#   Fulvestrant  GOG phase II, recurrent or metastatic EC
drug_predictions <- readRDS("results/checkpoint_09a_drug_predictions.rds")
drug_predictions <- as.data.frame(drug_predictions)
drug_predictions$patient_id <- rownames(drug_predictions)

candidate_terms <- c("Paclitaxel", "Cisplatin", "Docetaxel", "Oxaliplatin",
                     "Epirubicin", "Olaparib", "Talazoparib",
                     "Niraparib", "Tamoxifen", "Fulvestrant")
matched_cols <- unique(unlist(lapply(candidate_terms, function(t) grep(t, colnames(drug_predictions), value = TRUE))))

cat("[CHECK] Matched EC-evidenced drug columns (n =", length(matched_cols), "):\n")
print(matched_cols)

# Carboplatin and doxorubicin are not in the GDSC2 predictions
stopifnot(length(grep("Carboplatin", colnames(drug_predictions), ignore.case = TRUE)) == 0)
stopifnot(length(grep("Doxorubicin", colnames(drug_predictions), ignore.case = TRUE)) == 0)

survival_drug <- merge(survival_cp, drug_predictions, by = "patient_id")
stopifnot(nrow(survival_drug) == 541)

run_risk_group_test <- function(data, var) {
  formula_unadj <- as.formula(paste0("`", var, "` ~ risk_group"))
  wt <- wilcox.test(formula_unadj, data = data)
  formula_adj <- as.formula(paste0("`", var, "` ~ risk_group + Subtype_Selected"))
  lm_adj <- lm(formula_adj, data = data)
  adj_coef <- summary(lm_adj)$coefficients["risk_groupHigh", ]
  data.frame(
    drug         = var,
    unadj_p      = wt$p.value,
    median_Low   = median(data[[var]][data$risk_group == "Low"],  na.rm = TRUE),
    median_High  = median(data[[var]][data$risk_group == "High"], na.rm = TRUE),
    adj_estimate = adj_coef["Estimate"],
    adj_p        = adj_coef["Pr(>|t|)"]
  )
}

drug_results <- do.call(rbind, lapply(matched_cols, run_risk_group_test, data = survival_drug))
drug_results$unadj_p_fdr <- p.adjust(drug_results$unadj_p, method = "fdr")
drug_results$adj_p_fdr   <- p.adjust(drug_results$adj_p, method = "fdr")

cat("\n=== Drug sensitivity results (lower predicted IC50 = more sensitive) ===\n")
print(drug_results, digits = 4)

saveRDS(survival_drug, "results1/survival_with_drug_sensitivity.rds")
write.csv(drug_results, "results1/drug_sensitivity_results.csv", row.names = FALSE)

cat("\n[SAVED] results1/survival_with_drug_sensitivity.rds\n[SAVED] results1/drug_sensitivity_results.csv\n")

# --- 5. Summary checks --------------------------------------------------------
# Drugs with a higher median predicted IC50 (lower sensitivity) in High-risk
cat("\n[VERIFY] Show median_High > median_Low (higher IC50 in High-risk):",
    sum(drug_results$median_High > drug_results$median_Low), "/", nrow(drug_results), "\n")

# Adjusted p-value range after FDR correction
cat("[VERIFY] Adjusted+FDR p range:", range(drug_results$adj_p_fdr), "\n")

# Drugs screened in more than one batch
dup_drugs <- drug_results[grepl("Oxaliplatin|Docetaxel|Fulvestrant", drug_results$drug), ]
cat("\n[VERIFY] Duplicate-batch drugs (direction + significance):\n")
print(dup_drugs[, c("drug", "median_Low", "median_High", "adj_p", "adj_p_fdr")], digits = 4)
