# ==============================================================================
# 07_tmb_hrd.R
# Purpose: Does the stromal risk group carry information about tumour mutational
#          burden (TMB) or homologous recombination deficiency (HRD) beyond what
#          the TCGA-UCEC molecular subtype already explains?
#
# Steps:   molecular subtype (PanCancerAtlas) -> TMB (GDC masked somatic MAF)
#          -> HRD (Marquard et al. 2015 genomic scar scores) -> unadjusted and
#          subtype-adjusted tests, within-subtype tests, HRD interaction test.
#
# Input:   results1/full_survival_with_risk.rds   (from 03_cox_lasso.R; n = 541)
# Output:  results1/risk_subtype_tmb_hrd.rds      (cohort with subtype, TMB, HRD)
#          results1/tmb_hrd_stratified_by_subtype.rds
#          results1/hrd_interaction_model.rds
#          results/ucec_maf.rds                   (raw MAF, downloaded once)
#          data/marquard_hrd_scores.txt           (raw HRD table, downloaded once)
# ==============================================================================

# --- 0. Setup -----------------------------------------------------------------
if (!requireNamespace("BiocManager", quietly = TRUE)) install.packages("BiocManager")
if (!requireNamespace("TCGAbiolinks", quietly = TRUE)) {
  BiocManager::install("TCGAbiolinks", update = FALSE, ask = FALSE)
}
if (!requireNamespace("dplyr", quietly = TRUE)) install.packages("dplyr")

library(TCGAbiolinks)
library(dplyr)

set.seed(123)

dir.create("results1", showWarnings = FALSE, recursive = TRUE)

# --- 1. Risk cohort -----------------------------------------------------------
survival_patient <- readRDS("results1/full_survival_with_risk.rds")   # n = 541
stopifnot(nrow(survival_patient) == 541)

# --- 2. Molecular subtype (PanCancerAtlas) ------------------------------------
all_subtypes <- PanCancerAtlas_subtypes()

ucec_subtypes <- all_subtypes %>%
  filter(cancer.type == "UCEC") %>%
  mutate(tcga_patient = substr(pan.samplesID, 1, 12)) %>%
  dplyr::select(tcga_patient, Subtype_Selected)

stopifnot(sum(duplicated(ucec_subtypes$tcga_patient)) == 0)

risk_subtype <- merge(survival_patient, ucec_subtypes,
                      by.x = "patient_id", by.y = "tcga_patient", all.x = TRUE)

# Check: subtype merge
stopifnot(nrow(risk_subtype) == nrow(survival_patient))
n_subtype <- sum(!is.na(risk_subtype$Subtype_Selected))
cat("[CHECK] Patients with subtype call:", n_subtype, "/", nrow(risk_subtype), "\n")
if (n_subtype < 500) warning("Fewer subtype matches than expected (~532) -- verify barcode format")

# Association between molecular subtype and risk group (expected to be significant)
subtype_chisq <- chisq.test(table(risk_subtype$Subtype_Selected, risk_subtype$risk_group))
print(subtype_chisq)
if (subtype_chisq$p.value > 0.05) warning("Subtype-risk association not significant -- unexpected, re-verify upstream data")

# Checkpoint, so the TCGAbiolinks step is not repeated
saveRDS(risk_subtype, "results1/checkpoint_11a_risk_subtype.rds")
cat("[SAVED] results1/checkpoint_11a_risk_subtype.rds\n\n")

# --- 3. TMB from the GDC ensemble MAF -----------------------------------------
# Reloaded so this section can be re-run on its own
risk_subtype <- readRDS("results1/checkpoint_11a_risk_subtype.rds")

# The raw MAF does not depend on the risk group; it is downloaded only once
if (!file.exists("results/ucec_maf.rds")) {
  maf_query <- GDCquery(
    project      = "TCGA-UCEC",
    data.category = "Simple Nucleotide Variation",
    data.type     = "Masked Somatic Mutation",
    workflow.type = "Aliquot Ensemble Somatic Variant Merging and Masking"
  )
  GDCdownload(maf_query, method = "api", directory = "GDCdata_maf")
  ucec_maf <- GDCprepare(maf_query, directory = "GDCdata_maf")
  saveRDS(ucec_maf, "results/ucec_maf.rds")
}

# Check: MAF
ucec_maf <- readRDS("results/ucec_maf.rds")
stopifnot(nrow(ucec_maf) > 0)
cat("[CHECK] MAF rows:", nrow(ucec_maf), "| unique samples:", length(unique(ucec_maf$Tumor_Sample_Barcode)), "\n")

nonsyn_classes <- c(
  "Missense_Mutation", "Nonsense_Mutation", "Frame_Shift_Del",
  "Frame_Shift_Ins", "In_Frame_Del", "In_Frame_Ins",
  "Splice_Site", "Nonstop_Mutation", "Translation_Start_Site"
)

tmb_data <- ucec_maf %>%
  filter(Variant_Classification %in% nonsyn_classes) %>%
  mutate(tcga_patient = substr(Tumor_Sample_Barcode, 1, 12)) %>%
  group_by(tcga_patient) %>%
  summarise(n_mutations = n(), .groups = "drop") %>%
  mutate(TMB = n_mutations / 38)   # mutations per Mb (38 Mb exome size)

risk_subtype_tmb <- merge(risk_subtype, tmb_data, by.x = "patient_id", by.y = "tcga_patient", all.x = TRUE)

# Check: TMB merge
stopifnot(nrow(risk_subtype_tmb) == nrow(risk_subtype))
n_tmb <- sum(!is.na(risk_subtype_tmb$TMB))
cat("[CHECK] Patients with TMB:", n_tmb, "\n")
if (n_tmb < 480) warning("Fewer TMB matches than expected (~511) -- verify MAF barcode overlap")

saveRDS(risk_subtype_tmb, "results1/checkpoint_11b_risk_subtype_tmb.rds")
cat("[SAVED] results1/checkpoint_11b_risk_subtype_tmb.rds\n\n")

# --- 4. HRD: Marquard et al. 2015 genomic scar scores -------------------------
# Reloaded so this section can be re-run on its own
risk_subtype_tmb <- readRDS("results1/checkpoint_11b_risk_subtype_tmb.rds")

# The raw HRD table does not depend on the risk group; it is downloaded only once
hrd_url <- "https://media.springernature.com/original/springer-static/esm/art%3A10.1186%2Fs40364-015-0033-4/MediaObjects/40364_2015_33_MOESM8_ESM.txt"
if (!file.exists("data/marquard_hrd_scores.txt")) {
  dir.create("data", showWarnings = FALSE)
  download.file(hrd_url, destfile = "data/marquard_hrd_scores.txt", mode = "wb")
}
hrd_raw <- read.delim("data/marquard_hrd_scores.txt", stringsAsFactors = FALSE)

# Check: HRD source table
stopifnot(nrow(hrd_raw) == 5371)   # size of the Marquard et al. pan-cancer table
cat("[CHECK] Marquard HRD table rows:", nrow(hrd_raw), "(expect 5371)\n")

hrd_data <- hrd_raw %>%
  rename(tcga_patient = Tumor, HRD_LOH = HRD.LOH) %>%
  mutate(HRD_score = NtAI + LST + HRD_LOH) %>%
  dplyr::select(tcga_patient, NtAI, LST, HRD_LOH, HRD_score)

risk_full <- merge(risk_subtype_tmb, hrd_data, by.x = "patient_id", by.y = "tcga_patient", all.x = TRUE)

# Check: HRD merge
stopifnot(nrow(risk_full) == nrow(risk_subtype_tmb))
n_hrd <- sum(!is.na(risk_full$HRD_score))
cat("[CHECK] Patients with HRD:", n_hrd, "\n")
if (n_hrd < 380) warning("Fewer HRD matches than expected (~410) -- verify UCEC coverage in Marquard table")

# --- 5. Unadjusted and subtype-adjusted models --------------------------------
risk_full$logTMB <- log1p(risk_full$TMB)

tmb_unadj <- wilcox.test(TMB ~ risk_group, data = risk_full)
tmb_adj   <- lm(logTMB ~ risk_group + Subtype_Selected, data = risk_full)

hrd_unadj <- wilcox.test(HRD_score ~ risk_group, data = risk_full)
hrd_adj   <- lm(HRD_score ~ risk_group + Subtype_Selected, data = risk_full)

cat("\n=== TMB: unadjusted Wilcoxon ===\n"); print(tmb_unadj)
cat("\n=== TMB: subtype-adjusted model ===\n"); print(summary(tmb_adj))
cat("\n=== HRD: unadjusted Wilcoxon ===\n"); print(hrd_unadj)
cat("\n=== HRD: subtype-adjusted model ===\n"); print(summary(hrd_adj))

# --- 6. Within-subtype tests --------------------------------------------------
subtypes <- unique(na.omit(risk_full$Subtype_Selected))

stratified_results <- data.frame(
  Subtype = character(), n = integer(),
  TMB_p = numeric(), HRD_p = numeric()
)

for (s in subtypes) {
  sub_data <- risk_full[risk_full$Subtype_Selected == s & !is.na(risk_full$Subtype_Selected), ]
  tmb_p <- tryCatch(wilcox.test(TMB ~ risk_group, data = sub_data)$p.value, error = function(e) NA)
  hrd_p <- tryCatch(wilcox.test(HRD_score ~ risk_group, data = sub_data)$p.value, error = function(e) NA)
  stratified_results <- rbind(stratified_results, data.frame(
    Subtype = s, n = nrow(sub_data), TMB_p = tmb_p, HRD_p = hrd_p
  ))
}

print(stratified_results)
cat("[VERIFY] TMB p range across strata:", range(stratified_results$TMB_p, na.rm = TRUE), "\n")
cat("[VERIFY] HRD p range across strata:", range(stratified_results$HRD_p, na.rm = TRUE), "\n")

saveRDS(stratified_results, "results1/tmb_hrd_stratified_by_subtype.rds")

# --- 7. HRD interaction test (risk group x subtype) ---------------------------
# The main-effects model (hrd_adj) assumes the risk-group effect is the same in
# every subtype. The interaction model tests this assumption, and an F-test
# compares the two nested models.
hrd_interaction <- lm(HRD_score ~ risk_group * Subtype_Selected, data = risk_full)

cat("\n=== HRD: risk_group * Subtype_Selected interaction model ===\n")
print(summary(hrd_interaction))

cat("\n=== HRD: ANOVA -- main-effects model vs. interaction model ===\n")
hrd_interaction_test <- anova(hrd_adj, hrd_interaction)
print(hrd_interaction_test)

# Interaction coefficient for the CN_LOW subtype
hrd_interaction_coefs <- summary(hrd_interaction)$coefficients
cn_low_interaction_row <- grep("risk_groupHigh:Subtype_SelectedUCEC.CN_LOW",
                               rownames(hrd_interaction_coefs), value = TRUE)
if (length(cn_low_interaction_row) == 1) {
  cat("\n[VERIFY] risk_group x CN_LOW interaction term:\n")
  print(hrd_interaction_coefs[cn_low_interaction_row, , drop = FALSE])
} else {
  warning("Could not locate the risk_group x CN_LOW interaction coefficient by name -- check factor level labels in the printed summary above.")
}

saveRDS(list(hrd_interaction_model = hrd_interaction,
             anova_vs_main_effects = hrd_interaction_test),
        "results1/hrd_interaction_model.rds")
cat("[SAVED] results1/hrd_interaction_model.rds\n\n")

# --- 8. Save ------------------------------------------------------------------
saveRDS(risk_full, "results1/risk_subtype_tmb_hrd.rds")
cat("\nSaved: results1/risk_subtype_tmb_hrd.rds  (", nrow(risk_full), "patients )\n")


