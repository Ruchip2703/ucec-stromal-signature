# ==============================================================================
# 11_mediation.R
# Purpose: Does immune exclusion (from TIDE) mediate the association between
#          risk group and overall survival?
#
# Steps:   sequential Cox attenuation check -> subtype-adjusted Cox model ->
#          causal mediation (mediator: linear model for Exclusion; outcome:
#          Weibull survival model; 1,000 simulations).
#
# Input:   results1/survival_with_drug_sensitivity.rds   (from 10_oncopredict.R;
#          n = 541; contains OS, OS.time, risk_group, Exclusion, Subtype_Selected)
# Output:  results1/mediation_analysis_data.rds
#          results1/cox_full_subtype_adjusted.rds
#          results1/mediation_exclusion_result.rds
# Note:    mediate() uses simulation, so its confidence intervals depend on the seed.
# ==============================================================================

# --- 0. Setup -----------------------------------------------------------------
if (!requireNamespace("survival", quietly = TRUE)) install.packages("survival")
if (!requireNamespace("mediation", quietly = TRUE)) install.packages("mediation")
if (!requireNamespace("dplyr", quietly = TRUE)) install.packages("dplyr")

library(survival)
library(mediation)
library(dplyr)

set.seed(123)

dir.create("results1", showWarnings = FALSE, recursive = TRUE)

# --- 1. Load data -------------------------------------------------------------
survival_drug <- readRDS("results1/survival_with_drug_sensitivity.rds")

stopifnot(all(c("OS", "OS.time", "risk_group", "Exclusion", "Subtype_Selected") %in% colnames(survival_drug)))
cat("[CHECK] n =", nrow(survival_drug), "\n")

n_events <- sum(survival_drug$OS == 1, na.rm = TRUE)
cat("[CHECK] OS events:", n_events, "/", sum(!is.na(survival_drug$OS)), "\n")
if (n_events < 50) warning("Fewer than 50 events -- survival/mediation estimates may be unstable")

med_data <- survival_drug %>%
  filter(!is.na(OS), !is.na(OS.time), !is.na(Exclusion), !is.na(Subtype_Selected)) %>%
  mutate(risk_group = factor(risk_group, levels = c("Low", "High")))

# Check: complete cases
cat("[CHECK] Complete cases for mediation:", nrow(med_data), "\n")
if (nrow(med_data) < 500) warning("More missingness than expected -- verify upstream merges")

saveRDS(med_data, "results1/mediation_analysis_data.rds")
cat("[SAVED] results1/mediation_analysis_data.rds\n\n")

# --- 2. Sequential Cox attenuation check --------------------------------------
# If Exclusion mediates the effect of risk group on survival, adding Exclusion
# to the model should move the risk-group log(HR) toward zero.
cox_unadjusted      <- coxph(Surv(OS.time, OS) ~ risk_group, data = med_data)
cox_mediator_added  <- coxph(Surv(OS.time, OS) ~ risk_group + Exclusion, data = med_data)

cat("\n=== Model A: risk_group only ===\n")
print(summary(cox_unadjusted)$coefficients)
cat("\n=== Model B: risk_group + Exclusion ===\n")
print(summary(cox_mediator_added)$coefficients)

logHR_A <- coef(cox_unadjusted)["risk_groupHigh"]
logHR_B <- coef(cox_mediator_added)["risk_groupHigh"]
pct_attenuation <- 100 * (logHR_A - logHR_B) / logHR_A

cat("\n[CHECK] log(HR) attenuation after adding Exclusion:", round(pct_attenuation, 1), "%\n")
cat("[CHECK] Interpretation: a LARGE POSITIVE attenuation (e.g. >20%) would\n")
cat("        suggest mediation; a small or negative value means\n")
cat("        Exclusion does not explain the survival effect of risk group.\n")

# --- 3. Subtype-adjusted Cox model with Exclusion -----------------------------
# Model B above does not include subtype; this model adds it.
cox_full <- coxph(Surv(OS.time, OS) ~ risk_group + Exclusion + Subtype_Selected,
                  data = med_data)

cat("\n=== Model C: risk_group + Exclusion + subtype (subtype-adjusted) ===\n")
print(summary(cox_full)$coefficients)

cat("\n[VERIFY] Exclusion p-value, subtype-adjusted Cox model:",
    summary(cox_full)$coefficients["Exclusion", "Pr(>|z|)"], "\n")

saveRDS(cox_full, "results1/cox_full_subtype_adjusted.rds")

# --- 4. Causal mediation analysis ---------------------------------------------
# Mediator model: risk group -> Exclusion (subtype-adjusted).
# Outcome model: Weibull survival model (mediate() does not accept coxph).
# The Weibull model is an accelerated failure time model, so its coefficient
# signs are opposite to Cox log(HR); do not compare signs with step 2.
mediator_model <- lm(Exclusion ~ risk_group + Subtype_Selected, data = med_data)
outcome_model  <- survreg(Surv(OS.time, OS) ~ risk_group + Exclusion + Subtype_Selected,
                          data = med_data, dist = "weibull")

cat("\n=== Mediator model: risk_group -> Exclusion (subtype-adjusted) ===\n")
print(summary(mediator_model)$coefficients["risk_groupHigh", ])

cat("\n=== Outcome model: survival ~ risk_group + Exclusion + subtype ===\n")
print(summary(outcome_model)$table)

# Check: mediator model
mediator_p <- summary(mediator_model)$coefficients["risk_groupHigh", "Pr(>|t|)"]
if (mediator_p > 0.001) warning("Mediator model p-value looks weaker than expected -- verify data consistency")

med_result <- mediate(
  mediator_model, outcome_model,
  treat = "risk_group", mediator = "Exclusion",
  sims = 1000
)

cat("\n=== Formal mediation results ===\n")
print(summary(med_result))
cat("\n[CHECK] ACME = mediated/indirect effect; ADE = direct effect;\n")
cat("        Prop. Mediated = fraction of total effect explained by Exclusion.\n")
cat("        A non-significant ACME with CI spanning zero means NO mediation.\n")

# --- 5. Save ------------------------------------------------------------------
saveRDS(med_result, "results1/mediation_exclusion_result.rds")
cat("\n[SAVED] results1/mediation_exclusion_result.rds\n")

