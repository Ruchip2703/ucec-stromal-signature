# ==============================================================================
# survival_tcga.R
# Purpose: Build one survival row per patient (primary tumour) for TCGA-UCEC.
# Input:   data/TCGA-UCEC survival.xlsx (UCSC Xena)
# Output:  results/survival_patient.rds
# ==============================================================================

library(readxl)
library(dplyr)

dir.create("results", showWarnings = FALSE)

survival_tcga <- read_excel("data/TCGA-UCEC survival.xlsx")

# Primary tumour samples only
survival_tcga_primary <- survival_tcga %>%
  filter(substr(sample, 14, 15) == "01")

# Patient ID and aliquot; prefer 01A, then 01B, then 01C
survival_tcga_primary <- survival_tcga_primary %>%
  mutate(
    patient_id = substr(sample, 1, 12),
    aliquot = substr(sample, 14, 16),
    aliquot_priority = case_when(
      aliquot == "01A" ~ 1,
      aliquot == "01B" ~ 2,
      aliquot == "01C" ~ 3,
      TRUE ~ 99
    )
  )

# Patients with more than one primary-tumour aliquot
survival_tcga_primary %>%
  dplyr::count(patient_id) %>%
  dplyr::filter(n > 1)

# One row per patient
survival_patient <- survival_tcga_primary %>%
  arrange(patient_id, aliquot_priority) %>%
  distinct(patient_id, .keep_all = TRUE)

dim(survival_patient)
sum(duplicated(survival_patient$patient_id))

saveRDS(survival_patient, "results/survival_patient.rds")