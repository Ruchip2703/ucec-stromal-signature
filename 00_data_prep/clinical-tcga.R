# ==============================================================================
# clinical-tcga.R
# Purpose: Build one clinical row per patient (primary tumour) for TCGA-UCEC.
# Input:   data/TCGA-UCEC clinical.xlsx (UCSC Xena)
# Output:  results/clinical_patient.rds
# ==============================================================================

library(readxl)
library(dplyr)

dir.create("results", showWarnings = FALSE)

clinical_tcga <- read_excel("data/TCGA-UCEC clinical.xlsx")

# Primary tumour samples only
clinical_tcga_tumor <- clinical_tcga %>%
  filter(grepl("-01", sample))

# Patient ID and aliquot; prefer 01A, then 01B, then 01C
clinical_tcga_tumor <- clinical_tcga_tumor %>%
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
clinical_tcga_tumor %>%
  dplyr::count(patient_id) %>%
  dplyr::filter(n > 1)

# One row per patient
clinical_patient <- clinical_tcga_tumor %>%
  dplyr::arrange(patient_id, aliquot_priority) %>%
  dplyr::group_by(patient_id) %>%
  dplyr::slice(1) %>%
  ungroup()

any(duplicated(clinical_patient$patient_id))

saveRDS(clinical_patient, "results/clinical_patient.rds")
dim(clinical_patient)