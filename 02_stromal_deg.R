# ==============================================================================
# 02_stromal_deg.R
# Purpose: Define the analytic cohort and the train/test split, score stromal
#          content with ESTIMATE, and identify stromal-associated genes
#          (High vs Low stromal score) with limma, using training patients only.
# Input:   results/mrna_counts.rds, mrna_counts_unique.rds,
#          clinical_patient.rds, survival_patient.rds
# Output:  results1/ (split, ESTIMATE scores, DEG tables, candidate-gene matrix)
#
# The 75/25 split is made before any stromal scoring or gene discovery. The
# stromal median cutoff and the limma test use the 405 training patients only,
# so test-set expression does not influence which genes are candidates.
# The DESeq2 fit defines the gene universe and provides the dispersions needed
# by vst(); its tumour-vs-normal test is not used.
# ==============================================================================

library(dplyr)
library(org.Hs.eg.db)
library(DESeq2)
library(edgeR)
library(limma)
library(estimate)

set.seed(123)

dir.create("results1", showWarnings = FALSE, recursive = TRUE)

# --- Tumour + normal count matrix ---------------------------------------------
mrna_counts         <- readRDS("results/mrna_counts.rds")
mrna_counts_unique  <- readRDS("results/mrna_counts_unique.rds")

normal_ids    <- substr(colnames(mrna_counts), 14, 15) == "11"
normal_counts <- mrna_counts[, normal_ids]
rownames(normal_counts) <- sub("\\..*", "", rownames(normal_counts))

normal_counts_aligned <- normal_counts[rownames(mrna_counts_unique), ]

deg_counts <- cbind(mrna_counts_unique, normal_counts_aligned)
dim(deg_counts)   # 60,616 genes x 580 samples (545 tumour + 35 normal)

condition <- c(
  rep("Tumor",  ncol(mrna_counts_unique)),
  rep("Normal", ncol(normal_counts_aligned))
)
table(condition)   # Normal 35, Tumor 545

# --- DESeq2 fit, CPM filter ---------------------------------------------------
col_data <- data.frame(
  row.names = colnames(deg_counts),
  condition = factor(condition)
)

storage.mode(deg_counts) <- "numeric"

dds <- DESeqDataSetFromMatrix(
  countData = deg_counts,
  colData   = col_data,
  design    = ~condition
)
dim(dds)   # 60,616 x 580

# Keep genes with CPM >= 1 in at least 10 samples
keep <- rowSums(cpm(counts(dds)) >= 1) >= 10
dds  <- dds[keep, ]
dim(dds)   # 23,389 x 580

dds <- DESeq(dds)
saveRDS(dds, "results1/dds_after_DEG.rds")

# --- Tumour samples, variance-stabilising transformation ----------------------
dds_tumor <- dds[, dds$condition == "Tumor"]
design(dds_tumor) <- ~1

vsd      <- vst(dds_tumor, blind = FALSE)
expr_tum <- assay(vsd)
dim(expr_tum)   # 23,389 x 545

# --- Ensembl -> gene symbol; one row per symbol (highest variance) ------------
gene_symbols <- mapIds(
  org.Hs.eg.db,
  keys      = rownames(expr_tum),
  column    = "SYMBOL",
  keytype   = "ENSEMBL",
  multiVals = "first"
)
table(is.na(gene_symbols))   # FALSE 19,642 / TRUE 3,747

expr_tum_df <- as.data.frame(expr_tum)
expr_tum_df$GeneSymbol <- gene_symbols

expr_tum_df <- expr_tum_df[!is.na(expr_tum_df$GeneSymbol) &
                             expr_tum_df$GeneSymbol != "", ]
dim(expr_tum_df)   # 19,642 x 546

gene_variance <- rowVars(as.matrix(expr_tum_df[, -ncol(expr_tum_df)]))
expr_tum_df$variance <- gene_variance
expr_tum_df <- expr_tum_df[order(expr_tum_df$GeneSymbol, -expr_tum_df$variance), ]
expr_tum_df <- expr_tum_df[!duplicated(expr_tum_df$GeneSymbol), ]
expr_tum_df$variance <- NULL

rownames(expr_tum_df) <- expr_tum_df$GeneSymbol
expr_tum_df$GeneSymbol <- NULL
expr_tum_df <- as.matrix(expr_tum_df)
dim(expr_tum_df)   # 19,616 x 545

saveRDS(expr_tum_df, "results1/expr_tumor_vst_genesymbol.rds")

# --- Analytic cohort (n = 541) and train/test split ---------------------------
clinical_patient <- readRDS("results/clinical_patient.rds")
survival_patient <- readRDS("results/survival_patient.rds")
survival_patient$patient_id <- substr(survival_patient$sample, 1, 12)

expr_patient_ids <- substr(colnames(expr_tum_df), 1, 12)

common_patients <- Reduce(
  intersect,
  list(
    expr_patient_ids,
    survival_patient$patient_id,
    clinical_patient$patient_id
  )
)
cat("Common patients across all datasets:", length(common_patients), "\n")
stopifnot(length(common_patients) == 541)
# Expression patients without survival data: TCGA-AJ-A3BH, TCGA-AP-A053,
# TCGA-AX-A3FV, TCGA-D1-A0ZQ. Survival patients without expression data:
# TCGA-AJ-A4ZG, TCGA-AP-A0LQ, TCGA-EY-A1GJ.

set.seed(123)
train_index    <- sample(1:length(common_patients), size = 0.75 * length(common_patients))
train_patients <- common_patients[train_index]
test_patients  <- common_patients[-train_index]
stopifnot(length(train_patients) == 405, length(test_patients) == 136)

saveRDS(
  list(
    common_patients = common_patients,
    train_patients  = train_patients,
    test_patients   = test_patients
  ),
  "results1/analytic_cohort_train_test_split.rds"
)
cat("[SAVED] results1/analytic_cohort_train_test_split.rds\n\n")

# --- ESTIMATE scores (unsupervised; computed on all 545 tumours) --------------
estimate_input <- data.frame(
  NAME        = rownames(expr_tum_df),
  Description = rownames(expr_tum_df),
  expr_tum_df
)
write.table(
  estimate_input,
  file      = "estimate_input_tumor1.gct",
  sep       = "\t",
  quote     = FALSE,
  row.names = FALSE
)

filterCommonGenes(
  input.f  = "estimate_input_tumor1.gct",
  output.f = "estimate_tumor_filtered1.gct",
  id       = "GeneSymbol"
)

estimateScore(
  input.ds  = "estimate_tumor_filtered1.gct",
  output.ds = "estimate_scores_tum1.gct"
)

tum_est_scores <- read.table(
  "estimate_scores_tum1.gct",
  skip = 2, header = TRUE, sep = "\t", check.names = FALSE
)

tum_est_df <- as.data.frame(t(tum_est_scores[, -c(1, 2)]))
colnames(tum_est_df) <- tum_est_scores$NAME
tum_est_df$sample <- rownames(tum_est_df)
tum_est_df <- tum_est_df[-1, ]
dim(tum_est_df)   # 545 x 5

saveRDS(tum_est_df, "results1/tumor_estimate_scores.rds")

# --- Stromal groups: median from the training set only ------------------------
tum_est_df$sample       <- gsub("\\.", "-", tum_est_df$sample)
tum_est_df$patient_id   <- substr(tum_est_df$sample, 1, 12)
tum_est_df$StromalScore <- as.numeric(tum_est_df$StromalScore)

split <- readRDS("results1/analytic_cohort_train_test_split.rds")

train_stromal_scores <- tum_est_df$StromalScore[tum_est_df$patient_id %in% split$train_patients]
median_stromal_train <- median(train_stromal_scores)
cat("[CHECK] Training-set median StromalScore (n=", length(train_stromal_scores),
    "):", median_stromal_train, "\n")

# The training median labels all 545 tumours; only training samples enter the DE test
tum_est_df$stromal_group <- ifelse(
  tum_est_df$StromalScore >= median_stromal_train, "High", "Low"
)
table(tum_est_df$stromal_group)

tum_est_df <- tum_est_df[match(colnames(expr_tum_df), tum_est_df$sample), ]
stopifnot(all(colnames(expr_tum_df) == tum_est_df$sample))

saveRDS(tum_est_df, "results1/tumor_estimate_scores_grouped.rds")

# --- High vs Low stromal differential expression (limma, training set) --------
train_sample_ids <- tum_est_df$sample[tum_est_df$patient_id %in% split$train_patients]
train_cols       <- colnames(expr_tum_df) %in% train_sample_ids

expr_tum_train <- expr_tum_df[, train_cols]
tum_est_train  <- tum_est_df[match(colnames(expr_tum_train), tum_est_df$sample), ]
stopifnot(ncol(expr_tum_train) == 405)
stopifnot(all(colnames(expr_tum_train) == tum_est_train$sample))

group_stromal <- factor(tum_est_train$stromal_group, levels = c("Low", "High"))

design_stromal <- model.matrix(~0 + group_stromal)
colnames(design_stromal) <- c("Low", "High")

fit  <- lmFit(expr_tum_train, design_stromal)
contrast_matrix <- makeContrasts(High - Low, levels = design_stromal)
fit2 <- contrasts.fit(fit, contrast_matrix)
fit2 <- eBayes(fit2)

stromal_deg <- topTable(fit2, adjust.method = "BH", number = Inf)
dim(stromal_deg)   # 19,616 x 6
saveRDS(stromal_deg, "results1/stromal_deg_full.rds")

stromal_sig_deg <- stromal_deg %>%
  filter(adj.P.Val < 0.05, abs(logFC) > 1)
dim(stromal_sig_deg)   # 501 x 6
saveRDS(stromal_sig_deg, "results1/stromal_sig_deg.rds")

# --- Candidate-gene expression for the full 541-patient cohort ----------------
# Genes were selected on training data only; here their expression is looked up
# for all 541 patients so the next script can fit on train and apply to test.
cohort_sample_ids <- tum_est_df$sample[tum_est_df$patient_id %in% split$common_patients]

stromal_deg_expr <- expr_tum_df[rownames(expr_tum_df) %in% rownames(stromal_sig_deg), cohort_sample_ids]
stromal_deg_expr <- as.data.frame(t(stromal_deg_expr))
rownames(stromal_deg_expr) <- substr(rownames(stromal_deg_expr), 1, 12)
dim(stromal_deg_expr)   # 541 x 501

saveRDS(stromal_deg_expr, "results1/stromal_deg_expr_matrix.rds")
