# ==============================================================================
# 14_benchmark.R
# Purpose: Benchmark the 9-gene score on the TCGA-UCEC test set (n = 136).
#   A. Published signatures: rec16 (IL-17 related, 4 genes) and rec40 (CAF
#      related, 6 genes). Coefficients are applied as reported, with no
#      refitting and no sign flipping.
#   B. Clinical models: age + stage, and age + stage + subtype.
#
# Settings: C-index and time-dependent AUC at 1, 3 and 5 years (timeROC,
#      marginal weighting); 2000 paired bootstrap resamples, seed 123, the same
#      resamples for every model; difference = ours minus comparator.
#
# Input:   results1/expr_tumor_vst_genesymbol.rds
#          results1/analytic_cohort_train_test_split.rds
#          results1/test_survival_with_risk.rds, train_survival_with_risk.rds
#          results1/multi_data_base_n539.rds, risk_subtype_tmb_hrd.rds
#          results1/roc_test.rds   (from 03_cox_lasso.R)
#          cptac_r/cptac_ucec_102.rds   (from 13_cptac_external_validation.R;
#            gene-availability table only)
# Output:  benchmark/published_signatures/gene_availability_rec16_rec40.csv
#          benchmark/published_signatures/tcga_test_comparison_rec16_rec40.csv
#          benchmark/tcga_clinical_benchmark_rec16_rec40.csv
#          benchmark/sessionInfo_benchmark_rec16_rec40.txt
# ==============================================================================

# --- Setup --------------------------------------------------------------------
setwd("E:/TCGA_UCEC_Project")
for (p in c("survival", "timeROC"))
  if (!requireNamespace(p, quietly = TRUE)) install.packages(p)
suppressPackageStartupMessages({ library(survival); library(timeROC) })

times <- c(365, 1095, 1825)
B     <- 2000
SEED  <- 123

out  <- "benchmark"
outs <- "benchmark/published_signatures"
dir.create(outs, recursive = TRUE, showWarnings = FALSE)

# --- 1. Published signatures (coefficients as reported) -----------------------
pub <- list(
  # IL-17 related
  rec16_IL17 = c(SCGB1D2 = -0.17324, SST = 0.08129, SELENOP = 0.18682, TMTC1 = 0.18407),
  # CAF related
  rec40_CAF6 = c(CIT = 0.128, CDK16 = 0.131, RARRES2 = -0.064,
                 LTB = -0.223, LRRN4CL = -0.346, HAPLN1 = 0.491)
)
genes <- unique(unlist(lapply(pub, names)))

# --- 2. Data ------------------------------------------------------------------
tcga  <- readRDS("results1/expr_tumor_vst_genesymbol.rds")          # genes x samples
split <- readRDS("results1/analytic_cohort_train_test_split.rds")
test  <- readRDS("results1/test_survival_with_risk.rds")            # OS.time, OS, risk_score
stopifnot(nrow(test) == 136, all(test$patient_id == split$test_patients))
cat("TCGA matrix:", dim(tcga), "\n")

# --- 3. Gene availability -----------------------------------------------------
cp_file <- "cptac_r/cptac_ucec_102.rds"
cp <- if (file.exists(cp_file)) readRDS(cp_file) else NULL
cp_genes <- if (is.null(cp)) NULL else cp$gene_map$gene_name       # CPTAC gene symbols

avail <- do.call(rbind, lapply(names(pub), function(n) {
  g <- names(pub[[n]])
  data.frame(signature = n, gene = g,
             in_TCGA  = g %in% rownames(tcga),
             in_CPTAC = if (is.null(cp)) NA else g %in% cp_genes,
             TCGA_NA  = sapply(g, function(x) if (x %in% rownames(tcga))
               sum(is.na(tcga[x, ])) else NA),
             TCGA_SD  = round(sapply(g, function(x) if (x %in% rownames(tcga))
               sd(tcga[x, ], na.rm = TRUE) else NA), 3))
}))
rownames(avail) <- NULL
print(avail, row.names = FALSE)
write.csv(avail, file.path(outs, "gene_availability_rec16_rec40.csv"), row.names = FALSE)

cat("\n=== Gene availability check ===\n")
for (n in names(pub)) {
  d <- avail[avail$signature == n, ]
  ok <- all(d$in_TCGA) && (is.null(cp) || all(d$in_CPTAC))
  cat(n, ":", if (ok) "all genes present" else paste("missing:",
                                                     paste(d$gene[!(d$in_TCGA & (is.null(cp) | d$in_CPTAC %in% TRUE))], collapse = ", ")), "\n")
}
stopifnot(all(avail$in_TCGA), all(avail$TCGA_NA == 0), all(avail$TCGA_SD > 0))

# --- 4. A. Published-signature comparison on the test set ---------------------
E <- t(tcga[genes, ]); rownames(E) <- substr(colnames(tcga), 1, 12)   # patients x genes
E_train <- E[split$train_patients, ]
E_test  <- E[split$test_patients, ]

# scale = "vst": VST values as they are (main analysis)
# scale = "z"  : genes z-scored with the training mean and SD (sensitivity)
make_scores <- function(scale) {
  X <- E_test
  if (scale == "z") {
    mu <- colMeans(E_train); sdv <- apply(E_train, 2, sd)
    X <- sweep(sweep(X, 2, mu, "-"), 2, sdv, "/")
  }
  out <- data.frame(ours = test$risk_score)
  for (n in names(pub)) out[[n]] <- as.vector(X[, names(pub[[n]])] %*% pub[[n]])
  out
}

metrics <- function(d, score) {
  cidx <- concordance(Surv(d$OS.time, d$OS) ~ score, reverse = TRUE)$concordance
  auc <- tryCatch(unname(timeROC(T = d$OS.time, delta = d$OS, marker = score, cause = 1,
                                 weighting = "marginal", times = times, iid = FALSE)$AUC),
                  error = function(e) rep(NA_real_, 3))
  c(C = cidx, AUC1 = auc[1], AUC3 = auc[2], AUC5 = auc[3])
}

run_signatures <- function(scale) {
  S <- make_scores(scale)
  d <- test[, c("OS.time", "OS")]
  models <- colnames(S)
  point <- t(sapply(models, function(m) metrics(d, S[[m]])))
  
  set.seed(SEED)
  idx <- replicate(B, sample(nrow(d), replace = TRUE), simplify = FALSE)  # same resamples for all models
  bt <- lapply(models, function(m)
    t(sapply(idx, function(i) metrics(d[i, ], S[[m]][i]))))
  names(bt) <- models
  
  rows <- lapply(setdiff(models, "ours"), function(m) {
    ci <- apply(bt$ours - bt[[m]], 2, quantile, probs = c(.025, .975), na.rm = TRUE)
    data.frame(scale = scale, comparator = m, metric = colnames(point),
               ours = round(point["ours", ], 3), theirs = round(point[m, ], 3),
               diff = round(point["ours", ] - point[m, ], 3),
               lo = round(ci[1, ], 3), hi = round(ci[2, ], 3))
  })
  list(point = round(point, 3), diff = do.call(rbind, rows))
}

cat("\nRunning the published-signature comparison (2 comparators x 2 scales)...\n")
res_vst <- run_signatures("vst")
res_z   <- run_signatures("z")

cat("\n=== MAIN (VST as-is): point estimates, test n = 136 ===\n")
print(res_vst$point)
cat("\n=== MAIN: differences, ours minus theirs (95% paired bootstrap CI) ===\n")
print(res_vst$diff, row.names = FALSE)
cat("\n=== SENSITIVITY (z-score, training mean/SD): point estimates ===\n")
print(res_z$point)
cat("\n=== SENSITIVITY: differences ===\n")
print(res_z$diff, row.names = FALSE)

write.csv(rbind(res_vst$diff, res_z$diff),
          file.path(outs, "tcga_test_comparison_rec16_rec40.csv"), row.names = FALSE)

# Check: metrics recomputed here against the 03_cox_lasso.R test results
roc_test <- readRDS("results1/roc_test.rds")
cat("\n[CHECK] 03 test AUC 1/3/5y:", round(roc_test$AUC, 3), "\n")
cat("[CHECK] this run (ours) C:", res_vst$point["ours", "C"],
    "| AUC 1/3/5y:", res_vst$point["ours", c("AUC1", "AUC3", "AUC5")], "\n")

# --- 5. B. Clinical benchmark -------------------------------------------------
# Age + stage, with and without the score; then + subtype
r    <- function(f) readRDS(file.path("results1", f))
base <- as.data.frame(r("multi_data_base_n539.rds"))
sbt  <- as.data.frame(r("risk_subtype_tmb_hrd.rds"))

load_set <- function(f) {
  d <- as.data.frame(r(f))
  i <- match(d$patient_id, base$patient_id)
  d$age <- base$age[i]
  d$stage_group <- base$stage_group[i]
  d$subtype <- as.character(sbt$Subtype_Selected[match(d$patient_id, sbt$patient_id)])
  d[complete.cases(d[, c("OS.time", "OS", "risk_score", "age", "stage_group")]), ]
}
train <- load_set("train_survival_with_risk.rds")
testc <- load_set("test_survival_with_risk.rds")

metrics_mat <- function(d, P) {
  apply(P, 2, function(x) {
    cx <- concordance(Surv(d$OS.time, d$OS) ~ x, reverse = TRUE)$concordance
    auc <- tryCatch(as.numeric(timeROC(
      T = d$OS.time, delta = d$OS, marker = x, cause = 1,
      weighting = "marginal", times = times, iid = FALSE)$AUC),
      error = function(e) rep(NA_real_, 3))
    c(Cindex = unname(cx), AUC_1y = auc[1], AUC_3y = auc[2], AUC_5y = auc[3])
  })
}

run_clinical <- function(label, tr, te, forms, pairs) {
  fits <- lapply(forms, function(f)
    coxph(as.formula(paste("Surv(OS.time, OS) ~", f)), data = tr))
  P <- cbind(Score = te$risk_score, sapply(fits, predict, newdata = te, type = "lp"))
  stopifnot(all(is.finite(P)))
  cat("\n=====", label, "=====\n")
  cat("Train n:", nrow(tr), "deaths:", sum(tr$OS),
      "| Test n:", nrow(te), "deaths:", sum(te$OS), "\n")
  
  obs <- metrics_mat(te, P)
  set.seed(SEED)
  boot <- replicate(B, {
    i <- sample(nrow(te), replace = TRUE)
    metrics_mat(te[i, ], P[i, , drop = FALSE])
  }, simplify = "array")
  
  row <- function(name, metric, est, b) {
    b <- b[is.finite(b)]
    q <- quantile(b, c(0.025, 0.975), names = FALSE)
    data.frame(analysis = label, model = name, metric = metric,
               estimate = est, lower = q[1], upper = q[2], valid_boot = length(b))
  }
  res <- list()
  for (m in rownames(obs)) {
    for (k in colnames(obs))
      res[[length(res) + 1]] <- row(k, m, obs[m, k], boot[m, k, ])
    for (p in pairs)
      res[[length(res) + 1]] <- row(paste(p[1], "MINUS", p[2]), m,
                                    obs[m, p[1]] - obs[m, p[2]],
                                    boot[m, p[1], ] - boot[m, p[2], ])
  }
  res <- do.call(rbind, res)
  show <- res; show[4:6] <- round(show[4:6], 3)
  print(show[, -1], row.names = FALSE)
  res
}

# Age + stage
A <- run_clinical("AgeStage", train, testc,
                  forms = list(AS = "age + stage_group",
                               AS_Score = "age + stage_group + risk_score"),
                  pairs = list(c("AS_Score", "AS"), c("Score", "AS")))

# Age + stage + subtype ("UCEC.NA" is kept as its own category)
sub_forms <- list(AS_Sub = "age + stage_group + subtype",
                  AS_Sub_Score = "age + stage_group + subtype + risk_score")
sub_pairs <- list(c("AS_Sub_Score", "AS_Sub"), c("Score", "AS_Sub"))
B1 <- run_clinical("Subtype_main", train[!is.na(train$subtype), ],
                   testc[!is.na(testc$subtype), ], sub_forms, sub_pairs)

# Sensitivity analysis: patients with a known subtype only
known <- function(d) d[!is.na(d$subtype) & d$subtype != "UCEC.NA", ]
B2 <- run_clinical("Subtype_knownOnly", known(train), known(testc),
                   sub_forms, sub_pairs)

write.csv(rbind(A, B1, B2),
          file.path(out, "tcga_clinical_benchmark_rec16_rec40.csv"), row.names = FALSE)

cat("\n[CHECK] signatures compared:", length(pub),
    "| ours C:", res_vst$point["ours", "C"],
    "| age+stage train/test n:", nrow(train), "/", nrow(testc), "\n")

writeLines(capture.output(sessionInfo()),
           file.path(out, "sessionInfo_benchmark_rec16_rec40.txt"))
cat("\nBENCHMARK (rec16, rec40) SCRIPT DONE\n")

