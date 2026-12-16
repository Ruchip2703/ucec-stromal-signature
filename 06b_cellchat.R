# ==============================================================================
# 06b_cellchat.R
# Purpose: Cell-cell communication (CellChat) run separately in each patient
#          (P1-P5; 26,955 cells) on the annotated major cell groups.
#
# Groups with < 20 cells in a patient are dropped for that patient.
# An interaction is called repeatable when it is detected (p < 0.05) in at least
# 4 of the 5 patients. Focus groups: Fibroblast/stromal, Myeloid, T/NK, Epithelial.
#
# Input:   results/ec5_annotated.rds   (from 06_scRNA.R)
# Output:  results/cellchat/   (per-patient CellChat objects)
#          results1/cellchat/  (interaction tables)
# ==============================================================================

# --- 1. Setup -----------------------------------------------------------------
options(timeout = 1200)   # allow slow downloads

if (!requireNamespace("BiocManager", quietly = TRUE)) install.packages("BiocManager")
for (p in c("remotes", "NMF", "circlize", "Seurat", "dplyr", "future"))
  if (!requireNamespace(p, quietly = TRUE)) install.packages(p)
for (p in c("ComplexHeatmap", "BiocNeighbors"))
  if (!requireNamespace(p, quietly = TRUE)) BiocManager::install(p, update = FALSE, ask = FALSE)
if (!requireNamespace("presto", quietly = TRUE))
  remotes::install_github("immunogenomics/presto", upgrade = "never")
if (!requireNamespace("CellChat", quietly = TRUE))
  remotes::install_github("jinworks/CellChat", upgrade = "never")

for (p in c("NMF", "circlize", "ComplexHeatmap", "BiocNeighbors", "presto", "CellChat"))
  cat(p, ":", requireNamespace(p, quietly = TRUE), "\n")

suppressPackageStartupMessages({ library(Seurat); library(CellChat); library(dplyr) })
future::plan("sequential")
options(future.globals.maxSize = 3000 * 1024^2, width = 150)
set.seed(123)

setwd("E:/TCGA_UCEC_Project")
dir.create("results/cellchat",  recursive = TRUE, showWarnings = FALSE)
dir.create("results1/cellchat", recursive = TRUE, showWarnings = FALSE)

# --- 2. Load the annotated object ---------------------------------------------
ec5 <- readRDS("results/ec5_annotated.rds")
stopifnot(ncol(ec5) == 26955,
          all(c("sample", "major_group") %in% colnames(ec5@meta.data)))

pid    <- setNames(paste0("P", 1:5), paste0("GSM52769", 33:37))
groups <- c("Fibroblast/stromal", "Mural", "Endothelial", "Epithelial",
            "T/NK", "Myeloid", "Mast")
focus  <- c("Fibroblast/stromal", "Myeloid", "T/NK", "Epithelial")
stopifnot(setequal(ec5$major_group, groups))

logn <- LayerData(ec5, assay = "RNA", layer = "data")      # log-normalised values
db   <- subsetDB(CellChatDB.human)                         # protein-based interactions

# Signature genes that CellChat can test
sig9 <- c("TIMP3", "PTGIS", "IHH", "PPP1R16B", "CTSW", "ZNF683", "DIO2", "SPN", "GZMK")
cat("\nSignature genes in the CellChat database:",
    paste(intersect(sig9, extractGene(db)), collapse = ", "), "\n")

# --- 3. CellChat, one patient at a time ---------------------------------------
results <- list(); present <- list()

for (id in names(pid)) {
  p <- pid[[id]]
  cat("\n==================", p, "==================\n")
  cells <- colnames(ec5)[as.character(ec5$sample) == id]
  grp   <- ec5@meta.data[cells, "major_group"]
  n     <- table(factor(grp, groups))
  print(n)
  use   <- names(n)[n >= 20]                 # groups with at least 20 cells
  cells <- cells[grp %in% use]
  
  meta <- data.frame(
    group   = factor(ec5@meta.data[cells, "major_group"], levels = use),
    samples = factor(p),
    row.names = cells)
  
  cc <- createCellChat(object = logn[, cells], meta = meta, group.by = "group")
  cc@DB <- db
  cc <- subsetData(cc)
  cc <- identifyOverExpressedGenes(cc)
  cc <- identifyOverExpressedInteractions(cc)
  cc <- computeCommunProb(cc, type = "triMean", nboot = 100, seed.use = 1L)
  cc <- filterCommunication(cc, min.cells = 10)
  saveRDS(cc, file.path("results/cellchat", paste0("cellchat_", p, ".rds")))
  
  df <- subsetCommunication(cc, thresh = 0.05)
  df$patient <- p
  df[] <- lapply(df, function(x) if (is.factor(x)) as.character(x) else x)
  results[[p]] <- df
  present[[p]] <- use
  rm(cc); invisible(gc())
}

# --- 4. Repeatability across patients -----------------------------------------
all_int <- bind_rows(results)
write.csv(all_int, "results1/cellchat/cellchat_all_patients.csv", row.names = FALSE)

rec <- all_int %>%
  group_by(source, target, interaction_name, interaction_name_2,
           pathway_name, annotation) %>%
  summarise(n_detected  = n_distinct(patient),
            patients    = paste(sort(unique(patient)), collapse = ","),
            median_prob = median(prob), .groups = "drop") %>%
  rowwise() %>%
  mutate(n_eligible = sum(sapply(present, function(g) source %in% g && target %in% g))) %>%
  ungroup() %>%
  arrange(desc(n_detected), desc(median_prob))
write.csv(rec, "results1/cellchat/cellchat_recurrence.csv", row.names = FALSE)

main <- filter(rec, source %in% focus, target %in% focus, source != target)
keep <- filter(main, n_detected >= 4)
write.csv(keep, "results1/cellchat/cellchat_focus_recurrent.csv", row.names = FALSE)

cat("\n=== Predicted interactions per patient ===\n")
print(table(all_int$patient))
cat("\n=== Main groups: interactions by number of patients ===\n")
print(table(factor(main$n_detected, levels = 1:5)))
cat("\n=== Repeatable (>= 4 patients): sender (rows) x receiver (columns) ===\n")
print(table(keep$source, keep$target))
cat("\n=== Repeatable pathways ===\n")
print(sort(table(keep$pathway_name), decreasing = TRUE))
cat("\n=== Top 40 repeatable interactions ===\n")
print(as.data.frame(head(select(keep, source, target, interaction_name_2,
                                pathway_name, n_detected, n_eligible, median_prob), 40)),
      row.names = FALSE)

cat("\n=== Repeatable interactions involving signature genes (all groups) ===\n")
sig_pat <- paste0("(^|[^A-Z0-9])(", paste(sig9, collapse = "|"), ")([^A-Z0-9]|$)")
sig_hit <- filter(rec, grepl(sig_pat, interaction_name_2), n_detected >= 4)
if (nrow(sig_hit)) {
  print(as.data.frame(select(sig_hit, source, target, interaction_name_2,
                             n_detected, median_prob)), row.names = FALSE)
} else cat("None\n")

cat("\n[CHECK] Focus interactions:", nrow(main), "| repeatable (>= 4 patients):", nrow(keep),
    "| from Fibroblast/stromal:", sum(keep$source == "Fibroblast/stromal"),
    "| COLLAGEN:", sum(keep$pathway_name == "COLLAGEN"), "\n")
cat("CellChat version:", as.character(packageVersion("CellChat")), "\n")

writeLines(capture.output(sessionInfo()), "results1/sessionInfo_06b_cellchat.txt")
cat("\nCellChat SCRIPT DONE\n")

