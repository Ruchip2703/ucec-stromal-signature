# ==============================================================================
# 06_scRNA.R
# Purpose: Single-cell analysis of five primary endometrial tumours (GSE173682,
#          GSM5276933-GSM5276937): QC, SCTransform, Harmony, doublet removal,
#          clustering, annotation, and patient-level expression of the nine
#          signature genes by cell group.
#
# Risk genes:       TIMP3, PTGIS
# Protective genes: IHH, PPP1R16B, CTSW, ZNF683, DIO2, SPN, GZMK
#
# Input:   GSE173682_raw/GSE173682_RAW.tar (GEO supplementary file, downloaded manually)
# Output:  results/   (Seurat objects, clustering, QC and marker tables)
#          results1/  (signature-gene tables)
#          plots1/scRNA/ (figures: 300-dpi PNG + PDF)
# Cell counts: 29,521 after QC; 26,955 after doublet removal.
# Run interactively from the project folder (the working directory).
# ==============================================================================

# --- 1. Setup -----------------------------------------------------------------
if (!requireNamespace("BiocManager", quietly = TRUE)) install.packages("BiocManager")

for (p in c("Seurat", "R.utils", "future", "dplyr", "ggplot2", "harmony",
            "patchwork", "png", "Matrix"))
  if (!requireNamespace(p, quietly = TRUE)) install.packages(p)
for (p in c("glmGamPoi", "scDblFinder", "SingleCellExperiment"))
  if (!requireNamespace(p, quietly = TRUE)) BiocManager::install(p, update = FALSE, ask = FALSE)

suppressPackageStartupMessages({
  library(Seurat); library(R.utils); library(glmGamPoi); library(future)
  library(dplyr); library(ggplot2); library(harmony); library(grid); library(png)
  library(scDblFinder); library(SingleCellExperiment)
})

options(future.globals.maxSize = 3000 * 1024^2, width = 150)
plan("sequential")
set.seed(123)

dir.create("results",      showWarnings = FALSE, recursive = TRUE)
dir.create("results1",     showWarnings = FALSE, recursive = TRUE)
dir.create("plots1/scRNA", showWarnings = FALSE, recursive = TRUE)

# Save a ggplot as PNG (300 dpi) and PDF; an error is reported without stopping the script
save_plot <- function(p, file, w, h) {
  tryCatch({
    stem <- sub("\\.png$", "", file)
    ggsave(file.path("plots1/scRNA", paste0(stem, ".png")), p, width = w, height = h,
           dpi = 300, bg = "white")
    ggsave(file.path("plots1/scRNA", paste0(stem, ".pdf")), p, width = w, height = h,
           bg = "white")
    cat("Saved:", stem, "(png + pdf)\n")
  }, error = function(e) cat("Plot not saved:", file, "-", conditionMessage(e), "\n"))
}

keep_ids <- paste0("GSM52769", 33:37)                         # five primary tumours
pid      <- setNames(paste0("P", 1:5), keep_ids)              # patient labels
base_dir <- "GSE173682_raw"

# --- 2. Extract and organise the raw GEO files (10X format) -------------------
# Skipped automatically when the sample folders are already prepared.
needed <- as.vector(outer(file.path(base_dir, keep_ids),
                          c("matrix.mtx", "features.tsv", "barcodes.tsv"), file.path))

if (!all(file.exists(needed))) {
  untar(file.path(base_dir, "GSE173682_RAW.tar"), exdir = base_dir)
  gz <- list.files(base_dir, pattern = "\\.gz$", full.names = TRUE)
  invisible(sapply(gz, gunzip, overwrite = TRUE))
  
  # one folder per sample (GSM number)
  files <- list.files(base_dir, full.names = TRUE)
  files <- files[!dir.exists(files) & grepl("barcodes|features|matrix", basename(files))]
  sample_ids <- unique(sub("_(barcodes|features|matrix).*", "", basename(files)))
  for (sid in sample_ids) {
    sample_dir <- file.path(base_dir, sid)
    dir.create(sample_dir, showWarnings = FALSE)
    sample_files <- files[grepl(sid, basename(files))]
    file.rename(sample_files, file.path(sample_dir, basename(sample_files)))
  }
  
  # standard 10X file names
  for (dir in list.dirs(base_dir, full.names = TRUE, recursive = FALSE)) {
    fl <- list.files(dir, full.names = TRUE)
    file.rename(fl[grepl("barcodes", fl)], file.path(dir, "barcodes.tsv"))
    file.rename(fl[grepl("features", fl)], file.path(dir, "features.tsv"))
    file.rename(fl[grepl("matrix",   fl)], file.path(dir, "matrix.mtx"))
  }
}
stopifnot(all(file.exists(needed)))
list.files(file.path(base_dir, "GSM5276933"))

# --- 3. Load the five primary samples and merge -------------------------------
seurat_list <- list()
for (id in keep_ids) {
  d <- file.path(base_dir, id)
  counts <- ReadMtx(mtx      = file.path(d, "matrix.mtx"),
                    features = file.path(d, "features.tsv"),
                    cells    = file.path(d, "barcodes.tsv"))
  obj <- CreateSeuratObject(counts = counts, project = id,
                            min.cells = 3, min.features = 200)
  obj$sample <- id                       # patient/GSM identifier, used throughout
  seurat_list[[id]] <- obj
}

ec5 <- merge(x = seurat_list[[1]], y = seurat_list[-1],
             add.cell.ids = names(seurat_list), project = "GSE173682_EC5")
table(ec5$sample)
head(colnames(ec5))

# --- 4. Quality control -------------------------------------------------------
ec5[["percent.mt"]] <- PercentageFeatureSet(ec5, pattern = "^MT-")

p <- VlnPlot(ec5, features = c("nFeature_RNA", "nCount_RNA", "percent.mt"),
             ncol = 3, pt.size = 0.05) & theme_classic(base_size = 13)
save_plot(p, "07_QC_metrics_violin.png", 10, 4)

ec5 <- subset(ec5, subset = nFeature_RNA > 300 & nFeature_RNA < 7000 & percent.mt < 12)
print(table(ec5$sample))
cat("[CHECK] Total cells:", ncol(ec5), "(expected 29521)\n")
stopifnot(ncol(ec5) == 29521)

# --- 5. Normalisation (SCTransform) and PCA -----------------------------------
ec5 <- SCTransform(ec5, vars.to.regress = "percent.mt", verbose = TRUE)
ec5 <- RunPCA(ec5, verbose = FALSE)
saveRDS(ec5, "results/ec5_postSCT_PCA.rds")

# The first 15 principal components are retained for downstream analyses
save_plot(ElbowPlot(ec5, ndims = 40), "ElbowPlot.png", 7, 4)
save_plot(DimPlot(ec5, reduction = "pca", group.by = "sample"), "10_PCA_by_sample.png", 6, 5)

# --- 6. Neighbours, clustering and UMAP (unintegrated) ------------------------
ec5 <- readRDS("results/ec5_postSCT_PCA.rds")
stopifnot(ncol(ec5) == 29521)

ec5 <- FindNeighbors(ec5, dims = 1:15)
ec5 <- FindClusters(ec5, resolution = 0.5)
ec5 <- RunUMAP(ec5, dims = 1:15)
saveRDS(ec5, "results/ec5_umap.rds")

save_plot(DimPlot(ec5, reduction = "umap", label = TRUE, repel = TRUE, raster = FALSE) + NoLegend(),
          "13_UMAP_labeled.png", 7, 6)
save_plot(DimPlot(ec5, reduction = "umap", group.by = "sample", shuffle = TRUE, raster = FALSE),
          "13_UMAP_by_sample.png", 8, 6)

# Contribution of each sample to each cluster
tab <- table(cluster = ec5$seurat_clusters, sample = ec5$sample)
print(tab)
cat("\n[CHECK] Percentage of each cluster by sample\n")
print(round(100 * prop.table(tab, margin = 1), 1))
write.csv(as.data.frame.matrix(tab), "results/cluster_by_sample_counts.csv")

# --- 7. Broad lineage check (tables only) -------------------------------------
DefaultAssay(ec5) <- "SCT"
markers <- list(
  Epithelial  = c("EPCAM", "KRT8", "KRT18", "PAX8"),
  Fibroblast  = c("COL1A1", "COL3A1", "DCN", "LUM"),
  SmoothPeri  = c("ACTA2", "DES", "RGS5", "PDGFRB"),
  Endothelial = c("PECAM1", "VWF", "CDH5"),
  Immune      = c("PTPRC"),
  T_NK        = c("CD3D", "CD3E", "NKG7"),
  Myeloid     = c("LYZ", "CD68", "C1QA"),
  B_Plasma    = c("MS4A1", "CD79A", "JCHAIN"),
  Cycling     = c("MKI67", "TOP2A"),
  Ciliated    = c("FOXJ1", "PIFO"))

genes   <- unname(unlist(markers))
missing <- setdiff(genes, rownames(ec5))
cat("[CHECK] Markers not found:", if (length(missing)) paste(missing, collapse = ", ") else "none", "\n")
genes <- intersect(genes, rownames(ec5))

# DotPlot is used only to calculate the values; nothing is drawn
d <- DotPlot(ec5, features = genes, group.by = "seurat_clusters")$data
pct <- with(d, tapply(pct.exp,        list(cluster = id, gene = features.plot), mean))
avg <- with(d, tapply(avg.exp.scaled, list(cluster = id, gene = features.plot), mean))
pct <- round(pct[, genes]); avg <- round(avg[, genes], 1)
write.csv(pct, "results/lineage_pct_by_cluster.csv")
write.csv(avg, "results/lineage_scaledexp_by_cluster.csv")
cat("\n=== % cells expressing ===\n");        print(pct)
cat("\n=== Scaled average expression ===\n"); print(avg)

cat("\n=== Package versions ===\n")
for (pkg in c("Seurat", "SeuratObject", "ggplot2", "patchwork"))
  cat(pkg, as.character(packageVersion(pkg)), "\n")

# --- 8. Harmony integration and re-clustering ---------------------------------
ec5 <- readRDS("results/ec5_umap.rds")
stopifnot(ncol(ec5) == 29521)
DefaultAssay(ec5) <- "SCT"

ec5$cluster_unintegrated <- ec5$seurat_clusters      # kept for comparison

# Integrate on the PCA space, using patient as the batch variable
ec5 <- RunHarmony(ec5, group.by.vars = "sample")
stopifnot("harmony" %in% Reductions(ec5))

ec5 <- FindNeighbors(ec5, reduction = "harmony", dims = 1:15)
ec5 <- FindClusters(ec5, resolution = 0.5)
ec5 <- RunUMAP(ec5, reduction = "harmony", dims = 1:15)
saveRDS(ec5, "results/ec5_harmony.rds")

tab <- table(cluster = ec5$seurat_clusters, sample = ec5$sample)
cat("\n=== Cells per cluster per sample ===\n");   print(tab)
cat("\n=== Percentage of each cluster by sample ===\n")
print(round(100 * prop.table(tab, margin = 1), 1))
write.csv(as.data.frame.matrix(tab), "results/harmony_cluster_by_sample_counts.csv")

genes <- c("EPCAM","KRT8","KRT18","PAX8","COL1A1","COL3A1","DCN","LUM",
           "ACTA2","DES","RGS5","PDGFRB","PECAM1","VWF","CDH5","PTPRC",
           "CD3D","CD3E","NKG7","LYZ","CD68","C1QA","MS4A1","CD79A","JCHAIN",
           "MKI67","TOP2A","FOXJ1","PIFO")
stopifnot(all(genes %in% rownames(ec5)))
d <- DotPlot(ec5, features = genes, group.by = "seurat_clusters")$data
pct <- with(d, tapply(pct.exp, list(cluster = id, gene = features.plot), mean))
pct <- round(pct[, genes])
write.csv(pct, "results/harmony_lineage_pct_by_cluster.csv")
cat("\n=== % cells expressing ===\n"); print(pct)
cat("\nharmony version:", as.character(packageVersion("harmony")), "\n")

save_plot(DimPlot(ec5, reduction = "umap", label = TRUE, repel = TRUE, raster = FALSE) + NoLegend(),
          "Harmony_UMAP_clusters.png", 7, 6)
save_plot(DimPlot(ec5, reduction = "umap", group.by = "sample", shuffle = TRUE, raster = FALSE),
          "Harmony_UMAP_by_sample.png", 8, 6)

# --- 9. Doublets, QC and cluster markers --------------------------------------
ec5 <- readRDS("results/ec5_harmony.rds")
stopifnot(ncol(ec5) == 29521)

# Doublet detection on raw counts, run separately for each sample
rna    <- JoinLayers(ec5[["RNA"]])
counts <- LayerData(rna, layer = "counts")[, colnames(ec5)]
sce <- SingleCellExperiment(assays = list(counts = counts))
sce <- scDblFinder(sce, samples = ec5@meta.data[colnames(counts), "sample"])
ec5$doublet_score <- sce$scDblFinder.score
ec5$doublet_class <- as.character(sce$scDblFinder.class)
saveRDS(ec5, "results/ec5_harmony_dbl.rds")

cat("\n=== Doublet calls by sample ===\n")
print(table(ec5$sample, ec5$doublet_class))

qc <- ec5@meta.data %>%
  group_by(seurat_clusters) %>%
  summarise(n_cells         = n(),
            pct_doublet     = round(100 * mean(doublet_class == "doublet"), 1),
            median_genes    = median(nFeature_RNA),
            median_UMI      = median(nCount_RNA),
            median_mito_pct = round(median(percent.mt), 1),
            .groups = "drop")
cat("\n=== QC by cluster ===\n"); print(as.data.frame(qc), row.names = FALSE)
write.csv(qc, "results/harmony_qc_by_cluster.csv", row.names = FALSE)

cat("\n=== Unintegrated cluster 21: new cluster vs doublet call ===\n")
c21 <- ec5$cluster_unintegrated == "21"
print(table(new_cluster = ec5$seurat_clusters[c21], call = ec5$doublet_class[c21]))

DefaultAssay(ec5) <- "SCT"
Idents(ec5) <- "seurat_clusters"
ec5 <- PrepSCTFindMarkers(ec5)
markers <- FindAllMarkers(ec5, only.pos = TRUE, min.pct = 0.25,
                          logfc.threshold = 0.25, test.use = "wilcox")
saveRDS(markers, "results/harmony_markers.rds")
write.csv(markers, "results/harmony_markers.csv", row.names = FALSE)

cat("\n=== Top 15 markers per cluster ===\n")
top <- markers %>% filter(p_val_adj < 0.05) %>% group_by(cluster) %>%
  slice_max(order_by = avg_log2FC, n = 15, with_ties = FALSE) %>%
  summarise(genes = paste(gene, collapse = ", "), .groups = "drop")
for (i in seq_len(nrow(top))) cat("\nCluster", as.character(top$cluster[i]), ":", top$genes[i], "\n")
cat("\nscDblFinder version:", as.character(packageVersion("scDblFinder")), "\n")

# --- 10. Remove doublets and re-cluster ---------------------------------------
old <- readRDS("results/ec5_harmony_dbl.rds")
stopifnot(ncol(old) == 29521)

keep   <- colnames(old)[old$doublet_class == "singlet"]
stopifnot(length(keep) == 26955)
counts <- LayerData(JoinLayers(old[["RNA"]]), layer = "counts")[, keep]
meta   <- old@meta.data[keep, c("sample", "percent.mt", "doublet_score", "cluster_unintegrated")]
meta$cluster_before_dbl <- old@meta.data[keep, "seurat_clusters"]

ec5 <- CreateSeuratObject(counts = counts, meta.data = meta)
ec5[["RNA"]] <- split(ec5[["RNA"]], f = ec5$sample)
stopifnot(length(Layers(ec5[["RNA"]], search = "counts")) == 5)
rm(old); gc()

ec5 <- SCTransform(ec5, vars.to.regress = "percent.mt", verbose = FALSE)
ec5 <- RunPCA(ec5, verbose = FALSE)
cat("\n=== PC standard deviations (1-20) ===\n")
print(round(Stdev(ec5, reduction = "pca")[1:20], 2))

ec5 <- RunHarmony(ec5, group.by.vars = "sample")
ec5 <- FindNeighbors(ec5, reduction = "harmony", dims = 1:15)
ec5 <- FindClusters(ec5, resolution = 0.5)
ec5 <- RunUMAP(ec5, reduction = "harmony", dims = 1:15)
saveRDS(ec5, "results/ec5_singlets_harmony.rds")

tab <- table(cluster = ec5$seurat_clusters, sample = ec5$sample)
cat("\n=== Cells per cluster per sample ===\n"); print(tab)
cat("\n=== % of each cluster by sample ===\n"); print(round(100 * prop.table(tab, 1), 1))
write.csv(as.data.frame.matrix(tab), "results/singlets_cluster_by_sample.csv")

cat("\n=== Previous cluster (rows) vs new cluster (columns) ===\n")
print(table(previous = ec5$cluster_before_dbl, new = ec5$seurat_clusters))

# Lineage genes: % of cells with at least one count
genes <- c("EPCAM","KRT8","PAX8","COL1A1","DCN","RGS5","PECAM1","PTPRC",
           "CD3D","NKG7","LYZ","C1QA","TPSB2","CD79A","FOXJ1","MKI67","HSPA1A","FOS")
stopifnot(all(genes %in% rownames(counts)))
det <- as.matrix(counts[genes, colnames(ec5)] > 0)
pct <- sapply(split(seq_len(ncol(ec5)), ec5$seurat_clusters),
              function(i) 100 * rowMeans(det[, i, drop = FALSE]))
cat("\n=== % cells expressing (rows = clusters) ===\n"); print(round(t(pct)))
write.csv(round(t(pct), 1), "results/singlets_lineage_pct.csv")

# Remaining cells from unintegrated cluster 21
c21 <- colnames(ec5)[ec5$cluster_unintegrated == "21"]
cat("\n=== Unintegrated cluster 21: cells remaining:", length(c21), "===\n")
print(table(new_cluster = droplevels(ec5@meta.data[c21, "seurat_clusters"])))
cat("\n% of these cells expressing:\n")
print(round(100 * rowMeans(det[c("EPCAM","KRT8","CD3D","PTPRC"), c21])))
cat("Number with both EPCAM and CD3D:", sum(det["EPCAM", c21] & det["CD3D", c21]), "\n")

DefaultAssay(ec5) <- "SCT"
Idents(ec5) <- "seurat_clusters"
ec5 <- PrepSCTFindMarkers(ec5)
markers <- FindAllMarkers(ec5, only.pos = TRUE, min.pct = 0.25,
                          logfc.threshold = 0.25, test.use = "wilcox")
saveRDS(ec5, "results/ec5_singlets_harmony.rds")
write.csv(markers, "results/singlets_markers.csv", row.names = FALSE)

cat("\n=== Top 15 markers per cluster ===\n")
top <- markers %>% filter(p_val_adj < 0.05) %>% group_by(cluster) %>%
  slice_max(order_by = avg_log2FC, n = 15, with_ties = FALSE) %>%
  summarise(genes = paste(gene, collapse = ", "), .groups = "drop")
for (i in seq_len(nrow(top))) cat("\nCluster", as.character(top$cluster[i]), ":", top$genes[i], "\n")

save_plot(DimPlot(ec5, label = TRUE), "Singlets_UMAP_clusters.png", 8, 6)
save_plot(DimPlot(ec5, group.by = "sample"), "Singlets_UMAP_by_sample.png", 8, 6)

# --- 11. Raw vs SCTransform gene detection ------------------------------------
genes <- c("EPCAM","KRT8","PAX8","CD3D","PTPRC",
           "TIMP3","PTGIS","IHH","PPP1R16B","CTSW","ZNF683","DIO2","SPN","GZMK")

compare <- function(obj, cells, title) {
  raw <- LayerData(JoinLayers(obj[["RNA"]]), layer = "counts")
  sct <- LayerData(obj, assay = "SCT", layer = "counts")
  g <- genes[genes %in% rownames(raw) & genes %in% rownames(sct)]
  out <- data.frame(gene = g,
                    pct_raw = round(100 * Matrix::rowMeans(raw[g, cells] > 0), 1),
                    pct_SCT = round(100 * Matrix::rowMeans(sct[g, cells] > 0), 1))
  cat("\n===", title, "| cells:", length(cells), "===\n")
  print(out, row.names = FALSE)
  if (length(setdiff(genes, g))) cat("Not in both assays:", setdiff(genes, g), "\n")
  cat("Median raw UMI:", median(obj$nCount_RNA[cells]),
      "| Median SCT UMI:", median(obj$nCount_SCT[cells]), "\n")
}

dbl <- readRDS("results/ec5_harmony_dbl.rds")
compare(dbl, colnames(dbl)[dbl$cluster_unintegrated == "21"], "Unintegrated cluster 21")
rm(dbl); invisible(gc())

ec5 <- readRDS("results/ec5_singlets_harmony.rds")
compare(ec5, colnames(ec5), "All current cells")
compare(ec5, colnames(ec5)[ec5$seurat_clusters == "0"], "Current cluster 0 (T cells)")

# --- 12. Cell-type annotation and 9-gene expression ---------------------------
stopifnot(ncol(ec5) == 29521 - 2566)

# Cluster sizes must match the clusters that were reviewed for annotation
sizes <- c(4389,3882,2715,2609,2180,1590,1494,1482,
           1310,1284,1109,1049,718,701,233,210)
stopifnot(identical(as.integer(table(factor(ec5$seurat_clusters, levels = 0:15))),
                    as.integer(sizes)))

annot <- data.frame(
  cluster = as.character(0:15),
  cell_type = c("T/NK cells", "Stromal fibroblasts (GREM1+)", "Epithelial",
                "Stromal-like (stress signature)", "MMP-high stromal fibroblasts",
                "Endothelial", "Macrophage/myeloid", "Fibroblasts (CXCL14+)",
                "Mural-like (inflammatory)", "Endothelial",
                "Epithelial-enriched (possibly mixed)", "Ciliated epithelial",
                "Pericyte/SMC-like", "Secretory-like epithelial",
                "T cell-like (stress signature)", "Mast cells"),
  major_group = c("T/NK", "Fibroblast/stromal", "Epithelial", "Fibroblast/stromal",
                  "Fibroblast/stromal", "Endothelial", "Myeloid", "Fibroblast/stromal",
                  "Mural", "Endothelial", "Epithelial", "Epithelial", "Mural",
                  "Epithelial", "T/NK", "Mast"))

idx <- match(as.character(ec5$seurat_clusters), annot$cluster)
stopifnot(!anyNA(idx))
ec5$cell_type   <- annot$cell_type[idx]
ec5$major_group <- annot$major_group[idx]

# Log-normalised RNA values for all expression work
DefaultAssay(ec5) <- "RNA"
ec5[["RNA"]] <- JoinLayers(ec5[["RNA"]])
ec5 <- NormalizeData(ec5, normalization.method = "LogNormalize", scale.factor = 10000)
saveRDS(ec5, "results/ec5_annotated.rds")

cat("\n=== Cells per major group per sample ===\n")
print(table(ec5$major_group, ec5$sample))

genes <- c("TIMP3","PTGIS",                                        # risk
           "IHH","PPP1R16B","CTSW","ZNF683","DIO2","SPN","GZMK")   # protective
stopifnot(all(genes %in% rownames(ec5)))
raw  <- LayerData(ec5, assay = "RNA", layer = "counts")[genes, ]
logn <- LayerData(ec5, assay = "RNA", layer = "data")[genes, ]

by_group <- function(mat, groups, FUN)
  sapply(split(seq_along(groups), groups), function(i) FUN(mat[, i, drop = FALSE]))
pct_pos <- function(m) 100 * Matrix::rowMeans(m > 0)
n_pos   <- function(m) Matrix::rowSums(m > 0)

pct  <- by_group(raw,  ec5$major_group, pct_pos)
npos <- by_group(raw,  ec5$major_group, n_pos)
avg  <- by_group(logn, ec5$major_group, Matrix::rowMeans)
pct2 <- by_group(raw,  ec5$cell_type,   pct_pos)

cat("\n=== % of cells detecting each gene (raw counts) ===\n"); print(round(pct, 1))
cat("\n=== Number of positive cells ===\n"); print(cbind(npos, Total = rowSums(npos)))
cat("\n=== Mean log-normalized expression ===\n"); print(round(avg, 3))

write.csv(round(pct, 2),  "results1/sig9_pct_by_major_group.csv")
write.csv(npos,           "results1/sig9_npos_by_major_group.csv")
write.csv(round(avg, 4),  "results1/sig9_meanexpr_by_major_group.csv")
write.csv(round(pct2, 2), "results1/sig9_pct_by_cell_type.csv")

save_plot(DimPlot(ec5, group.by = "cell_type", label = TRUE, repel = TRUE, label.size = 3) +
            ggtitle(NULL), "Annotated_UMAP.png", 11, 7)

# --- 13. Patient-level consistency of the nine genes --------------------------
stopifnot(ncol(ec5) == 26955)
genes  <- c("TIMP3","PTGIS","IHH","PPP1R16B","CTSW","ZNF683","DIO2","SPN","GZMK")
groups <- c("Fibroblast/stromal","Mural","Endothelial","Epithelial","T/NK","Myeloid","Mast")
patient <- unname(pid[as.character(ec5$sample)])
stopifnot(!anyNA(patient), setequal(ec5$major_group, groups))

raw <- LayerData(ec5, assay = "RNA", layer = "counts")
lib <- Matrix::colSums(raw)
g9  <- raw[genes, ]

# One row per gene x cell group x patient
res <- do.call(rbind, lapply(groups, function(gr)
  do.call(rbind, lapply(unname(pid), function(p) {
    i <- which(ec5$major_group == gr & patient == p)
    data.frame(gene = genes, group = gr, patient = p, n_cells = length(i),
               n_pos = Matrix::rowSums(g9[, i, drop = FALSE] > 0),
               pct   = 100 * Matrix::rowMeans(g9[, i, drop = FALSE] > 0),
               CPM   = 1e6 * Matrix::rowSums(g9[, i, drop = FALSE]) / sum(lib[i]),
               row.names = NULL)
  }))))
write.csv(res, "results1/sig9_by_patient_and_group.csv", row.names = FALSE)

wide <- function(d, v)
  tapply(d[[v]], list(group = factor(d$group, groups), patient = d$patient), sum)

cat("\n=== Cells per group per patient ===\n")
print(wide(res[res$gene == genes[1], ], "n_cells"))
for (g in genes) {
  d <- res[res$gene == g, ]
  cat("\n==========", g, "==========\n% of cells detecting:\n"); print(round(wide(d, "pct"), 1))
  cat("Pseudobulk CPM:\n");                                      print(round(wide(d, "CPM"), 1))
}

# Top group in each patient (groups with fewer than 20 cells are not ranked)
top_group <- function(g, p, v) {
  d <- res[res$gene == g & res$patient == p & res$n_cells >= 20, ]
  if (max(d[[v]]) == 0) return("not detected")
  d$group[which.max(d[[v]])]
}
for (v in c("pct", "CPM")) {
  tab <- t(sapply(genes, function(g) sapply(unname(pid), function(p) top_group(g, p, v))))
  cat("\n=== Top cell group per patient, by", v, "===\n"); print(as.data.frame(tab))
  write.csv(tab, paste0("results1/sig9_top_group_by_", v, ".csv"))
}

# --- 14. Figure 7: cellular distribution of the nine genes --------------------
# A: UMAP by cell group | B: dot plot | C: every patient's pseudobulk value
out <- "plots1/scRNA"
f   <- function(x) file.path(out, x)

risk  <- c("TIMP3","PTGIS")
genes <- c(risk, "DIO2","IHH","GZMK","ZNF683","PPP1R16B","CTSW","SPN")
cols  <- setNames(c("#E69F00","#8C564B","#0072B2","#009E73","#CC79A7","#D55E00","#56B4E9"), groups)
stopifnot(nrow(res) == 9 * 7 * 5)

## A. UMAP
um <- as.data.frame(Embeddings(ec5, "umap")); names(um) <- c("x","y")
um$group <- factor(ec5$major_group, groups)
um <- um[sample(nrow(um)), ]
n <- table(um$group)
pA <- ggplot(um, aes(x, y, colour = group)) +
  geom_point(size = 0.1) +
  scale_colour_manual(values = cols, name = NULL,
                      labels = paste0(groups, " (", format(as.integer(n[groups]),
                                                           big.mark = ",", trim = TRUE), ")")) +
  guides(colour = guide_legend(override.aes = list(size = 2.5), ncol = 2)) +
  labs(x = "UMAP 1", y = "UMAP 2") +
  theme_classic(base_size = 10) +
  theme(legend.position = "bottom", legend.text = element_text(size = 8),
        legend.key.height = unit(0.16, "in"))
save_plot(pA, "Fig7A_UMAP.png", 4.8, 5.5)

## B. Dot plot (base R)
raw  <- LayerData(ec5, assay = "RNA", layer = "counts")[genes, ]
logn <- LayerData(ec5, assay = "RNA", layer = "data")[genes, ]
pct <- sapply(groups, function(g) 100 * Matrix::rowMeans(raw[, ec5$major_group == g] > 0))
avg <- sapply(groups, function(g) Matrix::rowMeans(logn[, ec5$major_group == g]))
rel <- avg / apply(avg, 1, max)
write.csv(round(pct, 2), "results1/fig7B_pct.csv")
write.csv(round(rel, 4), "results1/fig7B_relative_expression.csv")

xpos <- c(1, 2, 3.6 + 0:6)
ypos <- rev(seq_along(groups))
ramp <- colorRampPalette(c("grey85", "#08306B"))(100)
dotsize <- function(p) 3.2 * sqrt(p / max(pct))

draw_7B <- function() {
  layout(matrix(1:2, 2, 1), heights = c(4.2, 1.3))
  par(mar = c(5, 9, 2.2, 0.5))
  plot(NA, xlim = c(0.4, 10.1), ylim = c(0.4, 7.6), axes = FALSE, ann = FALSE, xaxs = "i", yaxs = "i")
  segments(c(rep(0.45, 7), rep(3.05, 7)), rep(ypos, 2),
           c(rep(2.55, 7), rep(10.05, 7)), rep(ypos, 2), col = "grey92")
  rect(c(0.45, 3.05), 0.4, c(2.55, 10.05), 7.6, border = "grey30")
  for (j in seq_along(groups))
    points(xpos, rep(ypos[j], 9), pch = 16, cex = dotsize(pct[genes, j]),
           col = ramp[1 + round(99 * rel[genes, j])])
  axis(2, at = ypos, labels = groups, las = 1, tick = FALSE, line = -0.6)
  text(xpos, 0.15, labels = genes, srt = 45, adj = 1, font = 3, xpd = NA)
  mtext("Risk", side = 3, at = 1.5, line = 0.4, font = 2)
  mtext("Protective", side = 3, at = 6.55, line = 0.4, font = 2)
  par(mar = c(0.2, 0.2, 0.2, 0.2))
  plot(NA, xlim = c(0, 10), ylim = c(0, 4), axes = FALSE, ann = FALSE)
  text(0.3, 3.3, "% cells detecting", adj = 0, font = 2)
  key <- c(1, 10, 25, 50, 75); kx <- seq(0.6, 4.2, length.out = 5)
  points(kx, rep(2, 5), pch = 16, cex = dotsize(key), col = "grey30")
  text(kx, 0.8, key)
  text(5.6, 3.3, "Relative mean expression", adj = 0, font = 2)
  bx <- seq(5.7, 9.4, length.out = 101)
  rect(bx[-101], 1.6, bx[-1], 2.4, col = ramp, border = NA)
  text(c(5.7, 7.55, 9.4), 0.8, c("0", "0.5", "1"))
}
png(f("Fig7B_dotplot.png"), width = 5.2, height = 5.5, units = "in",
    res = 300, pointsize = 9, bg = "white"); draw_7B(); invisible(dev.off())
pdf(f("Fig7B_dotplot.pdf"), width = 5.2, height = 5.5, pointsize = 9)
draw_7B(); invisible(dev.off())

## C. Every patient (groups with >= 20 cells)
pb <- res[res$n_cells >= 20, ]
pb$value <- log2(pb$CPM + 1)
pb$gene  <- factor(pb$gene, genes)
pb$group <- factor(pb$group, groups)
pC <- ggplot(pb, aes(group, value)) +
  stat_summary(fun = median, fun.min = median, fun.max = median,
               geom = "crossbar", width = 0.65, linewidth = 0.25) +
  geom_point(aes(colour = group, shape = patient), size = 1.5,
             position = position_jitter(width = 0.15, height = 0, seed = 123)) +
  facet_wrap(~ gene, ncol = 3, scales = "free_y") +
  scale_colour_manual(values = cols, guide = "none") +
  scale_shape_manual(values = c(16, 17, 15, 3, 4), name = "Patient") +
  labs(x = NULL, y = expression(log[2]*"(pseudobulk CPM + 1)")) +
  theme_bw(base_size = 10) +
  theme(axis.text.x = element_text(angle = 45, hjust = 1),
        strip.text = element_text(face = "italic"), legend.position = "bottom")
save_plot(pC, "Fig7C_patients.png", 10, 8.5)

## Combine A, B and C (10 x 14 inches, 300 dpi)
place <- function(file, left, top, w, h)
  grid.raster(png::readPNG(f(file)), x = unit(left, "in"), y = unit(top, "in"),
              width = unit(w, "in"), height = unit(h, "in"), just = c("left", "top"))
draw_fig7 <- function() {
  grid.newpage()
  place("Fig7A_UMAP.png",     0,   14,  4.8, 5.5)
  place("Fig7B_dotplot.png",  4.8, 14,  5.2, 5.5)
  place("Fig7C_patients.png", 0,   8.5, 10,  8.5)
  grid.text(c("A","B","C"), x = unit(c(0.08, 4.88, 0.08), "in"),
            y = unit(c(13.92, 13.92, 8.45), "in"), just = c("left","top"),
            gp = gpar(fontsize = 16, fontface = "bold"))
}
png(f("Figure7_scRNA.png"), width = 10, height = 14, units = "in", res = 300, bg = "white")
draw_fig7(); invisible(dev.off())
pdf(f("Figure7_scRNA.pdf"), width = 10, height = 14); draw_fig7(); invisible(dev.off())
cat("[SAVED] Figure7_scRNA (png + pdf)\n")

# --- 15. Patient-mixing UMAPs (before and after Harmony, final object) --------
pcol <- setNames(c("#E69F00","#56B4E9","#009E73","#0072B2","#CC79A7"), paste0("P", 1:5))

make_panel <- function(rds, n_expected, title, file) {
  obj <- readRDS(rds)
  stopifnot(ncol(obj) == n_expected)
  d <- as.data.frame(Embeddings(obj, "umap")); names(d) <- c("x","y")
  d$patient <- factor(unname(pid[as.character(obj$sample)]), names(pcol))
  stopifnot(!anyNA(d$patient))
  d <- d[sample(nrow(d)), ]                 # random order so no patient is on top
  p <- ggplot(d, aes(x, y, colour = patient)) +
    geom_point(size = 0.08) +
    scale_colour_manual(values = pcol, name = NULL) +
    guides(colour = guide_legend(override.aes = list(size = 2.5), nrow = 1)) +
    labs(title = title, subtitle = paste(format(n_expected, big.mark = ","), "cells"),
         x = "UMAP 1", y = "UMAP 2") +
    theme_classic(base_size = 9) + theme(legend.position = "bottom")
  save_plot(p, file, 3.4, 3.9)
  rm(obj); invisible(gc())
}

make_panel("results/ec5_umap.rds",      29521, "Before Harmony",          "S1A.png")
make_panel("results/ec5_harmony.rds",   29521, "After Harmony",           "S1B.png")
make_panel("results/ec5_annotated.rds", 26955, "Final, doublets removed", "S1C.png")

draw_S1 <- function() {
  grid.newpage()
  for (k in 1:3)
    grid.raster(readPNG(file.path(out, paste0("S1", c("A","B","C")[k], ".png"))),
                x = unit((k - 1) * 3.4, "in"), y = unit(0, "in"),
                width = unit(3.4, "in"), height = unit(3.9, "in"), just = c("left","bottom"))
  grid.text(c("A","B","C"), x = unit(c(0.04, 3.44, 6.84), "in"), y = unit(3.86, "in"),
            just = c("left","top"), gp = gpar(fontsize = 13, fontface = "bold"))
}
png(file.path(out, "FigureS1_patient_mixing.png"), width = 10.2, height = 3.9,
    units = "in", res = 300, bg = "white"); draw_S1(); invisible(dev.off())
pdf(file.path(out, "FigureS1_patient_mixing.pdf"), width = 10.2, height = 3.9)
draw_S1(); invisible(dev.off())
cat("[SAVED] FigureS1_patient_mixing (png + pdf)\n")

writeLines(capture.output(sessionInfo()), "results1/sessionInfo_06_scRNA.txt")
cat("\nscRNA SCRIPT DONE\n")
