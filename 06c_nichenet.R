# ==============================================================================
# 06c_nichenet.R
# Purpose: NicheNet ligand-activity analysis. Which Fibroblast/stromal and Myeloid
#          ligands could drive the terminal-exhausted T-cell programme in T/NK
#          cells? Run in each patient, with and without the two stress clusters.
#
# Input:   results/ec5_annotated.rds   (from 06_scRNA.R)
#          science.abe6474_tables_s1_to_s4.zip   (Zheng et al., Science 2021;
#          downloaded manually, supplementary Tables S1-S4)
# Output:  nichenet/reference/  NicheNet v2 reference files (Zenodo 7074291)
#          nichenet/zheng2021/  Table S3 extracted from the zip
#          nichenet/zheng_terminalTex_112genes.csv
#          nichenet/results/    all result tables
# ==============================================================================

# --- 1. Setup -----------------------------------------------------------------
setwd("E:/TCGA_UCEC_Project")
options(timeout = 3600)

for (p in c("remotes", "readxl", "Matrix"))
  if (!requireNamespace(p, quietly = TRUE)) install.packages(p)
if (!requireNamespace("nichenetr", quietly = TRUE))
  remotes::install_github("saeyslab/nichenetr", upgrade = "never")

suppressPackageStartupMessages({
  library(nichenetr); library(SeuratObject); library(Matrix)
})
cat("nichenetr version:", as.character(packageVersion("nichenetr")), "\n")

out <- "nichenet/results"
dir.create(out, recursive = TRUE, showWarnings = FALSE)

sig9 <- c("TIMP3","PTGIS","IHH","PPP1R16B","CTSW","ZNF683","DIO2","SPN","GZMK")

# --- 2. NicheNet human reference files (Zenodo 7074291) -----------------------
ref_dir   <- "nichenet/reference"
ref_files <- c("ligand_target_matrix_nsga2r_final.rds",
               "lr_network_human_21122021.rds",
               "weighted_networks_nsga2r_final.rds")
ref_md5   <- c("b09606b04b2d4490418d9028c0e58b9f",
               "2a155f81e9ffffd5d5e709fe66bcc465",
               "80014dee22df42e98d1c608731c685b5")
dir.create(ref_dir, showWarnings = FALSE, recursive = TRUE)

for (f in ref_files) {
  dest <- file.path(ref_dir, f)
  if (!file.exists(dest)) {
    tmp <- paste0(dest, ".part")
    status <- download.file(paste0("https://zenodo.org/record/7074291/files/", f),
                            tmp, mode = "wb")
    stopifnot(status == 0, file.rename(tmp, dest))
  }
  cat(f, "| size MB:", round(file.size(dest) / 1e6, 1),
      "| MD5:", unname(tools::md5sum(dest)), "\n")
}
ref <- file.path(ref_dir, ref_files)
stopifnot(identical(unname(tools::md5sum(ref)), ref_md5))

# --- 3. Target gene set: terminal-Tex programme (Zheng et al. 2021, Table S3) -
# CD8.c12 (terminal Tex), comb.ES > 0.15, comb.padj < 0.01,
# significant in > 80% of cancer types
zipfile <- "science.abe6474_tables_s1_to_s4.zip"
stopifnot(file.exists(zipfile),
          unname(tools::md5sum(zipfile)) == "18ef2af1f3aa36556c2a009f373c2e06")

dir.create("nichenet/zheng2021", recursive = TRUE, showWarnings = FALSE)
unzip(zipfile, files = "science.abe6474_table_s3.xlsx", exdir = "nichenet/zheng2021")

# Row 1 is a group header, so it is skipped
s3 <- as.data.frame(readxl::read_excel(
  "nichenet/zheng2021/science.abe6474_table_s3.xlsx",
  sheet = "CD8", skip = 1, guess_max = 100000))

step1 <- s3[which(s3$cluster.name == "CD8.c12(terminal Tex)"), ]
step2 <- step1[which(as.numeric(step1$comb.ES) > 0.15 &
                       as.numeric(step1$comb.padj) < 0.01), ]
step3 <- step2[which(as.numeric(step2$sig.freq) > 0.8), ]
step3 <- step3[order(-as.numeric(step3$comb.ES)), ]

cat("Zheng gene filter | cluster:", nrow(step1), "| ES/padj:", nrow(step2),
    "| >80% cancer types:", nrow(step3), "\n")
stopifnot(nrow(step1) == 1261, nrow(step2) == 1261,
          nrow(step3) == 112, !anyDuplicated(step3$geneSymbol))
cat("Overlap with the nine signature genes:",
    length(intersect(step3$geneSymbol, sig9)), "\n")

write.csv(step3[, c("geneSymbol","cluster.name","comb.ES","comb.padj",
                    "sig.N","sig.freq","total.N")],
          "nichenet/zheng_terminalTex_112genes.csv", row.names = FALSE)

# --- 4. Reference networks (one gene-symbol version throughout) ---------------
conv <- function(x) unname(as.character(
  convert_alias_to_symbols(x, organism = "human", verbose = FALSE)))

ltm <- readRDS(ref[1])
rownames(ltm) <- conv(rownames(ltm))
colnames(ltm) <- conv(colnames(ltm))
cat("Duplicate targets/ligands after conversion:",
    sum(duplicated(rownames(ltm))), sum(duplicated(colnames(ltm))), "\n")
ltm <- ltm[!duplicated(rownames(ltm)), !duplicated(colnames(ltm))]

lr <- as.data.frame(readRDS(ref[2]))
lr <- unique(data.frame(from = conv(lr$from), to = conv(lr$to)))

w <- as.data.frame(readRDS(ref[3])$lr_sig)
w <- aggregate(weight ~ from + to,
               data.frame(from = conv(w$from), to = conv(w$to), weight = w$weight), max)

g112 <- read.csv("nichenet/zheng_terminalTex_112genes.csv")$geneSymbol
gmap <- data.frame(original = g112, current = conv(g112))
gmap$in_model <- gmap$current %in% rownames(ltm)
stopifnot(nrow(gmap) == 112)
write.csv(gmap, file.path(out, "target_gene_mapping.csv"), row.names = FALSE)
cat("Targets renamed:", sum(gmap$original != gmap$current),
    "| unique in model:", length(unique(gmap$current[gmap$in_model])),
    "\nNot in model:", paste(gmap$original[!gmap$in_model], collapse = ", "), "\n")
geneset_all <- unique(gmap$current[gmap$in_model])

# --- 5. Single-cell data ------------------------------------------------------
obj <- readRDS("results/ec5_annotated.rds")
counts <- LayerData(obj, assay = "RNA", layer = "counts")
md <- obj@meta.data[colnames(counts), ]
md$cell <- colnames(counts)
for (v in c("sample", "cell_type", "major_group")) md[[v]] <- as.character(md[[v]])
sym <- conv(rownames(counts))
samples <- sort(unique(md$sample))

senders  <- c("Fibroblast/stromal", "Myeloid")
receiver <- "T/NK"
stress   <- c("Stromal-like (stress signature)", "T cell-like (stress signature)")
stopifnot(ncol(counts) == 26955, length(samples) == 5,
          all(c(senders, receiver) %in% md$major_group),
          all(stress %in% md$cell_type))
cat("\nStress clusters by group:\n")
print(table(md$cell_type[md$cell_type %in% stress],
            md$major_group[md$cell_type %in% stress]))

# Expressed = detected in at least 10% of cells
expressed <- function(cells) {
  frac <- Matrix::rowSums(counts[, cells, drop = FALSE] > 0) / length(cells)
  unique(sym[frac >= 0.10])
}

# --- 6. Ligand activity, per patient ------------------------------------------
# main      : all cells
# no_stress : the two stress-signature clusters removed
run_one <- function(analysis, meta, s, sender) {
  s_cells <- meta$cell[meta$sample == s & meta$major_group == sender]
  r_cells <- meta$cell[meta$sample == s & meta$major_group == receiver]
  stopifnot(length(s_cells) > 0, length(r_cells) > 0)
  s_gene <- expressed(s_cells)
  r_gene <- expressed(r_cells)
  bg <- intersect(r_gene, rownames(ltm))
  gs <- intersect(geneset_all, bg)
  ok <- lr$from %in% s_gene & lr$to %in% r_gene
  pot <- intersect(unique(lr$from[ok]), colnames(ltm))
  stopifnot(length(gs) > 0, length(gs) < length(bg), length(pot) > 0)
  
  res <- as.data.frame(predict_ligand_activities(
    geneset = gs, background_expressed_genes = bg,
    ligand_target_matrix = ltm, potential_ligands = pot))
  res <- res[order(-res$aupr_corrected, res$test_ligand), ]
  res$rank <- seq_len(nrow(res))
  res$appears <- res$rank <= 30 & !is.na(res$aupr_corrected) &
    res$aupr_corrected > 0
  
  list(res = cbind(analysis = analysis, sample = s, sender = sender, res),
       info = data.frame(analysis, sample = s, sender,
                         sender_cells = length(s_cells), receiver_cells = length(r_cells),
                         background = length(bg), targets = length(gs),
                         ligands_tested = length(pot), ligands_appearing = sum(res$appears),
                         max_aupr_corrected = max(res$aupr_corrected, na.rm = TRUE)))
}

sets <- list(main = md, no_stress = md[!md$cell_type %in% stress, ])
runs <- list()
for (a in names(sets)) for (sn in senders) for (s in samples) {
  cat("Running:", a, sn, s, "\n")
  runs[[length(runs) + 1]] <- run_one(a, sets[[a]], s, sn)
}
all_res <- do.call(rbind, lapply(runs, `[[`, "res"))
info    <- do.call(rbind, lapply(runs, `[[`, "info"))

# --- 7. Repeatability across patients (top 30 in >= 4 of 5) -------------------
key <- interaction(all_res$analysis, all_res$sender,
                   all_res$test_ligand, drop = TRUE)
summ <- do.call(rbind, lapply(split(all_res, key), function(d) data.frame(
  analysis = d$analysis[1], sender = d$sender[1], ligand = d$test_ligand[1],
  patients_tested = nrow(d), patients_appearing = sum(d$appears),
  median_rank = median(d$rank),
  median_aupr_corrected = median(d$aupr_corrected, na.rm = TRUE))))
summ <- summ[order(summ$analysis, summ$sender, -summ$patients_appearing,
                   -summ$median_aupr_corrected), ]
rownames(summ) <- NULL
rep4 <- summ[summ$patients_appearing >= 4, ]

write.csv(all_res, file.path(out, "ligand_activities_all.csv"), row.names = FALSE)
write.csv(info,    file.path(out, "run_info.csv"),              row.names = FALSE)
write.csv(summ,    file.path(out, "ligand_repeatability.csv"),  row.names = FALSE)
write.csv(rep4,    file.path(out, "ligands_repeatable.csv"),    row.names = FALSE)

cat("\n===== RUN INFO =====\n")
print(info, row.names = FALSE, digits = 3)
cat("\n===== REPEATABLE LIGANDS (at least 4 of 5) =====\n")
print(rep4, row.names = FALSE, digits = 3)

# --- 8. Receptors and predicted targets of the repeatable ligands -------------
# Main analysis; receptors and targets expressed in >= 4 of 5 patients
rep_main <- rep4[rep4$analysis == "main", ]
stopifnot(length(geneset_all) == 112,
          sum(rep_main$sender == "Fibroblast/stromal") == 21,
          sum(rep_main$sender == "Myeloid") == 21)
ligands <- sort(unique(rep_main$ligand))

# Genes expressed in T/NK cells of each patient
rgenes <- lapply(samples, function(s) {
  cells <- which(md$sample == s & md$major_group == receiver)
  frac <- Matrix::rowSums(counts[, cells, drop = FALSE] > 0) / length(cells)
  unique(sym[frac >= 0.10])
})
n_expr <- function(g) vapply(g, function(x)
  sum(vapply(rgenes, function(r) x %in% r, logical(1))), integer(1))

# Receptors
rec <- merge(lr[lr$from %in% ligands, ], w, by = c("from", "to"), all.x = TRUE)
names(rec)[1:2] <- c("ligand", "receptor")
rec$patients_expressing <- n_expr(rec$receptor)
rec <- rec[rec$patients_expressing >= 4, ]
rec <- rec[order(rec$ligand, -rec$weight, rec$receptor), ]

# Predicted target genes (NicheNet default: top 250)
tg <- do.call(rbind, lapply(ligands, function(l)
  as.data.frame(get_weighted_ligand_target_links(
    ligand = l, geneset = geneset_all, ligand_target_matrix = ltm, n = 250))))
tg <- tg[!is.na(tg$target), ]
tg$patients_expressing <- n_expr(as.character(tg$target))
tg <- tg[tg$patients_expressing >= 4, ]
tg <- tg[order(tg$ligand, -tg$weight, tg$target), ]

# Summary per ligand
join <- function(x) if (length(x)) paste(x, collapse = ", ") else "none"
tab <- do.call(rbind, lapply(ligands, function(l) data.frame(
  ligand = l,
  sender_list = join(sort(rep_main$sender[rep_main$ligand == l])),
  n_receptors = sum(rec$ligand == l),
  receptors = join(rec$receptor[rec$ligand == l]),
  n_targets = sum(tg$ligand == l),
  top10_targets = join(head(as.character(tg$target[tg$ligand == l]), 10)))))
tcount <- sort(table(as.character(tg$target)), decreasing = TRUE)

write.csv(rec, file.path(out, "ligand_receptor_links.csv"), row.names = FALSE)
write.csv(tg,  file.path(out, "ligand_target_links.csv"),   row.names = FALSE)
write.csv(tab, file.path(out, "ligand_link_summary.csv"),   row.names = FALSE)

cat("\nUnique repeatable ligands:", length(ligands), "\n\n")
for (i in seq_len(nrow(tab))) with(tab[i, ], cat(
  ligand, " [", sender_list, "]",
  "\n  Receptors (", n_receptors, "): ", receptors,
  "\n  Targets (", n_targets, "), top 10: ", top10_targets, "\n", sep = ""))
cat("\nTargets linked to the most ligands:\n")
print(data.frame(target = names(head(tcount, 20)),
                 n_ligands = as.integer(head(tcount, 20))), row.names = FALSE)

cat("\n[CHECK] target genes:", length(geneset_all),
    "| repeatable ligands:", length(ligands), "\n")
writeLines(capture.output(sessionInfo()), file.path(out, "sessionInfo_06c_nichenet.txt"))
cat("\nNICHENET SCRIPT DONE\n")

