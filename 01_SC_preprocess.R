#!/usr/bin/env Rscript
# ============================================================
# Title: SoupX + QC Filtering + DoubletFinder
# Author: Stephanie Tanis
# Affiliation: Cornell University
# R version: 4.4.2
# Seurat version: 4.4.0
# Description: Preprocessing of 10x Genomics scRNA-seq data from 
#              JQ1-treated mouse testis (Recovery sample JQ3WR1).
#              Includes ambient RNA correction (SoupX), quality 
#              control filtering, and doublet removal.
# ============================================================

# ---- Reproducibility Note ----------------------------------------------------
# Tested in R 4.4.2 with Seurat 4.4.0, DoubletFinder (commit 8a3d4d),
# and SoupX 1.6+. For consistent results, run from the repository root
# using `here::here()` to manage paths.

library(future)
#plan(sequential)  # optional: force single-core to avoid serialization
options(future.globals.maxSize = 128 * 1024^3)  # allow up to 128 GB

# ---- Load Packages -----------------------------------------------------------
suppressPackageStartupMessages({
  library(here)            
  library(SoupX)           
  library(readxl)          
  library(Seurat)
  library(biomaRt)         
  library(DoubletFinder)
  library(ggplot2)
  library(rhdf5)
  library(hdf5r)
  library(glmGamPoi)
  library(GenomicFeatures)
  library(rtracklayer)
  library(GenomicRanges)
  library(DropletUtils)
})


# ---- Set Working Directory ---------------------------------------------------
setwd(here::here())

# ---- Define Helper Function: SoupX Ambient RNA Correction --------------------
SoupX.f <- function(raw.matrix, filtered.matrix) {
  # Create SoupChannel object with raw + filtered matrices
  soup.channel <- SoupChannel(raw.matrix, filtered.matrix)
  print(soup.channel)
  
  # Quick clustering using Seurat to identify clusters for SoupX
  seurat_obj <- CreateSeuratObject(counts = filtered.matrix)
  seurat_obj <- SCTransform(seurat_obj, verbose = FALSE)
  seurat_obj <- RunPCA(seurat_obj, verbose = FALSE)
  seurat_obj <- RunUMAP(seurat_obj, dims = 1:30, verbose = FALSE)
  seurat_obj <- FindNeighbors(seurat_obj, dims = 1:30, verbose = FALSE)
  seurat_obj <- FindClusters(seurat_obj, verbose = TRUE)
  
  # Add cluster and UMAP info to SoupX
  meta <- seurat_obj@meta.data
  umap <- seurat_obj@reductions$umap@cell.embeddings
  soup.channel <- setClusters(soup.channel, setNames(meta$seurat_clusters, rownames(meta)))
  soup.channel <- setDR(soup.channel, umap)
  
  # Estimate and adjust for ambient RNA contamination
  soup.channel <- autoEstCont(soup.channel)
  print(head(soup.channel$soupProfile[order(soup.channel$soupProfile$est, decreasing = TRUE), ], n = 20))
  
  adj.matrix <- adjustCounts(soup.channel, roundToInt = TRUE)
  return(adj.matrix)
}

# ---- Load Sample Information -------------------------------------------------
# This script references a metadata file ("sample_info.xlsx") containing
# sample IDs, biological conditions, and sequencing batch information.
# It is not included in the public repository, as the same sample metadata
# are available in the GEO submission.
#
# Expected format:
# | Samples   | Conditions        | Length.of.Treatment   |
# |------------|------------------|---------------|
# | JQ3WT1     | Treatment        | 3   |
# | JQ3WVC-T1  | Vehicle-Treated Control | 3 |
# | JQ3WR1     | Recovery         | 3   |
# | JQ3WVC-R1  | Vehicle-Recovery Control | 3 |
# | JQ3WUC1    | Untreated        | 3   |
#
# Users can provide their own equivalent metadata file or hardcode sample IDs.
df_samples <- readxl::read_excel("data/sample_info.xlsx")
samples     <- df_samples$Samples
conditions  <- df_samples$Conditions
treatment <- df_samples$Length.of.Treatment

# ---- Define Sample ID -------------------------------------------------------
sample_id <- "UC3"  # <<<<<<<<<<<<<< CHANGE THIS ONE LINE for each sample

# ---- Define Paths -----------------------------------------------------------
raw_dir   <- file.path("/local/storage/JQ1/JQ1-CellRanger_Outs-Rd1+2", sample_id, "outs")
soupx_dir <- file.path("/local/storage/JQ1/JQ1-R-Scripts/Manuscript/trial/results/SoupX", sample_id)
qc_dir    <- file.path("/local/storage/JQ1/JQ1-R-Scripts/Manuscript/trial/results/QC", sample_id)
save_dir  <- file.path("/local/storage/JQ1/JQ1-R-Scripts/Manuscript/trial/results/processed", sample_id)

dir.create(soupx_dir, showWarnings = FALSE, recursive = TRUE)
dir.create(qc_dir,    showWarnings = FALSE, recursive = TRUE)
dir.create(save_dir,  showWarnings = FALSE, recursive = TRUE)

# ---- SoupX + QC Filtering ---------------------------------------------------
filtered.matrix <- Read10X_h5(file.path(raw_dir, "filtered_feature_bc_matrix.h5"), use.names = TRUE)
raw.matrix      <- Read10X_h5(file.path(raw_dir, "raw_feature_bc_matrix.h5"), use.names = TRUE)
adj.counts      <- SoupX.f(raw.matrix, filtered.matrix)

DropletUtils:::write10xCounts(soupx_dir, adj.counts, overwrite = TRUE)

data_dir <- soupx_dir
stopifnot(all(c("barcodes.tsv", "genes.tsv", "matrix.mtx") %in% list.files(data_dir)))

# ---- Read and Annotate ------------------------------------------------------
data <- Read10X(data.dir = data_dir)

gtf_path <- "/local/storage/JQ1/JQ1-RNAseq/reference/gencode.vM30.annotation.gtf"
gtf_data <- import(gtf_path)
gtf_genes <- unique(mcols(gtf_data)[mcols(gtf_data)$type == "gene", c("gene_id", "gene_name")])
gtf_genes <- as.data.frame(gtf_genes)
rownames(data) <- gsub("\\..*$", "", rownames(data))
gtf_genes$gene_id <- gsub("\\..*$", "", gtf_genes$gene_id)
matched_names <- gtf_genes$gene_name[match(rownames(data), gtf_genes$gene_id)]
rownames(data) <- ifelse(is.na(matched_names), rownames(data), matched_names)
data <- rowsum(data, group = rownames(data))

# ---- Create Seurat Object ---------------------------------------------------
seurat_obj <- CreateSeuratObject(counts = data)

# ---- QC Metrics -------------------------------------------------------------
seurat_obj[["percent.mt"]] <- PercentageFeatureSet(seurat_obj, pattern = "^mt-")
message("[QC] Number of cells before filtering: ", ncol(seurat_obj))

# ---- Save QC PDFs: Pre-filtering --------------------------------------------
pdf(file.path(qc_dir, paste0("VlnPlot_nFeatureRNA_", sample_id, "_preFilter.pdf")), w=6, h=6)
VlnPlot(seurat_obj, features = "nFeature_RNA", ncol = 1, pt.size = 0)
dev.off()

pdf(file.path(qc_dir, paste0("VlnPlot_nCountRNA_", sample_id, "_preFilter.pdf")), w=6, h=6)
VlnPlot(seurat_obj, features = "nCount_RNA", ncol = 1, pt.size = 0)
dev.off()

pdf(file.path(qc_dir, paste0("VlnPlot_percent.mt_", sample_id, "_preFilter.pdf")), w=6, h=6)
VlnPlot(seurat_obj, features = "percent.mt", ncol = 1, pt.size = 0)
dev.off()

# ---- Filter Low-Quality Cells -----------------------------------------------
seurat_obj <- subset(seurat_obj, subset = nFeature_RNA > 500 & nFeature_RNA < 9000 &
                       nCount_RNA > 1000 & percent.mt < 30)
message("[QC] Number of cells after filtering: ", ncol(seurat_obj))

# ---- Save QC PDFs: Post-filtering -------------------------------------------
pdf(file.path(qc_dir, paste0("VlnPlot_nFeatureRNA_", sample_id, "_filtered.pdf")), w=6, h=6)
VlnPlot(seurat_obj, features = "nFeature_RNA", ncol = 1, pt.size = 0)
dev.off()

pdf(file.path(qc_dir, paste0("VlnPlot_nCountRNA_", sample_id, "_filtered.pdf")), w=6, h=6)
VlnPlot(seurat_obj, features = "nCount_RNA", ncol = 1, pt.size = 0)
dev.off()

pdf(file.path(qc_dir, paste0("VlnPlot_percent.mt_", sample_id, "_filtered.pdf")), w=6, h=6)
VlnPlot(seurat_obj, features = "percent.mt", ncol = 1, pt.size = 0)
dev.off()

# ---- Manual DoubletFinder computation (corrected) ---------------------------
set.seed(1234)
optimal.pk <- 0.01  # or 0.02 if 0.01 gives very small k
pN <- 0.25

message("[DF] Creating artificial doublets...")
real.cells <- colnames(seurat_obj)
n_real <- length(real.cells)
n_doublets <- round(n_real / (1 - pN) - n_real)

counts <- GetAssayData(seurat_obj, assay = "RNA", slot = "counts")
real.cells1 <- sample(real.cells, n_doublets, replace = TRUE)
real.cells2 <- sample(real.cells, n_doublets, replace = TRUE)
doublets <- (counts[, real.cells1] + counts[, real.cells2]) / 2
colnames(doublets) <- paste0("doublet_", seq_len(n_doublets))

# Combine real + artificial
data_wdoublets <- cbind(counts, doublets)

# Build temporary Seurat object
seu_wdoublets <- CreateSeuratObject(counts = data_wdoublets)
seu_wdoublets <- NormalizeData(seu_wdoublets)
seu_wdoublets <- FindVariableFeatures(seu_wdoublets, selection.method = "vst", nfeatures = 2000)
seu_wdoublets <- ScaleData(seu_wdoublets)
seu_wdoublets <- RunPCA(seu_wdoublets, npcs = 20, verbose = FALSE)

# Extract PCA embeddings
pca.coord <- seu_wdoublets@reductions$pca@cell.embeddings[, 1:20]
if (nrow(pca.coord) < ncol(pca.coord)) pca.coord <- t(pca.coord)

message("[DF] Computing distance matrix...")
library(fields)
dist.mat <- fields::rdist(pca.coord)
nCells <- nrow(pca.coord)
k <- round(nCells * optimal.pk)
message("[DF] Using k = ", k, " nearest neighbors.")

n_real.cells <- n_real
pANN <- numeric(n_real.cells)
for (i in seq_len(n_real.cells)) {
  neighbors <- order(dist.mat[, i])[2:(k + 1)]
  pANN[i] <- sum(neighbors > n_real.cells) / k
}

# Classify doublets
nExp <- nExp_poi.adj
classifications <- rep("Singlet", n_real.cells)
classifications[order(pANN, decreasing = TRUE)[1:nExp]] <- "Doublet"

# ---- Add results to metadata -----------------------------------------------
seurat_obj@meta.data$pANN_0.25_0.01_527 <- pANN
seurat_obj@meta.data$doublet_finder <- classifications

# ---- Filter singlets -------------------------------------------------------
seurat_obj <- subset(seurat_obj, doublet_finder == "Singlet")
message("[QC] Number of cells after doublet removal: ", ncol(seurat_obj))


# ---- Annotate and Save ------------------------------------------------------
seurat_obj[["condition"]]  <- "Untreated" # <<<<<<<<<<<<<< CHANGE THIS ONE LINE for each sample
seurat_obj[["orig.ident"]] <- sample_id

save(seurat_obj, file = file.path(save_dir, paste0(sample_id, "_postQC.Rda")))
message("[INFO] Script completed successfully. Output saved to: ",
        file.path(save_dir, paste0(sample_id, "_postQC.Rda")))


# ============================================================
# Scaling, Merging, and Batch Evaluation
# ============================================================
# Each library (n = 15; 5 conditions × 3 replicates) was processed independently
# and saved as: results/processed/<sampleID>_postQC.Rda
#
# The following steps merge all preprocessed libraries, perform normalization,
# dimensional reduction, and clustering, and evaluate whether integration
# is necessary. These analyses informed the decision to retain merging
# without integration as the final preprocessing strategy.
# ============================================================

suppressPackageStartupMessages({
  library(Seurat)
  library(viridis)
  library(ggplot2)
  library(patchwork)
})
source("analysis/plotting_theme.R")

# ---- Merge all processed libraries ----
rda_files <- list.files(
  "/local/storage/JQ1/JQ1-R-Scripts/Manuscript/trial/results/processed/",
  pattern = "\\.Rda$", recursive = TRUE, full.names = TRUE
)

# Load each .Rda file and extract its Seurat object
seurat_list <- lapply(rda_files, function(f) {
  e <- new.env()
  load(f, envir = e)
  obj_name <- ls(e)[1]             # assumes one object per file
  get(obj_name, envir = e)
})

names(seurat_list) <- basename(dirname(rda_files))
sapply(seurat_list, class)

JQ1_merged_all <- merge(
  x = seurat_list[[1]],
  y = seurat_list[-1],
  add.cell.ids = names(seurat_list)
)

message("[MERGE] Combined object contains ", ncol(JQ1_merged_all), " cells across ",
        length(seurat_list), " libraries.")

# ============================================================
# Normalization and dimensional reduction
# ============================================================

# ---- 1. Normalize and find variable features ----
JQ1_merged_all <- NormalizeData(JQ1_merged_all)
JQ1_merged_all <- FindVariableFeatures(JQ1_merged_all)

# ---- 2. Save a clean copy for downstream analyses ----
# This version has raw counts + log-normalized data, unregressed
saveRDS(JQ1_merged_all,
        "/local/storage/JQ1/JQ1-R-Scripts/Manuscript/trial/results/processed/JQ1_merged_rawNormalized.rds")
message("[SAVE] Saved raw-normalized (unscaled) object for downstream use.")

# ============================================================
# Visualization version with regression on nFeature_RNA
# ============================================================
JQ1_UMAP <- JQ1_merged_all

# ---- 3. Scale with regression ----
JQ1_UMAP <- ScaleData(
  JQ1_UMAP,
  vars.to.regress = "nFeature_RNA",
  features = VariableFeatures(JQ1_UMAP),  # instead of all genes
  do.scale = TRUE,
  do.center = TRUE,
  verbose = TRUE,
  assay = "RNA"
)

# ---- 4. Dimensional reduction ----
JQ1_UMAP <- RunPCA(JQ1_UMAP, npcs = 20, verbose = FALSE)
JQ1_UMAP <- RunUMAP(
  JQ1_UMAP,
  reduction = "pca", dims = 1:20,
  n.neighbors = 75,
  min.dist   = 0.4,
  spread     = 1.5,
  metric     = "cosine",
  n.threads  = 16,
  verbose    = TRUE
)

JQ1_UMAP <- FindNeighbors(JQ1_UMAP, dims = 1:20)
JQ1_UMAP <- FindClusters(JQ1_UMAP, resolution = 2.0)
JQ1_UMAP$RNA_res.2.0 <- Idents(JQ1_UMAP)

# ============================================================
# Annotate experimental conditions (shared metadata)
# ============================================================
condition_mapping <- c(
  "UC1" = "Untreated", "UC2" = "Untreated", "UC3" = "Untreated",
  "JQ3WT1" = "Treatment", "JQ3WT2" = "Treatment", "JQ3WT3" = "Treatment",
  "JQ3WTC1" = "Vehicle-Treated", "JQ3WTC2" = "Vehicle-Treated", "JQ3WTC3" = "Vehicle-Treated",
  "JQ3WR1" = "Recovery", "JQ3WR2" = "Recovery", "JQ3WR3" = "Recovery",
  "JQ3WRC1" = "Vehicle-Recovery", "JQ3WRC2" = "Vehicle-Recovery", "JQ3WRC3" = "Vehicle-Recovery"
)

condition_vec <- condition_mapping[as.character(JQ1_UMAP$orig.ident)]
stopifnot(length(condition_vec) == ncol(JQ1_UMAP))
stopifnot(!any(is.na(condition_vec)))

JQ1_UMAP$condition <- factor(
  condition_vec,
  levels = c("Treatment", "Vehicle-Treated", "Recovery", "Vehicle-Recovery", "Untreated")
)

# ---- 5. Save visualization-ready object ----
saveRDS(JQ1_UMAP,
        "/local/storage/JQ1/JQ1-R-Scripts/Manuscript/trial/results/processed/JQ1_UMAP_regressed.rds")
message("[SAVE] Saved UMAP visualization object with nFeature_RNA regression.")

# ---- 6. Quick diagnostic plots ----
FeaturePlot(
  JQ1_UMAP,
  features = c("Sycp3"),
  reduction = "umap",
  order = TRUE, combine = TRUE
)

# ============================================================
# Supplementary Analysis: Pre-integration UMAP Evaluation
# ============================================================
# Purpose:
#   Visualize merged single-cell libraries before integration to assess
#   potential batch effects. Merging alone revealed minimal inter-library
#   structure, supporting the decision to skip integration.
#
# ============================================================

# (A) Combined UMAP colored by condition
pdf("figures/Supp_Fig_PreIntegration_UMAP_Condition.pdf", width = 10, height = 8)
DimPlot(
  JQ1_UMAP,
  reduction = "umap",
  group.by = "condition",
  cols = condition_colors,
  label = FALSE,
  raster = FALSE
) +
  ggtitle("Pre-integration UMAP: Minimal Batch Effects Across Conditions") +
  NoAxes()
dev.off()

# (B) Split view by condition
pdf("figures/Supp_Fig_PreIntegration_UMAP_Split.pdf", width = 14, height = 6)
DimPlot(
  JQ1_UMAP,
  reduction = "umap",
  group.by = "condition",
  split.by = "condition",
  cols = condition_colors,
  label = FALSE,
  raster = FALSE
) +
  ggtitle("Pre-integration UMAP Split by Condition") +
  NoAxes()
dev.off()

message("[DONE] Generated pre-integration UMAPs for supplementary figure.")

# ============================================================
# Summary of Preprocessing Decisions
# ============================================================
# Integration was evaluated but not applied.
# PCA and UMAP visualizations indicated minimal batch effects between libraries,
# while integration reduced biologically meaningful stage-specific variance.
# Merging was therefore retained as the final preprocessing strategy
# to preserve spermatogenic recovery trajectories across treatment
# and control conditions.
#
# (See Supplementary Figure X for merged vs. integrated comparison.)
# ============================================================
# End of script
# ============================================================
