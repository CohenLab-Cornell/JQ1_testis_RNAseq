#!/usr/bin/env Rscript
# ============================================================
# Title: Pseudotime Inference using Slingshot
# Author: Stephanie Tanis
# Affiliation: Cornell University
# R version: 4.4.2
# Seurat version: 4.4.0
# ============================================================
# Description:
#   Computes pseudotime trajectories on the germ cell subset
#   of the JQ1 testis single-cell dataset using Slingshot.
#   Adds pseudotime metadata to Seurat, saves processed objects,
#   and exports metadata for downstream figure generation.
# ============================================================

suppressPackageStartupMessages({
  library(Seurat)
  library(SingleCellExperiment)
  library(slingshot)
  library(viridis)
  library(ggplot2)
  library(dplyr)
  library(zoo)
  library(patchwork)
  library(readr)
})
source("analysis/plotting_theme.R")

# ---- Ensure output directories ----
if (!dir.exists("/location/of/files/results/pseudotime")) dir.create("results/pseudotime", recursive = TRUE)
if (!dir.exists("/location/of/files/results/figures")) dir.create("figures", recursive = TRUE)


# ---- Helper Function convert v5 mult-layer assay to SCE ----

make_SCE_ready <- function(seurat_obj, assay = "RNA") {
  if (!requireNamespace("SingleCellExperiment", quietly = TRUE)) {
    stop("Please install SingleCellExperiment first.")
  }
  
  DefaultAssay(seurat_obj) <- assay
  layer_names <- Layers(seurat_obj[[assay]])
  
  # Identify count and data layers
  counts_layers <- grep("^counts", layer_names, value = TRUE)
  data_layers   <- grep("^data",   layer_names, value = TRUE)
  
  # --- Helper to bind sparse matrices safely by gene
  safe_cbind <- function(mats) {
    all_genes <- Reduce(union, lapply(mats, rownames))
    mats_aligned <- lapply(mats, function(x) {
      x2 <- x[match(all_genes, rownames(x)), , drop = FALSE]
      x2[is.na(x2)] <- 0
      rownames(x2) <- all_genes
      x2
    })
    do.call(cbind, mats_aligned)
  }
  
  # --- Collapse all per-sample layers into one unified counts/data
  if (length(counts_layers) > 1) {
    message("[INFO] Collapsing ", length(counts_layers), " counts layers → one matrix")
    merged_counts <- safe_cbind(lapply(counts_layers, \(l) GetAssayData(seurat_obj, layer = l)))
  } else {
    merged_counts <- GetAssayData(seurat_obj, layer = counts_layers)
  }
  
  if (length(data_layers) > 1) {
    message("[INFO] Collapsing ", length(data_layers), " data layers → one matrix")
    merged_data <- safe_cbind(lapply(data_layers, \(l) GetAssayData(seurat_obj, layer = l)))
  } else {
    merged_data <- GetAssayData(seurat_obj, layer = data_layers)
  }
  
  # --- Ensure identical gene × cell structure
  common_genes <- intersect(rownames(merged_counts), rownames(merged_data))
  merged_counts <- merged_counts[common_genes, , drop = FALSE]
  merged_data   <- merged_data[common_genes, , drop = FALSE]
  
  # --- Build new single-layer assay
  clean_assay <- CreateAssayObject(counts = merged_counts)
  clean_assay@data <- merged_data
  
  tmp_obj <- seurat_obj
  tmp_obj[[assay]] <- clean_assay
  DefaultAssay(tmp_obj) <- assay
  
  # --- Convert to SCE
  message("[INFO] Converting unified Seurat object → SingleCellExperiment")
  tmp_assay <- as(tmp_obj[[assay]], "Assay")
  tmp_obj[[assay]] <- tmp_assay
  sce <- as.SingleCellExperiment(tmp_obj)
  
  # --- Ensure logcounts available
  if (!"logcounts" %in% assayNames(sce)) {
    assay(sce, "logcounts") <- assay(sce, "data")
  }
  
  message("[DONE] SingleCellExperiment ready with assays: ", paste(assayNames(sce), collapse = ", "))
  return(sce)
}


# ============================================================
# 1. Load germ cell subset
# ============================================================
# 0) Make sure both objects contain the same germ cells (by barcode)
cells_germ <- intersect(Cells(JQ1_UMAP), Cells(JQ1_merged_all))
germ_cells <- WhichCells(JQ1_UMAP, expression = celltype_major == "Germ Cell")
JQ1_UMAP_germ <- subset(JQ1_UMAP, cells = germ_cells)
JQ1_raw_germ  <- subset(JQ1_merged_all, cells = germ_cells) # raw/lognorm, for Slingshot

# 1) Ensure metadata you need (celltype_refined, condition) exists on the raw object
md_cols <- c("celltype_refined","condition")
JQ1_raw_germ@meta.data[ , md_cols] <- JQ1_UMAP_germ@meta.data[Cells(JQ1_raw_germ), md_cols, drop=FALSE]

# 2) Build PCA on the **raw** germ object (or reuse existing PCs if present)
DefaultAssay(JQ1_raw_germ) <- "RNA"
if (!"pca" %in% Reductions(JQ1_raw_germ)) {
  JQ1_raw_germ <- FindVariableFeatures(JQ1_raw_germ)
  JQ1_raw_germ <- ScaleData(JQ1_raw_germ, verbose = FALSE)
  JQ1_raw_germ <- RunPCA(JQ1_raw_germ, npcs = 30, verbose = FALSE)
}

# 3) Convert to SCE and run Slingshot on **PCA** (unregressed)
sce <- make_SCE_ready(JQ1_raw_germ)                                        # your helper
reducedDims(sce)$PCA <- Embeddings(JQ1_raw_germ, "pca")[, 1:30]
sce <- slingshot(
  sce,
  clusterLabels = sce$celltype_refined,
  reducedDim    = "PCA",
  start.clus    = "Spermatogonia",
  end.clus      = "Spermatozoa",
  trace         = TRUE
)

# 4) Bring pseudotime back to BOTH objects (same cells, so 1:1 by name)
pt <- slingPseudotime(sce, na = FALSE)[, 1]              # choose lineage 1 (or combine)
JQ1_raw_germ$pseudotime  <- pt[Cells(JQ1_raw_germ)]
JQ1_UMAP_germ$pseudotime <- pt[Cells(JQ1_UMAP_germ)]

# 5) Visualize on the **regressed** UMAP for clarity
FeaturePlot(JQ1_UMAP_germ, features = "pseudotime", reduction = "umap",
            cols = viridis::viridis(50), pt.size = 0.4) + NoAxes()

# 6) Transcript diversity vs pseudotime (use raw object for the y-axis)
library(ggplot2)
ggplot(JQ1_raw_germ@meta.data, aes(pseudotime, nFeature_RNA)) +
  geom_point(alpha = 0.15, size = 0.3) +
  geom_smooth(method = "loess", se = FALSE) +
  labs(x = "Pseudotime (Slingshot on PCA, raw)", y = "Transcript diversity (nFeature_RNA)")

# 7) Cell density along pseudotime by condition (binning)
JQ1_raw_germ$pseudo_bin <- cut(JQ1_raw_germ$pseudotime, breaks = 50)
library(dplyr)
df <- JQ1_raw_germ@meta.data |>
  group_by(condition, pseudo_bin) |>
  summarise(n = n(), .groups = "drop") |>
  group_by(condition) |>
  mutate(freq = n / sum(n),
         bin_id = as.numeric(pseudo_bin))
ggplot(df, aes(bin_id, freq, color = condition)) +
  geom_line(size = 1) +
  labs(x = "Pseudotime (binned)", y = "Fraction of cells")


# ============================================================
# 5. Feature expression trends across pseudotime
# ============================================================
genes_to_plot <- c("Stra8", "Brdt")
expr_data <- as.data.frame(t(as.matrix(GetAssayData(JQ1_germ, slot = "data")[genes_to_plot, ])))
expr_data$pseudotime <- JQ1_germ$pseudotime

# Smooth expression using rolling mean
window_size <- 300
expr_data <- expr_data %>%
  arrange(desc(pseudotime)) %>%
  mutate(
    Stra8_smoothed = rollmean(Stra8, k = window_size, fill = NA, align = "center"),
    Brdt_smoothed = rollmean(Brdt, k = window_size, fill = NA, align = "center")
  )

pdf("figures/Supp_Fig_Pseudotime_Expression.pdf", width = 8, height = 6)
p_stra8 <- ggplot(expr_data, aes(x = pseudotime, y = Stra8_smoothed)) +
  geom_line(color = "#00B0BE", size = 1.2) +
  scale_x_reverse() +
  labs(x = "Pseudotime (reverse)", y = "Smoothed Expression", title = "Stra8") +
  theme_classic(base_size = 14)

p_brdt <- ggplot(expr_data, aes(x = pseudotime, y = Brdt_smoothed)) +
  geom_line(color = "#F45F74", size = 1.2) +
  scale_x_reverse() +
  labs(x = "Pseudotime (reverse)", y = "Smoothed Expression", title = "Brdt") +
  theme_classic(base_size = 14)

(p_stra8 | p_brdt) + plot_annotation(title = "Expression Trends Across Pseudotime")
dev.off()
message("[SAVE] Supplementary expression trends saved.")

# ============================================================
# 6. QC Visualization – Transcript diversity vs pseudotime
# ============================================================
meta_df <- JQ1_germ@meta.data %>%
  select(orig.ident, condition, pseudotime, nFeature_RNA)

sliding_avg <- meta_df %>%
  group_by(condition) %>%
  arrange(desc(pseudotime)) %>%
  mutate(sliding_avg = rollmean(nFeature_RNA, k = 500, fill = NA, align = "center"))

pdf("figures/Supp_Fig_Pseudotime_TranscriptDiversity.pdf", width = 8, height = 6)
ggplot(sliding_avg, aes(x = pseudotime, y = sliding_avg, color = condition)) +
  geom_line(size = 1) +
  scale_x_reverse() +
  scale_color_manual(values = condition_colors) +
  labs(x = "Pseudotime", y = "Smoothed Transcript Diversity (nFeature_RNA)") +
  theme_classic(base_size = 14)
dev.off()
message("[SAVE] Supplementary transcript diversity vs pseudotime plot saved.")

# ============================================================
# End of script
# ============================================================
message("[DONE] Pseudotime inference, visualization, and metadata export complete.")
