#!/usr/bin/env Rscript
# ============================================================
# Title: Figure 1F–H – UMAPs of JQ1-treated and control testes
# Author: Stephanie Tanis
# Affiliation: Cornell University
# R version: 4.2.3–4.5.1
# Seurat version: 4.4.0
# Description:
#   Generates UMAP visualizations for the annotated JQ1 single-cell dataset:
#   (F) major cell types,
#   (G) Treatment cells highlighted,
#   (H) Recovery cells highlighted.
# ============================================================

# ---- Load libraries and plotting theme ----
suppressPackageStartupMessages({
  library(Seurat)
  library(ggplot2)
  library(patchwork)
})
source("analysis/plotting_theme.R")

# ---- Ensure output directory exists ----
if (!dir.exists("figures")) dir.create("figures", recursive = TRUE)

# ---- Load annotated Seurat object ----
merged_path <- "results/processed/JQ1_merged_annotated.rds"
JQ1_merged_all <- readRDS(merged_path)
message("[LOAD] Annotated merged object: ", ncol(JQ1_merged_all), " cells.")

# ============================================================
# Figure 1F – UMAP colored by annotated cell type
# ============================================================
JQ1_UMAP@reductions$umap@cell.embeddings[,2] <-
  -JQ1_UMAP@reductions$umap@cell.embeddings[,2]

pdf("/local/storage/JQ1/JQ1-R-Scripts/Manuscript/trial/results/figures/Fig1F_UMAP_CellTypes.pdf", width = 8, height = 10)
DimPlot(
  JQ1_UMAP,
  reduction = "umap",
  group.by = "celltype_refined",
  cols = celltype_colors,
  label = FALSE,
  repel = TRUE,
  raster = FALSE
) +
  NoAxes() +
  ggtitle("") +
  theme(
    plot.title = element_text(size = 18, face = "bold", hjust = 0.5),
    legend.text = element_text(size = 14)
  )
dev.off()
message("[Fig 1F] UMAP by cell type saved.")

# ============================================================
# Figure 1G – Highlight: Treatment cells
# ============================================================
treat_cells <- WhichCells(JQ1_merged_all, expression = condition == "Treatment")

# Reorder: non-highlight cells first, highlighted last
all_cells <- colnames(JQ1_UMAP)
highlight_last <- c(setdiff(all_cells, treat_cells), treat_cells)

p_treat <- DimPlot(
  JQ1_UMAP,
  reduction = "umap",
  cells = highlight_last,                           # ← custom draw order
  cells.highlight = list(Treatment = treat_cells),
  cols.highlight = condition_colors[["Treatment"]],
  cols = "lightgrey",
  pt.size = 0.6,
  raster = FALSE,
  order = TRUE                                      # ensures overlap respected
) +
  ggtitle("") +
  NoAxes() +
  NoLegend() +
  theme(plot.title = element_text(size = 18, face = "bold", hjust = 0.5))

pdf("/location/of/files/results/figures/Fig1G_UMAP_TreatmentHighlight.pdf",
    width = 6, height = 10)
p_treat
dev.off()

message("[Fig 1G] Treatment highlight saved.")

# ============================================================
# Figure 1H – Highlight Recovery Cells
# ============================================================

# Identify recovery cells
recovery_cells <- WhichCells(JQ1_merged_all, expression = condition == "Recovery")

# Reorder: non-highlight cells first, highlighted last
all_cells <- colnames(JQ1_UMAP)
highlight_last <- c(setdiff(all_cells, recovery_cells), recovery_cells)

# Generate plot
p_recovery <- DimPlot(
  JQ1_UMAP,
  reduction = "umap",
  cells = highlight_last,                            
  cells.highlight = list(Recovery = recovery_cells),
  cols.highlight = condition_colors[["Recovery"]],
  cols = "lightgrey",
  pt.size = 0.6,
  raster = FALSE,
  order = TRUE                                       
) +
  ggtitle("") +
  NoAxes() +
  NoLegend() +
  theme(
    plot.title = element_text(size = 18, face = "bold", hjust = 0.5)
  )

pdf("/location/of/files/results/figures/Fig1H_UMAP_RecoveryHighlight.pdf",
    width = 6, height = 10)
p_recovery
dev.off()

message("[Fig 1H] Recovery highlight saved.")

# ============================================================
# End of script
# ============================================================
message("[DONE] Generated UMAP panels for Figure 1F–H.")

