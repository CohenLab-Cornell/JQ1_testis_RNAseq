#!/usr/bin/env Rscript
# ============================================================
# Somatic cell re-clustering and Sertoli cell Fshr stability
# ============================================================
# Author: Stephanie Tanis
# Purpose:
#   Identify Sertoli cells within somatic cluster, visualize
#   them in UMAP, and assess Fshr expression stability across
#   conditions.
# ============================================================

suppressPackageStartupMessages({
  library(Seurat)
  library(tidyverse)
  library(patchwork)
})

# ---- Input paths ----
input_path <- "/location/of/files/results/processed/JQ1_UMAP.rds"
output_dir <- "/location/of/files/results/processed/somatic_analysis"
fig_dir    <- "/location/of/files/results/figures"

if (!dir.exists(output_dir)) dir.create(output_dir, recursive = TRUE)
if (!dir.exists(fig_dir)) dir.create(fig_dir, recursive = TRUE)

# ---- Load object ----
message("[INFO] Loading integrated JQ1 UMAP object...")
JQ1_merged_all <- readRDS(input_path)

# ---- Subset somatic cells ----
message("[INFO] Subsetting somatic cells...")
somatic_cells <- subset(JQ1_merged_all, subset = celltype_major == "Somatic Cell")

# ---- Standard Seurat workflow for reclustering ----
message("[INFO] Recomputing clustering and UMAP...")
somatic_cells <- somatic_cells |>
  NormalizeData(verbose = FALSE) |>
  FindVariableFeatures(selection.method = "vst", nfeatures = 2000, verbose = FALSE) |>
  ScaleData(verbose = FALSE) |>
  RunPCA(npcs = 30, verbose = FALSE)

somatic_cells <- somatic_cells |>
  FindNeighbors(dims = 1:20, verbose = FALSE) |>
  FindClusters(resolution = 0.3, verbose = FALSE) |>
  RunUMAP(dims = 1:20, reduction.name = "umap_somatic", verbose = FALSE)

# ---- Identify Sertoli cells ----
# Inspect markers: Wt1 (Sertoli), Insl3 (Leydig), Acta2, Pdgfra (Myoid)
FeaturePlot(somatic_cells, features = c("Wt1", "Insl3", "Pdgfra", "Acta2"), reduction = "umap_somatic")

# Manually map clusters after inspection (update as needed)
Idents(somatic_cells) <- somatic_cells$seurat_clusters
somatic_cells <- RenameIdents(somatic_cells,
                              "10" = "Sertoli Cell")

somatic_cells$celltype_refined <- Idents(somatic_cells)

# ---- Clean metadata ----
somatic_cells <- subset(
  somatic_cells,
  subset = !is.na(condition) &
    condition %in% c("Untreated", "Vehicle-Treated", "Treatment")
)

somatic_cells$condition <- factor(
  somatic_cells$condition,
  levels = c("Untreated", "Vehicle-Treated", "Treatment")
)

# ---- UMAP highlighting Sertoli cells ----
message("[INFO] Plotting Sertoli cell UMAP...")
sertoli_cells <- WhichCells(somatic_cells, idents = "Sertoli Cell")
all_cells <- colnames(somatic_cells)
highlight_order <- c(setdiff(all_cells, sertoli_cells), sertoli_cells)

p_sertoli_umap <- DimPlot(
  somatic_cells,
  reduction = "umap_somatic",
  cells = highlight_order,
  cells.highlight = list(Sertoli = sertoli_cells),
  cols.highlight = c("#00BFC4"),   # cyan
  cols = "#808080",
  pt.size = 0.6,
  raster = FALSE,
  order = TRUE
) +
  ggtitle("") +
  NoAxes() +
  NoLegend() +
  theme(plot.title = element_text(size = 18, face = "bold", hjust = 0.5))

pdf(file.path("/location/of/files/results/figures", "SuppFig_Sertoli_UMAP.pdf"), w = 6, h = 5)
print(p_sertoli_umap)
dev.off()

# ---- Violin plot: Fshr (Sertoli only) ----
message("[INFO] Plotting Fshr expression in Sertoli cells...")
sce_fshr <- subset(somatic_cells, idents = "Sertoli Cell")

p_fshr <- VlnPlot(
  sce_fshr,
  features = "Fshr",
  group.by = "condition",
  cols = condition_colors,
  pt.size = 0
) +
  ggtitle("Fshr (Sertoli Cell)") +
  theme_classic(base_size = 13) +
  theme(
    plot.title = element_text(face = "bold", hjust = 0.5),
    axis.title.x = element_blank(),
    axis.title.y = element_blank()
  )

pdf(file.path("/location/of/files/results/figures", "SuppFig_Sertoli_Fshr_Violin.pdf"), w = 4, h = 5)
print(p_fshr)
dev.off()

# ---- Export raw expression values ----
message("[INFO] Exporting raw Fshr expression values by condition...")
DefaultAssay(sce_fshr) <- "RNA"

expr_data <- FetchData(sce_fshr, vars = c("Fshr", "condition")) %>%
  drop_na() %>%
  rename(Fshr_expr = Fshr) %>%
  group_by(condition) %>%
  mutate(
    cell_id = row_number()
  ) %>%
  select(condition, cell_id, Fshr_expr)

write.csv(expr_data,
          file = file.path("/location/of/files/figures", "Sertoli_Fshr_expression_by_condition.csv"),
          row.names = FALSE)

message("[DONE] UMAP, violin plot, and expression table written successfully.")

# ---- Save updated object ----
saveRDS(somatic_cells, file.path(output_dir, "JQ1_UMAP_somatic_reclustered.rds"))
message("[DONE] Somatic cell analysis complete.")
