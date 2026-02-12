#!/usr/bin/env Rscript
# ============================================================
# Title: Cell Type Annotation of Merged JQ1 scRNA-seq Dataset
# Author: Stephanie Tanis
# R version: 4.4.2
# Seurat version: 4.4.0
# Description:
#   Annotates the visualization-ready (regressed) JQ1 Seurat object
#   using canonical marker genes, then propagates annotations to
#   the raw-normalized object by cell barcode. Ensures identical
#   metadata across both versions for downstream analyses.
# ============================================================

# ---- Load libraries ----
suppressPackageStartupMessages({
  library(Seurat)
  library(ggplot2)
  library(patchwork)
})
source("analysis/plotting_theme.R")

# ---- Define file paths ----
raw_path  <- "results/processed/JQ1_merged_rawNormalized.rds"
umap_path <- "results/processed/JQ1_UMAP_regressed.rds"

# ---- Load Seurat objects ----
JQ1_merged_raw <- readRDS(raw_path)
JQ1_UMAP       <- readRDS(umap_path)
JQ1_merged_raw <- JQ1_merged_all

message("[LOAD] Raw-normalized object: ", ncol(JQ1_merged_raw), " cells")
message("[LOAD] Regressed UMAP object: ", ncol(JQ1_UMAP), " cells")

# ============================================================
# UMAP Visualization: Clusters Before Annotation
# ============================================================
# This helps confirm that the clustering structure matches expectations
# before or after annotation transfer.

pdf("results/QC/QC_UMAP_Clusters_regressed.pdf", width = 10, height = 8)
DimPlot(
  JQ1_UMAP,
  reduction = "umap",
  group.by  = "RNA_res.2.0",
  label     = TRUE,
  repel     = TRUE,
  raster    = FALSE
) + ggtitle("Cluster Structure (Regressed UMAP)") + NoAxes()
dev.off()

FeaturePlot(JQ1_UMAP, feature = "Acrv1", reduction = "umap")

pdf("results/QC/QC_UMAP_Clusters_rawNormalized.pdf", width = 10, height = 8)
DimPlot(
  JQ1_merged_raw,
  reduction = "umap",
  group.by  = "RNA_res.2.0",
  label     = TRUE,
  repel     = TRUE,
  raster    = FALSE
) + ggtitle("Cluster Structure (Raw-Normalized)") + NoAxes()
dev.off()


# ============================================================
# Define marker genes for annotation
# ============================================================
marker_genes <- list(
  "Sertoli"       = c("Rhox8", "Cst9", "Cst12", "Amhr2", "Aard"),
  "Myoid"         = c("Acta2", "Tagln", "Timp3", "Tpm1", "Myh11", "Pdgfrb"),
  "Macrophage"    = c("Lyz2", "C1qc", "Pf4", "Tyrobp", "Dab2", "Cd74", "Adgre1"),
  "Leydig"        = c("Cyp17a1", "Hsd3b1", "Cyp11a1", "Star", "Ifi27", "Pcolce"),
  "Spermatogonia" = c("Dmrt1", "Hells", "Esf1", "Taf7l", "Ncl"),
  "Spermatocytes" = c("Sycp1", "Sycp3", "Hormad1", "Setx", "Ccdc38"),
  "Spermatids"    = c("Acrv1", "Tsga8", "Tex36", "Spaca1", "Spaca3"),
  "Spermatozoa"   = c("Prm1", "Prm2", "Tssk6", "Smcp", "Tnp1", "Tppp2")
)

# ============================================================
# Annotate the UMAP (regressed) object
# ============================================================
message("[STEP] Annotating regressed UMAP object based on canonical markers and clustering")

germ_clusters    <- c(9,38,42,23,14,20,35,40,13,2,10,0,46,7,32,19,12,21,39,31,33,3,5,26,28,24,41,27,18,36,34,25,30,16,22,15,17,8,6,4)
somatic_clusters <- c(44,47,1,11,45,43,37,29,48)

JQ1_UMAP$celltype_major <- "Unassigned"
JQ1_UMAP$celltype_major[JQ1_UMAP$RNA_res.2.0 %in% germ_clusters]    <- "Germ Cell"
JQ1_UMAP$celltype_major[JQ1_UMAP$RNA_res.2.0 %in% somatic_clusters] <- "Somatic Cell"

JQ1_UMAP$celltype_refined <- JQ1_UMAP$celltype_major
JQ1_UMAP$celltype_refined[JQ1_UMAP$RNA_res.2.0 %in% c(9,38)] <- "Spermatogonia"
JQ1_UMAP$celltype_refined[JQ1_UMAP$RNA_res.2.0 %in% c(42,23,14,20,35,40,13)] <- "Spermatocytes"
JQ1_UMAP$celltype_refined[JQ1_UMAP$RNA_res.2.0 %in% c(2,10,0,46,7,32,19,12,21,39,31,33,3,5,26,28,24)] <- "Spermatids"
JQ1_UMAP$celltype_refined[JQ1_UMAP$RNA_res.2.0 %in% c(41,27,18,36,34,25,30,16,22,15,17,8,6,4)] <- "Spermatozoa"
JQ1_UMAP$celltype_refined[JQ1_UMAP$RNA_res.2.0 %in% c(44,47,1,11,45,43,37,29,48)] <- "Somatic Cell"

JQ1_UMAP$celltype_refined <- factor(
  JQ1_UMAP$celltype_refined,
  levels = c("Spermatogonia", "Spermatocytes", "Spermatids", "Spermatozoa", "Somatic Cell")
)

# QC plot for regressed object
pdf("/local/storage/JQ1/JQ1-R-Scripts/Manuscript/trial/results/figures/QC_UMAP_CelltypeRefined_regressed.pdf", width = 10, height = 8)
DimPlot(
  JQ1_UMAP,
  reduction = "umap",
  group.by = "celltype_refined",
  cols = celltype_colors,
  label = TRUE,
  repel = TRUE,
  raster = FALSE
) + ggtitle("") + NoAxes()
dev.off()

# ============================================================
# Propagate annotations to the raw-normalized object
# ============================================================
message("[STEP] Propagating annotations from regressed object to raw-normalized object via cell barcodes")

# Ensure cell names align
stopifnot(all(Cells(JQ1_merged_raw) %in% Cells(JQ1_UMAP)))

JQ1_merged_raw$celltype_major  <- JQ1_UMAP$celltype_major[Cells(JQ1_merged_raw)]
JQ1_merged_raw$celltype_refined <- JQ1_UMAP$celltype_refined[Cells(JQ1_merged_raw)]

# QC plot for raw-normalized object
pdf("/local/storage/JQ1/JQ1-R-Scripts/Manuscript/trial/results/QC/QC_UMAP_CelltypeRefined_rawNormalized.pdf", width = 10, height = 8)
DimPlot(
  JQ1_merged_raw,
  reduction = "umap",
  group.by = "celltype_refined",
  cols = celltype_colors,
  label = TRUE,
  repel = TRUE,
  raster = FALSE
) + ggtitle("Refined Cell Type Annotations (Raw-Normalized)") + NoAxes()
dev.off()

# ============================================================
# Save annotated Seurat objects
# ============================================================
saveRDS(JQ1_UMAP,       "/local/storage/JQ1/JQ1-R-Scripts/Manuscript/trial/results/processed/JQ1_merged_annotated_UMAPregressed.rds")
saveRDS(JQ1_merged_raw, "/local/storage/JQ1/JQ1-R-Scripts/Manuscript/trial/results/processed/JQ1_merged_annotated_rawNormalized.rds")

message("[DONE] Annotated objects saved:")
message("  - Visualization-ready (regressed): results/processed/JQ1_merged_annotated_UMAPregressed.rds")
message("  - Raw-normalized (analysis):      results/processed/JQ1_merged_annotated_rawNormalized.rds")

# ============================================================
# QC: Stage marker UMAPs (unregressed) + Pre-annotation DotPlots
# ============================================================
message("[QC] Generating stage marker UMAPs and DotPlots (one per stage)")

DefaultAssay(JQ1_UMAP) <- "RNA"
DefaultAssay(JQ1_merged_raw) <- "RNA"

# ============================================================
# (1) Marker UMAPs — unregressed
# ============================================================
# ---- Define marker sets ----
stage_markers <- list(
  "Spermatogonia" = c("Dmrt1", "Hells","Id4","Cd9"),
  "Spermatocytes" = c("Sycp1", "Sycp3", "Hormad1", "Setx"),
  "Spermatids"    = c("Acrv1", "Tsga8", "Tex36", "Spaca1"),
  "Spermatozoa"   = c("Prm1", "Prm2", "Tssk6", "Smcp"),
  "Somatic"       = c("Rhox8", "Amhr2", "Cyp17a1", "Acta2")
)

for (stage in names(stage_markers)) {
  pdf(
    paste0("/local/storage/JQ1/JQ1-R-Scripts/Manuscript/trial/results/QC/QC_UMAP_Unregressed_", stage, ".pdf"),
    width = 8,
    height = 6
  )
  
  p_list <- FeaturePlot(
    JQ1_merged_raw,
    features = stage_markers[[stage]],
    reduction = "umap",
    order = TRUE,
    combine = FALSE
  )
  
  # Apply text size theme to all plots
  p_list <- lapply(p_list, function(p) {
    p + theme(
      text = element_text(size = 18),
      axis.text = element_text(size = 18),
      axis.title = element_text(size = 18),
      legend.text = element_text(size = 18),
      legend.title = element_text(size = 18)
    )
  })
  
  print(
    wrap_plots(p_list, ncol = 2) +
      plot_annotation(
        title = paste(stage, "markers (unregressed UMAP)"),
        theme = theme(
          plot.title = element_text(face = "bold", size = 18),
          text = element_text(size = 18)
        )
      )
  )
  
  dev.off()
}


# ============================================================
# (2) Combined DotPlot — germ + somatic markers (pre-annotation)
# ============================================================
message("[QC] Generating combined DotPlot across all germ + somatic markers")

DefaultAssay(JQ1_UMAP) <- "RNA"

# ---- Gather all unique markers ----
all_markers <- unique(unlist(stage_markers))
valid_features <- intersect(all_markers, rownames(JQ1_UMAP))

# ---- Check for missing genes ----
missing_genes <- setdiff(all_markers, valid_features)
if (length(missing_genes) > 0)
  message("[WARN] Missing in object: ", paste(missing_genes, collapse = ", "))

# ---- Combined DotPlot ----
pdf("/local/storage/JQ1/JQ1-R-Scripts/Manuscript/trial/results/QC/QC_DotPlot_PreAnnotation_AllStages.pdf",
    width = 14, height = 8)

suppressWarnings(
  print(
    DotPlot(
      JQ1_UMAP,
      features = valid_features,
      group.by = "RNA_res.2.0",
      scale = TRUE
    ) +
      scale_colour_viridis_c(option = "magma", direction = -1, name = "Average Expression") +
      coord_flip() +
      guides(colour = guide_colorbar(title.position = "top")) +
      scale_x_discrete(limits = as.character(ordered_clusters)) +
      theme_minimal(base_size = 10) +
      theme(
        axis.text.x = element_text(angle = 45, hjust = 1, size = 7),
        axis.text.y = element_text(size = 9),
        panel.grid.major = element_line(color = "grey90"),
        plot.title = element_text(face = "bold", hjust = 0.5, size = 12)
      ) +
      labs(
        title = "Pre-annotation marker expression across all germ and somatic clusters",
        x = "Cluster (RNA_res.2.0)",
        y = "Marker genes"
      )
  )
)
dev.off()
