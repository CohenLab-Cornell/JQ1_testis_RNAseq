#!/usr/bin/env Rscript
# ============================================================
# Title: Supplementary – Brdt expression across all cell types
# Author: Stephanie Tanis
# ============================================================
# Description:
#   Plots Brdt expression across all major cell types and conditions
#   (Untreated, Vehicle-Treated, Treatment) in the full JQ1 dataset.
#   Includes violin plots and CSV export of underlying data.
# ============================================================

suppressPackageStartupMessages({
  library(Seurat)
  library(ggplot2)
  library(dplyr)
  library(scales)
  library(readr)
})
source("analysis/plotting_theme.R")

# ============================================================
# 1 Load annotated Seurat object
# ============================================================
obj_path <- "/location/of/files/results/processed/JQ1_merged_annotated.rds"
JQ1_merged_all <- readRDS(obj_path)
message("[LOAD] Annotated Seurat object loaded: ", ncol(JQ1_merged_all), " cells.")

# ============================================================
# 2 Define key parameters
# ============================================================
selected_conditions <- c("Untreated", "Vehicle-Treated", "Treatment")
condition_colors_sub <- condition_colors[selected_conditions]

# Check that celltype_refined exists
if (!"celltype_refined" %in% colnames(JQ1_merged_all@meta.data)) {
  stop("Metadata column 'celltype_refined' not found. Run cell type annotation first.")
}

# ============================================================
# 3 Violin plot: Brdt expression by condition (all cell types)
# ============================================================

pdf("/location/of/files/figures/Supp_VlnPlot_Brdt_AllCellTypes.pdf", width = 8, height = 6)
p_all <- VlnPlot(
  JQ1_merged_all,
  features = "Brdt",
  group.by = "condition",
  cols = condition_colors_sub,
  pt.size = 0
) +
  scale_x_discrete(limits = selected_conditions) +
  theme_classic(base_size = 14) +
  theme(
    axis.title = element_blank(),
    axis.text.x = element_text(size = 16),
    axis.text.y = element_text(size = 16),
    axis.ticks.x = element_blank(),
    legend.position = "none",
    plot.title = element_blank()
  ) +
  scale_y_continuous(labels = number_format(accuracy = 0.1))
print(p_all)
dev.off()
message("[SAVE] Brdt violin plot (all cell types) saved.")

# ============================================================
# 4 Violin plot: Brdt expression by cell type & condition
# ============================================================

pdf("/location/of/files/figures/Supp_VlnPlot_Brdt_ByCellType.pdf", width = 10, height = 6)
p_bycell <- VlnPlot(
  JQ1_merged_all,
  features = "Brdt",
  group.by = "celltype_refined",
  split.by = "condition",
  cols = condition_colors_sub,
  pt.size = 0
) +
  scale_x_discrete(
    limits = c("Spermatogonia", "Spermatocytes", "Spermatids", "Spermatozoa", "Somatic Cell")
  ) +
  theme_classic(base_size = 14) +
  theme(
    axis.title = element_blank(),
    axis.text.x = element_text(size = 12, angle = 45, hjust = 1),
    axis.text.y = element_text(size = 16),
    legend.position = "top",
    legend.title = element_blank(),
    plot.title = element_blank()
  ) +
  scale_y_continuous(labels = number_format(accuracy = 0.1))
print(p_bycell)
dev.off()
message("[SAVE] Brdt violin plot (by cell type) saved.")

# ============================================================
# 5 Export raw Brdt expression data
# ============================================================

brdt_data <- FetchData(JQ1_merged_all, vars = c("Brdt", "condition", "celltype_refined"))
write_csv(brdt_data, "results/Supp_Brdt_ExpressionValues.csv")
message("[SAVE] Raw Brdt expression values exported to results/Supp_Brdt_ExpressionValues.csv")

# ============================================================
# End of script
# ============================================================
message("[DONE] Supplementary Brdt expression violin plots generated.")
