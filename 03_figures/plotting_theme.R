# ============================================================
# File: analysis/plotting_theme.R
# Author: Stephanie Tanis
# Purpose: Centralized plotting theme for JQ1 manuscript figures
# ============================================================

library(ggplot2)
library(Seurat)

# ---- Base ggplot theme ----
theme_jq1 <- function(base_size = 12) {
  theme_minimal(base_size = base_size) +
    theme(
      axis.text = element_text(size = base_size),
      axis.title = element_text(size = base_size + 1),
      legend.text = element_text(size = base_size - 1),
      legend.title = element_text(size = base_size),
      panel.grid = element_blank(),
      axis.line = element_line(colour = "black"),
      plot.title = element_text(size = base_size + 3, face = "bold", hjust = 0.5)
    )
}

# ---- Global Seurat/ggplot theme ----
theme_set(theme_jq1())

# ============================================================
# Color palettes
# ============================================================

# Primary experimental conditions
condition_colors_lines <- c(
  "Treatment"          = "#F18701",  # orange
  "Vehicle-Treated"    = "#F7B801",  # yellow
  "Recovery"           = "#3D348B",  # dark purple
  "Vehicle-Recovery"   = "#7678ED",  # lavender
  "Untreated"          = "#FFFFFF"   # white
)

condition_colors <- c(
  "Treatment"          = "#F18701",  # orange
  "Vehicle-Treated"    = "#F7B801",  # yellow
  "Recovery"           = "#3D348B",  # dark purple
  "Vehicle-Recovery"   = "#7678ED",  # lavender
  "Untreated"          = "#000000"   # black
)

# Germ-cell lineage colors
celltype_colors <- c(
  "Spermatogonia" = "#440154FF",
  "Spermatocytes" = "#31688EFF",
  "Spermatids"    = "#35B779FF",
  "Spermatozoa"   = "#FDE725FF",
  "Somatic Cell"  = "#808080"
)

# ---- Legend styling for publication ----
theme_legend_publication <- theme(
  legend.position = c(0.98, 1.05),
  legend.justification = c(1, 1),
  legend.title = element_blank(),
  legend.text = element_text(size = 14),
  legend.key.height = unit(0.5, "cm"),
  legend.key.size = unit(0.5, "cm"),
  legend.key = element_rect(fill = "white", color = "black", size = 0.2)
)
