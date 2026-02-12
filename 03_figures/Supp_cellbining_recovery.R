#!/usr/bin/env Rscript
# ============================================================
# Title: Supplementary – Cell number distribution along pseudotime (Recovery)
# Author: Stephanie Tanis
# ============================================================
# Description:
#   Quantifies and visualizes cell number distributions along
#   pseudotime for the Recovery phase (UC, VC-R, R).
#   Produces a stacked barplot showing relative proportions of
#   cells across pseudotime bins for Supplementary Figure X.
# ============================================================

suppressPackageStartupMessages({
  library(Seurat)
  library(dplyr)
  library(ggplot2)
  library(scales)
  library(readr)
  library(viridis)
})
source("analysis/plotting_theme.R")

# ---- Load metadata from pseudotime stage ----
meta_path <- "results/pseudotime/JQ1_pseudotime_metadata.csv"
meta <- read_csv(meta_path, show_col_types = FALSE)

# ---- Filter for recovery-phase conditions ----
phase_conditions <- c("Untreated", "Vehicle-Recovery", "Recovery")
meta <- meta %>% filter(condition %in% phase_conditions)

# ---- Bin cells along pseudotime ----
bin_size <- 1
meta <- meta %>%
  mutate(pseudotime_bin = cut(
    pseudotime,
    breaks = seq(0, max(pseudotime, na.rm = TRUE), by = bin_size),
    include.lowest = TRUE
  ))

# ---- Summarize counts and proportions ----
cell_counts <- meta %>%
  group_by(pseudotime_bin, condition) %>%
  summarise(count = n(), .groups = "drop") %>%
  group_by(pseudotime_bin) %>%
  mutate(proportion = count / sum(count))

# Reverse order so early pseudotime appears leftmost
cell_counts$pseudotime_bin <- factor(
  cell_counts$pseudotime_bin,
  levels = rev(levels(cell_counts$pseudotime_bin))
)

# ---- Define color palette ----
phase_colors <- condition_colors[phase_conditions]

# ---- Plot stacked bar of cell proportions ----
p_bins <- ggplot(cell_counts, aes(x = pseudotime_bin, y = proportion, fill = condition)) +
  geom_bar(stat = "identity", position = "fill") +
  scale_y_continuous(labels = percent_format(accuracy = 1)) +
  scale_fill_manual(
    values = phase_colors,
    labels = c("UC", "VC-R", "R")
  ) +
  labs(x = NULL, y = NULL, title = "Cell Distribution Across Pseudotime (Recovery Phase)") +
  theme_classic(base_size = 14) +
  theme(
    axis.text.x = element_blank(),
    axis.ticks.x = element_blank(),
    axis.text.y = element_text(size = 12),
    legend.title = element_blank(),
    legend.position = "top",
    legend.text = element_text(size = 12),
    plot.title = element_text(hjust = 0.5, size = 16)
  )

# ---- Save output ----
pdf("/location/of/files/figures/Supp_CellBinning_Recovery.pdf", width = 7, height = 2.5)
print(p_bins)
dev.off()
message("[SUPPLEMENTARY] Recovery-phase cell-binning plot saved.")

# ============================================================
# End of script
# ============================================================
message("[DONE] Supplementary recovery-phase cell-binning plot generated successfully.")
