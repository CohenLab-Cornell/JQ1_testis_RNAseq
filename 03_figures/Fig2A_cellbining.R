#!/usr/bin/env Rscript
# ============================================================
# Title: Figure 2A – Cell number distribution along pseudotime
# Author: Stephanie Tanis
# ============================================================
# Description:
#   Quantifies and visualizes cell number distributions along
#   pseudotime for Treatment conditions (UC, VC-T, T).
#   Produces a stacked bar showing relative proportions of cells
#   across pseudotime bins (Figure 2A main).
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

# Keep only treatment-phase conditions
phase_conditions <- c("Untreated", "Vehicle-Treated", "Treatment")
meta <- meta %>% filter(condition %in% phase_conditions)

# ---- Bin cells along pseudotime ----
bin_size <- 1   # adjust as desired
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

# Reverse bin order for early→late pseudotime
cell_counts$pseudotime_bin <- factor(
  cell_counts$pseudotime_bin,
  levels = rev(levels(cell_counts$pseudotime_bin))
)

# ---- Define color palette ----
phase_colors <- condition_colors[phase_conditions]

p_bins <- ggplot(cell_counts, aes(x = pseudotime_bin, y = count, fill = condition)) +
  geom_bar(stat = "identity", position = "stack", color = "black", size = 0.15) +
  scale_x_reverse(expand = c(0, 0)) +
  scale_y_continuous(expand = c(0, 0)) +
  scale_fill_manual(values = condition_colors, labels = c("UC", "VC-T", "T")) +
  labs(x = NULL, y = NULL, title = "Cell Distribution Across Pseudotime (Treatment Phase)") +
  theme_classic(base_size = 14) +
  theme_legend_publication +
  theme(
    axis.text.x = element_blank(),
    axis.text.y = element_blank(),
    axis.ticks = element_blank(),
    plot.title = element_text(hjust = 0.5, size = 16)
  )

write.csv(cell_counts, "results/Fig2A_CellBinning_counts.csv", row.names = FALSE)

# ---- Save output ----
pdf("/location/of/files/figures/Fig2A_CellBinning.pdf", width = 7, height = 2.5)
print(p_bins)
dev.off()
message("[Fig 2A] Cell-binning plot saved as figures/Fig2A_CellBinning.pdf")

# ============================================================
# End of script
# ============================================================
message("[DONE] Figure 2A cell-binning plot generated successfully.")
