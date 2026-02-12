#!/usr/bin/env Rscript
# ============================================================
# Title: Supplementary – Marker gene expression across pseudotime
# Author: Stephanie Tanis
# ============================================================
# Description:
#   Visualizes marker gene expression (sliding averages) along
#   pseudotime for major germ cell stages (spermatogonia → spermatozoa).
#   Generates Supplementary Figure: "Marker genes across pseudotime".
# ============================================================

suppressPackageStartupMessages({
  library(Seurat)
  library(dplyr)
  library(ggplot2)
  library(zoo)
  library(tidyr)
  library(patchwork)
  library(viridis)
})
source("analysis/plotting_theme.R")

# ---- Load pseudotime object ----
obj_path <- "/location/of/files/results/pseudotime/JQ1_germ_with_pseudotime.rds"
JQ1_germ <- readRDS(obj_path)

message("[LOAD] Seurat object loaded with ", ncol(JQ1_germ), " germ cells.")

# ============================================================
# 1 Define marker genes and metadata
# ============================================================

genes <- c("Sall4", "Dmrt1", "Sycp3", "Shcbp1l", "Acrv1", "Ccna1", "Oaz3", "Prm2")

# Fetch expression and pseudotime
expr_data <- FetchData(JQ1_germ, vars = c("pseudotime", genes)) %>%
  arrange(pseudotime)

# Rolling mean window
k <- 500
for (gene in genes) {
  expr_data[[paste0(gene, "_avg")]] <- rollmean(expr_data[[gene]], k = k, fill = NA, align = "center")
}

# Reshape to long format
long_df <- expr_data %>%
  select(pseudotime, ends_with("_avg")) %>%
  pivot_longer(-pseudotime, names_to = "gene", values_to = "expression") %>%
  mutate(gene = sub("_avg", "", gene))

# Assign biological stage grouping
long_df <- long_df %>%
  mutate(stage_group = case_when(
    gene %in% c("Sall4", "Dmrt1") ~ "Spermatogonia markers",
    gene %in% c("Sycp3", "Shcbp1l") ~ "Spermatocyte markers",
    gene %in% c("Acrv1", "Ccna1") ~ "Spermatid markers",
    gene %in% c("Oaz3", "Prm2") ~ "Spermatozoa markers"
  ))

# Ensure ordered facets and legend
long_df$stage_group <- factor(long_df$stage_group,
                              levels = c("Spermatogonia markers", "Spermatocyte markers",
                                         "Spermatid markers", "Spermatozoa markers"))
long_df$gene <- factor(long_df$gene, levels = genes)

# ============================================================
# 2 Define custom colors
# ============================================================

marker_colors <- c(
  "Sall4" = "#5E2C80", "Dmrt1" = "#A84CB8",        # Spermatogonia
  "Sycp3" = "#31688E", "Shcbp1l" = "#4A90E2",      # Spermatocytes
  "Acrv1" = "#1B9E77", "Ccna1" = "#66C2A5",        # Spermatids
  "Oaz3" = "#D95F02", "Prm2" = "#E7298A"           # Spermatozoa
)

# ============================================================
# 3 Plot: marker gene trajectories across pseudotime
# ============================================================

p_marker <- ggplot(long_df, aes(x = pseudotime, y = expression, color = gene)) +
  geom_line(size = 1) +
  scale_x_reverse(
    limits = c(max(long_df$pseudotime, na.rm = TRUE), min(long_df$pseudotime, na.rm = TRUE)),
    expand = c(0, 0),
    breaks = c(1, 11, 21, 31, 41, 51),
    labels = c(50, 40, 30, 20, 10, 0)
  ) +
  scale_color_manual(values = marker_colors) +
  facet_wrap(~ stage_group, ncol = 1, scales = "free_y") +
  labs(x = "Pseudotime (reverse)", y = "Smoothed expression (log-normalized)", title = NULL) +
  theme_classic(base_size = 14) +
  theme(
    strip.text = element_text(size = 14, face = "bold"),
    legend.position = "right",
    legend.justification = c(1, 1),
    legend.title = element_blank(),
    legend.text = element_text(size = 12, face = "italic"),
    legend.key.height = unit(0.6, "cm"),
    legend.key.size = unit(0.6, "cm"),
    axis.text = element_text(size = 12),
    axis.ticks.x = element_line(color = "black"),
    axis.line.x = element_line(color = "black"),
    panel.spacing = unit(1.2, "lines")
  )

# ============================================================
# 4 Save output
# ============================================================

pdf("/location/of/files/figures/Supp_Pseudotime_MarkerGenes.pdf", width = 8, height = 8)
print(p_marker)
dev.off()

write.csv(long_df, "/location/of/files/results/Supp_Pseudotime_MarkerGenes_values.csv", row.names = FALSE)
message("[SAVE] Supplementary pseudotime marker gene plot + values saved.")

# ============================================================
# End of script
# ============================================================
message("[DONE] Supplementary pseudotime marker gene plot generated.")
