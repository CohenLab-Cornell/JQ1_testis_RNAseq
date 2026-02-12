# ============================================================
# Pseudotime visualization (UMAP + expression trends)
# Each panel saved separately
# ============================================================

suppressPackageStartupMessages({
  library(Seurat)
  library(SingleCellExperiment)
  library(slingshot)
  library(ggplot2)
  library(scales)
  library(viridisLite)
  library(dplyr)
})

# -----------------------------
# 0) Input object
# -----------------------------
seu <- JQ1_merged_all_gc_for_umap_embeddings  # change based on object name
sce <- as.SingleCellExperiment(seu)

# Retrieve stored UMAP and Slingshot pseudotime
umap_coords <- Embeddings(seu, "umap")
colnames(umap_coords) <- c("UMAP1", "UMAP2")

# Use pseudotime from metadata (already computed before)
pt <- seu@meta.data$pseudotime
pt_scaled <- scales::rescale(pt, to = c(0, 50), from = range(pt, na.rm = TRUE))

# -----------------------------
# 1) UMAP pseudotime map (inverted, no line, adjusted legend)
# -----------------------------

# Invert pseudotime so that 0 = spermatogonia, 50 = spermatozoa
pt_scaled_inv <- 50 - scales::rescale(pt, to = c(0, 50), from = range(pt, na.rm = TRUE))

dfA <- data.frame(
  UMAP1 = umap_coords[, 1],
  UMAP2 = umap_coords[, 2],
  pseudotime = pt_scaled_inv
)

p_umap_inv <- ggplot(dfA, aes(UMAP1, UMAP2)) +
  geom_point(aes(color = pseudotime), size = 0.01) +
  scale_color_gradientn(
    colors = viridisLite::mako(256, begin = 0.1, end = 0.9, direction = -1),
    limits = c(0, 50),
    guide = guide_colorbar(
      title = NULL,           # remove title
      barheight = unit(9, "cm"),  # increase vertical length
      barwidth  = unit(2, "cm"), # increase thickness
      ticks = TRUE
    )
  ) +
  coord_equal() +
  theme_void(base_size = 36) +
  theme(
    legend.position = "right",
    legend.justification = "center",
    legend.text = element_text(size = 40)
  )

# Export inverted pseudotime UMAP
ggsave("/location/of/files/results/PanelA_UMAP_pseudotime_inverted.pdf", p_umap_inv, width = 16, height = 20)

# ============================================================
# Multi-panel UMAPs by condition (inverted pseudotime)
# ============================================================

library(patchwork)  # for combining ggplots

# Add inverted pseudotime to metadata (so it's accessible for subsetting)
seu$pseudotime_inv <- pt_scaled_inv

# Get condition vector
conditions <- unique(seu$condition)
cond_order <- c("Treatment", "Treatment Control", "Recovery", "Recovery Control", "Untreated")
# (Ensure this returns your five groups, e.g. "UC-T", "VC-T", "T", "UC-R", "R")

# Build one ggplot per condition
plots <- lapply(cond_order, function(cond) {
  idx <- which(seu$condition == cond)
  df_cond <- data.frame(
    UMAP1 = umap_coords[idx, 1],
    UMAP2 = umap_coords[idx, 2],
    pseudotime = seu$pseudotime_inv[idx]
  )
  ggplot(df_cond, aes(UMAP1, UMAP2)) +
    geom_point(aes(color = pseudotime), size = 0.3) +
    scale_color_gradientn(
      colors = viridisLite::mako(256, begin = 0.1, end = 0.9, direction = -1),
      limits = c(0, 50)
    ) +
    coord_equal() +
    theme_void(base_size = 10) +
    theme(
      plot.title = element_text(size = 26, hjust = 0.5, margin = margin(b = 5))
    ) +
    ggtitle(cond)
})

# Add an empty plot for the sixth grid cell
empty_plot <- ggplot() + theme_void()

# Arrange 2 columns × 3 rows
combined_plot <- wrap_plots(
  plots[[1]], plots[[2]],
  plots[[3]], plots[[4]],
  plots[[5]], empty_plot,
  ncol = 2
) + plot_layout(
  widths = c(1, 1),
  heights = c(1, 1, 1),
  guides = "collect"
) & theme(plot.margin = margin(10, 10, 10, 10))

# Save the composite figure
ggsave("/location/of/files/results/PanelA_UMAP_pseudotime_by_condition.pdf", combined_plot, width = 10, height = 12)

# Optional: show in RStudio
print(combined_plot)

gene_colors <- c(
  "Sall4"   = "#5E3C99",
  "Dmrt1"   = "#8E6DB5",
  "Sycp3"   = "#1F78B4",
  "Shcbp1l" = "#6BAED6",
  "Acrv1"   = "#2CA25F",
  "Ccna1"   = "#66C2A4",
  "Oaz3"    = "#D95F02",
  "Prm2"    = "#E7298A"
)

# --------------------------------
# Function to make and save each panel
# --------------------------------
make_panel <- function(genes, cols, panel_name, show_x = FALSE) {
  df <- bind_rows(lapply(genes, smooth_gene))
  p <- ggplot(df, aes(x, y, color = gene)) +
    geom_line(linewidth = 1) +
    scale_color_manual(values = setNames(cols, genes)) +
    labs(
      x = NULL,
      y = NULL  # remove y-axis title
    ) +
    theme_minimal(base_size = 16) +
    theme(
      # Clean minimalist style
      panel.grid = element_blank(),
      panel.border = element_blank(),
      axis.line = element_line(color = "black", linewidth = 0.4),
      
      # X-axis visibility toggle
      axis.text.x = if (show_x) element_text(size = 10) else element_blank(),
      axis.ticks.x = if (show_x) element_line(color = "black", linewidth = 0.4) else element_blank(),
      
      # Keep y-axis ticks and labels
      axis.text.y = element_text(size = 10),
      axis.ticks.y = element_line(color = "black", linewidth = 0.4),
      
      # Remove legend and adjust spacing
      legend.position = "none",
      plot.margin = margin(2, 4, 2, 4)
    ) +
    scale_x_continuous(expand = expansion(mult = c(0.02, 0.02))) +
    scale_y_continuous(expand = expansion(mult = c(0.05, 0.05)))
  
  ggsave(paste0(panel_name, ".pdf"), p, width = 5.5, height = 1)
  return(p)
}

# --------------------------------
# Generate and save plots
# --------------------------------
p1 <- make_panel(genes_list[[1]], gene_colors[[1]], "/location/of/files/results/PanelB1_Sall4_Dmrt1_inverted", show_x = FALSE)
p2 <- make_panel(genes_list[[2]], gene_colors[[2]], "/location/of/files/results/PanelB2_Sycp3_Shcbp1l_inverted", show_x = FALSE)
p3 <- make_panel(genes_list[[3]], gene_colors[[3]], "/location/of/files/results/PanelB3_Acrv1_Ccna1_inverted", show_x = FALSE)
p4 <- make_panel(genes_list[[4]], gene_colors[[4]], "/location/of/files/results/PanelB4_Oaz3_Prm2_inverted", show_x = TRUE)

# Optional: view in RStudio
print(p1); print(p2); print(p3); print(p4)
