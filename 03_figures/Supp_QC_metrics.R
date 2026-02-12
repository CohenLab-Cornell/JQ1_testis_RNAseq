#!/usr/bin/env Rscript
# ============================================================
# QC summary and outlier detection for JQ1_merged_all
# ============================================================

# --- Setup ---------------------------------------------------
setwd("/local/storage/JQ1/JQ1-R-Outputs/")

# --- Load required packages ----------------------------------
suppressPackageStartupMessages({
  library(Seurat)
  library(tidyverse)
  library(viridis)
  library(patchwork)
  library(pheatmap)
})

# --- Load merged object --------------------------------------
# The object should already contain orig.ident and condition in metadata
load("/location/of/files/JQ1_merged_all_postQC.Rda")  # Update with exact filename

# --- Extract metadata ----------------------------------------
qc_df <- JQ1_merged_all@meta.data %>%
  dplyr::select(orig.ident, condition, nFeature_RNA, nCount_RNA, percent.mt) %>%
  dplyr::rename(library = orig.ident)

# --- Verify cell counts per library --------------------------
qc_df %>%
  as_tibble() %>%
  dplyr::count(library, condition, name = "n_cells") %>%
  arrange(condition)

# --- Create long-format QC table --------------------------------
qc_long <- qc_df %>%
  pivot_longer(cols = c(nCount_RNA, nFeature_RNA, percent.mt),
               names_to = "metric", values_to = "value")

# --- Create long-format QC table --------------------------------
qc_long <- qc_df %>%
  pivot_longer(cols = c(nCount_RNA, nFeature_RNA, percent.mt),
               names_to = "metric", values_to = "value")

# --- Define output directory -----------------------------------
out_dir <- "/local/storage/JQ1/JQ1-R-Outputs/plots_qc_Nov2025"
dir.create(out_dir, recursive = TRUE, showWarnings = FALSE)

# --- Define custom color palette --------------------------------
custom_colors <- c(
  "Treatment"          = "#F18701",
  "Treatment Control"  = "#F7B801",
  "Recovery"           = "#3D348B",
  "Recovery Control"   = "#7678ED",
  "Untreated"          = "#000000"
)

# --- Violin plot per library -----------------------------------
p_qc <- ggplot(qc_long, aes(x = library, y = value, fill = condition)) +
  geom_violin(scale = "width", trim = TRUE) +
  facet_wrap(~ metric, scales = "free_y", ncol = 1) +
  scale_fill_manual(values = custom_colors, name = NULL) +
  geom_hline(
    data = tibble(metric = c("nCount_RNA", "nFeature_RNA", "percent.mt"),
                  cutoff = c(1000, 500, 30)),
    aes(yintercept = cutoff),
    linetype = "dashed", color = "red"
  ) +
  theme_bw(base_size = 20) +
  theme(
    axis.text.x = element_text(angle = 45, hjust = 1),
    axis.title.x = element_blank(),
    plot.title = element_blank(),
    legend.position = "top",
    legend.text = element_text(size = 18)
  )

# --- Save plot -------------------------------------------------
ggsave(
  filename = file.path(out_dir, "QC_violinplots_per_library.pdf"),
  plot = p_qc,
  width = 11, height = 10.5, useDingbats = FALSE
)

# --- Summarise QC metrics per library ---------------------------
qc_summary <- qc_df %>%
  group_by(library, condition) %>%
  summarise(
    median_features = median(nFeature_RNA),
    iqr_features = IQR(nFeature_RNA),
    median_counts = median(nCount_RNA),
    iqr_counts = IQR(nCount_RNA),
    median_mt = median(percent.mt),
    .groups = "drop"
  )

# Preview summary
qc_summary %>% arrange(condition, library)


# --- Cell count per library barplot ---------------------------
qc_counts <- qc_df %>%
  as_tibble() %>%
  dplyr::count(library, condition, name = "n_cells")

# Set plotting order (largest at top, like your example)
qc_counts <- qc_counts %>%
  arrange(desc(n_cells)) %>%
  mutate(library = factor(library, levels = rev(unique(library))))

p_counts <- ggplot(qc_counts, aes(x = n_cells, y = library, fill = condition)) +
  geom_bar(stat = "identity", color = "black", width = 0.8) +
  scale_fill_manual(values = custom_colors, name = NULL) +
  labs(x = "Cell count", y = NULL) +
  theme_bw(base_size = 14) +
  theme(
    legend.position = "none",
    panel.grid.major.y = element_blank(),
    panel.grid.minor = element_blank(),
    axis.text.y = element_text(size = 13),
    axis.text.x = element_text(size = 13),
    axis.title.x = element_text(size = 14, face = "plain"),
    plot.title = element_blank()
  )

# --- Save plot -------------------------------------------------
ggsave(
  filename = file.path(out_dir, "CellCount_per_Library.pdf"),
  plot = p_counts,
  width = 4, height = 4.5, useDingbats = FALSE
)

qc_mat <- qc_df %>%
  group_by(library) %>%
  summarise(across(c(nFeature_RNA, nCount_RNA, percent.mt), median)) %>%
  column_to_rownames("library")

corr_mat <- cor(t(qc_mat), method = "pearson")
pheatmap::pheatmap(corr_mat, color = viridis::viridis(100), main = "",
                   fontsize = 16,
                   filename = file.path(out_dir, "QC_correlation_heatmap.pdf"))


qc_z <- qc_mat %>%
  scale(center = TRUE, scale = TRUE) %>%
  as.data.frame()

pheatmap::pheatmap(
  t(qc_z),
  color = viridis::viridis(100),
  main = "",
  border_color = NA,
  cluster_rows = FALSE,
  cluster_cols = TRUE,
  fontsize = 16,
  filename = file.path(out_dir, "QC_Zscore_heatmap.pdf")
)
