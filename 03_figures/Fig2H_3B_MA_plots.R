#!/usr/bin/env Rscript
suppressPackageStartupMessages({
  library(ggplot2)
  library(dplyr)
  library(readr)
})

# -------------------------------------------------------------------
# Paths and settings
# -------------------------------------------------------------------
input_dir  <- "/location/of/files/results/healing_metrics_Nov2025/raw_DE"
output_dir <- "/location/of/files/results/healing_metrics_Nov2025"
cell_types <- c("Spermatogonia", "Spermatocytes", "Spermatids", "Spermatozoa")

# -------------------------------------------------------------------
# Helper function: make MA plot
# -------------------------------------------------------------------
make_MA_plot <- function(df, sig_color, outfile) {
  df <- df %>%
    mutate(Significant = padj < 0.05 & abs(log2FoldChange) > 1)
  
  y_range <- range(df$log2FoldChange, na.rm = TRUE)
  y_lower <- y_range[1] - 1
  y_upper <- y_range[2]
  
  p <- ggplot(df, aes(x = log10(baseMean + 1), y = log2FoldChange)) +
    geom_point(aes(color = Significant), size = 1.1, alpha = 1) +
    scale_color_manual(
      values = c("FALSE" = "grey80", "TRUE" = sig_color),
      labels = c("Not Significant", "Significant")
    ) +
    geom_hline(yintercept = 0, linetype = "dashed", color = "black") +
    coord_cartesian(ylim = c(y_lower, y_upper)) +
    labs(
      x = "Average Expression",
      y = "Log2Fold Change",
      color = "p_adj value"
    ) +
    theme_bw() +
    theme(
      plot.title = element_blank(),
      axis.title = element_text(size = 14),
      axis.text  = element_text(size = 12),
      legend.position = c(0.98, 0.07),
      legend.justification = c("right", "bottom"),
      legend.background = element_blank(),
      legend.key = element_blank(),
      legend.title = element_text(size = 12),
      legend.text  = element_text(size = 12),
      legend.key.size = unit(0.5, "cm"),
      panel.grid.major = element_line(color = "grey90"),
      panel.border = element_rect(color = "black", linewidth = 0.5)
    )
  
  ggsave(outfile, p, width = 5, height = 4, useDingbats = FALSE)
  message("[SAVED] ", outfile)
  
  # Return summary count
  n_sig <- sum(df$Significant, na.rm = TRUE)
  return(n_sig)
}

# -------------------------------------------------------------------
# Loop through each cell type and contrast
# -------------------------------------------------------------------
summary_df <- data.frame(
  CellType = character(),
  Contrast = character(),
  Num_DE = integer(),
  stringsAsFactors = FALSE
)

for (cell in cell_types) {
  # ---- T vs UC ----
  t_file <- file.path(input_dir, paste0("DESeq2_", cell, "_Treatment_vs_Untreated.csv"))
  if (file.exists(t_file)) {
    res_T <- read_csv(t_file, show_col_types = FALSE)
    n_T <- make_MA_plot(
      res_T,
      sig_color = "#F18701",
      outfile = file.path(output_dir, paste0("MA_Treatment_vs_Untreated_", cell, ".pdf"))
    )
    summary_df <- rbind(summary_df, data.frame(CellType = cell, Contrast = "Treatment_vs_Untreated", Num_DE = n_T))
  } else {
    warning("[SKIP] File not found: ", t_file)
  }
  
  # ---- R vs UC ----
  r_file <- file.path(input_dir, paste0("DESeq2_", cell, "_Recovery_vs_Untreated.csv"))
  if (file.exists(r_file)) {
    res_R <- read_csv(r_file, show_col_types = FALSE)
    n_R <- make_MA_plot(
      res_R,
      sig_color = "#3D348B",
      outfile = file.path(output_dir, paste0("MA_Recovery_vs_Untreated_", cell, ".pdf"))
    )
    summary_df <- rbind(summary_df, data.frame(CellType = cell, Contrast = "Recovery_vs_Untreated", Num_DE = n_R))
  } else {
    warning("[SKIP] File not found: ", r_file)
  }
}

# -------------------------------------------------------------------
# Save DE summary table
# -------------------------------------------------------------------
summary_file <- file.path(output_dir, "Summary_DEG_counts.csv")
write_csv(summary_df, summary_file)
message("[SUMMARY SAVED] ", summary_file)

print(summary_df)
