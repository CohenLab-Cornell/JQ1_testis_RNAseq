#!/usr/bin/env Rscript

# ============================================================
# Fig 3B: Healing metric (% of T vs U DE genes still DE in R)
# Exports:
#   - Healing_metric_summary_Fig2B.csv
#   - Healing_metric_barplot_Fig2B.pdf
#   - gene_lists/{celltype}_healed.csv
#   - gene_lists/{celltype}_unhealed_up.csv
#   - gene_lists/{celltype}_unhealed_down.csv
# ============================================================

suppressPackageStartupMessages({
  library(tidyverse)
})

# ---- Parameters ----
indir  <- "/location/of/files/results/de_outputs_pseudobulk"
outdir <- "/location/of/files/results/plots_qc"
dir.create(outdir, showWarnings = FALSE, recursive = TRUE)
dir.create(file.path(outdir, "gene_lists"), showWarnings = FALSE)

cell_types <- c("Spermatogonia","Spermatocytes","Spermatids",
                "Spermatozoa","Somatic")

# ---- Helper ----
read_de <- function(path) read_csv(path, show_col_types = FALSE) |>
  mutate(gene = tolower(gene))

# ---- Collect metrics ----
metrics <- tibble()

for (ct in cell_types) {
  file_T <- file.path(indir, paste0("DE_", ct, "__T_vs_U.csv"))
  file_R <- file.path(indir, paste0("DE_", ct, "__R_vs_U.csv"))
  
  if (!file.exists(file_T) | !file.exists(file_R)) {
    warning("Missing files for ", ct)
    next
  }
  
  de_T <- read_de(file_T)
  de_R <- read_de(file_R)
  
  # significant DE
  sig_T <- de_T |> filter(!is.na(padj) & padj < 0.05 & abs(log2FoldChange) > 0.5)
  sig_R <- de_R |> filter(!is.na(padj) & padj < 0.05 & abs(log2FoldChange) > 0.5)
  
  total_T <- nrow(sig_T)
  if (total_T == 0) next
  
  still_DE <- sig_T |> filter(gene %in% sig_R$gene)
  healed   <- setdiff(sig_T$gene, sig_R$gene)
  
  still_DE_up   <- still_DE |> filter(log2FoldChange > 0.5)
  still_DE_down <- still_DE |> filter(log2FoldChange < -0.5)
  
  # ---- Export gene lists ----
  out_gene_dir <- file.path(outdir, "gene_lists")
  write_csv(tibble(gene = healed),
            file.path(out_gene_dir, paste0(ct, "_healed.csv")))
  write_csv(tibble(gene = still_DE_up$gene),
            file.path(out_gene_dir, paste0(ct, "_unhealed_up.csv")))
  write_csv(tibble(gene = still_DE_down$gene),
            file.path(out_gene_dir, paste0(ct, "_unhealed_down.csv")))
  
  # ---- Summary numbers ----
  n_healed   <- length(healed)
  n_up       <- nrow(still_DE_up)
  n_down     <- nrow(still_DE_down)
  n_unhealed <- n_up + n_down
  
  pct_healed <- 100 * n_healed / total_T
  pct_up     <- 100 * n_up / total_T
  pct_down   <- 100 * n_down / total_T
  
  metrics <- bind_rows(metrics, tibble(
    cell_type         = ct,
    total_T_DE        = total_T,
    healed_n          = n_healed,
    unhealed_n        = n_unhealed,
    unhealed_up_n     = n_up,
    unhealed_down_n   = n_down,
    healed_pct        = pct_healed,
    unhealed_pct      = 100 - pct_healed,
    unhealed_up_pct   = pct_up,
    unhealed_down_pct = pct_down
  ))
  
  message("[✓] Exported gene lists for ", ct)
}

# ---- Export summary ----
out_csv <- file.path(outdir, "Healing_metric_summary_Fig2B.csv")
write_csv(metrics, out_csv)
message("[Saved] Summary table: ", out_csv)

# ---- Reshape for plot ----
plot_df <- metrics |>
  select(cell_type, healed_pct, unhealed_up_pct, unhealed_down_pct) |>
  pivot_longer(-cell_type,
               names_to = "category", values_to = "percent") |>
  mutate(category = factor(category,
                           levels = c("unhealed_down_pct","unhealed_up_pct","healed_pct"),
                           labels = c("Down (unhealed)", "Up (unhealed)", "Healed")))

# ---- Plot ----
p <- ggplot(plot_df, aes(x = cell_type, y = percent, fill = category)) +
  geom_bar(stat = "identity", width = 0.7, color = "black") +
  scale_fill_manual(values = c(
    "Down (unhealed)" = "#A098E0",
    "Up (unhealed)"   = "#3D348B",
    "Healed"          = "#FFFFFF"
  )) +
  theme_bw() +
  coord_cartesian(ylim = c(0, 100)) +
  labs(x = "Cell Type", y = "% of DE Genes (T vs U)", fill = "",
       title = "Proportion of DE Genes Healed after Recovery (Fig 2B)") +
  theme(
    plot.title = element_text(size = 20),
    axis.title = element_text(size = 18),
    axis.text = element_text(size = 16),
    legend.text = element_text(size = 16),
    panel.border = element_rect(color = "black", fill = NA, size = 1),
    panel.grid.major = element_blank(),
    panel.grid.minor = element_blank()
  ) +
  geom_text(
    data = metrics,
    aes(x = cell_type,
        y = healed_pct / 2 + unhealed_up_pct + unhealed_down_pct,
        label = paste0(round(healed_pct, 1), "%")),
    color = "black", size = 4
  )

# ---- Save ----
out_pdf <- file.path(outdir, "Healing_metric_barplot_Fig3B.pdf")
ggsave(out_pdf, p, width = 8, height = 6, device = cairo_pdf)
message("[Saved] Barplot: ", out_pdf)
