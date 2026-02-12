#!/usr/bin/env Rscript
# ============================================================
# Healing metric: overlap of DEGs in Treatment vs Recovery
# ============================================================

suppressPackageStartupMessages({
  library(Seurat)
  library(DESeq2)
  library(tidyverse)
  library(Matrix)
})

# --- Parameters ---
stages <- c("Spermatogonia", "Spermatocytes", "Round Spermatids", "Spermatozoa")
output_dir <- "/location/of/files/results/"
raw_dir    <- file.path(output_dir, "raw_DE")
dir.create(output_dir, recursive = TRUE, showWarnings = FALSE)
dir.create(raw_dir, recursive = TRUE, showWarnings = FALSE)

custom_colors <- c(
  "Spermatogonia" = "#440154FF",
  "Spermatocytes" = "#31688EFF",
  "Round Spermatids" = "#35B779FF",
  "Spermatozoa" = "#FDE725FF",
  "Somatic Cell" = "#808080"
)

# ============================================================
# Helper: pseudobulk + DESeq2 for one stage & contrast
# ============================================================
run_deseq_by_stage <- function(seurat_obj, stage, contrast1, contrast2, raw_dir) {
  message("[INFO] Running DESeq2 for ", stage, ": ", contrast1, " vs ", contrast2)
  
  obj <- subset(
    seurat_obj,
    subset = res.0.9_cells == stage & condition %in% c(contrast1, contrast2)
  )
  
  # Quick sanity check
  md <- obj@meta.data
  message("  [QC] Cells per (condition, library_id) in this stage:")
  print(md %>% dplyr::count(condition, library_id) %>% arrange(condition, library_id))
  
  DefaultAssay(obj) <- "RNA"
  counts <- GetAssayData(obj, layer = "counts")
  meta   <- md[, c("library_id", "condition")]
  
  # Pseudobulk aggregation
  pb_counts <- t(rowsum(t(counts), group = meta$library_id))
  pb_meta   <- meta %>% distinct(library_id, condition)
  
  shared_samples <- intersect(colnames(pb_counts), pb_meta$library_id)
  if (length(shared_samples) == 0) {
    warning("  [WARN] No libraries with cells for ", stage, " (", contrast1, " vs ", contrast2, "). Skipping.")
    return(list(res = NULL, degs = data.frame()))
  }
  
  pb_counts <- pb_counts[, shared_samples, drop = FALSE]
  pb_meta   <- pb_meta[pb_meta$library_id %in% shared_samples, , drop = FALSE]
  
  message("  [QC] Libraries entering DESeq2 per condition:")
  print(table(pb_meta$condition))
  
  if (ncol(pb_counts) < 2 || length(unique(pb_meta$condition)) < 2) {
    warning("  [WARN] Too few libraries or only one condition present — skipping.")
    return(list(res = NULL, degs = data.frame()))
  }
  
  # DESeq2
  rownames(pb_meta) <- pb_meta$library_id
  dds <- DESeqDataSetFromMatrix(
    countData = round(pb_counts),
    colData   = pb_meta,
    design    = ~ condition
  )
  
  dds <- DESeq(dds)
  res <- results(dds, contrast = c("condition", contrast1, contrast2))
  res <- as.data.frame(res)
  res$gene <- rownames(res)
  res <- res %>% drop_na(padj)
  degs <- res %>% filter(padj < 0.05 & abs(log2FoldChange) > 1)
  
  # --- Save raw DESeq2 output ---
  comp_name <- paste(stage, contrast1, "vs", contrast2, sep = "_")
  out_file  <- file.path(raw_dir, paste0("DESeq2_", comp_name, ".csv"))
  write.csv(res, out_file, row.names = FALSE)
  message("[SAVED] Raw DESeq2 results → ", out_file)
  
  message("[OK] ", nrow(degs), " DEGs detected for ", stage, " (", contrast1, " vs ", contrast2, ")")
  return(list(res = res, degs = degs))
}

# ============================================================
# Main loop: compute healing metric across stages
# ============================================================
healing_df <- list()

for (stage in stages) {
  res_TU <- run_deseq_by_stage(JQ1_merged_all, stage, "Treatment", "Untreated", raw_dir)
  res_RU <- run_deseq_by_stage(JQ1_merged_all, stage, "Recovery", "Untreated", raw_dir)
  
  T_genes <- res_TU$degs$gene
  R_genes <- res_RU$degs$gene
  
  healed_genes <- setdiff(T_genes, R_genes)
  percent_healed <- ifelse(length(T_genes) == 0, NA, length(healed_genes) / length(T_genes) * 100)
  
  healing_df[[stage]] <- data.frame(
    Stage = stage,
    Total_TU_DEG = length(T_genes),
    Still_DE_in_R = length(intersect(T_genes, R_genes)),
    Healed = length(healed_genes),
    Healing_Percent = percent_healed
  )
}

healing_df <- bind_rows(healing_df)

write.csv(healing_df, file.path(output_dir, "HealingMetric_Table.csv"), row.names = FALSE)

# ============================================================
# Plot stacked bar: number of DEGs with healed vs still DE
# ============================================================

# Plot percentage of DEGs that recovered
plot_df <- healing_df %>%
  filter(Stage != "Spermatogonia") %>%
  mutate(Stage = factor(Stage,
                        levels = c("Spermatocytes",
                                   "Round Spermatids",
                                   "Spermatozoa")))

p <- ggplot(plot_df, aes(x = Stage, y = Healing_Percent, fill = Stage)) +
  geom_bar(stat = "identity", color = "black", width = 0.7) +
  geom_text(aes(label = paste0(round(Healing_Percent, 1), "%")),
            vjust = -0.5, size = 5) +
  scale_fill_manual(values = custom_colors) +
  theme_bw() +
  ylab("% of DEGs Recovered (no longer DE in Recovery vs Untreated)") +
  xlab("") +
  ylim(0, 100) +
  theme(
    axis.title = element_text(size = 16),
    axis.text  = element_text(size = 14),
    legend.position = "none",
    panel.grid.major = element_line(color = "grey90", linewidth = 0.3),
    panel.grid.minor = element_line(color = "grey95", linewidth = 0.2),
    panel.border     = element_rect(color = "black", linewidth = 0.5)
  )

pdf(file.path(output_dir, "HealingMetric_PercentRecovered.pdf"),
    width = 6, height = 4)
print(p)




message("[OK] All results and plots saved to → ", output_dir)

ggplot(healing_df, aes(y = reorder(Stage, Healing_Percent), x = Healing_Percent, fill = Stage)) +
  geom_bar(stat = "identity", width = 0.7, color = "black") +
  geom_text(aes(label = paste0(round(Healing_Percent, 1), "%")),
            hjust = -0.1, size = 5) +
  scale_x_continuous(limits = c(0, 100)) +
  scale_fill_manual(values = custom_colors) +
  theme_bw() +
  ylab("") + xlab("Percent of DEGs Recovered") +
  theme(legend.position = "none")

