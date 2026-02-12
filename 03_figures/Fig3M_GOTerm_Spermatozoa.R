#!/usr/bin/env Rscript
suppressPackageStartupMessages({
  library(tidyverse)
  library(clusterProfiler)
  library(org.Mm.eg.db)
  library(ggplot2)
})

# --------------------------------------------------------------
# Load DESeq2 results (Spermatozoa: Treatment & Recovery)
# --------------------------------------------------------------
t_file <- "/location/of/files/DESeq2_Spermatozoa_Treatment_vs_Untreated.csv"
r_file <- "/location/of/files/DESeq2_Spermatozoa_Recovery_vs_Untreated.csv"
res_T <- read.csv(t_file)
res_R <- read.csv(r_file)

# --------------------------------------------------------------
# Identify persistent DEGs (non-recovered)
# --------------------------------------------------------------
de_T <- res_T %>% filter(padj < 0.05 & abs(log2FoldChange) > 1)
de_R <- res_R %>% filter(padj < 0.05 & abs(log2FoldChange) > 1)
still_DE <- intersect(de_T$gene, de_R$gene)
message("[INFO] ", length(still_DE), " genes remain dysregulated after recovery.")

# --------------------------------------------------------------
# GO enrichment on persistent DEGs
# --------------------------------------------------------------
ego <- enrichGO(
  gene          = still_DE,
  OrgDb         = org.Mm.eg.db,
  keyType       = "SYMBOL",
  ont           = "BP",
  pAdjustMethod = "BH",
  pvalueCutoff  = 0.05,
  qvalueCutoff  = 0.1,
  readable      = TRUE
)
ego_df <- as.data.frame(ego)

# --------------------------------------------------------------
# Select 5 key biologically relevant pathways
# --------------------------------------------------------------
selected_terms <- c(
  "oxidative phosphorylation",
  "aerobic respiration",
  "protein targeting to mitochondrion",
  "fertilization",
  "single fertilization"
)

ego_sel <- ego_df %>%
  filter(Description %in% selected_terms & Count >= 5) %>%  # drop tiny sets
  arrange(p.adjust)

# Wrap terms (≈ one-third plot width)
wrap_go_terms <- function(term, width = 30) {
  vapply(term, function(x) paste(strwrap(x, width = width), collapse = "\n"), character(1))
}
ego_sel$Description <- wrap_go_terms(ego_sel$Description, width = 30)

# --------------------------------------------------------------
# Dot plot: publication layout
# --------------------------------------------------------------
p <- ggplot(ego_sel, aes(x = Count, y = reorder(Description, Count))) +
  geom_point(aes(color = -log10(p.adjust)), size = 8, alpha = 1) +  # uniform dot size
  scale_color_viridis_c(option = "magma", direction = -1) +
  theme_bw() +
  labs(
    x = "Gene Count",
    y = NULL,
    color = "-log10(adj p)"
  ) +
  theme(
    axis.text.y = element_text(size = 17, lineheight = 0.9),
    axis.text.x = element_text(size = 16),
    axis.title  = element_text(size = 17),
    legend.title = element_text(size = 16),
    legend.text  = element_text(size = 16),
    legend.position = "right",
    panel.border = element_rect(color = "black", linewidth = 0.6)
  )

ggsave(
  "/location/of/files/results/GO_Spermatozoa_5Key_Final.pdf",
  p, width = 7, height = 4, useDingbats = FALSE
)

message("[OK] Saved final GO dot plot → GO_Spermatozoa_5Key_Final.pdf")

# ===============================================================
# Supplementary Figure S12A
# Expanded GO plot — top 10 enriched biological processes
# ===============================================================

# Select top 10 GO terms by adjusted p-value
ego_top10 <- ego_df %>%
  arrange(p.adjust) %>%
  slice_head(n = 10)

# Wrap longer term names for readability
ego_top10$Description <- wrap_go_terms(ego_top10$Description, width = 35)

# Convert GeneRatio from character ("10/137") to numeric (10/137 = 0.073)
if (is.character(ego_top10$GeneRatio)) {
  ego_top10 <- ego_top10 %>%
    mutate(GeneRatio = sapply(strsplit(GeneRatio, "/"), function(x) as.numeric(x[1]) / as.numeric(x[2])))
}

# Create expanded GO dot plot
p_top10 <- ggplot(ego_top10, aes(x = Count, y = reorder(Description, Count))) +
  geom_point(aes(color = -log10(p.adjust), size = GeneRatio), alpha = 0.9) +
  scale_color_viridis_c(option = "magma", direction = -1) +
  scale_size_continuous(range = c(3, 9)) +
  theme_bw() +
  labs(
    x = "Gene Count",
    y = NULL,
    color = "-log10(adj p)",
    size = "Gene Ratio"
  ) +
  theme(
    axis.text.y = element_text(size = 14, lineheight = 0.9),
    axis.text.x = element_text(size = 13),
    axis.title  = element_text(size = 15),
    legend.title = element_text(size = 13),
    legend.text  = element_text(size = 12),
    panel.border = element_rect(color = "black", linewidth = 0.5),
    panel.grid.major.x = element_line(color = "grey90", linewidth = 0.4),
    panel.grid.minor = element_blank()
  )

# Save supplementary plot
ggsave(
  "/local/storage/JQ1/JQ1-R-Outputs/healing_metrics_Nov2025/GO_Spermatozoa_Top10_Supplementary.pdf",
  p_top10, width = 7, height = 8.5, useDingbats = FALSE
)

message("[OK] Saved supplementary GO dot plot → GO_Spermatozoa_Top10_Supplementary.pdf")
