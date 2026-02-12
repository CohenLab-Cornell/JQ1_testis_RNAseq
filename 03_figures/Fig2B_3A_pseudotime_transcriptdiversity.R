#!/usr/bin/env Rscript
# ============================================================
# Title: Figures 2B & 3A – Transcript diversity across pseudotime
# Author: Stephanie Tanis
# ============================================================
# Description:
#   Plots transcript diversity (nFeature_RNA, saturation-corrected)
#   along Slingshot pseudotime for Treatment and Recovery conditions.
#   Generates Figures 2B (Treatment phase) and 3A (Recovery phase),
#   plus an optional Supplementary stacked cell-type barplot.
# ============================================================

suppressPackageStartupMessages({
  library(Seurat)
  library(dplyr)
  library(ggplot2)
  library(zoo)
  library(patchwork)
  library(viridis)
  library(gridExtra)
})
source("analysis/plotting_theme.R")

# ---- Load pseudotime-annotated object ----
sce_path <- "results/pseudotime/JQ1_germ_with_pseudotime.rds"
JQ1_germ <- readRDS(sce_path)

meta <- JQ1_germ@meta.data %>%
  select(orig.ident, condition, pseudotime, nFeature_RNA, celltype_refined)

# ---- Load saturation correction ----
sat_file <- "data/saturation.xlsx"
if (file.exists(sat_file)) {
  sat_df <- readxl::read_excel(sat_file)
  colnames(sat_df) <- c("orig.ident", "saturation_value")
  meta <- meta %>% left_join(sat_df, by = "orig.ident")
} else {
  meta$saturation_value <- 1  # fallback if no file
}

# ---- Calculate adjusted transcript diversity ----
meta <- meta %>%
  mutate(adjusted_nFeature_RNA = nFeature_RNA / (saturation_value * 100)) %>%
  filter(!is.na(pseudotime), !is.na(condition))

# ============================================================
# Helper function: sliding average ± 95% CI
# ============================================================
calc_sliding_avg <- function(df, k = 500) {
  df <- df %>% arrange(desc(pseudotime))
  df$mean <- rollmean(df$adjusted_nFeature_RNA, k = k, fill = NA, align = "center")
  df$sd <- rollapply(df$adjusted_nFeature_RNA, k = k, FUN = sd, fill = NA, align = "center")
  df$se <- df$sd / sqrt(k)
  df$ci_low <- df$mean - 1.96 * df$se
  df$ci_high <- df$mean + 1.96 * df$se
  df
}

# ============================================================
# 1 Figure 2B – Treatment phase
# ============================================================
treat_conditions <- c("Untreated", "Vehicle-Treated", "Treatment")
treat_colors <- condition_colors[treat_conditions]

df_treat <- meta %>% filter(condition %in% treat_conditions)
df_treat <- df_treat %>% group_by(condition) %>% group_modify(~calc_sliding_avg(.x))

p_treat <- ggplot(df_treat, aes(x = pseudotime, y = mean, color = condition, fill = condition)) +
  geom_ribbon(aes(ymin = ci_low, ymax = ci_high), alpha = 0.3, linetype = "blank") +
  geom_line(size = 1.2) +
  scale_x_reverse() +
  scale_color_manual(values = treat_colors, labels = c("UC", "VC-T", "T")) +
  scale_fill_manual(values = treat_colors, labels = c("UC", "VC-T", "T")) +
  labs(x = NULL, y = "Smoothed Transcript Diversity", title = "Treatment Phase") +
  theme_classic(base_size = 14) +
  theme(
    legend.position = c(0.95, 1.05),
    legend.justification = c(1, 1),
    legend.title = element_blank()
  )

pdf("/location/of/files/figures/Fig2B_TranscriptDiversity_Treatment.pdf", width = 7, height = 5)
print(p_treat)
dev.off()
message("[Fig 2B] Treatment pseudotime plot saved.")

# ============================================================
# 2 Figure 3A – Recovery phase
# ============================================================
recov_conditions <- c("Untreated", "Vehicle-Recovery", "Recovery")
recov_colors <- condition_colors[recov_conditions]

df_recov <- meta %>% filter(condition %in% recov_conditions)
df_recov <- df_recov %>% group_by(condition) %>% group_modify(~calc_sliding_avg(.x))

p_recov <- ggplot(df_recov, aes(x = pseudotime, y = mean, color = condition, fill = condition)) +
  geom_ribbon(aes(ymin = ci_low, ymax = ci_high), alpha = 0.3, linetype = "blank") +
  geom_line(size = 1.2) +
  scale_x_reverse() +
  scale_color_manual(values = recov_colors, labels = c("UC", "VC-R", "R")) +
  scale_fill_manual(values = recov_colors, labels = c("UC", "VC-R", "R")) +
  labs(x = NULL, y = "Smoothed Transcript Diversity", title = "Recovery Phase") +
  theme_classic(base_size = 14) +
  theme(
    legend.position = c(0.95, 1.05),
    legend.justification = c(1, 1),
    legend.title = element_blank()
  )

pdf("/location/of/files/figures/Fig3A_TranscriptDiversity_Recovery.pdf", width = 7, height = 5)
print(p_recov)
dev.off()
message("[Fig 3A] Recovery pseudotime plot saved.")

# ============================================================
# 3 Optional Supplementary: stacked bar of cell-type proportions
# ============================================================
interval <- 1
meta <- meta %>%
  mutate(pseudotime_bin = cut(pseudotime, breaks = seq(0, max(pseudotime), by = interval), include.lowest = TRUE))

cell_summary <- meta %>%
  group_by(pseudotime_bin, celltype_refined) %>%
  summarise(count = n(), .groups = "drop_last") %>%
  mutate(prop = count / sum(count)) %>%
  filter(!is.na(prop))

cell_colors <- c(
  "Spermatogonia" = viridis(4)[4],
  "Spermatocytes" = viridis(4)[3],
  "Spermatids" = viridis(4)[2],
  "Spermatozoa" = viridis(4)[1]
)

p_cells <- ggplot(cell_summary, aes(x = pseudotime_bin, y = prop, fill = celltype_refined)) +
  geom_bar(stat = "identity", position = "fill") +
  scale_fill_manual(values = cell_colors) +
  scale_y_continuous(labels = scales::percent, limits = c(0, 1)) +
  labs(x = NULL, y = NULL) +
  theme_classic(base_size = 12) +
  theme(axis.text.x = element_blank(), axis.ticks.x = element_blank()) +
  theme_legend_publication

pdf("/location/of/files/figures/Supp_Fig_Pseudotime_CellTypeProportions.pdf", width = 7, height = 2)
print(p_cells)
dev.off()
message("[Supplementary] Cell-type proportion plot saved.")

# ============================================================
# End of script
# ============================================================
message("[DONE] Figures 2B & 3A pseudotime transcript diversity generated.")
