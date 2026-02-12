library(glmmTMB)
library(broom.mixed)
library(dplyr)
library(ggplot2)
library(tibble)
library(purrr)

# ------------------------
# Input datasets
# ------------------------
dat_T <- tribble(
  ~mouse_id, ~condition, ~univalent_cells, ~total_cells,
  "UC10A", "UC-T", 9, 19,
  "UC10B", "UC-T", 8, 19,
  "UC10C", "UC-T", 8, 25,
  "3WTC1", "VC-T", 2, 9,
  "3WTC2", "VC-T", 16, 44,
  "3WTC3", "VC-T", 6, 17,
  "3WT1",  "T", 14, 22,
  "3WT2",  "T", 12, 18,
  "3WT3",  "T", 13, 23,
  "3WT10", "T", 10, 10
)

dat_R <- tribble(
  ~mouse_id, ~condition, ~univalent_cells, ~total_cells,
  "UC15F", "UC-R", 5, 13,
  "UC15G", "UC-R", 7, 12,
  "UC15H", "UC-R", 14, 29,
  "3WRC1", "VC-R", 4, 27,
  "3WRC2", "VC-R", 6, 23,
  "3WRC3", "VC-R", 4, 7,
  "3WR3",  "R", 25, 40,
  "3WR10", "R", 22, 43,
  "3WR11", "R", 16, 30
)

dat_ER <- tribble(
  ~mouse_id, ~condition, ~univalent_cells, ~total_cells,
  "UC34A", "UC-ER", 6, 22,
  "UC34B", "UC-ER", 1, 4,
  "UC34C", "UC-ER", 5, 13,
  "TCD1", "VC-ER", 6, 24,
  "TCD2", "VC-ER", 8, 42,
  "TCD3", "UC-ER", 2, 27,
  "TD1", "ER", 3, 30,
  "TD2", "ER", 4, 38,
  "TD3", "ER", 3, 30
)

dat_F1 <- tribble(
  ~mouse_id, ~condition, ~univalent_cells, ~total_cells,
  "UC7B", "UC-F1", 8, 26,
  "UC7C", "UC-F1", 10, 22,
  "UC7E", "UC-F1", 7, 12,
  "RCB34", "VC-F1", 4, 18,
  "TCB36B", "VC-F1", 1, 3,
  "RCB12B", "VC-F1", 4, 10,
  "TB24A", "F1", 9, 21,
  "TB34A", "F1", 2, 5,
  "RB41A", "F1", 4, 5,
  "TB43B", "F1", 4, 33
)

# ------------------------
# Function to run GLMM + tidy results
# ------------------------
run_glmm <- function(df, cohort_label) {
  # Explicitly set the UC- condition as the reference
  ref_level <- grep("^UC-", unique(df$condition), value = TRUE)
  if (length(ref_level) == 0) stop("No UC- condition found in dataset.")
  
  df$condition <- relevel(factor(df$condition), ref = ref_level)
  
  fit <- glmmTMB(
    cbind(univalent_cells, total_cells - univalent_cells) ~ condition + (1 | mouse_id),
    family = binomial(link = "logit"),
    data = df
  )
  
  broom.mixed::tidy(fit, effects = "fixed") %>%
    filter(term != "(Intercept)") %>%
    mutate(
      OR = exp(estimate),
      CI_low = exp(estimate - 1.96 * std.error),
      CI_high = exp(estimate + 1.96 * std.error),
      term = gsub("condition", "", term),
      Reference = ref_level,
      Cohort = cohort_label
    )
}


# ------------------------
# Run models for all cohorts
# ------------------------
res_T  <- run_glmm(dat_T, "Treatment")
res_R  <- run_glmm(dat_R, "Recovery")
res_ER <- run_glmm(dat_ER, "Extended Recovery")
res_F1 <- run_glmm(dat_F1, "F1")

# Combine
res_all <- bind_rows(res_T, res_R, res_ER, res_F1)

# Save table
write.csv(res_all, "/local/storage/JQ1/JQ1-R-Outputs/univalent_odds_ratios_all.csv", row.names = FALSE)

library(ggplot2)
library(dplyr)

library(ggplot2)
library(dplyr)

# ------------------------------------------
# Define consistent color palette
# ------------------------------------------
custom_colors <- c(
  "VC-T"  = "#F4AB16",
  "T"     = "#EB721B",
  "VC-R"  = "#5D5EA8",
  "R"     = "#2D2279",
  "VC-ER" = "#9ECFE0",
  "ER"    = "#4682B4",
  "VC-F1" = "#6A994E",
  "F1"    = "#386641"
)

# ------------------------------------------
# Reverse order for all plots (F1 → VC-T)
# ------------------------------------------
res_all$term <- factor(
  res_all$term,
  levels = rev(c("VC-T", "T", "VC-R", "R", "VC-ER", "ER", "VC-F1", "F1"))
)

# ------------------------------------------
# Plot 1: Full (VC + treatments)
# ------------------------------------------
p_full <- ggplot(res_all, aes(x = term, y = OR, color = term)) +
  geom_point(size = 4) +
  geom_errorbar(aes(ymin = CI_low, ymax = CI_high),
                width = 0.2, linewidth = 0.8) +
  geom_hline(yintercept = 1, linetype = "dashed", color = "gray40") +
  scale_y_log10() +
  scale_color_manual(values = custom_colors) +
  coord_flip() +
  theme_bw() +
  labs(
    y = "Odds Ratio (vs UC control)",
    x = NULL
  ) +
  theme(
    axis.text = element_text(size = 13),
    axis.title = element_text(size = 15),
    legend.position = "none",
    panel.grid.minor = element_blank(),
    panel.grid.major.y = element_blank()
  )

ggsave(
  "/local/storage/JQ1/JQ1-R-Outputs/univalent_Nov2025/OddsRatio_GLMM_Full_Reversed.pdf",
  p_full, width = 5.5, height = 3.5, useDingbats = FALSE
)

# ------------------------------------------
# Plot 2: Treatments only (no VC)
# ------------------------------------------
res_treat <- res_all %>%
  filter(term %in% c("T", "R", "ER", "F1")) %>%
  mutate(term = factor(term, levels = rev(c("T", "R", "ER", "F1"))))

p_treat <- ggplot(res_treat, aes(x = term, y = OR, fill = term)) +
  geom_point(size = 4, shape = 21, color = "black", stroke = 0.3) +
  geom_errorbar(aes(ymin = CI_low, ymax = CI_high),
                width = 0.25, color = "gray30", linewidth = 0.8) +
  geom_hline(yintercept = 1, linetype = "dashed", color = "gray40") +
  scale_y_log10() +
  scale_fill_manual(values = custom_colors) +
  coord_flip() +
  theme_bw() +
  labs(
    y = "Odds Ratio (vs UC control)",
    x = NULL
  ) +
  theme(
    axis.text = element_text(size = 13),
    axis.title = element_text(size = 15),
    panel.grid.minor = element_blank(),
    panel.grid.major.y = element_blank(),
    legend.position = "none"
  )

ggsave(
  "/local/storage/JQ1/JQ1-R-Outputs/univalent_Nov2025/OddsRatio_GLMM_TreatmentsOnly_Reversed.pdf",
  p_treat, width = 4, height = 3, useDingbats = FALSE
)

# ------------------------------------------
# Plot 3: Short summary (same colors, reversed order)
# ------------------------------------------
p_short <- ggplot(res_all %>% filter(term %in% names(custom_colors)),
                  aes(x = term, y = OR, fill = term)) +
  geom_col(width = 0.6, color = "black", linewidth = 0.3) +
  geom_hline(yintercept = 1, linetype = "dashed", color = "gray40") +
  scale_fill_manual(values = custom_colors) +
  scale_y_log10() +
  coord_flip() +
  theme_bw() +
  labs(
    y = "Odds Ratio (vs UC control)",
    x = NULL
  ) +
  theme(
    axis.text = element_text(size = 13),
    axis.title = element_text(size = 15),
    legend.position = "none",
    panel.grid.minor = element_blank(),
    panel.grid.major.y = element_blank()
  )

ggsave(
  "/local/storage/JQ1/JQ1-R-Outputs/univalent_Nov2025/OddsRatio_GLMM_ShortGraph_Reversed.pdf",
  p_short, width = 4.5, height = 3, useDingbats = FALSE
)

# ------------------------------------------------------------
# 1. Enter data for each cohort
# ------------------------------------------------------------
dat_T_ch <- tribble(
  ~mouse_id, ~condition, ~univalent_cells, ~total_cells,
  "UC10A", "UC-T", 0, 15,
  "UC10B", "UC-T", 0, 18,
  "UC10C", "UC-T", 0, 16,
  "UC10D", "UC-T", 0, 14,
  "UC10E", "UC-T", 0, 16,
  "3WTC1", "VC-T", 0, 28,
  "3WTC2", "VC-T", 1, 30,
  "3WTC3", "VC-T", 0, 32,
  "3WT2",  "T", 1, 10,
  "3WT3",  "T", 2, 17,
  "3WT10", "T", 0, 32,
  "3WT11", "T", 2, 30
)

dat_R_ch <- tribble(
  ~mouse_id, ~condition, ~univalent_cells, ~total_cells,
  "UC15F", "UC-R", 0, 3,
  "CU15G", "UC-R", 0, 16,
  "UC15H", "UC-R", 0, 10,
  "UC15I", "UC-R", 0, 15,
  "3WRC2", "VC-R", 1, 31,
  "3WRC3", "VC-R", 0, 28,
  "3WRC1", "VC-R", 1, 30,
  "3WR1",  "R", 1, 31,
  "3WR10", "R", 1, 30,
  "3WR11", "R", 0, 32
)

dat_ER_ch <- tribble(
  ~mouse_id, ~condition, ~univalent_cells, ~total_cells,
  "UC34A", "UC-ER", 2, 46,
  "UC34C", "UC-ER", 0, 30,
  "UC34E", "UC-ER", 0, 30,
  "TCD1", "VC-ER", 0, 58,
  "TCD2", "VC-ER", 0, 32,
  "TCD3", "VC-ER", 0, 30,
  "TD1", "ER", 0, 42,
  "TD2", "ER", 1, 30,
  "TD3", "ER", 0, 31
)

dat_F1_ch <- tribble(
  ~mouse_id, ~condition, ~univalent_cells, ~total_cells,
  "UC7A", "UC-F1", 0, 17,
  "UC7B", "UC-F1", 0, 17,
  "UC7C", "UC-F1", 0, 16,
  "UC7E", "UC-F1", 0, 18,
  "TCB13B", "VC-F1", 1, 33,
  "TCB22A", "VC-F1", 0, 31,
  "TCB45B", "VC-F1", 0, 6,
  "TB11A", "F1", 1, 30,
  "TB21A", "F1", 0, 21,
  "TB32A", "F1", 0, 30
)

# combine all datasets
dat_chiasmata <- bind_rows(dat_T_ch, dat_R_ch, dat_ER_ch, dat_F1_ch)

library(dplyr)
library(ggplot2)

# compute per-condition mean proportion ± binomial CI
summary_ch <- dat_chiasmata %>%
  group_by(condition) %>%
  summarise(
    mean_prop = sum(univalent_cells) / sum(total_cells),
    n_cells = sum(total_cells)
  ) %>%
  ungroup() %>%
  filter(!grepl("^UC-", condition))  # remove UC- groups entirely

# color palette
custom_colors <- c(
  "VC-T"  = "#F4AB16", "T"  = "#EB721B",
  "VC-R"  = "#5D5EA8", "R"  = "#2D2279",
  "VC-ER" = "#9ECFE0", "ER" = "#4682B4",
  "VC-F1" = "#6A994E", "F1" = "#386641"
)

# order reversed (F1 top → VC-T bottom)
summary_ch$condition <- factor(
  summary_ch$condition,
  levels = rev(c("VC-T","T","VC-R","R","VC-ER","ER","VC-F1","F1"))
)

# plot
p <- ggplot(summary_ch, aes(x = condition, y = mean_prop, fill = condition)) +
  geom_col(color = "black", width = 0.6) +
  geom_hline(yintercept = 0, color = "gray50") +
  scale_fill_manual(values = custom_colors) +
  coord_flip() +
  theme_bw() +
  labs(y = "Proportion of cells with univalence", x = NULL) +
  theme(
    axis.text = element_text(size = 13),
    axis.title = element_text(size = 15),
    legend.position = "none",
    panel.grid.minor = element_blank(),
    panel.grid.major.y = element_blank()
  )

ggsave(
  "/location/of/files/results/Chiasmata_BarGraph.pdf",
  p, width = 4.5, height = 3, useDingbats = FALSE
)


# ---- combine all data frames ----
dat_chiasmata <- bind_rows(dat_T_ch, dat_R_ch, dat_ER_ch, dat_F1_ch)

# ---- keep only vehicle and treatment (no UC-) ----
dat_chiasmata <- dat_chiasmata %>%
  filter(!grepl("^UC-", condition))

# ---- define comparisons ----
comparison_pairs <- list(
  c("UC-T", "T"),
  c("UC-R", "R"),
  c("UC-ER", "ER"),
  c("UC-F1", "F1"),
  c("VC-T", "T"),
  c("VC-R", "R"),
  c("VC-ER", "ER"),
  c("VC-F1", "F1")
)

# ---- function to run Fisher test per pair ----
run_fisher <- function(df, conds) {
  vc <- df %>% filter(condition == conds[1])
  tr <- df %>% filter(condition == conds[2])
  m <- matrix(c(
    sum(tr$univalent_cells), sum(tr$total_cells) - sum(tr$univalent_cells),
    sum(vc$univalent_cells), sum(vc$total_cells) - sum(vc$univalent_cells)
  ), nrow = 2, byrow = TRUE)
  test <- fisher.test(m)
  tibble(
    comparison = paste(conds, collapse = " vs "),
    p_value = test$p.value
  )
}

fisher_results <- bind_rows(lapply(comparison_pairs, run_fisher, df = dat_chiasmata))
print(fisher_results)

