# ============================================================
# Supplementary Figure S11A
# Variance explained summary per stage (stacked)
# ============================================================

suppressPackageStartupMessages({
  library(ggplot2)
  library(dplyr)
  library(tidyr)
})

# Manual % variance explained values
var_summary <- data.frame(
  Stage = c("Spermatogonia", "Spermatocytes", "Spermatids", "Spermatozoa"),
  PC1 = c(50.81, 60.30, 37.66, 65.91),
  PC2 = c(5.61, 12.10, 19.56, 11.66)
)

# Convert to long format
var_long <- var_summary %>%
  pivot_longer(cols = c("PC1", "PC2"), names_to = "PC", values_to = "VarExp")

# Set desired order (left to right)
var_long$Stage <- factor(var_long$Stage, 
                         levels = c("Spermatogonia", "Spermatocytes", "Spermatids", "Spermatozoa"))

# Plot stacked bar chart
p_var <- ggplot(var_long, aes(x = Stage, y = VarExp, fill = PC)) +
  geom_bar(stat = "identity", position = "stack", width = 0.9) +
  scale_fill_manual(values = c("PC1" = "#1F78B4", "PC2" = "#33A02C")) +
  theme_minimal(base_size = 18) +
  theme(
    axis.title = element_blank(),
    axis.text = element_blank(),
    axis.ticks = element_blank(),
    panel.grid.minor = element_blank(),
    legend.title = element_blank(),
    legend.position = "right"
  )

pdf("/location/of/files/results/VarianceExplained_PerStage.pdf",
    width = 2.75, height = 3.25)
print(p_var)
dev.off()


# -----------------------------
# (B) Correlation heatmap
# -----------------------------
# Calculate average expression per condition × stage
Idents(JQ1_merged_all) <- "condition"

# Define stages and conditions of interest
stages <- c("Spermatogonia","Spermatocytes","Spermatids","Spermatozoa")
conds  <- c("Treatment","Treatment Control","Recovery","Recovery Control","Untreated")

avg_expr_list <- list()

for (stage in stages) {
  obj_subset <- subset(JQ1_merged_all, subset = res.1.2_cells_major == stage)
  avg_expr <- AverageExpression(obj_subset, group.by = "condition", assays = "RNA", slot = "data")$RNA
  avg_expr <- avg_expr[, intersect(colnames(avg_expr), conds)]  # ensure consistent ordering
  colnames(avg_expr) <- paste(stage, colnames(avg_expr), sep = "_")
  avg_expr_list[[stage]] <- avg_expr
}

# Combine all stage-condition averages
avg_mat <- do.call(cbind, avg_expr_list)
avg_mat <- as.matrix(avg_mat)
cor_mat <- cor(avg_mat, method = "pearson", use = "pairwise.complete.obs")

# Plot heatmap
p1 <- pheatmap(
  cor_mat,
  color = colorRampPalette(c("white", "steelblue"))(50),
  cluster_rows = TRUE,
  cluster_cols = TRUE,
  border_color = NA,
  show_rownames = FALSE,
  show_colnames = TRUE,
  fontsize = 10,
  main = ""
)

pdf("/location/of/files/results/CorrelationHeatmap_PerStage.pdf",
    width = 5, height = 6)
p1
dev.off()
