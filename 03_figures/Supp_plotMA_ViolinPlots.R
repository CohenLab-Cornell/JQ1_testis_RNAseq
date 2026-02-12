#!/usr/bin/env Rscript
# ============================================================
# Export pseudobulked mean expression values for spermatid genes
# ============================================================

suppressPackageStartupMessages({
  library(Seurat)
  library(dplyr)
  library(data.table)
  library(tidyr)
  library(rlang)
})

# ---- User input ----
seurat_obj <- JQ1_merged_all
genes_of_interest <- c("Prm1", "Tssk2", "Fam229a", "Spem1", "Tnp1",   # BRDT-bound
                       "Tmem225", "Prss46", "Gpx4")                    # BRDT-unbound
group_var   <- "condition"      # e.g. "condition", "group"
sample_var  <- "sample_id"      # metadata column defining biological replicate
out_file <- "/location/of/files/results/Pseudobulk_Expression_Spermatids.csv"

# ---- Subset to spermatids only ----
spermatids <- subset(seurat_obj, subset = res.1.2_cells_major == "Spermatids")

# ---- Extract per-cell expression ----
expr_data <- FetchData(spermatids, vars = c(genes_of_interest, group_var, sample_var))

# ---- Compute pseudobulk averages ----
expr_long <- expr_data %>%
  pivot_longer(
    cols = all_of(genes_of_interest),
    names_to = "Gene",
    values_to = "LogNormalizedExpression"
  ) %>%
  group_by(!!sym(sample_var), !!sym(group_var), Gene) %>%
  summarise(
    MeanExpression = mean(LogNormalizedExpression, na.rm = TRUE),
    CellCount = dplyr::n(),
    .groups = "drop"
  )

# ---- Rename grouping columns to standardized names ----
colnames(expr_long)[colnames(expr_long) == sample_var] <- "Sample"
colnames(expr_long)[colnames(expr_long) == group_var]  <- "Group"

# ---- Save as .csv ----
data.table::fwrite(expr_long, out_file)
message("[OK] Saved pseudobulked expression data to: ", out_file)
