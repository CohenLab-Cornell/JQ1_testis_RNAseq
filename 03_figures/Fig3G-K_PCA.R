#!/usr/bin/env Rscript
# ============================================================
# PCA plots for individual germ cell stages (rerun PCA per subset)
# No title, no legend; per-condition ellipse check; added white-space margins
# ============================================================

suppressPackageStartupMessages({
  library(Seurat)
  library(ggplot2)
  library(dplyr)
})

# --- Define custom colors ---
custom_colors <- c(
  "Treatment" = "#F18701",
  "Treatment Control" = "#F7B801",
  "Recovery" = "#3D348B",
  "Recovery Control" = "#7678ED",
  "Untreated" = "#000000"
)

# --- Function to generate PCA plot for a subset ---
make_pca_subset_plot <- function(seurat_obj, subset_name, outfile) {
  message("[INFO] Running PCA and generating plot for ", subset_name)
  
  # Subset by stage
  obj_subset <- subset(seurat_obj, subset = res.0.9_cells == subset_name)
  
  # Run PCA fresh on this subset
  obj_subset <- RunPCA(obj_subset, features = VariableFeatures(obj_subset), verbose = FALSE)
  
  # Calculate % variance explained
  sdev <- Stdev(obj_subset, "pca")
  var_exp <- (sdev^2 / sum(sdev^2)) * 100
  pc1_var <- round(var_exp[1], 2)
  pc2_var <- round(var_exp[2], 2)
  
  # Extract PCA coordinates
  pca_coords <- Embeddings(obj_subset, "pca")
  
  # Combine PCA coordinates with metadata
  pca_metadata <- as.data.frame(pca_coords)
  pca_metadata$condition  <- obj_subset$condition
  pca_metadata$library_id <- obj_subset$orig.ident
  
  # Compute per-library centroids
  library_centroids <- pca_metadata %>%
    group_by(library_id) %>%
    summarise(
      PC_1 = mean(PC_1),
      PC_2 = mean(PC_2),
      condition = first(condition)
    ) %>%
    ungroup()
  
  # Calculate axis ranges to add white space
  x_range <- range(library_centroids$PC_1, na.rm = TRUE)
  y_range <- range(library_centroids$PC_2, na.rm = TRUE)
  x_pad <- 0.15 * diff(x_range)
  y_pad <- 0.15 * diff(y_range)
  
  # Base plot with subtle gray gridlines and white space
  p <- ggplot(library_centroids, aes(x = PC_1, y = PC_2, color = condition)) +
    geom_point(size = 5) +
    theme_bw() +
    xlab(paste0("PC1 (", pc1_var, "%)")) +
    ylab(paste0("PC2 (", pc2_var, "%)")) +
    scale_color_manual(values = custom_colors) +
    coord_cartesian(
      xlim = c(x_range[1] - x_pad, x_range[2] + x_pad),
      ylim = c(y_range[1] - y_pad, y_range[2] + y_pad),
      expand = TRUE
    ) +
    theme(
      plot.title = element_blank(),
      legend.position = "none",
      axis.title = element_text(size = 18),
      axis.text = element_text(size = 18),
      panel.grid.major = element_line(color = "grey90", linewidth = 0.3),
      panel.grid.minor = element_line(color = "grey95", linewidth = 0.2),
      panel.border = element_rect(color = "black", linewidth = 0.5)
    )
  
  # ---- Conditional ellipse drawing per condition ----
  condition_counts <- library_centroids %>%
    count(condition, name = "n")
  
  eligible_conditions <- condition_counts %>%
    filter(n >= 3) %>%
    pull(condition)
  
  if (length(eligible_conditions) > 0) {
    suppressWarnings({
      p <- p + stat_ellipse(
        data = library_centroids %>% filter(condition %in% eligible_conditions),
        aes(group = condition, color = condition),
        linetype = "dashed", linewidth = 0.6
      )
    })
  } else {
    message("[WARN] No conditions with ≥3 replicates — skipping ellipses for ", subset_name)
  }
  
  # Save
  pdf(outfile, width = 3, height = 3.5)
  print(p)
  dev.off()
  
  message("[OK] Saved PCA plot for ", subset_name, " → ", outfile)
}

# --- Run for each stage ---
output_dir <- "/local/storage/JQ1/JQ1-R-Outputs/plots_qc_Nov2025"
dir.create(output_dir, recursive = TRUE, showWarnings = FALSE)

make_pca_subset_plot(JQ1_merged_all, "Spermatogonia",  file.path(output_dir, "PCA_plot_JQ1_Spermatogonia.pdf"))
make_pca_subset_plot(JQ1_merged_all, "Spermatocytes",  file.path(output_dir, "PCA_plot_JQ1_Spermatocytes.pdf"))
make_pca_subset_plot(JQ1_merged_all, "Round Spermatids", file.path(output_dir, "PCA_plot_JQ1_Spermatids.pdf"))
make_pca_subset_plot(JQ1_merged_all, "Spermatozoa",    file.path(output_dir, "PCA_plot_JQ1_Spermatozoa.pdf"))

make_pca_subset_plot(JQ1_merged_all, "Leydig",  file.path(output_dir, "PCA_plot_JQ1_Leydig.pdf"))
make_pca_subset_plot(JQ1_merged_all, "Macrophage",  file.path(output_dir, "PCA_plot_JQ1_Macrophage.pdf"))
make_pca_subset_plot(JQ1_merged_all, "Myoid", file.path(output_dir, "PCA_plot_JQ1_Myoid.pdf"))
make_pca_subset_plot(JQ1_merged_all, "Sertoli",    file.path(output_dir, "PCA_plot_JQ1_Sertoli.pdf"))


# --- Function to generate PCA plot for all cells ---
make_pca_allcells_plot <- function(seurat_obj, outfile) {
  message("[INFO] Running PCA and generating plot for all cells")
  
  # Run PCA (skip if already computed)
  if (!"pca" %in% names(seurat_obj@reductions)) {
    seurat_obj <- RunPCA(seurat_obj, features = VariableFeatures(seurat_obj), verbose = FALSE)
  }
  
  # Calculate % variance explained
  sdev <- Stdev(seurat_obj, "pca")
  var_exp <- (sdev^2 / sum(sdev^2)) * 100
  pc1_var <- round(var_exp[1], 2)
  pc2_var <- round(var_exp[2], 2)
  
  # Extract PCA coordinates
  pca_coords <- Embeddings(seurat_obj, "pca")
  
  # Combine PCA coordinates with metadata
  pca_metadata <- as.data.frame(pca_coords)
  pca_metadata$condition  <- seurat_obj$condition
  pca_metadata$library_id <- seurat_obj$orig.ident
  
  # Compute per-library centroids
  library_centroids <- pca_metadata %>%
    group_by(library_id) %>%
    summarise(
      PC_1 = mean(PC_1),
      PC_2 = mean(PC_2),
      condition = first(condition)
    ) %>%
    ungroup()
  
  # Calculate axis ranges to add white space
  x_range <- range(library_centroids$PC_1, na.rm = TRUE)
  y_range <- range(library_centroids$PC_2, na.rm = TRUE)
  x_pad <- 0.15 * diff(x_range)
  y_pad <- 0.15 * diff(y_range)
  
  # Base plot with faint gridlines and white space
  p <- ggplot(library_centroids, aes(x = PC_1, y = PC_2, color = condition)) +
    geom_point(size = 6) +
    theme_bw() +
    xlab(paste0("PC1 (", pc1_var, "%)")) +
    ylab(paste0("PC2 (", pc2_var, "%)")) +
    scale_color_manual(values = custom_colors) +
    coord_cartesian(
      xlim = c(x_range[1] - x_pad, x_range[2] + x_pad),
      ylim = c(y_range[1] - y_pad, y_range[2] + y_pad),
      expand = TRUE
    ) +
    theme(
      plot.title = element_blank(),
      legend.position = "none",
      axis.title = element_text(size = 22),
      axis.text = element_text(size = 22),
      panel.grid.major = element_line(color = "grey90", linewidth = 0.3),
      panel.grid.minor = element_line(color = "grey95", linewidth = 0.2),
      panel.border = element_rect(color = "black", linewidth = 0.5)
    )
  
  # ---- Conditional ellipse drawing per condition ----
  condition_counts <- library_centroids %>%
    count(condition, name = "n")
  
  eligible_conditions <- condition_counts %>%
    filter(n >= 3) %>%
    pull(condition)
  
  if (length(eligible_conditions) > 0) {
    suppressWarnings({
      p <- p + stat_ellipse(
        data = library_centroids %>% filter(condition %in% eligible_conditions),
        aes(group = condition, color = condition),
        linetype = "dashed", linewidth = 0.6
      )
    })
  } else {
    message("[WARN] No conditions with ≥3 replicates — skipping ellipses")
  }
  
  # Save
  pdf(outfile, width = 6, height = 6)
  print(p)
  dev.off()
  
  message("[OK] Saved PCA plot for all cells → ", outfile)
}

make_pca_allcells_plot(
  JQ1_merged_all,
  file.path(output_dir, "PCA_plot_JQ1_AllCells.pdf")
)


# PCA Plot -------------------------
my_cols <- c("#F18701","#F7B801","#3D348B", "#7678ED", "#000000")
# Example: Add metadata for library identification
JQ1_merged_all$library_id <- JQ1_merged_all$orig.ident  # or another column identifying libraries
# Extract PCA coordinates
pca_coords <- Embeddings(JQ1_merged_all, "pca")

# Combine PCA coordinates with metadata
pca_metadata <- as.data.frame(pca_coords)
pca_metadata$condition <- JQ1_merged_all$condition
pca_metadata$library_id <- JQ1_merged_all$library_id

# Example metadata with conditions
condition_metadata <- pca_metadata[, c("library_id", "condition")]

# Ensure unique library_id rows with condition
condition_metadata <- unique(condition_metadata)

# Merge condition metadata with centroids
library_centroids <- aggregate(cbind(PC_1, PC_2) ~ library_id, data = pca_metadata, mean)
library_centroids <- merge(library_centroids, condition_metadata, by = "library_id")

custom_colors <- c("Treatment" = "#F18701",   
                   "Treatment Control" = "#F7B801",  
                   "Recovery" = "#3D348B",   
                   "Recovery Control" = "#7678ED",   
                   "Untreated" = "#000000")   

p8 <- ggplot(data = library_centroids, aes(x = PC_1, y = PC_2, color = condition, shape = batch)) +
  geom_point(size = 5) +  # Size of the centroids
  theme_bw() +
  ggtitle("") +
  labs(color = "Condition Group", shape = "Sequencing Batch") +  # Add shape legend title
  xlab("PC1 (31.35%)") +
  ylab("PC2 (15.01%)") +
  scale_color_manual(values = custom_colors,
                     breaks = c("Treatment", "Treatment Control", "Recovery", "Recovery Control", "Untreated")) +
  scale_shape_manual(values = c(16, 17, 18)) +  # Specify shapes for batches, e.g., circle, triangle, diamond
  theme(
    plot.title = element_text(size = 20, face = "plain"),
    axis.title = element_text(size = 18),
    axis.text = element_text(size = 18),
    legend.title = element_text(size = 18),
    legend.text = element_text(size = 18)
  )

pdf("/location/of/files/results/PCA_plot_JQ1_alldots.pdf", w=8, h=6)
p8
dev.off()
