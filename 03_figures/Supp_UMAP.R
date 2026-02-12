library(Seurat)
library(patchwork)

# Set identities
Idents(JQ1_merged_all) <- "res.0.9_cells"

# ---- Define marker sets ----
stage_markers_germ <- list(
  "Spermatogonia" = c("Dmrt1", "Hells", "Sall4", "Kit"),
  "Spermatocytes" = c("Sycp1", "Sycp3", "Hormad1", "Setx"),
  "Round Spermatids" = c("Acrv1", "Tsga8", "Tex36", "Spaca1"),
  "Spermatozoa" = c("Prm1", "Prm2", "Tssk6", "Smcp")
)

stage_markers_somatic <- list(
  "Sertoli" = c("Cst9", "Rhox8"),
  "Leydig" = c("Cyp17a1", "Hsd3b1"),
  "Myoid" = c("Acta2", "Timp3"),
  "Macrophage" = c("Pf4", "Lyz2")
)

# ---- Output directory ----
out_dir <- "/location/of/files/results/FeatureMaps"
dir.create(out_dir, recursive = TRUE, showWarnings = FALSE)

# ---- Generate and save feature plots ----
for (celltype in names(stage_markers_germ)) {
  genes <- stage_markers[[celltype]]
  pdf(file.path(out_dir, paste0("FeaturePlot_", gsub(" ", "_", celltype), ".pdf")),
      width = 16, height = 14)
  
  print(
    FeaturePlot(
      JQ1_merged_all,
      features = genes,
      reduction = "umap",
      cols = c("grey90", "navy"),
      order = FALSE,
      pt.size = 0.05  # smaller dots
    ) &
      theme_classic(base_size = 40) +  # axes visible, no grid
      theme(
        axis.line = element_line(linewidth = 0.8),
        legend.key.height = unit(1, "cm"),       # increase legend bar height
        plot.title = element_text(size = 44, face = "italic", hjust = 0.5)
      )
  )
  
  dev.off()
}

# ---- Generate and save feature plots ----
for (celltype in names(stage_markers_somatic)) {
  genes <- stage_markers[[celltype]]
  pdf(file.path(out_dir, paste0("FeaturePlot_", gsub(" ", "_", celltype), ".pdf")),
      width = 16, height = 7)
  
  print(
    FeaturePlot(
      JQ1_merged_all,
      features = genes,
      reduction = "umap",
      cols = c("grey90", "navy"),
      order = FALSE,
      pt.size = 0.05
    ) &
      theme_classic(base_size = 40) +
      theme(
        axis.line = element_line(linewidth = 0.8),
        plot.title = element_text(size = 44, face = "italic", hjust = 0.5),
        legend.key.height = unit(1, "cm"),       # increase legend bar height
      )
  )
  
  dev.off()
}


message("[OK] All feature plots saved to: ", out_dir)
