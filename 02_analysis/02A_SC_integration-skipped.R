# ============================================================
# SCTransform + RPCA integration using UC1/UC2/UC3 as anchors
# ============================================================

library(Seurat)
library(future)
plan("multicore", workers = 8)  # parallelize where possible

# ---------------------------
# 1) Split by sample
# ---------------------------
obj_list <- SplitObject(JQ1_merged_all, split.by = "orig.ident")
stopifnot(length(obj_list) >= 2)

# ---------------------------
# 2) SCTransform per sample
# ---------------------------
obj_list <- lapply(obj_list, function(x) {
  DefaultAssay(x) <- "RNA"
  SCTransform(
    x,
    vars.to.regress = "percent.mt",
    verbose = FALSE,
    return.only.var.genes = FALSE  # keeps all genes for later integration
  )
})

# ---------------------------
# 3) Feature selection for integration
# ---------------------------
features <- SelectIntegrationFeatures(object.list = obj_list, nfeatures = 3000)

# Prep for RPCA (reduces runtime)
obj_list <- PrepSCTIntegration(object.list = obj_list, anchor.features = features)

# ---------------------------
# 4) Find RPCA integration anchors
# ---------------------------
refs <- which(names(obj_list) %in% c("UC1","UC2","UC3"))
if (length(refs) == 0) stop("No UC* samples found in names(obj_list).")

anchors <- FindIntegrationAnchors(
  object.list = obj_list,
  normalization.method = "SCT",
  anchor.features = features,
  reference = refs,
  reduction = "rpca",
  dims = 1:30,
  verbose = TRUE
)

# ---------------------------
# 5) Integrate datasets
# ---------------------------
JQ1_integrated <- IntegrateData(
  anchorset = anchors,
  normalization.method = "SCT",
  dims = 1:30,
  verbose = TRUE
)

DefaultAssay(JQ1_integrated) <- "integrated"

# ---------------------------
# 6) Dimensional reduction and clustering
# ---------------------------
JQ1_integrated <- RunPCA(JQ1_integrated, npcs = 30, verbose = FALSE)
JQ1_integrated <- RunUMAP(JQ1_integrated, dims = 1:30, reduction = "pca", verbose = FALSE)
JQ1_integrated <- FindNeighbors(JQ1_integrated, dims = 1:30, verbose = FALSE)
JQ1_integrated <- FindClusters(JQ1_integrated, resolution = 0.6, verbose = FALSE)

# ---------------------------
# 7) Sanity checks
# ---------------------------
p1 <- DimPlot(JQ1_integrated, group.by = "orig.ident", raster = TRUE) + ggtitle("By sample")
p2 <- DimPlot(JQ1_integrated, split.by = "condition", raster = TRUE) + ggtitle("By condition")
print(p1); print(p2)

# ---------------------------
# 8) Save # change file locations
# ---------------------------
dir.create("/location/of/files/results/processed", recursive = TRUE, showWarnings = FALSE) 
saveRDS(JQ1_integrated, "/location/of/files/results/processed/JQ1_integrated_CCA_UCref.rds")
