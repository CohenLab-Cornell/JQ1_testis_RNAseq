#!/usr/bin/env Rscript

# ================================
# Pseudobulk DE per cell type with DESeq2
# Inputs:
#   --seurat_rds   path to Seurat object (with RNA counts)
#   --cell_col     metadata column with cell type annotations (e.g., res.1.2_cells)
#   --outdir       output directory for CSVs
#
# Example usage:
# Rscript 01_pseudobulk_DE.R \
# --seurat_rds /location/of/files/JQ1_merged_all_gc.rds \
# --cell_col res.1.2_cells \
# --outdir /location/of/files/JQ1-R-Outputs/de_outputs_pseudobulk
#
# Notes:
#   Expects per-cell metadata columns: `condition` (long names) and `orig.ident` (sample IDs).
#   Comparisons run: T vs TC, T vs U, R vs RC, R vs U, T vs R
# ================================

suppressPackageStartupMessages({
  library(Seurat)
  library(Matrix)
  library(dplyr)
  library(readr)
  library(DESeq2)
  library(optparse)
})

option_list <- list(
  make_option("--seurat_rds", type="character", help="Path to Seurat .rds"),
  make_option("--cell_col",   type="character", default="res.1.2_cells",
              help="Metadata column with cell type labels [default %default]"),
  make_option("--outdir",     type="character", help="Output directory for CSVs")
)
opt <- parse_args(OptionParser(option_list=option_list))
stopifnot(!is.null(opt$seurat_rds), !is.null(opt$outdir))

dir.create(opt$outdir, recursive = TRUE, showWarnings = FALSE)

# ---- Load ----
obj <- readRDS(opt$seurat_rds)
DefaultAssay(obj) <- "RNA"

# sanity checks
meta_needed <- c("condition","orig.ident", opt$cell_col)
missing_meta <- setdiff(meta_needed, colnames(obj@meta.data))
if (length(missing_meta) > 0) {
  stop("Missing required metadata columns: ", paste(missing_meta, collapse=", "))
}

# ---- Map conditions to short labels ----
# Long → short
cond_map <- c(
  "Treatment" = "T",
  "Treatment Control" = "TC",
  "Recovery" = "R",
  "Recovery Control" = "RC",
  "Untreated" = "U"
)

obj$condition_short <- unname(cond_map[as.character(obj$condition)])
if (any(is.na(obj$condition_short))) {
  bad <- unique(as.character(obj$condition)[is.na(obj$condition_short)])
  stop("Unmapped conditions found: ", paste(bad, collapse=", "))
}

# ---- Cell types of interest ----
cell_types <- c("Spermatogonia","Spermatocytes","Spermatids","Spermatozoa","Somatic")

# ---- helpers ----
make_pseudobulk <- function(seu, sample_col="orig.ident") {
  # sum counts per sample
  seu$.__sample__ <- seu[[sample_col]][,1,drop=TRUE]
  pb_list <- AggregateExpression(
    seu, assays="RNA", group.by=".__sample__", slot="counts", fun="sum", return.seurat=FALSE
  )
  counts <- pb_list$RNA
  # ensure integer matrix
  storage.mode(counts) <- "integer"
  counts
}

run_deseq_contrast <- function(counts, coldata, contrast_vec, min_total=10, min_samples=2) {
  # filter weakly expressed genes (simple, conservative)
  keep <- rowSums(counts) >= min_total & rowSums(counts > 0) >= min_samples
  counts <- counts[keep, , drop=FALSE]
  
  dds <- DESeqDataSetFromMatrix(countData = counts, colData = coldata, design = ~ condition_short)
  dds <- DESeq(dds, parallel = FALSE)
  res <- results(dds, contrast = contrast_vec)
  as.data.frame(res) |> tibble::rownames_to_column("gene")
}

save_results <- function(df, path) {
  df <- df |> arrange(padj, desc(abs(log2FoldChange)))
  readr::write_csv(df, path)
  message("[Saved] ", path)
}

# ---- Loop over cell types ----
all_csv_paths <- c()
for (ct in cell_types) {
  message("\n[Cell type] ", ct)
  seu_ct <- subset(obj, subset = .data[[opt$cell_col]] == ct)
  
  if (ncol(seu_ct) < 50) {
    warning("Very few cells for ", ct, " (n=", ncol(seu_ct), "). Skipping robust DE.")
    next
  }
  
  # build pseudobulk counts (genes x samples)
  counts <- make_pseudobulk(seu_ct, sample_col="orig.ident")
  
  # align colData
  samples <- colnames(counts)
  meta <- seu_ct@meta.data |> dplyr::distinct(orig.ident, condition_short)
  rownames(meta) <- meta$orig.ident
  coldata <- meta[samples, , drop=FALSE]
  coldata$condition_short <- factor(coldata$condition_short, levels=c("U","TC","RC","T","R"))
  
  # comparisons: list of (name, contrast)
  # contrast uses DESeq2 syntax: c("condition_short","LEVEL_A","LEVEL_B") => A vs B
  cmp <- list(
    "T_vs_TC" = c("condition_short","T","TC"),
    "T_vs_U"  = c("condition_short","T","U"),
    "R_vs_RC" = c("condition_short","R","RC"),
    "R_vs_U"  = c("condition_short","R","U"),
    "T_vs_R"  = c("condition_short","T","R")
  )
  
  for (nm in names(cmp)) {
    message("  - Running ", nm)
    res_df <- run_deseq_contrast(counts, coldata, cmp[[nm]])
    
    # add convenience columns for plotting later
    res_df$timepoint_group <- ifelse(grepl("^T_vs", nm), "T", "R")  # T-comps: orange; R-comps: purple
    res_df$comparison <- nm
    res_df$cell_type <- ct
    
    out_csv <- file.path(opt$outdir, paste0("DE_", ct, "__", nm, ".csv"))
    save_results(res_df, out_csv)
    all_csv_paths <- c(all_csv_paths, out_csv)
  }
}

# manifest for plotting script
manifest <- file.path(opt$outdir, "DE_manifest.txt")
writeLines(all_csv_paths, con = manifest)
message("\n[Done] Wrote ", length(all_csv_paths), " CSVs and manifest: ", manifest)
