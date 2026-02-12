#!/usr/bin/env Rscript
# ============================================================
# JQ1 RNA-seq Analysis Pipeline (Supplementary)
# ------------------------------------------------------------
# Steps:
#   1. Load data and metadata
#   2. tximport + DESeq2 setup
#   3. QC metrics and visualization
#   4. PCA, sample correlation, and distance analyses
#   5. Differential expression per organ
#   6. GO-term enrichment (topGO)
# ============================================================

suppressPackageStartupMessages({
  library(tximport)
  library(readr)
  library(GenomicFeatures)
  library(biomaRt)
  library(DESeq2)
  library(ggplot2)
  library(ggrepel)
  library(gridExtra)
  library(stringr)
  library(dplyr)
  library(tidyverse)
  library(RColorBrewer)
  library(pheatmap)
  library(viridis)
  library(topGO)
  library(org.Mm.eg.db)
})

# ------------------------------------------------------------
# 0. Paths and parameters
# ------------------------------------------------------------
base_dir <- "" # set to file location
outdir   <- file.path(base_dir, "R_results")
dir.create(outdir, showWarnings = FALSE, recursive = TRUE)

color_conditions <- c("Treatment" = "#F18701",
                      "Treatment Control" = "#F7B801",
                      "Recovery" = "#3D348B",
                      "Recovery Control" = "#7678ED",
                      "Untreated" = "#000000")

color_organs <- c("liver" = "#4CAF50", "kidney" = "#2196F3")

# ------------------------------------------------------------
# 1. Import metadata and transcript mappings
# ------------------------------------------------------------
samples <- read_csv(file.path(base_dir, "samples.csv"), col_names = TRUE)
samples_split <- do.call(rbind, strsplit(samples$sample.condition.organ, ","))

samples <- data.frame(
  sample    = samples_split[,1],
  condition = samples_split[,2],
  organ     = samples_split[,3],
  stringsAsFactors = FALSE
)

# transcript–gene mapping
gtf <- file.path(base_dir, "reference/gencode.vM30.annotation.gtf")
txdb <- makeTxDbFromGFF(gtf, format = "gtf", organism = "Mus musculus")
df <- select(txdb, keys = keys(txdb, keytype = "GENEID"),
             keytype = "GENEID", columns = "TXNAME")
tx2gene <- df[, 2:1]
tx2gene$TXNAME_clean <- sub("\\..*$", "", tx2gene$TXNAME)
tx2gene$GENEID_clean <- sub("\\..*$", "", tx2gene$GENEID)

# ------------------------------------------------------------
# 2. Import quantifications via tximport
# ------------------------------------------------------------
salmon_folders <- paste0(samples$sample, "_10484117_AAH5VLCM5_R1")
files <- file.path(base_dir, "salmon_results", salmon_folders, "quant.sf")
names(files) <- samples$sample
stopifnot(all(file.exists(files)))

txi <- tximport(
  files,
  type = "salmon",
  tx2gene = tx2gene[, c("TXNAME_clean", "GENEID_clean")],
  ignoreTxVersion = TRUE,
  countsFromAbundance = "lengthScaledTPM"
)

# Create DESeq dataset
rownames(samples) <- samples$sample
dds <- DESeqDataSetFromTximport(txi, samples, ~condition)
dds$organ <- samples$organ

# ------------------------------------------------------------
# 3. QC metrics
# ------------------------------------------------------------
qc_table <- data.frame(
  Sample        = colnames(txi$counts),
  LibrarySize   = colSums(txi$counts),
  GenesDetected = colSums(txi$counts > 0)
)

qc_table <- qc_table |>
  left_join(samples, by = c("Sample" = "sample")) |>
  mutate(
    GenesPerM = GenesDetected / (LibrarySize / 1e6)
  )

write_csv(qc_table, file.path(outdir, "QC_metrics_master.csv"))

# ------------------------------------------------------------
# 4. rlog transformation and PCA / heatmaps
# ------------------------------------------------------------
rld <- rlog(dds, blind = TRUE)

# condition harmonization
colData(rld)$condition <- recode(colData(rld)$condition,
                                 "treatment_control" = "Control",
                                 "recovery_control"  = "Control",
                                 "treatment"         = "Treatment",
                                 "recovery"          = "Recovery"
)
colData(rld)$condition <- factor(colData(rld)$condition,
                                 levels = c("Control","Recovery","Treatment"))

# sample correlation heatmap
corr_samps <- cor(assay(rld))
pheatmap(corr_samps,
         annotation = as.data.frame(colData(rld)[, c("condition", "organ")]),
         annotation_colors = list(condition = color_conditions,
                                  organ = color_organs),
         main = "Sample Correlations")
ggsave(file.path(outdir, "DESeq_sampleCorr_HM.pdf"), width = 7, height = 4.5)

# sample distance heatmap
sampleDistMatrix <- as.matrix(dist(t(assay(rld))))
pheatmap(sampleDistMatrix,
         annotation = as.data.frame(colData(rld)[, c("condition", "organ")]),
         annotation_colors = list(condition = color_conditions,
                                  organ = color_organs),
         main = "Sample Distances")
ggsave(file.path(outdir, "DESeq_sampleDist_HM.pdf"), width = 7, height = 7)

# PCA: all samples, liver, kidney
plot_pca <- function(obj, subset_col, subset_val, organ_label) {
  rld_sub <- if (!missing(subset_col))
    obj[, colData(obj)[[subset_col]] == subset_val] else obj
  data <- plotPCA(rld_sub, intgroup = "condition", returnData = TRUE)
  percentVar <- round(100 * attr(data, "percentVar"))
  ggplot(data, aes(PC1, PC2, color = condition)) +
    geom_point(size = 3.5) +
    geom_text_repel(aes(label = name), max.overlaps = 10) +
    scale_color_manual(values = color_conditions) +
    theme_bw(base_size = 14) +
    labs(
      x = paste0("PC1: ", percentVar[1], "% variance"),
      y = paste0("PC2: ", percentVar[2], "% variance"),
      title = paste("PCA", organ_label)
    )
}
ggsave(file.path(outdir, "DESeq_PCA_Liver.pdf"), plot_pca(rld, "organ","liver","Liver"), width=5, height=4)
ggsave(file.path(outdir, "DESeq_PCA_Kidney.pdf"), plot_pca(rld, "organ","kidney","Kidney"), width=5, height=4)
ggsave(file.path(outdir, "DESeq_PCA_All.pdf"), plot_pca(rld, organ_label="All Samples"), width=5, height=4)

# ------------------------------------------------------------
# 5. Differential expression per organ
# ------------------------------------------------------------
dds$condition_comb2 <- factor(recode(as.character(dds$condition),
                                     "treatment_control"="control",
                                     "recovery_control"="control",
                                     "treatment"="treatment",
                                     "recovery"="recovery"
), levels = c("control","recovery","treatment"))

volcanoPlot <- function(res, logFC_cutoff=1, padj_cutoff=0.05, title="", sig_color="#F18701") {
  res_df <- as.data.frame(res) %>%
    mutate(gene = rownames(res),
           sig = ifelse(!is.na(padj) & padj < padj_cutoff &
                          abs(log2FoldChange) > logFC_cutoff, "Significant", "Not Significant"))
  ggplot(res_df, aes(x = log2FoldChange, y = -log10(pvalue), color = sig)) +
    geom_point(alpha = 1) +
    geom_hline(yintercept = -log10(padj_cutoff), linetype = "dashed", color = "black") +
    geom_vline(xintercept = c(-logFC_cutoff, logFC_cutoff), linetype = "dashed", color = "black") +
    scale_color_manual(values = c("Not Significant"="grey70","Significant"=sig_color)) +
    theme_bw(base_size = 16) +
    labs(x="log2 Fold Change", y="-log10(p-value)", title=title)
}

for (org in unique(dds$organ)) {
  dds_sub <- dds[, dds$organ == org]
  dds_sub$condition_comb2 <- droplevels(dds_sub$condition_comb2)
  design(dds_sub) <- ~ condition_comb2
  dds_sub <- DESeq(dds_sub, quiet = TRUE)
  res_TC <- results(dds_sub, contrast = c("condition_comb2","treatment","control"))
  res_RC <- results(dds_sub, contrast = c("condition_comb2","recovery","control"))
  res_TR <- results(dds_sub, contrast = c("condition_comb2","treatment","recovery"))
  
  write_csv(as.data.frame(res_TC), file.path(outdir, paste0("DEG_", org, "_T_vs_C.csv")))
  write_csv(as.data.frame(res_RC), file.path(outdir, paste0("DEG_", org, "_R_vs_C.csv")))
  write_csv(as.data.frame(res_TR), file.path(outdir, paste0("DEG_", org, "_T_vs_R.csv")))
  
  ggsave(file.path(outdir, paste0("Volcano_", org, "_T_vs_C.pdf")),
         volcanoPlot(res_TC, title=paste(org,"Treatment vs Control"), sig_color="#F18701"), width=8, height=4)
  ggsave(file.path(outdir, paste0("Volcano_", org, "_R_vs_C.pdf")),
         volcanoPlot(res_RC, title=paste(org,"Recovery vs Control"), sig_color="#3D348B"), width=8, height=4)
  ggsave(file.path(outdir, paste0("Volcano_", org, "_T_vs_R.pdf")),
         volcanoPlot(res_TR, title=paste(org,"Treatment vs Recovery"), sig_color="#F18701"), width=8, height=4)
}

# summary of DE counts
deg_files <- list.files(outdir, pattern = "^DEG_.*\\.csv$", full.names = TRUE)
de_counts <- purrr::map_df(deg_files, function(f) {
  res <- read_csv(f, show_col_types = FALSE)
  parts <- strsplit(gsub("DEG_|\\.csv", "", basename(f)), "_")[[1]]
  tibble(organ = parts[1], comparison = paste(parts[2], parts[3], sep = "_"),
         n_DE = sum(res$padj < 0.05, na.rm = TRUE))
})

de_counts <- de_counts %>%
  mutate(comparison = recode(comparison,
                             "T_vs_C"="Treatment vs Control",
                             "R_vs_C"="Recovery vs Control")) %>%
  filter(comparison %in% c("Treatment vs Control","Recovery vs Control"))

write_csv(de_counts, file.path(outdir, "DEG_counts_summary.csv"))

ggplot(de_counts, aes(x = comparison, y = n_DE, fill = organ)) +
  geom_bar(stat="identity", position="dodge", color="black") +
  geom_text(aes(label=n_DE), vjust=-0.3, size=5) +
  scale_fill_manual(values = c("liver"="gray60","kidney"="black")) +
  theme_bw(base_size = 16) +
  labs(x="", y="Number of DE genes", title="Differentially Expressed Genes by Organ") +
  theme(panel.grid.major = element_line(color="grey90"))
ggsave(file.path(outdir, "DEG_Barplot.pdf"), width=7.5, height=5)

# ------------------------------------------------------------
# 6. GO-term enrichment (topGO)
# ------------------------------------------------------------
run_topGO <- function(deg_file, organ_label, out_pdf) {
  deg <- read_csv(deg_file, show_col_types = FALSE)
  sig_genes <- deg %>% filter(padj < 0.05) %>% pull(X)
  all_genes <- rownames(rld)
  geneList <- factor(as.integer(all_genes %in% sig_genes))
  names(geneList) <- all_genes
  
  GOdata <- new("topGOdata",
                ontology = "BP",
                allGenes = geneList,
                nodeSize = 10,
                annot = annFUN.org,
                mapping = "org.Mm.eg.db",
                ID = "ensembl")
  
  resultFisher <- runTest(GOdata, algorithm = "weight01", statistic = "fisher")
  allRes <- GenTable(GOdata, Fisher = resultFisher, topNodes = 20)
  allRes$Fisher <- as.numeric(allRes$Fisher)
  allRes$Count <- as.numeric(allRes$Significant)
  top_terms <- head(allRes, 15)
  
  g <- ggplot(top_terms, aes(x = Count, y = reorder(Term, Count),
                             color = -log10(Fisher), size = Count)) +
    geom_point() +
    scale_color_viridis(option="D", direction=-1) +
    theme_bw(base_size=14) +
    labs(title = organ_label, x="Number of DE genes", y="") +
    theme(plot.title = element_text(face="bold"))
  
  ggsave(out_pdf, g, width = 8, height = 4)
}

run_topGO(file.path(outdir, "DEG_liver_T_vs_C.csv"), "Liver",
          file.path(outdir, "GO_terms_Liver.pdf"))
run_topGO(file.path(outdir, "DEG_kidney_T_vs_C.csv"), "Kidney",
          file.path(outdir, "GO_terms_Kidney.pdf"))
