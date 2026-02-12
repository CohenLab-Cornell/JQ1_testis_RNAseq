# JQ1_testis_RNAseq

This repository contains the analysis code for the manuscript:
“Meiotic prophase I disruption as a strategy for non-hormonal male contraception using small-molecule inhibitor JQ1”
by Tanis, Simon et al., Cornell University.

## Summary

This project tests whether meiotic prophase I can serve as a reversible intervention point for non-hormonal male contraception.

Using the BET bromodomain inhibitor JQ1 to transiently block BRDT-mediated transcription, we profiled spermatogenesis across treatment (T) and recovery (R) phases using:

- Single-cell RNA sequencing  
- Bulk RNA sequencing  

We show that JQ1 temporarily disrupts pachytene transcription and spermatid maturation, leading to infertility, yet spermatogenic transcriptional programs and fertility are fully restored upon withdrawal. These findings provide the proof-of-principle framework for meiosis as a viable and reversible target for male contraceptive development.

- All code in this repository was used to generate figures and results presented in the manuscript.  
- Complete single-cell and bulk RNA sequencing data have been deposited to GEO and will made publicly available upon publication.

## Data Availability

The fully processed Seurat v4 object used for downstream single-cell analyses (including metadata and dimensional reductions) is available from the authors upon request.

## Data Processing and Analysis
### Single-cell RNA-seq preprocessing

`01_SC_preprocess.R` performs data loading, quality control, normalization, clustering, and annotation following the framework of:

McKellar et al. (2022), *Communications Biology*  
“Large-scale integration of single-cell transcriptomic data captures transitional progenitor states in mouse skeletal muscle regeneration.”

### Bulk RNA-seq processing

`01_Bulk_fullpipeline.R` performs preprocessing, normalization, differential expression, and downstream bulk transcriptomic analyses used in the manuscript.

### Downstream analyses

Scripts in the `analysis/` and `figures/` folders reproduce major figure panels, including:

- Differential expression and gene module recovery  
- Pseudotime and transcript diversity analyses  
- PCA visualizations of stage-specific recovery  
- Healing and recovery metrics  
- Integration of fertility and sperm morphology outcomes  

## Repository Structure

```
.
├── 01_SC_process.R           # Preprocessing of scRNA-seq data
├── 01_Bulk_fullpipeline.R    # Preprocessing and analysis of bulk RNA-seq data
├── 02_analysis/              # Scripts for scRNA-seq analysis
├── 03_figures/               # Scripts to reproduce individual scRNA-seq figure panels
└── README.md                 # Project overview and usage
```


## Quickstart
Clone this repository and run the preprocessing script followed by figure generation scripts.

### Clone the repository
```
git clone https://github.com/sltanis/JQ1_testis_RNAseq.git
setwd("JQ1_testis_RNAseq")
```

### (Optional) install required packages
```
packages <- c(
  "Seurat", "SeuratObject", "Matrix", "tidyverse",
  "patchwork", "SingleCellExperiment", "SummarizedExperiment",
  "rhdf5", "cowplot", "ggpubr"
)
lapply(packages, function(p) if(!requireNamespace(p, quietly=TRUE)) install.packages(p))
```

### Run preprocessing
```
source("01_SC_preprocess.R")
source("01_Bulk_fullpipeline.R")
```

### Run figure generation (example)
```
source("03_figures/Fig2A_cellbinning.R")
source("03_figures/Fig3G_K_PCA.R")
```
Processed data and intermediate RDS files will be saved to the results/ directory.
Each figure script generates the corresponding panels used in the manuscript.

---
R version 4.2.3 - 4.4.1