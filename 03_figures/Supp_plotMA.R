#!/usr/bin/env Rscript

# =========================================
# MA plots for all DE CSVs from 04_SC_pseudobulk_de.R
#
# Usage
# Rscript Supp_plotMA.R \
# --indir /location/of/files/de_outputs_pseudobulk \
# --outdir /location/of/files/plots_MA
#
# - T comparisons in orange (#F18701)
# - R comparisons in purple (#3D348B)
# - non-significant points are gray
#
# Outputs:
#   - one PDF per comparison+celltype
#   - one combined multi-page PDF
# =========================================

suppressPackageStartupMessages({
  library(tidyverse)
  library(optparse)
  library(ggplot2)
  library(grid)
})

option_list <- list(
  make_option("--indir",  type="character", help="Directory containing DE_*.csv files"),
  make_option("--outdir", type="character", help="Directory for plots")
)
opt <- parse_args(OptionParser(option_list=option_list))
stopifnot(!is.null(opt$indir), !is.null(opt$outdir))

dir.create(opt$outdir, recursive = TRUE, showWarnings = FALSE)

# colors
col_T  <- "#F18701"
col_R  <- "#3D348B"
col_ns <- "gray70"

read_one <- function(path) {
  readr::read_csv(path, show_col_types = FALSE) |>
    mutate(
      A = log2(baseMean + 1),
      sig = if_else(!is.na(padj) & padj < 0.05 & abs(log2FoldChange) > 0.5, "sig", "ns"),
      color_group = case_when(
        sig == "ns" ~ "ns",
        timepoint_group == "T" ~ "T",
        timepoint_group == "R" ~ "R",
        TRUE ~ "ns"
      )
    )
}

plot_ma <- function(df, title_txt="") {
  # color mapping: sig in T/R get orange/purple; non-sig gray
  cols <- c("T"=col_T, "R"=col_R, "ns"=col_ns)
  ggplot(df, aes(x=A, y=log2FoldChange, color=color_group)) +
    geom_point(size=1.8, alpha=0.8) +
    scale_color_manual(values=cols, guide = "none") +
    geom_hline(yintercept=0, linetype="dashed") +
    theme_minimal(base_size = 14) +
    theme(
      panel.grid.major = element_blank(),
      panel.grid.minor = element_blank(),
      panel.border = element_rect(color = "black", fill = NA, size = 0.8),
      axis.text = element_text(size = 12),
      axis.title = element_text(size = 14),
      plot.title = element_text(size = 16, face = "bold", hjust = 0)
    ) +
    labs(x="Average Expression (A, log2 baseMean+1)", y="Log2 Fold Change", title=title_txt) +
    coord_cartesian(ylim=c(-10, 10)) +
    scale_x_continuous(breaks = seq(0, 16, by = 4))
}

# read all DE CSVs
csvs <- list.files(opt$indir, pattern="^DE_.*\\.csv$", full.names=TRUE)
stopifnot(length(csvs) > 0)

# per-file PDFs
for (fp in csvs) {
  df <- read_one(fp)
  # infer labels from filename
  # format: DE_<cell>__<cmp>.csv
  base <- basename(fp)
  parts <- strsplit(gsub("^DE_|\\.csv$","", base), "__")[[1]]
  ct <- parts[1]; cmp <- parts[2]
  title_txt <- paste0(ct, " — ", gsub("_", " ", cmp))
  
  p <- plot_ma(df, title_txt)
  out_pdf <- file.path(opt$outdir, paste0("MA_", ct, "__", cmp, ".pdf"))
  ggsave(out_pdf, p, width=8, height=7, device=cairo_pdf)
  message("[Saved] ", out_pdf)
}

# combined multi-page PDF
comb_pdf <- file.path(opt$outdir, "MA_all_panels_combined.pdf")
pdf(comb_pdf, width=8, height=7, useDingbats=FALSE)
for (fp in csvs) {
  df <- read_one(fp)
  base <- basename(fp)
  parts <- strsplit(gsub("^DE_|\\.csv$","", base), "__")[[1]]
  ct <- parts[1]; cmp <- parts[2]
  title_txt <- paste0(ct, " — ", gsub("_", " ", cmp))
  print(plot_ma(df, title_txt))
}
dev.off()
message("[Saved] ", comb_pdf)
