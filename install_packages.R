#!/usr/bin/env Rscript

cran_packages <- c(
  "tidyverse",
  "ape",
  "vegan",
  "ggplot2",
  "ggrepel",
  "pheatmap",
  "conflicted",
  "BiocManager"
)

bioc_packages <- c(
  "phyloseq",
  "DESeq2",
  "ANCOMBC",
  "Maaslin2",
  "ALDEx2"
)

missing_cran <- setdiff(cran_packages, rownames(installed.packages()))
if (length(missing_cran) > 0) {
  install.packages(missing_cran, repos = "https://cloud.r-project.org")
}

missing_bioc <- setdiff(bioc_packages, rownames(installed.packages()))
if (length(missing_bioc) > 0) {
  BiocManager::install(missing_bioc, ask = FALSE, update = FALSE)
}
