#!/usr/bin/env Rscript

# Goal: install packages

options(repos = c(CRAN = "https://cloud.r-project.org"))

pkgs <- c("tidyverse", "pheatmap", "e1071", "BiocManager")
install.packages(setdiff(pkgs, rownames(installed.packages())))
if (!requireNamespace("limma", quietly = TRUE)) BiocManager::install("limma", update = FALSE, ask = FALSE)

