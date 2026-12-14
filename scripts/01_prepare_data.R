#!/usr/bin/env Rscript

# 01_prepare_data.R -- read data, label samples, filter genes, log-transform, QC plot
library(tidyverse)
dir.create("results/figures", recursive = TRUE, showWarnings = FALSE)
dir.create("results/tables",  recursive = TRUE, showWarnings = FALSE)

# 1. Read the table and keep only the FPKM columns (21 samples)
raw <- read_tsv("data/GSE87497_frm_genes_fpkm_tracking.txt", show_col_types = FALSE)
fpkm_cols <- grep("_FPKM$", names(raw), value = TRUE)
stopifnot(length(fpkm_cols) == 21)

fpkm <- as.matrix(raw[, fpkm_cols])
rownames(fpkm) <- raw$gene_id
colnames(fpkm) <- sub("_FPKM$", "", fpkm_cols)      # e.g. "D1_NT_S1"

# 2. Describe each sample (group, day, treatment) using its name
samples <- colnames(fpkm)
meta <- data.frame(
  sample    = samples,
  group     = sub("_S[0-9]$", "", samples),                      # "D1_NT_S1"  -> "D1_NT"
  day       = as.numeric(sub("^D", "", sub("_.*", "", samples))), # "D14_NT_S1" -> 14
  treatment = ifelse(grepl("Trxt", samples), "NP-siRNA",
              ifelse(grepl("_NT_", samples), "Untreated", "Baseline"))
)
meta$group <- factor(meta$group,
                     levels = c("D0", "D1_NT", "D1_Trxt", "D5_NT", "D5_Trxt", "D14_NT", "D14_Trxt"))
meta <- meta[order(meta$group), ]     # put samples in group order
fpkm <- fpkm[, meta$sample]
stopifnot(all(table(meta$group) == 3))   # sanity check: 3 replicates per group

# 3. Keep genes with FPKM >= 1 in at least 3 samples, then log2 transform
expressed <- rowSums(fpkm >= 1) >= 3
logmat    <- log2(fpkm[expressed, ] + 1)
gene_info <- raw[expressed, c("gene_id", "gene_short_name", "locus")]
cat("Genes before filter:", nrow(fpkm), "| after:", nrow(logmat), "\n")

# 4. QC plot: see if samples separate by day and treatment
pca    <- prcomp(t(logmat), scale. = TRUE)
pca_df <- data.frame(pca$x[, 1:2], meta)
p <- ggplot(pca_df, aes(PC1, PC2, colour = treatment, shape = factor(day))) +
  geom_point(size = 3.5) +
  labs(shape = "Day", colour = "Treatment", title = "Sample PCA (log2 FPKM + 1)") +
  theme_bw()
ggsave("results/figures/qc_pca.png", p, width = 6, height = 4.5, dpi = 300)

# 5. Save for the next scripts
saveRDS(list(logmat = logmat, meta = meta, gene_info = gene_info),
        "results/processed_data.rds")
