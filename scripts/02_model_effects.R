#!/usr/bin/env Rscript

# 02_model_effects.R -- NP-siRNA vs untreated at day 1, 5 and 14 (limma)
library(tidyverse)
library(limma)

P_CUT   <- 0.05   # adjusted p-value cutoff
LFC_CUT <- 0.5    # minimum |log2 fold change| to count as a real change

dat    <- readRDS("results/processed_data.rds")
logmat <- dat$logmat
meta   <- dat$meta

# 1. Compare NP-siRNA vs untreated at each day
design <- model.matrix(~ 0 + group, data = meta)
colnames(design) <- levels(meta$group)
contrasts <- makeContrasts(D1  = D1_Trxt  - D1_NT,
                           D5  = D5_Trxt  - D5_NT,
                           D14 = D14_Trxt - D14_NT, levels = design)
fit <- eBayes(contrasts.fit(lmFit(logmat, design), contrasts), trend = TRUE)

# 2. Collect the results
lfc    <- fit$coefficients                                          # log2 fold change (genes x 3 days)
padj   <- apply(fit$p.value, 2, p.adjust, method = "BH")            # adjusted p-value for each day
f_padj <- topTable(fit, coef = 1:3, number = Inf, sort.by = "none")$adj.P.Val   # "changes at any day?"

# 3. A gene is "responsive" if it changes at some day, and by enough
responsive <- f_padj < P_CUT & apply(abs(lfc), 1, max) >= LFC_CUT
names(responsive) <- rownames(lfc)
cat("Responsive genes:", sum(responsive), "of", length(responsive), "\n")

# 4. Save
table_out <- data.frame(gene_id = rownames(lfc), lfc = lfc, padj = padj,
                        F_padj = f_padj, responsive = responsive, row.names = NULL) %>%
  left_join(dat$gene_info, by = "gene_id")
write_csv(table_out, "results/tables/treatment_effects_per_timepoint.csv")

saveRDS(list(lfc = lfc, padj = padj, responsive = responsive,
             P_CUT = P_CUT, LFC_CUT = LFC_CUT), "results/effects.rds")
