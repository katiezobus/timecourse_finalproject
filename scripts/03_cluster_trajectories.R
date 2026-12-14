#!/usr/bin/env Rscript

# 03_cluster_trajectories.R -- group genes by the shape of their response over time
library(tidyverse)
library(e1071)
set.seed(42)

K           <- 6     # number of clusters (change if clusters look redundant or messy)
MEMBER_CORE <- 0.5   # a gene is a "core" cluster member if membership >= 0.5

dat <- readRDS("results/processed_data.rds")
eff <- readRDS("results/effects.rds")
P_CUT   <- eff$P_CUT
LFC_CUT <- eff$LFC_CUT

# 1. Keep only the responsive genes
genes <- names(eff$responsive)[eff$responsive]
lfc   <- eff$lfc[genes, ]     # log2 fold change at day 1, 5, 14
padj  <- eff$padj[genes, ]    # adjusted p-values at day 1, 5, 14

# 2. Each gene's trajectory: no effect at day 0, then the effect at day 1, 5, 14
traj <- cbind(D0 = 0, lfc)
Z    <- t(scale(t(traj)))     # standardize each gene so clustering compares shapes, not sizes

# 3. Cluster the trajectories (fuzzy c-means: each gene gets a membership score per cluster)
fit        <- cmeans(Z, centers = K, iter.max = 100, m = 2)
cluster    <- apply(fit$membership, 1, which.max)   # best cluster for each gene
membership <- apply(fit$membership, 1, max)         # how strongly it belongs (0 to 1)

# 4. Label each gene's shape from the raw results
sig       <- abs(lfc) >= LFC_CUT & padj < P_CUT                  # TRUE where the change is real
early_sig <- sig[, "D1"] | sig[, "D5"]                           # changed at day 1 or day 5
late_sig  <- sig[, "D14"]                                        # still changed at day 14
early_lfc <- ifelse(abs(lfc[, "D1"]) >= abs(lfc[, "D5"]), lfc[, "D1"], lfc[, "D5"])
same_dir  <- sign(early_lfc) == sign(lfc[, "D14"])

class <- case_when(early_sig & !late_sig            ~ "Transient",       # early change, gone by day 14
                   early_sig & late_sig & same_dir  ~ "Sustained",       # early change, still there at day 14
                   early_sig & late_sig & !same_dir ~ "Sign-reversing",  # early change, opposite by day 14
                   !early_sig & late_sig            ~ "Late-onset",      # first changes at day 14
                   TRUE                             ~ "Unclassified")

# 5. Put everything in one table
res <- data.frame(gene_id    = genes,
                  lfc_D1     = lfc[, "D1"],
                  lfc_D5     = lfc[, "D5"],
                  lfc_D14    = lfc[, "D14"],
                  cluster    = cluster,
                  membership = membership,
                  class      = class,
                  direction  = ifelse(ifelse(early_sig, early_lfc, lfc[, "D14"]) > 0, "Up", "Down"),
                  row.names  = NULL) %>%
  left_join(dat$gene_info, by = "gene_id") %>%
  mutate(label = ifelse(is.na(gene_short_name) | gene_short_name %in% c("", "-"),
                        gene_id, gene_short_name))

csum <- res %>%
  group_by(cluster) %>%
  summarise(n_genes     = n(),
            n_core      = sum(membership >= MEMBER_CORE),
            modal_class = names(which.max(table(class))))

print(table(res$cluster, res$class))     # which shapes fall in which cluster
write_csv(res,  "results/tables/gene_trajectory_clusters.csv")
write_csv(csum, "results/tables/cluster_summary.csv")
saveRDS(list(res = res, Z = Z, traj = traj, centers = fit$centers,
             K = K, csum = csum, MEMBER_CORE = MEMBER_CORE),
        "results/clusters.rds")
