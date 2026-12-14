#!/usr/bin/env Rscript

# 04_plots.R -- make the figures
library(tidyverse)
library(pheatmap)
library(RColorBrewer)    # installed automatically with pheatmap

dat  <- readRDS("results/processed_data.rds")   # expression + sample info
cl   <- readRDS("results/clusters.rds")         # cluster results
res  <- cl$res                                  # one row per responsive gene
meta <- dat$meta

# Colors and plot style (shared by all figures)
arm_colors     <- c(Untreated = "#5B7C99", `NP-siRNA` = "#D1603D")
dir_colors     <- c(Down = "#3B6FA0", Up = "#B8433F")
class_colors   <- c(Transient = "#E69F00", Sustained = "#0072B2", `Late-onset` = "#009E73",
                    `Sign-reversing` = "#CC79A7", Unclassified = "#BBBBBB")
cluster_colors <- c("#0072B2", "#D55E00", "#009E73", "#CC79A7",
                    "#E69F00", "#56B4E9", "#7F7F7F", "#332288")   # supports up to 8 clusters
heat_colors    <- colorRampPalette(rev(brewer.pal(11, "RdBu")))(100)   # blue = low, red = high

theme_set(
  theme_classic(base_size = 11) +
    theme(strip.background = element_blank(),
          strip.text       = element_text(face = "bold", hjust = 0),
          axis.text        = element_text(colour = "black"),
          legend.position  = "top")
)

# Helper: save a ggplot as a 300-dpi PNG
save_plot <- function(p, name, w, h) {
  ggsave(paste0("results/figures/", name, ".png"), p, width = w, height = h, dpi = 300)
}

# Helper: save a heatmap as a 300-dpi PNG
save_heatmap <- function(name, w, h, ...) {
  png(paste0("results/figures/", name, ".png"), width = w, height = h, units = "in", res = 300)
  pheatmap(...)
  dev.off()
}

# Figure 1: trajectory shape of each cluster
# Use only genes that clearly belong to their cluster
core <- res %>%
  filter(membership >= cl$MEMBER_CORE) %>%
  mutate(cluster = factor(cluster))

# Panel titles with the number of genes in each cluster
facet_names <- setNames(paste0("Cluster ", cl$csum$cluster, " (n = ", cl$csum$n_genes, ")"),
                        cl$csum$cluster)

# One row per gene per day (standardized effect)
genes_long <- as.data.frame(cl$Z) %>%
  rownames_to_column("gene_id") %>%
  pivot_longer(-gene_id, names_to = "timepoint", values_to = "z") %>%
  mutate(day = as.numeric(sub("D", "", timepoint))) %>%
  inner_join(core %>% select(gene_id, cluster, membership), by = "gene_id")

# The average trajectory of each cluster
centers <- as.data.frame(cl$centers)
colnames(centers) <- c("D0", "D1", "D5", "D14")
centers$cluster <- factor(1:nrow(centers))
centers_long <- centers %>%
  pivot_longer(-cluster, names_to = "timepoint", values_to = "z") %>%
  mutate(day = as.numeric(sub("D", "", timepoint)))

p1 <- ggplot(genes_long, aes(day, z, group = gene_id, colour = cluster, alpha = membership)) +
  geom_line(linewidth = 0.3) +                                        # each gene (darker = stronger member)
  geom_line(data = centers_long, aes(day, z, group = cluster, colour = cluster),
            inherit.aes = FALSE, linewidth = 1.4) +                   # cluster average
  facet_wrap(~cluster, labeller = as_labeller(facet_names)) +
  scale_x_continuous(breaks = c(0, 1, 5, 14)) +
  scale_colour_manual(values = cluster_colors, guide = "none") +
  scale_alpha(range = c(0.08, 0.5), name = "Cluster membership") +
  labs(x = "Day", y = "Standardized NP-siRNA effect (z-score)")
save_plot(p1, "fig1_cluster_trajectories", 9, 5.5)

# Settings for heatmap
ord  <- res %>% arrange(cluster, desc(membership))   # genes in cluster order
gaps <- head(cumsum(table(ord$cluster)), -1)         # lines between clusters
row_labels <- data.frame(Cluster = factor(ord$cluster),
                         Class   = ord$class,
                         row.names = ord$gene_id)

cluster_levels <- levels(row_labels$Cluster)
ann_colors <- list(
  Cluster   = setNames(cluster_colors[seq_along(cluster_levels)], cluster_levels),
  Class     = class_colors,
  Treatment = c(Baseline = "#BBBBBB", arm_colors)
)

# Figure 2: heatmap of the NP-siRNA effect (log2 fold change vs untreated)
effect <- cl$traj[ord$gene_id, ]
effect[effect > 2]  <- 2         # cap extreme values so the colors stay readable
effect[effect < -2] <- -2

save_heatmap("fig2_effect_heatmap", 5.5, 8,
             effect, cluster_rows = FALSE, cluster_cols = FALSE, show_rownames = FALSE,
             annotation_row = row_labels, annotation_colors = ann_colors,
             annotation_names_row = FALSE,                 # legend already names the strips
             gaps_row = gaps, color = heat_colors, breaks = seq(-2, 2, length.out = 101),
             border_color = NA, angle_col = 0, fontsize = 10)

# Figure 3: how many genes show each type of response
p3 <- res %>%
  mutate(class = factor(class, levels = names(class_colors))) %>%
  count(class, direction) %>%
  ggplot(aes(class, n, fill = direction)) +
  geom_col(position = position_dodge(0.9), width = 0.8) +
  geom_text(aes(label = n), position = position_dodge(0.9), vjust = -0.4, size = 3) +
  scale_fill_manual(values = dir_colors, name = NULL) +
  scale_y_continuous(expand = expansion(mult = c(0, 0.1))) +
  labs(x = NULL, y = "Number of genes")
save_plot(p3, "fig3_class_counts", 6, 4)

# Figure 4: example genes with error bars (mean +/- SD of the 3 replicates)
# Pick the 3 strongest genes in each response type
top <- res %>%
  filter((class == "Transient"  & abs(lfc_D14) < 0.5) |
         (class == "Sustained") |
         (class == "Late-onset" & abs(lfc_D1) < 0.5 & abs(lfc_D5) < 0.5)) %>%
  mutate(size = pmax(abs(lfc_D1), abs(lfc_D5), abs(lfc_D14))) %>%
  group_by(class) %>%
  slice_max(size, n = 3, with_ties = FALSE) %>%
  ungroup() %>%
  mutate(title = paste0(label, " (", class, ")"))

# Expression of those genes in every sample
example <- as.data.frame(dat$logmat[top$gene_id, ]) %>%
  rownames_to_column("gene_id") %>%
  pivot_longer(-gene_id, names_to = "sample", values_to = "expr") %>%
  left_join(meta, by = "sample")

# Day 0 is the shared starting point, so use it for both lines
day0 <- example %>% filter(day == 0)
example <- bind_rows(example %>% filter(day > 0),
                     day0 %>% mutate(treatment = "Untreated"),
                     day0 %>% mutate(treatment = "NP-siRNA"))

# Average and standard deviation across replicates
summary_table <- example %>%
  inner_join(top %>% select(gene_id, title), by = "gene_id") %>%
  group_by(title, treatment, day) %>%
  summarise(mean = mean(expr), sd = sd(expr), .groups = "drop") %>%
  mutate(title = factor(title, levels = top$title))

nudge <- position_dodge(width = 0.6)    # shifts the two lines apart a little so bars don't overlap

p4 <- ggplot(summary_table, aes(day, mean, colour = treatment, group = treatment)) +
  geom_line(position = nudge, linewidth = 0.6) +
  geom_errorbar(aes(ymin = mean - sd, ymax = mean + sd), position = nudge,
                width = 0.6, linewidth = 0.4) +
  geom_point(position = nudge, size = 1.8) +
  facet_wrap(~title, scales = "free", ncol = 3) +      # "free" = every panel gets its own x- and y-axis
  scale_x_continuous(breaks = c(0, 1, 5, 14)) +
  scale_colour_manual(values = arm_colors, name = NULL) +
  labs(x = "Day", y = expression(log[2](FPKM + 1)))
save_plot(p4, "fig4_example_genes", 9, 7)

cat("Figures saved in results/figures/\n")
