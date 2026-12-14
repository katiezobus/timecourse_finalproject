# Time-course clustering of NP-siRNA responses in mesenchymal stem cells (GSE87497)

All files and Talapas outputs are available https://github.com/katiezobus/timecourse_finalproject/tree/main

## What this project is
Malcolm et al. (2016; corresponding author D. Benoit) profiled human bone marrow-derived
mesenchymal stem cells (Illumina HiSeq 2500) after nanoparticle-mediated siRNA (NP-siRNA)
delivery, but compared groups only one timepoint at a time. This project models the
temporal trajectory of the NP-siRNA effect across 14 days to separate transient
from sustained (and late-onset or sign-reversing) gene expression changes.

Design: 21 samples, 7 groups x 3 biological replicates: Day 0 baseline; Day 1, 5, 14
untreated (NT) and NP-siRNA treated (Trxt).

Pipeline:

0. Install packages (ensure data is copied over if not already)
1. Read the FPKM table and parse sample metadata
2. Filter low-expression genes (FPKM >= 1 in >= 3 samples), log2(FPKM + 1)
3. limma: NP-siRNA vs untreated at D1, D5, D14 -> "responsive" genes
4. Fuzzy c-means clustering of each responsive gene's effect trajectory (D0 anchored at 0),
   plus rule-based classes: Transient / Sustained / Late-onset / Sign-reversing
5. Trajectory plots, heatmaps, and example-gene plots

## Where the data live
Raw data are **not** in this repository (see `.gitignore`). They come from NCBI GEO
accession [GSE87497](https://www.ncbi.nlm.nih.gov/geo/query/acc.cgi?acc=GSE87497),
supplementary file `GSE87497_frm_genes.fpkm_tracking.txt.gz`. Download it, decompress it,
and place it at `data/GSE87497_frm_genes_fpkm_tracking.txt` before running the pipeline
(`scripts/00_setup.R` also decompresses the `.gz` if you place it in `data/` as-is).

## Repository layout
~~~
data/       raw FPKM table (not tracked; copy it in manually)
scripts/    numbered analysis scripts, run_all.sh, submit_slurm.sh
results/    tables/ and figures/ produced by the scripts (+ sessionInfo.txt)
log/        run logs (not tracked)
~~~

## How to reproduce
Requires R (>= 4.2) and a Unix shell. Packages (tidyverse, pheatmap, e1071, limma) are
installed by `scripts/00_setup.R`.

~~~
git clone https://github.com/katiezobus/timecourse_finalproject.git
cd timecourse
mkdir -p data
cp /path/to/GSE87497_frm_genes_fpkm_tracking.txt data/
bash scripts/run_all.sh
~~~

Run every script from the project root. Outputs appear in `results/tables/` and
`results/figures/`.

## Key outputs
- `results/tables/gene_trajectory_clusters.csv`: per-gene effects, cluster, membership, class
- `results/tables/cluster_summary.csv`, `cluster_by_class.csv`
- `results/figures/fig1_cluster_trajectories`, `fig2_effect_heatmap`,
  `fig3_class_counts`, `fig4_example_genes`

## Notes and limitations
- Input is FPKM (not raw counts); limma is applied to log2(FPKM + 1).
- Day 0 is treated as the pre-treatment baseline shared by both arms.
- Timepoints are unevenly spaced (0, 1, 5, 14 d); clustering treats them as ordered points.
- Randomness is controlled with `set.seed(42)`.
- AI Disclosure: AI was used as a tool to assist in executing the analysis (since I'm still learning how to use R). Ideation of analysis pipeline was developed by the author. Furthermore, I spilled water all over my laptop and so I am using Emma H.'s laptop to complete this, pulling what I completed from my OneDrive onto my GitHub.

## Results summary
Of 14,617 expressed genes, 5,388 (37%) responded to NP-siRNA (adjusted p < 0.05, |log2FC| >= 0.5 at day 1, 5 or 14): 3,068 up, 2,320 down.

| Class | Genes | Share |
|---|---|---|
| Transient (gone by day 14) | 2,940 | 55% |
| Sustained (still changed at day 14) | 1,674 | 31% |
| Late-onset (first changes at day 14) | 606 | 11% |
| Sign-reversing / unclassified | 168 | 3% |

Six trajectory clusters (K = 6) include an early increase that returns to baseline, a day-5 peak, early decreases that partly recover, and a persistent decrease from day 5 (see `fig1_cluster_trajectories.png`).

To note: FPKM input with n = 3 per group; "transient" means not significant at day 14, not proven back to baseline.

## Reference
Malcolm DW, et al. Evaluating side effects of nanoparticle-mediated siRNA delivery to
mesenchymal stem cells using next-generation sequencing and enrichment analysis. 2016.
