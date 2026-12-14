#!/usr/bin/env bash

set -euo pipefail
cd "$(dirname "$0")/.."
mkdir -p log results/figures results/tables

Rscript scripts/00_setup.R                  2>&1 | tee log/00_setup.log
Rscript scripts/01_prepare_data.R           2>&1 | tee log/01_prepare.log
Rscript scripts/02_model_effects.R          2>&1 | tee log/02_model.log
Rscript scripts/03_cluster_trajectories.R   2>&1 | tee log/03_cluster.log
Rscript scripts/04_plots.R                  2>&1 | tee log/04_plots.log
echo "Pipeline complete."
