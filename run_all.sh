#!/usr/bin/env bash
# Run the whole pipeline, start to finish, from the repository root:
#   bash run_all.sh
# Each step reads the previous step's outputs (see README.md for details).
set -euo pipefail
cd "$(dirname "$0")"

bash    scripts/01_download.sh        # download peaks, gene annotation, DepMap files
bash    scripts/02_p53_bound_genes.sh # p53 peaks -> list of p53-bound genes
Rscript scripts/03_tp53_status.R      # DepMap cell lines -> TP53-WT / mutant
Rscript scripts/04_analysis.R         # Test 1 (bound vs unbound) and Test 2 (per gene)
Rscript scripts/05_figure.R           # Figure 1
echo "Pipeline finished. See results/figures/figure1.png and results/tables/."
