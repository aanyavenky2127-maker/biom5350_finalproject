#!/usr/bin/env bash
# Test the pipeline on small fake data (no downloads). Runs in a temporary copy
# of the repository so your real data/ and results/ folders are not touched.
#   bash tests/run_toy_test.sh
set -euo pipefail
REPO="$(cd "$(dirname "$0")/.." && pwd)"
TMP="$(mktemp -d)"
cp -r "$REPO/scripts" "$REPO/tests" "$TMP/"
cd "$TMP"
Rscript tests/make_toy_data.R data/raw
bash    scripts/02_p53_bound_genes.sh
Rscript scripts/03_tp53_status.R
Rscript scripts/04_analysis.R
Rscript scripts/05_figure.R
echo "Toy test passed. Outputs are in $TMP/results"
