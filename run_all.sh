#!/usr/bin/env bash
# run_all.sh: reruns the whole analysis from the raw mwTab files, in order.
# Usage (from the project root, in WSL / Linux):  bash run_all.sh
# Needs R (4.5.x used here) with the packages limma and pls; see packages_used.txt after a run.
# Note: every script sets project_dir at the top (hard-coded path); edit it if you move the project.
set -euo pipefail
cd "$(dirname "$0")"

mkdir -p results/tables results/figures results/logs data/processed

SCRIPTS=(
  01_inspect_data.R
  01b_inspect_checks.R
  01c_pairing_and_dups.R
  02_preprocess.R
  02b_total_signal_diagnostics.R
  03_pca.R
  03b_near_duplicates.R
  04_differential.R
  05_cross_tissue.R
  06_plsda.R
  06b_plsda_batch_check.R
  07_pathway_enrichment.R     # downloads KEGG files on the first run only (cached in data/processed)
  99_session_info.R
)

for s in "${SCRIPTS[@]%%#*}"; do
  s="${s// /}"
  [ -z "$s" ] && continue
  echo ">>> Running scripts/$s"
  Rscript "scripts/$s" > "results/logs/${s%.R}.log" 2>&1 || { echo "FAILED: $s (see results/logs/${s%.R}.log)"; exit 1; }
done

echo "Done. Outputs: results/tables, results/figures; logs: results/logs; packages: results/tables/sessionInfo_all.txt"
