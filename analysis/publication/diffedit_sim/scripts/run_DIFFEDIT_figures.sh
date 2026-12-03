#!/usr/bin/env bash
# Rebuild the diffedit_sim deliverable for every dataset in DIFFEDIT_datasets.tsv (or the ones given):
# prep (copy grid outputs into data/<ds>/), report tables, figures.
# Usage: run_DIFFEDIT_figures.sh [dataset ...]
source ~/.bashrc >/dev/null 2>&1 || true
mamba activate scRNAEditing
set -euo pipefail
SCRIPT_DIR=$(cd "$(dirname "${BASH_SOURCE[0]}")" && pwd)
DELIV=$(dirname "$SCRIPT_DIR")
mapfile -t dsets < <(if (($#)); then printf '%s\n' "$@"; else awk -F'\t' 'NR > 1 {print $1}' "$SCRIPT_DIR/DIFFEDIT_datasets.tsv"; fi)
for ds in "${dsets[@]}"; do
  echo "== $ds"
  grid=$(awk -F'\t' -v d="$ds" 'NR > 1 && $1 == d {print $5}' "$SCRIPT_DIR/DIFFEDIT_datasets.tsv")
  if [[ -n $grid && ! -s $DELIV/../../$grid/evaluate/fdr.tsv ]]; then
    echo "SKIP $ds: grid not finished ($grid)" >&2; continue
  fi
  "$SCRIPT_DIR/DIFFEDIT_prep_data.sh" "$ds"
  Rscript "$SCRIPT_DIR/DIFFEDIT_report.R" "$ds"
  Rscript "$SCRIPT_DIR/DIFFEDIT_sim_plot.R" "$ds"
  bad=$(find "$DELIV/figures/$ds" -type f ! -name '*.svg')
  [[ -z $bad ]] || echo "WARNING: non-SVG files in figures/$ds: $bad" >&2
done
