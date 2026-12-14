#!/usr/bin/env bash
# Stage 2 of 4: copy one dataset's diffedit_sim.nf outputs (EVALUATE tables, designs, unit summary, run manifest)
# into data/<ds>/ and record where each came from in source_data/<ds>/SOURCE_DATA_MANIFEST.tsv.
# Usage: DIFFEDIT_prep_data.sh <dataset>   (datasets: scripts/DIFFEDIT_datasets.tsv)
set -euo pipefail
SCRIPT_DIR=$(cd "$(dirname "${BASH_SOURCE[0]}")" && pwd)
DELIV=$(dirname "$SCRIPT_DIR")
REPO=$(cd "$DELIV/../.." && pwd)
ds=${1:?dataset}
grid=$(awk -F'\t' -v d="$ds" 'NR > 1 && $1 == d {print $5}' "$SCRIPT_DIR/DIFFEDIT_datasets.tsv")
[[ -n $grid ]] || { echo "unknown dataset $ds" >&2; exit 1; }
G=$REPO/$grid
[[ -s $G/evaluate/fdr.tsv ]] || { echo "no EVALUATE output in $G" >&2; exit 1; }
# stage-2 EVALUATE (union / intersection of REDIT-LLR and limma, human/dl/scripts/run_diffedit_combine_dl.sh) is a
# superset of evaluate/ (same individual-method rows) and replaces it when present
EV=evaluate
[[ -s $G/evaluate_combine_redit_limma/fdr.tsv ]] && EV=evaluate_combine_redit_limma
D=$DELIV/data/$ds; S=$DELIV/source_data/$ds
mkdir -p "$D" "$S"

man=$S/SOURCE_DATA_MANIFEST.tsv
printf 'dataset\tfile\trole\tstage\torigin\texists\n' > "$man"
add() { printf '%s\t%s\t%s\t%s\t%s\t%s\n' "$ds" "$1" "$2" "$3" "$4" "$([[ -e $D/$1 ]] && echo TRUE || echo FALSE)" >> "$man"; }

for t in type1 fdr prf power jacusa_score runtime; do
  cp "$G/$EV/$t.tsv" "$D/DIFFEDIT_$t.tsv"
done
for t in per_design null_pvalues; do
  gzip -c "$G/$EV/$t.tsv" > "$D/DIFFEDIT_$t.tsv.gz"
done
cp "$G/prepare/unit_summary.tsv" "$D/DIFFEDIT_unit_summary.tsv"
cp "$G/run_manifest.tsv" "$D/DIFFEDIT_run_manifest.tsv"
# designs.tsv per cell type -> one table (header once)
awk 'FNR == 1 && NR != 1 {next} {print}' "$G"/designs/*/designs.tsv | gzip -c > "$D/DIFFEDIT_designs.tsv.gz"

add DIFFEDIT_type1.tsv "per-site null rejection rates and share of null designs with any call" "diffedit_evaluate.R" "$grid/$EV/type1.tsv"
add DIFFEDIT_fdr.tsv "mean false discovery proportion per cell type x size x pi1 x q" "diffedit_evaluate.R" "$grid/$EV/fdr.tsv"
add DIFFEDIT_prf.tsv "pooled precision / recall / F1" "diffedit_evaluate.R" "$grid/$EV/prf.tsv"
add DIFFEDIT_power.tsv "power by planted change, coverage tertile and baseline editing level" "diffedit_evaluate.R" "$grid/$EV/power.tsv"
add DIFFEDIT_jacusa_score.tsv "JACUSA2 call rates over score cut-offs" "diffedit_evaluate.R" "$grid/$EV/jacusa_score.tsv"
add DIFFEDIT_runtime.tsv "wall seconds per design per method" "diffedit_evaluate.R" "$grid/$EV/runtime.tsv"
add DIFFEDIT_per_design.tsv.gz "one row per design x method x q" "diffedit_evaluate.R" "$grid/$EV/per_design.tsv"
add DIFFEDIT_null_pvalues.tsv.gz "null p-value quantiles for QQ plots" "diffedit_evaluate.R" "$grid/$EV/null_pvalues.tsv"
add DIFFEDIT_unit_summary.tsv "per pseudo-replicate unit coverage and pooled editing level" "diffedit_prepare.R" "$grid/prepare/unit_summary.tsv"
add DIFFEDIT_designs.tsv.gz "simulated designs (unit assignment, pi1, seed) across cell types" "diffedit_designs.R" "$grid/designs/*/designs.tsv"
add DIFFEDIT_run_manifest.tsv "Nextflow command, parameters and tool versions" "diffedit_sim.nf" "$grid/run_manifest.tsv"
echo "data/$ds: $(ls "$D" | wc -l) files"
