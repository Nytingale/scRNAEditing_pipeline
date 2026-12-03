#!/bin/bash
# Full grid of diffedit_sim.nf on octopus pseudo-replicates (stage 1: individual methods, no combinations):
# all cell types with >= 50 cells per pseudo-replicate (5 per animal), group sizes 2v2, 3v3, 4v4, 2v4, 3v5,
# pi1 0 / 0.1 / 0.3, 100 designs each, read-level spike-in, JACUSA2 call-2. Runs in the pilot's run and work
# directories so the pseudo-replicate BAMs and QUANTIFY counts are reused (-resume); results go to grid_<CFG>.
#   sbatch --job-name=dfe_grid_rmdup --export=ALL,CFG=rmdup_hybrid_snpoff octopus/cmn/scripts/run_diffedit_grid.sh
#SBATCH --job-name=diffedit_grid
# --partition=<partition>: add as an "#SBATCH" line if your cluster needs one
#SBATCH --cpus-per-task=1
#SBATCH --mem=16G
#SBATCH --time=336:00:00
#SBATCH --output=${SCRNA_DIR:-.}/octopus/cmn/logs/diffedit_grid_%x_%j.log
set -euo pipefail
: "${CFG:?set CFG, e.g. rmdup_hybrid_snpoff}"
BASE=${SCRNA_DIR:-.}
NFDIR=$BASE/nextflow
D=$BASE/octopus/cmn/diffedit
IN=$D/inputs_$CFG
RUNDIR=$D/nf_run_pilot_$CFG
mkdir -p "$RUNDIR" "$D/grid_$CFG"; cd "$RUNDIR"

# n = 4 and 3v5 give JACUSA2 8 BAMs per call (10 GB peak at 6 BAMs in the pilot); EVALUATE holds every design x
# site x method x q row (killed at 16 GB with 10,500 designs)
cat > grid.config <<'EOF'
process {
    withName: 'MAKE_PSEUDOREPS' { cpus = 8; memory = '32.GB'; time = '48.h' }
    withName: 'JACUSA2_CALL2'   { memory = '24.GB' }
    withName: 'EVALUATE'        { memory = '160.GB'; time = '12.h' }
}
EOF

set +u; source ~/.bashrc 2>/dev/null || true; mamba activate scRNAEditing; set -u
export NXF_OPTS="-Xms1g -Xmx8g"
echo "=== $(date) === diffedit grid $CFG ==="
nextflow run "$NFDIR/diffedit_sim.nf" \
  -profile slurm,conda -c "$NFDIR/conf/slurm.config" -c grid.config \
  --pseudorep_input "$IN/pseudoreps.csv" \
  --sites "$IN/candidate_sites.tsv" \
  --genome_fasta "$BASE/octopus/ref_annots/obim.fa" \
  --n 2,3,4,2v4,3v5 --pi1 0,0.1,0.3 --simulations 100 \
  --spike_mode read --seed 8787 \
  --outdir "$D/grid_$CFG" --label "obim_$CFG" \
  -work-dir "$D/work_pilot_$CFG" \
  -with-trace "$D/grid_$CFG/pipeline_trace.txt" \
  -resume
echo "=== $(date) === done ==="
