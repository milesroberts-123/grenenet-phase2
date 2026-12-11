#!/bin/bash
#SBATCH --job-name=59c_bc2019_boot
#SBATCH --account=co_moilab
#SBATCH --partition=savio4_htc
#SBATCH --qos=moilab_htc4_normal
#SBATCH --nodes=1
#SBATCH --ntasks=1
#SBATCH --array=0-29
# One task per site: block bootstrap over genomic windows for the B&C 2019 fit.
# Needs 59_bc2019_temporal.sbatch, which writes the per-plot q/a/b rows.
#SBATCH --cpus-per-task=1
#SBATCH --mem=8G
#SBATCH --time=4:00:00
#SBATCH --mail-type=END,FAIL
#SBATCH --mail-user=milesroberts@berkeley.edu
#SBATCH --output=/global/scratch/users/milesroberts/moi_lab_projects/grenenet-phase2/workflow/scripts/savio-jobs/03_linked_selection/logs/%x_%A_%a.out
#SBATCH --chdir=/global/scratch/users/milesroberts/moi_lab_projects/grenenet-phase2/resources

set -euo pipefail
export TMPDIR=/global/scratch/users/milesroberts/tmp
mkdir -p "$TMPDIR"
module load r

ROOT=/global/scratch/users/milesroberts/moi_lab_projects/grenenet-phase2
JOBS=$ROOT/workflow/scripts/savio-jobs/03_linked_selection
OUT=$ROOT/results/$(date +%F)/bc2019
N_BOOT=${1:-1000}

FIT_DIR=$(ls -dt $ROOT/results/*/bc2019 2>/dev/null | head -1 || true)
if [[ -z "${FIT_DIR:-}" ]]; then
  echo "ERROR: no bc2019 output directory (run 59_bc2019_temporal.sbatch first)" >&2
  exit 1
fi

FILES=($(ls -1 "$FIT_DIR"/bc2019_fitdata_site*.csv 2>/dev/null | sort))
IDX=${SLURM_ARRAY_TASK_ID}
if (( IDX >= ${#FILES[@]} )); then
  echo "task $IDX: no fitdata file (only ${#FILES[@]} sites); exiting"
  exit 0
fi
F=${FILES[$IDX]}
OUT_CSV=${F/fitdata/boot}

echo "fitdata: $F"
echo "out:     $OUT_CSV  n_boot: $N_BOOT"
Rscript --no-save "$JOBS/59c_bc2019_boot.R" "$F" "$N_BOOT" "$OUT_CSV"
