#!/bin/bash
#SBATCH --job-name=52_vw_subsample
#SBATCH --partition=savio4_htc
#SBATCH --qos=moilab_htc4_normal
#SBATCH --account=co_moilab
#SBATCH --cpus-per-task=2
#SBATCH --mem=48G
#SBATCH --time=24:00:00
#SBATCH --output=/global/scratch/users/milesroberts/moi_lab_projects/grenenet-phase2/workflow/scripts/savio-jobs/03_linked_selection/logs/52_vw_subsample_%j.out
#SBATCH --error=/global/scratch/users/milesroberts/moi_lab_projects/grenenet-phase2/workflow/scripts/savio-jobs/03_linked_selection/logs/52_vw_subsample_%j.err
#SBATCH --chdir=/global/scratch/users/milesroberts/moi_lab_projects/grenenet-phase2/resources

# One task: one ASReml seat, and the fits are serial anyway. Rows are appended per draw,
# so a walltime kill leaves every completed draw on disk and the job can be resumed with
# the start-draw argument.
set -euo pipefail
export TMPDIR=/global/scratch/users/milesroberts/tmp
mkdir -p "$TMPDIR"
module load r

ROOT=/global/scratch/users/milesroberts/moi_lab_projects/grenenet-phase2
JOBS=$ROOT/workflow/scripts/savio-jobs/03_linked_selection
SEEDMIX=$ROOT/data/PHASE_1_2_COMBINED_kmate_arch3v2_allele_frequency_seedmix_randswitch_fixrm_biallelic.csv
TRAYS=$ROOT/data/PHASE_1_2_COMBINED_kmate_arch3v2_allele_frequency_trays_randswitch_fixrm_biallelic.csv
BIN=$ROOT/results/vw_genome/vw_genome.bin
POS=$ROOT/results/vw_genome/vw_genome.pos.tsv

SITE=${1:-1}
NDRAW=${2:-200}
PANEL=${3:-10000}
SEED=${4:-20261207}
START=${5:-1}
OUT=$ROOT/results/$(date +%F)/vw_subsample
mkdir -p "$OUT"

if [[ ! -s "$BIN" || ! -s "$POS" ]]; then
  echo "ERROR: genotypes missing; run 50_vw_genomewide_genotypes.sbatch first" >&2
  exit 1
fi

Rscript --no-save "$JOBS/52_vw_subsample.R" "$BIN" "$POS" "$SEEDMIX" "$TRAYS" \
  "$SITE" "$NDRAW" "$PANEL" "$SEED" "$OUT/vw_subsample_site${SITE}.csv" "$START"
