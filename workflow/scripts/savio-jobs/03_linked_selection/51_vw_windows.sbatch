#!/bin/bash
#SBATCH --job-name=51_vw_windows
#SBATCH --partition=savio4_htc
#SBATCH --qos=moilab_htc4_normal
#SBATCH --account=co_moilab
#SBATCH --cpus-per-task=2
#SBATCH --mem=48G
#SBATCH --time=24:00:00
#SBATCH --output=/global/scratch/users/milesroberts/moi_lab_projects/grenenet-phase2/workflow/scripts/savio-jobs/03_linked_selection/logs/51_vw_windows_%j.out
#SBATCH --error=/global/scratch/users/milesroberts/moi_lab_projects/grenenet-phase2/workflow/scripts/savio-jobs/03_linked_selection/logs/51_vw_windows_%j.err
#SBATCH --chdir=/global/scratch/users/milesroberts/moi_lab_projects/grenenet-phase2/resources

# One task: the ASReml licence has one seat and Vw_model fits serially anyway.
# 324 windows x ~1-2 min fits, plus one 42 GB read for the pool frequencies.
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
WIN=${2:-10000}
NRUN=${3:-}
DATE=$(date +%F)
OUT=$ROOT/results/$DATE/vw_windows
mkdir -p "$OUT"

if [[ ! -s "$BIN" || ! -s "$POS" ]]; then
  echo "ERROR: genotypes missing; run 50_vw_genomewide_genotypes.sbatch first" >&2
  exit 1
fi
echo "bin: $BIN  ($(stat -c %s "$BIN") bytes, $(wc -l < "$POS") records)"

Rscript --no-save "$JOBS/51_vw_windows.R" "$BIN" "$POS" "$SEEDMIX" "$TRAYS" \
  "$SITE" "$WIN" "$OUT" "$NRUN"
