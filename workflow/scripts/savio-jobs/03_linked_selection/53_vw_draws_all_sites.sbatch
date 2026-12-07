#!/bin/bash
#SBATCH --job-name=53_vw_draws
#SBATCH --partition=savio4_htc
#SBATCH --qos=moilab_htc4_normal
#SBATCH --account=co_moilab
#SBATCH --cpus-per-task=2
#SBATCH --mem=96G
#SBATCH --time=12:00:00
#SBATCH --output=/global/scratch/users/milesroberts/moi_lab_projects/grenenet-phase2/workflow/scripts/savio-jobs/03_linked_selection/logs/53_vw_draws_%j.out
#SBATCH --error=/global/scratch/users/milesroberts/moi_lab_projects/grenenet-phase2/workflow/scripts/savio-jobs/03_linked_selection/logs/53_vw_draws_%j.err
#SBATCH --chdir=/global/scratch/users/milesroberts/moi_lab_projects/grenenet-phase2/resources

# One task: a single ASReml seat, and the fits are serial. 96 GB because the trays are
# read once with ~360 columns (~18 GB as doubles) rather than 30 times with 12 columns
# each, which would cost 30 x 42 GB of the same I/O.
#
# Rows are appended per draw, so a walltime kill loses at most one draw and the run can
# be resumed by rerunning with fewer sites.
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

SITES=${1:-1,2,4,5,6,9,10,11,12,13,23,24,25,26,27,28,32,37,42,43,45,46,48,49,52,53,54,55,57,60}
NDRAW=${2:-5}
PANEL=${3:-10000}
SEED=${4:-20261207}
OUT=$ROOT/results/$(date +%F)/vw_draws
mkdir -p "$OUT"

Rscript --no-save "$JOBS/53_vw_draws_all_sites.R" "$BIN" "$POS" "$SEEDMIX" "$TRAYS" \
  "$SITES" "$NDRAW" "$PANEL" "$SEED" "$OUT/vw_draws.csv"
