#!/bin/bash
#SBATCH --job-name=40_lfmm_endpoint
#SBATCH --account=co_moilab
#SBATCH --partition=savio4_htc
#SBATCH --qos=moilab_htc4_normal
#SBATCH --nodes=1
#SBATCH --ntasks=1
#SBATCH --array=1-2
# LFMM on each plot's own endpoint (the reference's design, generalised to
# unbalanced sampling), with elapsed generations as a second predictor.
# task 1 = every plot, task 2 = plots sampled in at least 3 generations.
# No asreml seat: lfmm uses plain linear algebra.
#SBATCH --cpus-per-task=8
#SBATCH --mem=64G
#SBATCH --time=24:00:00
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
TRAYS=$ROOT/data/PHASE_1_2_COMBINED_kmate_arch3v2_allele_frequency_trays_randswitch_fixrm_biallelic.csv
SEEDMIX=$ROOT/data/PHASE_1_2_COMBINED_kmate_arch3v2_allele_frequency_seedmix_randswitch_fixrm_biallelic.csv
# climate_sites_yearly.rda lives only in the home clone
CLIMATE=/global/home/users/milesroberts/moi_lab_projects/grenenet-phase2/data/climate_sites_yearly.rda
OUT=$ROOT/results/$(date +%F)
WORK=$TMPDIR/lfmm_k_work

# task 1 -> all plots, task 2 -> at least 3 sampled generations
MIN_GENS=$(case "$SLURM_ARRAY_TASK_ID" in 1) echo 1;; 2) echo 3;; *) echo 1;; esac)

if [[ ! -s "$TRAYS" ]]; then echo "ERROR: trays table missing: $TRAYS" >&2; exit 1; fi
if [[ ! -s "$SEEDMIX" ]]; then echo "ERROR: seedmix table missing: $SEEDMIX" >&2; exit 1; fi
if [[ ! -s "$CLIMATE" ]]; then echo "ERROR: climate file missing: $CLIMATE" >&2; exit 1; fi
mkdir -p "$OUT" "$WORK"

echo "task $SLURM_ARRAY_TASK_ID: min_generations = $MIN_GENS"
Rscript --no-save "$JOBS/40_lfmm_endpoint.R" \
  "$TRAYS" "$SEEDMIX" "$CLIMATE" "$OUT" "$WORK" "$MIN_GENS" auto 5,10,16,20,25,30
