#!/bin/bash
#SBATCH --job-name=57_lfmm_endpoint_ref
#SBATCH --partition=savio4_htc
#SBATCH --qos=moilab_htc4_normal
#SBATCH --account=co_moilab
#SBATCH --cpus-per-task=4
#SBATCH --mem=128G
#SBATCH --time=24:00:00
#SBATCH --output=/global/scratch/users/milesroberts/moi_lab_projects/grenenet-phase2/workflow/scripts/savio-jobs/03_linked_selection/logs/57_lfmm_endpoint_ref_%j.out
#SBATCH --error=/global/scratch/users/milesroberts/moi_lab_projects/grenenet-phase2/workflow/scripts/savio-jobs/03_linked_selection/logs/57_lfmm_endpoint_ref_%j.err
#SBATCH --chdir=/global/scratch/users/milesroberts/moi_lab_projects/grenenet-phase2/resources

# Reference-form LFMM on the per-plot endpoint, for SNPs and non-SNPs in one job:
# one pass over the trays for the 352 endpoint columns, then two independent fits
# (they differ only in which records each receives).
#
# Memory: the endpoint matrix is 352 pools x 5.04M SNP records = 14 GB in doubles,
# plus one working copy inside lfmm_ridge; 128 GB leaves room without spilling.
set -euo pipefail
export TMPDIR=/global/scratch/users/milesroberts/tmp
mkdir -p "$TMPDIR"
module load r

ROOT=/global/scratch/users/milesroberts/moi_lab_projects/grenenet-phase2
JOBS=$ROOT/workflow/scripts/savio-jobs/03_linked_selection
SEEDMIX=$ROOT/data/PHASE_1_2_COMBINED_kmate_arch3v2_allele_frequency_seedmix_randswitch_fixrm_biallelic.csv
TRAYS=$ROOT/data/PHASE_1_2_COMBINED_kmate_arch3v2_allele_frequency_trays_randswitch_fixrm_biallelic.csv
# climate_sites_yearly.rda lives only in the home clone (see 40_lfmm_endpoint.sbatch)
CLIMATE=/global/home/users/milesroberts/moi_lab_projects/grenenet-phase2/data/climate_sites_yearly.rda
[[ -s "$CLIMATE" ]] || { echo "ERROR: climate file missing: $CLIMATE" >&2; exit 1; }

K=${1:-16}
MINGEN=${2:-1}
OUT=$ROOT/results/$(date +%F)/lfmm_endpoint_ref
WORK=$ROOT/work/lfmm_endpoint_ref
mkdir -p "$OUT" "$WORK"

Rscript --no-save "$JOBS/57_lfmm_endpoint_ref.R" "$TRAYS" "$SEEDMIX" "$CLIMATE" \
  "$OUT" "$WORK" "$K" "$MINGEN"
