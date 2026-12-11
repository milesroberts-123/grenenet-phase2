#!/bin/bash
#SBATCH --job-name=59_bc2019_temporal
#SBATCH --account=co_moilab
#SBATCH --partition=savio4_htc
#SBATCH --qos=moilab_htc4_normal
#SBATCH --nodes=1
#SBATCH --ntasks=1
#SBATCH --array=0-29
# One task per site: B&C 2019 temporal Va/Ne, all plots, all 10k windows.
# No ASReml seat. Needs 58_bc2019_A.sbatch (A_d, loci, windows) first.
#SBATCH --cpus-per-task=4
#SBATCH --mem=32G
#SBATCH --time=8:00:00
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
FLOWERS=$ROOT/data/PHASE_1_2_COMBINED_kmate_arch3v2_allele_frequency_flower_counts_sitesfixed.csv
OUT=$ROOT/results/$(date +%F)/bc2019
mkdir -p "$OUT" "$TMPDIR/bc2019"

A_CSV=$(ls -t $ROOT/results/*/bc2019/bc2019_A_d.csv 2>/dev/null | head -1 || true)
LOCI_CSV=$(ls -t $ROOT/results/*/bc2019/bc2019_loci.csv 2>/dev/null | head -1 || true)
if [[ -z "${A_CSV:-}" || ! -s "$A_CSV" ]]; then
  echo "ERROR: no bc2019_A_d.csv (run 58_bc2019_A.sbatch first)" >&2
  exit 1
fi
if [[ -z "${LOCI_CSV:-}" || ! -s "$LOCI_CSV" ]]; then
  echo "ERROR: no bc2019_loci.csv (run 58_bc2019_A.sbatch first)" >&2
  exit 1
fi

# n is the number of chromosomes sampled: 2 x flowers collected.
# The flower-count table has one row per pool; sum if a pool repeats.
N_CHROM=$TMPDIR/bc2019/n_chrom.csv
awk -F, 'BEGIN { print "pool,n" } NR > 1 { s[$1] += $5 } END { for (p in s) print p "," 2 * s[p] }' \
  "$FLOWERS" > "$N_CHROM"
echo "n_chrom: $(wc -l < "$N_CHROM") lines (header included)"
echo "A: $A_CSV"
echo "loci: $LOCI_CSV"

Rscript --no-save "$JOBS/59_bc2019_temporal.R" \
  "$TRAYS" "$SEEDMIX" "$N_CHROM" "$A_CSV" "$LOCI_CSV" \
  "$SLURM_ARRAY_TASK_ID" "$OUT" snp both
