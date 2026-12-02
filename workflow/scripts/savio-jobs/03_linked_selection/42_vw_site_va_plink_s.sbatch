#!/bin/bash
#SBATCH --job-name=42_vw_site_va_plink_s
#SBATCH --account=co_moilab
#SBATCH --partition=savio4_htc
#SBATCH --qos=moilab_htc4_normal
#SBATCH --nodes=1
#SBATCH --ntasks=1
#SBATCH --array=0-29
# One task per site: Va and Ne from the replicate covariance, standardised and
# corrected for chromosome sampling, with s read from the PLINK LD table
# (41_vw_s_plink.sbatch must have finished). No asreml seat: no Vw call here.
#SBATCH --cpus-per-task=4
#SBATCH --mem=32G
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
TRAYS=$ROOT/data/PHASE_1_2_COMBINED_kmate_arch3v2_allele_frequency_trays_randswitch_fixrm_biallelic.csv
SEEDMIX=$ROOT/data/PHASE_1_2_COMBINED_kmate_arch3v2_allele_frequency_seedmix_randswitch_fixrm_biallelic.csv
FLOWERS=$ROOT/data/PHASE_1_2_COMBINED_kmate_arch3v2_allele_frequency_flower_counts_sitesfixed.csv
OUT=$ROOT/results/$(date +%F)
mkdir -p "$OUT" "$TMPDIR/vw_plink_s"

# s from step 1: today's table, else the newest one
SCSV=$OUT/vw_s_plink.csv
if [[ ! -s "$SCSV" ]]; then
  SCSV=$(ls -t $ROOT/results/*/vw_s_plink.csv 2>/dev/null | head -1 || true)
fi
if [[ -z "${SCSV:-}" || ! -s "$SCSV" ]]; then
  echo "ERROR: no vw_s_plink.csv (run 41_vw_s_plink.sbatch first)" >&2
  exit 1
fi

# chromosomes sampled per pool = 2 x flowers collected
# always rebuilt: a cached copy from an earlier version of this script lacked the
# header and every task failed on it
NFILE=$TMPDIR/vw_plink_s/pool_n_chrom.csv
# same convention as the G(t) chunks: n is the number of flowers collected for the
# pool (grab_sample_sizes(flower_counts, pool, cols, 10000, total_flowers)), summed
# over rows when a pool appears more than once
awk -F, 'BEGIN { print "pool,n" } NR > 1 { s[$1] += $5 } END { for (p in s) print p "," s[p] }' "$FLOWERS" > "$NFILE"
echo "n_chrom file: $(wc -l < "$NFILE") lines (header included)"

Rscript --no-save "$JOBS/42_vw_site_va_plink_s.R" \
  "$TRAYS" "$SEEDMIX" "$NFILE" "$SCSV" "$SLURM_ARRAY_TASK_ID" "$OUT" onen snp
