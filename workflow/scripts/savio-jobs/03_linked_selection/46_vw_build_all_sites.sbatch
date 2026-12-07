#!/bin/bash
#SBATCH --job-name=46_vw_build_all
#SBATCH --partition=savio4_htc
#SBATCH --qos=moilab_htc4_normal
#SBATCH --account=co_moilab
#SBATCH --cpus-per-task=2
#SBATCH --mem=32G
#SBATCH --time=12:00:00
#SBATCH --output=/global/scratch/users/milesroberts/moi_lab_projects/grenenet-phase2/workflow/scripts/savio-jobs/03_linked_selection/logs/46_vw_build_all_%j.out
#SBATCH --error=/global/scratch/users/milesroberts/moi_lab_projects/grenenet-phase2/workflow/scripts/savio-jobs/03_linked_selection/logs/46_vw_build_all_%j.err
#SBATCH --chdir=/global/scratch/users/milesroberts/moi_lab_projects/grenenet-phase2/resources

# Build one Vw input bundle per site. The genotype pass is shared (the candidate panel
# is genome-wide, not per site), so it runs once and each site only re-reads the trays
# columns it needs. Serial by design: 30 concurrent readers of the 42 GB table contend
# on Lustre and each is slower than the whole loop.
set -euo pipefail
export TMPDIR=/global/scratch/users/milesroberts/tmp
mkdir -p "$TMPDIR"
module load r

ROOT=/global/scratch/users/milesroberts/moi_lab_projects/grenenet-phase2
JOBS=$ROOT/workflow/scripts/savio-jobs/03_linked_selection
SEEDMIX=$ROOT/data/PHASE_1_2_COMBINED_kmate_arch3v2_allele_frequency_seedmix_randswitch_fixrm_biallelic.csv
TRAYS=$ROOT/data/PHASE_1_2_COMBINED_kmate_arch3v2_allele_frequency_trays_randswitch_fixrm_biallelic.csv
DATE=$(date +%F)
OUT=$ROOT/results/$DATE/vw_pilot
mkdir -p "$OUT"

# reuse the genotype file produced by 43 (same panel for every site)
GENO=$(ls -t $ROOT/results/*/vw_pilot/panel_genotypes.tsv 2>/dev/null | head -1)
if [[ -z "${GENO:-}" ]]; then
  echo "ERROR: no panel_genotypes.tsv; run 43_vw_pilot_build.sbatch first" >&2
  exit 1
fi
echo "genotypes: $GENO"

SITES="1 2 4 5 6 9 10 11 12 13 23 24 25 26 27 28 32 37 42 43 45 46 48 49 52 53 54 55 57 60"
for S in $SITES; do
  echo "== site $S  $(date '+%T')"
  Rscript --no-save "$JOBS/43b_vw_pilot_build.R" \
    "$GENO" "$SEEDMIX" "$TRAYS" "$S" "$OUT/vw_pilot_site${S}.rds" 10000 20261202 \
    || echo "site $S FAILED, continuing"
done
echo "== done  $(date '+%T')"
ls -1 "$OUT"/vw_pilot_site*.rds | wc -l
