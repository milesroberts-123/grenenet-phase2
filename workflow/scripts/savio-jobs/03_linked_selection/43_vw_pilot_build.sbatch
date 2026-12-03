#!/bin/bash
#SBATCH --job-name=43_vw_pilot_build
#SBATCH --partition=savio4_htc
#SBATCH --qos=moilab_htc4_normal
#SBATCH --account=co_moilab
#SBATCH --cpus-per-task=2
#SBATCH --mem=32G
#SBATCH --time=04:00:00
#SBATCH --output=/global/scratch/users/milesroberts/moi_lab_projects/grenenet-phase2/workflow/scripts/savio-jobs/03_linked_selection/logs/43_vw_pilot_build_%j.out
#SBATCH --error=/global/scratch/users/milesroberts/moi_lab_projects/grenenet-phase2/workflow/scripts/savio-jobs/03_linked_selection/logs/43_vw_pilot_build_%j.err
#SBATCH --chdir=/global/scratch/users/milesroberts/moi_lab_projects/grenenet-phase2/resources

# Build the input bundle for the Vw pilot: 10k SNPs, founder haplotype dosages,
# seed mix, and one site's first-generation pools. No ASReml here, so no licence and
# no reason to throttle.
set -euo pipefail
export TMPDIR=/global/scratch/users/milesroberts/tmp
mkdir -p "$TMPDIR"
module load r
module load bio/bcftools/1.16-gcc-11.4.0

ROOT=/global/scratch/users/milesroberts/moi_lab_projects/grenenet-phase2
JOBS=$ROOT/workflow/scripts/savio-jobs/03_linked_selection
VCF=$ROOT/resources/greneNet_final_v1.1.recode.vcf.gz
SEEDMIX=$ROOT/data/PHASE_1_2_COMBINED_kmate_arch3v2_allele_frequency_seedmix_randswitch_fixrm_biallelic.csv
TRAYS=$ROOT/data/PHASE_1_2_COMBINED_kmate_arch3v2_allele_frequency_trays_randswitch_fixrm_biallelic.csv

SITE=${1:-1}
N_CAND=${2:-60000}
N_PANEL=${3:-10000}
SEED=${4:-20261202}

OUT=$ROOT/results/$(date +%F)/vw_pilot
mkdir -p "$OUT" "$JOBS/logs"

echo "== candidates"; date '+%F %T'
Rscript --no-save "$JOBS/43a_vw_pilot_keys.R" "$SEEDMIX" "$OUT" "$N_CAND" "$SEED"

echo "== one pass over the VCF, keeping only the candidates"; date '+%F %T'
bcftools query -f '%CHROM\t%POS[\t%GT]\n' "$VCF" \
  | awk -F'\t' 'NR==FNR { k[$1] = 1; next } { if (($1":"$2) in k) print }' \
      "$OUT/panel_keys.txt" - > "$OUT/panel_genotypes.tsv"
wc -l "$OUT/panel_genotypes.tsv"

echo "== building the bundle"; date '+%F %T'
Rscript --no-save "$JOBS/43b_vw_pilot_build.R" \
  "$OUT/panel_genotypes.tsv" "$SEEDMIX" "$TRAYS" "$SITE" "$OUT/vw_pilot_site${SITE}.rds" \
  "$N_PANEL" "$SEED"

echo "== done"; date '+%F %T'
ls -lh "$OUT"
