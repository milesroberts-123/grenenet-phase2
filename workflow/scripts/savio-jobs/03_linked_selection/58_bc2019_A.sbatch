#!/bin/bash
#SBATCH --job-name=58_bc2019_A
#SBATCH --account=co_moilab
#SBATCH --partition=savio4_htc
#SBATCH --qos=moilab_htc4_normal
#SBATCH --nodes=1
#SBATCH --ntasks=1
# One task: every founder-VCF / catalogue-SNP window, A(d) Eq 55 for d = 0..5.
# No ASReml, no network; the founder binary is read one chromosome at a time.
#SBATCH --cpus-per-task=2
#SBATCH --mem=32G
#SBATCH --time=12:00:00
#SBATCH --mail-type=END,FAIL
#SBATCH --mail-user=milesroberts@berkeley.edu
#SBATCH --output=/global/scratch/users/milesroberts/moi_lab_projects/grenenet-phase2/workflow/scripts/savio-jobs/03_linked_selection/logs/%x_%A.out
#SBATCH --chdir=/global/scratch/users/milesroberts/moi_lab_projects/grenenet-phase2/resources

set -euo pipefail
export TMPDIR=/global/scratch/users/milesroberts/tmp
mkdir -p "$TMPDIR"
module load r

ROOT=/global/scratch/users/milesroberts/moi_lab_projects/grenenet-phase2
JOBS=$ROOT/workflow/scripts/savio-jobs/03_linked_selection
BIN=$ROOT/results/vw_genome/vw_genome.bin
POS=$ROOT/results/vw_genome/vw_genome.pos.tsv
SEEDMIX=$ROOT/data/PHASE_1_2_COMBINED_kmate_arch3v2_allele_frequency_seedmix_randswitch_fixrm_biallelic.csv
OUT=$ROOT/results/$(date +%F)/bc2019
WIN=${1:-10000}
DMAX=${2:-5}
mkdir -p "$OUT"

if [[ ! -s "$BIN" || ! -s "$POS" ]]; then
  echo "ERROR: founder genotypes missing; run 50_vw_genomewide_genotypes.sbatch first" >&2
  exit 1
fi
if [[ ! -s "$SEEDMIX" ]]; then
  echo "ERROR: seed-mix table missing: $SEEDMIX" >&2
  exit 1
fi

echo "bin: $BIN  ($(stat -c %s "$BIN") bytes, $(wc -l < "$POS") records)"
echo "out: $OUT  window: $WIN loci  d_max: $DMAX"

Rscript --no-save "$JOBS/58_bc2019_A.R" \
  "$BIN" "$POS" "$SEEDMIX" "$WIN" "$OUT" "$DMAX"
