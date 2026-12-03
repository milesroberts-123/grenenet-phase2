#!/bin/bash
#SBATCH --job-name=44_vw_pilot_fit
#SBATCH --partition=savio4_htc
#SBATCH --qos=moilab_htc4_normal
#SBATCH --account=co_moilab
#SBATCH --cpus-per-task=4
#SBATCH --mem=48G
#SBATCH --time=08:00:00
#SBATCH --output=/global/scratch/users/milesroberts/moi_lab_projects/grenenet-phase2/workflow/scripts/savio-jobs/03_linked_selection/logs/44_vw_pilot_fit_%j.out
#SBATCH --error=/global/scratch/users/milesroberts/moi_lab_projects/grenenet-phase2/workflow/scripts/savio-jobs/03_linked_selection/logs/44_vw_pilot_fit_%j.err
#SBATCH --chdir=/global/scratch/users/milesroberts/moi_lab_projects/grenenet-phase2/resources

# One task only: the ASReml licence has a single seat and Vw_model calls asreml()
# internally. 10k loci means three dense 10k x 10k matrices (L, Lgp, Ltilde), about
# 2.4 GB, plus the ASReml fit -- 48 GB is headroom, not a requirement.
set -euo pipefail
export TMPDIR=/global/scratch/users/milesroberts/tmp
mkdir -p "$TMPDIR"
module load r

ROOT=/global/scratch/users/milesroberts/moi_lab_projects/grenenet-phase2
JOBS=$ROOT/workflow/scripts/savio-jobs/03_linked_selection
SITE=${1:-1}
RECOMB=${2:-8.06452e-10}
NE=${3:-16}
mkdir -p "$JOBS/logs"

RDS=$(ls -t $ROOT/results/*/vw_pilot/vw_pilot_site${SITE}.rds 2>/dev/null | head -1)
if [[ -z "${RDS:-}" ]]; then
  echo "ERROR: no pilot bundle for site $SITE (run 43_vw_pilot_build.sbatch)" >&2
  exit 1
fi
OUTDIR=$(dirname "$RDS")
echo "bundle: $RDS"

echo "== fit"; date '+%F %T'
Rscript --no-save "$JOBS/44_vw_pilot_fit.R" "$RDS" "$OUTDIR/vw_pilot_fit_site${SITE}.csv" \
  "$RECOMB" "$NE"
echo "== done"; date '+%F %T'
