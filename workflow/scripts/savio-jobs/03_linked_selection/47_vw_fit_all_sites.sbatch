#!/bin/bash
#SBATCH --job-name=47_vw_fit_all
#SBATCH --partition=savio4_htc
#SBATCH --qos=moilab_htc4_normal
#SBATCH --account=co_moilab
#SBATCH --array=0-29%1
#SBATCH --cpus-per-task=2
#SBATCH --mem=48G
#SBATCH --time=08:00:00
#SBATCH --output=/global/scratch/users/milesroberts/moi_lab_projects/grenenet-phase2/workflow/scripts/savio-jobs/03_linked_selection/logs/47_vw_fit_all_%A_%a.out
#SBATCH --error=/global/scratch/users/milesroberts/moi_lab_projects/grenenet-phase2/workflow/scripts/savio-jobs/03_linked_selection/logs/47_vw_fit_all_%A_%a.err
#SBATCH --chdir=/global/scratch/users/milesroberts/moi_lab_projects/grenenet-phase2/resources

# One Vw fit per site, throttled to a single task: the ASReml licence has one seat and
# Vw_model calls asreml() internally. Each task is small (10k loci, ~1 min fit), so the
# throttle costs little and is the one case where it is correct.
set -euo pipefail
export TMPDIR=/global/scratch/users/milesroberts/tmp
mkdir -p "$TMPDIR"
module load r

ROOT=/global/scratch/users/milesroberts/moi_lab_projects/grenenet-phase2
JOBS=$ROOT/workflow/scripts/savio-jobs/03_linked_selection
SITES=(1 2 4 5 6 9 10 11 12 13 23 24 25 26 27 28 32 37 42 43 45 46 48 49 52 53 54 55 57 60)
S=${SITES[$SLURM_ARRAY_TASK_ID]}
echo "task $SLURM_ARRAY_TASK_ID -> site $S  $(date '+%F %T')"

RDS=$(ls -t $ROOT/results/*/vw_pilot/vw_pilot_site${S}.rds 2>/dev/null | head -1)
if [[ -z "${RDS:-}" ]]; then
  echo "ERROR: no bundle for site $S" >&2
  exit 1
fi
OUTDIR=$(dirname "$RDS")
Rscript --no-save "$JOBS/44_vw_pilot_fit.R" "$RDS" "$OUTDIR/vw_pilot_fit_site${S}.csv" 8.06452e-10 16
echo "done $S  $(date '+%F %T')"
