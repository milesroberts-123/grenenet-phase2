#!/bin/bash
#SBATCH --job-name=vw_smoke
#SBATCH --partition=savio4_htc
#SBATCH --qos=savio_lowprio
#SBATCH --account=co_moilab
#SBATCH --cpus-per-task=2
#SBATCH --mem=16G
#SBATCH --time=02:00:00
#SBATCH --output=logs/vw_smoke_%j.out
#SBATCH --error=logs/vw_smoke_%j.err

# Single task by necessity: the ASReml licence has one seat, and Vw_model sets
# asreml.options(Cfixed = TRUE) internally.
set -euo pipefail

module load r
export TMPDIR=/global/scratch/users/milesroberts/tmp
mkdir -p "$TMPDIR"

JOBS=/global/scratch/users/milesroberts/moi_lab_projects/grenenet-phase2/workflow/scripts/savio-jobs/03_linked_selection
mkdir -p "$JOBS/logs"

echo "host: $(hostname)  start: $(date '+%F %T')"
Rscript --no-save "$JOBS/vw_smoke_test.R"
echo "end: $(date '+%F %T')"
