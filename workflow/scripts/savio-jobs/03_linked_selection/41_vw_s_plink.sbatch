#!/bin/bash
#SBATCH --job-name=41_vw_s_plink
#SBATCH --account=co_moilab
#SBATCH --partition=savio4_htc
#SBATCH --qos=moilab_htc4_normal
#SBATCH --nodes=1
#SBATCH --ntasks=1
# One task: one pass over the PLINK LD table, squaring the correlation column and
# summing. s = mean r^2 over every pair in the table.
#SBATCH --cpus-per-task=1
#SBATCH --mem=8G
#SBATCH --time=6:00:00
#SBATCH --mail-type=END,FAIL
#SBATCH --mail-user=milesroberts@berkeley.edu
#SBATCH --output=/global/scratch/users/milesroberts/moi_lab_projects/grenenet-phase2/workflow/scripts/savio-jobs/03_linked_selection/logs/%x_%A.out
#SBATCH --chdir=/global/scratch/users/milesroberts/moi_lab_projects/grenenet-phase2/resources

set -euo pipefail
export TMPDIR=/global/scratch/users/milesroberts/tmp
mkdir -p "$TMPDIR"
module load r

ROOT=/global/scratch/users/milesroberts/moi_lab_projects/grenenet-phase2
VCOR=$ROOT/workflow/results/plink/greneNet.vcor
OUT=$ROOT/results/$(date +%F)
mkdir -p "$OUT"

if [[ ! -s "$VCOR" ]]; then echo "ERROR: no LD table at $VCOR" >&2; exit 1; fi
echo "reading $VCOR ($(du -h "$VCOR" | cut -f1))"

# columns: #CHROM_A POS_A ID_A MAJ_A CHROM_B POS_B ID_B MAJ_B UNPHASED_R
# s = sum(R^2) / number of pairs. Row counts are kept per chromosome so the output
# says which part of the genome the table covers, and malformed rows are counted
# rather than silently treated as zero.
awk -F'\t' '
  NR == 1 { next }
  {
    r = $9
    if (r !~ /^-?[0-9]+[.][0-9eE+-]+$/ && r !~ /^-?[0-9]+$/ && r !~ /^-?[0-9]+[eE][+-]?[0-9]+$/) { bad++; next }
    s += r * r
    n++
    c[$1]++
    cs[$1] += r * r
  }
  END {
    for (k in c) printf "chrom\t%s\t%0.10g\t%d\n", k, cs[k], c[k]
    printf "total\tNA\t%0.10f\t%d\n", s, n
    printf "malformed\tNA\t0\t%d\n", bad + 0
  }' "$VCOR" > "$TMPDIR/vw_plink_r2_by_chrom.tsv"

echo "--- per chromosome (sum of r^2, pairs):"
head -n -2 "$TMPDIR/vw_plink_r2_by_chrom.tsv"

Rscript --no-save -e '
a <- commandArgs(trailingOnly = TRUE)
d <- read.delim(a[1], header = FALSE, col.names = c("what", "chrom", "sum_r2", "n_pairs"))
tot <- d[d$what == "total", ]
bad <- d[d$what == "malformed", "n_pairs"]
chr <- d[d$what == "chrom", ]
chr$s <- chr$sum_r2 / chr$n_pairs
out <- data.frame(source = "plink_vcor", s = tot$sum_r2 / tot$n_pairs,
                  n_pairs = tot$n_pairs, n_malformed = bad,
                  chromosomes = paste(sort(as.integer(chr$chrom)), collapse = ","))
write.csv(out, file.path(a[2], "vw_s_plink.csv"), row.names = FALSE)
write.csv(chr[, c("chrom", "n_pairs", "sum_r2", "s")],
          file.path(a[2], "vw_s_plink_by_chrom.csv"), row.names = FALSE)
cat("\ns =", out$s, " over", format(out$n_pairs, big.mark = ","), "pairs;  malformed rows:",
    out$n_malformed, ";  chromosomes:", out$chromosomes, "\n")
' "$TMPDIR/vw_plink_r2_by_chrom.tsv" "$OUT"

echo "wrote $OUT/vw_s_plink.csv"
