#!/bin/bash
#SBATCH --job-name=50_vw_genotypes
#SBATCH --partition=savio4_htc
#SBATCH --qos=moilab_htc4_normal
#SBATCH --account=co_moilab
#SBATCH --cpus-per-task=2
#SBATCH --mem=16G
#SBATCH --time=06:00:00
#SBATCH --output=/global/scratch/users/milesroberts/moi_lab_projects/grenenet-phase2/workflow/scripts/savio-jobs/03_linked_selection/logs/50_vw_genotypes_%j.out
#SBATCH --error=/global/scratch/users/milesroberts/moi_lab_projects/grenenet-phase2/workflow/scripts/savio-jobs/03_linked_selection/logs/50_vw_genotypes_%j.err
#SBATCH --chdir=/global/scratch/users/milesroberts/moi_lab_projects/grenenet-phase2/resources

# One pass over the founder VCF writing every record's phased genotypes as 462 raw
# bytes (0/1), plus a separate chrom/pos table. 3.24M records x 462 = 1.5 GB, against
# ~6 GB of text if the GT strings were kept.
#
# Byte order within a record is the order Vw_model expects: for individual i,
# byte 2i-1 is its first haplotype and byte 2i its second (paternal <- seq(1, 2*nind, 2)).
set -euo pipefail
module load bio/bcftools/1.16-gcc-11.4.0

ROOT=/global/scratch/users/milesroberts/moi_lab_projects/grenenet-phase2
VCF=$ROOT/resources/greneNet_final_v1.1.recode.vcf.gz
OUT=$ROOT/results/vw_genome
mkdir -p "$OUT"

rm -f "$OUT/vw_genome.bin" "$OUT/vw_genome.pos.tsv"
echo "== extracting  $(date '+%F %T')"
bcftools query -f '%CHROM\t%POS[\t%GT]\n' "$VCF" \
  | awk -F'\t' -v bin="$OUT/vw_genome.bin" -v pos="$OUT/vw_genome.pos.tsv" '
      {
        print $1 "\t" $2 >> pos
        for (i = 3; i <= NF; i++) {
          n = split($i, a, "|")
          if (n != 2) { print "unphased or missing GT at " $1 ":" $2 > "/dev/stderr"; exit 1 }
          printf "%c%c", a[1] + 0, a[2] + 0
        }
      }' >> "$OUT/vw_genome.bin"

echo "== sizes  $(date '+%F %T')"
RECS=$(wc -l < "$OUT/vw_genome.pos.tsv")
BYTES=$(stat -c %s "$OUT/vw_genome.bin")
echo "records: $RECS   bytes: $BYTES   expected: $((RECS * 462))"
if [[ "$((RECS * 462))" -ne "$BYTES" ]]; then
  echo "ERROR: byte count does not match 462 per record" >&2
  exit 1
fi
echo "== done  $(date '+%F %T')"
