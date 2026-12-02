#!/bin/bash
#SBATCH --job-name=38_vw_genomewide_s
#SBATCH --account=co_moilab
#SBATCH --partition=savio4_htc
#SBATCH --qos=moilab_htc4_normal
#SBATCH --nodes=1
#SBATCH --ntasks=1
#SBATCH --array=1-5
# One task per chromosome: builds that chromosome's founder haplotype cache
# (MAF >= 0.05, complete calls), restricts it to loci the experiment also
# measures, then accumulates tr((XX')^2) in blocks to get s without forming the
# locus-by-locus matrix. No asreml seat needed: this does not load Vw.
#SBATCH --cpus-per-task=8
#SBATCH --mem=64G
#SBATCH --time=12:00:00
#SBATCH --mail-type=END,FAIL
#SBATCH --mail-user=milesroberts@berkeley.edu
#SBATCH --output=/global/scratch/users/milesroberts/moi_lab_projects/grenenet-phase2/workflow/scripts/savio-jobs/03_linked_selection/logs/%x_%A_%a.out
#SBATCH --chdir=/global/scratch/users/milesroberts/moi_lab_projects/grenenet-phase2/resources

set -euo pipefail

# R cannot create a temp dir in Savio's default /tmp
export TMPDIR=/global/scratch/users/milesroberts/tmp
mkdir -p "$TMPDIR"
module load r

ROOT=/global/scratch/users/milesroberts/moi_lab_projects/grenenet-phase2
JOBS=$ROOT/workflow/scripts/savio-jobs/03_linked_selection
VCF=$ROOT/resources/greneNet_final_v1.1.recode.vcf.gz
BCF=$ROOT/workflow/.snakemake/conda/7527142a2da7f7dea129024c4e749abc_/bin/bcftools
CATALOGUE=$ROOT/data/PHASE_1_2_COMBINED_kmate_arch3v2_allele_frequency_seedmix_randswitch_fixrm_biallelic.csv
CHROM=${SLURM_ARRAY_TASK_ID}
OUT=$ROOT/results/$(date +%F)
mkdir -p "$OUT"

if [[ ! -s "$VCF" ]]; then echo "ERROR: VCF missing: $VCF" >&2; exit 1; fi
if [[ ! -s "$CATALOGUE" ]]; then echo "ERROR: catalogue missing: $CATALOGUE" >&2; exit 1; fi

# haplotypes x loci: pos then 462 0/1 fields, MAF >= 0.05, complete calls only.
# The VCF is phased, so each accession contributes its two haplotypes directly.
CACHE=$TMPDIR/vw_founder_chr${CHROM}_genome.tsv
if [[ ! -s "$CACHE" ]]; then
  echo "building $CACHE"
  "$BCF" query -r "$CHROM" -f '%POS\t[%GT\t]\n' "$VCF" 2>/dev/null \
  | awk -F'\t' 'BEGIN{OFS="\t"}
      {
        pos=$1; s=0; nh=0; line=pos; bad=0
        for (i=2; i<=NF; i++) {
          gt=$i
          if (gt=="") continue
          if (gt=="." || gt=="./." || gt==".|.") { bad=1; break }
          a=substr(gt,1,1); b=substr(gt,3,1)
          if (a=="." || b==".") { bad=1; break }
          s += a + b; nh += 2
          line = line OFS a OFS b
        }
        if (bad || nh == 0) next
        af = s/nh
        if (af < 0.05 || af > 0.95) next
        print line
      }' > "$CACHE"
fi

NCOL=$(head -1 "$CACHE" | awk -F'\t' '{print NF-1}')
echo "cache: $(wc -l < "$CACHE") loci x ${NCOL} haplotypes"
if [[ "$NCOL" -ne 462 ]]; then
  echo "ERROR: expected 462 haplotypes (231 accessions x 2), got ${NCOL}" >&2
  exit 1
fi

Rscript --no-save "$JOBS/38_vw_genomewide_s.R" \
  "$CACHE" "$CHROM" "$OUT/vw_genomewide_s_chr${CHROM}.csv" 50000 1e7 "$CATALOGUE"
