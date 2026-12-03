#!/usr/bin/env Rscript

# Step 1 of the Vw pilot: choose candidate loci from the biallelic SNP catalogue and
# write them as chrom:pos keys, so a single pass over the founder VCF can keep only
# those records (the VCF has no index we rely on, and pulling 10k sites out of 3.24M
# from a stream is cheaper than indexing it).
#
# Candidates are oversampled: not every catalogue SNP is in the VCF, so we draw
# n_cand, keep whatever the VCF has, and take n_panel from the survivors in step 2.

args <- commandArgs(trailingOnly = TRUE)
seedmix_csv <- args[1]
out_dir     <- args[2]
n_cand      <- as.integer(args[3])
seed        <- as.integer(args[4])

suppressPackageStartupMessages(library(data.table))
dir.create(out_dir, showWarnings = FALSE, recursive = TRUE)

sm <- fread(seedmix_csv, select = c("chrom", "pos", "class", "X0_0_0"))
# the catalogue names chromosomes Chr1..Chr5, the founder VCF names them 1..5; keys
# are written in the VCF's form or nothing ever matches
sm[, chrom := sub("^Chr", "", chrom)]
snp <- sm[class == "snp" & is.finite(X0_0_0) & X0_0_0 > 0 & X0_0_0 < 1]
set.seed(seed)
cand <- snp[sample.int(nrow(snp), min(n_cand, nrow(snp)))]
cand <- unique(cand, by = c("chrom", "pos"))

fwrite(cand[, .(key = paste0(chrom, ":", pos))], file.path(out_dir, "panel_keys.txt"),
       col.names = FALSE)
fwrite(cand[, .(chrom, pos, p0 = X0_0_0)], file.path(out_dir, "panel_cand.csv"))
cat("candidate SNPs:", nrow(cand), "of", nrow(snp), "catalogue SNPs\n")
