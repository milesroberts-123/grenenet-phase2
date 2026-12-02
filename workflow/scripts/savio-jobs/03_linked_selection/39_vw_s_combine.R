#!/usr/bin/env Rscript

# Combine the per-chromosome s estimates into one genome-wide scalar.
#
# s is a mean over pairs, so chromosomes must be combined by their pair counts,
# not their locus counts: a chromosome with twice the loci contributes four times
# as many pairs to the same average. Pairs that span two chromosomes are ignored,
# since two loci on different chromosomes are unlinked and carry no LD signal.
#
# Usage: Rscript 39_vw_s_combine.R <results_dir> <out_csv>

suppressPackageStartupMessages(library(data.table))

args <- commandArgs(trailingOnly = TRUE)
if (length(args) < 2L) stop("usage: <results_dir> <out_csv>")
res_dir <- args[[1]]
out_csv <- args[[2]]

files <- list.files(res_dir, pattern = "^vw_genomewide_s_chr[0-9]+\\.csv$", full.names = TRUE)
if (!length(files)) stop("no per-chromosome s tables in ", res_dir)
d <- rbindlist(lapply(files, fread))
setorder(d, chrom)

# weight each chromosome by the number of within-chromosome pairs it contributes
d[, pairs := as.numeric(n_loci) * (n_loci - 1)]
d[, w := pairs / sum(pairs)]

genome <- data.table(
  n_loci = sum(d$n_loci),
  n_haplotypes = unique(d$n_haplotypes)[1],
  s = sum(d$w * d$s),
  s_floor = unique(d$s_floor)[1],
  n_chromosomes = nrow(d)
)
genome[, s_above_floor := s - s_floor]

print(d[, .(chrom, n_loci, s, s_above_floor = s - s_floor)])
print(genome)

fwrite(d, sub("\\.csv$", "_by_chromosome.csv", out_csv))
fwrite(genome, out_csv)
message("wrote ", out_csv)
