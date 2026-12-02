#!/usr/bin/env Rscript

# Genome-wide LD scalar s for the Vw estimator, without ever forming the
# locus-by-locus matrix.
#
# s is the mean squared correlation over all pairs of loci, weighted by the
# probability that the pair has not recombined. For this system that weight is
# ~1 at every distance the genome can offer: with r = 8.06452e-10,
# nR(d) = (1 - 0.5(1 - exp(-2 r d)))^2 is 0.998 at 1 Mb and still 0.83 across a
# whole 119 Mb chromosome. So s is, to within a fraction of a percent, the plain
# average r^2 over all pairs -- and that average does not need the pairs:
#
#   R = X'X/n  (unit diagonal after standardising each locus over haplotypes)
#   sum_{i != j} r_ij^2 = ||R||_F^2 - n = tr((XX')^2)/n^2 - n
#
# XX' is only (haplotypes x haplotypes) = 462 x 462, accumulated in blocks, so
# the whole genome costs O(n * 462^2) rather than O(n^2 * 462). The same
# accumulation restricted to a region gives that region's s, which is how the
# heterogeneity across the genome is measured rather than assumed away.
#
# The founder panel contributes a sampling floor of about 1/m_haplotypes to every
# r^2; s_floor = 1/462 is reported alongside s so it can be subtracted.
#
# Usage: Rscript 38_vw_genomewide_s.R <cache_tsv> <chrom> <out_csv> [block] [bin_bp]

suppressPackageStartupMessages(library(data.table))

args <- commandArgs(trailingOnly = TRUE)
if (length(args) < 3L) stop("usage: <cache_tsv> <chrom> <out_csv> [block] [bin_bp] [catalogue_csv]")
cache_file <- args[[1]]
chrom      <- args[[2]]
out_csv    <- args[[3]]
block      <- if (length(args) >= 4L) as.integer(args[[4]]) else 50000L
bin_bp     <- if (length(args) >= 5L) as.numeric(args[[5]]) else 1e7
catalogue  <- if (length(args) >= 6L) args[[6]] else NA_character_

ts <- function(...) message(sprintf("[%s] %s", format(Sys.time(), "%H:%M:%S"), paste0(...)))
t0 <- proc.time()

ts("reading ", cache_file)
D <- fread(cache_file, header = FALSE, colClasses = "integer", showProgress = FALSE)
pos <- D[[1L]]
n <- nrow(D)
m <- ncol(D) - 1L
ts("loci ", n, " x haplotypes ", m)
if (m != 462L) stop("expected 462 haplotypes (231 accessions x 2), got ", m)

# s must be computed on the loci the experiment actually measures, since Q sees
# only those; the founder VCF carries variants the variant catalogue does not
if (!is.na(catalogue)) {
  cat_tab <- fread(catalogue, select = c("chrom", "pos"))
  cat_pos <- cat_tab$pos[cat_tab$chrom == paste0("Chr", chrom)]
  keep <- D[[1L]] %in% cat_pos
  ts("in the experiment catalogue: ", sum(keep), " of ", n, " founder loci")
  if (sum(keep) < 1000L) stop("too few loci shared with the catalogue")
  D <- D[keep]
  pos <- D[[1L]]
  n <- nrow(D)
  rm(cat_tab); invisible(gc())
}

# accumulators: XX' overall and per distance bin, each only m x m
G <- matrix(0, m, m)
n_bin <- integer(0)
G_bin <- list()
bin_of <- floor(pos / bin_bp)
if (sum(bin_of == 0L) < 100L) bin_of <- floor((pos - min(pos)) / bin_bp)

# stream blocks of loci: each row of the cache is one complete locus, so a block
# is transposed to haplotypes x loci and standardised without ever holding the
# whole matrix in memory twice
for (b in seq(1L, n, by = block)) {
  idx <- b:min(b + block - 1L, n)
  B <- as.matrix(D[idx, -1L, with = FALSE])          # loci x haplotypes
  X <- t(B)                                          # haplotypes x loci
  rm(B)
  # standardise each LOCUS (a column of X) over haplotypes, not each haplotype
  mu <- colMeans(X)
  var_l <- colMeans(X^2) - mu^2
  if (any(!is.finite(var_l)) || any(var_l <= 0)) {
    stop("a locus has zero variance over haplotypes: ", pos[idx[which(var_l <= 0)][1]])
  }
  X <- sweep(X, 2L, mu, "-")
  X <- sweep(X, 2L, sqrt(var_l), "/")
  G <- G + tcrossprod(X)
  for (bn in unique(bin_of[idx])) {
    j <- which(bin_of[idx] == bn)
    key <- as.character(bn)
    if (is.null(G_bin[[key]])) G_bin[[key]] <- matrix(0, m, m)
    G_bin[[key]] <- G_bin[[key]] + tcrossprod(X[, j, drop = FALSE])
    n_bin[key] <- if (is.na(n_bin[key])) length(j) else n_bin[key] + length(j)
  }
  if (b %% (10L * block) == 1L) ts("loci ", b, " / ", n)
}
rm(D); invisible(gc())

# X is standardised so that every locus (column) has sum of squares m over the m
# haplotypes, hence the correlation matrix is R = XX'/m with a unit diagonal and
# sum_{i != j} r_ij^2 = tr((XX')^2)/m^2 - n_loci
s_from_G <- function(Gm, n_loc, m_hap) {
  tr2 <- sum(Gm * Gm)                        # tr(G^2), G symmetric
  sum_r2 <- tr2 / m_hap^2 - n_loc            # over all ordered pairs minus diagonal
  sum_r2 / (n_loc * (n_loc - 1))             # = 2 * sum_{i<j} r^2 / (n(n-1))
}

s_all <- s_from_G(G, n, m)
ts("genome segment: n = ", n, "  s = ", signif(s_all, 6),
   "  floor 1/m = ", signif(1 / m, 4))

bins <- data.table(
  bin = as.integer(names(G_bin)),
  n_loci = as.integer(n_bin[names(G_bin)]),
  s = vapply(names(G_bin), function(k) {
    nb <- n_bin[[k]]
    if (nb < 100L) NA_real_ else s_from_G(G_bin[[k]], nb, m)
  }, numeric(1))
)
bins[, `:=`(chrom = chrom, bin_start = bin * bin_bp, bin_end = (bin + 1) * bin_bp,
            s_floor = 1 / m)]
setorder(bins, bin)

out <- data.table(chrom = chrom, n_loci = n, n_haplotypes = m,
                  s = s_all, s_floor = 1 / m,
                  seconds = round((proc.time() - t0)["elapsed"], 1))
fwrite(out, out_csv)
fwrite(bins, sub("\\.csv$", "_bins.csv", out_csv))
print(out)
ts("wrote ", out_csv, " and the per-bin table")
