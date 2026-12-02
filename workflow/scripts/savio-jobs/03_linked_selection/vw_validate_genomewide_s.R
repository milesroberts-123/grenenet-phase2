#!/usr/bin/env Rscript

# Does the trace identity reproduce a brute-force mean r^2?
#
# Builds 462 haplotypes x 1500 loci with LD (a Gaussian process along the
# chromosome), runs the real 38_vw_genomewide_s.R on it, and compares its s with
# the direct double loop over all pairs. Also checks the per-bin values the same
# way, and that s does not depend on the block size.
#
# Run: Rscript vw_validate_genomewide_s.R

suppressPackageStartupMessages(library(data.table))
here <- dirname(normalizePath(sub("^--file=", "", grep("^--file=", commandArgs(FALSE), value = TRUE))))
script <- file.path(here, "38_vw_genomewide_s.R")
stopifnot(file.exists(script))

set.seed(11)
m <- 462L; n <- 1500L
pos <- sort(sample.int(4e7, n))
# LD: latent Gaussian process with a 150 kb decay, thresholded to 0/1 haplotypes
D <- abs(outer(pos, pos, "-"))
Sigma <- exp(-D / 1.5e5)
Z <- matrix(rnorm(m * n), m, n) %*% chol(Sigma)   # haplotypes x loci, LD along the loci
H <- (Z > 0) * 1L
# drop any monomorphic locus, which would divide by zero
keep <- colSums(H) > 0 & colSums(H) < m
H <- H[, keep, drop = FALSE]
pos <- pos[keep]

dir <- file.path(tempdir(), "gws_fixture")
unlink(dir, recursive = TRUE); dir.create(dir, recursive = TRUE)
cache <- file.path(dir, "cache.tsv")
# the cache is loci x (pos, haplotypes), i.e. the transpose of H
fwrite(as.data.table(cbind(pos = pos, as.data.frame(t(H)))), cache,
       sep = "\t", col.names = FALSE)

brute <- function(H, pos, bin = 1e7) {
  X <- scale(H, center = TRUE, scale = TRUE)   # unit-variance columns
  m <- nrow(X); n <- ncol(X)
  R <- crossprod(X) / (m - 1)                   # correlations
  ut <- upper.tri(R)
  s <- 2 * sum(R[ut]^2) / (n * (n - 1))
  bo <- floor(pos / bin)
  bins <- vapply(sort(unique(bo)), function(b) {
    j <- which(bo == b)
    if (length(j) < 100L) return(NA_real_)
    Rb <- crossprod(X[, j, drop = FALSE]) / (m - 1)
    u <- upper.tri(Rb)
    2 * sum(Rb[u]^2) / (length(j) * (length(j) - 1))
  }, numeric(1))
  list(s = s, bins = data.table(bin = sort(unique(bo)), s = bins))
}

ref <- brute(H, pos)
out_csv <- file.path(dir, "s.csv")
st <- system2(file.path(R.home("bin"), "Rscript"),
              c("--no-save", script, cache, "1", out_csv, "500"),
              stdout = TRUE, stderr = TRUE)
cat(paste(tail(st, 6), collapse = "\n"), "\n")
if (!file.exists(out_csv)) stop("the script produced no output")

got <- fread(out_csv)
bins <- fread(sub("\\.csv$", "_bins.csv", out_csv))

rel <- abs(got$s - ref$s) / abs(ref$s)
cat(sprintf("brute force s = %.8f   trace s = %.8f   relative error = %.2e\n",
            ref$s, got$s, rel))
stopifnot(rel < sqrt(.Machine$double.eps))

cmp <- merge(ref$bins[!is.na(s)], bins[!is.na(s)], by = "bin", suffixes = c("_ref", "_trace"))
stopifnot(nrow(cmp) > 0)
rel_b <- max(abs(cmp$s_ref - cmp$s_trace) / abs(cmp$s_ref))
cat(sprintf("per-bin maximum relative error = %.2e over %d bins\n", rel_b, nrow(cmp)))
stopifnot(rel_b < sqrt(.Machine$double.eps))

# and the answer must not depend on the block size
out2 <- file.path(dir, "s_big_block.csv")
invisible(system2(file.path(R.home("bin"), "Rscript"),
                  c("--no-save", script, cache, "1", out2, "2000"),
                  stdout = TRUE, stderr = TRUE))
got2 <- fread(out2)
cat(sprintf("block 2000 vs 500: difference = %.2e\n", abs(got2$s - got$s)))
stopifnot(abs(got2$s - got$s) / abs(got$s) < sqrt(.Machine$double.eps))

cat("\ntrace identity reproduces brute force\nGENOMEWIDE_S_OK\n")
