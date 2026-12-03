#!/usr/bin/env Rscript

# Smoke test for Vw's own estimator (ASReml mixed model) on synthetic data whose
# shape matches ours: 2*nind haplotype rows, pools as replicate rows of frequencies,
# and a base generation (ngen1 = 0) compared with generation 1 (ngen2 = 1).
#
# The point is not a number -- it is to learn the call signature in practice:
# which of pa / palpha / balpha can stay NA, whether proj = "BLoM" needs svdL, and
# what the returned object contains. Several argument combinations are attempted so
# one submission answers as much as possible.

suppressPackageStartupMessages({ library(Vw); library(asreml) })

set.seed(7)
n_loci <- 200L; nind <- 50L; nrep <- 3L
spacing <- 1000                      # bp between adjacent loci
p0 <- runif(n_loci, 0.2, 0.8)
SNPs <- seq_len(n_loci) * spacing

# 2*nind x n_loci phased dosages; Vw takes odd rows as paternal
c_genome <- matrix(rbinom(2L * nind * n_loci, 1L, rep(p0, each = 2L * nind)),
                   2L * nind, n_loci)

# replicate allele frequencies at generation 1: drift + sampling, small enough that
# ASReml has signal to fit
p1 <- p0 + rnorm(n_loci, 0, 0.02)
p1 <- pmin(pmax(p1, 0.01), 0.99)
pbar1 <- matrix(rep(p0, each = nrep), nrep, n_loci)          # base = generation 0
pbar2 <- matrix(rbinom(nrep * n_loci, 200, rep(p1, each = nrep)) / 200, nrep, n_loci)
pbar0 <- matrix(p0, 1, n_loci)

nR <- form_nR(SNPs = SNPs, RecombRate = 8.06452e-10, HapLength = 1, AtleastOneRecomb = FALSE)
cat("nR: dim", dim(nR), " range", round(range(nR), 3), "\n")
Ne <- 50

attempt <- function(label, args) {
  cat("\n===", label, "\n")
  res <- tryCatch(do.call(Vw_model, args), error = function(e) conditionMessage(e))
  if (is.character(res)) { cat("FAILED:", res, "\n"); return(invisible(NULL)) }
  cat("returned:", paste(names(res), collapse = ", "), "\n")
  str(res, max.level = 1)
  invisible(res)
}

# L and Ltilde have no defaults: passing NULL explicitly triggers the internal
# branch that builds them from c_genome (an omitted argument is an error).
base_args <- list(
  c_genome = c_genome, nR = nR, pbar0 = pbar0, pbar1 = pbar1, ngen1 = 0,
  pbar2 = pbar2, ngen2 = 1, nind = nind, proj = "BLoM", Vs = "LoNL",
  L = NULL, Ltilde = NULL, svdL = NULL,
  NE = Ne, Ne = Ne, verbose = TRUE
)

# 1. diagonal effect covariance, no alpha model supplied
r1 <- attempt("LDalpha = FALSE, palpha = NA, balpha = c(NA, NA)",
              c(base_args, list(LDalpha = FALSE, pa = 1, palpha = NA, balpha = c(NA, NA))))

# 2. same, with an explicit exponent
if (is.null(r1)) {
  r2 <- attempt("LDalpha = FALSE, palpha = 0",
                c(base_args, list(LDalpha = FALSE, pa = 1, palpha = 0, balpha = c(NA, NA))))
}

# 3. LD-aware covariance over a small panel (n x n is fine at 200 loci)
r3 <- attempt("LDalpha = TRUE, palpha = 0",
              c(base_args, list(LDalpha = TRUE, pa = 1, palpha = 0, balpha = c(NA, NA))))

cat("\nVW_SMOKE_DONE\n")
