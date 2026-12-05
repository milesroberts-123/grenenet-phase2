#!/usr/bin/env Rscript

# Debug why est_Va_bc fails with "missing value where TRUE/FALSE needed" on the pilot
# bundle. Loads the same objects, strips every NA, and lets the error produce a
# traceback instead of being swallowed by tryCatch.

suppressPackageStartupMessages({ library(Vw); library(data.table) })
args <- commandArgs(trailingOnly = TRUE)
b <- readRDS(args[1])
c_genome <- b$c_genome; pbar0 <- b$pbar0; pbar1 <- b$pbar1
chrom <- b$chrom; pos <- b$pos; nind <- b$nind; gen <- b$generation

keep <- is.finite(pbar0) & pbar0 > 0 & pbar0 < 1 & rowSums(is.na(pbar1)) == 0L
c_genome <- c_genome[, keep, drop = FALSE]; pbar0 <- pbar0[keep]
pbar1 <- pbar1[, keep, drop = FALSE]; chrom <- chrom[keep]; pos <- pos[keep]
n_loci <- ncol(c_genome); nrep <- nrow(pbar1)
cat("loci", n_loci, "pools", nrep, "\n")
cat("range pbar0:", range(pbar0), " any NA pbar1:", anyNA(pbar1), "\n")
cat("any pbar1 == 0:", any(pbar1 == 0), " any == 1:", any(pbar1 == 1), "\n")

recomb <- as.numeric(args[2])
same <- outer(chrom, chrom, "=="); d <- abs(outer(pos, pos, "-"))
nR <- matrix(0.5, n_loci, n_loci)
nR[same] <- 1 - 0.5 * (1 - exp(-2 * d[same] * recomb)); diag(nR) <- 1
cat("nR: any NA", anyNA(nR), " range", range(nR), "\n")

paternal <- seq(1, 2 * nind, 2); maternal <- paternal + 1L
c0 <- (c_genome[paternal, ] + c_genome[maternal, ]) / 2
L <- cov(c0) * (nind - 1) / nind
cat("L: any NA", anyNA(L), " dim", dim(L), "\n")

pbar1_vw <- matrix(rep(pbar0, each = nrep), nrep, n_loci)
pbar2_vw <- pbar1

cat("\ncalling est_Va_bc with exact = TRUE ...\n")
options(error = function() { traceback(20); q("no", 1, FALSE) })
r <- est_Va_bc(pbar1 = pbar1_vw, pbar2 = pbar2_vw, L = L, nR = nR, ngen = gen, exact = TRUE)
str(r, max.level = 1)
cat("VA_BC_DEBUG_OK\n")
