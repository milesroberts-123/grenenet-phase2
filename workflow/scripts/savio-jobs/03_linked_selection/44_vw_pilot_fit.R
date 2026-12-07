#!/usr/bin/env Rscript

# Vw pilot: run the package's own estimator (ASReml mixed model) and the B&C moment
# estimator on the SAME 10k panel, so the two can be compared without a locus-set
# mismatch.
#
# Window: base -> first sampled generation of one site. In Vw's terms pbar1 is the
# earlier generation (the seed mix, replicated across the site's pools) and pbar2 the
# later one, with ngen1 = 0 and ngen2 = 1.
#
# Ne enters the drift weighting; it is read from the project's Waples table when a
# value for the site exists, else the value passed on the command line is used and
# recorded in the output so the assumption is never silent.

args <- commandArgs(trailingOnly = TRUE)
rds_file  <- args[1]
out_csv   <- args[2]
recomb    <- as.numeric(args[3])          # per bp, selfing-corrected
ne_arg    <- as.numeric(args[4])          # fallback Ne if the site has no Waples row

suppressPackageStartupMessages({
  library(data.table); library(Vw); library(asreml)
})

b <- readRDS(rds_file)
c_genome <- b$c_genome; pbar0 <- b$pbar0; pbar1 <- b$pbar1
chrom <- b$chrom; pos <- b$pos; nind <- b$nind; site <- b$site; gen <- b$generation
n_loci <- ncol(c_genome); nrep <- nrow(pbar1)
cat("site", site, "gen", gen, ":", n_loci, "loci,", nrep, "pools, nind", nind, "\n")
stopifnot(length(pbar0) == n_loci, ncol(pbar1) == n_loci)

# Vw::Q() tests any(pbar == 0) | any(pbar == 1) without na.rm, so a single missing pool
# frequency makes est_Va_bc fail with "missing value where TRUE/FALSE needed". Vw_model
# survives NAs only because it silently zeroes those cells; restrict both estimators to
# loci observed in every pool so they are computed on the same, fully observed set.
keep_locus <- is.finite(pbar0) & pbar0 > 0 & pbar0 < 1 & colSums(is.na(pbar1)) == 0L
if (any(!keep_locus)) {
  cat("dropping", sum(!keep_locus), "loci with a missing pool frequency or boundary p0\n")
  c_genome <- c_genome[, keep_locus, drop = FALSE]
  pbar0 <- pbar0[keep_locus]; pbar1 <- pbar1[, keep_locus, drop = FALSE]
  chrom <- chrom[keep_locus]; pos <- pos[keep_locus]
  n_loci <- ncol(c_genome)
}
cat("loci used by both estimators:", n_loci, "\n")

# --- nR: probability of no recombination -------------------------------------
# Haldane within a chromosome; loci on different chromosomes are unlinked (r = 0.5).
cat("building nR...\n")
same <- outer(chrom, chrom, "==")
d <- abs(outer(pos, pos, "-"))
nR <- matrix(0.5, n_loci, n_loci)
nR[same] <- 1 - 0.5 * (1 - exp(-2 * d[same] * recomb))
diag(nR) <- 1
rm(d, same); invisible(gc())
cat("nR range:", round(range(nR), 4), "\n")

# --- Ne ----------------------------------------------------------------------
ne <- ne_arg; ne_source <- "argument"
wf <- Sys.glob(file.path(dirname(rds_file), "..", "..", "..", "results", "*",
                         "waples_ne_kmate.tsv"))
wf <- wf[file.exists(wf)]
if (length(wf)) {
  w <- tryCatch(fread(wf[order(file.mtime(wf), decreasing = TRUE)][1]), error = function(e) NULL)
  if (!is.null(w) && all(c("site", "ne") %in% names(w)) && site %in% w$site) {
    ne <- w$ne[w$site == site][1]; ne_source <- basename(wf[1])
  }
}
cat("Ne =", ne, "(", ne_source, ")\n")

# --- Vw's estimator ----------------------------------------------------------
pbar1_vw <- matrix(rep(pbar0, each = nrep), nrep, n_loci)   # generation 0
pbar2_vw <- pbar1                                            # first sampled generation

t0 <- Sys.time()
vw <- tryCatch(
  Vw_model(c_genome = c_genome, nR = nR, pbar0 = pbar0, pbar1 = pbar1_vw, ngen1 = 0,
           pbar2 = pbar2_vw, ngen2 = gen, nind = nind, proj = "BLoM", LDalpha = FALSE,
           pa = 1, palpha = NA, balpha = c(NA, NA), Vs = "LoNL",
           L = NULL, Ltilde = NULL, svdL = NULL, NE = ne, Ne = ne, verbose = TRUE),
  error = function(e) conditionMessage(e))
vw_min <- as.numeric(difftime(Sys.time(), t0, units = "mins"))
if (is.character(vw)) { cat("Vw_model FAILED:", vw, "\n"); vw_est <- NA_real_ } else {
  vw_est <- as.numeric(vw$Vw_est); cat("Vw_est =", vw_est, "in", round(vw_min, 2), "min\n")
}

# --- B&C on the same loci ----------------------------------------------------
cat("computing L for est_Va_bc...\n")
paternal <- seq(1, 2 * nind, 2); maternal <- paternal + 1L
c0 <- (c_genome[paternal, ] + c_genome[maternal, ]) / 2
L <- cov(c0) * (nind - 1) / nind
rm(c0); invisible(gc())

t1 <- Sys.time()
bc <- tryCatch(
  est_Va_bc(pbar1 = pbar1_vw, pbar2 = pbar2_vw, L = L, nR = nR, ngen = gen),
  error = function(e) conditionMessage(e))
bc_min <- as.numeric(difftime(Sys.time(), t1, units = "mins"))
# est_Va_bc returns vA_BC (the additive variance, named "a") and Ne_BC (named "b")
if (is.character(bc)) { cat("est_Va_bc FAILED:", bc, "\n"); va_bc <- NA_real_; ne_bc <- NA_real_ } else {
  va_bc <- as.numeric(bc$vA_BC); ne_bc <- as.numeric(bc$Ne_BC)
  cat("vA_BC =", va_bc, " Ne_BC =", ne_bc, "in", round(bc_min, 2), "min\n")
}

pal <- if (is.character(vw)) NA_real_ else as.numeric(vw$palpha)
sig <- if (is.character(vw)) NA_real_ else as.numeric(vw$sigma2alpha)

out <- data.table(
  site = site, window = "base_to_first", ngen = gen, n_loci = n_loci, n_pools = nrep,
  nind = nind, Ne = ne, Ne_source = ne_source, recomb = recomb,
  Vw_est = vw_est, Va_bc = va_bc, Ne_bc = ne_bc, ratio = vw_est / va_bc,
  palpha = pal, sigma2alpha = sig,
  min_vw = round(vw_min, 2), min_bc = round(bc_min, 2),
  error = if (is.character(vw)) vw else if (is.character(bc)) bc else ""
)
dir.create(dirname(out_csv), showWarnings = FALSE, recursive = TRUE)
fwrite(out, out_csv)
cat("\n"); print(out)
cat("\nwrote", out_csv, "\nVW_PILOT_DONE\n")
