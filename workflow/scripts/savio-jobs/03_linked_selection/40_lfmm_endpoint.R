#!/usr/bin/env Rscript

# LFMM on the endpoint of every plot, the reference's design generalised to
# unbalanced sampling.
#
# The reference kMate analysis fits one model on the FINAL generation: rows are
# site_gen_plot pools, Y = AF(final) - p0, X = one climate axis. Their sampling
# was balanced, so "final generation" is the same for every plot. Ours is not --
# plots end at generations 1 to 5 (84/60/108/34/66) -- so "final" has to mean each
# plot's OWN last sample, and elapsed generations then vary across rows.
#
# That variation is the one thing this design must not ignore: drift variance and
# the size of the cumulative change both grow with exposure, and plots are spread
# unevenly across sites, so time and climate are partly confounded. The model is
#
#     Y = [bio1, ngen]  ->  dp = p_hat(last) - p0
#
# with both predictors z-scored, so the bio1 coefficient is estimated at constant
# elapsed time. bio1 is a site constant (mean of the site-year table, 2018-2022),
# not a per-year value: with endpoints spread across years a per-year predictor
# would itself vary with exposure.
#
# K is re-derived on THIS matrix, by broken stick and then a lambda sweep, because
# K=16 (their gen-9 matrix) and K=5 (our per-generation matrices) are answers
# about different matrices.
#
# Usage: Rscript 40_lfmm_endpoint.R <trays> <seedmix> <climate_rda> <out_dir> \
#                                   <workdir> <min_generations> <K|auto> [ks]

suppressPackageStartupMessages({library(data.table); library(lfmm)})
here <- dirname(normalizePath(sub("^--file=", "", grep("^--file=", commandArgs(FALSE), value = TRUE))))
source(file.path(here, "lfmm_input.R"))

args <- commandArgs(trailingOnly = TRUE)
if (length(args) < 7L) stop("usage: <trays> <seedmix> <climate_rda> <out_dir> <workdir> <min_generations> <K|auto> [ks]")
trays_csv  <- args[[1]]
seedmix_csv <- args[[2]]
climate_rda <- args[[3]]
out_dir    <- args[[4]]
workdir    <- args[[5]]
min_gens   <- as.integer(args[[6]])
Kspec      <- args[[7]]
ks         <- if (length(args) >= 8L) as.integer(strsplit(args[[8]], ",")[[1]]) else c(5L, 10L, 16L, 20L, 25L, 30L)

maf_min <- 0.05
dir.create(out_dir, recursive = TRUE, showWarnings = FALSE)
dir.create(workdir, recursive = TRUE, showWarnings = FALSE)
ts <- function(...) message(sprintf("[%s] %s", format(Sys.time(), "%H:%M:%S"), paste0(...)))
t0 <- proc.time()

# ---------------------------------------------------------------------------
# 1. one row per plot: its last sampled generation
# ---------------------------------------------------------------------------
smx <- lfmm_load_seedmix(seedmix_csv)
D <- lfmm_extract_nonsnp(trays_csv, smx$keep_rec, workdir)
pools <- names(D)
gen <- as.integer(sub("^[0-9]+_([0-9]+)_.*$", "\\1", pools))
site <- as.integer(sub("_.*", "", pools))
plot_id <- sub("^[0-9]+_[0-9]+_", "", pools)
if (anyNA(gen)) stop("could not parse generations from the trays header")

plot_key <- paste(site, plot_id)
n_seen <- tapply(gen, plot_key, function(g) length(unique(g)))
last_gen <- tapply(gen, plot_key, max)
keep_plot <- names(n_seen)[n_seen >= min_gens]
ts("plots: ", length(unique(plot_key)), "  with >= ", min_gens,
   " sampled generations: ", length(keep_plot))

# the pool that is each kept plot's last sample
is_last <- vapply(seq_along(pools), function(i) {
  k <- plot_key[i]
  k %in% keep_plot && gen[i] == last_gen[[k]]
}, logical(1))
cols <- which(is_last)
rows_site <- site[cols]
rows_gen  <- gen[cols]
rows_plot <- plot_id[cols]
ts("rows: ", length(cols), "  endpoints by generation: ",
   paste(names(table(rows_gen)), as.integer(table(rows_gen)), sep = ":", collapse = "  "))

# ---------------------------------------------------------------------------
# 2. Y = AF(endpoint) - p0, with the reference's MAF rule on the tested pools
# ---------------------------------------------------------------------------
Y <- as.matrix(D[, ..cols]); storage.mode(Y) <- "double"
maf <- rowMeans(Y, na.rm = TRUE); maf <- pmin(maf, 1 - maf)
keep <- is.finite(maf) & maf >= maf_min
ts("records: ", nrow(Y), "  pass MAF >= ", maf_min, ": ", sum(keep))
if (sum(keep) < 100L) stop("too few records after the MAF filter")
Y <- Y[keep, , drop = FALSE]
rec <- smx$sm[smx$keep_rec[keep], .(chrom, pos, class)]
p0  <- smx$sm$X0_0_0[smx$keep_rec[keep]]
rm(D); invisible(gc())

dp <- Y - p0
n_imp <- sum(!is.finite(dp))
if (n_imp > 0L) {
  cmean <- rowMeans(dp, na.rm = TRUE)
  if (anyNA(cmean)) cmean[is.na(cmean)] <- 0
  idx <- which(!is.finite(dp), arr.ind = TRUE)
  dp[idx] <- cmean[idx[, 1L]]
}
ts("imputed ", n_imp, " cells (", round(100 * n_imp / length(dp), 2), "%)")
rm(Y); invisible(gc())

# ---------------------------------------------------------------------------
# 3. X: site-constant bio1 and elapsed generations, both z-scored
# ---------------------------------------------------------------------------
e <- new.env(); load(climate_rda, envir = e)
clim <- as.data.table(get(ls(e)[1], envir = e))
bio1_site <- clim[, .(bio1 = mean(as.numeric(bio1), na.rm = TRUE)), by = .(site = as.integer(site))]
b <- bio1_site$bio1[match(rows_site, bio1_site$site)]
if (anyNA(b)) stop(sum(is.na(b)), " row(s) have no bio1")
z <- function(x) (x - mean(x)) / sqrt(mean((x - mean(x))^2))
X <- cbind(bio1 = z(b), ngen = z(rows_gen))
colnames(X) <- c("bio1", "ngen")
ts("X: bio1 ", round(range(b), 1), " degC; ngen ", min(rows_gen), "-", max(rows_gen))

Yt <- t(dp)                                  # rows (plots) x records
np <- nrow(Yt); nr <- ncol(Yt)
ts("matrix: ", np, " x ", nr, " (", round(object.size(Yt) / 2^30, 2), " GB)")

# ---------------------------------------------------------------------------
# 4. K: broken stick, then lambda sweep on this matrix
# ---------------------------------------------------------------------------
broken_stick <- function(p) {
  # sum(1 / seq(k, p)) / p for every k. The naive double loop is O(p^2) -- at
  # p = 428,756 that is 9e10 terms -- so use the harmonic identity
  # sum_{j=k}^{p} 1/j = H_p - H_{k-1}, which is O(p).
  H <- cumsum(1 / seq_len(p))
  (H[p] - c(0, H[-p])) / p
}
# The record x record covariance is nr^2: at 428,756 records that is 1.37 TiB, which
# is what killed the first submission. It is also unnecessary -- with np plots the
# nr x nr matrix has rank at most np, so its non-zero eigenvalues are those of the
# np x np Gram matrix and the remaining nr - np are exactly zero.
Yc <- Yt - rowMeans(Yt)
ev <- sort(pmax(eigen(tcrossprod(Yc) / nr, symmetric = TRUE, only.values = TRUE)$values, 0),
           decreasing = TRUE)
prop <- c(ev, rep(0, nr - length(ev)))
prop <- prop / sum(prop)
bs <- broken_stick(nr)
above <- prop > bs
K_bs <- if (any(!above)) which(!above)[1] - 1L else nr
# p >> n makes this stopping rule uninformative: every one of the np non-zero
# components clears the broken stick, so K_bs collapses to np. Reported for the
# record, decided by the lambda sweep.
ts("broken-stick K = ", K_bs, " of at most ", np, " non-zero components (p = ", nr,
   " >> n = ", np, ": rule is uninformative here)  cum var = ",
   round(cumsum(prop)[max(K_bs, 1L)], 3))

sweep <- NULL
K <- suppressWarnings(as.integer(Kspec))
if (is.na(K)) {
  ts("lambda sweep over K = ", paste(ks, collapse = ","))
  sweep <- rbindlist(lapply(ks, function(k) {
    mod <- lfmm_ridge(Y = Yt, X = X, K = k)
    pv  <- lfmm_test(Y = Yt, X = X, lfmm = mod, calibrate = "gif")
    p1  <- pv$pvalue[, 1L]
    data.table(K = k, lambda_bio1 = as.numeric(pv$gif[1L]),
               lambda_ngen = as.numeric(pv$gif[2L]),
               n_p_lt_1e5 = sum(p1 < 1e-5, na.rm = TRUE),
               frac_top_decile = mean(p1 > 0.9, na.rm = TRUE),
               n_above_broken_stick = sum(prop > bs))
  }))
  print(sweep)
  ok <- sweep[lambda_bio1 >= 0.95 & lambda_bio1 <= 1.05]
  K <- if (nrow(ok)) ok[order(K)][1, K] else sweep[which.min(abs(lambda_bio1 - 1)), K]
  ts("chosen K = ", K)
  fwrite(sweep, file.path(out_dir, sprintf("lfmm_endpoint_ksweep_min%d.csv", min_gens)))
}
fwrite(data.table(min_generations = min_gens, K_broken_stick = K_bs, K_chosen = K,
                  n_plots = np, n_records = nr, n_imputed = n_imp,
                  n_pools_by_gen = paste(names(table(rows_gen)), as.integer(table(rows_gen)), sep = ":", collapse = ";")),
       file.path(out_dir, sprintf("lfmm_endpoint_design_min%d.csv", min_gens)))

# ---------------------------------------------------------------------------
# 5. final fit
# ---------------------------------------------------------------------------
ts("fitting K = ", K, " on ", np, " plots x ", nr, " records")
mod <- lfmm_ridge(Y = Yt, X = X, K = K)
pv  <- lfmm_test(Y = Yt, X = X, lfmm = mod, calibrate = "gif")
res <- cbind(rec, data.table(
  pval_bio1 = as.numeric(pv$pvalue[, 1L]),
  pval_ngen = as.numeric(pv$pvalue[, 2L]),
  B_bio1 = as.numeric(pv$B[, 1L]),
  B_ngen = as.numeric(pv$B[, 2L]),
  z_bio1 = as.numeric(pv$score[, 1L])
))
res[, `:=`(K = K, lambda_bio1 = as.numeric(pv$gif[1L]), lambda_ngen = as.numeric(pv$gif[2L]),
           min_generations = min_gens)]

# the exposure belongs to the plot, not the record: written alongside so the
# design can be checked against the fit
fwrite(data.table(site = rows_site, plot = rows_plot, endpoint_gen = rows_gen,
                  bio1 = b, ngen_z = X[, "ngen"]),
       file.path(out_dir, sprintf("lfmm_endpoint_plots_min%d.csv", min_gens)))
fwrite(res, file.path(out_dir, sprintf("lfmm_endpoint_min%d.csv", min_gens)))
ts("lambda bio1 = ", round(pv$gif[1L], 3), "  ngen = ", round(pv$gif[2L], 3),
   "  p<1e-5 (bio1) = ", sum(res$pval_bio1 < 1e-5, na.rm = TRUE),
   " of ", nrow(res), " (expected ", signif(nrow(res) * 1e-5, 3), ")")
ts("wrote ", file.path(out_dir, sprintf("lfmm_endpoint_min%d.csv", min_gens)),
   "  elapsed ", round((proc.time() - t0)["elapsed"] / 60, 1), " min")
