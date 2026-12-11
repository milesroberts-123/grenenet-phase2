#!/usr/bin/env Rscript
# 59c_bc2019_boot.R -- block bootstrap over genomic windows for the B&C 2019 fit.
#
# The moment equations within a plot are not independent across windows, so the
# lm() standard errors are not usable. The paper's recommendation is to bootstrap
# genomic windows; this script resamples windows with replacement, refits the
# stacked q ~ a + b model, and reports the percentile interval for Va and Ne.
#
# Usage:
#   Rscript 59c_bc2019_boot.R <bc2019_fitdata_siteNN.csv> <n_boot> <out_csv>

suppressPackageStartupMessages(library(data.table))

args <- commandArgs(trailingOnly = TRUE)
if (length(args) < 3L) stop("usage: <fitdata.csv> <n_boot> <out_csv>")
fit_file <- args[[1]]
n_boot   <- as.integer(args[[2]])
out_csv  <- args[[3]]

d <- fread(fit_file)
if (!all(c("site", "rep", "variant", "window", "q", "a", "b") %in% names(d))) {
  stop("fitdata needs site, rep, variant, window, q, a, b")
}
d <- d[is.finite(q) & is.finite(a) & is.finite(b)]

key <- unique(d[, .(site, rep, variant)])
out <- vector("list", nrow(key))

fit_one <- function(dd) {
  if (nrow(dd) < 3L || length(unique(dd$a)) < 2L) return(NULL)
  fit <- tryCatch(lm(q ~ a + b - 1, data = dd), error = function(e) NULL)
  if (is.null(fit)) return(NULL)
  cf <- coef(fit)
  Va <- unname(cf["a"]); F <- unname(cf["b"])
  if (!is.finite(Va) || !is.finite(F)) return(NULL)
  list(Va = Va, F = F, Ne = if (F > 0) 1 / (2 * F) else NA_real_)
}

for (i in seq_len(nrow(key))) {
  k <- key[i]
  dd <- d[site == k$site & rep == k$rep & variant == k$variant]
  wins <- unique(dd$window)
  B <- length(wins)
  if (B < 3L) {
    out[[i]] <- data.table(site = k$site, rep = k$rep, variant = k$variant,
                           n_windows = B, n_boot = 0L, n_fail = 0L,
                           Va_med = NA_real_, Va_lo = NA_real_, Va_hi = NA_real_,
                           Ne_med = NA_real_, Ne_lo = NA_real_, Ne_hi = NA_real_)
    next
  }

  # index rows by window once, so each bootstrap draw is a rbindlist of cached rows
  by_win <- split(dd, by = "window")
  va <- numeric(n_boot); ne <- numeric(n_boot); fail <- 0L
  for (b in seq_len(n_boot)) {
    draw <- sample(wins, B, replace = TRUE)
    db <- rbindlist(by_win[as.character(draw)], use.names = TRUE)
    f <- fit_one(db)
    if (is.null(f)) {
      fail <- fail + 1L
      va[b] <- NA_real_; ne[b] <- NA_real_
    } else {
      va[b] <- f$Va; ne[b] <- f$Ne
    }
  }
  qv <- quantile(va, c(0.025, 0.5, 0.975), na.rm = TRUE)
  qn <- quantile(ne, c(0.025, 0.5, 0.975), na.rm = TRUE)
  out[[i]] <- data.table(
    site = k$site, rep = k$rep, variant = k$variant,
    n_windows = B, n_boot = n_boot, n_fail = fail,
    Va_med = unname(qv[2]), Va_lo = unname(qv[1]), Va_hi = unname(qv[3]),
    Ne_med = unname(qn[2]), Ne_lo = unname(qn[1]), Ne_hi = unname(qn[3]))
  if (i %% 5L == 0L) cat("bootstrapped", i, "of", nrow(key), "plot/variant fits\n")
}

res <- rbindlist(out, fill = TRUE)
fwrite(res, out_csv)
cat("wrote", out_csv, "rows", nrow(res), "\n")
