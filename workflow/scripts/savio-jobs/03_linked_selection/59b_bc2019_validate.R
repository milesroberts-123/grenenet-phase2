#!/usr/bin/env Rscript
# 59b_bc2019_validate.R -- synthetic checks for the B&C 2019 core.
#
# No Savio paths and no real data: this checks the algebra that 58/59 rely on.
# Run locally:
#   Rscript workflow/scripts/savio-jobs/03_linked_selection/59b_bc2019_validate.R

suppressPackageStartupMessages(library(data.table))

this_dir <- local({
  a <- commandArgs(trailingOnly = FALSE)
  f <- grep("^--file=", a, value = TRUE)
  if (length(f)) dirname(normalizePath(sub("^--file=", "", f[1]))) else getwd()
})
source(file.path(this_dir, "bc2019_core.R"))

ok <- function(label, cond) {
  if (!isTRUE(cond)) stop("FAILED: ", label)
  cat("ok  ", label, "\n")
}

# ---------------------------------------------------------------------------
# 1. A(d) against a direct pair loop
# ---------------------------------------------------------------------------
set.seed(1)
nh <- 40L
nl <- 80L
H <- matrix(rbinom(nh * nl, 1, 0.3), nrow = nh)
pos <- sort(sample.int(1e6, nl))

A <- bc2019_A_window(H, pos, d_max = 4L)
ok("A has d = 0..4", identical(A$d, 0:4))

Hc <- H - rep(colMeans(H), each = nh)
vv <- colSums(Hc^2) / (nh - 1)
L <- crossprod(Hc) / (nh - 1)
r2 <- (L^2) / outer(vv, vv)
D <- abs(outer(pos, pos, "-"))
r <- haldane_r(D)
ut <- upper.tri(r2)
for (k in 0:4) {
  A_direct <- 2 * sum(r2[ut] * ((1 - r)[ut])^k) / (nl * (nl - 1))
  got <- A$A_d[A$d == k]
  ok(paste0("A(", k, ") matches direct loop"), isTRUE(all.equal(got, A_direct, tolerance = 1e-12)))
}

# ---------------------------------------------------------------------------
# 2. covariance and Q against a direct loop
# ---------------------------------------------------------------------------
set.seed(2)
nl <- 200L
nt <- 6L
p0 <- runif(nl, 0.05, 0.95)
pmat <- matrix(NA_real_, nl, nt)
pmat[, 1] <- p0
for (j in 2:nt) {
  pmat[, j] <- pmin(0.999, pmax(0.001, pmat[, j - 1] + rnorm(nl, 0, 0.02)))
}
n <- c(10000, 120, 130, 110, 125, 140)

cv <- bc2019_cov(pmat, n)
dmat <- pmat[, -1] - pmat[, -nt]
C_direct <- cov(dmat)
var_time <- vapply(1:nt, function(j) mean(pmat[, j] * (1 - pmat[, j]) / (n[j] - 1)), numeric(1))
for (i in 1:(nt - 1)) {
  C_direct[i, i] <- C_direct[i, i] - var_time[i] - var_time[i + 1]
  if (i < nt - 1) {
    C_direct[i, i + 1] <- C_direct[i, i + 1] + var_time[i + 1]
    C_direct[i + 1, i] <- C_direct[i, i + 1]
  }
}
ok("C matches direct correction", isTRUE(all.equal(cv$C, C_direct, tolerance = 1e-12)))

hets <- colMeans(pmat[, -nt] * (1 - pmat[, -nt]))
hetmat <- matrix(hets[pmin(row(C_direct), col(C_direct))], nrow = nt - 1)
Q_direct <- C_direct / hetmat
ok("Q matches direct normalisation", isTRUE(all.equal(cv$Q, Q_direct, tolerance = 1e-12)))

# ---------------------------------------------------------------------------
# 3. design and fit on a stacked set of windows
# ---------------------------------------------------------------------------
set.seed(3)
nl <- 600L
nt <- 6L
p0 <- runif(nl, 0.05, 0.95)
pmat <- matrix(NA_real_, nl, nt)
pmat[, 1] <- p0
for (j in 2:nt) {
  pmat[, j] <- pmin(0.999, pmax(0.001, pmat[, j - 1] + rnorm(nl, 0, 0.02)))
}
windows <- rep(1:3, each = 200L)
A_tab <- data.table(window = rep(1:3, each = 5),
                    d = rep(0:4, times = 3),
                    A_d = rep(c(0.10, 0.08, 0.06, 0.05, 0.04), times = 3))
n <- c(10000, 120, 130, 110, 125, 140)

fit_e <- bc2019_site_fit(pmat, windows, A_tab, n, times = 0:5, variant = "elapsed")
fit_p <- bc2019_site_fit(pmat, windows, A_tab, n, times = 0:5, variant = "pmin")
ok("elapsed fit has rows", nrow(fit_e$data) > 0)
ok("pmin fit has rows", nrow(fit_p$data) > 0)
ok("elapsed Va finite", is.finite(fit_e$fit$Va))
ok("elapsed F finite", is.finite(fit_e$fit$F))
cat(sprintf("    elapsed: Va=%.6g F=%.6g Ne=%.6g r2=%.3f rows=%d\n",
            fit_e$fit$Va, fit_e$fit$F, fit_e$fit$Ne, fit_e$fit$r2, fit_e$fit$n))
cat(sprintf("    pmin:    Va=%.6g F=%.6g Ne=%.6g r2=%.3f rows=%d\n",
            fit_p$fit$Va, fit_p$fit$F, fit_p$fit$Ne, fit_p$fit$r2, fit_p$fit$n))
ok("elapsed and pmin differ", !isTRUE(all.equal(fit_e$fit$Va, fit_p$fit$Va)))

# ---------------------------------------------------------------------------
# 4. missing data and 0/1 boundaries
# ---------------------------------------------------------------------------
set.seed(4)
pmat_bad <- pmat
pmat_bad[1:5, 3] <- NA_real_
pmat_bad[6:10, 4] <- 0
pmat_bad[11:15, 5] <- 1
fit_bad <- bc2019_site_fit(pmat_bad, windows, A_tab, n, times = 0:5, variant = "elapsed")
ok("boundary/NA fit returns without error", is.list(fit_bad))
ok("boundary/NA fit drops the bad loci", isTRUE(fit_bad$n_loci < nl))

# ---------------------------------------------------------------------------
# 5. pmin A indexing is the earlier interval, elapsed is |t-s|
# ---------------------------------------------------------------------------
Q <- matrix(0.1, 5, 5); diag(Q) <- 1
SSH <- c(0.5, 0.4, 0.35, 0.3, 0.28, 0.26)
A_d <- c(0.20, 0.18, 0.16, 0.14, 0.12, 0.10)
de <- bc2019_design(Q, SSH, A_d, B = 10, times = 0:5, variant = "elapsed")
dp <- bc2019_design(Q, SSH, A_d, B = 10, times = 0:5, variant = "pmin")
ok("elapsed d for (1,5) is 4", de[ti == 1 & si == 5, d] == 4)
ok("pmin d for (1,5) is 1", dp[ti == 1 & si == 5, d] == 1)
ok("elapsed A for (1,5) is A(4)", isTRUE(all.equal(de[ti == 1 & si == 5, A], 0.12)))
ok("pmin A for (1,5) is A(1)", isTRUE(all.equal(dp[ti == 1 & si == 5, A], 0.18)))
ok("elapsed a uses SSH(s)/SSH(t)", isTRUE(all.equal(
  de[ti == 1 & si == 5, a], 0.5 * (1 / 10) * (0.26 / 0.40) * 0.12)))
ok("pmin a uses the paper-code SSH ratio", isTRUE(all.equal(
  dp[ti == 1 & si == 5, a], 0.5 * (1 / 10) * (0.40 / 0.40) * 0.18)))

cat("\nall validation checks passed\n")
