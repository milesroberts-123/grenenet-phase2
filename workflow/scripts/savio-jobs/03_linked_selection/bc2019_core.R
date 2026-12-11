# bc2019_core.R -- Buffalo & Coop (2019) temporal linked-selection estimator.
#
# The estimator is the method of moments in Buffalo & Coop 2019, Genetics
# 213:1007 (doi:10.1534/genetics.119.302581), Eq 20-22 and Eq 55:
#
#   q_{t,s} = Va * a_{t,s} + F * b_{t,s} + e
#   a_{t,s} = 0.5 * (1/B) * SSH(s)/SSH(t) * A(|t-s|)
#   b_{t,s} = I(t == s)
#   Va = coef(a), F = coef(b), Ne = 1/(2F)
#
# q is the heterozygosity-normalised temporal covariance of the generation-to-
# generation allele-frequency changes, computed across loci within a window.
# A(d) is the empirical average LD persisting d generations, Eq 55:
#   A(d) = 2/(M(M-1)) sum_{i<j} R2_ij (1 - r_ij)^d.
#
# The paper's code uses pmin(t,s) in A and SSH; the paper's Eq 22/55 uses the
# elapsed |t-s| and SSH(s). This file implements both variants; "elapsed" is
# the equation version and the default, "pmin" is the code version.

haldane_r <- function(d_bp, rrate = 8.06452e-10) {
  0.5 * (1 - exp(-2 * d_bp * rrate))
}

#' Window table for a position vector.
#'
#' @param chrom character vector, already sorted with pos
#' @param pos numeric vector, sorted within chrom
#' @param win_size number of loci per window, windows restart at each chromosome
#' @return list(windows = data.table, loci = data.table)
bc2019_windows <- function(chrom, pos, win_size = 10000L) {
  chrom <- as.character(chrom)
  pos <- as.numeric(pos)
  n <- length(pos)
  stopifnot(length(chrom) == n, n > 0L)
  ord <- order(chrom, pos)
  if (!identical(ord, seq_len(n))) {
    stop("positions are not sorted by chrom, then pos")
  }
  dt <- data.table::data.table(chrom = chrom, pos = pos, rec = seq_len(n))
  dt[, win_local := (seq_len(.N) - 1L) %/% as.integer(win_size) + 1L, by = chrom]
  dt[, window := .GRP, by = .(chrom, win_local)]
  wins <- dt[, .(window = window[1L], chrom = chrom[1L],
                 start_rec = min(rec), end_rec = max(rec),
                 start_pos = min(pos), end_pos = max(pos),
                 n_loci = .N),
             by = .(chrom, win_local)][order(window)]
  list(windows = wins[],
       loci = dt[, .(window, chrom, pos, rec)])
}

#' Empirical A(d) for one window, Eq 55.
#'
#' @param H haplotypes x loci matrix of 0/1 founder genotypes
#' @param pos locus positions in bp
#' @param d_max largest elapsed-generation distance (default 4 for five intervals)
#' @param rrate per-bp recombination rate
#' @param block loci per crossprod block
#' @return data.table with d, A_d, A_floor, n_loci, n_pairs
bc2019_A_window <- function(H, pos, d_max = 4L, rrate = 8.06452e-10, block = 500L) {
  H <- as.matrix(H)
  storage.mode(H) <- "double"
  nh <- nrow(H)
  n <- ncol(H)
  if (n < 2L) return(NULL)

  mu <- colMeans(H)
  vv <- colSums((H - rep(mu, each = nh))^2) / (nh - 1)
  keep <- is.finite(vv) & vv > 0
  if (sum(keep) < 2L) return(NULL)
  H <- H[, keep, drop = FALSE]
  pos <- as.numeric(pos[keep])
  n <- ncol(H)

  mu <- colMeans(H)
  Hc <- H - rep(mu, each = nh)
  vv <- colSums(Hc^2) / (nh - 1)

  dvals <- 0:d_max
  weighted <- numeric(length(dvals))
  sum_w <- numeric(length(dvals))
  n_pairs <- 0

  for (i0 in seq(1L, n, by = block)) {
    i1 <- min(i0 + block - 1L, n)
    idx <- i0:i1
    Lb <- crossprod(Hc[, idx, drop = FALSE], Hc) / (nh - 1)
    r2 <- (Lb^2) / outer(vv[idx], vv)

    if (i1 < n) {
      cols <- (i1 + 1L):n
      D <- abs(outer(pos[idx], pos[cols], "-"))
      r2s <- r2[, cols, drop = FALSE]
      for (k in seq_along(dvals)) {
        w <- (1 - haldane_r(D, rrate))^dvals[k]
        weighted[k] <- weighted[k] + sum(r2s * w)
        sum_w[k] <- sum_w[k] + sum(w)
      }
      n_pairs <- n_pairs + length(idx) * length(cols)
    }

    if (length(idx) > 1L) {
      sub <- r2[, idx, drop = FALSE]
      ut <- upper.tri(sub)
      Ds <- abs(outer(pos[idx], pos[idx], "-"))
      for (k in seq_along(dvals)) {
        w <- (1 - haldane_r(Ds[ut], rrate))^dvals[k]
        weighted[k] <- weighted[k] + sum(sub[ut] * w)
        sum_w[k] <- sum_w[k] + sum(w)
      }
      n_pairs <- n_pairs + length(idx) * (length(idx) - 1L) / 2
    }
  }

  denom <- n * (n - 1)
  A <- 2 * weighted / denom
  # finite-panel LD floor: E[R2] >= 1/nh. mean(w) over unordered pairs.
  A_floor <- (1 / nh) * (sum_w / (denom / 2))
  data.table::data.table(d = dvals, A_d = A, A_floor = A_floor,
                         n_loci = n, n_pairs = n_pairs)
}

#' Temporal covariance and heterozygosity-normalised Q for one window/plot.
#'
#' @param pmat loci x time matrix, columns time 0..T
#' @param n chromosome count for each time point
#' @return list(C, Q, SSH, hets, var_time)
bc2019_cov <- function(pmat, n) {
  pmat <- as.matrix(pmat)
  storage.mode(pmat) <- "double"
  nt <- ncol(pmat)
  ni <- nt - 1L
  if (nt < 2L) stop("need at least two time points")
  if (length(n) != nt) stop("n must have one value per time point")
  if (any(!is.finite(n)) || any(n <= 1)) stop("all n must be > 1")

  dmat <- pmat[, -1, drop = FALSE] - pmat[, -nt, drop = FALSE]
  C <- stats::cov(dmat)

  var_time <- vapply(seq_len(nt), function(j) {
    mean(pmat[, j] * (1 - pmat[, j]) / (n[j] - 1), na.rm = TRUE)
  }, numeric(1))

  for (i in seq_len(ni)) {
    C[i, i] <- C[i, i] - var_time[i] - var_time[i + 1]
    if (i < ni) {
      C[i, i + 1] <- C[i, i + 1] + var_time[i + 1]
      C[i + 1, i] <- C[i, i + 1]
    }
  }

  # heterozygosity at the earlier time of each interval, as in temp_cov()
  hets <- colMeans(pmat[, -nt, drop = FALSE] * (1 - pmat[, -nt, drop = FALSE]))
  hetmat <- matrix(hets[pmin(row(C), col(C))], nrow = ni, ncol = ni)
  Q <- C / hetmat
  SSH <- colSums(2 * pmat * (1 - pmat))

  list(C = C, Q = Q, SSH = SSH, hets = hets, var_time = var_time)
}

#' Build the regression rows for one window.
#'
#' @param Q normalised covariance matrix
#' @param SSH sum of site heterozygosity at each time point (length ncol(pmat))
#' @param A_d numeric vector indexed by d = 0..d_max
#' @param B number of windows (1/B weight in Eq 22)
#' @param times time labels for pmat columns, e.g. c(0, 1, 2, 3, 4, 5)
#' @param variant "elapsed" (Eq 22/55) or "pmin" (paper code)
#' @return data.table with q, a, b, ti, si, d, A, ssh_time, ssh_den_time
bc2019_design <- function(Q, SSH, A_d, B, times,
                          variant = c("elapsed", "pmin")) {
  variant <- match.arg(variant)
  ni <- nrow(Q)
  if (length(times) != ni + 1L) stop("times must have one more entry than Q rows")
  if (length(SSH) != length(times)) stop("SSH must match times")

  ut <- upper.tri(Q, diag = TRUE)
  q <- Q[ut]
  ti <- row(Q)[ut]
  si <- col(Q)[ut]

  # interval i runs from pmat column i to i + 1
  later_time <- pmax(times[ti + 1L], times[si + 1L])
  earlier_time <- pmin(times[ti + 1L], times[si + 1L])
  d <- abs(later_time - earlier_time)

  if (variant == "elapsed") {
    A <- A_d[d + 1L]
    # Eq 21: a_{t,s} = 0.5 * SSH(s) / SSH(t) * A(|t-s|), with t the earlier time
    ssh_num_time <- later_time
    ssh_den_time <- earlier_time
  } else {
    # paper-code variant: A and SSH are evaluated at the earlier *interval*
    # index, not at the elapsed distance
    T <- pmin(ti, si)
    A <- A_d[T + 1L]
    ssh_num_time <- times[T + 1L]
    ssh_den_time <- times[2L]  # first sampled generation, not the seed mix
    d <- T
  }

  ssh_num <- SSH[match(ssh_num_time, times)]
  ssh_den <- SSH[match(ssh_den_time, times)]
  if (any(!is.finite(ssh_num)) || any(!is.finite(ssh_den)) || any(ssh_den <= 0)) {
    stop("SSH must be positive at every time point used in the design")
  }

  a <- 0.5 * (1 / B) * (ssh_num / ssh_den) * A
  b <- as.numeric(ti == si)

  data.table::data.table(q = q, a = a, b = b,
                         ti = ti, si = si, d = d,
                         A = A, ssh_time = ssh_num_time,
                         ssh_den_time = ssh_den_time)
}

#' Fit Va and F for one stacked q/a/b table.
bc2019_fit <- function(df) {
  ok <- is.finite(df$q) & is.finite(df$a) & is.finite(df$b)
  df <- df[ok]
  if (nrow(df) < 3L || length(unique(df$a)) < 2L) {
    return(list(Va = NA_real_, F = NA_real_, Ne = NA_real_,
                r2 = NA_real_, n = nrow(df), error = "too few rows or constant a"))
  }
  fit <- stats::lm(q ~ a + b - 1, data = df)
  cf <- stats::coef(fit)
  Va <- unname(cf["a"])
  F <- unname(cf["b"])
  list(Va = Va, F = F,
       Ne = if (is.finite(F) && F > 0) 1 / (2 * F) else NA_real_,
       r2 = summary(fit)$r.squared,
       n = nrow(df), error = "")
}

#' Fit one plot across all windows.
#'
#' @param pmat loci x time matrix for one plot
#' @param windows integer window id for each row of pmat
#' @param A_tab data.table with window, d, A_d
#' @param n chromosome count per time point
#' @param times time labels for pmat columns
#' @param variant "elapsed" or "pmin"
#' @param min_loci_per_window minimum complete loci for a window
#' @return list(fit, data, B, n_loci, SSH)
bc2019_site_fit <- function(pmat, windows, A_tab, n, times,
                            variant = c("elapsed", "pmin"),
                            min_loci_per_window = 100L) {
  variant <- match.arg(variant)
  pmat <- as.matrix(pmat)
  storage.mode(pmat) <- "double"
  windows <- as.integer(windows)
  stopifnot(nrow(pmat) == length(windows))

  ok <- is.finite(pmat) & pmat > 0 & pmat < 1
  keep <- rowSums(!ok) == 0L
  pmat <- pmat[keep, , drop = FALSE]
  windows <- windows[keep]
  if (nrow(pmat) < min_loci_per_window) {
    return(list(fit = list(Va = NA_real_, F = NA_real_, Ne = NA_real_,
                           r2 = NA_real_, n = 0L, error = "too few complete loci"),
                data = NULL, B = 0L, n_loci = nrow(pmat), SSH = NULL))
  }

  SSH <- colSums(2 * pmat * (1 - pmat))
  wtab <- data.table::data.table(window = windows)[, .N, by = window][N >= min_loci_per_window]
  B <- nrow(wtab)
  if (B < 2L) {
    return(list(fit = list(Va = NA_real_, F = NA_real_, Ne = NA_real_,
                           r2 = NA_real_, n = 0L, error = "fewer than two usable windows"),
                data = NULL, B = B, n_loci = nrow(pmat), SSH = SSH))
  }

  dfs <- vector("list", B)
  for (b in seq_len(B)) {
    w <- wtab$window[b]
    idx <- which(windows == w)
    cov <- bc2019_cov(pmat[idx, , drop = FALSE], n)
    A_rows <- A_tab[A_tab$window == w, ]
    A_rows <- A_rows[order(A_rows$d), ]
    if (!nrow(A_rows)) next
    A_vec <- A_rows$A_d
    names(A_vec) <- A_rows$d
    # design expects A_d indexed by d + 1; fill missing d with NA
    dmax <- max(A_rows$d)
    A_full <- rep(NA_real_, dmax + 1L)
    A_full[A_rows$d + 1L] <- A_rows$A_d
    dfs[[b]] <- bc2019_design(cov$Q, SSH, A_full, B, times, variant)
    dfs[[b]][, window := w]
  }
  dfs <- dfs[!vapply(dfs, is.null, logical(1))]
  if (!length(dfs)) {
    return(list(fit = list(Va = NA_real_, F = NA_real_, Ne = NA_real_,
                           r2 = NA_real_, n = 0L, error = "no window produced rows"),
                data = NULL, B = B, n_loci = nrow(pmat), SSH = SSH))
  }
  df <- data.table::rbindlist(dfs)
  fit <- bc2019_fit(df)
  list(fit = fit, data = df, B = B, n_loci = nrow(pmat), SSH = SSH)
}
