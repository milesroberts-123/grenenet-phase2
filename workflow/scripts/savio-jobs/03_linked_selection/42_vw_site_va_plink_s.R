#!/usr/bin/env Rscript

# Per-site Va with s taken from the PLINK LD table, and the covariance corrected
# for sampling of chromosomes.
#
# The estimator is unchanged: q_ij = Va * (0.5 s) + b * I(diagonal). Two things
# differ from 28_vw_site_va.R:
#
#   * s is a single number read from vw_s_plink.csv (mean r^2 over the PLINK LD
#     table), not recomputed per window from the founder haplotypes;
#   * the covariance matrix is corrected for binomial sampling of chromosomes
#     before the fit, which Vw::Q() does not do. n is the number of chromosomes
#     sampled = 2 * flowers collected (the pool-seq read error is negligible here
#     because kMate's haplotype-based caller borrows linkage information across
#     the genome, which raises effective coverage to ~1e4).
#
# Corrections, mirroring rventures::correct_covmat_for_n() for raw frequencies:
#   diagonal      E[var dp_i] = true + v_base + v_gen(i)
#   off-diagonal  E[cov dp_i dp_j] = true + v_base        (seed mix is shared)
# with v_base = mean_l[p0(1-p0)/(n0-1)] and v_gen = mean_l[pg(1-pg)/(ng-1)].
#
# Usage: Rscript 42_vw_site_va_plink_s.R <trays> <seedmix> <n_file> <s_csv> \
#                                        <task_index> <out_dir> [mode] [classes]

suppressPackageStartupMessages(library(data.table))

args <- commandArgs(trailingOnly = TRUE)
if (length(args) < 6L) stop("usage: <trays> <seedmix> <n_file> <s_csv> <task_index> <out_dir> [mode] [classes]")
trays_csv   <- args[[1]]
seedmix_csv <- args[[2]]
n_file      <- args[[3]]
s_csv       <- args[[4]]
task        <- as.integer(args[[5]])
out_dir     <- args[[6]]
mode        <- if (length(args) >= 7L) args[[7]] else "onen"
classes     <- if (length(args) >= 8L) strsplit(args[[8]], ",")[[1]] else "snp"

dir.create(out_dir, recursive = TRUE, showWarnings = FALSE)
ts <- function(...) message(sprintf("[%s] %s", format(Sys.time(), "%H:%M:%S"), paste0(...)))
t0 <- proc.time()

# ---------------------------------------------------------------------------
# inputs
# ---------------------------------------------------------------------------
S <- fread(s_csv)
s_value <- S$s[1]
s_pairs <- S$n_pairs[1]
ts("s = ", signif(s_value, 6), " from ", format(s_pairs, big.mark = ","), " PLINK pairs")

# Sample sizes follow the G(t) chunks: n is the flowers collected for a pool, and the
# seed mix (generation 0) is given the fixed first_n = 10000 those chunks pass to
# grab_sample_sizes(). The biallelic seed-mix table carries no call counts of its own.
N0_SEEDMIX <- 10000L
sm <- fread(seedmix_csv, select = c("chrom", "pos", "class", "X0_0_0"))
sm[, n_called := N0_SEEDMIX]
keep_rec <- which(sm$class %in% classes)
if (!length(keep_rec)) stop("no records of class ", paste(classes, collapse = ","))
p0 <- sm$X0_0_0[keep_rec]
n0 <- sm$n_called[keep_rec]
ts("records of class ", paste(classes, collapse = ","), ": ", length(keep_rec))

N <- fread(n_file)
if (!all(c("pool", "n") %in% names(N))) {
  if (ncol(N) == 2L) setnames(N, names(N), c("pool", "n")) else
    stop("n_file must have pool and n columns: ", n_file)
}

# read the header first, then only this site's columns: the trays table is 42 GB
# and holds all 893 pools, so loading it whole cannot fit and is not needed
hdr <- names(fread(trays_csv, nrows = 0L))
pools_all <- hdr
gen_all <- as.integer(sub("^[0-9]+_([0-9]+)_.*$", "\\1", pools_all))
site_all <- as.integer(sub("_.*", "", pools_all))
if (anyNA(gen_all)) stop("could not parse generations from the trays header")
sites <- sort(unique(site_all))
if (is.na(task) || task < 0L || task >= length(sites)) stop("task outside 0..", length(sites) - 1L)
this_site <- sites[task + 1L]
cols <- which(site_all == this_site)
D <- fread(trays_csv, select = cols)
pools <- names(D)
gen <- as.integer(sub("^[0-9]+_([0-9]+)_.*$", "\\1", pools))
plot_of <- sub("^[0-9]+_[0-9]+_", "", pools)
ts("task ", task, " -> site ", this_site, " (", length(sites), " sites, ", length(cols), " pools)")

n_of_pool <- N$n[match(pools, N$pool)]
if (anyNA(n_of_pool)) stop(sum(is.na(n_of_pool)), " pool(s) have no chromosome count in ", n_file)

# ---------------------------------------------------------------------------
# windows: base -> first measured generation, and each adjacent measured pair
# ---------------------------------------------------------------------------
ug <- sort(unique(gen))
win <- data.table(window = "base_to_first", t0 = 0L, tau = min(ug))
adj <- ug[which(diff(ug) == 1L)]
if (length(adj)) {
  win <- rbind(win, data.table(window = paste0("gen", adj, "_to_gen", adj + 1L),
                               t0 = adj, tau = adj + 1L))
}
if (mode != "onen") win <- rbind(win, data.table(window = "base_to_last", t0 = 0L, tau = max(ug)))
win <- unique(win)

# the record subset, filtered once: complete in the seed mix and polymorphic there
ok_rec <- is.finite(p0) & is.finite(n0) & n0 > 1 & p0 > 0 & p0 < 1
S0 <- as.matrix(D[keep_rec[ok_rec]]); storage.mode(S0) <- "double"
p0 <- p0[ok_rec]; n0 <- n0[ok_rec]
ts("records kept for the fit: ", nrow(S0))

res <- list()
for (w in seq_len(nrow(win))) {
  # a site is several windows and each is written only at the end, so an error in one
  # window used to throw away the ones that had already succeeded (site 9 lost a valid
  # base_to_first row this way). Record the failure and carry on.
  tryCatch({
  tau <- win$tau[w]; tt <- win$t0[w]
  sel <- which(gen == tau)
  if (length(sel) < 2L) { ts("skip ", win$window[w], ": <2 pools at generation ", tau); next }

  if (tt == 0L) {
    M2 <- S0[, sel, drop = FALSE]
    n_gen_pl <- n_of_pool[sel]
    keep_g <- n_gen_pl > 1L
    if (any(!keep_g)) {
      ts("drop ", sum(!keep_g), " plot(s) with n <= 1 at generation ", tau)
      if (sum(keep_g) < 2L) { ts("skip ", win$window[w], ": <2 usable plots"); next }
      M2 <- M2[, keep_g, drop = FALSE]; n_gen_pl <- n_gen_pl[keep_g]
    }
    base <- matrix(p0, nrow = nrow(S0), ncol = ncol(M2))
    v_base <- mean(p0 * (1 - p0) / (n0 - 1), na.rm = TRUE)
    .n_gen <- n_gen_pl
  } else {
    sel0 <- which(gen == tt)
    common <- intersect(plot_of[sel0], plot_of[sel])
    if (length(common) < 2L) { ts("skip ", win$window[w], ": <2 plots in both generations"); next }
    i2 <- sel[match(common, plot_of[sel])]
    i1 <- sel0[match(common, plot_of[sel0])]
    M2 <- S0[, i2, drop = FALSE]; M1 <- S0[, i1, drop = FALSE]
    n_base_pl <- n_of_pool[i1]     # per plot, aligned with common
    n_gen_pl  <- n_of_pool[i2]
    ok <- rowSums(is.na(M1)) == 0L & rowSums(is.na(M2)) == 0L
    M2 <- M2[ok, , drop = FALSE]; M1 <- M1[ok, , drop = FALSE]
    # a pool with a single flower cannot carry a variance correction -- it yields a
    # zero or negative denominator, i.e. Inf and a dead lm() -- so drop such plots
    # a pool with n <= 1 at EITHER endpoint cannot carry a variance term, so the
    # plot is dropped on the pair, not on one side of it
    keep_b <- n_base_pl > 1L & n_gen_pl > 1L
    if (any(!keep_b)) {
      ts("drop ", sum(!keep_b), " plot(s) with n <= 1 at either endpoint")
      if (sum(keep_b) < 2L) { ts("skip ", win$window[w], ": <2 usable base plots"); next }
      M2 <- M2[, keep_b, drop = FALSE]; M1 <- M1[, keep_b, drop = FALSE]
      n_base_pl <- n_base_pl[keep_b]; n_gen_pl <- n_gen_pl[keep_b]
    }
    if (nrow(M2) < 100L) { ts("skip ", win$window[w], ": <100 complete loci"); next }
    base <- M1
    # rowMeans() returns one value per locus and n_base one per plot: dividing one by
    # the other recycles. Sweep the divisor across the plot columns instead.
    v_base <- mean(sweep(M1 * (1 - M1), 2L, n_base_pl - 1, "/"), na.rm = TRUE)
    .n_gen <- n_gen_pl
  }

  ok <- rowSums(is.na(M2)) == 0L & rowSums(is.na(base)) == 0L
  M2 <- M2[ok, , drop = FALSE]; base <- base[ok, , drop = FALSE]
  if (nrow(M2) < 100L || ncol(M2) < 2L) { ts("skip ", win$window[w], ": too few complete loci/plots"); next }

  dp <- M2 - base                              # loci x plots
  dp_c <- sweep(dp, 2L, colMeans(dp), "-")
  C <- crossprod(dp_c) / nrow(dp)              # plots x plots, covariance over loci

  # sampling correction: shared base on every entry, generation-specific on the diagonal
  n_gen_use <- .n_gen
  if (any(n_gen_use <= 1L)) stop("pool with n <= 1 survived the pair-wise filter")
  v_gen <- vapply(seq_len(ncol(M2)), function(i) {
    mean(M2[, i] * (1 - M2[, i]) / (n_gen_use[i] - 1), na.rm = TRUE)
  }, numeric(1))
  C <- C - v_base
  diag(C) <- diag(C) - v_gen

  # standardise by the base heterozygosity, as the estimator requires
  d0 <- mean(base * (1 - base), na.rm = TRUE)
  C <- C / d0

  q <- C[upper.tri(C, diag = TRUE)]
  a <- rep(0.5 * s_value, length(q))
  b <- diag(nrow(C))[upper.tri(C, diag = TRUE)]
  fit <- lm(q ~ a + b - 1)

  res[[length(res) + 1L]] <- data.table(
    site = this_site, window = win$window[w], t0 = tt, ngen = tau - tt,
    n_plots = ncol(C), n_loci = nrow(M2),
    s = s_value, s_source = "plink", s_pairs = s_pairs,
    v_base = v_base, d_base = d0,
    Va = unname(coef(fit)["a"]), Ne = 0.5 / unname(coef(fit)["b"]), error = ""
  )
  ts("site ", this_site, " ", win$window[w], ": ", ncol(C), " plots, ", nrow(M2),
     " loci, Va = ", signif(unname(coef(fit)["a"]), 4),
     ", Ne = ", signif(0.5 / unname(coef(fit)["b"]), 4))
  }, error = function(e) {
    msg <- conditionMessage(e)
    ts("ERROR in ", win$window[w], ": ", msg)
    res[[length(res) + 1L]] <<- data.table(
      site = this_site, window = win$window[w], t0 = win$t0[w], ngen = win$tau[w] - win$t0[w],
      n_plots = NA_integer_, n_loci = NA_integer_,
      s = s_value, s_source = "plink", s_pairs = s_pairs,
      v_base = NA_real_, d_base = NA_real_, Va = NA_real_, Ne = NA_real_,
      error = msg
    )
  })
}

if (!length(res)) stop("site ", this_site, ": nothing to write")
out <- file.path(out_dir, sprintf("vw_plinks_site%02d.csv", this_site))
fwrite(rbindlist(res), out)
ts("wrote ", out, "  elapsed ", round((proc.time() - t0)["elapsed"] / 60, 1), " min")
