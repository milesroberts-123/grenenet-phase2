#!/usr/bin/env Rscript

# Vw in contiguous windows along the genome.
#
# Vw_est = TrV + aLa, and the diagnostic (49_vw_ala_share.R) showed aLa is ~0.3% of
# Vw_est and negative at 17 of 30 sites: the estimator is, for this data, a sum over
# loci, TrV = sum_i (p_i q_i)^(palpha+1) * sigma2alpha. A sum over loci tiles exactly,
# so contiguous windows reproduce the genome-wide value with essentially no truncation
# -- unlike a random subsample, which needs rescaling by n_genome / n_panel.
#
# Inputs: the 462-bytes-per-record genotype binary from 50_vw_genomewide_genotypes,
# positions, the seed-mix table and one site's pool frequencies.
#
# Usage:
#   Rscript 51_vw_windows.R <bin> <pos.tsv> <seedmix.csv> <trays.csv> <site> \
#                            <window_size> <out_dir> [windows_to_run]

suppressPackageStartupMessages({ library(data.table); library(Vw); library(asreml) })

args <- commandArgs(trailingOnly = TRUE)
bin_file  <- args[1]
pos_file  <- args[2]
seedmix   <- args[3]
trays_csv <- args[4]
this_site <- as.integer(args[5])
win_size  <- as.integer(args[6])
out_dir   <- args[7]
n_run     <- if (length(args) >= 8 && nzchar(args[8])) as.integer(args[8]) else NA_integer_

recomb <- 8.06452e-10
ne     <- 16

dir.create(out_dir, showWarnings = FALSE, recursive = TRUE)

# --- positions and the catalogue mapping ------------------------------------
pos <- fread(pos_file, header = FALSE, col.names = c("chrom", "pos"))
pos[, chrom := as.character(chrom)]
# the binary is written in VCF order; windows are only valid if that order is already
# sorted by chromosome then position, so assert it rather than reorder and desynchronise
chk <- copy(pos); setorder(chk, chrom, pos)
if (!identical(chk$pos, pos$pos) || !identical(chk$chrom, pos$chrom)) {
  stop("position file is not sorted by chrom then pos; window reads would misalign")
}
rm(chk)
n_rec <- nrow(pos)
pos[, rec := .I]

sm <- fread(seedmix, select = c("chrom", "pos", "class", "X0_0_0"))
sm[, chrom := sub("^Chr", "", chrom)]
sm[, key := paste(chrom, pos, sep = ":")]
pos[, key := paste(chrom, pos, sep = ":")]
pos[, cat_row := sm$X0_0_0[match(key, sm$key)]]     # seed-mix frequency at the same time
pos[, sm_row := match(key, sm$key)]
if (all(is.na(pos$cat_row))) stop("no seed-mix frequencies matched: check chrom naming")
cat("records:", n_rec, " with seed-mix frequency:", sum(is.finite(pos$cat_row)), "\n")

# --- one site's pool frequencies, read once ---------------------------------
hdr <- names(fread(trays_csv, nrows = 0L))
gen_all  <- as.integer(sub("^[0-9]+_([0-9]+)_.*$", "\\1", hdr))
site_all <- as.integer(sub("_.*", "", hdr))
first_gen <- min(gen_all[site_all == this_site])
cols <- which(site_all == this_site & gen_all == first_gen)
if (!length(cols)) stop("no pools for site ", this_site)
D <- fread(trays_csv, select = cols, colClasses = "double")
pbar_all <- t(as.matrix(D[pos$sm_row, ]))
rm(D); invisible(gc())
rownames(pbar_all) <- hdr[cols]   # pools x loci: pool ids label the rows
cat("site", this_site, "generation", first_gen, ":", nrow(pbar_all), "pools x",
    ncol(pbar_all), "loci\n")

# --- windows ----------------------------------------------------------------
# windows restart at each chromosome so none spans a boundary, then get a global id
pos[, win_local := (seq_len(.N) - 1L) %/% win_size + 1L, by = chrom]
pos[, win := .GRP, by = .(chrom, win_local)]
wins <- pos[, .(start = min(rec), end = max(rec), n = .N, chrom = chrom[1]), by = win][order(win)]
if (any(wins[, .N, by = chrom]$N < 1L)) stop("empty chromosome in the window table")
cat("windows:", nrow(wins), " of", win_size, "loci (last may be short)\n")
if (!is.na(n_run)) wins <- head(wins, n_run)

# --- genotypes: 462 bytes per record, read sequentially ---------------------
con <- file(bin_file, "rb")
on.exit(close(con), add = TRUE)
nind <- 231L

res <- vector("list", nrow(wins))
for (w in seq_len(nrow(wins))) {
  s <- wins$start[w]; e <- wins$end[w]; n <- e - s + 1L
  seek(con, where = (s - 1) * 2L * nind, origin = "start")
  raw <- readBin(con, "raw", n = n * 2L * nind)
  if (length(raw) != n * 2L * nind) stop("short read at window ", w)
  c_genome <- matrix(as.integer(raw), nrow = 2L * nind, ncol = n)
  p0 <- pos$cat_row[s:e]
  p1 <- pbar_all[, s:e, drop = FALSE]

  keep <- is.finite(p0) & p0 > 0 & p0 < 1 & colSums(is.na(p1)) == 0L
  if (sum(keep) < 100L) { cat("window", w, ": only", sum(keep), "usable loci, skipped\n"); next }
  c_genome <- c_genome[, keep, drop = FALSE]; p0 <- p0[keep]; p1 <- p1[, keep, drop = FALSE]
  nn <- ncol(c_genome)

  d <- abs(outer(pos$pos[s:e][keep], pos$pos[s:e][keep], "-"))
  nR <- 1 - 0.5 * (1 - exp(-2 * d * recomb)); diag(nR) <- 1
  rm(d)

  nrep <- nrow(p1)
  fit <- tryCatch(
    Vw_model(c_genome = c_genome, nR = nR, pbar0 = p0,
             pbar1 = matrix(rep(p0, each = nrep), nrep, nn), ngen1 = 0,
             pbar2 = p1, ngen2 = first_gen, nind = nind, proj = "BLoM", LDalpha = FALSE,
             pa = 1, palpha = NA, balpha = c(NA, NA), Vs = "LoNL",
             L = NULL, Ltilde = NULL, svdL = NULL, NE = ne, Ne = ne, verbose = FALSE),
    error = function(e) conditionMessage(e))

  if (is.character(fit)) {
    cat("window", w, "FAILED:", fit, "\n")
    res[[w]] <- data.table(site = this_site, window = w, chrom = wins$chrom[w],
                           n_loci = nn, Vw_est = NA_real_, palpha = NA_real_,
                           sigma2alpha = NA_real_, error = fit)
  } else {
    trv <- sum((p0 * (1 - p0))^(as.numeric(fit$palpha) + 1)) * as.numeric(fit$sigma2alpha)
    res[[w]] <- data.table(site = this_site, window = w, chrom = wins$chrom[w],
                           n_loci = nn, Vw_est = as.numeric(fit$Vw_est),
                           palpha = as.numeric(fit$palpha),
                           sigma2alpha = as.numeric(fit$sigma2alpha),
                           TrV = trv, error = "")
    cat(sprintf("window %3d %-6s n=%5d  Vw=%.4g  TrV=%.4g  aLa=%.3g  palpha=%+.2f\n",
                w, wins$chrom[w], nn, as.numeric(fit$Vw_est), trv,
                as.numeric(fit$Vw_est) - trv, as.numeric(fit$palpha)))
  }
  rm(fit); invisible(gc())
}

out <- rbindlist(res, fill = TRUE)
fwrite(out, file.path(out_dir, sprintf("vw_windows_site%d.csv", this_site)))

ok <- out[is.finite(Vw_est)]
cat(sprintf("\nwindows fitted: %d of %d   loci: %d\n", nrow(ok), nrow(out), sum(ok$n_loci)))
cat(sprintf("sum Vw_est across windows: %.4g\n", sum(ok$Vw_est)))
cat(sprintf("sum TrV   across windows: %.4g\n", sum(ok$TrV)))
cat(sprintf("mean palpha: %+.2f   median: %+.2f\n", mean(ok$palpha), median(ok$palpha)))
cat("VW_WINDOWS_DONE\n")
