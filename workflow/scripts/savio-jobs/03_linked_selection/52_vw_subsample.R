#!/usr/bin/env Rscript

# Subsampling distribution of the Vw estimate: draw 10,000 loci at random from the
# genome, fit Vw, repeat.
#
# Each draw estimates V_A for 10,000 of the ~3.24M loci. Because Vw_est is (to within a
# fraction of a percent) TrV, a sum over loci, the genome-wide value is
#     V_A = (n_genome / 10,000) * mean(Vw_est over draws)
# and the draws give its sampling distribution directly -- no delta method, no
# asymptotic approximation from the mixed model.
#
# Draws are WITHOUT replacement within a draw, with replacement across draws: the
# sampling distribution of a 10k panel, which is what we want to characterise.
#
# Usage:
#   Rscript 52_vw_subsample.R <bin> <pos.tsv> <seedmix.csv> <trays.csv> <site> \
#                             <n_draws> <panel> <seed> <out_csv> [start_draw]

suppressPackageStartupMessages({ library(data.table); library(Vw); library(asreml) })

args <- commandArgs(trailingOnly = TRUE)
bin_file  <- args[1]; pos_file <- args[2]; seedmix <- args[3]; trays_csv <- args[4]
this_site <- as.integer(args[5]); n_draws <- as.integer(args[6])
panel     <- as.integer(args[7]); seed <- as.integer(args[8]); out_csv <- args[9]
start     <- if (length(args) >= 10) as.integer(args[10]) else 1L

recomb <- 8.06452e-10
ne     <- 16
nind   <- 231L

# --- loci ------------------------------------------------------------------
pos <- fread(pos_file, header = FALSE, col.names = c("chrom", "pos"))
pos[, chrom := as.character(chrom)]
chk <- copy(pos); setorder(chk, chrom, pos)
if (!identical(chk$pos, pos$pos) || !identical(chk$chrom, pos$chrom))
  stop("position file is not sorted by chrom then pos; byte offsets would misalign")
rm(chk)
pos[, rec := .I]

sm <- fread(seedmix, select = c("chrom", "pos", "class", "X0_0_0"))
sm[, chrom := sub("^Chr", "", chrom)]
pos[, sm_row := match(paste(chrom, pos, sep = ":"), paste(sm$chrom, sm$pos, sep = ":"))]
pos[, p0 := sm$X0_0_0[sm_row]]

hdr <- names(fread(trays_csv, nrows = 0L))
gen_all  <- as.integer(sub("^[0-9]+_([0-9]+)_.*$", "\\1", hdr))
site_all <- as.integer(sub("_.*", "", hdr))
first_gen <- min(gen_all[site_all == this_site])
cols <- which(site_all == this_site & gen_all == first_gen)
D <- fread(trays_csv, select = cols, colClasses = "double")
pbar_all <- t(as.matrix(D)); rm(D); invisible(gc())
rownames(pbar_all) <- hdr[cols]

usable <- which(is.finite(pos$p0) & pos$p0 > 0 & pos$p0 < 1)
usable <- usable[colSums(is.na(pbar_all[, usable, drop = FALSE])) == 0L]
cat("site", this_site, "gen", first_gen, ": usable loci", length(usable), "of", nrow(pos), "\n")

# --- genotypes, all in memory once ----------------------------------------
con <- file(bin_file, "rb"); raw_all <- readBin(con, "raw", n = file.info(bin_file)$size); close(con)
if (length(raw_all) != nrow(pos) * 2L * nind) stop("binary size does not match records x 462")
G <- matrix(as.integer(raw_all), nrow = 2L * nind)     # 462 x n_rec, re-dimensioning only
rm(raw_all); invisible(gc())

# --- draws -----------------------------------------------------------------
set.seed(seed)
dir.create(dirname(out_csv), showWarnings = FALSE, recursive = TRUE)
if (start == 1L) unlink(out_csv)

for (d in seq.int(start, n_draws)) {
  idx <- sort(sample(usable, panel))
  c_genome <- G[, idx, drop = FALSE]
  p0 <- pos$p0[idx]; p1 <- pbar_all[, idx, drop = FALSE]
  nn <- length(idx)
  p_chr <- pos$pos[idx]

  dist_mat <- abs(outer(p_chr, p_chr, "-"))
  nR <- 1 - 0.5 * (1 - exp(-2 * dist_mat * recomb)); diag(nR) <- 1
  rm(dist_mat)

  nrep <- nrow(p1)
  t0 <- Sys.time()
  fit <- tryCatch(
    Vw_model(c_genome = c_genome, nR = nR, pbar0 = p0,
             pbar1 = matrix(rep(p0, each = nrep), nrep, nn), ngen1 = 0,
             pbar2 = p1, ngen2 = first_gen, nind = nind, proj = "BLoM",
             LDalpha = FALSE, pa = 1, palpha = NA, balpha = c(NA, NA), Vs = "LoNL",
             L = NULL, Ltilde = NULL, svdL = NULL, NE = ne, Ne = ne, verbose = FALSE),
    error = function(e) conditionMessage(e))
  mins <- as.numeric(difftime(Sys.time(), t0, units = "mins"))

  row <- if (is.character(fit)) {
    data.table(draw = d, n_loci = nn, Vw_est = NA_real_, palpha = NA_real_,
               sigma2alpha = NA_real_, TrV = NA_real_, min = mins, error = fit)
  } else {
    pal <- as.numeric(fit$palpha); sig <- as.numeric(fit$sigma2alpha)
    data.table(draw = d, n_loci = nn, Vw_est = as.numeric(fit$Vw_est), palpha = pal,
               sigma2alpha = sig, TrV = sum((p0 * (1 - p0))^(pal + 1)) * sig,
               min = mins, error = "")
  }
  fwrite(row, out_csv, append = file.exists(out_csv))
  cat(sprintf("draw %3d  n=%5d  Vw=%+.4g  palpha=%+.2f  (%.1f min)\n",
              d, nn, row$Vw_est, row$palpha, mins))
  rm(fit, c_genome, p1, nR); invisible(gc())
}

all <- fread(out_csv)
ok <- all[is.finite(Vw_est)]
cat(sprintf("\ndraws: %d ok of %d\nmean Vw_est %+.4g   sd %.3g\n",
            nrow(ok), nrow(all), mean(ok$Vw_est), sd(ok$Vw_est)))
cat(sprintf("quantiles: 2.5%% %+.4g   50%% %+.4g   97.5%% %+.4g\n",
            quantile(ok$Vw_est, .025), median(ok$Vw_est), quantile(ok$Vw_est, .975)))
cat(sprintf("scaled to the genome (x %.1f): mean %.3g   CI [%.3g, %.3g]\n",
            nrow(pos) / panel, mean(ok$Vw_est) * nrow(pos) / panel,
            quantile(ok$Vw_est, .025) * nrow(pos) / panel,
            quantile(ok$Vw_est, .975) * nrow(pos) / panel))
cat("VW_SUBSAMPLE_DONE\n")
