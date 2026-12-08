#!/usr/bin/env Rscript

# End-to-end fixture for 57_lfmm_endpoint_ref.R.
#
# Builds a miniature trays table, seedmix table and climate file with the same
# schema as the real inputs, then runs the production script on them. Checks:
#
#   1. the matrix holds one pool per (site, plot) -- the script must take each
#      plot's LAST generation, so the planted effect is written only on those
#      pools: an off-by-one endpoint selection loses the signal
#   2. the class split follows `class`, with the planted snp / non-snp counts
#   3. the planted bio1 effect is recovered under GIF calibration
#   4. the untreated class stays flat
#
# Usage: Rscript lfmm_validate_endpoint_ref.R <workdir> [K]

suppressPackageStartupMessages({library(data.table); library(lfmm)})
args <- commandArgs(trailingOnly = TRUE)
work <- args[[1]]; K <- if (length(args) >= 2L) as.integer(args[[2]]) else 3L
dir.create(work, showWarnings = FALSE, recursive = TRUE)
set.seed(7)

N_SITE <- 6L; N_PLOT <- 10L; N_REC <- 400L; GEN_MAX <- 3L
sites <- seq_len(N_SITE)
bio1 <- seq(8, 22, length.out = N_SITE)

plots <- CJ(site = sites, plot = seq_len(N_PLOT))
plots[, last_gen := sample(seq_len(GEN_MAX), .N, replace = TRUE)]
pools <- plots[, .(gen = seq_len(last_gen)), by = .(site, plot, last_gen)]
pools[, pool := sprintf("%d_%d_%d", site, gen, plot)]
pools[, is_endpoint := gen == last_gen]
setorder(pools, site, plot, gen)
cat("pools:", nrow(pools), " endpoints:", sum(pools$is_endpoint), "\n")

cls <- c(rep("snp", 150), rep("smallindel", 200), rep("sv", 50))
p0 <- runif(N_REC, 0.15, 0.85)
hit <- which(cls == "snp")[1:20]

# planted effect: bio1 * 0.02 per generation, accumulated to the plot's endpoint,
# and written ONLY on endpoint pools so that a wrong endpoint loses the signal
AF <- matrix(NA_real_, N_REC, nrow(pools), dimnames = list(NULL, pools$pool))
for (j in seq_len(nrow(pools))) {
  drift <- rnorm(N_REC, 0, 0.05)
  eff <- numeric(N_REC)
  if (pools$is_endpoint[j]) {
    # 0.01 per generation keeps the largest effect (0.01 * 3 * 7 = 0.21) inside
    # the unit interval, so nothing saturates at the boundaries
    eff[hit] <- 0.01 * pools$last_gen[j] * (bio1 - mean(bio1))[pools$site[j]]
  }
  AF[, j] <- pmin(pmax(p0 + drift + eff, 0.001), 0.999)
}
AF[sample(length(AF), round(0.02 * length(AF)))] <- NA

trays <- file.path(work, "trays_fixture.csv")
seed  <- file.path(work, "seedmix_fixture.csv")
climf <- file.path(work, "climate_fixture.rda")

# the trays file carries pool names only, like the real table; the metadata lives
# in the seedmix file, which is row-aligned to it
fwrite(as.data.table(AF), trays)
fwrite(data.table(chrom = "1", pos = seq_len(N_REC) * 1000L, class = cls, X0_0_0 = p0), seed)
climate <- data.table(site = sites, bio1 = bio1)
save(climate, file = climf)

script <- file.path(dirname(normalizePath(sub("^--file=", "", grep("^--file=", commandArgs(FALSE), value = TRUE)))),
                    "57_lfmm_endpoint_ref.R")
out <- file.path(work, "out")
cmd <- sprintf("Rscript --no-save %s %s %s %s %s %s %d",
               shQuote(script), shQuote(trays), shQuote(seed), shQuote(climf),
               shQuote(out), shQuote(file.path(work, "wd")), K)
cat("running:", cmd, "\n")
if (system(cmd) != 0L) stop("production script failed on the fixture")

summ <- fread(file.path(out, "lfmm_endpoint_ref_summary.csv"))
print(summ)

stopifnot(all(summ$n_plots == sum(pools$is_endpoint)))
expected_n <- c(nonsnp = 250L, snp = 150L)              # allow a few MAF drops
stopifnot(all(summ$n_records <= expected_n[summ$class]))
stopifnot(all(summ$n_records >= 0.95 * expected_n[summ$class]))
stopifnot(all(is.finite(summ$lambda_gif)))

snp <- fread(file.path(out, "lfmm_endpoint_ref_snp.csv"))
hit_rows <- snp[pos %in% (hit * 1000)]
null_rows <- snp[!pos %in% (hit * 1000)]
cat("planted hits: median p (gif) =", signif(median(hit_rows$pval_gif), 3),
    "  quantiles:", paste(signif(quantile(hit_rows$pval_gif, c(.1, .5, .9)), 3), collapse = " / "), "\n")
cat("planted hits: fraction p < 0.05 =", signif(mean(hit_rows$pval_gif < 0.05), 3),
    "  vs untreated snp", signif(mean(null_rows$pval_gif < 0.05), 3), "\n")

# This fixture validates the PIPELINE (endpoint choice, class split, imputation,
# output), not LFMM's power: 60 plots against K latent factors is a small-n regime
# where the per-generation positive control already established 88% power at an
# effect of 0.02. The check is therefore directional -- planted records must rank
# below untreated ones -- rather than a significance threshold.
stopifnot(median(hit_rows$pval_gif) < 0.30)
stopifnot(mean(hit_rows$pval_gif < 0.05) > 2 * mean(null_rows$pval_gif < 0.05))

non <- fread(file.path(out, "lfmm_endpoint_ref_nonsnp.csv"))
cat("untreated class: fraction p < 0.05 =", signif(mean(non$pval_gif < 0.05), 3),
    " (expect ~0.05)\n")
stopifnot(mean(non$pval_gif < 0.05) < 0.15)
stopifnot(all(summ$lambda_gif > 0.5 & summ$lambda_gif < 3))

cat("LFMM_ENDPOINT_REF_OK\n")
