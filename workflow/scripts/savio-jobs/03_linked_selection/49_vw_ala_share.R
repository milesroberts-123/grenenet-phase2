#!/usr/bin/env Rscript

# How much of Vw_est is the mean-effect term aLa?
#
#   Vw_est = TrV + aLa,    TrV = sum_i (p_i q_i)^(palpha+1) * sigma2alpha
#
# TrV is a sum over loci and therefore tiles: contiguous windows reproduce it exactly.
# aLa = mu' L0 mu is a quadratic form over PAIRS, so it is the only term a windowed
# analysis truncates. This script asks how large aLa is, using the per-site fits that
# already exist -- no refitting, no ASReml.
#
# Usage: Rscript 49_vw_ala_share.R <pilot_dir> <out_csv>

suppressPackageStartupMessages(library(data.table))

args <- commandArgs(trailingOnly = TRUE)
pilot_dir <- args[1]
out_csv <- args[2]

fits <- list.files(pilot_dir, pattern = "^vw_pilot_fit_site[0-9]+\\.csv$", full.names = TRUE)
rds <- list.files(pilot_dir, pattern = "^vw_pilot_site[0-9]+\\.rds$", full.names = TRUE)
if (!length(fits) || !length(rds)) stop("need both fit csvs and rds bundles in ", pilot_dir)

F <- rbindlist(lapply(fits, fread), fill = TRUE)[is.finite(Vw_est)]
R <- data.table(file = rds, site = as.integer(sub(".*site([0-9]+)\\.rds$", "\\1", rds)))
R <- R[order(-file.mtime(rds))][, .SD[1L], by = site]

out <- vector("list", nrow(F))
for (i in seq_len(nrow(F))) {
  s <- F$site[i]
  f <- R[site == s, file]
  if (!length(f) || !file.exists(f)) next
  b <- readRDS(f)
  p <- b$pbar0
  keep <- is.finite(p) & p > 0 & p < 1
  p <- p[keep]
  pq <- p * (1 - p)
  trv <- sum(pq^(F$palpha[i] + 1)) * F$sigma2alpha[i]
  aLa <- F$Vw_est[i] - trv
  out[[i]] <- data.table(site = s, n_loci = length(p), palpha = F$palpha[i],
                          sigma2alpha = F$sigma2alpha[i], Vw_est = F$Vw_est[i],
                          TrV = trv, aLa = aLa, aLa_share = aLa / F$Vw_est[i])
}
res <- rbindlist(out, fill = TRUE)
fwrite(res, out_csv)

cat("sites:", nrow(res), "\n")
printf <- function(...) cat(sprintf(...))
printf("median TrV      %.4g   (%.1f%% of Vw_est)\n",
       median(res$TrV), 100 * median(res$TrV / res$Vw_est))
printf("median aLa      %.4g   (%.1f%% of Vw_est)\n",
       median(res$aLa), 100 * median(res$aLa_share))
printf("aLa share range %.3f - %.3f\n", min(res$aLa_share), max(res$aLa_share))
printf("negative aLa at %d of %d sites\n", sum(res$aLa < 0), nrow(res))
cat("wrote", out_csv, "\n")
