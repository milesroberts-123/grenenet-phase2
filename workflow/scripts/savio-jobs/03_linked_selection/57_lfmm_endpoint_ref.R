#!/usr/bin/env Rscript

# LFMM on the endpoint of every plot, in the reference pipeline's form, for BOTH
# variant classes.
#
# The reference kMate analysis (assemble_lastgen.py + run_lfmm_lastgen.R) fits one
# model on "last_gen": each plot contributes its last available generation, so the
# 355 pools are 89 gen1 + 73 gen2 + 193 gen3. The rows are therefore NOT from one
# generation -- they are per-plot endpoints, exactly as here. What makes their fit
# work is the calibration: lfmm_test(..., calibrate = "gif") divides the test
# statistic by the genomic inflation factor.
#
# This script reproduces that form on our data, for SNPs and non-SNPs separately:
#   Y = AF(endpoint) - p0, rows = plots, MAF >= 0.05 on the mean endpoint AF
#   missing cells imputed with the record's across-pool mean dp
#   X = bio1 only, z-scored (ddof = 0), site constant over 2018-2022
#   K = 16, lfmm_ridge + lfmm_test(calibrate = "gif")
# Both classes go through the same code, differing only in which records they hold.
#
# Usage: Rscript 57_lfmm_endpoint_ref.R <trays> <seedmix> <climate_rda> <out_dir> \
#                                      <workdir> [K] [min_gens]

suppressPackageStartupMessages({library(data.table); library(lfmm)})

args <- commandArgs(trailingOnly = TRUE)
if (length(args) < 5L) stop("usage: <trays> <seedmix> <climate_rda> <out_dir> <workdir> [K] [min_gens]")
trays_csv <- args[[1]]; seedmix_csv <- args[[2]]; climate_rda <- args[[3]]
out_dir <- args[[4]]; workdir <- args[[5]]
K <- if (length(args) >= 6L) as.integer(args[[6]]) else 16L
min_gens <- if (length(args) >= 7L) as.integer(args[[7]]) else 1L

maf_min <- 0.05
dir.create(out_dir, recursive = TRUE, showWarnings = FALSE)
dir.create(workdir, recursive = TRUE, showWarnings = FALSE)
ts <- function(...) message(sprintf("[%s] %s", format(Sys.time(), "%H:%M:%S"), paste0(...)))
t0 <- proc.time()

# ---------------------------------------------------------------------------
# 1. endpoint columns: each plot's last sampled generation
# ---------------------------------------------------------------------------
hdr <- names(fread(trays_csv, nrows = 0L))
gen  <- as.integer(sub("^[0-9]+_([0-9]+)_.*$", "\\1", hdr))
site <- as.integer(sub("_.*", "", hdr))
plot_id <- sub("^[0-9]+_[0-9]+_", "", hdr)
if (anyNA(gen) || anyNA(site)) stop("could not parse site/gen from the trays header")

plot_key  <- paste(site, plot_id)
n_seen    <- tapply(gen, plot_key, function(g) length(unique(g)))
last_gen  <- tapply(gen, plot_key, max)
keep_plot <- names(n_seen)[n_seen >= min_gens]
is_last <- vapply(seq_along(hdr), function(i) {
  k <- plot_key[i]
  k %in% keep_plot && gen[i] == last_gen[[k]]
}, logical(1))
cols <- which(is_last)
rows_site <- site[cols]; rows_gen <- gen[cols]; rows_plot <- plot_id[cols]
ts("pools: ", length(hdr), "  plots: ", length(unique(plot_key)),
   "  kept (>= ", min_gens, " generations): ", length(keep_plot),
   "  endpoint rows: ", length(cols))
ts("endpoints by generation: ",
   paste(names(table(rows_gen)), as.integer(table(rows_gen)), sep = ":", collapse = "  "))

# ---------------------------------------------------------------------------
# 2. X: site-constant bio1, z-scored
# ---------------------------------------------------------------------------
e <- new.env(); load(climate_rda, envir = e)
clim <- as.data.table(get(ls(e)[1], envir = e))
bio1_site <- clim[, .(bio1 = mean(as.numeric(bio1), na.rm = TRUE)), by = .(site = as.integer(site))]
b <- bio1_site$bio1[match(rows_site, bio1_site$site)]
if (anyNA(b)) stop(sum(is.na(b)), " endpoint row(s) have no bio1")
z <- function(x) (x - mean(x)) / sqrt(mean((x - mean(x))^2))
X <- cbind(bio1 = z(b))
ts("X: bio1 ", round(min(b), 1), " to ", round(max(b), 1), " degC over ", length(b), " plots")

# ---------------------------------------------------------------------------
# 3. one pass over the trays for the endpoint columns only
# ---------------------------------------------------------------------------
ts("reading ", length(cols), " of ", length(hdr), " pool columns")
D <- fread(trays_csv, select = cols, colClasses = "double", showProgress = FALSE)
setnames(D, hdr[cols])
stopifnot(ncol(D) == length(cols))
AF <- as.matrix(D); rm(D); invisible(gc())
ts("endpoint matrix: ", nrow(AF), " records x ", ncol(AF), " pools (",
   round(object.size(AF) / 2^30, 1), " GB)")

sm <- fread(seedmix_csv, select = c("chrom", "pos", "class", "X0_0_0"))
if (nrow(sm) != nrow(AF)) stop("seedmix has ", nrow(sm), " rows but the trays have ", nrow(AF))
snp_rows <- which(sm$class == "snp")
non_rows <- which(sm$class != "snp")
ts("records by class: snp ", length(snp_rows), "  non-snp ", length(non_rows))

# ---------------------------------------------------------------------------
# 4. fit each class through the identical path
# ---------------------------------------------------------------------------
fit_class <- function(rows, label) {
  ts("== ", label, ": ", length(rows), " candidate records")
  Y <- AF[rows, , drop = FALSE]
  p0 <- sm$X0_0_0[rows]

  p_bar <- rowMeans(Y, na.rm = TRUE)
  maf <- pmin(p_bar, 1 - p_bar)
  keep <- is.finite(maf) & maf >= maf_min
  ts("   MAF >= ", maf_min, ": ", sum(keep), " of ", length(rows))
  if (sum(keep) < 100L) stop(label, ": too few records after the MAF filter")
  Y <- Y[keep, , drop = FALSE]; p0 <- p0[keep]; rows <- rows[keep]

  dp <- Y - p0
  n_imp <- sum(!is.finite(dp))
  if (n_imp > 0L) {
    cmean <- rowMeans(dp, na.rm = TRUE)
    cmean[!is.finite(cmean)] <- 0
    idx <- which(!is.finite(dp), arr.ind = TRUE)
    dp[idx] <- cmean[idx[, 1L]]
  }
  rm(Y); invisible(gc())

  Yt <- t(dp); rm(dp); invisible(gc())
  np <- nrow(Yt); nr <- ncol(Yt)
  ts("   matrix ", np, " plots x ", nr, " records (", round(object.size(Yt) / 2^30, 1), " GB)",
     "  imputed ", n_imp, " cells")

  m <- lfmm_ridge(Y = Yt, X = X, K = K)
  pv <- lfmm_test(Y = Yt, X = X, lfmm = m, calibrate = "gif")
  rm(m); invisible(gc())

  res <- data.table(chrom = sm$chrom[rows], pos = sm$pos[rows], class = sm$class[rows],
                    pval = as.numeric(pv$pvalue[, 1L]),
                    pval_gif = as.numeric(pv$calibrated.pvalue[, 1L]),
                    B = as.numeric(pv$B[, 1L]), z = as.numeric(pv$score[, 1L]))
  gif <- as.numeric(pv$gif[[1L]])
  fwrite(res, file.path(out_dir, sprintf("lfmm_endpoint_ref_%s.csv", label)))

  summ <- data.table(
    class = label, K = K, n_plots = np, n_records = nr, n_imputed = n_imp,
    lambda_gif = gif,
    n_p_lt_1e5_raw = sum(res$pval < 1e-5, na.rm = TRUE),
    n_p_lt_1e5_gif = sum(res$pval_gif < 1e-5, na.rm = TRUE),
    expected_1e5 = nrow(res) * 1e-5,
    n_p_lt_1e3_gif = sum(res$pval_gif < 1e-3, na.rm = TRUE),
    expected_1e3 = nrow(res) * 1e-3,
    n_q_lt_05_gif = sum(p.adjust(res$pval_gif, "BH") < 0.05, na.rm = TRUE),
    min_p_gif = min(res$pval_gif, na.rm = TRUE),
    endpoints_by_gen = paste(names(table(rows_gen)), as.integer(table(rows_gen)), sep = ":", collapse = ";"))
  ts("   lambda(gif) = ", round(gif, 3),
     "  p<1e-5 raw ", summ$n_p_lt_1e5_raw, " gif ", summ$n_p_lt_1e5_gif,
     " of ", nrow(res), " (expected ", signif(summ$expected_1e5, 3), ")",
     "  q<0.05 ", summ$n_q_lt_05_gif)
  summ
}

summ <- rbindlist(list(
  fit_class(non_rows, "nonsnp"),
  fit_class(snp_rows, "snp")
))

fwrite(summ, file.path(out_dir, "lfmm_endpoint_ref_summary.csv"))
print(summ)
ts("wrote ", file.path(out_dir, "lfmm_endpoint_ref_summary.csv"),
   "  elapsed ", round((proc.time() - t0)["elapsed"] / 60, 1), " min")
