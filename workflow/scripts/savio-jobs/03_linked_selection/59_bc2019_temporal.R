#!/usr/bin/env Rscript
# 59_bc2019_temporal.R -- Buffalo & Coop (2019) temporal Va/Ne, one site per task.
#
# For every plot at one site:
#   * build the frequency matrix over the seed mix and all sampled generations,
#   * compute the temporal covariance of the generation-to-generation changes
#     within each 10,000-locus window,
#   * correct for chromosome sampling (shared seed mix off-diagonal, both pool
#     terms on the diagonal),
#   * normalise by the earlier-time heterozygosity,
#   * stack all windows and time pairs and fit
#
#       q = Va * a + F * b,   a = 0.5 * (1/B) * SSH(s)/SSH(t) * A(|t-s|)
#
#   * Va = coef(a), F = coef(b), Ne = 1/(2F).
#
# Two variants are written: "elapsed" (Eq 22/55, |t-s|) and "pmin" (the paper
# code's earlier-interval indexing). The elapsed variant is the primary one.
#
# Usage:
#   Rscript 59_bc2019_temporal.R <trays.csv> <seedmix.csv> <n_chrom.csv> \
#     <bc2019_A_d.csv> <bc2019_loci.csv> <task_index> <out_dir> [classes] [variants]

suppressPackageStartupMessages(library(data.table))

args <- commandArgs(trailingOnly = TRUE)
if (length(args) < 7L) {
  stop("usage: <trays.csv> <seedmix.csv> <n_chrom.csv> <A_d.csv> <loci.csv> <task_index> <out_dir> [classes] [variants]")
}
trays_csv   <- args[[1]]
seedmix_csv <- args[[2]]
n_file      <- args[[3]]
A_csv       <- args[[4]]
loci_csv    <- args[[5]]
task        <- as.integer(args[[6]])
out_dir     <- args[[7]]
classes     <- if (length(args) >= 8L && nzchar(args[[8]])) strsplit(args[[8]], ",")[[1]] else "snp"
variants_arg <- if (length(args) >= 9L && nzchar(args[[9]])) args[[9]] else "both"
variants <- if (identical(variants_arg, "both")) {
  c("elapsed", "pmin")
} else {
  strsplit(variants_arg, ",")[[1]]
}
variants <- match.arg(variants, c("elapsed", "pmin"), several.ok = TRUE)

this_dir <- local({
  a <- commandArgs(trailingOnly = FALSE)
  f <- grep("^--file=", a, value = TRUE)
  if (length(f)) dirname(normalizePath(sub("^--file=", "", f[1]))) else getwd()
})
source(file.path(this_dir, "bc2019_core.R"))

dir.create(out_dir, showWarnings = FALSE, recursive = TRUE)
ts <- function(...) message(sprintf("[%s] %s", format(Sys.time(), "%H:%M:%S"), paste0(...)))
t0 <- proc.time()

N0_SEEDMIX <- 10000L

# --- inputs -----------------------------------------------------------------
A_tab <- fread(A_csv)
if (!all(c("window", "d", "A_d") %in% names(A_tab))) stop("A table needs window, d, A_d")
loci <- fread(loci_csv)
if (!all(c("window", "sm_row", "chrom", "pos") %in% names(loci))) {
  stop("loci table needs window, sm_row, chrom, pos")
}

sm <- fread(seedmix_csv, select = c("chrom", "pos", "class", "X0_0_0"))
sm[, sm_row := .I]
if (any(loci$sm_row > nrow(sm) | loci$sm_row < 1L)) stop("loci sm_row outside the seedmix table")
p0 <- sm$X0_0_0[loci$sm_row]
if (any(!is.finite(p0))) stop("non-finite founder frequency at ", sum(!is.finite(p0)), " loci")

N <- fread(n_file)
if (!all(c("pool", "n") %in% names(N))) {
  if (ncol(N) == 2L) setnames(N, names(N), c("pool", "n")) else {
    stop("n file must have pool and n columns")
  }
}

hdr <- names(fread(trays_csv, nrows = 0L))
site_all <- as.integer(sub("_.*", "", hdr))
gen_all  <- as.integer(sub("^[0-9]+_([0-9]+)_.*$", "\\1", hdr))
plot_all <- sub("^[0-9]+_[0-9]+_", "", hdr)
if (anyNA(site_all) || anyNA(gen_all)) stop("could not parse site/generation from trays header")
sites <- sort(unique(site_all))
if (is.na(task) || task < 0L || task >= length(sites)) stop("task outside 0..", length(sites) - 1L)
this_site <- sites[task + 1L]
cols <- which(site_all == this_site)
if (!length(cols)) stop("no pools for site ", this_site)
ts("task ", task, " -> site ", this_site, " (", length(sites), " sites, ", length(cols), " pools)")

D <- fread(trays_csv, select = cols)
pbar <- as.matrix(D)
rm(D); invisible(gc())
if (nrow(pbar) != nrow(sm)) stop("trays rows (", nrow(pbar), ") != seedmix rows (", nrow(sm), ")")
pbar <- pbar[loci$sm_row, , drop = FALSE]

pools <- hdr[cols]
n_pool <- N$n[match(pools, N$pool)]
if (anyNA(n_pool)) stop(sum(is.na(n_pool)), " pool(s) lack a chromosome count")
if (any(n_pool <= 1L)) stop("pool with n <= 1")
if (any(!is.finite(p0) | p0 <= 0 | p0 >= 1)) {
  ts("founder-frequency boundary loci will be removed by the complete-locus filter")
}

# --- fit each plot ----------------------------------------------------------
plots <- sort(unique(plot_all[cols]))
rows <- list()
fitdata <- list()
ss <- 0L

for (pl in plots) {
  pcols <- cols[plot_all[cols] == pl]
  gens <- gen_all[pcols]
  o <- order(gens)
  pcols <- pcols[o]
  gens <- gens[o]
  if (length(gens) < 2L) {
    ts("plot ", pl, ": only ", length(gens), " generation(s), skipped")
    next
  }
  if (anyDuplicated(gens)) {
    ts("plot ", pl, ": duplicate generation(s), skipped")
    next
  }

  pos_in_site <- match(pcols, cols)
  pmat <- cbind(p0, pbar[, pos_in_site, drop = FALSE])
  nvec <- c(N0_SEEDMIX, n_pool[pos_in_site])
  times <- c(0, gens)

  res <- list()
  for (v in variants) {
    r <- tryCatch(
      bc2019_site_fit(pmat, loci$window, A_tab, nvec, times, variant = v),
      error = function(e) list(fit = list(Va = NA_real_, F = NA_real_, Ne = NA_real_,
                                         r2 = NA_real_, n = 0L, error = conditionMessage(e)),
                               data = NULL, B = 0L, n_loci = NA_integer_, SSH = NULL))
    res[[v]] <- r
    if (!is.null(r$data)) {
      r$data[, `:=`(site = this_site, rep = pl, variant = v)]
      fitdata[[length(fitdata) + 1L]] <- r$data
    }
  }

  getv <- function(v, field) {
    x <- res[[v]]$fit[[field]]
    if (is.null(x) || !length(x)) NA_real_ else as.numeric(x)[1]
  }
  ssh1 <- if (!is.null(res[[variants[1]]]$SSH)) res[[variants[1]]]$SSH[2L] else NA_real_
  ssh_last <- if (!is.null(res[[variants[1]]]$SSH)) tail(res[[variants[1]]]$SSH, 1L) else NA_real_

  row <- data.table(
    site = this_site, rep = pl,
    n_timepoints = length(times),
    generations = paste(gens, collapse = ","),
    n_loci = res[[variants[1]]]$n_loci,
    B = res[[variants[1]]]$B,
    SSH_first = ssh1, SSH_last = ssh_last,
    Va_elapsed = getv("elapsed", "Va"),
    F_elapsed = getv("elapsed", "F"),
    Ne_elapsed = getv("elapsed", "Ne"),
    r2_elapsed = getv("elapsed", "r2"),
    Va_pmin = getv("pmin", "Va"),
    F_pmin = getv("pmin", "F"),
    Ne_pmin = getv("pmin", "Ne"),
    r2_pmin = getv("pmin", "r2"),
    error = paste(unique(c(res[["elapsed"]]$fit$error, res[["pmin"]]$fit$error)),
                  collapse = "; ")
  )

  rows[[length(rows) + 1L]] <- row
  ts("plot ", pl, " (", paste(gens, collapse = ","), "): Va_elapsed=",
     signif(row$Va_elapsed, 4), " Ne_elapsed=", signif(row$Ne_elapsed, 4),
     " Va_pmin=", signif(row$Va_pmin, 4))
  ss <- ss + 1L
}

if (!length(rows)) {
  skipped <- data.table(
    site = this_site,
    rep = NA_integer_,
    n_timepoints = NA_integer_,
    generations = NA_character_,
    n_loci = NA_integer_,
    B = 0L,
    SSH_first = NA_real_, SSH_last = NA_real_,
    Va_elapsed = NA_real_, F_elapsed = NA_real_, Ne_elapsed = NA_real_,
    r2_elapsed = NA_real_,
    Va_pmin = NA_real_, F_pmin = NA_real_, Ne_pmin = NA_real_,
    r2_pmin = NA_real_,
    error = "no plot had at least two generations"
  )
  fwrite(skipped, file.path(out_dir, sprintf("bc2019_site%02d.csv", this_site)))
  ts("site ", this_site, ": no plot had at least two generations; wrote a skipped-site row")
  quit(save = "no", status = 0L)
}
out <- rbindlist(rows, fill = TRUE)
fwrite(out, file.path(out_dir, sprintf("bc2019_site%02d.csv", this_site)))
if (length(fitdata)) {
  fwrite(rbindlist(fitdata, fill = TRUE),
         file.path(out_dir, sprintf("bc2019_fitdata_site%02d.csv", this_site)))
}
cat("\n")
print(out)
ts("wrote site ", this_site, " (", nrow(out), " plots) elapsed ",
   round((proc.time() - t0)["elapsed"] / 60, 1), " min")
