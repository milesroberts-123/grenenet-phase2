#!/usr/bin/env Rscript

# How much does the Vw estimate vary between random 10k panels?
#
# For each site: draw n_draws independent 10,000-locus samples WITHOUT replacement
# within a draw, fit Vw to each, and record the spread. The point is the between-panel
# standard deviation, not a precise genome-wide estimate -- with five draws we only
# want to know whether 10k panels are stable enough for site-level comparisons.
#
# All sites are handled in one job, and the trays table is read ONCE with the union of
# every site's first-generation columns (~360 of 893). Reading it per site would cost
# 30 x 42 GB of Lustre traffic for the same bytes.
#
# Usage:
#   Rscript 53_vw_draws_all_sites.R <bin> <pos.tsv> <seedmix.csv> <trays.csv> \
#                                   <sites,comma> <n_draws> <panel> <seed> <out_csv>

suppressPackageStartupMessages({ library(data.table); library(Vw); library(asreml) })

args <- commandArgs(trailingOnly = TRUE)
bin_file <- args[1]; pos_file <- args[2]; seedmix <- args[3]; trays_csv <- args[4]
sites <- as.integer(strsplit(args[5], ",")[[1]])
n_draws <- as.integer(args[6]); panel <- as.integer(args[7])
seed <- as.integer(args[8]); out_csv <- args[9]

recomb <- 8.06452e-10; ne <- 16; nind <- 231L

# --- positions and seed mix -------------------------------------------------
pos <- fread(pos_file, header = FALSE, col.names = c("chrom", "pos"))
pos[, chrom := as.character(chrom)]
chk <- copy(pos); setorder(chk, chrom, pos)
if (!identical(chk$pos, pos$pos) || !identical(chk$chrom, pos$chrom))
  stop("position file is not sorted by chrom then pos")
rm(chk); pos[, rec := .I]

sm <- fread(seedmix, select = c("chrom", "pos", "class", "X0_0_0"))
sm[, chrom := sub("^Chr", "", chrom)]
key_pos <- paste(pos$chrom, pos$pos, sep = ":")
key_sm  <- paste(sm$chrom, sm$pos, sep = ":")
pos[, sm_row := match(key_pos, key_sm)]        # catalogue row, for the trays
pos[, p0 := sm$X0_0_0[sm_row]]                  # seed-mix frequency
rm(key_pos, key_sm)
rm(sm)

# --- genotypes, once --------------------------------------------------------
con <- file(bin_file, "rb")
raw_all <- readBin(con, "raw", n = file.info(bin_file)$size)
close(con)
if (length(raw_all) != nrow(pos) * 2L * nind) stop("binary size does not match records x 462")
G <- matrix(as.integer(raw_all), nrow = 2L * nind)
rm(raw_all); invisible(gc())
cat("genotypes:", ncol(G), "records x", nrow(G), "haplotypes\n")

# --- pool frequencies, once: the union of every site's first-generation columns ---
hdr <- names(fread(trays_csv, nrows = 0L))
gen_all  <- as.integer(sub("^[0-9]+_([0-9]+)_.*$", "\\1", hdr))
site_all <- as.integer(sub("_.*", "", hdr))

want <- list()
for (s in sites) {
  g <- min(gen_all[site_all == s])
  want[[as.character(s)]] <- which(site_all == s & gen_all == g)
}
cols <- sort(unique(unlist(want)))
cat("reading", length(cols), "of", length(hdr), "pool columns from the trays table\n")
D <- fread(trays_csv, select = cols, colClasses = "double")
P <- as.matrix(D); rm(D); invisible(gc())
colnames(P) <- hdr[cols]
cat("pool matrix:", nrow(P), "loci x", ncol(P), "pools\n")

# NB: usable indices are rows of `pos`; P is indexed by the CATALOGUE row, pos$sm_row.
# Using the pos index on P silently pairs a locus's seed-mix frequency with another
# locus's pool frequency, which inflates delta p enormously.
usable_by_site <- lapply(want, function(cc) {
  idx <- which(is.finite(pos$p0) & pos$p0 > 0 & pos$p0 < 1 &
                 is.finite(pos$sm_row))
  cat_rows <- pos$sm_row[idx]
  ok <- rowSums(is.na(P[cat_rows, match(hdr[cc], colnames(P)), drop = FALSE])) == 0L
  idx[ok]
})

# --- draws ------------------------------------------------------------------
set.seed(seed)
dir.create(dirname(out_csv), showWarnings = FALSE, recursive = TRUE)
unlink(out_csv)

for (s in sites) {
  cc <- match(hdr[want[[as.character(s)]]], colnames(P))
  usable <- usable_by_site[[as.character(s)]]
  cat(sprintf("\n== site %d: %d usable loci, %d pools\n", s, length(usable), length(cc)))
  for (d in seq_len(n_draws)) {
    idx <- sort(sample(usable, panel))
    c_genome <- G[, idx, drop = FALSE]
    p0 <- pos$p0[idx]; p1 <- P[pos$sm_row[idx], cc, drop = FALSE]
    nn <- length(idx); p_chr <- pos$pos[idx]; chr <- pos$chrom[idx]
    same_chr <- outer(chr, chr, "==")
    dist <- abs(outer(p_chr, p_chr, "-"))
    nR <- matrix(0.5, nn, nn)                      # unlinked across chromosomes
    nR[same_chr] <- 1 - 0.5 * (1 - exp(-2 * dist[same_chr] * recomb))
    diag(nR) <- 1
    rm(dist, same_chr)
    nrep <- ncol(p1); t0 <- Sys.time()
    fit <- tryCatch(
      Vw_model(c_genome = c_genome, nR = nR, pbar0 = p0,
               pbar1 = matrix(rep(p0, each = nrep), nrep, nn), ngen1 = 0,
               pbar2 = t(p1), ngen2 = min(gen_all[site_all == s]), nind = nind,
               proj = "BLoM", LDalpha = FALSE, pa = 1, palpha = NA,
               balpha = c(NA, NA), Vs = "LoNL", L = NULL, Ltilde = NULL, svdL = NULL,
               NE = ne, Ne = ne, verbose = FALSE),
      error = function(e) conditionMessage(e))
    mins <- as.numeric(difftime(Sys.time(), t0, units = "mins"))
    row <- if (is.character(fit)) {
      data.table(site = s, draw = d, n_loci = nn, Vw_est = NA_real_, palpha = NA_real_,
                 sigma2alpha = NA_real_, min = mins, error = fit)
    } else {
      pal <- as.numeric(fit$palpha); sig <- as.numeric(fit$sigma2alpha)
      data.table(site = s, draw = d, n_loci = nn, Vw_est = as.numeric(fit$Vw_est),
                 palpha = pal, sigma2alpha = sig,
                 TrV = sum((p0 * (1 - p0))^(pal + 1)) * sig, min = mins, error = "")
    }
    fwrite(row, out_csv, append = file.exists(out_csv))
    cat(sprintf("  draw %d  Vw=%+.4g  palpha=%+.2f  (%.1f min)\n",
                d, row$Vw_est, row$palpha, mins))
    rm(fit, c_genome, p1, nR); invisible(gc())
  }
}

all <- fread(out_csv)
ok <- all[is.finite(Vw_est)]
cat("\n== summary across draws, per site\n")
summ <- ok[, .(n = .N, mean = mean(Vw_est), sd = sd(Vw_est),
               cv = sd(Vw_est) / abs(mean(Vw_est))), by = site][order(site)]
print(summ)
cat(sprintf("\nmedian between-panel CV across sites: %.2f\n", median(summ$cv, na.rm = TRUE)))
cat("VW_DRAWS_DONE\n")
