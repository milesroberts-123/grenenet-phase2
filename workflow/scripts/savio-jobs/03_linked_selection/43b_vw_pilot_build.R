#!/usr/bin/env Rscript

# Step 2 of the Vw pilot: turn the streamed genotypes into the objects Vw_model needs
# for one site and window, and write them as an RDS.
#
#   c_genome : (2 * nind) x n_loci, interleaved paternal/maternal as Vw expects
#              (Vw_model uses paternal <- seq(1, 2*nind, 2))
#   pbar0    : n_loci seed-mix frequencies
#   pbar1    : nrep x n_loci allele frequencies of the site's base generation
#   chrom, pos: panel coordinates, in the same column order as c_genome
#
# Loci with a missing or unphased genotype, or a seed-mix frequency at the boundary,
# are dropped: Vw_model cannot take NAs and the estimator is undefined at p = 0 or 1.

args <- commandArgs(trailingOnly = TRUE)
geno_tsv    <- args[1]
seedmix_csv <- args[2]
trays_csv   <- args[3]
this_site   <- as.integer(args[4])
out_rds     <- args[5]
n_panel     <- as.integer(args[6])
seed        <- as.integer(args[7])

suppressPackageStartupMessages(library(data.table))

# --- genotypes: CHROM POS GT1 ... GTn ----------------------------------------
g <- fread(geno_tsv, header = FALSE, sep = "\t")
chrom_rec <- g[[1L]]; pos_rec <- as.integer(g[[2L]])
gt <- as.matrix(g[, 3:ncol(g)]); rm(g); invisible(gc())
# one VCF column is one individual with a phased diploid call ("0|1"), so the
# number of columns is nind and each contributes two haplotypes
nind <- ncol(gt)
samples <- nind
cat("records:", nrow(gt), " samples:", samples, " (nind =", nind, ")\n")

hap_a <- matrix(NA_integer_, nrow(gt), samples)
hap_b <- matrix(NA_integer_, nrow(gt), samples)
for (j in seq_len(samples)) {
  v <- strsplit(gt[, j], "|", fixed = TRUE)
  if (any(lengths(v) != 2L)) next
  m <- do.call(rbind, v)
  if (anyNA(m)) next
  hap_a[, j] <- as.integer(m[, 1L])
  hap_b[, j] <- as.integer(m[, 2L])
}
rm(gt); invisible(gc())
complete <- rowSums(is.na(hap_a)) == 0L & rowSums(is.na(hap_b)) == 0L
stopifnot(nind > 1L)
cat("records with complete phased genotypes:", sum(complete), "\n")

c_genome <- matrix(NA_integer_, nrow = 2L * nind, ncol = sum(complete))
for (i in seq_len(nind)) {
  c_genome[2L * i - 1L, ] <- hap_a[complete, i]
  c_genome[2L * i, ]      <- hap_b[complete, i]
}
rm(hap_a, hap_b); invisible(gc())
chrom <- chrom_rec[complete]; pos <- pos_rec[complete]

# --- seed mix at the same loci ------------------------------------------------
sm <- fread(seedmix_csv, select = c("chrom", "pos", "class", "X0_0_0"))
sm[, chrom := sub("^Chr", "", chrom)]     # catalogue Chr1.. vs VCF 1..
sm_key <- paste(sm$chrom, sm$pos)
idx <- match(paste(chrom, pos), sm_key)
p0 <- sm$X0_0_0[idx]
keep <- is.finite(p0) & p0 > 0 & p0 < 1
c_genome <- c_genome[, keep, drop = FALSE]; chrom <- chrom[keep]; pos <- pos[keep]
idx <- idx[keep]; p0 <- p0[keep]
cat("records with a usable seed-mix frequency:", length(p0), "\n")

# --- the site's pools at its first sampled generation ------------------------
hdr <- names(fread(trays_csv, nrows = 0L))
gen_all  <- as.integer(sub("^[0-9]+_([0-9]+)_.*$", "\\1", hdr))
site_all <- as.integer(sub("_.*", "", hdr))
first_gen <- min(gen_all[site_all == this_site])
cols <- which(site_all == this_site & gen_all == first_gen)
if (!length(cols)) stop("no pools for site ", this_site)
D <- fread(trays_csv, select = cols, colClasses = "double")
pbar1 <- t(as.matrix(D[idx, ]))          # pools x loci
rownames(pbar1) <- hdr[cols]             # pool ids label the rows, not the columns
cat("pools for site", this_site, "at generation", first_gen, ":", ncol(pbar1), "\n")

# subsample to the planned panel size, seeded, so the dense LD matrices stay inside
# the fit job's memory budget
if (length(p0) > n_panel) {
  set.seed(seed)
  take <- sort(sample.int(length(p0), n_panel))
  c_genome <- c_genome[, take, drop = FALSE]
  p0 <- p0[take]; pbar1 <- pbar1[, take, drop = FALSE]
  chrom <- chrom[take]; pos <- pos[take]
  cat("subsampled to", n_panel, "loci\n")
}

stopifnot(nrow(c_genome) == 2L * nind, ncol(c_genome) == length(p0),
          ncol(pbar1) == length(p0))

saveRDS(list(c_genome = c_genome, pbar0 = p0, pbar1 = pbar1,
             chrom = chrom, pos = pos, nind = nind, site = this_site,
             generation = first_gen),
        out_rds)
cat("wrote", out_rds, " with", ncol(c_genome), "loci and", nrow(pbar1), "pools\n")
