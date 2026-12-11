#!/usr/bin/env Rscript
# 58_bc2019_A.R -- empirical A(d) for the Buffalo & Coop 2019 temporal estimator.
#
# A(d) is Eq 55 of Buffalo & Coop 2019, Genetics 213:1007:
#
#   A(d) = 2/(M(M-1)) sum_{i<j} R2_ij (1 - r_ij)^d
#
# computed on the founder haplotypes, for every 10,000-locus window of the
# founder-VCF / catalogue-SNP intersection. The output is the LD design used by
# 59_bc2019_temporal.R; it is separate from the Vw scalar s because the 2019
# estimator needs a different A for every elapsed distance d.
#
# Usage:
#   Rscript 58_bc2019_A.R <founder.bin> <founder.pos.tsv> <seedmix.csv> \
#                          <win_size> <out_dir> [d_max]

suppressPackageStartupMessages(library(data.table))

args <- commandArgs(trailingOnly = TRUE)
if (length(args) < 5L) {
  stop("usage: <founder.bin> <founder.pos.tsv> <seedmix.csv> <win_size> <out_dir> [d_max]")
}
bin_file    <- args[[1]]
pos_file    <- args[[2]]
seedmix_csv <- args[[3]]
win_size    <- as.integer(args[[4]])
out_dir     <- args[[5]]
d_max       <- if (length(args) >= 6L) as.integer(args[[6]]) else 5L

this_dir <- local({
  a <- commandArgs(trailingOnly = FALSE)
  f <- grep("^--file=", a, value = TRUE)
  if (length(f)) dirname(normalizePath(sub("^--file=", "", f[1]))) else getwd()
})
source(file.path(this_dir, "bc2019_core.R"))

dir.create(out_dir, showWarnings = FALSE, recursive = TRUE)
ts <- function(...) message(sprintf("[%s] %s", format(Sys.time(), "%H:%M:%S"), paste0(...)))
t0 <- proc.time()

nind <- 231L
bytes_per_record <- as.integer(2L * nind)   # 462 haplotypes

# --- positions --------------------------------------------------------------
pos <- fread(pos_file, header = FALSE, col.names = c("chrom", "pos"))
pos[, chrom := sub("^Chr", "", as.character(chrom))]
pos[, pos := as.numeric(pos)]
ord <- order(pos$chrom, pos$pos)
if (!identical(ord, seq_len(nrow(pos)))) {
  stop("founder positions are not sorted by chrom, then pos; binary would misalign")
}
ts("founder records: ", nrow(pos))

# --- catalogue SNP rows -----------------------------------------------------
sm <- fread(seedmix_csv, select = c("chrom", "pos", "class", "X0_0_0"))
sm[, chrom := sub("^Chr", "", as.character(chrom))]
sm[, pos := as.numeric(pos)]
sm[, sm_row := .I]
# keep exactly the loci 59 can put in the covariance: SNP, founder-polymorphic
sm_snp <- sm[class == "snp" & is.finite(X0_0_0) & X0_0_0 > 0 & X0_0_0 < 1]
if (!nrow(sm_snp)) stop("no founder-polymorphic SNP rows in ", seedmix_csv)
ts("catalogue SNP rows: ", nrow(sm_snp))

con <- file(bin_file, "rb")
on.exit(close(con), add = TRUE)

A_list <- list()
loci_list <- list()
win_list <- list()
offset <- 0L

for (ch in sort(unique(sm_snp$chrom))) {
  sm_ch <- sm_snp[chrom == ch]
  f_rec <- which(pos$chrom == ch)
  if (!length(f_rec)) {
    ts("chromosome ", ch, ": no founder records, skipped")
    next
  }
  f_pos <- pos$pos[f_rec]

  idx <- match(sm_ch$pos, f_pos)
  keep <- !is.na(idx)
  if (sum(keep) < 2L) {
    ts("chromosome ", ch, ": no founder-catalogue matches, skipped")
    next
  }
  sm_keep <- sm_ch[keep]
  f_idx <- f_rec[idx[keep]]
  ord <- order(sm_keep$pos)
  sm_keep <- sm_keep[ord]
  f_idx <- f_idx[ord]
  if (is.unsorted(sm_keep$pos)) stop("catalogue positions are not sorted on ", ch)

  start_f <- min(f_rec)
  end_f <- max(f_rec)
  n_f_chr <- end_f - start_f + 1L
  seek(con, where = (start_f - 1L) * bytes_per_record, origin = "start")
  raw <- readBin(con, "raw", n = n_f_chr * bytes_per_record)
  if (length(raw) != n_f_chr * bytes_per_record) stop("short read on chromosome ", ch)
  Hchr <- matrix(as.integer(raw), nrow = bytes_per_record, ncol = n_f_chr)
  rm(raw)
  H <- Hchr[, f_idx - start_f + 1L, drop = FALSE]
  rm(Hchr)
  invisible(gc())

  w <- bc2019_windows(rep(ch, nrow(sm_keep)), sm_keep$pos, win_size)
  w$loci[, window := window + offset]
  w$windows[, window := window + offset]

  ts("chromosome ", ch, ": ", nrow(sm_keep), " matched SNPs, ",
     nrow(w$windows), " windows")

  for (k in seq_len(nrow(w$windows))) {
    gw <- w$windows$window[k]
    local <- w$windows$win_local[k]
    sel <- which(w$loci$window == gw)
    if (length(sel) < 2L) next

    A <- bc2019_A_window(H[, sel, drop = FALSE],
                         sm_keep$pos[sel],
                         d_max = d_max)
    if (is.null(A)) next

    A[, `:=`(window = gw, chrom = ch,
             start_sm_row = min(sm_keep$sm_row[sel]),
             end_sm_row = max(sm_keep$sm_row[sel]))]
    A_list[[length(A_list) + 1L]] <- A

    loci_list[[length(loci_list) + 1L]] <- data.table(
      window = gw, sm_row = sm_keep$sm_row[sel],
      chrom = ch, pos = sm_keep$pos[sel])

    win_list[[length(win_list) + 1L]] <- data.table(
      window = gw, chrom = ch,
      start_sm_row = min(sm_keep$sm_row[sel]),
      end_sm_row = max(sm_keep$sm_row[sel]),
      start_pos = min(sm_keep$pos[sel]),
      end_pos = max(sm_keep$pos[sel]),
      n_loci = length(sel))
  }

  offset <- max(w$windows$window)
  rm(H)
  invisible(gc())
}

if (!length(A_list)) stop("no windows produced; check the founder/catalogue intersection")

A_tab <- rbindlist(A_list, fill = TRUE)
loci_tab <- rbindlist(loci_list)
win_tab <- rbindlist(win_list)

fwrite(A_tab, file.path(out_dir, "bc2019_A_d.csv"))
fwrite(loci_tab, file.path(out_dir, "bc2019_loci.csv"))
fwrite(win_tab, file.path(out_dir, "bc2019_windows.csv"))

cat("\nwindows:", nrow(win_tab), " loci:", nrow(loci_tab), "\n")
cat("A(d) medians by d:\n")
print(A_tab[, .(median_A = median(A_d, na.rm = TRUE),
                median_floor = median(A_floor, na.rm = TRUE)),
            by = d][order(d)])
ts("wrote ", out_dir, " elapsed ", round((proc.time() - t0)["elapsed"] / 60, 1), " min")
