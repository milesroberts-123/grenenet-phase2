#!/usr/bin/env Rscript

# Assemble the per-site PLINK-s Va/Ne tables into one frame.
#
# The array stamps Sys.Date() when each task starts, so the 30 sites are spread over
# several results/<date>/ folders and some sites appear twice (an old failed run and
# the fixed rerun). For each site keep the file with the newest mtime, then bind.
#
# Only base_to_first rows are carried forward by default: the gen t -> t+1 rows carry
# the over-aggressive correction documented in docs/vw_negative_va.md.

suppressPackageStartupMessages(library(data.table))

args <- commandArgs(trailingOnly = TRUE)
root <- args[1]
out_csv <- args[2]
copy_dir <- args[3]

files <- Sys.glob(file.path(root, "results", "2026-12-*", "vw_plinks_site*.csv"))
if (!length(files)) stop("no per-site files found")
site_of <- as.integer(sub(".*vw_plinks_site([0-9]+)\\.csv$", "\\1", files))
dt <- data.table(file = files, site = site_of, mtime = file.mtime(files))
newest <- dt[order(-mtime)][, .SD[1L], by = site][order(site)]
cat("sites found:", nrow(newest), " of files:", length(files), "\n")

res <- rbindlist(lapply(newest$file, fread), fill = TRUE)
cat("rows total:", nrow(res), "\n")
print(res[, .N, by = .(window)])

dir.create(dirname(out_csv), showWarnings = FALSE, recursive = TRUE)
fwrite(res, out_csv)
cat("wrote", out_csv, "\n")

# a single folder holding one file per site, for the notebook's directory resolver
if (nzchar(copy_dir)) {
  dir.create(copy_dir, showWarnings = FALSE, recursive = TRUE)
  for (i in seq_len(nrow(newest))) {
    file.copy(newest$file[i], file.path(copy_dir, basename(newest$file[i])), overwrite = TRUE)
  }
  cat("copied", nrow(newest), "files to", copy_dir, "\n")
}

keep <- res[window == "base_to_first" & is.finite(Va)]
cat("\nbase_to_first rows:", nrow(keep), " sites:", uniqueN(keep$site), "\n")
cat("Va: median", signif(median(keep$Va), 4), " range", signif(range(keep$Va), 4), "\n")
cat("Ne: median", signif(median(keep$Ne, na.rm = TRUE), 4), "\n")
