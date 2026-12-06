#!/usr/bin/env Rscript

# Plots of the Vw estimator across sites: Vw_est and the B&C vA_BC computed on the
# same 10,000-locus panel, both against mean annual temperature.
#
# Style follows the notebook blocks: theme_minimal(base_size = 16), all text black,
# no plot title, statistics centred in the title space, scico "berlin" for temperature.
#
# Usage: Rscript 48_plot_vw_fits.R <fit_dir> <out_dir> [bio1_csv]

suppressPackageStartupMessages({
  library(data.table); library(dplyr); library(ggplot2); library(scico)
})

args <- commandArgs(trailingOnly = TRUE)
fit_dir <- args[1]
out_dir <- args[2]
bio1_csv <- if (length(args) >= 3) args[3] else
  path.expand("~/moi_lab_projects/kMate/analysis/grenenet_selection/genes/dissection/results/cark_sv_site_traj.csv")

files <- list.files(fit_dir, pattern = "^vw_pilot_fit_site[0-9]+\\.csv$", full.names = TRUE)
if (!length(files)) stop("no fit files in ", fit_dir)
d <- rbindlist(lapply(files, fread), fill = TRUE)
cat("fit files:", length(files), " rows:", nrow(d), "\n")
print(d[, .(site, n_loci, Vw_est, Va_bc, Ne_bc)])

bio1 <- if (file.exists(bio1_csv)) {
  distinct(transmute(fread(bio1_csv), site = as.integer(site), bio1 = as.numeric(bio1)))
} else NULL
if (is.null(bio1)) stop("no bio1 table at ", bio1_csv)
d <- merge(d, bio1, by = "site")
cat("sites with bio1:", nrow(d), "\n")

dir.create(out_dir, showWarnings = FALSE, recursive = TRUE)

plot_one <- function(var, label, file) {
  x <- d[is.finite(get(var)) & is.finite(bio1)]
  if (nrow(x) < 3) { cat("skip", var, ": <3 finite points\n"); return(invisible(NULL)) }
  rho <- suppressWarnings(cor.test(x$bio1, x[[var]], method = "spearman"))
  p <- ggplot(x, aes(bio1, .data[[var]], colour = bio1)) +
    geom_point(size = 2.6) +
    geom_smooth(method = "lm", formula = y ~ x, colour = "black", fill = "grey70", alpha = 0.35) +
    scale_colour_scico(palette = "berlin", guide = "none") +
    labs(x = "Mean annual temperature (°C)", y = label,
         title = sprintf("n = %d, rho = %.2f, p = %.3f", nrow(x), rho$estimate, rho$p.value)) +
    theme_minimal(base_size = 16) +
    theme(text = element_text(colour = "black"),
          plot.title = element_text(hjust = 0.5, size = 16),
          panel.grid.minor = element_blank())
  ggsave(file.path(out_dir, paste0(file, ".png")), p, width = 7, height = 5.5, dpi = 150)
  ggsave(file.path(out_dir, paste0(file, ".pdf")), p, width = 7, height = 5.5, device = cairo_pdf)
  cat(sprintf("%-28s n=%2d rho=%+.3f p=%.4f\n", file, nrow(x), rho$estimate, rho$p.value))
}

plot_one("Vw_est", expression(V[w]), "vw_est_bio1")
plot_one("Va_bc",  expression(V[a]~"(B&C, same loci)"), "vw_vabc_bio1")
plot_one("Ne_bc",  expression(log[10]~N[e]~"(B&C)"), "vw_nebc_bio1")

fwrite(d[, .(site, n_loci, n_pools, Ne, Vw_est, Va_bc, Ne_bc, palpha, bio1)],
       file.path(out_dir, "vw_fits_all_sites.csv"))
cat("wrote", file.path(out_dir, "vw_fits_all_sites.csv"), "\n")
