#!/usr/bin/env Rscript

# Site means of the Vw estimate against mean annual temperature, with the standard
# error that the repeated 10k panels provide.
#
# Uses the per-draw table from 53_vw_draws_all_sites.R: each site has n draws of 10,000
# loci, so the site mean has SE = sd/sqrt(n). Sites whose interval crosses zero are drawn
# with an open symbol rather than dropped -- their mean is still the estimate.
#
# Usage: Rscript 54_plot_vw_draws.R <draws.csv> <out_dir> [bio1_csv]

suppressPackageStartupMessages({
  library(data.table); library(dplyr); library(ggplot2); library(scico)
})

args <- commandArgs(trailingOnly = TRUE)
draws_csv <- args[1]
out_dir <- args[2]
bio1_csv <- if (length(args) >= 3) args[3] else
  path.expand("~/moi_lab_projects/kMate/analysis/grenenet_selection/genes/dissection/results/cark_sv_site_traj.csv")

d <- fread(draws_csv)
d <- d[is.finite(Vw_est)]
cat("draws:", nrow(d), " sites:", uniqueN(d$site), "\n")

s <- d[, .(n = .N, mean = mean(Vw_est), sd = sd(Vw_est)), by = site]
s[, se := sd / sqrt(n)]
s[, resolved := abs(mean) > 2 * se]

bio <- fread(bio1_csv)
bio1 <- distinct(transmute(bio, site = as.integer(site), bio1 = as.numeric(bio1)))
m <- merge(s, bio1, by = "site")
if (!nrow(m)) stop("no sites matched the bio1 table")

rho <- suppressWarnings(cor.test(m$bio1, m$mean, method = "spearman"))
fit <- lm(mean ~ bio1, data = m)
cat(sprintf("n = %d   rho = %+.3f  p = %.4f\n", nrow(m), rho$estimate, rho$p.value))
cat(sprintf("mean Vw: median %.3f   range %.3f to %.3f   resolved: %d of %d\n",
            median(m$mean), min(m$mean), max(m$mean), sum(m$resolved), nrow(m)))

p <- ggplot(m, aes(bio1, mean, colour = bio1)) +
  geom_hline(yintercept = 0, linetype = "dashed", colour = "grey60") +
  geom_errorbar(aes(ymin = mean - se, ymax = mean + se), width = 0, colour = "grey40") +
  geom_point(aes(shape = resolved), size = 2.8, fill = NA) +
  geom_smooth(method = "lm", formula = y ~ x, colour = "black", fill = "grey70", alpha = 0.35) +
  scale_shape_manual(values = c(`FALSE` = 1, `TRUE` = 16), guide = "none") +
  scale_colour_scico(palette = "berlin", guide = "none") +
  labs(x = "Mean annual temperature (°C)",
       y = expression(V[w]),
       title = sprintf("n = %d, rho = %.2f, p = %.3f", nrow(m), rho$estimate, rho$p.value)) +
  # same global theme as the notebook (03_linked_selection.Rmd): 16 pt Helvetica,
  # all text black, title centred, no minor gridlines
  theme_minimal() +
  theme(text = element_text(size = 16, family = "Helvetica", colour = "black"),
        axis.text = element_text(colour = "black"),
        plot.title = element_text(hjust = 0.5),
        panel.grid.minor = element_blank())

dir.create(out_dir, showWarnings = FALSE, recursive = TRUE)
ggsave(file.path(out_dir, "vw_draws_mean_bio1.png"), p, width = 7, height = 5.5, dpi = 150)
ggsave(file.path(out_dir, "vw_draws_mean_bio1.pdf"), p, width = 7, height = 5.5, device = cairo_pdf)
fwrite(m[order(site), .(site, n, mean, sd, se, resolved, bio1)],
       file.path(out_dir, "vw_draws_site_means.csv"))
cat("wrote", file.path(out_dir, "vw_draws_mean_bio1.png"), "\n")
