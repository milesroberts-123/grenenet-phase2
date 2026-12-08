#!/usr/bin/env Rscript

# Vw against the Buffalo & Coop estimate on the same loci.
#
# Both estimators see the same 10,000-locus panel per site, so any difference between
# them is the estimator, not the data. Vw comes from the five-draw table (mean +/- SE
# across panels); Va_bc comes from the pilot bundle, which computed it on the identical
# loci.
#
# Produces three figures:
#   vw_vs_vabc_scatter  rank agreement and the median ratio
#   vw_vabc_ratio       distribution of Va_bc / Vw on a log scale
#   vw_and_vabc_bio1    both estimates against mean annual temperature
#
# Usage: Rscript 55_plot_vw_vs_bc.R <vw_draws.csv> <vw_fits_all_sites.csv> <out_dir>

suppressPackageStartupMessages({
  library(data.table); library(dplyr); library(ggplot2); library(scico); library(patchwork)
})

args <- commandArgs(trailingOnly = TRUE)
draws_csv <- args[1]; fits_csv <- args[2]; out_dir <- args[3]

THEME <- theme_minimal() +
  theme(text = element_text(size = 16, family = "Helvetica", colour = "black"),
        axis.text = element_text(colour = "black"),
        plot.title = element_text(hjust = 0.5),
        strip.text = element_text(colour = "black"),
        panel.grid.minor = element_blank())

d <- fread(draws_csv)[is.finite(Vw_est)]
w <- d[, .(n = .N, Vw = mean(Vw_est), sd = sd(Vw_est)), by = site][, se := sd / sqrt(n)]
bc <- fread(fits_csv)[, .(site, Va_bc, Ne_bc, palpha, bio1)]

# keep every site with finite estimates: the two near-zero Vw sites are the cold end of
# the gradient, and dropping them for the sake of a ratio truncates the correlation
m <- merge(w, bc, by = "site")[is.finite(Va_bc) & is.finite(Vw)]
mr <- m[Vw > 0 & Va_bc > 0]          # ratio only where both are positive
mr[, ratio := Va_bc / Vw]
cat(sprintf("sites: %d (ratio from %d)   median ratio %.1f   range %.1f to %.0f\n",
            nrow(m), nrow(mr), median(mr$ratio), min(mr$ratio), max(mr$ratio)))

rho <- cor.test(m$Va_bc, m$Vw, method = "spearman")
cat(sprintf("spearman rho = %+.3f  p = %.2e\n", rho$estimate, rho$p.value))

dir.create(out_dir, showWarnings = FALSE, recursive = TRUE)

# --- scatter ---------------------------------------------------------------
p1 <- ggplot(m, aes(Va_bc, Vw, colour = bio1)) +
  geom_errorbar(aes(ymin = Vw - se, ymax = Vw + se), width = 0, colour = "grey40") +
  geom_point(size = 2.8) +
  geom_smooth(method = "lm", formula = y ~ x, colour = "black", fill = "grey70", alpha = 0.3) +
  scale_colour_scico(palette = "berlin", guide = "none") +
  annotate("text", x = Inf, y = Inf, hjust = 1.05, vjust = 1.8, size = 4.6,
           label = sprintf("median ratio %.0fx", median(mr$ratio))) +
  labs(x = expression(V[a]~"(Buffalo & Coop)"), y = expression(V[w]~"(mixed model)"),
       title = sprintf("n = %d, rho = %.2f, p = %.1e", nrow(m), rho$estimate, rho$p.value)) +
  THEME
ggsave(file.path(out_dir, "vw_vs_vabc_scatter.png"), p1, width = 7, height = 5.5, dpi = 150)
ggsave(file.path(out_dir, "vw_vs_vabc_scatter.pdf"), p1, width = 7, height = 5.5, device = cairo_pdf)

# --- ratio -----------------------------------------------------------------
p2 <- ggplot(mr, aes(ratio)) +
  geom_histogram(fill = "grey35", colour = "white", bins = 15) +
  geom_vline(xintercept = median(mr$ratio), linetype = "dashed") +
  scale_x_log10() +
  labs(x = expression(V[a]~"/"~V[w]), y = "Sites",
       title = sprintf("median %.0fx, range %.0f-%.0f", median(mr$ratio), min(mr$ratio), max(mr$ratio))) +
  THEME
ggsave(file.path(out_dir, "vw_vabc_ratio.png"), p2, width = 7, height = 5.5, dpi = 150)
ggsave(file.path(out_dir, "vw_vabc_ratio.pdf"), p2, width = 7, height = 5.5, device = cairo_pdf)

# --- both against temperature ---------------------------------------------
long <- rbind(
  data.table(site = m$site, bio1 = m$bio1, estimate = "Vw", value = m$Vw),
  data.table(site = m$site, bio1 = m$bio1, estimate = "Va (B&C)", value = m$Va_bc))
long[, estimate := factor(estimate, levels = c("Vw", "Va (B&C)"))]
lab <- long[, .(label = sprintf("rho = %+.2f, p = %.3f",
                                cor.test(bio1, value, method = "spearman")$estimate,
                                cor.test(bio1, value, method = "spearman")$p.value)),
             by = estimate]
p3 <- ggplot(long, aes(bio1, value, colour = bio1)) +
  geom_point(size = 2.4) +
  geom_smooth(method = "lm", formula = y ~ x, colour = "black", fill = "grey70", alpha = 0.3) +
  geom_text(data = lab, aes(label = label), x = -Inf, y = Inf, hjust = -0.06, vjust = 1.6,
            inherit.aes = FALSE, size = 4.6) +
  facet_wrap(~ estimate, scales = "free_y") +
  scale_colour_scico(palette = "berlin", guide = "none") +
  labs(x = "Mean annual temperature (°C)", y = "Estimate") +
  THEME
ggsave(file.path(out_dir, "vw_and_vabc_bio1.png"), p3, width = 10, height = 5, dpi = 150)
ggsave(file.path(out_dir, "vw_and_vabc_bio1.pdf"), p3, width = 10, height = 5, device = cairo_pdf)

fwrite(m[order(site), .(site, Vw, se, Va_bc, ratio = Va_bc / Vw, palpha, bio1)],
       file.path(out_dir, "vw_vs_vabc_table.csv"))
cat("wrote figures to", out_dir, "\n")
