#!/usr/bin/env Rscript

# Vw against the Buffalo & Coop estimate, in two forms.
#
# (a) genome-wide B&C. Va from 42_vw_site_va_plink_s.R: every biallelic locus,
#     standardised by the PLINK LD scalar s (0.0278 from the rebuilt 5.7e9-pair
#     table). This is the best available B&C estimate per site, but it does not see
#     the same loci as Vw.
# (b) same-locus B&C. Va_bc from the pilot bundle, computed on the identical 10,000
#     loci Vw was fitted to. Any difference here is the estimator alone.
#
# Vw is the mean over five independent 10k panels, with the between-panel SE.
#
# Produces:
#   vw_vs_vabc_scatter   two panels, (a) genome-wide and (b) same loci
#   vw_vabc_ratio        Va_bc / Vw on a log scale, one row per comparison
#   vw_and_vabc_bio1     both estimates against mean annual temperature
#
# Usage: Rscript 55_plot_vw_vs_bc.R <vw_draws.csv> <bc_genomewide_dir> <pilot_fits.csv> <out_dir>

suppressPackageStartupMessages({
  library(data.table); library(dplyr); library(ggplot2); library(scico); library(patchwork)
})

args <- commandArgs(trailingOnly = TRUE)
draws_csv <- args[1]; bc_dir <- args[2]; fits_csv <- args[3]; out_dir <- args[4]

THEME <- theme_minimal() +
  theme(text = element_text(size = 16, family = "Helvetica", colour = "black"),
        axis.text = element_text(colour = "black"),
        plot.title = element_text(hjust = 0.5),
        strip.text = element_text(colour = "black"),
        panel.grid.minor = element_blank())

d <- fread(draws_csv)[is.finite(Vw_est)]
w <- d[, .(n = .N, Vw = mean(Vw_est), sd = sd(Vw_est)), by = site][, se := sd / sqrt(n)]

# (a) genome-wide B&C, base -> first generation
files <- list.files(bc_dir, pattern = "^vw_plinks_site[0-9]+\\.csv$", full.names = TRUE)
bc <- rbindlist(lapply(files, fread))[window == "base_to_first" &
                                         is.finite(Va)][, .(site = as.integer(site), Va_bc = Va)]
cat("genome-wide B&C:", nrow(bc), "sites, s =", signif(unique(rbindlist(lapply(files, fread))$s), 4), "\n")

# (b) same-locus B&C from the pilot
pilot <- fread(fits_csv)[, .(site = as.integer(site), Va_bc_same = Va_bc, bio1)]

clim <- pilot[, .(site, bio1)]
m <- merge(merge(w, bc, by = "site"), pilot[, .(site, Va_bc_same)], by = "site")
m <- merge(m, clim, by = "site")
m <- m[is.finite(Vw)]

summarise_arm <- function(col, label) {
  x <- m[is.finite(get(col)) & is.finite(Vw)]
  ct <- cor.test(x$Vw, x[[col]], method = "spearman")
  xr <- x[get(col) > 0 & Vw > 0]
  rat <- xr[[col]] / xr$Vw
  data.table(arm = label, n = nrow(x), rho = ct$estimate, p = ct$p.value,
             median_ratio = median(rat), n_ratio = length(rat),
             lo = min(rat), hi = max(rat))
}
s1 <- summarise_arm("Va_bc", "genome-wide B&C")
s2 <- summarise_arm("Va_bc_same", "same-locus B&C")
print(rbind(s1, s2))

dir.create(out_dir, showWarnings = FALSE, recursive = TRUE)

# --- scatter, two panels ---------------------------------------------------
m_long <- rbind(
  m[, .(site, Va_bc, Vw, se, bio1, arm = "genome-wide B&C\n(PLINK s = 0.028)")],
  m[, .(site, Va_bc = Va_bc_same, Vw, se, bio1, arm = "same 10k loci\n(pilot panel)")])
m_long[, arm := factor(arm, levels = unique(arm))]
lab <- rbind(s1[, .(arm = "genome-wide B&C\n(PLINK s = 0.028)",
                    label = sprintf("n = %d, rho = %+.2f\nmedian ratio %.1fx", n, rho, median_ratio))],
             s2[, .(arm = "same 10k loci\n(pilot panel)",
                    label = sprintf("n = %d, rho = %+.2f\nmedian ratio %.0fx", n, rho, median_ratio))])

p1 <- ggplot(m_long[is.finite(Va_bc)], aes(Va_bc, Vw, colour = bio1)) +
  geom_errorbar(aes(ymin = Vw - se, ymax = Vw + se), width = 0, colour = "grey40") +
  geom_smooth(method = "lm", formula = y ~ x, colour = "black", fill = "grey70", alpha = 0.3) +
  geom_point(size = 2.4) +
  geom_text(data = lab, aes(label = label), x = Inf, y = Inf, hjust = 1.05, vjust = 1.25,
            inherit.aes = FALSE, size = 3.6) +
  facet_wrap(~ arm, scales = "free_x") +
  scale_colour_scico(palette = "berlin", guide = "none") +
  labs(x = expression(V[a]~"(Buffalo & Coop)"), y = expression(V[w]~"(mixed model)")) +
  THEME

ggsave(file.path(out_dir, "vw_vs_vabc_scatter.png"), p1, width = 11, height = 5.2, dpi = 150)
ggsave(file.path(out_dir, "vw_vs_vabc_scatter.pdf"), p1, width = 11, height = 5.2, device = cairo_pdf)

# --- ratio distribution ----------------------------------------------------
r <- m_long[is.finite(Va_bc) & Va_bc > 0 & Vw > 0]
r[, ratio := Va_bc / Vw]
p2 <- ggplot(r, aes(ratio, fill = arm)) +
  geom_histogram(bins = 18, colour = "white", alpha = 0.75, position = "identity") +
  geom_vline(xintercept = c(s1$median_ratio, s2$median_ratio), linetype = "dashed") +
  scale_x_log10() +
  scale_fill_manual(values = c("grey35", "firebrick"), name = NULL) +
  labs(x = expression(V[a] / V[w]), y = "Sites") +
  THEME + theme(legend.position = "bottom")
ggsave(file.path(out_dir, "vw_vabc_ratio.png"), p2, width = 7.5, height = 5.5, dpi = 150)
ggsave(file.path(out_dir, "vw_vabc_ratio.pdf"), p2, width = 7.5, height = 5.5, device = cairo_pdf)

# --- both against temperature ---------------------------------------------
bio_long <- rbind(m_long[, .(site, bio1, value = Va_bc, est = paste(arm, "(Va)"), se = NA_real_)],
                  m_long[, .(site, bio1, value = Vw, est = "Vw", se = se)])
bio_long <- bio_long[is.finite(value)]
bio_long[, est := factor(est, levels = c("Vw", "genome-wide B&C\n(PLINK s = 0.028) (Va)",
                                         "same 10k loci\n(pilot panel) (Va)"))]
bl <- bio_long[, { ct <- suppressWarnings(cor.test(bio1, value, method = "spearman"))
  .(label = sprintf("rho = %+.2f, p = %.3f", ct$estimate, ct$p.value)) }, by = est]
p3 <- ggplot(bio_long, aes(bio1, value)) +
  geom_smooth(method = "lm", formula = y ~ x, colour = "black", fill = "grey70", alpha = 0.3) +
  geom_point(aes(colour = bio1), size = 2.2) +
  geom_text(data = bl, aes(label = label), x = -Inf, y = Inf, hjust = -0.06, vjust = 1.6,
            inherit.aes = FALSE, size = 3.4) +
  facet_wrap(~ est, scales = "free_y", nrow = 1) +
  scale_colour_scico(palette = "berlin", guide = "none") +
  labs(x = expression("Mean annual temperature (" * degree * "C)"), y = "Estimate") +
  THEME
ggsave(file.path(out_dir, "vw_and_vabc_bio1.png"), p3, width = 13, height = 4.6, dpi = 150)
ggsave(file.path(out_dir, "vw_and_vabc_bio1.pdf"), p3, width = 13, height = 4.6, device = cairo_pdf)

fwrite(m[order(site), .(site, Vw, se, Va_bc, Va_bc_same, bio1)],
       file.path(out_dir, "vw_vs_vabc_table.csv"))
cat("wrote figures to", out_dir, "\n")
