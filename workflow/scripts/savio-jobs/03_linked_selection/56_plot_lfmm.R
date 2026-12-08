#!/usr/bin/env Rscript

# Plots for the LFMM genome scans of climate (bio1) on non-SNP variants.
#
# The per-generation fits (K = 5, lambda ~ 1) are the calibrated result and come out as
# a null: the tail of the p-value distribution matches its uniform expectation and no
# record survives BH. The pooled-endpoint fit is included only to show that it failed
# calibration -- its lambda never approaches 1 at any K, so its p-values are not usable.
#
# Usage: Rscript 56_plot_lfmm.R <lfmm_dir> <out_dir>
#   lfmm_dir must contain lfmm_nonsnp_gen1..5.csv, lfmm_lambda.csv and
#   lfmm_endpoint_ksweep_min1.csv

suppressPackageStartupMessages({
  library(data.table); library(dplyr); library(ggplot2); library(patchwork)
})

args <- commandArgs(trailingOnly = TRUE)
lfdir <- args[1]; out_dir <- args[2]

THEME <- theme_minimal() +
  theme(text = element_text(size = 16, family = "Helvetica", colour = "black"),
        axis.text = element_text(colour = "black"),
        plot.title = element_text(hjust = 0.5),
        strip.text = element_text(colour = "black"),
        panel.grid.minor = element_blank())

dir.create(out_dir, showWarnings = FALSE, recursive = TRUE)

# --- QQ, thinned to 5,000 ranks per generation ------------------------------
qq <- rbindlist(lapply(1:5, function(g) {
  p <- fread(file.path(lfdir, sprintf("lfmm_nonsnp_gen%d.csv", g)), select = "pval")$pval
  p <- sort(p[is.finite(p)])
  n <- length(p)
  keep <- unique(round(seq(1, n, length.out = 5000)))
  data.table(generation = g,
             expected = -log10(ppoints(n)[keep]),
             observed = -log10(p[keep]))
}))
qq[, generation := factor(generation, labels = paste("generation", 1:5))]

p_qq <- ggplot(qq, aes(expected, observed)) +
  geom_abline(slope = 1, intercept = 0, linetype = "dashed", colour = "grey55") +
  geom_line(colour = "grey20", linewidth = 0.7) +
  facet_wrap(~ generation) +
  labs(x = expression("expected "*-log[10]*italic(p)), y = expression("observed "*-log[10]*italic(p))) +
  THEME

ggsave(file.path(out_dir, "lfmm_qq.png"), p_qq, width = 10, height = 7, dpi = 150)
ggsave(file.path(out_dir, "lfmm_qq.pdf"), p_qq, width = 10, height = 7, device = cairo_pdf)

# --- p-value histograms -----------------------------------------------------
h <- rbindlist(lapply(1:5, function(g) {
  p <- fread(file.path(lfdir, sprintf("lfmm_nonsnp_gen%d.csv", g)), select = "pval")$pval
  p <- p[is.finite(p) & p >= 0 & p <= 1]
  br <- cut(p, breaks = seq(0, 1, 0.05), include.lowest = TRUE)
  data.table(generation = g, bin_mid = seq(0.025, 0.975, 0.05),
             n = as.numeric(table(br)), expected = length(p) * 0.05)
}))
h[, generation := factor(generation, labels = paste("generation", 1:5))]

p_hist <- ggplot(h, aes(bin_mid, n)) +
  geom_col(fill = "grey45", width = 0.045) +
  geom_hline(aes(yintercept = expected), linetype = "dashed", colour = "firebrick") +
  facet_wrap(~ generation, scales = "free_y") +
  labs(x = expression(italic(p)), y = "Variants") +
  THEME

ggsave(file.path(out_dir, "lfmm_p_hist.png"), p_hist, width = 10, height = 7, dpi = 150)
ggsave(file.path(out_dir, "lfmm_p_hist.pdf"), p_hist, width = 10, height = 7, device = cairo_pdf)

# --- calibration summary ----------------------------------------------------
lam <- fread(file.path(lfdir, "lfmm_lambda.csv"))
lam[, generation := as.integer(generation)]
tail <- melt(lam[, .(generation, `p < 1e-5` = n_p_lt_1e5, `p < 1e-3` = n_p_lt_1e3)],
             id.vars = "generation", variable.name = "threshold", value.name = "observed")
tail <- merge(tail,
              lam[, .(generation, `p < 1e-5` = expected_1e5, `p < 1e-3` = expected_1e3)] |>
                melt(id.vars = "generation", variable.name = "threshold", value.name = "expected"),
              by = c("generation", "threshold"))

p_lam <- ggplot(lam, aes(generation, lambda)) +
  annotate("rect", xmin = -Inf, xmax = Inf, ymin = 0.95, ymax = 1.05, fill = "grey85") +
  geom_hline(yintercept = 1, linetype = "dashed", colour = "grey40") +
  geom_point(size = 2.8) + geom_line(colour = "grey30") +
  scale_x_continuous(breaks = 1:5) +
  labs(x = "Generation", y = expression(lambda)) +
  THEME

p_tail <- ggplot(tail[, ratio := observed / expected], aes(generation, ratio, shape = threshold)) +
  geom_hline(yintercept = 1, linetype = "dashed", colour = "grey40") +
  geom_point(size = 3) +
  scale_x_continuous(breaks = 1:5) +
  scale_shape_manual(values = c(1, 17), name = NULL) +
  labs(x = "Generation", y = "observed / expected") +
  THEME + theme(legend.position = "bottom")

p_cal <- p_lam | p_tail
ggsave(file.path(out_dir, "lfmm_calibration.png"), p_cal, width = 11, height = 5, dpi = 150)
ggsave(file.path(out_dir, "lfmm_calibration.pdf"), p_cal, width = 11, height = 5, device = cairo_pdf)

# --- pooled-endpoint failure ------------------------------------------------
ks <- fread(file.path(lfdir, "lfmm_endpoint_ksweep_min1.csv"))
p_ks <- ggplot(ks, aes(K, lambda_bio1)) +
  annotate("rect", xmin = -Inf, xmax = Inf, ymin = 0.95, ymax = 1.05, fill = "grey85") +
  geom_hline(yintercept = 1, linetype = "dashed", colour = "grey40") +
  geom_point(size = 3) + geom_line(colour = "grey30") +
  labs(x = "K", y = expression(lambda),
       title = "pooled endpoint: lambda never reaches 1") +
  THEME

ggsave(file.path(out_dir, "lfmm_endpoint_lambda.png"), p_ks, width = 7, height = 5.5, dpi = 150)
ggsave(file.path(out_dir, "lfmm_endpoint_lambda.pdf"), p_ks, width = 7, height = 5.5, device = cairo_pdf)

cat("wrote LFMM figures to", out_dir, "\n")
cat(sprintf("lambda: %.3f to %.3f\n", min(lam$lambda), max(lam$lambda)))
cat(sprintf("endpoint lambda range: %.2f to %.2f\n", min(ks$lambda_bio1), max(ks$lambda_bio1)))
