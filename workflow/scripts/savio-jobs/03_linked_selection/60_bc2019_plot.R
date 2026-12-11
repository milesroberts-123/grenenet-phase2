#!/usr/bin/env Rscript
# 60_bc2019_plot.R -- Va and Ne from the B&C 2019 temporal estimator vs bio1.
#
# Reads the per-site files written by 59_bc2019_temporal.R and the window
# bootstrap files written by 59c_bc2019_boot.R, joins the WorldClim bio1 values
# used elsewhere in the project, and writes a two-panel figure (Va and Ne).
#
# Usage (from the repository root):
#   Rscript workflow/scripts/savio-jobs/03_linked_selection/60_bc2019_plot.R \
#     [bc2019_dir] [worldclim_csv] [out_dir]

suppressPackageStartupMessages({
  library(data.table)
  library(ggplot2)
  library(patchwork)
  library(MASS)
})

args <- commandArgs(trailingOnly = TRUE)

find_bc_dir <- function() {
  d <- list.dirs("results", recursive = TRUE, full.names = TRUE)
  d <- d[grepl("/bc2019$", d)]
  if (!length(d)) stop("no results/*/bc2019 directory; run 59 first")
  d[which.max(file.mtime(d))]
}

bc_dir <- if (length(args) >= 1L) args[[1]] else find_bc_dir()
clim_csv <- if (length(args) >= 2L) args[[2]] else "resources/manuscript/worldclim_sitesdata.csv"
out_dir <- if (length(args) >= 3L) args[[3]] else file.path("results", "by-date", format(Sys.Date(), "%Y-%m-%d"))
dir.create(out_dir, showWarnings = FALSE, recursive = TRUE)

site_files <- list.files(bc_dir, pattern = "^bc2019_site[0-9]+\\.csv$", full.names = TRUE)
if (!length(site_files)) stop("no bc2019_site*.csv in ", bc_dir)
site <- rbindlist(lapply(site_files, fread), fill = TRUE)

boot_files <- list.files(bc_dir, pattern = "^bc2019_boot_site[0-9]+\\.csv$", full.names = TRUE)
boot <- if (length(boot_files)) rbindlist(lapply(boot_files, fread), fill = TRUE) else NULL

clim <- fread(clim_csv, select = c("site", "bio1"))
clim[, site := as.integer(site)]

safe_min <- function(x) if (all(is.na(x))) NA_real_ else min(x, na.rm = TRUE)
safe_max <- function(x) if (all(is.na(x))) NA_real_ else max(x, na.rm = TRUE)
safe_mean <- function(x) if (all(is.na(x))) NA_real_ else mean(x, na.rm = TRUE)

site_plot <- merge(site, clim, by = "site")
site_plot_va <- site_plot[is.finite(Va_elapsed)]
site_plot_ne <- site_plot[is.finite(Ne_elapsed)]

site_sum <- site[is.finite(Va_elapsed), .(
  n_plots_va = .N,
  Va = mean(Va_elapsed),
  Va_median = median(Va_elapsed),
  frac_pos = mean(Va_elapsed > 0)
), by = site]

site_ne <- site[is.finite(Ne_elapsed), .(
  n_plots_ne = .N,
  Ne = mean(Ne_elapsed),
  Ne_median = median(Ne_elapsed)
), by = site]

d_va <- merge(site_sum, clim, by = "site")
d_ne <- merge(site_ne, clim, by = "site")

if (!is.null(boot)) {
  boot_el <- boot[variant == "elapsed"]
  boot_sum <- boot_el[, .(
    Va_med = safe_mean(Va_med), Va_lo = safe_min(Va_lo), Va_hi = safe_max(Va_hi),
    Ne_med = safe_mean(Ne_med), Ne_lo = safe_min(Ne_lo), Ne_hi = safe_max(Ne_hi)
  ), by = site]
  d_va <- merge(d_va, boot_sum[, .(site, Va_med, Va_lo, Va_hi)], by = "site", all.x = TRUE)
  d_ne <- merge(d_ne, boot_sum[, .(site, Ne_med, Ne_lo, Ne_hi)], by = "site", all.x = TRUE)
} else {
  d_va[, `:=`(Va_med = NA_real_, Va_lo = NA_real_, Va_hi = NA_real_)]
  d_ne[, `:=`(Ne_med = NA_real_, Ne_lo = NA_real_, Ne_hi = NA_real_)]
}

spearman <- function(d, y) {
  ok <- is.finite(d$bio1) & is.finite(d[[y]])
  if (sum(ok) < 3L) return(list(rho = NA_real_, p = NA_real_, n = sum(ok)))
  ct <- suppressWarnings(cor.test(d$bio1[ok], d[[y]][ok], method = "spearman", exact = FALSE))
  list(rho = unname(ct$estimate), p = ct$p.value, n = sum(ok))
}
sp_va <- spearman(d_va, "Va")
sp_ne <- spearman(d_ne, "Ne")

sub_va <- sprintf("Spearman rho = %.2f, p = %.3f; %d sites", sp_va$rho, sp_va$p, sp_va$n)
sub_ne <- sprintf("Spearman rho = %.2f, p = %.3f; %d sites", sp_ne$rho, sp_ne$p, sp_ne$n)

p_va <- ggplot() +
  geom_hline(yintercept = 0, linetype = 2, colour = "grey55") +
  geom_point(data = site_plot_va, aes(bio1, Va_elapsed),
             colour = "grey35", alpha = 0.18, size = 1.2) +
  geom_errorbar(data = d_va, aes(bio1, ymin = Va_lo, ymax = Va_hi),
                width = 0, alpha = 0.35, colour = "#2c7fb8") +
  geom_point(data = d_va, aes(bio1, Va), colour = "#2c7fb8", size = 2.6) +
  geom_smooth(data = d_va, aes(bio1, Va), method = "rlm", formula = y ~ x,
              se = FALSE, colour = "firebrick", linewidth = 1) +
  labs(x = "Mean annual temperature (bio1, °C)",
       y = expression(V[a]~"(B&C 2019, |t-s|)"),
       title = "A. Additive genetic variance",
       subtitle = sub_va) +
  theme_minimal(base_size = 14) +
  theme(panel.grid.minor = element_blank(),
        plot.title = element_text(face = "bold"),
        plot.subtitle = element_text(size = 10, colour = "grey30"))

p_ne <- ggplot() +
  geom_point(data = site_plot_ne, aes(bio1, Ne_elapsed),
             colour = "grey35", alpha = 0.18, size = 1.2) +
  geom_errorbar(data = d_ne, aes(bio1, ymin = Ne_lo, ymax = Ne_hi),
                width = 0, alpha = 0.35, colour = "#2c7fb8") +
  geom_point(data = d_ne, aes(bio1, Ne), colour = "#2c7fb8", size = 2.6) +
  geom_smooth(data = d_ne, aes(bio1, Ne), method = "rlm", formula = y ~ x,
              se = FALSE, colour = "firebrick", linewidth = 1) +
  scale_y_log10() +
  labs(x = "Mean annual temperature (bio1, °C)",
       y = expression(N[e]~"(B&C 2019, |t-s|)"),
       title = "B. Effective population size",
       subtitle = sub_ne) +
  theme_minimal(base_size = 14) +
  theme(panel.grid.minor = element_blank(),
        plot.title = element_text(face = "bold"),
        plot.subtitle = element_text(size = 10, colour = "grey30"))

p <- (p_va / p_ne) +
  plot_annotation(
    title = "B&C 2019 temporal estimates vs mean annual temperature",
    subtitle = "Point = site mean; bar = range of per-plot 95% window-bootstrap intervals; line = robust (MM) fit",
    caption = sprintf("bc2019_dir: %s", bc_dir),
    theme = theme(plot.title = element_text(face = "bold", size = 16))
  )

pdf_file <- file.path(out_dir, "bc2019_va_ne_vs_bio1.pdf")
png_file <- file.path(out_dir, "bc2019_va_ne_vs_bio1.png")
ggsave(pdf_file, p, width = 10, height = 8, device = cairo_pdf)
ggsave(png_file, p, width = 10, height = 8, dpi = 300)

cat("bc2019_dir:", bc_dir, "\n")
cat("Va sites:", nrow(d_va), " Ne sites:", nrow(d_ne), "\n")
cat("wrote:", pdf_file, "\n")
cat("wrote:", png_file, "\n")
print(d_va[order(bio1), .(site, bio1, Va, Va_lo, Va_hi, n_plots_va)])
print(d_ne[order(bio1), .(site, bio1, Ne, Ne_lo, Ne_hi, n_plots_ne)])
