#!/usr/bin/env Rscript

# Does the endpoint builder pick one pool per plot, and does the two-column model
# recover a planted bio1 effect at constant exposure?
#
# Fixture: 3 sites x 3 plots, 5 generations, unequal sampling (some plots stop
# early), 240 records of which 160 are non-SNP, and a planted bio1 effect plus a
# planted exposure effect that are deliberately confounded at the row level --
# the point of putting ngen in the model is that bio1 survives while ngen does not
# absorb it.
#
# Needs lfmm, so run it where lfmm is installed (Savio).
# Run: Rscript lfmm_validate_endpoint.R

suppressPackageStartupMessages({library(data.table); library(lfmm)})

here <- dirname(normalizePath(sub("^--file=", "", grep("^--file=", commandArgs(FALSE), value = TRUE))))
set.seed(31)

# 6 sites x 4 plots, so there is enough replication for K latent factors to be
# estimated without eating the signal
sites <- 1:6
bio1_site <- c(8, 11, 14, 17, 20, 23)
plots <- 1:4
gens <- 1:5
# plot ends early in some site x plot combinations, to exercise "each plot's own last"
end_at <- c(2, 3, 4, 5)       # plot 1 stops at gen 2, plot 2 at 3, plot 3 at 4, plot 4 at 5

pool_names <- character(); pool_gen <- integer(); pool_site <- integer()
for (s in sites) for (p in plots) for (g in seq_len(end_at[p])) {
  pool_names <- c(pool_names, sprintf("%d_%d_%d", s, g, p))
  pool_gen <- c(pool_gen, g); pool_site <- c(pool_site, s)
}

n_rec <- 240L; n_snp <- 80L
cls <- c(rep("snp", n_snp), rep("smallindel", n_rec - n_snp))
p0 <- runif(n_rec, 0.2, 0.8)

# planted effects: records 81-90 move with bio1 only, records 91-100 with exposure
# only, everything else is noise. The bio1 effect is constant across generations, so
# a model that ignores exposure still sees it; the exposure-only records are the
# control that the bio1 column must not flag
b  <- bio1_site[match(pool_site, sites)]
ng <- pool_gen
z_b <- (b - mean(b)) / sd(b)

signal <- matrix(0, length(ng), n_rec)
signal[, 81:90]  <- 0.15 * z_b                # bio1 effect, no exposure dependence
signal[, 91:100] <- 0.02 * ng                # exposure effect, no bio1 dependence

af <- p0_m <- matrix(p0, nrow = length(ng), ncol = n_rec, byrow = TRUE)
af <- af + signal + matrix(rnorm(length(ng) * n_rec, 0, 0.01), length(ng), n_rec)
af <- pmin(pmax(af, 0.001), 0.999)

# trays are records x pools, so transpose the pools x records fixture
trays <- as.data.table(t(af)); setnames(trays, pool_names)
seedmix <- data.table(chrom = "Chr3", pos = seq_len(n_rec), class = cls, X0_0_0 = p0)
climate <- data.table(site = rep(sites, each = 5), year = rep(2018:2022, length(sites)),
                      bio1 = rep(bio1_site, each = 5))

dir <- file.path(tempdir(), "lfmm_endpoint_fixture")
unlink(dir, recursive = TRUE); dir.create(dir, recursive = TRUE)
trays_csv <- file.path(dir, "trays.csv"); seedmix_csv <- file.path(dir, "seedmix.csv")
climate_rda <- file.path(dir, "climate.rda"); out_dir <- file.path(dir, "out")
work <- file.path(dir, "work"); dir.create(work, recursive = TRUE); dir.create(out_dir)
fwrite(trays, trays_csv); fwrite(seedmix, seedmix_csv)
climate_sites_yearly <- climate; save(climate_sites_yearly, file = climate_rda)

script <- file.path(here, "40_lfmm_endpoint.R")
st <- system2(file.path(R.home("bin"), "Rscript"),
              c("--no-save", script, trays_csv, seedmix_csv, climate_rda, out_dir,
                work, "1", "3"), stdout = TRUE, stderr = TRUE)
cat(paste(tail(st, 12), collapse = "\n"), "\n")

res <- fread(file.path(out_dir, "lfmm_endpoint_min1.csv"))
plots_tab <- fread(file.path(out_dir, "lfmm_endpoint_plots_min1.csv"))

# 24 plots, one row each, ending at generations 2, 3, 4 and 5 (six of each)
stopifnot(nrow(plots_tab) == 24L,
          identical(sort(unique(plots_tab$endpoint_gen)), c(2L, 3L, 4L, 5L)),
          all(table(plots_tab$endpoint_gen) == 6L))

# 160 non-SNP records survive the class filter and the MAF filter
stopifnot(nrow(res) == n_rec - n_snp)

# the planted bio1 records must be found, and the exposure-only records must not.
# res holds NON-SNP records only, so original records 81-100 are rows 1-20 here
sig_b <- res$pval_bio1[1:10]
sig_n <- res$pval_bio1[11:20]
cat(sprintf("planted bio1 records: p < 1e-6 in %d/10\n", sum(sig_b < 1e-6)))
cat(sprintf("exposure-only records: p < 1e-3 in %d/10\n", sum(sig_n < 1e-3)))

stopifnot(sum(sig_b < 1e-6) >= 8L,
          sum(sig_n < 1e-3) <= 1L,
          is.finite(unique(res$lambda_bio1)))

cat("\nendpoint design and two-column fit behave as intended\nLFMM_ENDPOINT_OK\n")
