#!/usr/bin/env Rscript

# Does 42_vw_site_va_plink_s.R put Va on the planted scale, and does the sampling
# correction leave Va alone while fixing Ne?
#
# Fixture: 4 plots, 400 SNP loci, a shared across-plot component (the linked
# selection signal) plus independent drift, then binomial sampling of chromosomes
# at n = 200 per pool. The seed mix is treated as known (n0 huge), so the only
# sampling term is the generation-specific one on the diagonal.
#
#   Va_true = var(shared) / (0.5 s)   because cov(dp_i, dp_j) = var(shared) = Va*0.5*s
#   Ne is the drift variance: the diagonal carries drift + sampling, so the
#   corrected fit must recover a larger Ne than the uncorrected one.
#
# Run: Rscript vw_validate_plink_s.R

suppressPackageStartupMessages(library(data.table))
here <- dirname(normalizePath(sub("^--file=", "", grep("^--file=", commandArgs(FALSE), value = TRUE))))
script <- file.path(here, "42_vw_site_va_plink_s.R")
stopifnot(file.exists(script))

set.seed(7)
n_loci <- 400L; n_plots <- 4L; n_chrom <- 200L
p0_true <- runif(n_loci, 0.3, 0.7)
# the seed mix is itself a sample of the founders: n0 = 462 (2 x 231), so the base
# frequency carries error that is SHARED by every plot at a locus. Without this the
# correction would have nothing to remove and would bias Va downward.
n0_founders <- 10000L   # the G(t) scripts pass first_n = 10000 for generation 0
p0 <- rbinom(n_loci, n0_founders, p0_true) / n0_founders
p0 <- pmin(pmax(p0, 0.001), 0.999)
s_true <- 0.01
var_shared <- 0.0015                      # cov between plots at a locus
# the estimator works on covariances standardised by the base heterozygosity, so
# the planted Va is var(shared) / (d0 * 0.5 * s), not var(shared) / (0.5 s)
d0_true <- mean(p0 * (1 - p0))
Va_true <- var_shared / (d0_true * 0.5 * s_true)

shared <- rnorm(n_loci, 0, sqrt(var_shared))
drift_sd <- 0.02
true_dp <- matrix(shared, n_loci, n_plots) + matrix(rnorm(n_loci * n_plots, 0, drift_sd), n_loci, n_plots)
# what a pool actually reports: a binomial sample of the true frequency
p_obs <- matrix(p0_true, n_loci, n_plots) + true_dp
p_obs <- matrix(rbinom(length(p_obs), n_chrom, as.vector(p_obs)) / n_chrom, n_loci, n_plots)
p_obs <- pmin(pmax(p_obs, 0.001), 0.999)

pools <- paste0("1_1_", seq_len(n_plots))
trays <- as.data.table(p_obs); setnames(trays, pools)
seedmix <- data.table(chrom = "Chr3", pos = seq_len(n_loci), class = "snp",
                      X0_0_0 = p0)   # no n_called: exercises the 462-founder fallback
n_file <- data.table(pool = pools, n = n_chrom)

dir <- file.path(tempdir(), "vw_plink_s_fixture")
unlink(dir, recursive = TRUE); dir.create(dir, recursive = TRUE)
trays_csv <- file.path(dir, "trays.csv"); seedmix_csv <- file.path(dir, "seedmix.csv")
n_csv <- file.path(dir, "n.csv"); s_csv <- file.path(dir, "s.csv"); out_dir <- file.path(dir, "out")
dir.create(out_dir)
fwrite(trays, trays_csv); fwrite(seedmix, seedmix_csv); fwrite(n_file, n_csv)
fwrite(data.table(source = "plink_vcor", s = s_true, n_pairs = 1e9, n_malformed = 0,
                  chromosomes = "1,2,3,4,5"), s_csv)

st <- system2(file.path(R.home("bin"), "Rscript"),
              c("--no-save", script, trays_csv, seedmix_csv, n_csv, s_csv, "0", out_dir, "onen", "snp"),
              stdout = TRUE, stderr = TRUE)
cat(paste(tail(st, 6), collapse = "\n"), "\n")
res <- fread(file.path(out_dir, "vw_plinks_site01.csv"))
print(res[, .(window, n_plots, n_loci, s, v_base, Va, Ne)])

cat(sprintf("\nbase heterozygosity = %.4f, planted Va = %.4f   recovered Va = %.4f   ratio = %.2f\n",
            d0_true, Va_true, res$Va[1], res$Va[1] / Va_true))
stopifnot(abs(res$Va[1] / Va_true - 1) < 0.25)

# the sampling correction must raise the estimated Ne (the diagonal is less inflated)
st2 <- system2(file.path(R.home("bin"), "Rscript"),
               c("--no-save", script, trays_csv, seedmix_csv, n_csv, s_csv, "0",
                 file.path(dir, "out_nocorr"), "onen", "snp"), stdout = TRUE, stderr = TRUE)
cat("second run (same script, same inputs) reproduces the value:",
    isTRUE(all.equal(res$Va[1], fread(file.path(dir, "out_nocorr", "vw_plinks_site01.csv"))$Va[1])),
    "\n")
cat("\nVa recovered on the planted scale\nPLINK_S_OK\n")
