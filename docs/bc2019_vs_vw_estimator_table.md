# `Vw::est_Va_bc` vs Buffalo & Coop (2019)

**Short answer.** `Vw::est_Va_bc` is not the 2019 temporal estimator. It is an
among-replicate estimator: `Q()` returns an `n_rep × n_rep` covariance of allele
frequency changes across replicate populations at one generation interval,
`averageLD()` returns one scalar LD term repeated over replicate pairs, and the
regression is `q ~ a + b - 1` with `b` the replicate-pair diagonal. The 2019
paper's estimator is a temporal covariance estimator: `Q` is a `T × T`
covariance across loci, with `a = 0.5 * SSH_n(s)/SSH_n(t) * A(R,t,s)` and
`b = I(t=s)`.

## Side-by-side

| Feature | Buffalo & Coop 2019 (paper) | `Vw::est_Va_bc` (Vw 1.0) |
|---|---|---|
| Primary object | Temporal covariance `Q[t,s] = Cov(Δp_t, Δp_s)` across **loci**, for every pair of time intervals | Replicate covariance `Q[i,j] = Cov(Δp_i, Δp_j)` across **replicate populations**, for every pair of replicate pools at one interval |
| Matrix shape | `T × T` (time intervals) | `n_rep × n_rep` (replicate pools) |
| Response vector | `q` = upper triangle of `Q[t,s]` | `q` = upper triangle of `Q[i,j]` |
| Design `a` | `a[t,s] = 0.5 * SSH_n(s)/SSH_n(t) * A(R,t,s)` (Eq 21) | `a[i,j] = 0.5 * s` for all replicate pairs |
| Design `b` | `b[t,s] = I(t == s)` (time diagonal) | `b[i,j] = I(i == j)` (replicate diagonal) |
| LD term | Empirical `A(R,t,s)` per window (Eq 55): `R²[i,j]` at time `t`, weighted by `(1 - r[i,j])^|t-s|` | One scalar `s = 1/(n(n-1)) * Σ_{i≠j} cor(L)[i,j]² * (1 - r[i,j])^(2*ngen)`; `L` is the founder LD; no per-window or per-time term |
| Heterozygosity normalisation | `Q[t,s]` divided by the heterozygosity at the **earlier time** of the pair | `Q[i,j]` divided by the **average heterozygosity of the two replicate pools**, `(d_i + d_j)/2` |
| Fit | One `lm(q ~ a + b - 1)` across all time pairs (and windows in Eq 22) | One `lm(q ~ a + b - 1)` across all replicate pairs |
| Target | `V_A(1)`, the additive genetic variance at the onset (paper's `V_A(1)`; the appendix distinguishes the genic `V_a`) | `vA_BC`, the package's `Va` (genic variance; the `Vw_model` is the `V_A`-including-LD estimator) |
| Drift / Ne | `F = 1/(2N)`; `N = 1/(2F)` | `Ne_BC = 0.5/coef(b)`; same conversion |
| Sampling correction | Explicit Appendix correction for sampling noise and shared adjacent time points before the fit | No explicit sampling-noise correction in `est_Va_bc`; `Q()` only drops 0/1 and uses `cov(..., use = "pairwise.complete.obs")` |
| Replicates | Not required; one population time series; replicate simulations are validation only | Required; `pbar1` and `pbar2` are replicate-population × locus matrices |
| Time dependence | `A(R,t,s)` and `SSH_n(s)/SSH_n(t)` for every `|t-s|` | Only `ngen` inside the scalar `s`; one generation interval; no time-pair covariance |
| Genome-wide weighting | Eq 22: average over `B` windows with `1/B` | One genome-wide `s` repeated in an `n_rep × n_rep` matrix; no `1/B` per window |
| Where the design comes from | 2019 Genetics, Eq 20–22 and Eq 55 | Closest published design: the among-replicate covariance axis used for `G_R(t)` in Buffalo & Coop (2020, PNAS), Section S4; it is not the 2019 temporal estimator |
| Attribution | -- | The `est_Va_bc` man page cites Buffalo & Coop (2019); the code does not implement the 2019 temporal estimator |

## Code evidence

`Vw::est_Va_bc` (Vw 1.0):

```r
Q <- Q(pbar1, pbar2)
A <- averageLD(L, nR, nrep = nrep, selected = selected, ngen = ngen)
q <- Q[upper.tri(Q, diag = TRUE)]
a <- 0.5 * A[upper.tri(A, diag = TRUE)]
b <- diag(nrow(Q))[upper.tri(Q, diag = TRUE)]
fit_BC <- lm(q ~ a + b - 1)
Ne_BC <- 0.5 / coef(fit_BC)["b"]
vA_BC <- coef(fit_BC)["a"]
```

`Vw::Q` computes the covariance **across replicate populations**:

```r
d <- rowMeans(pbar1 * (1 - pbar1), na.rm = TRUE)
Q <- cov(t(pbar2 - pbar1), use = "pairwise.complete.obs")
Q <- Q / (outer(d, d, "+") / 2)
```

`Vw::averageLD` returns one scalar repeated over replicate pairs:

```r
LD <- (cov2cor(L)^2) * nR^(2 * ngen)
s <- (sum(LD) - n) / (n * (n - 1))
A <- matrix(s, nrep, nrep)
```

The 2019 paper (Eq 20–22, 55):

```text
q = V_A(1) * a + F * b + e
a[t,s] = 0.5 * SSH_n(s)/SSH_n(t) * A(R,t,s)
b[t,s] = I(t == s)
A(t,s) = 2/(M(M-1)) * sum_i sum_{j>i} R²[i,j] * (1 - r[i,j])^|t-s|
```

## How to tell them apart in one line

- If the rows of `Q` are **time points** and `a` changes with `|t-s|`, it is the
  2019 temporal estimator.
- If the rows of `Q` are **replicate populations** and `a` is a single constant,
  it is `Vw::est_Va_bc` (an among-replicate estimator).

## Consequence for this project

The `vw_*` scripts use `Vw::est_Va_bc` as an among-replicate estimator. The new
`bc2019_*` scripts implement the 2019 temporal estimator. They are different
designs and different targets; a side-by-side comparison is informative but
should not be described as two estimates of the same quantity. The `elapsed`
variant in `bc2019_core.R` uses the paper's Eq 21 `SSH_n(s)/SSH_n(t)` ratio; the
`pmin` variant is the paper-code comparison.

## References

- [Buffalo & Coop 2019](https://doi.org/10.1534/genetics.119.302581),
  "The Linked Selection Signature of Rapid Adaptation in Temporal Genomic
  Data," *Genetics* 213:1007–1045.
- [Buffalo & Coop 2020](https://doi.org/10.1073/pnas.1919039117),
  "Estimating the genome-wide contribution of selection to temporal allele
  frequency change," *PNAS*.
- Arun MG & Hadfield J (2025). *Vw: Estimating the Additive Genetic Variance in
  Fitness from Allele Frequency Change*. R package version 1.0, commit
  `4e893a5c308ca0ce1d9223ad1a09fd77a0301b99`.
  <https://github.com/manas-ga/Va_simulations> (software; no DOI).
- [Arun et al. 2026](https://doi.org/10.1093/genetics/iyaf232),
  "Estimating the additive genetic variance for relative fitness from changes
  in allele frequency," *Genetics*.
