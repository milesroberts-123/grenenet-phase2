# How `Vw` estimates additive genetic variance: a walkthrough

This is a reading guide to the estimator in `Vw` (Buffalo & Coop, *Genetics* 2025,
`docs/iyaf232.pdf`), written against the actual R source so each mathematical object
can be tied to a function and a line of code. It assumes comfort with matrices and
eigen-decompositions, not with the paper's notation.

Two quantities are in play, and the whole point of the package is that they differ:

| symbol | name | what it is |
|---|---|---|
| `V_a` | genic additive variance | Σᵢ αᵢ² pᵢ(1−pᵢ) — the variance contributed by the loci themselves, ignoring linkage |
| `V_A` | total additive variance | the same sum **plus** the covariance between alleles at different loci (LD); what actually predicts response to selection |

The B&C estimator we have been using (`Vw::est_Va_bc`) targets `V_a`. The estimator
described here targets `V_A`. Their ratio is the inflation of the additive variance
by linkage, and that ratio is the reason to run this at all.

---

## 1. The three ingredients

**Allele frequencies.** Three vectors per site: `pbar0` at the base (seed mix), and
`pbar1`, `pbar2` at two later generations, the latter two replicated across pools.
Only the *change* Δp = p2 − p1 carries information; the level enters through the mean
structure.

**The LD matrix, `L` (n × n).** From a reference panel of `nind` individuals, where
`c_genome` holds two rows per individual (maternal and paternal haplotypes):

```r
c0 <- (c_genome[paternal, ] + c_genome[maternal, ])/2   # nind x n, dosage 0..1
L  <- cov(c0) * (nind - 1)/nind                        # n x n
```

`L[i, j]` is the covariance, across individuals, between the allele states at loci i
and j. It is the empirical relatedness of loci: diagonal ≈ p(1−p), off-diagonals =
linkage disequilibrium. This is a **dense n × n** matrix, which matters later.

**The recombined LD, `Ltilde` (n × n).** LD is not conserved between the generations
whose frequencies we compare; recombination shuffles it. The package shrinks the
off-diagonals by a factor derived from the recombination rate and the number of
generations:

```r
Lgp     <- (cov(paternal) + cov(maternal)) * (nind - 1)/(4 * nind)   # between-gamete LD
Ltilde  <- Lgp + (1 - nR) * (L - Lgp) / nR
```

`nR` comes from `form_nR()` given a per-base recombination rate, the physical
distances, and the generation span. The two models differ in whether a crossover is
assumed to occur at least once (`AtleastOneRecomb`); we use `FALSE` (Haldane), which
matches our selfing-corrected rate. Read `form_nR` for the exact algebra — the point
here is only that `Ltilde` is the LD matrix *as the next generation sees it*.

---

## 2. Why the fit is not over loci

A naive model would put a random effect on every locus: with n = 100,000 that is
100,000 parameters, and the design matrix is n × n. The package avoids this with a
**change of basis**.

There are only 2·`nind` founder haplotypes. Every locus's allele state, across the
individuals sampled, is therefore a combination of at most 2·`nind` independent
directions. So the n × n covariance of locus effects has rank ≤ 2·`nind`, and it can
be written as

```
L = V · diag(D²/nind) · V'          (thin SVD of c0: c0 = V · diag(D) · W')
```

In code (`Vw_model`, the `svdL` branch):

```r
svdC   <- svd(scale(sqrt(1/nind) * c0, scale = FALSE), nu = 0)
UL     <- svdC$v[, 1:retain]     # n x k
DL     <- svdC$d[1:retain]       # k
```

so `L`'s eigenvalues are `DL²/nind`, and raising them to `palpha` (section 3) is why
`covp` is written with `DL^(2 * palpha)`.

This is the one genuinely important piece of linear algebra in the method: **a low-rank
factorisation of the relatedness matrix**. It replaces n unknowns with k ≤ 462 of them.
Everything downstream happens in that k-dimensional space, which is why `fit.model`
builds a model with `locus = gl(ncol(pbar1_proj))` — one level per *projected*
dimension, not per SNP.

---

## 3. The model of locus effects

Effects are not assumed equal across the allele-frequency spectrum. The package models
their variance as a power law in heterozygosity:

```
Var(αᵢ) ∝ [pᵢ(1 − pᵢ)]^palpha        (palpha = 0  ->  all loci equal)
```

`alpha_distribution(alpha, p)` estimates that exponent (plus an intercept and a slope
on 2p − 1, the `balpha` terms) by weighted least squares, with weights `1/pq^palpha`.
`palpha` is fitted, not assumed; in `fit.model` it enters through

```r
covp <- UL %*% diag(DL^(2 * palpha)) %*% t(UL)     # n x n prior covariance of effects
```

which is again a low-rank object, even though it is written as n × n.

## 4. Projecting the data

Rather than fit n locus effects, the data are projected onto the haplotype basis:

```r
projpSelec  <- t(tprojp) %*% Selec
SC          <- projpSelec %*% covp %*% t(projpSelec)   # k x k
```

- `Selec` scales loci by their expected contribution (selection coefficients)
- `tprojp` is the projection of pool membership onto the haplotype space
- `SC` is the **expected covariance of the projected data**: it says how much two
  projected dimensions should co-vary, given LD and the effect-size model

Because both `covp` and the projection are low rank, `SC` is k × k — a few hundred
rows, not n.

## 5. The mixed model

The observed data are the projected frequency changes:

```r
delta ~ offset(pmq + int),  random = random,  data = dat.gaussian
```

with `pmq` = the projected 2p₀ − 1 (the deterministic predicted change) and the random
effect carrying covariance `SC`. ASReml fits the variance of that random effect, i.e.
the genetic variance on the projected scale. `SC_scale` normalises it, and the fitted
coefficients combined with `SC_scale` give the genetic variance on the projected
scale, from which `V_A` follows.

Why a mixed model rather than a closed form: the residual structure induced by LD
between loci is not diagonal, so the likelihood is not the simple sum of per-locus
terms that the B&C moment estimator uses. ASReml handles the non-diagonal covariance
directly.

## 6. From variance to Ne

```r
Vo <- 4 * exp(Ve) - 2        # "Exp" fitness model
NE <- 4 * n / (2 + Vo)
```

`Ve` is a variance on the **log-fitness scale**, not the raw additive variance. Any
comparison of Ne between this estimator and the B&C route has to make that conversion
explicit; feeding `V_a` in where `Ve` is expected mixes two scales.

---

## 7. What this costs, and the panel-size limit

The projection machinery is low rank throughout, *but the package forms the dense LD
matrices anyway*:

| object | size | at 10k loci | at 20k | at 100k |
|---|---|---|---|---|
| `L` | n × n doubles | 0.8 GB | 3.2 GB | 80 GB |
| `Lgp` | n × n | 0.8 GB | 3.2 GB | 80 GB |
| `Ltilde` | n × n | 0.8 GB | 3.2 GB | 80 GB |

`cov(c0)` on an `nind × n` matrix returns n × n, so three such matrices coexist at
peak. At 100,000 loci that is ~240 GB before ASReml is even called, and genome-wide
(3.24M SNP-panel loci) is out of the question.

So the unmodified package is a **~10,000-locus** instrument. Anything larger requires
keeping `L` in factored form (`L = A A'/m`, with `A` being `n × nind`) and rewriting
the places that treat it as a matrix (`Ltilde * M`, `covp`, `SC`). That is a vendored
patch, not a configuration change.

## 8. Reading our results

Three numbers per site and window:

- `V_a` from `est_Va_bc` on the same loci — genic variance
- `V_A` from this estimator — variance including LD
- their ratio — the linkage inflation, which is the quantity the paper is built to
  estimate and which no moment estimator in our current pipeline provides

Caveats to state whenever the two appear together: the panel is the VCF's 3.24M SNP
set (no indels or SVs have founder genotypes), so both must be computed on the
intersection with the catalogue; and `V_A` at 10k loci is an estimate from a small
sample of the genome, not a genome-wide figure.
