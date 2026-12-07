# A factored implementation of `Vw_model`'s LD algebra

Status: proposed. Nothing implemented yet.

## 1. The problem

`Vw_model` builds three matrices of size **n × n**, where n is the number of loci
analysed:

```r
c0     <- (c_genome[paternal, ] + c_genome[maternal, ])/2      # nind x n
L      <- cov(c0) * (nind - 1)/nind                            # n x n
Lgp    <- (cov(paternal) + cov(maternal)) * (nind-1)/(4*nind)  # n x n
Ltilde <- Lgp + (1 - nR) * (L - Lgp)/nR                        # n x n
Drift  <- Ltilde * M                                          # dense, elementwise
```

| n loci | per matrix | three matrices |
|---|---|---|
| 10,000 | 0.8 GB | 2.4 GB |
| 20,000 | 3.2 GB | 9.6 GB |
| 50,000 | 20 GB | 60 GB |
| 100,000 | 80 GB | 240 GB |
| 3.2M (VCF ∩ catalogue) | 80 TB | — |

That is the reason the package behaves as a ~10,000-locus instrument even though its
inference happens in a subspace of dimension ≤ 462.

### Why windowing is not the answer

`V_A = Tr(L0 V̅α) + μ̅α'L0μ̅α` is a sum over **all pairs** of loci. At this genome's
recombination rate, splitting into 10k-locus windows retains about **0.3%** of pairs
and a 20k window about 0.7% — the estimator's own signal is what gets discarded. A
bootstrap on top would need one ASReml fit per replicate, i.e. 10⁵ licence-bound fits
for a single interval.

## 2. The mathematical fact that removes the wall

There are 2·`nind` founder haplotypes, so `L` has rank at most 2·`nind` = 462. Every
n × n object in the package is a rank-462 object stored densely.

With `C` the centred (nind × n) dosage matrix,

```
L = C'C / nind  =  A A',      A = C' / sqrt(nind)   (n × 462)
```

`Vw_model` already computes exactly this factor — `svd(c0, nu = 0)` — and then throws
it away to build `L`. The patch keeps it.

## 3. The objects, factored

| object in the package | dense form | factored form | cost |
|---|---|---|---|
| `Tr(L0 V̅α)`, `V̅α = σ²L0^palpha` | `sum(diag(L)^(palpha+1)) · σ²` | `sum(eigen(A'A)^(palpha+1)) · σ²` | 462³ |
| `covp` | `UL diag(DL^{2·palpha}) UL'` | `A V diag(d^{2·palpha})`, applied as a product | n·462² |
| `SC` | `projpSelec covp projSelec'` | k × k throughout | k²·462 |
| `μ̅α'L0μ̅α` | quadratic form with dense `L0` | `‖A'μ̂‖²` | n·462 |
| `Ltilde · v` | dense elementwise algebra | kernel application (below) | n·462² |
| `Ltilde` itself | n × n | never formed | — |

The key identity for the trace term: the non-zero eigenvalues of `L0` are those of the
462 × 462 Gram `A'A`, so any spectral function of `L0` is computed there. This is the
same identity already verified elsewhere in this project (spectrum of a rank-deficient
matrix from its Gram; agreement to 1e-15, zero tail to 4e-15).

### The one awkward term: `Ltilde`

```
Ltilde = Lgp + (1 − nR) · (L − Lgp) / nR
```

`nR` is dense, but it is not arbitrary — with the Haldane model used here,

```
nR(d) = ½ + ½·exp(−2·rate·d)
```

a **constant plus one exponential in distance**. So `(Ltilde − Lgp)` applied to a
vector is a convolution of the factor `A` along each chromosome, computable with a
two-term recursion (forward and backward pass) in O(n · 462²) per application, rather
than O(n²) storage or time. `Lgp` is the same construction with the between-gamete
dosages.

If `nR` were an arbitrary matrix this would not work; because it is distance-kernel
with two terms, it does.

## 4. What the patch consists of

1. `R/vw_factored.R`
   - `vw_prepare(c_genome)` → `A` (n × 462), `gram = A'A`, `chrom`, `pos`, and the
     recursion parameters for `nR`
   - `vw_apply_ltilde(v)` — kernel application without forming `Ltilde`
   - `vw_trace_lv(palpha)` — the `Tr(L0 V̅α)` term from the Gram spectrum
2. `vw_fit_factored()` — same arguments and same return shape as `Vw_model`
   (`Vw_est`, `palpha`, `sigma2alpha`, `balpha`, `model`, …), so downstream scripts
   (`44_vw_pilot_fit.R`, `48_plot_vw_fits.R`) need no change.
3. **Equivalence gate.** At 10,000 loci the factored implementation must reproduce the
   installed `Vw_model`'s `Vw_est`, `palpha` and `sigma2alpha` to machine precision on
   the same bundle. Until that passes, nothing is scaled up. A factored rewrite that is
   quietly different is worse than no rewrite.
4. **Benchmark.** Time and peak memory at 10k, 50k, 100k, and full genome, recorded
   here.

## 5. What it does not fix

- `projQ` stays `NULL`, so pool-seq error remains unmodelled and the residual variance
  absorbs it (see `docs/vw_scale_note.md`). The patch removes a computational wall, not
  a modelling gap.
- The estimator remains a single fit; uncertainty comes from the ASReml variance
  components. A block bootstrap becomes *affordable* under the patch (each draw needs
  the cheap projected fit, not a fresh dense one), but it is not part of this change.
- The locus set is still the VCF ∩ catalogue (3.24M SNPs); indels and SVs have no
  founder genotypes in this pipeline and remain outside the estimator.

## 6. Why it is worth doing

| | dense (current) | factored (proposed) |
|---|---|---|
| max panel | ~10–20k loci | whole genome (3.2M) |
| memory at 100k | 240 GB | ~1 GB + 462² |
| per-fit cost | O(n²) memory, O(n³) eigen | O(n·462²) |
| licence-bound fits for a genome | 300–600 windows | 1 |

One fit over the whole genome, no truncation of between-locus LD, and a bootstrap that
becomes feasible. That is the difference between an estimator that can be applied to
this experiment and one that can only be applied to a sample of it.
