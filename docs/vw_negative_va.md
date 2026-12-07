# Negative Va in consecutive-generation windows: diagnosis

Status: the `base_to_first` rows of the PLINK-`s` table are usable. The
`gen t → t+1` rows are biased downward and can come out negative, for two reasons that
are both defects in the sampling correction, not biology.

Observed (site 55, job 42495551):

```
gen1_to_gen2   Va = -7.058   Ne = 4.396
gen2_to_gen3   Va = -6.076   Ne = 1.003
gen3_to_gen4   Va =  0.875   Ne = 0.932
site 9 base_to_first  Va = 0.384   Ne = 34.9      <- sane
```

## How the estimator works, and where the correction enters

`Va` is the slope of the regression of the standardised covariance `q` on
`a = 0.5·s`, with a separate diagonal indicator:

```
q   = C[upper.tri(C, diag = TRUE)]
C   = covmat(Δp) / d0                 # loci x plots, standardised
fit = lm(q ~ a + b - 1)
Va  = coef(a)
```

Sampling error is removed before the regression:

```r
C <- C - v_base                 # every entry
diag(C) <- diag(C) - v_gen      # diagonal only
```

For `base → gen 1`, `v_base = mean(p0(1−p0)/(n0−1))` with `n0 = 10,000`, i.e. about
`2e-5` — negligible, which is why those rows look sane.

For `gen t → t+1`, `v_base` is computed from the generation-`t` pools with
`n = flowers` (a few hundred), so `v_base ≈ 0.21 / 300 ≈ 7e-4`. A typical off-diagonal
covariance at `Va ≈ 0.4` is

```
C_off ≈ Va · 0.5 · s · d0 ≈ 0.4 × 0.0243 × 0.22 ≈ 2.1e-3
```

so the correction removes about a third of the signal on the *good* windows, and more
than all of it when the interval is short and `C_off` is correspondingly smaller.

## Defect 1 — the correction is applied where the error is not shared

In `gen t → t+1`, replicate *r*'s increment is

```
Δp_r = p_{t+1,r} − p_{t,r}
```

The sampling error in `p_{t,r}` is **specific to replicate r** — replicate r's pool is
sequenced independently of replicate r′'s. Independent errors add to the variance
(diagonal) and contribute **nothing** to the covariance between replicates.

Only the seed mix appears in every replicate's base, so only `n0` belongs on the
off-diagonals. The code subtracts the generation-`t` pool error from *all* entries,
which removes a component that is not there off the diagonal.

## Defect 2 — `n` is flowers, not chromosomes

A pool of `F` flowers is sequenced as roughly `2F` chromosome copies, so the sampling
variance of the allele-frequency estimate is `p(1−p)/(2F)`, not `p(1−p)/(F−1)`.

Using flowers makes the correction about twice too large, compounding defect 1.

Both defects push in the same direction, and because the covariance is averaged over
millions of loci the bias is not noise — it is a systematic offset large enough to
change the sign.

## What this does not affect

- `base_to_first`: `v_base` uses `n0 = 10,000`, so the off-diagonal correction is
  ~`2e-5` and the only material correction is the diagonal generation term, which is
  where it belongs. These rows are the ones to use.
- The haplotype-`s` table (`results/2026-11-24/`) was produced by the earlier `28`
  script, which does not share this code path; it is unaffected by this diagnosis but
  should be checked against the same reasoning before being quoted for `tt > 0`.

## The fix, if we want the short windows

1. Apply the generation-`t` sampling term to the **diagonal only** (it is
   replicate-specific), leaving only the seed-mix term on the off-diagonals.
2. Express `n` as `2 × flowers` for the variance terms, keeping the `n`-as-flowers
   convention only where it is used as a weight in the G(t) statistics.

Neither has been implemented: the instruction was to report the problem, not to floor
the covariance or patch it silently.
