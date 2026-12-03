# Pooled-endpoint LFMM: why the fit is not usable as an association scan

**Status:** the pooled-endpoint LFMM runs to completion but fails calibration. The
per-generation LFMM scans are unaffected and remain the valid result.

Date: 2026-12-02 · data: kMate arch3v2 allele frequencies, non-SNP records
(`sv` + `smallindel`), MAF ≥ 0.05 · script:
`workflow/scripts/savio-jobs/03_linked_selection/40_lfmm_endpoint.R`

## Design

One row per plot, taken at that plot's own last sampled generation, with

```
Y = dp = AF(pool at its last generation) - AF(seed mix)
X = [bio1 (site, z-scored), ngen (elapsed generations, z-scored)]
```

352 plots (84 at gen 1, 60 at gen 2, 108 at gen 3, 34 at gen 4, 66 at gen 5),
428,756 records after MAF filtering, 3,397 missing cells (0%) imputed with the
record mean. Row 1 uses `Y = p0`, which is 0 by construction and uninformative.

`ngen` is included so that elapsed exposure is not left to load on `bio1`.

## Result — lambda at every candidate K

| K | λ bio1 | λ ngen | records with p < 1e-5 | expected under the null |
|---|--------|--------|------------------------|--------------------------|
| 5  | 2.91 | 2.53 | 2,618 | 4.29 |
| 10 | 2.72 | 3.01 | 1,699 | 4.29 |
| 16 | 2.30 | 2.49 |   834 | 4.29 |
| 20 | 2.38 | 2.46 | 1,101 | 4.29 |
| 25 | 2.45 | 2.36 | 1,496 | 4.29 |
| 30 | 2.35 | 2.57 | 1,243 | 4.29 |

"Chosen K = 16" means only *closest to 1* among the sweep — λ = 2.30, not calibrated.
For comparison, the five per-generation fits (K = 5 for all generations) give λ
between 0.986 and 1.047, with per-generation p < 1e-5 counts at the null expectation
and no record passing BH q < 0.05. A planted-effect control on the same machinery
recovers effects of 0.02 with 88% power, so the per-generation null is a measured
absence, not a lack of power.

## Why the pooled fit fails

The rows are not exchangeable. A five-generation endpoint accumulates far more drift
variance than a one-generation endpoint, so residual variance differs by generation
by a factor of several. LFMM assumes independently and identically distributed
residuals; here they are heteroscedastic by design.

The `ngen` column in X models a linear shift in the **mean** only. It does not model
the variance, and the K latent factors are shared across all rows even though
generations 1 and 5 differ in their latent structure.

This is why λ itself is inflated (2.3–3.0) rather than merely the tail: real
association signal inflates the extreme tail, not the median test statistic. A λ of
2.3 with 200× too many small p-values is the signature of a misspecified noise model,
not of genome–environment association.

The risk was identified at design time ("increases replication but introduces
heteroscedasticity and confounds exposure with climate"); the fit confirms it.

## Options

1. **Meta-analysis of the per-generation scans (recommended).** Combine the five
   calibrated fits with Stouffer's Z (or Fisher). No new fitting, keeps each fit
   homoscedastic, and uses every plot through the generation it belongs to. Cost:
   one aggregation script; no cluster job of consequence.
2. **Variance-scale the rows before pooling** and refit. For example divide `dp` by
   `sqrt(ngen)`, or standardise within generation, then re-run the same pipeline.
   Cheaper than it looks, but it is a variance-stabilising approximation and does not
   guarantee that the latent structure becomes shared across generations.
3. **Restrict the endpoint to one generation** (gen 5, n = 66) and reuse the
   per-generation machinery. Statistically clean, but discards 286 of 352 plots.

## Files produced (not to be used for inference as they stand)

```
results/2026-12-02/lfmm_endpoint_min1.csv          per-record scan, min_generations = 1
results/2026-12-02/lfmm_endpoint_min3.csv          sensitivity set, min_generations = 3
results/2026-12-02/lfmm_endpoint_ksweep_min1.csv   the λ table above
results/2026-12-02/lfmm_endpoint_design_min1.csv   K, n_plots, n_records, imputed cells
results/2026-12-02/lfmm_endpoint_plots_min1.csv    per-plot design rows
```

The per-generation results remain the reference:
`results/2026-11-25/lfmm_gen{1..5}_*.csv` (K = 5, λ ≈ 1).

## Note on the K-selection implementation

The original submission failed on a 1.37 TiB allocation: the broken-stick block
formed the record × record covariance (428,756² × 8 bytes). The spectrum is now taken
from the 352 × 352 Gram matrix — with 352 plots the record matrix has rank ≤ 352, so
its non-zero eigenvalues are the Gram's and the remainder are exactly zero (verified
against a direct p × p eigen: non-zero part agrees to 1e-15, tail is 0 to 4e-15). The
broken-stick rule is uninformative when p ≫ n — it returns 292, i.e. essentially "all
components clear the stick" — so K is decided by λ, as in the per-generation runs.
