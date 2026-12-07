# Why `Vw_est` and the B&C estimate differ by ~37×

Status: open. The code settles *what* `Vw_est` is; the remaining gap is a
normalisation problem with three specific candidate causes, each testable.

## What the code returns

From `Vw_model` (package source, lines 282–327):

```r
sigma2alpha <- summary(output$model)$varcomp["vm(locus, SC, singG = \"PSD\")", "component"] /
               output$SC_scale

TrV <- sum(DL^(2 * (output$palpha + 1))) * sigma2alpha     # LDalpha branch
TrV <- sum(diag(L)^(output$palpha + 1)) * sigma2alpha      # diagonal branch
Vw_est <- TrV + aLa
```

`TrV + aLa` is equation 16 of Arun et al. (2026):

```
E[V_A(0)] = Tr(L0 V̅α) + μ̅α' L0 μ̅α,        V̅α = σ²_α · L0^palpha
```

So **`Vw_est` is not a scale parameter — it is the paper's V_A**, the sum of the
genic/LD term and the mean-effect term. The 37× gap is therefore not one estimator
measuring a different quantity; it is a normalisation difference between two
implementations of the same quantity.

## Why the B&C side is not the same quantity either

`Vw::est_Va_bc` fits

```r
Q  <- Q(pbar1, pbar2, exact = exact)          # standardised covariance
A  <- averageLD(L, nR, nrep, selected, ngen)
q  <- Q[upper.tri(Q, diag = TRUE)]
a  <- 0.5 * A[upper.tri(A, diag = TRUE)]
fit <- lm(q ~ a + b - 1);  vA_BC <- coef(fit)["a"]
```

That is the *genic* variance, `Σ αᵢ² pᵢqᵢ`, with no LD term and no mean-effect term.
`Vw_est` includes both (`Tr(L0 V̅α)` carries the off-diagonal LD of `L0`) and adds `aLa`.
Those two omissions make the B&C number smaller and larger than V_A in opposite
directions, so the net 37× cannot be read from the equations alone — but the sign of
each contribution is knowable.

## Candidate causes for the gap, in order of plausibility

### 1. `palpha` is unstable and enters `TrV` as an exponent

Observed across the 30 sites: `palpha` ranges **−2.00 to +2.00**, median −1.16.
`TrV` uses `(pᵢqᵢ)^(palpha+1)`, so the exponent ranges from −1 to +3. A site with
`palpha = +2` weights common variants 10–100× more than one with `palpha = −2`.
This is enough to explain not just the median 37× but the enormous spread of the ratio
(23.8 to 12,267).

Test: refit with `palpha` fixed at −1 (the paper notes this is the value at which
`σ²_α` is "the average contribution of a locus to the additive genic variance") and see
whether the ratio stabilises across sites.

### 2. Pool-seq error is unmodelled (`projQ = NULL`)

Equation 22 of the paper adds `E_m = 2σ²_o P(L◦Q)P'` for estimation error, with `σ²_o`
free to capture overdispersion. We pass `Q1 = Q2 = NULL`, i.e. no error structure.
The paper states plainly: "the residual variance should equal one if there is no
unpredictable response to selection." With pool-seq error unmodelled, the residual
absorbs it, and the partition of variance between `σ²_α` and residual changes — which
moves `Vw_est` directly.

Test: inspect the fitted residual variance per site. If it is ≫1, the model is
absorbing sampling noise into the residual, and `Vw_est` is biased down for that reason.

### 3. `Ne` is assumed, not estimated

`M` and `N` in the drift structure are built from `Ne`, which we pass as 16 (no Waples
row was found). The paper argues mis-specifying `NE` is absorbed by the residual — but
that is exactly the mechanism in (2): the absorbed part does not reach `σ²_α`.

Test: refit with the Waples `Ne` per site, and with `Ne` free over a grid, and see how
`Vw_est` moves.

### 4. Different heterozygosity standardisation

`est_Va_bc(exact = TRUE)` divides each locus's Δp by that locus's `sqrt(pq)` before the
covariance. `Vw_model` uses a single power law on the diagonal of `L0`. If the true
relationship between effect variance and heterozygosity is not a power law, the two
spread variance differently across the frequency spectrum, and the totals differ even
when both are "right".

Test: compare the two on a simulation where `palpha` is known (the paper's own
simulation machinery), rather than on empirical data where neither is ground truth.

## What is already established

- Rank agreement between the two across 30 sites is **ρ = 0.872** (Spearman,
  p = 5 × 10⁻⁷), so they are not measuring unrelated things.
- Against bio1 the two disagree in strength, not direction: B&C ρ = +0.46 (p = 0.011),
  `Vw_est` ρ = +0.23 (p = 0.22). A noisier estimator would attenuate exactly this way.
- The median ratio `vA_BC / Vw_est` is 36.8 with a range of 24 to 12,267 — a *variable*
  factor, which points at an exponent (candidate 1) rather than at a constant unit
  conversion.

## Recommendation

Do not quote either number as "the" additive variance until candidate 1 is tested: it
is cheap (a refit with `palpha` fixed), it directly targets the variability of the
ratio, and it produces a number that matches the paper's own interpretation of `σ²_α`.
