# quaidsRobustFit

## Purpose

Heteroskedasticity-robust or cluster-robust covariance for an already-
fitted [quaidsFit](quaidsFit.md) result's `bestB`, generalizing the
classic `S.*.inv(gg)` sandwich to a per-observation (robust) or
per-cluster (cluster-robust) score aggregation. Silent, no printing --
see [printQuaidsRobust](printQuaidsRobust.md).

## Format

```gauss
rOut = quaidsRobustFit(qOut, w, prices, totexp, aCtl);
rOut = quaidsRobustFit(qOut, w, prices, totexp, aCtl, clusterId=householdId, weight=myWeight);
```

## Parameters

- `qOut` (*`quaidsOut` structure*) - converged output from
  [quaidsFit](quaidsFit.md), with or without homogeneity imposed.
- `w` (*TxN matrix*) - budget shares, the same sample used to fit `qOut`.
- `prices` (*TxN matrix*) - absolute log prices, same sample.
- `totexp` (*Tx1 vector*) - log total expenditure, same sample.
- `aCtl` (*`quaidsControl` structure*) - `aCtl.linear`/`aCtl.alpha0` used
  to rebuild the model-implied fitted shares; must match what was passed
  to [quaidsFit](quaidsFit.md) to produce `qOut`.
- `clusterId` (*OPTIONAL keyword argument, default `0`*) - `0` for
  heteroskedasticity-robust (every observation is its own cluster); a
  `Tx1` vector of cluster group labels for cluster-robust.
- `weight` (*OPTIONAL keyword argument, default `0`*) - the
  same sampling weight passed to [quaidsFit](quaidsFit.md) to produce
  `qOut` (if any). Omit, or pass scalar `0`, for the unweighted sandwich.
  Scalar `0` is the only scalar sentinel; scalar nonzero weights are rejected.
  From 0.8.0 it must be the fit's weight up to scale, checked against
  `qOut.weightNorm` (see Remarks); before 0.8.0, omitting it for a
  weighted `qOut` silently gave an unweighted sandwich around the weighted
  coefficients (standard errors off by up to 13% in a synthetic check).
  **Uses a DIFFERENT scaling convention from `quaidsFit()`'s own
  `sqrt(weight)` WLS trick** -- see Remarks.

## Returns

`rOut` is a `quaidsRobustOut` structure:

- `b` - an exact (not approximate) re-expression of `qOut.bestB`'s first
  `n1` columns in a `k`-row reduced-form basis (`k = (1+nint)+n1+nendog+nu`)
  -- see Remarks for why this differs in row count from `qOut.bestB`
  itself.
- `v`, `se` - the robust/cluster-robust covariance of `vec(b)`, and
  matching standard errors.
- `nClusters` - number of unique clusters; equals `nobs` when
  `clusterId = 0`.

## Remarks

**Sample and weight must be the fit's (0.8.0).** `w`, `prices` and
`totexp` must have `qOut.nobs` rows, and `weight` must be the vector the
fit used, up to scale. `quaidsFit()` stores its weight, normalized to sum
to `nobs` and in fit order, as `qOut.weightNorm` (`ones(T,1)` for an
unweighted fit). `quaidsRobustFit()` normalizes `weight` the same way (no
weight counts as ones) and compares the two elementwise: the zero weights
must be in the same rows, and in every row the difference must be at most
`1e-10` times the larger of the two values (a per-row tolerance, so even a
tiny weight cannot move to another row). A mismatch stops with one of:

- `quaidsRobustFit: qOut was fitted with a sampling weight; pass the same
  vector as weight=.` (a weighted, non-constant fit and no weight);
- `quaidsRobustFit: qOut was fitted without a sampling weight (or with a
  constant one); omit weight or pass 0.` (an unweighted or constant-weight
  fit and a non-constant weight);
- `quaidsRobustFit: weight is not the vector used in the fit (normalized to
  sum to nobs, it differs from qOut.weightNorm; a rescaled copy is
  accepted).` (any other difference, including a row permutation, or a
  different vector with the same sum and sum of squares).

The sandwich does not change when the weight is rescaled, and a constant
weight is the same as no weight, so these are accepted: `5*wt` or
`1e-160*wt` for a fit on `wt`; `ones(T,1)` for an unweighted fit; no
weight for a fit on a constant weight. Before 0.8.0 a weighted fit
followed by `quaidsRobustFit(qOut, w, prices, totexp, aCtl)` returned an
unweighted sandwich around the weighted coefficients with no message. The
row check does not prove that `w`, `prices` and `totexp` are the fit's own
rows; pass the same data. A `quaidsOut` without `weightNorm` (built by
hand, not by `quaidsFit()`) is treated as unweighted unless
`qOut.weighted = 1`, in which case it stops.

**The math**: every existing covariance in this library
(`qOut.homogV`/`symcV`, the IV first stage, `quaidsCurvatureFit`'s
`cOut.v`, `quaidsZeroFit`'s `zOut.v`) rests on a single pooled,
homoskedastic `S = sse/nobs` combined with the shared-design-matrix
`S.*.inv(gg)` Kronecker sandwich. This proc replaces that pooled `S` with
a genuine per-observation (or per-cluster) score aggregation: build the
shared regressor block `X` and residuals `U` at the converged point,
`Infl[.,(i-1)*k+1:i*k] = X.*U[.,i]` for each of the `n1` independently-
estimated equations, aggregate `Infl`'s rows by `clusterId` (or leave
ungrouped when `clusterId=0`), and sandwich with `bread =
eye(n1).*.inv(gg)` and a CR1 finite-sample correction. Robust and
cluster-robust are the same formula -- `clusterId=0` is the literal
`G=nobs` (every row its own cluster) special case, confirmed by an exact-
identity regression test (`tests/quaids_robust_test.e`) rather than
assumed.

**Scale (fixed in 0.6.1)**: in 0.6.0 and earlier this proc divided both
the bread `gg` and the meat by `nobs`, so `rOut.v` was `nobs` times
`Var(b)` and every `rOut.se` was about `sqrt(nobs)` too large (robust
Wald tests about `nobs` times too small). The earlier documentation
called the resulting gap against `qOut`'s classical SE an expected
property of the simplified bread; it was this bug. Since 0.6.1 `gg =
X'X` and `rOut.v` is `Var(b)` directly. The small-sample factor uses the
per-equation regressor count `k`: `c = nobs/(nobs-k)` for HC1 and
`c = (G/(G-1))((nobs-1)/(nobs-k))` for CR1. On published data
(Blanciforti86, LA-AIDS and QUAIDS with `aCtl.maxiter = 1`,
`quaidsSetRestrictions(aCtl, "none")`) `rOut.se` matches R's `sandwich::vcovHC` and
`sandwich::vcovCL` (type `"HC1"`) equation by equation
(`tests/quaids_robust_test.e`). 0.6.1 also builds the residual from the
regressors actually estimated: the fitted shares include the
control-function term `u*rho`, LA-AIDS uses the Stone index instead of
the translog `a(p)`, and with `quaidsSetRestrictions(aCtl, "none")` the price regressors
are absolute log prices, so `rOut.v` is in `rOut.b`'s own basis.

**Simplified bread**: the bread is `inv(X'X)` per equation, conditional
on the first-stage residual `u` and on `lx` evaluated at the converged
estimate. That is the exact OLS sandwich for LA-AIDS/QUAIDS with
`aCtl.maxiter = 1` and `quaidsSetRestrictions(aCtl, "none")`. It does not replicate
[quaidsFit](quaidsFit.md)'s nonlinear-price-index Jacobian (iterated
models), the minimum-distance homogeneity/symmetry stage, or the
first-stage (generated-regressor) variance of `u` -- the same class of
documented simplification [quaidsCurvatureFit](quaidsCurvatureFit.md)/
[quaidsZeroFit](quaidsZeroFit.md) ship. Under homoskedasticity `rOut.se`
agrees with `qOut`'s classical SE up to those terms.
[quaidsRobustBootstrapFit](quaidsRobustBootstrapFit.md) resamples and
refits the full estimator and so includes them.

**Post-estimation propagation**: this proc reports covariance in its own
reduced coefficient basis, so do not pass `rOut.v` directly to
[quaidsElasFit](quaidsElasFit.md), [quaidsSharesFit](quaidsSharesFit.md),
or [quaidsWelfareFit](quaidsWelfareFit.md). Use
[quaidsRobustCovariance](quaidsRobustCovariance.md) to expand the
covariance into `qOut.bestB`'s full basis first, then pass that returned
`v` into the post-estimation proc.

**Scope**: only the `n1` independently-estimated equations are covered
(equation `n` is recovered via adding-up, never separately estimated, and
gets no independent SE here either, matching every other diagnostic in
this library).

**The optional `weight` argument uses a DIFFERENT scaling convention from
`quaidsFit()`'s own `sqrt(weight)` WLS trick -- documented prominently
since this is the single easiest detail here to get backwards**: the
bread (`gg`) keeps the `sqrt(weight)` convention
(`gg = moment(sqrt(weight).*X, 0)/nobs`, matching the weighted design
`qOut` was fit under), but the per-observation score contribution (`Infl`)
is scaled by **plain** `weight`, not `sqrt(weight)` -- the standard
Horvitz-Thompson pweight-robust-sandwich convention (matching, e.g.,
Stata's `vce(robust)` combined with `pweight`). Both conventions collapse
to the existing unweighted formulas exactly when `weight` is uniform.
`weight` is renormalized internally to sum to `nobs`, the same convention
[quaidsFit](quaidsFit.md) uses.

**Exogenous mode.** `quaidsRobustFit()` supports exogenous-mode fits
([quaidsSetExpenditureMode](quaidsSetExpenditureMode.md)): the design has no `u` column when `qOut.nu == 0`. Its covariance is not used for a robust endogeneity test in this release (see [quaidsExogeneityTest](quaidsExogeneityTest.md)).

## Examples

```gauss
aCtl = quaidsSetModel(quaidsControlCreate(), "la-aids");   // LA-AIDS (Stable)
aCtl = quaidsSetRestrictions(aCtl, "homogeneity+symmetry");

qOut = quaidsFit(w, intcpt, prices, totexp, instr, aCtl);

// Heteroskedasticity-robust (clusterId omitted -- defaults to 0):
rOut = quaidsRobustFit(qOut, w, prices, totexp, aCtl);
call printQuaidsRobust(rOut);

// Cluster-robust (householdId is a Tx1 vector of group labels):
rOutCluster = quaidsRobustFit(qOut, w, prices, totexp, aCtl, clusterId=householdId);
call printQuaidsRobust(rOutCluster);

{ bR, vR } = quaidsRobustCovariance(qOut, rOutCluster, aCtl);
elasR = quaidsElasFit(bR, vR, intcptPt, pricesPt, totexpPt, aCtl);
```

## Source

`quaidsrobust.src`

## See Also

[printQuaidsRobust](printQuaidsRobust.md), [quaidsFit](quaidsFit.md),
[quaidsRobustCovariance](quaidsRobustCovariance.md),
[quaidsRobustBootstrapFit](quaidsRobustBootstrapFit.md) (a bootstrap
alternative that refits the full estimator, including the terms this
proc's simplified bread omits),
[Troubleshooting Guide](../TROUBLESHOOTING_GUIDE.md#robust-sandwich-vs-bootstrap-which-should-i-use)
