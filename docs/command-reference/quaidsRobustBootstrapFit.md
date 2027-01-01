# quaidsRobustBootstrapFit

## Purpose

Cluster-aware nonparametric bootstrap alternative to
[quaidsRobustFit](quaidsRobustFit.md)'s closed-form sandwich --
resamples whole clusters with replacement when `clusterId` is supplied,
or plain i.i.d. rows when it isn't (the literal `G=nobs` special case,
sharing the same resampling code path). Silent, no printing -- see
[printQuaidsRobustBootstrap](printQuaidsRobustBootstrap.md).

## Format

```gauss
rbOut = quaidsRobustBootstrapFit(w, intcpt, prices, totexp, instr, aCtl, B);
rbOut = quaidsRobustBootstrapFit(w, intcpt, prices, totexp, instr, aCtl, B, clusterId=householdId, seed=42, weight=myWeight);
```

## Parameters

- `w`, `intcpt`, `prices`, `totexp`, `instr` (*same sample and shapes as
  [quaidsFit](quaidsFit.md)*).
- `aCtl` (*`quaidsControl` structure*) - passed through unchanged to
  every [quaidsFit](quaidsFit.md) call.
- `B` (*positive integer scalar, required*) - number of bootstrap
  replications to complete. No default, matching
  [quaidsCurvatureBootstrapFit](quaidsCurvatureBootstrapFit.md)'s own
  precedent of never silently guessing an inference-affecting parameter.
  Declared before the keyword-defaulted parameters below, since GAUSS
  requires every required (non-defaulted) parameter to precede any
  keyword-defaulted one.
- `clusterId` (*OPTIONAL keyword argument, default `0`*) - `0` for a
  plain i.i.d. row bootstrap, or a `Tx1` vector of cluster group labels
  for a cluster (block) bootstrap.
- `seed` (*OPTIONAL keyword argument, default `0`*) - if `seed > 0`,
  `rndseed` is set before drawing any resamples (reproducible runs);
  `seed = 0` leaves GAUSS's current random state unchanged.
- `weight` (*OPTIONAL keyword argument, default `0`*) - a
  sampling weight, same semantics as [quaidsFit](quaidsFit.md)'s own
  `weight`. Omit, or pass scalar `0`, for the unweighted bootstrap. Scalar
  `0` is the only scalar sentinel; scalar nonzero weights are rejected. Each
  resample carries its own rows' `weight[idx]` subvector into that
  replication's [quaidsFit](quaidsFit.md) call; the base (unresampled)
  fit and sandwich use the full `weight` the same way
  [quaidsRobustFit](quaidsRobustFit.md) would.

## Returns

`rbOut` is a `quaidsRobustBootOut` structure:

- `b` - the base (unresampled) reduced-form point estimate, same shape
  and basis as [quaidsRobustFit](quaidsRobustFit.md)'s own `b`.
- `seRobust` - the base closed-form robust/cluster SE
  ([quaidsRobustFit](quaidsRobustFit.md)'s `se`), for comparison.
- `seBoot`, `bBoot` - the bootstrap standard error and raw draws.
- `nRequested`, `nCompleted`, `nFailed`, `nAttempts` - bootstrap run
  bookkeeping. Up to `5*B` total resamples are attempted before giving up
  on reaching `B` completed replications.
- `nClusters` - number of unique clusters resampled from; equals `nobs`
  when `clusterId = 0`.
- `bestB`, `bestV`, `bestSE` (0.8.0) - the base fit's `qOut.bestB`, the
  bootstrap covariance of `vec(bestB)` in that full basis (exactly what
  [quaidsRobustBootstrapCovariance](quaidsRobustBootstrapCovariance.md)
  returns for the same draws), and `sqrt(diag(bestV))` in `bestB`'s shape.
  `bestV` and `bestSE` are missing if fewer than two replications
  completed. Pass `bestB`/`bestV` straight to
  [quaidsSharesFit](quaidsSharesFit.md), [quaidsElasFit](quaidsElasFit.md)
  or [quaidsWelfareFit](quaidsWelfareFit.md).

## Remarks

**Resampling**: refits only [quaidsFit](quaidsFit.md) per replication
(not [quaidsRobustFit](quaidsRobustFit.md) too), mirroring
[quaidsCurvatureBootstrapFit](quaidsCurvatureBootstrapFit.md)'s own
"refit the estimator, not its SE stage, each rep" pattern. When
`clusterId` is supplied, each replication draws `G` cluster labels with
replacement and gathers every row belonging to each drawn cluster (the
resampled row count varies by replication, standard for a cluster
bootstrap); when it isn't, this reduces to the identical plain i.i.d. row
bootstrap [quaidsCurvatureBootstrapFit](quaidsCurvatureBootstrapFit.md)
already uses.

**Bootstrap vs. closed-form sandwich**: this bootstrap resamples and
refits the *actual* estimator, so `seBoot` includes the price-index
Jacobian, restriction-stage and first-stage terms that
[quaidsRobustFit](quaidsRobustFit.md)'s simplified bread omits.
`seRobust` is exposed alongside it for direct comparison. In 0.6.0 and
earlier `seRobust` was about `sqrt(nobs)` too large (fixed in 0.6.1, see
[quaidsRobustFit](quaidsRobustFit.md)); the large gap to `seBoot` that
earlier documentation described came from that bug. `seBoot` itself was
not affected.

**Post-estimation propagation**: `rbOut.bBoot` and `rbOut.seBoot` are in
the same reduced basis as [quaidsRobustFit](quaidsRobustFit.md)'s output.
From 0.8.0 `rbOut.bestB`/`rbOut.bestV` hold the full-basis result; before
0.8.0, use [quaidsRobustBootstrapCovariance](quaidsRobustBootstrapCovariance.md)
to expand the empirical bootstrap covariance into `qOut.bestB`'s full
basis before passing it to [quaidsSharesFit](quaidsSharesFit.md),
[quaidsElasFit](quaidsElasFit.md), or [quaidsWelfareFit](quaidsWelfareFit.md).

This proc's point estimate is reported in the same `n1`-column reduced
form as [quaidsRobustFit](quaidsRobustFit.md)'s own `se`, via a shared
reduction helper (`_quaidsRobustReduceB()`) used by both procs.

`seBoot`'s cell positions are guarded against the row-major-`reshape()`-
vs.-column-major-`vec()` mismatch (a real, easily-introduced class of bug
elsewhere in this library's reshape-based SE display code), with a
dedicated regression test in `tests/quaids_robust_bootstrap_test.e`.

**Exogenous mode.** `quaidsRobustBootstrapFit()` supports exogenous-mode fits
([quaidsSetExpenditureMode](quaidsSetExpenditureMode.md)): the mode is read from `aCtl`, every resample refits in that mode without running the auxiliary endogeneity test, and the exogenous-mode warning is printed once per call.

## Examples

```gauss
rbOut = quaidsRobustBootstrapFit(w, intcpt, prices, totexp, instr, aCtl, 200, clusterId=householdId, seed=42);
call printQuaidsRobustBootstrap(rbOut);

{ bB, vB } = quaidsRobustBootstrapCovariance(qOut, rbOut, aCtl);
sharesB = quaidsSharesFit(bB, vB, intcptPt, pricesPt, totexpPt, aCtl);
```

## Source

`quaidsrobust.src`

## See Also

[printQuaidsRobustBootstrap](printQuaidsRobustBootstrap.md),
[quaidsRobustBootstrapCovariance](quaidsRobustBootstrapCovariance.md),
[quaidsRobustFit](quaidsRobustFit.md), [quaidsFit](quaidsFit.md),
[quaidsCurvatureBootstrapFit](quaidsCurvatureBootstrapFit.md) (the
sibling bootstrap this proc's design mirrors),
[Troubleshooting Guide](../TROUBLESHOOTING_GUIDE.md#robust-sandwich-vs-bootstrap-which-should-i-use)
