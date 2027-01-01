# quaidsRobustFullFit

## Purpose

[quaidsRobustFit](quaidsRobustFit.md) and
[quaidsRobustCovariance](quaidsRobustCovariance.md) in one call: the robust
or cluster-robust covariance in both the reduced basis and the full basis
of `qOut.bestB`, which the point procedures take directly.

## Format

```gauss
rfOut = quaidsRobustFullFit(qOut, w, prices, totexp, aCtl);
rfOut = quaidsRobustFullFit(qOut, w, prices, totexp, aCtl, clusterId=cl, weight=wt);
```

## Parameters

- `qOut`, `w`, `prices`, `totexp`, `aCtl` - as for
  [quaidsRobustFit](quaidsRobustFit.md).
- `clusterId` (*OPTIONAL keyword, default `0`*) - T x 1 cluster codes, or
  `0` for the heteroskedasticity-robust case.
- `weight` (*OPTIONAL keyword, default `0`*) - the sampling weight of the
  fit. It is passed on to [quaidsRobustFit](quaidsRobustFit.md), so from
  0.8.0 the same rules apply: it must be the fit's weight up to scale,
  compared elementwise with `qOut.weightNorm`. In particular, for a
  weighted `qOut` the default `weight = 0` now stops with `quaidsRobustFit:
  qOut was fitted with a sampling weight; pass the same vector as
  weight=.`; before 0.8.0 it returned an unweighted sandwich. A rescaled
  copy of the fit's weight, and no weight for a constant-weight fit, are
  accepted.

## Returns

- `rfOut` (*`quaidsRobustFullOut` structure*):
  - `n`, `nint`, `n1`, `nobs`, `nClusters`, `wnam` - as in `quaidsRobustOut`.
  - `b`, `v`, `se` - the reduced basis, exactly `quaidsRobustFit`'s.
  - `bestB`, `bestV` - the full basis (the layout of `qOut.bestB` and
    `qOut.bestV`), exactly `quaidsRobustCovariance`'s.
  - `bestSE` - `sqrt(diag(bestV))` in the shape of `bestB`.

## Remarks

The full-basis pair equals `wfOut.robustBestB`/`robustBestV` of
[quaidsWorkflowFit](quaidsWorkflowFit.md) (`tests/quaids_post_test.e`).
The inference caveats of `quaidsRobustFit` (simplified bread) apply
unchanged.

The bootstrap keeps its two-step pattern:
[quaidsRobustBootstrapFit](quaidsRobustBootstrapFit.md) then
[quaidsRobustBootstrapCovariance](quaidsRobustBootstrapCovariance.md).
[quaidsReplicateWeightFit](quaidsReplicateWeightFit.md) already returns the
full basis.

## Examples

```gauss
qOut = quaidsFit(w, intcpt, prices, totexp, instr, aCtl);
rfOut = quaidsRobustFullFit(qOut, w, prices, totexp, aCtl, clusterId=psu);
{ intcptPt, pricesPt, totexpPt } = quaidsEvalPoint(qOut, prices, totexp);
elasR = quaidsElasFit(rfOut.bestB, rfOut.bestV, intcptPt, pricesPt, totexpPt, aCtl);
```

## Source

`quaidspost.src`

## See Also

[quaidsRobustFit](quaidsRobustFit.md), [quaidsRobustCovariance](quaidsRobustCovariance.md), [quaidsElasFit](quaidsElasFit.md), [quaidsEvalPoint](quaidsEvalPoint.md)
