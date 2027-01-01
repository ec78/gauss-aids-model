# quaidsPreflight

## Purpose

Runs an estimator-free preflight diagnostic pass on the raw QUAIDS/AIDS
inputs. It checks dimensions, finite values, share adding-up, zero/negative
shares, price/expenditure/instrument variation, first-stage IV strength,
basic design invertibility, cluster counts, and a simple convergence-risk
flag.

## Format

```gauss
pOut = quaidsPreflight(w, intcpt, prices, totexp, instr, aCtl);
pOut = quaidsPreflight(w, intcpt, prices, totexp, instr, aCtl, clusterId=householdId, weight=myWeight);
```

## Parameters

- `w`, `intcpt`, `prices`, `totexp`, `instr`, `aCtl` - same shapes and
  meaning as [quaidsFit](quaidsFit.md).
- `clusterId` (*OPTIONAL keyword argument, default `0`*) - scalar `0` for
  the heteroskedasticity-robust case, or a `Tx1` cluster-label vector.
- `weight` (*OPTIONAL keyword argument, default `0`*) - scalar `0`, or a
  `Tx1` vector, validated the same way [quaidsFit](quaidsFit.md)
  validates its own `weight` (finite, nonnegative, positive sum) and
  surfaced via `weightValid`/`weightSum`/`effN` below. An invalid weight
  is a hard preflight error, the same tier as an invalid `clusterId`.
  Scalar `0` is the only scalar sentinel; scalar nonzero weights are
  invalid. Both `clusterId` and `weight` are genuine GAUSS
  keyword-defaulted parameters -- omit either one entirely, or supply by
  name in any order.

## Returns

`pOut` is a `quaidsPreflightOut` structure. Key fields include:

- `ok`, `nErrors`, `nWarnings`.
- Data-shape and finite-value flags: `dimensionsOk`, `finiteOk`,
  `nonFiniteCount`.
- Share diagnostics: `shareAddOk`, `maxShareSumDev`, `zeroShareCount`,
  `negativeShareCount`.
- Variation diagnostics: `priceStd`, `minPriceStd`, `totexpStd`,
  `instrStd`, `minInstrStd`, and low-variation flags.
- Design/IV diagnostics: `designCols`, `designDf`, `designInvOk`,
  `ivDiagnosticsValid`, `ivFstat`, `ivPvf`, `ivPartialF`,
  `ivWeakThreshold`, `weakIV`.
- Cluster diagnostics: `clusterValid`, `nClusters`, `minClusterSize`,
  `singletonClusters`, `clusterWarning`.
- Weight diagnostics: `weightValid`, `weightSum` (sum of
  the raw weight vector, or `nobs` when unweighted), `effN` (Kish's
  effective sample size, `(sum w)^2 / sum(w^2)`; also `nobs` when
  unweighted).
- `convergenceRisk`: `0` low, `1` elevated, `2` high.

## Remarks

`quaidsPreflight()` is silent and does not fit the demand system. It is meant
to be run before [quaidsFit](quaidsFit.md), especially in applied scripts
where a bad input matrix or fragile design would otherwise surface later as
a numerical failure.

Hard errors for `ok` include dimension/control problems, non-finite data,
share adding-up failures, negative budget shares, singular first-stage
design, or invalid cluster labels. Warnings include zero shares, low
variation, weak first-stage IV diagnostics, few/singleton clusters, and
elevated convergence risk.

`ivFstat` is the overall first-stage F from the same internal first-stage
helper used by `quaidsFit()`. Since 0.7.0 `weakIV` is `ivPartialF <
ivWeakThreshold`: the classical excluded-instrument (partial) F (the one
[quaidsWeakIVFit](quaidsWeakIVFit.md) reports) against the Stock-Yogo 2SLS
10% maximal-size value for the number of instruments, or 10 beyond the
published table (`L > 30`). Before, it compared the overall F with 10,
which strong price effects can make large even when the instruments are
irrelevant. It is a screening diagnostic (the Stock-Yogo value is guidance
only for this control-function system), not a substitute for a full
weak-IV analysis.

In exogenous mode ([quaidsSetExpenditureMode](quaidsSetExpenditureMode.md))
with `instr = 0`, the IV checks are skipped and a warning is added
(exogeneity untested).

## Examples

```gauss
aCtl = quaidsControlCreate();
aCtl.linear = 1;
aCtl.maxiter = 1;   // LA-AIDS (Stable); set both switches

pOut = quaidsPreflight(w, intcpt, prices, totexp, instr, aCtl, clusterId=householdId);

if not pOut.ok;
    call printQuaidsPreflight(pOut);
    end;
endif;

qOut = quaidsFit(w, intcpt, prices, totexp, instr, aCtl);
```

## Source

`quaidsdiagnostics.src`

## See Also

[printQuaidsPreflight](printQuaidsPreflight.md),
[quaidsFit](quaidsFit.md), [quaidsWorkflowFit](quaidsWorkflowFit.md),
[quaidsRobustFit](quaidsRobustFit.md), [Data Preparation
Guide](../DATA_PREPARATION_GUIDE.md#8-minimum-sampledesign-size-and-recommended-preflight-checks)
