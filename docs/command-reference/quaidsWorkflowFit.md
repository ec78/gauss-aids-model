# quaidsWorkflowFit

## Purpose

Runs the default applied workflow in one silent call: fit the demand system
with [quaidsFit](quaidsFit.md), echo a compact
[quaidsPreflight](quaidsPreflight.md) diagnostic summary, evaluate predicted
shares and elasticities at the sample mean, and compute robust or
cluster-robust standard errors when the base fit converges.

## Format

```gauss
wfOut = quaidsWorkflowFit(w, intcpt, prices, totexp, instr, aCtl);
wfOut = quaidsWorkflowFit(w, intcpt, prices, totexp, instr, aCtl, clusterId=householdId, weight=myWeight);
```

## Parameters

- `w`, `intcpt`, `prices`, `totexp`, `instr`, `aCtl` - same as
  [quaidsFit](quaidsFit.md).
- `clusterId` (*OPTIONAL keyword argument, default `0`*) - same as
  [quaidsRobustFit](quaidsRobustFit.md): scalar `0` for
  heteroskedasticity-robust standard errors, or a `Tx1` cluster-label
  vector.
- `weight` (*OPTIONAL keyword argument, default `0`*) - an
  estimator-level sampling weight, forwarded unchanged into this proc's
  own [quaidsFit](quaidsFit.md), [quaidsPreflight](quaidsPreflight.md),
  and [quaidsRobustFit](quaidsRobustFit.md)/
  [quaidsRobustCovariance](quaidsRobustCovariance.md) calls. Omit, or
  pass scalar `0`, for the unweighted workflow. Scalar `0` is the only
  scalar sentinel; scalar nonzero weights are rejected. **Distinct from**
  [quaidsSurveyWorkflowFit](quaidsSurveyWorkflowFit.md)'s own `weight`
  argument, which additionally recomputes the post-estimation evaluation
  point -- see that page and the field note on `surveyWeighted` below.

## Returns

`wfOut` is a `quaidsWorkflowOut` structure containing:

- Core fit metadata and coefficient blocks copied from `quaidsOut`:
  `model`, `converged`, `iterations`, `finalErr`, `b`, `v`, `bS`, `vS`,
  `bestB`, `bestV`, `symValid`, and `overidValid`.
- Estimator weight diagnostics, echoed from `quaidsOut`:
  `weighted`, `weightSum`, `effN`. **Not the same as `surveyWeighted`
  below** -- these reflect the `weight` argument passed to this proc
  itself (or omitted).
- Compact preflight diagnostics copied from `quaidsPreflightOut`:
  `preflightOk`, `preflightErrors`, `preflightWarnings`,
  `preflightConvergenceRisk`, `preflightShareAddOk`,
  `preflightMaxShareSumDev`, `preflightZeroShareCount`,
  `preflightNegativeShareCount`, `preflightDesignInvOk`,
  `preflightIVValid`, `preflightIVFstat`, `preflightWeakIV`,
  `preflightClusterValid`, `preflightNClusters`,
  `preflightMinClusterSize`, `preflightSingletonClusters`,
  `preflightWeightValid`, `preflightWeightSum`, `preflightEffN`.
- Restriction/model-choice summaries:
  `symStat`, `symPval`, `symDf`, `symReject05`, `overidFstat`,
  `overidPvf`, `overidDf`, `overidReject05`, `quadraticValid`,
  `quadraticStat`, `quadraticPval`, `quadraticDf`, `quadraticReject05`.
  The quadratic summary is filled only for unconstrained QUAIDS fits
  (`aCtl.linear=0`, `quaidsSetRestrictions(aCtl, "none")`), matching
  [quaidsQuadraticTest](quaidsQuadraticTest.md)'s own contract.
- Evaluation point fields: `evalIntcpt`, `evalPrices`, `evalTotexp`, all set
  to the sample mean used for post-estimation.
- Survey workflow metadata fields: `surveyWeighted`, `surveyWeightValid`,
  `surveyWeightSum`, `surveyWeightNPositive`, `surveyWeightMin`, and
  `surveyWeightMax`. In `quaidsWorkflowFit()` these indicate an unweighted
  workflow (`surveyWeighted = 0`) and otherwise remain missing; use
  [quaidsSurveyWorkflowFit](quaidsSurveyWorkflowFit.md) to fill them.
- Mean-point predicted shares: `shares`, `sharesSE`, `sharesV`.
- Mean-point elasticities: `incomeElas`, `incomeElasSE`, `priceElas`,
  `priceElasSE`, `compPriceElas`, `compPriceElasSE`.
- Robust/cluster-robust coefficient outputs: `robustB`, `robustV`,
  `robustSE`, `robustNClusters`, plus `robustBestB`/`robustBestV`, the
  same robust/cluster-robust covariance expanded into the full
  `qOut.bestB` basis for post-estimation.
- Robust/cluster-robust post-estimation standard errors:
  `sharesRobustSE`, `sharesRobustV`, `incomeElasRobustSE`,
  `priceElasRobustSE`, and `compPriceElasRobustSE`. Point estimates are
  the same as the classical `shares`, `incomeElas`, `priceElas`, and
  `compPriceElas` fields; only the covariance basis changes.
- Welfare scenario outputs are present in the struct but left missing by
  `quaidsWorkflowFit()`: `welfareValid`, `cv`, `ev`, `seCV`, `seEV`,
  `u0`, `u1`, `scenarioIntcpt`, `scenarioPrices0`, `scenarioPrices1`,
  `scenarioTotexp0`, `welfareRobustValid`, `seCVRobust`, and
  `seEVRobust`. Use
  [quaidsWorkflowWelfareFit](quaidsWorkflowWelfareFit.md) to fill them.
- Flags: `postValid`, `robustValid`, and `postRobustValid`, equal to `1`
  only when the base `quaidsFit()` converged and the corresponding
  products were computed.
- Stability (0.6.0, additive): `stabilityStatus` and `stabilityLabel` are
  the status code and label of
  [quaidsStabilityDiagnostics](quaidsStabilityDiagnostics.md) run on the
  core fit (`7`/`NOT-ITERATED` for LA-AIDS). `stabilityEstablished` is
  always `0`: the workflow runs only that cheap tier, which never
  establishes stability.

## Remarks

This is a workflow convenience layer, not a new estimator. It deliberately
composes existing public procs so the numerical results match the explicit
manual sequence:

1. `pOut = quaidsPreflight(...)`
2. `qOut = quaidsFit(...)`
3. `sharesOut = quaidsSharesFit(qOut.bestB, qOut.bestV, mean point, aCtl)`
4. `elasOut = quaidsElasFit(qOut.bestB, qOut.bestV, mean point, aCtl)`
5. `rOut = quaidsRobustFit(qOut, w, prices, totexp, aCtl, clusterId)`
6. `{ bR, vR } = quaidsRobustCovariance(qOut, rOut, aCtl)`, followed by
   robust-covariance calls to `quaidsSharesFit()` and `quaidsElasFit()`

The preflight summary is diagnostic and non-gating. `quaidsWorkflowFit()`
still calls `quaidsFit()` so existing workflow behavior is unchanged. If
you want to stop before estimation on bad inputs, call `quaidsPreflight()`
directly and check `pOut.ok` before calling the workflow.

If `qOut.converged /= 1`, the workflow returns the core fit fields but leaves
post-estimation fields missing and sets `postValid = robustValid =
postRobustValid = 0`.

**Stability is not established by this workflow.** `postValid = 1` means
only that the core fit converged. For iterated AIDS and QUAIDS a converged
fit can still be a wrong fixed point. The workflow always runs the cheap,
struct-only stability tier and echoes its result in `stabilityStatus` and
`stabilityLabel`; a status other than `0` (`NO-CAUTION`) or `7`
(`NOT-ITERATED`) is a visible sign the fit should not be used as is. Even
`NO-CAUTION` is not evidence of correctness: treat the post-estimation
blocks as **stability not established** unless you also run the opt-in
[quaidsStabilityMultiStart](quaidsStabilityMultiStart.md) on the same data
and control structure and it returns `startStable = 1` (itself only "no
instability observed on a fixed grid"; its held-out false-alarm gate
(at most 10% of correct fits flagged) failed for QUAIDS, see that page).
The echo is additive: `postValid` and every other field behave exactly as
in 0.5.0.

For a one-call workflow that also computes CV/EV for a price-change scenario,
use [quaidsWorkflowWelfareFit](quaidsWorkflowWelfareFit.md).

For a one-call workflow that both fits a genuinely sampling-weighted
estimator and evaluates shares/elasticities at a sampling-weighted
microdata point, use
[quaidsSurveyWorkflowFit](quaidsSurveyWorkflowFit.md). That helper's
`weight` argument does double duty: it is forwarded into this proc's own
`weight` argument (fitting the estimator) *and* used to recompute the
representative evaluation point.

**Expenditure-endogeneity test and weak-IV summary (reported by
default, Experimental).** In both expenditure modes the returned
`quaidsWorkflowOut` also carries `expenditureMode` (`"iv"` or
`"exogenous"`), `endogTestValid`, `endogTestStat`, `endogTestPval`,
`endogTestDf`, `endogTestReject05` (`endogTestPval < 0.05`, missing if not
valid), and the first-stage `ivPartialF`, `ivRobustF` (HC1, or CR1 with
`clusterId`), `ivPartialRsq` and `ivWeak10Size` (classical partial F below
the Stock-Yogo 10% maximal-size value; guidance only). In IV mode the test
uses the workflow's own IV fit; in exogenous mode
([quaidsSetExpenditureMode](quaidsSetExpenditureMode.md)) it uses an auxiliary IV fit, and the exogenous-mode warning is
printed once per call. Without instruments (`instr = 0`, exogenous mode
only) these fields are missing. `endogRobustStat`/`endogRobustPval` are
always missing in this release and `endogRobustReason` says why (the
robust endogeneity Wald is not reported). See
[quaidsEndogeneityFit](quaidsEndogeneityFit.md) for the same numbers in
one call.

## Examples

```gauss
aCtl = quaidsControlCreate();
aCtl.linear = 0;
aCtl.maxiter = 100;
aCtl = quaidsSetRestrictions(aCtl, "homogeneity+symmetry");

wfOut = quaidsWorkflowFit(w, intcpt, prices, totexp, instr, aCtl);

print "Stability (cheap tier): " $+ wfOut.stabilityLabel;
if wfOut.stabilityEstablished == 0;
    print "STABILITY NOT ESTABLISHED by multi-start.";
endif;

if wfOut.postValid;
    print wfOut.shares;
    print wfOut.incomeElas;
endif;

if wfOut.postRobustValid;
    print wfOut.sharesRobustSE;
    print wfOut.priceElasRobustSE;
endif;
```

With an estimator-level sampling weight:

```gauss
wfWeighted = quaidsWorkflowFit(w, intcpt, prices, totexp, instr, aCtl, weight=weight);
print wfWeighted.weighted wfWeighted.weightSum wfWeighted.effN;
```

## Source

`quaidsworkflow.src`

## See Also

[quaidsWorkflowWelfareFit](quaidsWorkflowWelfareFit.md),
[quaidsSurveyWorkflowFit](quaidsSurveyWorkflowFit.md),
[quaidsStabilityDiagnostics](quaidsStabilityDiagnostics.md),
[quaidsStabilityMultiStart](quaidsStabilityMultiStart.md),
[quaidsFit](quaidsFit.md), [quaidsSharesFit](quaidsSharesFit.md),
[quaidsElasFit](quaidsElasFit.md), [quaidsRobustFit](quaidsRobustFit.md),
[quaidsRobustCovariance](quaidsRobustCovariance.md),
[quaidsPreflight](quaidsPreflight.md)
