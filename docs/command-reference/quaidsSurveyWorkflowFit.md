# quaidsSurveyWorkflowFit

## Purpose

Runs the applied workflow with `weight` fitting the estimator itself, and
recomputes predicted shares and elasticities at a sampling-weighted
evaluation point.

## Format

```gauss
wfOut = quaidsSurveyWorkflowFit(w, intcpt, prices, totexp, instr, aCtl, weight=sampwt);
wfOut = quaidsSurveyWorkflowFit(w, intcpt, prices, totexp, instr, aCtl, weight=sampwt, clusterId=householdId);
```

## Parameters

- `w`, `intcpt`, `prices`, `totexp`, `instr`, `aCtl` - same as
  [quaidsWorkflowFit](quaidsWorkflowFit.md).
- `weight` (*keyword, Tx1 vector, required*) - nonnegative sampling-weight
  vector, passed as `weight=`, like every other weighted procedure. The
  total weight must be positive. Zero weights are allowed. Required: this
  is the entire purpose of this proc, so a call without `weight=` stops
  with `quaidsSurveyWorkflowFit: weight= is required ...` (the project's
  "never silently guess an inference-affecting parameter" precedent). The
  0.7.0 positional form, the weight seventh
  (`quaidsSurveyWorkflowFit(w, intcpt, prices, totexp, instr, aCtl, sampwt)`),
  still works with the same result through `0.x`; it cannot print a
  notice (GAUSS does not tell a procedure how an argument was passed), so
  move to `weight=`. This weight
  does double duty: it is forwarded into
  [quaidsWorkflowFit](quaidsWorkflowFit.md)'s own optional `weight`
  argument (so the estimator itself, not just the evaluation point, is
  fit under this weighting), *and* it also computes the weighted
  evaluation point -- see Remarks.
- `clusterId` (*OPTIONAL keyword argument, default `0`*) - same as
  [quaidsWorkflowFit](quaidsWorkflowFit.md).

## Returns

Returns the same `quaidsWorkflowOut` structure as
[quaidsWorkflowFit](quaidsWorkflowFit.md), with these differences:

- `bestB`/`bestV` (and every other core-fit field) reflect the WEIGHTED
  estimator -- exactly what a direct
  `quaidsWorkflowFit(..., weight)` call would produce.
  `weighted`/`weightSum`/`effN` are also filled from that weighted fit.
- `evalIntcpt`, `evalPrices`, and `evalTotexp` are the sampling-weighted
  means of the intercept block, prices, and total expenditure.
- `shares`, `incomeElas`, `priceElas`, `compPriceElas`, and their classical
  delta-method standard errors are recomputed at that weighted evaluation
  point, using the weighted `bestB`/`bestV` above.
- If robust/cluster-robust post-estimation is available, the robust
  shares/elasticity standard errors are also recomputed at the weighted
  evaluation point.
- Survey metadata fields are filled: `surveyWeighted`,
  `surveyWeightValid`, `surveyWeightSum`, `surveyWeightNPositive`,
  `surveyWeightMin`, and `surveyWeightMax`.
- Stability fields (`stabilityStatus`, `stabilityLabel`,
  `stabilityEstablished`, always `0`) are the cheap-tier echo of
  [quaidsWorkflowFit](quaidsWorkflowFit.md), computed on the weighted fit.
  A weighted fit is outside the stability diagnostic's evidence; the
  opt-in [quaidsStabilityMultiStart](quaidsStabilityMultiStart.md) reports
  `PROBE-FAILED` (`startStable = 0`) for any weighted call.

## Remarks

`weight` fits the underlying `quaidsFit()` estimator itself (forwarded
into [quaidsWorkflowFit](quaidsWorkflowFit.md)'s own optional `weight`
argument), not just the post-estimation evaluation point -- `bestB` is
not identical to an unweighted `quaidsWorkflowFit()` call for a
non-uniform `weight`. A uniform weight (e.g. `ones(nobs,1)`) reproduces
the unweighted fit exactly.

Use this when household- or person-level microdata should both fit a
sampling-weighted estimator and report population-representative
post-estimation summaries at the same weighted point. Strata, PSUs and a
finite-population correction (FPC) enter only the design-based SE
(`seDesign`) of distributional incidence tables
([quaidsSurveyDesignCreate](quaidsSurveyDesignCreate.md)); the parameter
estimates and their covariance support sampling weights, clusters
(`clusterId`) and replicate weights
([quaidsReplicateWeightFit](quaidsReplicateWeightFit.md)), but not strata
or FPC. See `weight`'s own [quaidsFit](quaidsFit.md) documentation for
what "weighted" means here.

Invalid weights fail fast with a clear diagnostic.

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
wfSurvey = quaidsSurveyWorkflowFit(w, intcpt, prices, totexp, instr, aCtl, weight=sampwt);

if wfSurvey.postValid;
    print wfSurvey.evalTotexp;
    print wfSurvey.shares;
    print wfSurvey.incomeElas;
endif;
```

## Source

`quaidssurvey.src`

## See Also

[quaidsWorkflowFit](quaidsWorkflowFit.md),
[quaidsWorkflowWelfareFit](quaidsWorkflowWelfareFit.md),
[quaidsStabilityDiagnostics](quaidsStabilityDiagnostics.md),
[quaidsSharesFit](quaidsSharesFit.md), [quaidsElasFit](quaidsElasFit.md),
[quaidsRobustCovariance](quaidsRobustCovariance.md)
