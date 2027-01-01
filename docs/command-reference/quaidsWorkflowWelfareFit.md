# quaidsWorkflowWelfareFit

## Purpose

Runs the default applied workflow with [quaidsWorkflowFit](quaidsWorkflowFit.md)
and adds exact compensating/equivalent variation for one explicit price-change
scenario at one point.

Called `quaidsWorkflowScenarioFit` before 0.8.0; that name is a deprecated
alias (same arguments and results, a one-time notice, removal in 1.0.0).
Which workflow?

| You want | Use |
| --- | --- |
| CV/EV at one point (for example the sample mean) for one price change | `quaidsWorkflowWelfareFit` |
| CV/EV for every household and an incidence table by group, with survey-design SEs | [quaidsScenarioWorkflowFit](quaidsScenarioWorkflowFit.md) |

## Format

```gauss
wfOut = quaidsWorkflowWelfareFit(w, intcpt, prices, totexp, instr, aCtl,
    intcptPt, pricesPt0, pricesPt1, totexpPt0);
wfOut = quaidsWorkflowWelfareFit(w, intcpt, prices, totexp, instr, aCtl,
    intcptPt, pricesPt0, pricesPt1, totexpPt0, clusterId=householdId, weight=myWeight);
```

## Parameters

- `w`, `intcpt`, `prices`, `totexp`, `instr`, `aCtl` - same as
  [quaidsWorkflowFit](quaidsWorkflowFit.md).
- `intcptPt` - intercept/control vector for the welfare scenario, including
  the leading constant.
- `pricesPt0` - base log-price vector.
- `pricesPt1` - new log-price vector.
- `totexpPt0` - base log total expenditure. Nominal expenditure is held fixed
  at this value when computing CV/EV.
- `clusterId` (*OPTIONAL keyword argument, default `0`*) - same as
  [quaidsWorkflowFit](quaidsWorkflowFit.md).
- `weight` (*OPTIONAL keyword argument, default `0`*) - same as
  [quaidsWorkflowFit](quaidsWorkflowFit.md). Scalar `0` is the only scalar
  sentinel; scalar nonzero weights are rejected. This proc's required
  scenario arguments (`intcptPt`, `pricesPt0`, `pricesPt1`, `totexpPt0`)
  precede `clusterId`/`weight` in the parameter list, since GAUSS requires
  every required (non-defaulted) parameter to precede any
  keyword-defaulted one.

## Returns

`wfOut` is the same `quaidsWorkflowOut` structure returned by
[quaidsWorkflowFit](quaidsWorkflowFit.md), including its compact preflight
diagnostic summary fields. Welfare scenario fields are filled when the base
fit converges:

- `welfareValid`
- `cv`, `ev`
- `seCV`, `seEV`
- `welfareRobustValid`, `seCVRobust`, `seEVRobust`
- `u0`, `u1`
- `scenarioIntcpt`, `scenarioPrices0`, `scenarioPrices1`,
  `scenarioTotexp0`

If the base fit does not converge, the workflow returns the core fit fields but
leaves `postValid`, `robustValid`, `postRobustValid`, `welfareValid`, and
`welfareRobustValid` equal to `0`.

The stability fields `stabilityStatus`, `stabilityLabel` and
`stabilityEstablished` (always `0`) are those of
[quaidsWorkflowFit](quaidsWorkflowFit.md): an additive echo of
[quaidsStabilityDiagnostics](quaidsStabilityDiagnostics.md) on the core fit.
Welfare results from an iterated model carry the same caveat: stability is
not established unless
[quaidsStabilityMultiStart](quaidsStabilityMultiStart.md) returns
`startStable = 1`.

## Remarks

This proc preserves `quaidsWorkflowFit()`'s shorter signature and makes the
welfare scenario explicit. The welfare fields are exactly the output of:

```gauss
wOut = quaidsWelfareFit(wfOut.bestB, wfOut.bestV,
    intcptPt, pricesPt0, pricesPt1, totexpPt0, aCtl);
```

When `wfOut.postRobustValid == 1`, robust/cluster-robust welfare standard
errors are also computed as:

```gauss
wOutR = quaidsWelfareFit(wfOut.robustBestB, wfOut.robustBestV,
    intcptPt, pricesPt0, pricesPt1, totexpPt0, aCtl);
```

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
wfOut = quaidsWorkflowFit(w, intcpt, prices, totexp, instr, aCtl);

pricesPt1 = wfOut.evalPrices;
pricesPt1[1] = pricesPt1[1] + ln(1.05);

wfScenario = quaidsWorkflowWelfareFit(w, intcpt, prices, totexp, instr, aCtl,
    wfOut.evalIntcpt, wfOut.evalPrices, pricesPt1, wfOut.evalTotexp);

if wfScenario.welfareValid;
    print wfScenario.cv wfScenario.seCV;
    print wfScenario.ev wfScenario.seEV;
endif;

if wfScenario.welfareRobustValid;
    print wfScenario.cv wfScenario.seCVRobust;
    print wfScenario.ev wfScenario.seEVRobust;
endif;
```

## Source

`quaidsworkflow.src`

## See Also

[quaidsWorkflowFit](quaidsWorkflowFit.md),
[quaidsWelfareFit](quaidsWelfareFit.md),
[quaidsStabilityDiagnostics](quaidsStabilityDiagnostics.md),
[quaidsRobustCovariance](quaidsRobustCovariance.md)
