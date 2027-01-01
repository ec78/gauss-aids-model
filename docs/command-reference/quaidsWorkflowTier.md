# quaidsWorkflowTier

## Purpose

The support tier of a [quaidsWorkflowFit](quaidsWorkflowFit.md) result:
`"Stable"` or `"Experimental"`.

## Format

```gauss
tier = quaidsWorkflowTier(wfOut);
```

## Parameters

- `wfOut` (*`quaidsWorkflowOut` structure*) - from `quaidsWorkflowFit`,
  [quaidsSurveyWorkflowFit](quaidsSurveyWorkflowFit.md) or
  [quaidsWorkflowScenarioFit](quaidsWorkflowScenarioFit.md).

## Returns

- `tier` (*string*) - `"Stable"` or `"Experimental"`.

## Remarks

The rule is the README tier table: `"Stable"` only for LA-AIDS
(`aCtl.linear = 1`, `aCtl.maxiter = 1`) in the default IV mode;
`"Experimental"` for Stone QUAIDS, iterated AIDS, QUAIDS and the exogenous
mode. The scenario engine
([quaidsScenarioWorkflowFit](quaidsScenarioWorkflowFit.md),
[quaidsWelfareIncidence](quaidsWelfareIncidence.md)) reports the same
tier in its `tier` field.

The tier describes the estimator, not this fit. An Experimental fit still
needs `converged == 1` and the
[stability diagnostic](quaidsStabilityDiagnostics.md) before use; a Stable
one still needs the data checks ([quaidsPreflight](quaidsPreflight.md)).

[printQuaidsWorkflow](printQuaidsWorkflow.md) prints it in its header.

## Examples

```gauss
wfOut = quaidsWorkflowFit(w, intcpt, prices, totexp, instr, aCtl);
print "" $+ wfOut.model $+ ", support tier " $+ quaidsWorkflowTier(wfOut);
```

## Source

`quaidspost.src`

## See Also

[quaidsTier](quaidsTier.md), [printQuaidsWorkflow](printQuaidsWorkflow.md), [quaidsWorkflowFit](quaidsWorkflowFit.md)
