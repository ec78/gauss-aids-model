# printQuaidsWorkflow

## Purpose

Print a [quaidsWorkflowFit](quaidsWorkflowFit.md) result: model and
support tier, preflight summary, convergence and stability label, tests,
the evaluation point, shares and income elasticities with classical and
robust SEs, the price-elasticity matrices, and the welfare scenario when
there is one.

## Format

```gauss
printQuaidsWorkflow(wfOut);
printQuaidsWorkflow(wfOut, seType="robust");
```

## Parameters

- `wfOut` (*`quaidsWorkflowOut` structure*) - from `quaidsWorkflowFit`,
  [quaidsSurveyWorkflowFit](quaidsSurveyWorkflowFit.md) or
  [quaidsWorkflowScenarioFit](quaidsWorkflowScenarioFit.md).
- `seType` (*OPTIONAL keyword, default `"classical"`*) - `"classical"` or
  `"robust"`: the SEs under the price-elasticity matrices. Shares, income
  elasticities and welfare always show both.

## Returns

Nothing. Prints to the output window.

## Remarks

If the fit did not converge, the report stops after the tests: the
workflow computed no shares, elasticities or robust SEs. If preflight
found a hard problem, the report says so; run
[printQuaidsPreflight](printQuaidsPreflight.md) for details.

The workflow keeps `bestB`/`bestV` but no coefficient tables; for those,
fit with [quaidsFit](quaidsFit.md) and call
[printQuaids](printQuaids.md).

Goods print as `wfOut.wnam` (`W1..Wn` by default). To name them, set
`wfOut.wnam = quaidsNameVector(names);` first
([quaidsNameVector](quaidsNameVector.md)).

The robust SEs are the closed-form sandwich of
[quaidsRobustFit](quaidsRobustFit.md), with its caveats.

## Examples

```gauss
aCtl = quaidsControlCreate();
aCtl.linear = 1;
aCtl.maxiter = 1;                         // LA-AIDS (Stable)
wfOut = quaidsWorkflowFit(w, intcpt, prices, totexp, instr, aCtl);
wfOut.wnam = quaidsNameVector("Food" $| "Housing" $| "Transport" $| "Other");
printQuaidsWorkflow(wfOut, seType="robust");
```

## Source

`quaidspost.src`

## See Also

[quaidsWorkflowFit](quaidsWorkflowFit.md), [quaidsWorkflowTier](quaidsWorkflowTier.md), [printQuaidsElas](printQuaidsElas.md), [ptTablesFromQuaidsWorkflowV](ptTablesFromQuaidsWorkflowV.md)
