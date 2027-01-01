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
  elasticities and welfare always show both when robust SEs exist. If
  `"robust"` is asked for and the workflow has no robust SEs
  (`wfOut.postRobustValid /= 1`), the report prints the classical ones and
  says so. Any other value is an error.

## Returns

Nothing. Prints to the output window.

## Remarks

**Demand-system tests are printed only for a converged fit.** Symmetry,
overidentification, the quadratic-term test and the expenditure-endogeneity
test read the estimated coefficients. The workflow can fill some of them
before it checks convergence, so for a fit that did not converge the
report prints "Not reported: the fit did not converge" and no statistic
or p-value. It then stops: the workflow computed no shares, elasticities
or robust SEs.

**The first stage is reported separately.** The excluded-instrument F and
partial R2 come from the first-stage regression alone, so they are valid
whether or not the demand system converged. They print under their own
"FIRST STAGE" heading when the workflow computed them.

When a test is not shown, the report says why:

| Line | Meaning |
| --- | --- |
| `Symmetry: not computed (homogeneity not imposed)` | `wfOut.homogeneous = 0` |
| `Symmetry: not available (the symmetry-constrained step failed to invert ...)` | homogeneity imposed, but the symmetry step failed (`wfOut.symValid = 0`); the fit reports the homogeneity-only estimate |
| `Overidentification: not defined in exogenous mode` | exogenous expenditure (no control function) |
| `Overidentification: not computed (exactly identified ...)` | IV with as many instruments as endogenous regressors |
| `Quadratic term: not applicable (linear model)` / `not computed (homogeneity imposed)` | LA-AIDS/AIDS; or QUAIDS with homogeneity imposed |

The overidentification statistic (`wfOut.overidFstat`, despite its name)
is a Wald quadratic form with a chi-square distribution on
`wfOut.overidDf = ninst - nu` degrees of freedom, and is printed as
`chi2(df)`. It is not an F statistic; F is used only for the first-stage
excluded-instrument test.

If preflight found a hard problem, the report says so; run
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
