# quaidsScenarioWorkflowFit

## Purpose

Applied entry point of the distributional scenario engine: fits the model
on a survey sample with the survey weight as the estimator weight, refuses
to continue if the fit did not converge, evaluates every household of the
estimation sample under a scenario, and returns the household results and
the incidence table with `seParam` from `bestV` and, separately, from the
robust covariance. Prints nothing; see
[printQuaidsScenarioWorkflow](printQuaidsScenarioWorkflow.md).

## Format

```gauss
scOut = quaidsScenarioWorkflowFit(w, intcpt, prices, totexp, instr, aCtl, sc, des, grp, clusterId=des.psu);
scOut = quaidsScenarioWorkflowFit(w, intcpt, prices, totexp, instr, aCtl, sc, des, grp, clusterId=0);
```

## Parameters

- `w`, `intcpt`, `prices`, `totexp`, `instr`, `aCtl` - the estimation
  sample and control, as in [quaidsWorkflowFit](quaidsWorkflowFit.md)
  (`prices` are absolute log prices). Exogenous-expenditure mode is
  whatever `aCtl` selects.
- `sc` (*`quaidsScenario` structure*) - the scenario, from
  [quaidsScenarioPrice](quaidsScenarioPrice.md) or the other builders.
  It is applied to each household's own `prices`.
- `des` (*`quaidsSurveyDesign` structure*) - from
  [quaidsSurveyDesignCreate](quaidsSurveyDesignCreate.md); `des.weight`
  (`H x 1`, `H = rows(w)`) is both the estimator weight and the expansion
  weight of the aggregation.
- `grp` (*matrix*) - `H x 1` group codes or scalar `0`.
- `clusterId` (*keyword*, optional) - `H x 1` cluster identifiers for the
  cluster-robust (CR1) covariance behind `incRobust`, usually
  `clusterId=des.psu`; `0` gives HC1. **Omitted** (the default, internally
  the string `"default"`): HC1, exactly as in 0.7.0, even when `des.psu`
  holds PSU codes. That default is deprecated: from 1.0.0 an omitted
  `clusterId` clusters on `des.psu` when it is set. Until then, a call
  without `clusterId=` on a design with PSUs prints one note per session
  (`NOTE: quaidsScenarioWorkflowFit() without clusterId= gives HC1 SEs that
  ignore des.psu; ...`); pass `clusterId=des.psu` or `clusterId=0` to
  choose explicitly and silence it. Any other string stops with an error.

## Returns

`scOut` is a `quaidsScenarioWorkflowOut` structure:

- `model`, `tier`, `expenditureMode`, `converged`, `postValid`,
  `stabilityStatus`, `stabilityLabel`, `nobs`, `bestB`, `bestV` - echoed
  from the underlying [quaidsWorkflowFit](quaidsWorkflowFit.md) call (the
  stability fields are its cheap-tier echo, never an established
  stability).
- `robustValid` - `1` when the robust covariance was computed.
- `hw` - `quaidsHHWelfareOut`, as from
  [quaidsHouseholdWelfareFit](quaidsHouseholdWelfareFit.md).
- `inc` - `quaidsIncidenceOut` with `seParam` from `bestV`
  (`seParamSource = "bestV"`) and `seDesign`.
- `incRobust` - the same table with `seParam` from the robust (HC1 or
  cluster-robust) covariance (`seParamSource = "robust"`); identical to
  `inc` without `seParam` when `robustValid = 0`.

## Remarks

The call stops with a clear message when the base fit has
`postValid /= 1` (did not converge): no scenario is evaluated on a
non-converged fit (`tests/guard_error_cases/scenario_workflow_nonconverged.e`).
Convergence is necessary, not sufficient: iterated AIDS and QUAIDS stay
Experimental, and the welfare numbers are only as reliable as the fit.

The estimation sample is also the welfare sample, evaluated at its own
prices. To evaluate a scenario on another sample, or at other base
prices, use [quaidsWelfareIncidenceFit](quaidsWelfareIncidenceFit.md)
with the fitted `bestB`/`bestV`.

The strata, PSU and FPC in `des` enter `seDesign` only; the parameter
covariance is the usual weighted (and optionally clustered) one. For
LA-AIDS keep `aCtl.alpha0 = 0` (see
[quaidsHouseholdWelfareFit](quaidsHouseholdWelfareFit.md)).

Validation (`tests/quaids_scenario_workflow_test.e`): the fit equals
`quaidsFit()` with `des.weight` as the weight; the household welfare
equals the hand-run steps; the robust `seParam` equals
`quaidsWelfareIncidenceFit()` on the workflow's robust covariance;
`seDesign` does not depend on the parameter covariance.

## Examples

```gauss
aCtl = quaidsSetModel(quaidsControlCreate(), "la-aids");   // LA-AIDS (Stable)
sc  = quaidsScenarioAdValorem("VAT 20% on food", zeros(1, 4), 0.2~0~0~0);
des = quaidsSurveyDesignCreate(weight);
des.strata = stratum;
des.psu = psu;
grp = quaidsWeightedQuantileGroups(totexp, weight, 5);
scOut = quaidsScenarioWorkflowFit(w, intcpt, prices, totexp, instr, aCtl, sc, des, grp, clusterId=des.psu);
call printQuaidsScenarioWorkflow(scOut);
```

## Source

`quaidsscenario.src`

## See Also

[printQuaidsScenarioWorkflow](printQuaidsScenarioWorkflow.md),
[quaidsWelfareIncidenceFit](quaidsWelfareIncidenceFit.md),
[quaidsWorkflowFit](quaidsWorkflowFit.md),
[quaidsWorkflowWelfareFit](quaidsWorkflowWelfareFit.md),
[quaidsSurveyWorkflowFit](quaidsSurveyWorkflowFit.md)
