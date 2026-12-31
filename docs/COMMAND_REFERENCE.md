# QUAIDS Command Reference

This command reference follows the standard GAUSS documentation pattern:
each user-facing procedure has a page with `Purpose`, `Format`,
`Parameters`, `Returns`, `Remarks`, `Examples`, `Source`, and `See Also`
sections.

## User Guides

- [Usage guide](USAGE_GUIDE.md)
- [Data preparation guide](DATA_PREPARATION_GUIDE.md)
- [Troubleshooting and interpretation guide](TROUBLESHOOTING_GUIDE.md)
- [Methodology notes](METHODOLOGY_NOTES.md)
- [Feature support matrix](FEATURE_SUPPORT_MATRIX.md)

## Control Struct

- [quaidsControlCreate](command-reference/quaidsControlCreate.md)
- [getDefaultQuaidsControl](command-reference/getDefaultQuaidsControl.md)
- [quaidsSetHomogeneity](command-reference/quaidsSetHomogeneity.md)
- [quaidsGetHomogeneity](command-reference/quaidsGetHomogeneity.md)
- [quaidsSetExpenditureMode](command-reference/quaidsSetExpenditureMode.md)
- [quaidsGetExpenditureMode](command-reference/quaidsGetExpenditureMode.md)

## Estimation

- [quaidsFit](command-reference/quaidsFit.md)
- [printQuaids](command-reference/printQuaids.md)
- [quaids](command-reference/quaids.md)
- [quaidsFull](command-reference/quaidsFull.md)
- [quaidsWorkflowFit](command-reference/quaidsWorkflowFit.md)
- [quaidsWorkflowScenarioFit](command-reference/quaidsWorkflowScenarioFit.md)
- [quaidsSurveyWorkflowFit](command-reference/quaidsSurveyWorkflowFit.md)

## Solution-Stability Diagnostics (iterated AIDS/QUAIDS)

Checks whether an iterated `quaidsFit()` result should be trusted. The cheap
tier reads the returned structure only and never establishes stability; the
opt-in multi-start tier refits from a fixed grid plus a criterion probe.
The held-out evaluation (PR-202 stage D5) failed the binding false-alarm
gate for QUAIDS (13/95 = 13.7% of correct fits flagged, above the 10%
ceiling; AIDS 2/159 = 1.3%), so iterated AIDS and QUAIDS stay Experimental
with no production claim. Neither tier proves correctness, uniqueness or global optimality.

- [quaidsStabilityDiagnostics](command-reference/quaidsStabilityDiagnostics.md)
- [quaidsStabilityMultiStart](command-reference/quaidsStabilityMultiStart.md)

## Expenditure Endogeneity and Weak Instruments (Experimental)

Log total expenditure is instrumented by default. These procedures report
the expenditure-endogeneity test (a system control-function
Durbin-Wu-Hausman Wald test on the `u` coefficients) and first-stage
weak-instrument statistics; the opt-in exogenous-expenditure mode is set
with [quaidsSetExpenditureMode](command-reference/quaidsSetExpenditureMode.md)
and always prints a warning. See
[Instrumental Variables (default) and Exogenous Mode](USAGE_GUIDE.md#instrumental-variables-default-and-exogenous-mode)
and `examples/15_exogenous_and_endogeneity.e`.

- [quaidsExogeneityTest](command-reference/quaidsExogeneityTest.md)
- [quaidsEndogeneityFit](command-reference/quaidsEndogeneityFit.md)
- [printQuaidsEndogeneity](command-reference/printQuaidsEndogeneity.md)
- [quaidsWeakIVFit](command-reference/quaidsWeakIVFit.md)
- [printQuaidsWeakIV](command-reference/printQuaidsWeakIV.md)

## Hypothesis Tests

- [quaidsHomogeneityTest](command-reference/quaidsHomogeneityTest.md)
- [quaidsJointTest](command-reference/quaidsJointTest.md)
- [quaidsQuadraticTest](command-reference/quaidsQuadraticTest.md)

## Time-Varying-Parameter Screening

A cheap, one-shot diagnostic for whether a fitted demand system's
coefficients show a linear trend over time -- **not** genuine time-varying-
parameter estimation, which is the optional Kalman-filter-based
[quaidsTVPFit](command-reference/quaidsTVPFit.md) module below. Useful as
a first, near-free check before investing in that much larger estimation
effort.

- [quaidsTrendFit](command-reference/quaidsTrendFit.md)
- [printQuaidsTrend](command-reference/printQuaidsTrend.md)

## Time-Varying-Parameter Estimation (optional, `sslib`)

Genuine time-varying-parameter AIDS estimation via a Kalman filter --
coefficients evolving as a random walk over time, rather than the
screening diagnostic above. Requires the separately-installed
[gauss-state-space](https://github.com/aptech/gauss-state-space) (`sslib`)
package; not a `library quaids;` dependency, so core estimation never
requires it. See
[Time-Varying-Parameter Estimation](../README.md#time-varying-parameter-estimation-optional-sslib)
in the README and `examples/14_tvp_aids_estimation.e` for a full runnable
example.

- [quaidsTVPFit](command-reference/quaidsTVPFit.md)
- [printQuaidsTVP](command-reference/printQuaidsTVP.md)
- [quaidsTVPControlCreate](command-reference/quaidsTVPControlCreate.md)
- [quaidsTVPStateToFullB](command-reference/quaidsTVPStateToFullB.md)
- [quaidsTVPElasFit](command-reference/quaidsTVPElasFit.md)
- [quaidsTVPDiagnostics](command-reference/quaidsTVPDiagnostics.md)
- [quaidsTVPMultiStartDiagnostics](command-reference/quaidsTVPMultiStartDiagnostics.md)

## Elasticities and Diagnostics

- [quaidsPreflight](command-reference/quaidsPreflight.md)
- [printQuaidsPreflight](command-reference/printQuaidsPreflight.md)
- [quaidsElasFit](command-reference/quaidsElasFit.md)
- [printQuaidsElas](command-reference/printQuaidsElas.md)
- [quaidsElas](command-reference/quaidsElas.md)
- [quaidsSharesFit](command-reference/quaidsSharesFit.md)
- [printQuaidsShares](command-reference/printQuaidsShares.md)
- [quaidsSlutzky](command-reference/quaidsSlutzky.md)

## Welfare Analysis

- [quaidsWelfareFit](command-reference/quaidsWelfareFit.md)
- [printQuaidsWelfare](command-reference/printQuaidsWelfare.md)

## Distributional Welfare and Incidence

Household-level exact CV/EV under price and tax scenarios, with first- and
second-order approximations, survey-weighted incidence tables by group,
and two uncertainty components reported separately and never added:
`seParam` (delta method) and `seDesign` (strata, PSU and FPC
linearization). Not established: coverage of any interval, or reliability
beyond the underlying fit's tier. See the
[methodology notes](METHODOLOGY_NOTES.md#distributional-welfare-and-incidence).

- [quaidsScenarioPrice](command-reference/quaidsScenarioPrice.md)
- [quaidsScenarioAdValorem](command-reference/quaidsScenarioAdValorem.md)
- [quaidsScenarioSpecific](command-reference/quaidsScenarioSpecific.md)
- [quaidsScenarioNewPrices](command-reference/quaidsScenarioNewPrices.md)
- [quaidsScenarioApply](command-reference/quaidsScenarioApply.md)
- [quaidsHouseholdWelfareFit](command-reference/quaidsHouseholdWelfareFit.md)
- [quaidsWeightedQuantileGroups](command-reference/quaidsWeightedQuantileGroups.md)
- [quaidsSurveyDesignCreate](command-reference/quaidsSurveyDesignCreate.md)
- [quaidsWelfareIncidence](command-reference/quaidsWelfareIncidence.md)
- [quaidsWelfareIncidenceFit](command-reference/quaidsWelfareIncidenceFit.md)
- [printQuaidsIncidence](command-reference/printQuaidsIncidence.md)
- [quaidsScenarioWorkflowFit](command-reference/quaidsScenarioWorkflowFit.md)
- [printQuaidsScenarioWorkflow](command-reference/printQuaidsScenarioWorkflow.md)

## Zero Budget Share Correction

- [quaidsZeroFit](command-reference/quaidsZeroFit.md)
- [printQuaidsZero](command-reference/printQuaidsZero.md)

## Robust and Cluster-Robust Standard Errors

- [quaidsRobustFit](command-reference/quaidsRobustFit.md)
- [quaidsRobustCovariance](command-reference/quaidsRobustCovariance.md)
- [printQuaidsRobust](command-reference/printQuaidsRobust.md)
- [quaidsRobustBootstrapFit](command-reference/quaidsRobustBootstrapFit.md)
- [quaidsRobustBootstrapCovariance](command-reference/quaidsRobustBootstrapCovariance.md)
- [printQuaidsRobustBootstrap](command-reference/printQuaidsRobustBootstrap.md)

## Replicate-Weight Standard Errors

- [quaidsReplicateWeightFit](command-reference/quaidsReplicateWeightFit.md)
- [printQuaidsReplicateWeight](command-reference/printQuaidsReplicateWeight.md)

## Curvature Imposition (optional, requires `optmt`)

`src/quaidscurvature.src` is **not** listed in `package.json`'s `src`
array and is not loaded by `library quaids;` -- it has a hard compile-time
dependency on the `optmt` package's struct types, and core estimation
(`quaidsFit`, elasticities, welfare, zero-share correction, robust/
replicate-weight standard errors, the applied workflow) needs no external
package at all. A caller who wants curvature imposition `#include`s
`src/quaidscurvature.src` directly, after loading both `quaids` and
`optmt`:

```gauss
library optmt, quaids;
#include quaidscurvature.src
```

See [`docs/public-api.json`](public-api.json)'s `optional_modules` entry
and the
[Imposing Curvature section of the usage guide](USAGE_GUIDE.md#imposing-curvature-diewert-wales).

- [quaidsCurvatureFit](command-reference/quaidsCurvatureFit.md)
- [printQuaidsCurvature](command-reference/printQuaidsCurvature.md)
- [quaidsCurvatureBootstrapFit](command-reference/quaidsCurvatureBootstrapFit.md)
- [printQuaidsCurvatureBootstrap](command-reference/printQuaidsCurvatureBootstrap.md)
- [quaidsCurvatureBootstrapCI](command-reference/quaidsCurvatureBootstrapCI.md)

## Reporting (optional, requires `pubtable`)

`src/pubtable_quaids.src` is **not** listed in `package.json`'s `src`
array and is not loaded by `library quaids;` -- it has a hard compile-time
dependency on the `pubtable` package's struct types. A caller who wants
these procs `#include`s `src/pubtable_quaids.src` directly, after loading
both `quaids` and `pubtable`. See
[pubtable_quaids.src's own header comment](../src/pubtable_quaids.src) and
the [Reporting section of the usage guide](USAGE_GUIDE.md#reporting-pubtable).

- [ptModelFromQuaids](command-reference/ptModelFromQuaids.md)
- [ptFromQuaids](command-reference/ptFromQuaids.md)
- [ptModelFromQuaidsElas](command-reference/ptModelFromQuaidsElas.md)
- [ptFromQuaidsElas](command-reference/ptFromQuaidsElas.md)
- [ptTablesFromQuaidsElas](command-reference/ptTablesFromQuaidsElas.md)
- [ptTablesFromQuaidsWorkflow](command-reference/ptTablesFromQuaidsWorkflow.md)
- [ptFromQuaidsFamily](command-reference/ptFromQuaidsFamily.md)

## Compatibility (Deprecated)

Retained callable through the `0.x` series (not removed before `1.0.0`)
but not part of the supported API for new code -- see the
[compatibility policy](../README.md#compatibility-policy) and
[`docs/public-api.json`](public-api.json).

- [quaidsElas_](command-reference/quaidsElas_.md) -- use
  [quaidsElasFit](command-reference/quaidsElasFit.md) instead.
