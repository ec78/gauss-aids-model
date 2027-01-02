# QUAIDS Command Reference

This command reference follows the standard GAUSS documentation pattern:
each user-facing procedure has a page with `Purpose`, `Format`,
`Parameters`, `Returns`, `Remarks`, `Examples`, `Source`, and `See Also`
sections.

## Start Here: Task to Procedure

| I want to... | Use | Example |
| --- | --- | --- |
| Fit a first model from my own data, with checks | [quaidsWorkflowFit](command-reference/quaidsWorkflowFit.md) + [printQuaidsWorkflow](command-reference/printQuaidsWorkflow.md) (or [quaidsFit](command-reference/quaidsFit.md) + [printQuaids](command-reference/printQuaids.md)); set the model with [quaidsControlCreate](command-reference/quaidsControlCreate.md) | `examples/00`, `01`, `12` |
| Choose a model and know its reliability | [quaidsControlCreate](command-reference/quaidsControlCreate.md) and [quaidsSetModel](command-reference/quaidsSetModel.md) (`"la-aids"`, or `linear`, `maxiter`); [quaidsTier](command-reference/quaidsTier.md); [support tiers](../README.md#model--feature-support-tiers) | `examples/01` |
| Check my data before fitting | [quaidsPreflight](command-reference/quaidsPreflight.md) | `examples/03` |
| Elasticities and predicted shares with SEs | [quaidsElasFit](command-reference/quaidsElasFit.md), [quaidsSharesFit](command-reference/quaidsSharesFit.md) at the point from [quaidsEvalPoint](command-reference/quaidsEvalPoint.md); Slutzky matrix with SEs: [quaidsSlutzkyFit](command-reference/quaidsSlutzkyFit.md), [quaidsSlutzkySampleFit](command-reference/quaidsSlutzkySampleFit.md) | `examples/05` |
| Welfare (CV/EV) for a price change | [quaidsWelfareFit](command-reference/quaidsWelfareFit.md) (one point), [quaidsWorkflowWelfareFit](command-reference/quaidsWorkflowWelfareFit.md) | `examples/06`, `12` |
| Distributional tax scenario with survey weights | [quaidsScenarioWorkflowFit](command-reference/quaidsScenarioWorkflowFit.md) | `examples/16` |
| Robust, cluster, bootstrap or replicate-weight SEs | [quaidsRobustFullFit](command-reference/quaidsRobustFullFit.md) (or [quaidsRobustFit](command-reference/quaidsRobustFit.md)), [quaidsRobustBootstrapFit](command-reference/quaidsRobustBootstrapFit.md), [quaidsReplicateWeightFit](command-reference/quaidsReplicateWeightFit.md) | `examples/08`, `09`, `11` |
| Zero budget shares | [quaidsZeroFit](command-reference/quaidsZeroFit.md) | `examples/07` |
| Test homogeneity, symmetry or the quadratic term | [quaidsHomogeneityTest](command-reference/quaidsHomogeneityTest.md), [quaidsJointTest](command-reference/quaidsJointTest.md), [quaidsQuadraticTest](command-reference/quaidsQuadraticTest.md) | `examples/04` |
| Endogenous expenditure and instrument strength | [quaidsEndogeneityFit](command-reference/quaidsEndogeneityFit.md), [quaidsAddEndogTest](command-reference/quaidsAddEndogTest.md), [quaidsWeakIVFit](command-reference/quaidsWeakIVFit.md) | `examples/15` |
| Diagnose a suspicious iterated fit | [quaidsStabilityDiagnostics](command-reference/quaidsStabilityDiagnostics.md), [quaidsStabilityMultiStart](command-reference/quaidsStabilityMultiStart.md); [Troubleshooting guide](TROUBLESHOOTING_GUIDE.md) | `examples/01` |
| Publication tables | [ptFromQuaids](command-reference/ptFromQuaids.md), [ptFromQuaidsV](command-reference/ptFromQuaidsV.md) (robust SEs) and the other `pubtable` adapters below | `examples/13` |
| Name the goods in printed and exported output | [quaidsSetControlNames](command-reference/quaidsSetControlNames.md) (before the fit), [quaidsSetNames](command-reference/quaidsSetNames.md) (after), [quaidsNameVector](command-reference/quaidsNameVector.md); from a dataframe: [quaidsFullFit](command-reference/quaidsFullFit.md) | `examples/00`, `02` |

## Loading Optional Modules

Three modules are not loaded by `library quaids;`, because each needs
another GAUSS package (the Reporting module has an optional extension file). Start a script that uses one of them with the
block below, exactly in this order (these are the `setup` strings in
[`docs/public-api.json`](public-api.json)'s `optional_modules`).

Reporting (`pubtable`):

```gauss
library pubtable, quaids;
#include quaids.sdf
#include pubtable_quaids.src
```

Reporting with robust SEs, welfare and incidence tables (`pubtable`, the
extension; both files, in this order):

```gauss
library pubtable, quaids;
#include quaids.sdf
#include pubtable_quaids.src
#include pubtable_quaidsext.src
```

Curvature imposition (`optmt`):

```gauss
library optmt, quaids;
#include quaidscurvature.src
```

Time-varying parameters (`sslib`; if `tsmt` procedures are reported as
undefined, see the [Troubleshooting guide](TROUBLESHOOTING_GUIDE.md#library-sslib-gives-undefined-symbol-in-a-tsmt-procedure)):

```gauss
library cmlmt, tsmt, sslib, quaids;
#include quaids.sdf
#include quaidstvp.src
#include quaidstvpkalman.src
#include quaidstvpmle.src
#include quaidstvpsmooth.src
#include quaidstvpelas.src
#include quaidstvpfit.src
```

## User Guides

- [Usage guide](USAGE_GUIDE.md)
- [Data preparation guide](DATA_PREPARATION_GUIDE.md)
- [Troubleshooting and interpretation guide](TROUBLESHOOTING_GUIDE.md)
- [Methodology notes](METHODOLOGY_NOTES.md)
- [Feature support matrix](FEATURE_SUPPORT_MATRIX.md)

## Control Struct

- [quaidsControlCreate](command-reference/quaidsControlCreate.md) -- create the control struct (model switches, tolerances); start here
- [quaidsSetModel](command-reference/quaidsSetModel.md) -- choose the model: `"la-aids"` (Stable), `"aids"`, `"stone-quaids"`, `"quaids"`
- [quaidsSetRestrictions](command-reference/quaidsSetRestrictions.md) -- impose homogeneity and symmetry (`"homogeneity+symmetry"`, default) or none (`"none"`)
- [quaidsGetRestrictions](command-reference/quaidsGetRestrictions.md) -- read the restriction setting
- [quaidsSetControlNames](command-reference/quaidsSetControlNames.md) -- name the goods, shifters and instruments for every report that takes `aCtl`
- [quaidsSetExpenditureMode](command-reference/quaidsSetExpenditureMode.md) -- instrument log expenditure (`"iv"`, default) or treat it as exogenous
- [quaidsGetExpenditureMode](command-reference/quaidsGetExpenditureMode.md) -- read the expenditure mode

## Estimation

- [quaidsFit](command-reference/quaidsFit.md) -- estimate LA-AIDS, iterated AIDS or QUAIDS from matrices (silent, returns `quaidsOut`)
- [printQuaids](command-reference/printQuaids.md) -- print the estimation report for a `quaidsFit` result
- [quaids](command-reference/quaids.md) -- compatibility wrapper: fit and print everything in one call
- [quaidsFullFit](command-reference/quaidsFullFit.md) -- estimate from a dataframe by column name (the matrix API's argument order, `weight=`, the column names as output names)
- [quaidsFullData](command-reference/quaidsFullData.md) -- the `quaidsFit` matrices and column names from a dataframe, without fitting
- [quaidsWorkflowFit](command-reference/quaidsWorkflowFit.md) -- recommended applied path: preflight, fit, shares, elasticities, robust SE in one call
- [quaidsWorkflowWelfareFit](command-reference/quaidsWorkflowWelfareFit.md) -- `quaidsWorkflowFit` plus CV/EV at one point for one price change (household incidence: `quaidsScenarioWorkflowFit` below)
- [quaidsSurveyWorkflowFit](command-reference/quaidsSurveyWorkflowFit.md) -- workflow with a sampling weight in the fit and the evaluation point
- [printQuaidsWorkflow](command-reference/printQuaidsWorkflow.md) -- print a workflow result (tier, checks, tests, shares, elasticities, welfare)
- [quaidsTier](command-reference/quaidsTier.md) -- support tier (`"Stable"`/`"Experimental"`) of a `quaidsFit` result
- [quaidsWorkflowTier](command-reference/quaidsWorkflowTier.md) -- support tier of a workflow result
- [quaidsSetNames](command-reference/quaidsSetNames.md) -- name the goods, shifters and instruments of a fit
- [quaidsNameVector](command-reference/quaidsNameVector.md) -- names to the legacy name vector the printers read

## Solution-Stability Diagnostics (iterated AIDS/QUAIDS)

Checks whether an iterated `quaidsFit()` result should be trusted. The cheap
tier reads the returned structure only and never establishes stability; the
opt-in multi-start tier refits from a fixed grid plus a criterion probe.
The held-out evaluation failed the binding false-alarm
gate for QUAIDS (13/95 = 13.7% of correct fits flagged, above the 10%
ceiling; AIDS 2/159 = 1.3%), so iterated AIDS and QUAIDS stay Experimental
with no production claim. Neither tier proves correctness, uniqueness or global optimality.

- [quaidsStabilityDiagnostics](command-reference/quaidsStabilityDiagnostics.md) -- cheap check of an iterated fit for visible signs of failure
- [quaidsStabilityMultiStart](command-reference/quaidsStabilityMultiStart.md) -- opt-in multi-start check of an iterated fit

## Expenditure Endogeneity and Weak Instruments (Experimental)

Log total expenditure is instrumented by default. These procedures report
the expenditure-endogeneity test (a system control-function
Durbin-Wu-Hausman Wald test on the `u` coefficients) and first-stage
weak-instrument statistics; the opt-in exogenous-expenditure mode is set
with [quaidsSetExpenditureMode](command-reference/quaidsSetExpenditureMode.md)
and always prints a warning. See
[Instrumental Variables (default) and Exogenous Mode](USAGE_GUIDE.md#instrumental-variables-default-and-exogenous-mode)
and `examples/15_exogenous_and_endogeneity.e`.

- [quaidsExogeneityTest](command-reference/quaidsExogeneityTest.md) -- expenditure-endogeneity test on an IV fit
- [quaidsAddEndogTest](command-reference/quaidsAddEndogTest.md) -- fill `qOut.endogTest*` for an IV fit (the same Wald test)
- [quaidsEndogeneityFit](command-reference/quaidsEndogeneityFit.md) -- endogeneity test and weak-IV report in one call
- [printQuaidsEndogeneity](command-reference/printQuaidsEndogeneity.md) -- print a `quaidsEndogeneityFit` report
- [quaidsWeakIVFit](command-reference/quaidsWeakIVFit.md) -- first-stage weak-instrument statistics from the data alone
- [printQuaidsWeakIV](command-reference/printQuaidsWeakIV.md) -- print a `quaidsWeakIVFit` report

## Hypothesis Tests

- [quaidsHomogeneityTest](command-reference/quaidsHomogeneityTest.md) -- Wald test of homogeneity (needs an unconstrained fit)
- [quaidsJointTest](command-reference/quaidsJointTest.md) -- Wald test of homogeneity and symmetry (needs an unconstrained fit)
- [quaidsQuadraticTest](command-reference/quaidsQuadraticTest.md) -- Wald test that the QUAIDS quadratic term is zero

## Time-Varying-Parameter Screening

A cheap, one-shot diagnostic for whether a fitted demand system's
coefficients show a linear trend over time -- **not** genuine time-varying-
parameter estimation, which is the optional Kalman-filter-based
[quaidsTVPFit](command-reference/quaidsTVPFit.md) module below. Useful as
a first, near-free check before investing in that much larger estimation
effort.

- [quaidsTrendFit](command-reference/quaidsTrendFit.md) -- cheap screen for a linear time trend in the coefficients
- [printQuaidsTrend](command-reference/printQuaidsTrend.md) -- print a `quaidsTrendFit` report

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

- [quaidsTVPFit](command-reference/quaidsTVPFit.md) -- Kalman-filter time-varying-parameter AIDS (optional `sslib`)
- [printQuaidsTVP](command-reference/printQuaidsTVP.md) -- print a `quaidsTVPFit` report
- [quaidsTVPControlCreate](command-reference/quaidsTVPControlCreate.md) -- create the TVP control struct (set the iteration and time caps)
- [quaidsTVPStateToFullB](command-reference/quaidsTVPStateToFullB.md) -- unpack one period's TVP state into a coefficient matrix
- [quaidsTVPElasFit](command-reference/quaidsTVPElasFit.md) -- elasticities at one period's TVP state
- [quaidsTVPDiagnostics](command-reference/quaidsTVPDiagnostics.md) -- cheap post-fit check of a TVP fit
- [quaidsTVPMultiStartDiagnostics](command-reference/quaidsTVPMultiStartDiagnostics.md) -- opt-in three-start check of a TVP fit

## Elasticities and Diagnostics

- [quaidsPreflight](command-reference/quaidsPreflight.md) -- screen the data before fitting (shapes, shares, instruments, variation)
- [printQuaidsPreflight](command-reference/printQuaidsPreflight.md) -- print a `quaidsPreflight` report
- [quaidsElasFit](command-reference/quaidsElasFit.md) -- income and price elasticities with SEs at any point (silent)
- [printQuaidsElas](command-reference/printQuaidsElas.md) -- print a `quaidsElasFit` result
- [quaidsElas](command-reference/quaidsElas.md) -- console convenience: `quaidsElasFit` then `printQuaidsElas`
- [quaidsSharesFit](command-reference/quaidsSharesFit.md) -- predicted budget shares with SEs at any point
- [printQuaidsShares](command-reference/printQuaidsShares.md) -- print a `quaidsSharesFit` result
- [quaidsEvalPoint](command-reference/quaidsEvalPoint.md) -- the mean evaluation point (intercept with the constant, prices, expenditure) from a fit
- [quaidsSlutzky](command-reference/quaidsSlutzky.md) -- print Slutzky negativity diagnostics (no returned matrix)
- [quaidsSlutzkyFit](command-reference/quaidsSlutzkyFit.md) -- Slutzky matrix with SEs and eigenvalues at one point (silent)
- [printQuaidsSlutzky](command-reference/printQuaidsSlutzky.md) -- print a `quaidsSlutzkyFit` result
- [quaidsSlutzkySampleFit](command-reference/quaidsSlutzkySampleFit.md) -- Slutzky eigenvalues and NSD violations at every observation

## Welfare Analysis

- [quaidsWelfareFit](command-reference/quaidsWelfareFit.md) -- exact CV/EV with SEs for one price change at one point
- [printQuaidsWelfare](command-reference/printQuaidsWelfare.md) -- print a `quaidsWelfareFit` result

## Distributional Welfare and Incidence

Household-level exact CV/EV under price and tax scenarios, with first- and
second-order approximations, survey-weighted incidence tables by group,
and two uncertainty components reported separately and never added:
`seParam` (delta method) and `seDesign` (strata, PSU and FPC
linearization). Not established: coverage of any interval, or reliability
beyond the underlying fit's tier. See the
[methodology notes](METHODOLOGY_NOTES.md#distributional-welfare-and-incidence).

- [quaidsScenarioPrice](command-reference/quaidsScenarioPrice.md) -- scenario builder: log-price change
- [quaidsScenarioAdValorem](command-reference/quaidsScenarioAdValorem.md) -- scenario builder: ad valorem tax or subsidy (for example VAT)
- [quaidsScenarioSpecific](command-reference/quaidsScenarioSpecific.md) -- scenario builder: per-unit tax or subsidy
- [quaidsScenarioNewPrices](command-reference/quaidsScenarioNewPrices.md) -- scenario builder: your own matrix of new log prices
- [quaidsScenarioApply](command-reference/quaidsScenarioApply.md) -- new log prices a scenario implies
- [quaidsHouseholdWelfareFit](command-reference/quaidsHouseholdWelfareFit.md) -- exact CV/EV for every household
- [quaidsWeightedQuantileGroups](command-reference/quaidsWeightedQuantileGroups.md) -- weighted quantile groups (for example expenditure deciles)
- [quaidsSurveyDesignCreate](command-reference/quaidsSurveyDesignCreate.md) -- survey design (weights, strata, PSU, FPC) for incidence SEs
- [quaidsWelfareIncidence](command-reference/quaidsWelfareIncidence.md) -- survey-weighted incidence table by group
- [quaidsWelfareIncidenceFit](command-reference/quaidsWelfareIncidenceFit.md) -- household welfare and incidence with parameter and design SEs
- [printQuaidsIncidence](command-reference/printQuaidsIncidence.md) -- print an incidence table
- [quaidsScenarioWorkflowFit](command-reference/quaidsScenarioWorkflowFit.md) -- distributional scenario workflow: fit, household CV/EV, incidence
- [printQuaidsScenarioWorkflow](command-reference/printQuaidsScenarioWorkflow.md) -- print a `quaidsScenarioWorkflowFit` result

## Zero Budget Share Correction

- [quaidsZeroFit](command-reference/quaidsZeroFit.md) -- Shonkwiler-Yen correction for zero budget shares
- [printQuaidsZero](command-reference/printQuaidsZero.md) -- print a `quaidsZeroFit` result

## Robust and Cluster-Robust Standard Errors

- [quaidsRobustFit](command-reference/quaidsRobustFit.md) -- heteroskedasticity- or cluster-robust sandwich for a fit
- [quaidsRobustCovariance](command-reference/quaidsRobustCovariance.md) -- expand `quaidsRobustFit` output to the full coefficient basis
- [quaidsRobustFullFit](command-reference/quaidsRobustFullFit.md) -- `quaidsRobustFit` and `quaidsRobustCovariance` in one call
- [printQuaidsRobust](command-reference/printQuaidsRobust.md) -- print a `quaidsRobustFit` result
- [quaidsRobustBootstrapFit](command-reference/quaidsRobustBootstrapFit.md) -- (cluster) bootstrap by refitting
- [quaidsRobustBootstrapCovariance](command-reference/quaidsRobustBootstrapCovariance.md) -- bootstrap covariance in the full coefficient basis
- [printQuaidsRobustBootstrap](command-reference/printQuaidsRobustBootstrap.md) -- print a `quaidsRobustBootstrapFit` result

## Replicate-Weight Standard Errors

- [quaidsReplicateWeightFit](command-reference/quaidsReplicateWeightFit.md) -- jackknife/BRR replicate-weight SEs from supplied weight columns
- [printQuaidsReplicateWeight](command-reference/printQuaidsReplicateWeight.md) -- print a `quaidsReplicateWeightFit` result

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

- [quaidsCurvatureFit](command-reference/quaidsCurvatureFit.md) -- impose curvature at the mean (optional `optmt`)
- [printQuaidsCurvature](command-reference/printQuaidsCurvature.md) -- print a `quaidsCurvatureFit` result
- [quaidsCurvatureBootstrapFit](command-reference/quaidsCurvatureBootstrapFit.md) -- bootstrap SEs for the curvature fit
- [printQuaidsCurvatureBootstrap](command-reference/printQuaidsCurvatureBootstrap.md) -- print a `quaidsCurvatureBootstrapFit` result
- [quaidsCurvatureBootstrapCI](command-reference/quaidsCurvatureBootstrapCI.md) -- percentile intervals from the curvature bootstrap

## Reporting (optional, requires `pubtable`)

`src/pubtable_quaids.src` is **not** listed in `package.json`'s `src`
array and is not loaded by `library quaids;` -- it has a hard compile-time
dependency on the `pubtable` package's struct types. A caller who wants
these procs starts with the Reporting block in
[Loading Optional Modules](#loading-optional-modules) (`quaids.sdf` first,
then `pubtable_quaids.src`). See
[pubtable_quaids.src's own header comment](../src/pubtable_quaids.src) and
the [Reporting section of the usage guide](USAGE_GUIDE.md#reporting-pubtable).

- [ptModelFromQuaids](command-reference/ptModelFromQuaids.md) -- one equation's coefficients as a `pubtable` model
- [ptFromQuaids](command-reference/ptFromQuaids.md) -- coefficient table from a fit
- [ptModelFromQuaidsElas](command-reference/ptModelFromQuaidsElas.md) -- income elasticities as a `pubtable` model
- [ptFromQuaidsElas](command-reference/ptFromQuaidsElas.md) -- income-elasticity table
- [ptTablesFromQuaidsElas](command-reference/ptTablesFromQuaidsElas.md) -- income, uncompensated and compensated elasticity tables
- [ptTablesFromQuaidsWorkflow](command-reference/ptTablesFromQuaidsWorkflow.md) -- table bundle from a `quaidsWorkflowFit` result
- [ptFromQuaidsFamily](command-reference/ptFromQuaidsFamily.md) -- dispatcher: table from a fit or an elasticity result

The extension `src/pubtable_quaidsext.src` (also not in the `src` array;
load it after `pubtable_quaids.src`, see
[Loading Optional Modules](#loading-optional-modules)) adds SE choice, a
convergence guard, exogenous-mode fits, and welfare and incidence tables:

- [ptModelFromQuaidsV](command-reference/ptModelFromQuaidsV.md) -- one equation with SEs from any full-basis covariance
- [ptFromQuaidsV](command-reference/ptFromQuaidsV.md) -- coefficient table with classical, robust, bootstrap or replicate SEs
- [ptTablesFromQuaidsWorkflowV](command-reference/ptTablesFromQuaidsWorkflowV.md) -- workflow tables with classical or robust SEs
- [ptFromQuaidsWelfare](command-reference/ptFromQuaidsWelfare.md) -- CV/EV table from `quaidsWelfareFit`
- [ptFromQuaidsIncidence](command-reference/ptFromQuaidsIncidence.md) -- incidence table by group

## Compatibility (Deprecated)

Retained callable through the `0.x` series and removed in `1.0.0`, but not
part of the supported API for new code -- see the
[compatibility policy](../README.md#compatibility-policy) and
[`docs/public-api.json`](public-api.json) (`compatibility_procedures`,
`deprecated_internal_aliases`, `deprecated_fields`,
`deprecated_signatures`). Each deprecated procedure gives the same result
as before and prints a one-time notice (once per GAUSS session) naming its
replacement; a deprecated struct field or argument form cannot print one.

- [quaidsElas_](command-reference/quaidsElas_.md) -- use
  [quaidsElasFit](command-reference/quaidsElasFit.md) instead.
- [getDefaultQuaidsControl](command-reference/getDefaultQuaidsControl.md) -- use
  [quaidsControlCreate](command-reference/quaidsControlCreate.md).
- [quaidsSetHomogeneity](command-reference/quaidsSetHomogeneity.md) -- use
  [quaidsSetRestrictions](command-reference/quaidsSetRestrictions.md).
- [quaidsGetHomogeneity](command-reference/quaidsGetHomogeneity.md) -- use
  [quaidsGetRestrictions](command-reference/quaidsGetRestrictions.md).
- [quaidsFull](command-reference/quaidsFull.md) -- use
  [quaidsFullFit](command-reference/quaidsFullFit.md) (shifters second).
- [quaidsWorkflowScenarioFit](command-reference/quaidsWorkflowScenarioFit.md) -- use
  [quaidsWorkflowWelfareFit](command-reference/quaidsWorkflowWelfareFit.md).

### Migrating from deprecated names

Deprecated in 0.8.0 (stage E of the fresh-user audit), removal in 1.0.0:

| Old (0.7.0) | New (0.8.0) | Notes |
| --- | --- | --- |
| `quaidsWorkflowScenarioFit(...)` | `quaidsWorkflowWelfareFit(...)` | Same arguments and result. |
| `quaidsFull(data, s, p, x, z, e, aCtl)` | `quaidsFullFit(data, s, e, p, x, z, aCtl)` | Shifters second, as in `quaidsFit`; adds `weight=` and the column names (`quaidsFull` names goods `W1..Wn`). The same estimates. Column names within a block must be distinct in their first 8 characters; otherwise rename them or use `quaidsFullData` + `quaidsFit` (see [quaidsFullFit](command-reference/quaidsFullFit.md)). |
| `quaidsFullFit(data, s, p, x, z, e, aCtl, weight=0)` (unreleased, stage C) | `quaidsFullFit(data, s, e, p, x, z, aCtl, weight=0)` | Reordered in place: no release shipped the old order. Column names within a block must be distinct in 8 characters (see [quaidsFullFit](command-reference/quaidsFullFit.md)). |
| `quaidsFullData(data, s, p, x, z, e)` (unreleased, stage C) | `quaidsFullData(data, s, e, p, x, z)` | Reordered in place: no release shipped the old order. |
| `quaidsSetHomogeneity(aCtl, 1)` / `(aCtl, 0)` | `quaidsSetRestrictions(aCtl, "homogeneity+symmetry")` / `(aCtl, "none")` | The setting always imposed symmetry too. |
| `quaidsGetHomogeneity(aCtl)` (1/0) | `quaidsGetRestrictions(aCtl)` (`"homogeneity+symmetry"`/`"none"`) | |
| `getDefaultQuaidsControl()` | `quaidsControlCreate()` | |
| `{ er, ep, epc } = quaidsElas_(b, intcpt, prices, totexp, aCtl)` | `out = quaidsElasFit(b, v, intcpt, prices, totexp, aCtl)`; `out.er`, `out.ep`, `out.epc` | Needs the covariance `v` (`qOut.bestV`); the same point estimates, plus `out.ser`/`sep`/`sepc`. |
| `quaidsControlCreate()` relied on for iterated QUAIDS | `quaidsSetModel(quaidsControlCreate(), "quaids")` (or `"la-aids"`, `"aids"`, `"stone-quaids"`) | `quaidsControlCreate()` is unchanged and silent through `0.x` (frozen gates capture its output); from 1.0.0 its default model is `"la-aids"`. |
| `aCtl.othnam = ...` | `aCtl = quaidsSetControlNames(aCtl, goodNames, shifterNames=..., instrNames=...)` | `othnam` is a string field and never held a name vector (a non-empty value failed with `G0053`); `""` still works, and a non-empty string is now read as space- or comma-separated names (shifters, goods, instruments) with a one-time notice. |
| `quaidsSurveyWorkflowFit(..., aCtl, wt)` | `quaidsSurveyWorkflowFit(..., aCtl, weight=wt)` | The positional form still works (no notice is possible). |
| `quaidsScenarioWorkflowFit(..., grp)` with `des.psu` set | `quaidsScenarioWorkflowFit(..., grp, clusterId=des.psu)` or `clusterId=0` | Omitted: HC1 as before, one note per session; from 1.0.0 the default clusters on `des.psu`. |
| `eOut.testValid`, `testReason`, `stat`, `pval`, `df`, `robustValid`, `robustType`, `robustStat`, `robustPval`, `robustReason` (`quaidsEndogOut`) | `eOut.endogTestValid`, `endogTestReason`, `endogTestStat`, `endogTestPval`, `endogTestDf`, `endogRobustValid`, `endogRobustType`, `endogRobustStat`, `endogRobustPval`, `endogRobustReason` | The names `quaidsOut` and `quaidsWorkflowOut` use; same values. |
| `quaidsScenarioCompare`, `printQuaidsScenarioCompare`, `quaidsScenarioReplicateFit`, `quaidsScenarioBootstrapFit` | `_quaidsScenarioCompare`, `_printQuaidsScenarioCompare`, `_quaidsScenarioReplicateFit`, `_quaidsScenarioBootstrapFit` | Internal, never public API; the underscore marks them as such. |

`quaidsElas` (prints) stays: it is the console convenience for
`quaidsElasFit` + `printQuaidsElas`.
