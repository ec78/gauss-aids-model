# QUAIDS Examples

A numbered, read-in-order suite of runnable GAUSS programs, one per major
feature area. Read each one top to bottom, then run it and compare the
printed output.

- **Start with [`00_real_data_quickstart.e`](00_real_data_quickstart.e)**
  if you want the whole pipeline on real published data (load a CSV,
  preflight, fit, interpret, compare against an independent R reference,
  elasticities, export). Its comments link to
  [../docs/DATA_PREPARATION_GUIDE.md](../docs/DATA_PREPARATION_GUIDE.md)
  at each data-preparation step.
- **Then read [`01_basic_estimation.e`](01_basic_estimation.e)**: it
  explains how the two control switches choose the model and which
  support tier each model has, and shows the checks an iterated QUAIDS
  fit needs.

## Which model the examples use

Most examples fit **LA-AIDS** (`aCtl.linear = 1` *and* `aCtl.maxiter = 1`),
the only **Stable** model: one step with the Stone price index, so there
is no iteration that can fail to converge. Both switches are needed:
`quaidsControlCreate()`'s own defaults are `linear = 0, maxiter = 50`
(iterated QUAIDS), so `maxiter = 1` on its own fits the quadratic
Stone-index model, labelled `"Stone QUAIDS"` in `qOut.model`, which is
Experimental and not LA-AIDS. The examples impose homogeneity with the
setter, `aCtl = quaidsSetRestrictions(aCtl, "homogeneity+symmetry");`.

Three examples choose an iterated model, and say why where they do it:

- `01` (section 5) chooses QUAIDS to show the convergence and stability
  checks;
- `04` (section 3) chooses iterated QUAIDS for the quadratic-term test.
  The test needs the quadratic term, not iteration (a one-step Stone
  QUAIDS fit would also qualify, and is also Experimental);
- `10` starts from iterated AIDS and QUAIDS, because the curvature
  estimator iterates the translog price index.

See the README's [Model & Feature Support Tiers](../README.md#model--feature-support-tiers)
for the tiers.

## The example data

Examples 01-15 share one synthetic data generator,
[`example_data.src`](example_data.src): a simulated household budget
survey with 5 spending categories (Food, Housing, Transportation,
Recreation, Other), a household-size shifter, and log total expenditure
instrumented by a log wage-income variable. `16_distributional_scenarios.e`
builds its own survey data inside the file.

The standard dataset has **negative budget shares by design** (they still
sum to 1 in every row; `example_data.src`'s header explains why). So
`quaidsPreflight()` fails on it (`pOut.ok = 0`), and the examples fit it
anyway to show the estimator. With your own data, a failed preflight
means fix the data, not fit it; see `03_preflight_diagnostics.e`.

## Running the examples

```powershell
cd examples
tgauss -b -x 01_basic_estimation.e
```

Run from `examples/`: `00_real_data_quickstart.e` reads its CSV by a
relative path, and the others also work from any directory once `quaids`
is installed. `tests/run_examples_smoke.ps1` runs the whole suite.

`10_curvature_imposition.e`, `13_pubtable_reporting.e` and
`14_tvp_aids_estimation.e` need the optional `optmt`, `pubtable` and
`sslib` packages. If example 14 fails with "Undefined symbol" in a `tsmt`
procedure, see the [Troubleshooting guide](../docs/TROUBLESHOOTING_GUIDE.md#library-sslib-gives-undefined-symbol-in-a-tsmt-procedure).

## Reading order

| # | File | Demonstrates | Model | Requires |
| --- | --- | --- | --- | --- |
| 00 | [`00_real_data_quickstart.e`](00_real_data_quickstart.e) | `loadd()`, `quaidsPreflight`, `quaidsFit`/`printQuaids`, `quaidsElasFit`, a real published-data comparison against an independent R reference, and a plain-text results export -- all against real Blanciforti86 food-consumption data | LA-AIDS | -- |
| 01 | [`01_basic_estimation.e`](01_basic_estimation.e) | `quaidsControlCreate`, `quaidsFit`/`printQuaids`, `quaids()`, the model switches and support tiers, and the checks an iterated QUAIDS fit needs (`quaidsStabilityDiagnostics`, `quaidsStabilityMultiStart`) | LA-AIDS, then QUAIDS | -- |
| 02 | [`02_dataframe_input.e`](02_dataframe_input.e) | `quaidsFullFit()` -- selecting columns from a named-column dataframe instead of assembling matrices by hand | LA-AIDS | -- |
| 03 | [`03_preflight_diagnostics.e`](03_preflight_diagnostics.e) | `quaidsPreflight`/`printQuaidsPreflight` -- a warning, a second warning, and a hard failure | LA-AIDS | -- |
| 04 | [`04_hypothesis_tests.e`](04_hypothesis_tests.e) | `quaidsHomogeneityTest`, `quaidsJointTest`, `quaidsQuadraticTest` | LA-AIDS, then QUAIDS | -- |
| 05 | [`05_elasticities_shares_slutzky.e`](05_elasticities_shares_slutzky.e) | `quaidsElasFit`, `quaidsSharesFit`, `quaidsSlutzky` at the mean and a counterfactual price scenario | LA-AIDS | -- |
| 06 | [`06_welfare_analysis.e`](06_welfare_analysis.e) | `quaidsWelfareFit`/`printQuaidsWelfare` -- compensating/equivalent variation for a price change | LA-AIDS | -- |
| 07 | [`07_zero_share_correction.e`](07_zero_share_correction.e) | `quaidsZeroFit`/`printQuaidsZero` -- Shonkwiler-Yen correction for corner solutions, unconstrained and homogeneity+symmetry-constrained | LA-AIDS base; the correction is Experimental | -- |
| 08 | [`08_robust_standard_errors.e`](08_robust_standard_errors.e) | `quaidsRobustFit`/`quaidsRobustCovariance`, `quaidsRobustBootstrapFit` -- heteroskedasticity- and cluster-robust SE | LA-AIDS | -- |
| 09 | [`09_replicate_weights.e`](09_replicate_weights.e) | `quaidsReplicateWeightFit`/`printQuaidsReplicateWeight` -- a hand-built JK1 delete-one-cluster design | LA-AIDS | -- |
| 10 | [`10_curvature_imposition.e`](10_curvature_imposition.e) | `quaidsCurvatureFit` (AIDS and QUAIDS), `quaidsCurvatureBootstrapFit`, `quaidsCurvatureBootstrapCI` | iterated AIDS and QUAIDS | `optmt` |
| 11 | [`11_survey_weighted_estimation.e`](11_survey_weighted_estimation.e) | `quaidsFit`'s `weight=` argument, `quaidsSurveyWorkflowFit` -- naive vs. weighted estimation on an informatively-sampled dataset | LA-AIDS | -- |
| 12 | [`12_applied_workflow.e`](12_applied_workflow.e) | `quaidsWorkflowFit`/`quaidsWorkflowWelfareFit` -- preflight, fit, shares/elasticities, robust SE, and a CV/EV scenario in one call | LA-AIDS | -- |
| 13 | [`13_pubtable_reporting.e`](13_pubtable_reporting.e) | `ptFromQuaids`, `ptTablesFromQuaidsElas`, `ptTablesFromQuaidsWorkflow` -- LaTeX/Markdown/CSV export | LA-AIDS | `pubtable` |
| 14 | [`14_tvp_aids_estimation.e`](14_tvp_aids_estimation.e) | `quaidsTVPFit`/`printQuaidsTVP`, `quaidsTVPControlCreate`, `quaidsTVPElasFit`, `quaidsTVPDiagnostics` -- genuine time-varying-parameter AIDS estimation, filtered vs. smoothed paths, and the cheap post-fit diagnostic (the expensive multi-start diagnostic is documented but not run) | LA-AIDS, then TVP | `sslib` |
| 15 | [`15_exogenous_and_endogeneity.e`](15_exogenous_and_endogeneity.e) | `quaidsWeakIVFit`/`printQuaidsWeakIV`, `quaidsExogeneityTest`, `quaidsEndogeneityFit`/`printQuaidsEndogeneity`, `quaidsSetExpenditureMode`/`quaidsGetExpenditureMode` -- weak-instrument statistics, the expenditure-endogeneity test on an IV fit, and the opt-in exogenous-expenditure mode with its warning (Experimental) | LA-AIDS | -- |
| 16 | [`16_distributional_scenarios.e`](16_distributional_scenarios.e) | `quaidsScenarioPrice`/`quaidsScenarioAdValorem`, `quaidsHouseholdWelfareFit`, `quaidsWeightedQuantileGroups`, `quaidsSurveyDesignCreate`, `quaidsWelfareIncidence`/`quaidsWelfareIncidenceFit`/`printQuaidsIncidence`, `quaidsScenarioWorkflowFit` -- household CV/EV and survey-weighted incidence by expenditure quintile, with `seParam` and `seDesign` (strata, PSU, FPC) side by side, on its own simulated two-stage survey | LA-AIDS | -- |

See [docs/USAGE_GUIDE.md](../docs/USAGE_GUIDE.md) for the prose reference
each example pairs with, and
[docs/COMMAND_REFERENCE.md](../docs/COMMAND_REFERENCE.md) for the full
per-procedure documentation.
