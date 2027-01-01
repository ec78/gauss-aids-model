# GAUSS QUAIDS Library

A [GAUSS](https://www.aptech.com) application package for estimating
**Almost Ideal Demand System** models: linearized AIDS (Stone price index),
iterated AIDS (nonlinear translog price index), and **QUAIDS** (Banks,
Blundell & Lewbel 1997 quadratic-log-expenditure extension), with
instrumental-variables treatment of (endogenous) log total expenditure.
Estimation imposes homogeneity and/or Slutzky symmetry via iterated FGLS
with cross-equation restrictions applied through a minimum-distance
reparametrization.

Use cases: consumer demand estimation, welfare analysis, elasticity
calculation, testing demand-theory restrictions (homogeneity, symmetry,
overidentification).

This library is a **public alpha** (package version `0.7.0`). Its public
API is usable, documented, and tested, but has not yet reached the
compatibility guarantees of a `1.0.0` release -- see
[Compatibility Policy](#compatibility-policy) below. The full feature set
-- the estimation core, hypothesis tests, elasticities, preflight
diagnostics, the dataframe entry point, `pubtable` export, zero-budget-
share correction (with optional homogeneity/symmetry imposition),
robust/cluster/bootstrap/replicate-weight inference, sampling-weighted
estimation, curvature imposition, and the applied workflow layer -- is
covered in [Main Features](#main-features) below. Remaining caveats are
documented validation and convergence limits -- see
[Model & Feature Support Tiers](#model--feature-support-tiers) below.

## Requirements

| Component | Release status |
| --- | --- |
| GAUSS 26 or later | Supported; release tests currently use GAUSS 26.1.4 |
| Windows | Supported and tested release platform |
| macOS and Linux | Expected to work for installed-library use, but not release-tested or supported for the current release (0.7.0) |
| PowerShell build/test scripts | Maintainer tooling for Windows; not part of the portable runtime API |

- Core `quaidsFit()` estimation requires no external GAUSS package --
  `library quaids;` alone is sufficient. `optmt` is required only for
  curvature-constrained estimation (`quaidsCurvatureFit()` and its
  bootstrap), an opt-in adapter -- see
  [Curvature Imposition](#curvature-imposition-optional-optmt) below.
- The optional `pubtable` package (LaTeX/Markdown/CSV/RTF/HTML/XLSX table
  export) is needed only if you use `src/pubtable_quaids.src` -- see
  [Reporting](#reporting-optional-pubtable) below.
- The optional [`sslib`](https://github.com/aptech/gauss-state-space)
  (`gauss-state-space`) package is needed only for genuine time-varying-
  parameter (Kalman-filter-based) AIDS estimation (`quaidsTVPFit()`), an
  opt-in adapter -- see
  [Time-Varying-Parameter Estimation](#time-varying-parameter-estimation-optional-sslib)
  below.

## Installation

Download the release zip (`quaids <version>.zip`) from the
[GitHub Releases page](https://github.com/ec78/gauss-aids-model/releases),
install it in GAUSS with **Tools > Install Application**, then load the
library:

```gauss
library quaids;
```

To build and install from a clone of this repository instead, see
[CONTRIBUTING.md](CONTRIBUTING.md#release-verification-workflow).

## Getting Started

Read these in order:

1. [Quick Start](#quick-start) below: the shortest supported path, on
   LA-AIDS.
2. [Model & Feature Support Tiers](#model--feature-support-tiers): which
   model to trust, and what to check for the others.
3. [`examples/00_real_data_quickstart.e`](examples/00_real_data_quickstart.e):
   the whole pipeline on real published data, starting from a CSV, with
   notes on adapting it to your own file.
4. [`examples/01_basic_estimation.e`](examples/01_basic_estimation.e): the
   model switches and tiers, then QUAIDS with the checks an iterated fit
   needs. The [examples index](examples/README.md) lists the rest, one
   feature per file.
5. The [command reference](docs/COMMAND_REFERENCE.md) starts with a
   task-to-procedure table; the [usage guide](docs/USAGE_GUIDE.md) and
   [data preparation guide](docs/DATA_PREPARATION_GUIDE.md) explain each
   step.

## Quick Start

This is the shortest supported path from raw data to a validated result:
preflight diagnostics, estimation, a convergence check, predicted shares,
elasticities, and robust standard errors, in one call. It uses LA-AIDS
(`aCtl.linear = 1` and `aCtl.maxiter = 1`; both are needed), the
**stable** baseline model -- see
[Model & Feature Support Tiers](#model--feature-support-tiers) below
before switching to iterated AIDS or QUAIDS, both of which are
experimental and require checking `wfOut.converged`. The snippet assumes
the data matrices already exist; example 00 shows how to build them from a
CSV.

```gauss
library quaids;

// w: TxN budget shares. prices: TxN log prices (absolute). totexp: Tx1 log
// total expenditure (treated as endogenous). instr: TxH instruments.
// intcpt: TxK demographic shifters (not the constant), or 0 for none.
aCtl = quaidsSetModel(quaidsControlCreate(), "la-aids");   // LA-AIDS: sets linear = 1 (no
                   // quadratic term) and maxiter = 1 (one-step Stone index).
                   // Only LA-AIDS is Stable; see the support tiers below
aCtl = quaidsSetRestrictions(aCtl, "homogeneity+symmetry");

wfOut = quaidsWorkflowFit(w, intcpt, prices, totexp, instr, aCtl);

if not wfOut.preflightOk;
    // The workflow does not stop on its own: a hard preflight error
    // (wfOut.preflightErrors > 0) means fix the data, not read the fit.
    // quaidsPreflight()/printQuaidsPreflight() give the full report.
    print "Preflight found hard data/design errors -- run quaidsPreflight() and printQuaidsPreflight(), fix the data, and refit.";
    end;
endif;

if not wfOut.converged;
    // For an iterated fit, converged == 1 means the tolerance check
    // passed, not that the fit is correct. A one-step LA-AIDS fit always
    // reports converged = 1 with 0 iterations. See the support tiers.
    print "quaidsFit did not converge -- see wfOut.iterations/wfOut.finalErr.";
    end;
endif;

if wfOut.postValid;
    print "predicted budget shares at the sample mean:" wfOut.shares;
    print "income elasticities:" wfOut.incomeElas;
endif;
if wfOut.postRobustValid;
    print "income elasticities, heteroskedasticity-robust SE:" wfOut.incomeElasRobustSE;
endif;
```

This one call ([quaidsWorkflowFit](docs/command-reference/quaidsWorkflowFit.md))
bundles a compact preflight summary, `quaidsFit`, mean-point predicted
shares, elasticities, and heteroskedasticity- or cluster-robust standard
errors (pass `clusterId=` for the latter). Add
[quaidsWorkflowWelfareFit](docs/command-reference/quaidsWorkflowWelfareFit.md)
for exact welfare (CV/EV) measures under a price-change scenario. For a
full walkthrough against real published data, including loading a CSV
with `loadd()` and interpreting every diagnostic, see
[examples/00_real_data_quickstart.e](examples/00_real_data_quickstart.e).

For direct control over each individual step instead of the bundled
workflow, or for the original console-report/legacy-wrapper behavior, see
[Advanced and Compatibility Usage](#advanced-and-compatibility-usage)
below.

## Model & Feature Support Tiers

Which model you fit is set by two switches, `aCtl.linear` and
`aCtl.maxiter`, and both matter. `quaidsControlCreate()`'s defaults
(`linear = 0`, `maxiter = 50`) select iterated QUAIDS, the highest-risk
model, so always set both.

| Component | Tier | Check before using the result |
| --- | --- | --- |
| LA-AIDS (`linear = 1`, `maxiter = 1`) | **Stable** | Nothing to converge; the Stone index carries linear-approximation bias |
| Stone QUAIDS (`linear = 0`, `maxiter = 1`; `qOut.model = "Stone QUAIDS"`) | Experimental | Not LA-AIDS; no tier measured (labelled `"LA-AIDS"` in 0.7.0 and earlier) |
| Iterated AIDS (`linear = 1`, `maxiter > 1`) | Experimental | `qOut.converged`, then the stability diagnostic |
| QUAIDS (`linear = 0`, `maxiter > 1`; the default) | Experimental, highest risk | `qOut.converged`, then the stability diagnostic |
| Zero-share correction (`quaidsZeroFit`) | Experimental | The base model's checks; simplified SEs |
| Curvature imposition (`quaidsCurvatureFit`, `optmt`) | Experimental | `cOut.converged`; prefer the bootstrap SEs |
| Bootstrap and replicate-weight SEs | Base model's tier | `nCompleted`/`nFailed` |
| Exogenous mode, endogeneity test, weak-IV statistics | Experimental | IV is the default; the exogenous mode always warns |
| Stability diagnostic (`quaidsStabilityDiagnostics`, `quaidsStabilityMultiStart`) | Experimental | A flag is a warning; no flag is not proof |
| Distributional scenario engine (`quaidsScenarioWorkflowFit` and friends) | Base model's tier (point values) | `seParam` and `seDesign` are separate; no combined SE |
| Time-varying parameters (`quaidsTVPFit`, `sslib`) | **Supported (scoped)** | Diagonal fixed `H`, finite caps, `tvOut.mleRetcode == 0` |

The evidence behind each row (failure rates, validation, scope limits) is
in the [Feature Support Matrix](docs/FEATURE_SUPPORT_MATRIX.md#support-tier-summary).
In short: on a 200-seed synthetic sweep at default settings, iterated AIDS
failed in 58% of runs and QUAIDS in 76% (never converging, or converging to
a wrong answer).

**What `qOut.converged == 1` proves, and what it does not**: for an
iterated fit (`aCtl.maxiter > 1`) it means the relative parameter change
at the last iteration was at most `aCtl.err`, which can happen on the
final allowed iteration -- nothing more. A one-step fit (`aCtl.maxiter = 1`,
LA-AIDS or Stone QUAIDS) has no iteration: it always reports
`converged = 1`, `iterations = 0` and a missing `finalErr`. It does **not** prove the fixed
point found is unique or that it is the fixed point you intended: a
"converged-but-wrong" outcome in the sweep above is a fit that passes this
exact tolerance check while still being far from the true answer. Full
detail, including the damping mitigation (`aCtl.relax`): [Feature Support
Matrix](docs/FEATURE_SUPPORT_MATRIX.md#support-tier-summary) and [Usage
Guide](docs/USAGE_GUIDE.md#choosing-a-model-la-aids-vs-iterated-aids-vs-quaids).

**Stability check.** After an iterated fit, run
`quaidsStabilityDiagnostics(qOut)` (cheap, struct-only) and, when the result
matters, `quaidsStabilityMultiStart(...)` on the same inputs. The cheap tier
never establishes stability. The workflow helpers echo it in
`wfOut.stabilityStatus`/`stabilityLabel` and always set
`wfOut.stabilityEstablished = 0`. The diagnostic does not move iterated
AIDS or QUAIDS out of Experimental: in its held-out evaluation it flagged
13.7% of correct QUAIDS fits, above its 10% false-alarm ceiling
([results](https://github.com/ec78/gauss-aids-model/blob/master/dev/experiments/pr202_stability_d5/RESULTS.md)).
See [what each stability flag proves](docs/FEATURE_SUPPORT_MATRIX.md#what-each-stability-flag-proves)
and [`examples/01_basic_estimation.e`](examples/01_basic_estimation.e),
section 5.

## Main Features

- LA-AIDS (`aCtl.linear = 1`, `aCtl.maxiter = 1`, Stone price index), iterated AIDS
  (`aCtl.linear = 1`, `aCtl.maxiter > 1`, nonlinear translog price index),
  and QUAIDS (`aCtl.linear = 0`) from a single estimator, `quaidsFit`.
- Instrumental-variables (control-function) treatment of log total
  expenditure by default -- `quaidsFit` requires an `instr` argument in the
  default IV mode. An opt-in, Experimental exogenous-expenditure mode
  (`quaidsSetExpenditureMode`) always prints a warning; the
  expenditure-endogeneity test (`quaidsExogeneityTest`,
  `quaidsEndogeneityFit`) and first-stage weak-instrument statistics
  (`quaidsWeakIVFit`) are reported by the workflow helpers by default.
- Homogeneity and Slutzky symmetry imposed via iterated FGLS with
  cross-equation restrictions (minimum-distance reparametrization), or left
  unconstrained (`aCtl = quaidsSetRestrictions(aCtl, "none")`) for hypothesis testing.
- Standalone Wald tests for homogeneity (`quaidsHomogeneityTest`) and joint
  homogeneity+symmetry (`quaidsJointTest`) against an unconstrained fit,
  plus a built-in symmetry-given-homogeneity test and overidentification
  test as part of `quaidsFit` itself.
- Income and price (Marshallian/Hicksian) elasticities with delta-method
  standard errors at any evaluation point (`quaidsElasFit`) -- not just the
  sample mean/quartiles.
- Slutzky negativity diagnostic (`quaidsSlutzky`), evaluated
  observation-by-observation.
- Preflight data/design diagnostics (`quaidsPreflight`) for dimensions,
  non-finite values, share adding-up, zero/negative shares, weak
  instruments, low variation, and cluster counts.
- Dataframe/column-name entry point (`quaidsFullFit`) alongside the matrix API.
- Applied workflow entry point (`quaidsWorkflowFit`) that bundles
  `quaidsFit`, compact preflight diagnostics, mean-point predicted shares,
  elasticities, and robust or cluster-robust standard errors, including
  robust covariance propagation into shares/elasticities;
  `quaidsWorkflowWelfareFit` adds exact CV/EV and robust welfare SE for
  one explicit price-change scenario.
- Sampling-weighted estimation: `quaidsFit` accepts an optional `weight`
  argument for a genuine weighted point estimate, with a matching
  weighted/clustered sandwich SE via `quaidsRobustFit`/
  `quaidsRobustBootstrapFit`.
- Survey/microdata workflow entry point (`quaidsSurveyWorkflowFit`) that
  fits the weighted estimator and evaluates shares and elasticities at a
  sampling-weighted representative point in one call.
- Replicate-weight (jackknife/BRR-style) standard errors
  (`quaidsReplicateWeightFit`) from a caller-supplied set of pre-computed
  replicate weight columns and scale factor -- the design most household-
  expenditure survey extracts ship, as an alternative to `quaidsRobustFit`'s
  closed-form sandwich or `quaidsRobustBootstrapFit`'s resampling bootstrap.
- Distributional scenario engine: exact household-level CV/EV for price,
  ad valorem and specific-tax scenarios (`quaidsHouseholdWelfareFit`), with
  first- and second-order approximations, revenue and excess burden, and
  survey-weighted incidence tables by group or weighted quantile
  (`quaidsWelfareIncidence`/`quaidsWelfareIncidenceFit`,
  `quaidsScenarioWorkflowFit`). Parameter (`seParam`) and design-based
  (`seDesign`, with strata, PSU and finite-population correction)
  standard errors are reported side by side, never added.
- Optional LaTeX/Markdown/CSV/RTF/HTML/XLSX export via the `pubtable`
  package (`src/pubtable_quaids.src`).
- Cross-implementation validated against an independent R (`micEconAids`)
  reference on published data, and against known-true synthetic DGPs across
  LA-AIDS, iterated AIDS, and QUAIDS under this library's IV-by-default
  design.

## Documentation

- [Command reference](docs/COMMAND_REFERENCE.md): one page per public
  procedure, with purpose, format, parameters, returns, remarks, examples,
  source, and related commands.
- [Usage guide](docs/USAGE_GUIDE.md): choosing an API, model-choice
  switches, IV requirements, workflow/post-estimation helpers,
  elasticities/diagnostics workflow, `pubtable` export.
- [Data preparation guide](docs/DATA_PREPARATION_GUIDE.md): getting raw
  data into this library's expected shape -- shares, transformations,
  column ordering, missing/zero values, instruments, weights/clusters,
  and a final input-contract checklist.
- [Troubleshooting and interpretation guide](docs/TROUBLESHOOTING_GUIDE.md):
  a symptom-to-action table for installation/include/shape/convergence
  problems, which result fields establish validity before trusting
  output, and the robust-sandwich-vs-bootstrap tradeoff.
- [Methodology notes](docs/METHODOLOGY_NOTES.md): the estimator itself --
  iterated linearized/nonlinear FGLS with cross-equation homogeneity/
  symmetry restrictions via minimum distance, citing Deaton & Muellbauer
  (1980) and Banks, Blundell & Lewbel (1997).
- [Feature support matrix](docs/FEATURE_SUPPORT_MATRIX.md): LA-AIDS vs.
  iterated AIDS vs. QUAIDS support for IV, hypothesis tests, elasticities,
  diagnostics, and export.

## Compatibility Policy

Semantic-versioning compatibility starts with public alpha `0.1.0`.
During the `0.x` series, minor releases may make documented breaking changes;
patch releases are intended to remain backward compatible. Every breaking
change will be called out in the changelog. The supported API is defined in
[`docs/public-api.json`](docs/public-api.json) and checked automatically.

The historical control field `aCtl.homogenous` remains callable through the
entire `0.x` series, but new code should use
`quaidsSetRestrictions(aCtl, "homogeneity+symmetry")` or
`quaidsSetRestrictions(aCtl, "none")`. Returned fit/workflow structs expose the
correctly spelled `homogeneous` field and retain `homogenous` as a deprecated
read alias. The compatibility-only `quaidsElas_()` procedure is also retained
through `0.x`; use `quaidsElasFit()` for supported application code.

Names deprecated in 0.8.0 (stage E of the fresh-user audit) keep working,
with the same results, until their removal in 1.0.0; each prints a one-time
notice naming its replacement. The
[migration table](docs/COMMAND_REFERENCE.md#migrating-from-deprecated-names)
lists them.

## Advanced and Compatibility Usage

Most applications should use [quaidsWorkflowFit](docs/command-reference/quaidsWorkflowFit.md)
(the [Quick Start](#quick-start) above). Call the individual procedures
directly when you need control over one step -- e.g. a custom evaluation
point for elasticities, or a Slutzky check at every sample observation
rather than just the mean:

```gauss
library quaids;

aCtl = quaidsSetModel(quaidsControlCreate(), "la-aids");   // LA-AIDS (Stable)
aCtl = quaidsSetRestrictions(aCtl, "homogeneity+symmetry");

pOut = quaidsPreflight(w, intcpt, prices, totexp, instr, aCtl);
if not pOut.ok;
    call printQuaidsPreflight(pOut);
    end;
endif;

qOut = quaidsFit(w, intcpt, prices, totexp, instr, aCtl);
if not qOut.converged;
    print "quaidsFit did not converge -- see qOut.iterations/qOut.finalErr.";
    end;
endif;

// the sample-mean evaluation point (constant + shifters, prices, totexp)
{ intcptPt, pricesPt, totexpPt } = quaidsEvalPoint(qOut, prices, totexp);

elasOut = quaidsElasFit(qOut.bestB, qOut.bestV, intcptPt, pricesPt, totexpPt, aCtl);
call printQuaidsElas(elasOut);

call quaidsSlutzky(qOut.bestB, qOut.intcptFull, prices, totexp, aCtl);
```

`quaidsFit()` is silent (no console output) and returns a `quaidsOut`
struct. For the original console-report behavior in one call, use the
backward-compatible wrapper instead:

```gauss
{ b1, v1, b2, v2 } = quaids(w, intcpt, prices, totexp, instr, aCtl);
```

Named GAUSS dataframes can be used instead of assembling matrices by hand:

```gauss
aCtl = quaidsSetModel(quaidsControlCreate(), "la-aids");   // LA-AIDS (Stable)
aCtl = quaidsSetRestrictions(aCtl, "homogeneity+symmetry");

data = loadd("mydata.csv");
qOut = quaidsFullFit(data, shareVars, extraVars, priceVars, "totexp", "instr", aCtl);
```

## Curvature Imposition (optional, `optmt`)

```gauss
library optmt, quaids;
#include quaidscurvature.src   // not in package.json's src array -- see docs/COMMAND_REFERENCE.md

// The curvature estimator iterates the translog price index, so start from
// iterated AIDS (Experimental: check qOut.converged and cOut.converged).
aCtl = quaidsControlCreate();
aCtl.linear = 1;
aCtl.maxiter = 100;
aCtl = quaidsSetRestrictions(aCtl, "homogeneity+symmetry"); // required -- quaidsCurvatureFit needs a
                        // homogeneity+symmetry-constrained starting fit
qOut = quaidsFit(w, intcpt, prices, totexp, instr, aCtl);

cOut = quaidsCurvatureFit(qOut, w, prices, totexp, aCtl);
call printQuaidsCurvature(cOut);
print "Slutzky eigenvalues at the sample mean (all should be <= 0):" cOut.eigenvalues';
```

Requires the [optmt](https://www.aptech.com) package installed separately
-- not a `library quaids;` dependency, so core estimation never requires
it. See `examples/10_curvature_imposition.e` for a full runnable example
and [docs/USAGE_GUIDE.md](docs/USAGE_GUIDE.md#imposing-curvature-diewert-wales)
for the AIDS/QUAIDS details and known standard-error limitations.

## Reporting (optional, `pubtable`)

```gauss
library pubtable, quaids;
#include quaids.sdf
#include pubtable_quaids.src   // not in package.json's src array -- see docs/COMMAND_REFERENCE.md

coefTbl = ptFromQuaids(qOut);
call ptExport(coefTbl, "results.tex");   // .tex/.md/.csv/.rtf/.html/.xlsx by extension

elasTbls = ptTablesFromQuaidsElas(elasOut);  // 3x1: income, uncompensated, compensated
call ptExportAll(elasTbls, "elasticities");

workflowTbls = ptTablesFromQuaidsWorkflow(wfOut);
call ptExportAll(workflowTbls, "workflow");
```

Requires the [pubtable](https://github.com/aptech/gauss_table_creator)
package installed separately. See `examples/13_pubtable_reporting.e` for
a full runnable example.

## Time-Varying-Parameter Estimation (optional, `sslib`)

Genuine time-varying-parameter (TVP) AIDS estimation via a Kalman filter:
coefficients evolve as a random walk over time, rather than being
constant across the sample -- distinct from `quaidsTrendFit()`'s own
cheap, one-shot linear-drift screening diagnostic (see
[Model & Feature Support Tiers](#model--feature-support-tiers)).

```gauss
library cmlmt, tsmt, sslib, quaids;
#include quaids.sdf
#include quaidstvp.src
#include quaidstvpkalman.src
#include quaidstvpmle.src
#include quaidstvpsmooth.src
#include quaidstvpelas.src
#include quaidstvpfit.src   // not in package.json's src array -- see docs/COMMAND_REFERENCE.md

n1 = cols(prices) - 1;
k_states = 2*n1 + n1*(n1+1)/2;

// H (observation covariance) stays fixed, not estimated -- a simple
// starting choice is a static fit's own residual variances. Use a static
// LA-AIDS fit (both switches): the TVP state has no quadratic term.
aCtl = quaidsSetModel(quaidsControlCreate(), "la-aids");   // LA-AIDS (Stable)
aCtl = quaidsSetRestrictions(aCtl, "homogeneity+symmetry");
qOut = quaidsFit(w, 0, prices, totexp, instr, aCtl);
H = diagrv(eye(n1), qOut.homogSse[1:n1]/qOut.nobs);
q0 = 0.1*meanc(diag(H))*ones(k_states, 1);   // scaled relative to H, not a flat tiny constant

tvpCtl = quaidsTVPControlCreate();
tvpCtl.maxIters = 500;   // cap the Q MLE at 500 iterations ...
tvpCtl.maxTime = 5;      // ... or 5 minutes (one CMLMT pass with sslib v2.1.2);
                         // required for the supported scope -- then check tvOut.mleRetcode == 0
tvOut = quaidsTVPFit(w, prices, totexp, H, q0, tvpCtl);
call printQuaidsTVP(tvOut);

// Cheap post-fit check: no refit and no additional Kalman-filter call.
dOut = quaidsTVPDiagnostics(tvOut);
print dOut.statusLabel;

{ er, ep, epc } = quaidsTVPElasFit(tvOut.smoothedState[., tvOut.nobs], n1, prices[tvOut.nobs, .]', totexp[tvOut.nobs], aCtl);
```

For a stronger but materially more expensive check, opt in to
`quaidsTVPMultiStartDiagnostics()`. It runs three fits from fixed `0.1x`,
`1x`, and `10x` starts, each capped by `tvpCtl.maxIters`/`maxTime` (set
finite caps), and compares their common-scale likelihoods.
Observed likelihood agreement is not a global-optimum or identification
claim, and a `SCALE-CAUTION` result can coexist with `startStable == 1`.
See [quaidsTVPDiagnostics](docs/command-reference/quaidsTVPDiagnostics.md)
and [quaidsTVPMultiStartDiagnostics](docs/command-reference/quaidsTVPMultiStartDiagnostics.md).

Requires the [sslib](https://github.com/aptech/gauss-state-space)
(`gauss-state-space`) package installed separately -- not a
`library quaids;` dependency, so core estimation never requires it. The
supported baseline is v2.1.2. Until that version is listed in the GAUSS
Package Manager, obtain it from the upstream
[v2.1.2 tag](https://github.com/aptech/gauss-state-space/tree/v2.1.2) or
from the package maintainer. The installed copy's commit is tracked in
`sslib.pin.json` and kept in sync
via `scripts/sync_sslib.ps1`/`scripts/verify_sslib_pin.ps1` (see that
file's own comments). See `examples/14_tvp_aids_estimation.e` for a full
runnable example.

Support tier: **Supported (scoped)**. This covers a fixed diagonal `H`,
finite caps and a mandatory `tvOut.mleRetcode == 0` check, with no
convergence guarantee. Use `quaidsTVPDiagnostics()` after a fit to summarize
optimizer convergence, fitted/starting-`Q` validity, and start-relative
fitted-`Q` scale; it does not validate `H` or the chosen caps. See
[Model & Feature Support Tiers](#model--feature-support-tiers) for the
exact scope.

## Examples

The `examples/` directory holds a numbered, read-in-order suite of 17
runnable GAUSS programs, one per feature area. Most fit LA-AIDS, the Stable
model; the few that need an iterated model say why. See
[examples/README.md](examples/README.md) for the list, which model each
uses, how to run them, and which three need an optional package
(`optmt`/`pubtable`/`sslib`).

## Testing

Maintainer test, build and release commands are in
[CONTRIBUTING.md](CONTRIBUTING.md#running-the-test-suite).

## Support

See [SUPPORT.md](SUPPORT.md) for the supported environment, where to
report a problem, and what to include in a bug report. Contributing?
See [CONTRIBUTING.md](CONTRIBUTING.md).

## Citation

See [CITATION.cff](CITATION.cff) for citation metadata, and cite the
underlying methodology (Deaton & Muellbauer 1980; Banks, Blundell &
Lewbel 1997) listed under [References](#references).

## License

The package license is listed in `package.json` (MIT). See
[LICENSE](LICENSE).

## References

- Deaton, A., Muellbauer, J. (1980). "An Almost Ideal Demand System."
  *American Economic Review*, 70(3), 312-326.
- Banks, J., Blundell, R., Lewbel, A. (1997). "Quadratic Engel Curves and
  Consumer Demand." *Review of Economics and Statistics*, 79(4), 527-539.
- Blanciforti, L., Green, R., King, G. (1986). *U.S. Consumer Behavior Over
  the Postwar Period: An Almost Ideal Demand System Analysis*. Giannini
  Foundation Monograph No. 40. Used for published-data cross-validation --
  see `tests/fixtures/published/SOURCE.md`.

## Author

[Eric Clower](mailto:eric.clower78@gmail.com)
