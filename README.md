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

Install the release zip in GAUSS using **Tools > Install Application**,
then load the library:

```gauss
library quaids;
```

Or build and install from this repo directly:

```powershell
powershell -ExecutionPolicy Bypass -File scripts\run_release_verification.ps1 -BuildArtifact -ForceArtifact -InstallArtifact
```

This builds `quaids <version>.zip`, verifies it, and installs it to your
GAUSS package directory (`<GaussHome>\pkgs\quaids` by default). See
[scripts/run_release_verification.ps1](scripts/run_release_verification.ps1)
for options.

## Quick Start

This is the shortest supported path from raw data to a validated result:
preflight diagnostics, estimation, a convergence check, predicted shares,
elasticities, and robust standard errors, in one call. It uses LA-AIDS
(`aCtl.linear = 1` and `aCtl.maxiter = 1`; both are needed), the
**stable** baseline model -- see
[Model & Feature Support Tiers](#model--feature-support-tiers) below
before switching to iterated AIDS or QUAIDS, both of which are
experimental and require checking `wfOut.converged`.

```gauss
library quaids;

// w: TxN budget shares. prices: TxN log prices (absolute). totexp: Tx1 log
// total expenditure (treated as endogenous). instr: TxH instruments.
// intcpt: TxK extra intercept-shifter variables, or 0 for none.
aCtl = quaidsControlCreate();
aCtl.linear = 1;   // 1 = AIDS/LA-AIDS (stable), 0 = QUAIDS (experimental)
aCtl.maxiter = 1;  // 1 = one-step Stone-index LA-AIDS (stable, no
                   // iteration to fail); see the support tiers section
                   // below before raising this
aCtl = quaidsSetHomogeneity(aCtl, 1);

wfOut = quaidsWorkflowFit(w, intcpt, prices, totexp, instr, aCtl);

if not wfOut.preflightOk;
    // Non-gating by design -- wfOut.preflightWarnings/preflightErrors
    // are counts of what preflight found. For the full diagnostic report,
    // call quaidsPreflight()/printQuaidsPreflight() directly.
    print "Preflight found data/design problems -- call quaidsPreflight() and printQuaidsPreflight() for details.";
endif;

if not wfOut.converged;
    // qOut.converged==1 means the iteration's tolerance check passed,
    // not that the fit is correct -- see the support tiers section.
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
[quaidsWorkflowScenarioFit](docs/command-reference/quaidsWorkflowScenarioFit.md)
for exact welfare (CV/EV) measures under a price-change scenario. For a
full walkthrough against real published data, including loading a CSV
with `loadd()` and interpreting every diagnostic, see
[examples/00_real_data_quickstart.e](examples/00_real_data_quickstart.e).

For direct control over each individual step instead of the bundled
workflow, or for the original console-report/legacy-wrapper behavior, see
[Advanced and Compatibility Usage](#advanced-and-compatibility-usage)
below.

## Model & Feature Support Tiers

| Component | Tier | Why |
| --- | --- | --- |
| LA-AIDS (`aCtl.linear = 1`, `aCtl.maxiter = 1`) | **Stable** | One-step Stone price index -- no iteration, so no convergence-failure mode. Tradeoff: linear-approximation bias (synthetic-validation tolerance 1.20 vs. 0.10 for the iterated models). |
| Stone QUAIDS (`aCtl.linear = 0`, `aCtl.maxiter = 1`; `qOut.model = "Stone QUAIDS"`) | Experimental | One-step Stone price index plus the quadratic term: a valid model, but **not** LA-AIDS, and no support tier has been measured for it. Before owner decision O16 (0.7.0 and earlier) it was labelled `"LA-AIDS"`, and the scenario engine reported it as Stable. |
| Iterated AIDS (`aCtl.linear=1`, `aCtl.maxiter>1`) | Experimental | A committed 200-seed sweep measured 58% combined failure at default settings (39% never converges, 19% converges to a self-consistent but wrong answer). Always check `qOut.converged`. |
| QUAIDS (`aCtl.linear=0`, `aCtl.maxiter>1`) -- `quaidsControlCreate()`'s actual default | Experimental (highest risk) | Same sweep measured 76% combined failure (54.5% never converges, 21.5% wrong). This is the library's own default combination -- do not rely on defaults without checking `qOut.converged`. |
| Zero-share correction (`quaidsZeroFit`) | Experimental | Inherits the base model's convergence risk above, plus a simplified (non-sandwich) SE formula, approximate adding-up in corrected coefficients, and a known non-trappable `glm()` crash mode on some inputs. |
| Curvature imposition (`quaidsCurvatureFit`, requires `optmt`) | Experimental | Delta-method SE are known-unreliable whenever the estimated Cholesky factor sits at the boundary of the constraint (a common outcome in testing) -- prefer `quaidsCurvatureBootstrapFit`/`quaidsCurvatureBootstrapCI`. QUAIDS curvature additionally needs damping (`aCtl.relax=.25`-ish) to converge at all. |
| Bootstrap / replicate-weight procedures | Inherits base model's tier | A resampled or replicate refit that itself fails to converge is dropped, not retried -- check the returned struct's `nCompleted`/`nFailed`. |
| Exogenous-expenditure mode, endogeneity test, weak-IV statistics (`quaidsSetExpenditureMode`, `quaidsExogeneityTest`, `quaidsEndogeneityFit`, `quaidsWeakIVFit`) | Experimental | IV stays the default. Every exogenous fit prints a warning that cannot be switched off; the mode does not change any model's tier. For all three models the endogeneity test met the frozen D-C2.2 protocol's pass rule (an overlap rule, not size control; the only permitted claim is the protocol's template sentence, see [Methodology notes](docs/METHODOLOGY_NOTES.md#expenditure-endogeneity-test-and-weak-instrument-statistics)); it over-rejected at T = 100, outside the protocol envelope. The robust endogeneity Wald is not reported; Stock-Yogo values are guidance only. |
| Solution-stability diagnostic (`quaidsStabilityDiagnostics`, `quaidsStabilityMultiStart`; 0.6.0) | Experimental (held-out validation failed G2 for QUAIDS; no production claim) | Flags iterated fits that should not be trusted, without changing them. The held-out evaluation (PR-202 stage D5, [results](https://github.com/ec78/gauss-aids-model/blob/master/dev/experiments/pr202_stability_d5/RESULTS.md)) failed the binding false-alarm gate for QUAIDS: 13/95 = 13.7% (CP95 7.5-22.3%) of correct fits flagged, above the 10% ceiling; AIDS passed at 2/159 = 1.3%. Every known-wrong structural case was detected (AIDS 27/27, QUAIDS 51/51). The cheap tier alone does not detect wrong fits. `startStable = 1` means no instability observed on a fixed grid, not proof of correctness. Fits wrong only in the nuisance `u` row were never flagged (0/57). |
| Distributional scenario engine (`quaidsHouseholdWelfareFit`, `quaidsWelfareIncidence`, `quaidsWelfareIncidenceFit`, `quaidsScenarioWorkflowFit`) | Inherits the base model's tier (point values only) | Exact household CV/EV and weighted incidence from the fitted coefficients; as reliable as the fit (Stable for LA-AIDS, Experimental for iterated AIDS/QUAIDS). The inherited tier applies to the point values; the SE components (`seParam`, `seDesign`) carry no tier. Checked against an independent Python reference and, for the design-based SE with strata/PSU/FPC, against R `survey`. No coverage claim for any interval; `seParam` and `seDesign` are separate components and no combined SE is reported. |
| Time-varying-parameter estimation (`quaidsTVPFit`, requires `sslib`) | **Supported (scoped)** | Release-gated (TVP promotion P8, 2026-10-17; SSLib 2.1.2 adoption re-gate passed 2026-10-19) only within this scope: a fixed, **diagonal** `H`; finite `tvpCtl.maxIters`/`tvpCtl.maxTime` (the defaults are CMLMT's own and effectively unbounded); and a **mandatory** `tvOut.mleRetcode == 0` check on every fit. There is no convergence guarantee, no standard-error claim (point elasticities/coefficients only) and no IV/endogeneity treatment of total expenditure. `H` must be supplied fixed rather than estimated. A non-diagonal `H` is validated for the fixed-`Q` log-likelihood only and is outside the supported estimation scope. `Q`'s individual per-state-element diagonal entries are only loosely identified even at moderate sample sizes (the aggregate mean is much better identified). With the pinned `sslib` v2.1.2 the MLE is one CMLMT pass, so the caps bound the whole MLE. SSLib 2.1.2 has library source identical to 2.1.1; this repository pins 2.1.2 in `sslib.pin.json` and retains the full-sample fixed-`Q` log-likelihood cross-check against statsmodels with diagonal and non-diagonal `H`. Scale (measured on one dataset, example 14's data and setup, with caps `maxIters = 500`/`maxTime = 5`): `n1=2` converges in 23 iterations; `n1=4` (`k_states=18`) converges (`mleRetcode = 0`) deterministically in 93 iterations, about 3.5-3.9 min; `n1=3` (`k_states=12`) does not converge and stops at the time cap (`mleRetcode = 11`, timing-dependent endpoint), or at an iteration cap (`mleRetcode = 2`, deterministic). No convergence guarantee at any `n1` -- see [quaidsTVPFit](docs/command-reference/quaidsTVPFit.md)'s own Remarks. |

**What `qOut.converged == 1` proves, and what it does not**: it means the
iteration's relative parameter change fell below `aCtl.err` before
`aCtl.maxiter` was reached -- nothing more. It does **not** prove the fixed
point found is unique or that it is the fixed point you intended: a
"converged-but-wrong" outcome in the sweep above is a fit that passes this
exact tolerance check while still being far from the true answer. Full
detail, including the damping mitigation (`aCtl.relax`): [Feature Support
Matrix](docs/FEATURE_SUPPORT_MATRIX.md#support-tier-summary) and [Usage
Guide](docs/USAGE_GUIDE.md#choosing-a-model-la-aids-vs-iterated-aids-vs-quaids).

**Stability check (0.6.0).** After an iterated fit, run
`quaidsStabilityDiagnostics(qOut)` (cheap, struct-only) and, when the result
matters, `quaidsStabilityMultiStart(...)` on the same inputs. The cheap tier
never establishes stability. The workflow helpers echo it in
`wfOut.stabilityStatus`/`stabilityLabel` and always set
`wfOut.stabilityEstablished = 0`; `postValid` is unchanged. The diagnostic
does not move iterated AIDS or QUAIDS out of Experimental: its held-out
evaluation (PR-202 stage D5, [results](https://github.com/ec78/gauss-aids-model/blob/master/dev/experiments/pr202_stability_d5/RESULTS.md)) failed the binding
false-alarm gate for QUAIDS (13/95 = 13.7% of correct fits flagged, above
the 10% ceiling), so it carries no production claim. PR-202 is closed as
is; no protocol revision is planned. See [what each stability flag
proves](docs/FEATURE_SUPPORT_MATRIX.md#what-each-stability-flag-proves).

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
  unconstrained (`aCtl = quaidsSetHomogeneity(aCtl, 0)`) for hypothesis testing.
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
- Dataframe/column-name entry point (`quaidsFull`) alongside the matrix API.
- Applied workflow entry point (`quaidsWorkflowFit`) that bundles
  `quaidsFit`, compact preflight diagnostics, mean-point predicted shares,
  elasticities, and robust or cluster-robust standard errors, including
  robust covariance propagation into shares/elasticities;
  `quaidsWorkflowScenarioFit` adds exact CV/EV and robust welfare SE for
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
`quaidsSetHomogeneity(aCtl, value)`. Returned fit/workflow structs expose the
correctly spelled `homogeneous` field and retain `homogenous` as a deprecated
read alias. The compatibility-only `quaidsElas_()` procedure is also retained
through `0.x`; use `quaidsElasFit()` for supported application code.

## Advanced and Compatibility Usage

Most applications should use [quaidsWorkflowFit](docs/command-reference/quaidsWorkflowFit.md)
(the [Quick Start](#quick-start) above). Call the individual procedures
directly when you need control over one step -- e.g. a custom evaluation
point for elasticities, or a Slutzky check at every sample observation
rather than just the mean:

```gauss
library quaids;

aCtl = quaidsControlCreate();
aCtl.linear = 1;
aCtl.maxiter = 1;
aCtl = quaidsSetHomogeneity(aCtl, 1);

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

n = qOut.n;
nint = qOut.nint;
m_ = meanc(qOut.intcptFull~prices~totexp);
intcptPt = m_[1:1+nint];
pricesPt = m_[1+nint+1:1+nint+n];
totexpPt = m_[1+nint+n+1];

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
data = loadd("mydata.csv");
qOut = quaidsFull(data, shareVars, priceVars, "totexp", "instr", extraVars, aCtl);
```

## Curvature Imposition (optional, `optmt`)

```gauss
library optmt, quaids;
#include quaidscurvature.src   // not in package.json's src array -- see docs/COMMAND_REFERENCE.md

aCtl.homogenous = 1;    // required -- quaidsCurvatureFit needs a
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
aCtl = quaidsControlCreate();
aCtl.linear = 1;
aCtl.maxiter = 1;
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

The `examples/` directory contains a numbered, read-in-order suite of 17
runnable GAUSS programs -- one per major feature area, from basic
estimation through curvature imposition, survey weighting,
publication-quality reporting, and time-varying-parameter estimation --
sharing a small, well-commented synthetic household-budget dataset
(`examples/example_data.src`). See [examples/README.md](examples/README.md)
for the full list, run instructions, and which three examples need an
optional package (`optmt`/`pubtable`/`sslib`) installed.

## Testing

Run the source-tree test suite, including package-manifest consistency and
expected guard-error checks:

```powershell
powershell -ExecutionPolicy Bypass -File tests\run_source_tests.ps1
```

The default GitHub Actions workflow runs this source-tree suite with
`-SkipBootstrap` and does not install the package. Before a release, run the
installed-package gate below or the full release verification command so
`library quaids;` and the generated catalog are tested too.

After building and installing the package, verify the installed public API:

```gauss
tgauss -b -x tests/package_public_api.e
```

Build and verify a release artifact:

```powershell
powershell -ExecutionPolicy Bypass -File scripts\build_package.ps1 -Force
```

Run the full release gate, including artifact installation into the GAUSS
package directory:

```powershell
powershell -ExecutionPolicy Bypass -File scripts\run_release_verification.ps1 -InstallArtifact
```

## Support

See [SUPPORT.md](SUPPORT.md) for the supported environment, where to
report a problem, and what to include in a bug report. Contributing?
See [CONTRIBUTING.md](CONTRIBUTING.md).

## Citation

See [CITATION.cff](CITATION.cff) for citation metadata, and cite the
underlying methodology:

- Deaton, A., Muellbauer, J. (1980). "An Almost Ideal Demand System."
  *American Economic Review*, 70(3), 312-326.
- Banks, J., Blundell, R., Lewbel, A. (1997). "Quadratic Engel Curves and
  Consumer Demand." *Review of Economics and Statistics*, 79(4), 527-539.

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
