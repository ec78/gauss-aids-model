# Troubleshooting and Interpretation Guide

A symptom-to-action reference for the failure modes real users hit, plus
which result fields to check before trusting coefficients, elasticities,
welfare measures, or curvature results. If your data itself is the issue
(not an error message), see the [Data Preparation
Guide](DATA_PREPARATION_GUIDE.md) instead.

## Symptom-to-Action Table

| Symptom | Likely cause | Recommended action |
| --- | --- | --- |
| `library quaids;` fails, or any `quaidsFit()`/`quaidsControlCreate()` call throws an undefined-symbol/undefined-procedure error immediately | The package was never installed, or the install is stale/incomplete | Reinstall via **Tools > Install Application** (or `scripts/run_release_verification.ps1 -BuildArtifact -ForceArtifact -InstallArtifact` from this repo), then retry with a fresh `new;` session. See [README's Installation section](../README.md#installation). |
| `error G0507: Undefined structure 'quaidsOut'` (or similar, for any struct name) in a custom script that `#include`s individual `.src` files directly | `quaids.sdf` was not included before the file that references its structs -- GAUSS does not guarantee struct registration order across separately `#include`d files | Add `#include quaids.sdf` (or `#include quaidsutil.src`, which already includes it) as the *first* line of your script, before any other `quaids*.src` include. Every file in `package.json`'s own `src` array already self-includes `quaids.sdf` for exactly this reason. |
| `error G0025: Undefined symbol: 'X'` for a proc you expect to exist (e.g. `quaidsCurvatureFit`, `ptFromQuaids`) | An optional-adapter module (curvature or `pubtable` reporting) was not `#include`d after its `library` statement -- these are deliberately not part of `library quaids;`'s own lazy-load catalog | Add the module's own `#include` line: `#include quaidscurvature.src` (after `library optmt, quaids;`) or `#include pubtable_quaids.src` (after `library pubtable, quaids;` and `#include quaids.sdf`). See [Curvature Imposition](../README.md#curvature-imposition-optional-optmt) or [Reporting](../README.md#reporting-optional-pubtable) in the README. |
| `error G0025` for a core proc (`quaidsFit`, `quaidsElasFit`, ...) that should always be available under `library quaids;` | A stale or corrupted `.lcg` catalog on the installed package -- confirmed to happen in practice (a real, previously-encountered finding, not hypothetical) | Reinstall the package fresh (see the first row above); this regenerates the catalog. |
| `Undefined symbol` for a TSMT procedure (`cusum`, `constrain_stationary`, ...) in a TVP script that loads `sslib` | Another installed package's `tsmt.lcg` catalog hides the real TSMT catalog | See [`library sslib` gives Undefined symbol in a tsmt procedure](#library-sslib-gives-undefined-symbol-in-a-tsmt-procedure) below. |
| A dataframe column selection throws `error G0472: Invalid name` (or similar) inside `quaidsFullFit()` | A name in `shareVars`/`priceVars`/`totexpVar`/`instrVars`/`extraVars` does not match an actual column in your loaded dataframe -- often a typo, or a transformed column (e.g. a log price) that was never added via `dfaddcol()` | Double-check every column name against `data`'s actual columns, and confirm required transforms were applied first -- see [Data Preparation Guide, Section 2](DATA_PREPARATION_GUIDE.md#2-price-and-expenditure-transformations-and-unit-consistency). |
| `quaidsFit: prices and totexp must have one row per row of w`, `quaidsFit: intcpt must be scalar 0 or have one row per row of w`, `quaidsFit: instr must have one row per row of w`, or `quaidsFit: prices and w must have the same number of columns` (before 0.8.0: a raw GAUSS shape error such as `Rows don't match`) | `w`/`intcpt`/`prices`/`totexp`/`instr` have inconsistent row counts, or `w`/`prices` have a different number of goods (columns) | Fix the input shapes. [quaidsPreflight](command-reference/quaidsPreflight.md)'s `dimensionsOk` check reports the same problems, with the rest of its data checks, before fitting. |
| `quaidsRobustFit: qOut was fitted with a sampling weight; pass the same vector as weight=.` (or `... fitted without a sampling weight ...`, `weight is not the vector used in the fit`, `w has a different number of rows from the fitted sample`) | From 0.8.0 the robust sandwich must use the fit's own sample and weight; before, a mismatch gave an unweighted sandwich around weighted coefficients without a message | Pass the fit's `w`, `prices`, `totexp` and the same `weight=` vector, or a rescaled copy (none, or a constant weight, for an unweighted fit). |
| A specific, named "must be..." error at the top of the call (`aCtl.b0 must be scalar 0 or an ng x n reduced raw coefficient matrix...`, `replicateWeights must have one row per observation`, `scaleFactor must be positive`, `weight must be scalar 0 or a Tx1 vector...`, `clusterId must be scalar 0 or a Tx1 vector...`) | An explicit, deliberate input-validation guard rejected a malformed argument -- these are not bugs, they are fail-fast checks | The error message itself states the exact required shape/value; fix the argument accordingly. Each guard has a dedicated test in `tests/guard_error_cases/` if you want to see a minimal reproduction. |
| `quaidsRobustFit`/`quaidsCurvatureFit` errors with `"... must come from a converged quaidsFit() result"` | You passed a `qOut` where `qOut.converged == 0` into a post-estimation proc that requires a converged base fit | Check `qOut.converged` immediately after `quaidsFit()` and stop before calling any post-estimation proc if it is `0` -- see [What Establishes a Result's Validity](#what-establishes-a-results-validity) below. |
| `quaidsCurvatureFit` errors with `"... qOut.symValid=1"` | Curvature imposition requires a homogeneity+symmetry-constrained starting fit, but the supplied `qOut` was fit unconstrained (`quaidsSetRestrictions(aCtl, "none")`) or its symmetry stage itself failed | Fit with `aCtl = quaidsSetRestrictions(aCtl, "homogeneity+symmetry");` and confirm `qOut.symValid == 1` before calling `quaidsCurvatureFit`. |
| `weakIV == 1` from `quaidsPreflight`, or a very large first-stage standard error | Your instrument(s) are not strongly correlated with log total expenditure | See [Data Preparation Guide, Section 5](DATA_PREPARATION_GUIDE.md#5-instrument-selection-and-weak-instrument-diagnostics) -- choose a stronger instrument if possible; treat estimates with caution otherwise. |
| `weakIV == 1` appears on a dataset where it used to be `0` (or the reverse) | Since 0.7.0 `weakIV` compares the excluded-instrument partial F (`ivPartialF`) with the Stock-Yogo 10% maximal-size value (`ivWeakThreshold`), not the overall first-stage F (`ivFstat`) with 10 | Read `ivPartialF` and `ivWeakThreshold`; `ivFstat` can be large from price effects alone. Use [quaidsWeakIVFit](command-reference/quaidsWeakIVFit.md) for the robust F; Stock-Yogo values are guidance only. |
| `WARNING: log total expenditure treated as EXOGENOUS ...` is printed | The fit runs in exogenous mode (`quaidsSetExpenditureMode(aCtl, "exogenous")`); the warning cannot be switched off | Intended only for like-for-like comparisons or after a non-rejected endogeneity test with adequate instruments. Read the test in the warning (or `qOut.endogTestPval`); if it rejects, use the default IV mode. See the [usage guide](USAGE_GUIDE.md#instrumental-variables-default-and-exogenous-mode). |
| `... exogeneity is UNTESTED (no instruments supplied)` | Exogenous mode with `instr = 0` | Supply instruments to get the endogeneity test, or accept that exogeneity is an untested assumption. |
| `qOut.endogTestValid == 0` with `endogTestReason` `"auxiliary IV fit did not converge"` or `"u-block covariance not positive definite"` | The IV fit the test needs failed (iterated AIDS/QUAIDS convergence), or its `u` block is singular | The test is unavailable, not passed. Check the IV fit itself (`quaidsFit` in IV mode, `qOut.converged`); try LA-AIDS for the test. `"not computed for an internal refit"` means the private `aCtl._exogInner` field was set: never set it by hand. |
| `endogRobustStat` is always missing | The robust (HC1/CR1) endogeneity Wald is not reported in this release; `endogRobustReason` says why (in `quaidsOut`, `quaidsWorkflowOut` and, since 0.8.0, `quaidsEndogOut`, whose short `robustStat`/`robustReason` names are deprecated) | Use the classical test (`endogTestStat`, `quaidsExogeneityTest`). |
| `quaidsZeroFit`/`quaidsTrendFit`/`quaidsStabilityDiagnostics`/`quaidsStabilityMultiStart`/`quaidsCurvatureFit`/`quaidsCurvatureBootstrapFit` stops with an exogenous-mode error | These procedures do not support exogenous mode | Use the default IV mode (`quaidsSetExpenditureMode(aCtl, "iv")`). |
| `quaidsPreflight` hard-fails on `shareAddOk` or `negativeShareCount` | Real, rounded data rarely sums to floating-point-exact `1`; negative shares usually indicate a genuine data error | See [Data Preparation Guide, Section 1](DATA_PREPARATION_GUIDE.md#1-budget-shares-and-total-expenditure) (row-normalize) and [Section 4](DATA_PREPARATION_GUIDE.md#4-missing-values-invalid-observations-zeros-and-corner-solutions) (negative shares/corner solutions). |
| `qOut.converged == 0` after fitting with `aCtl.maxiter > 1` | The iterated estimator has no global-convergence guarantee -- a real, measured, and documented failure rate (58% for iterated AIDS, 76% for QUAIDS at default settings) | Try `aCtl.relax = .75` (a modest, evidence-backed mitigation), or fall back to the stable LA-AIDS baseline (`aCtl.linear = 1` and `aCtl.maxiter = 1`). See [Model & Feature Support Tiers](../README.md#model--feature-support-tiers). |
| The fit reports `qOut.converged == 1` but coefficients look economically implausible (wrong signs, extreme magnitudes) | A real, distinct failure mode from non-convergence: the iteration reached its OWN tolerance at a self-consistent but wrong fixed point ("converged-but-wrong" in the measured sweep, 19-21.5% of fits at default settings) -- `qOut.converged` proves tolerance convergence only, never solution uniqueness | There is no automated multi-start/stability diagnostic in this release (tracked as a deferred roadmap item). Manually cross-check: does `aCtl.relax = .75` or a different `aCtl.b0` starting value converge to a materially different answer? Do the signs/magnitudes match economic priors (e.g. own-price elasticities generally negative)? Compare against the stable LA-AIDS fit on the same data as a sanity baseline. See [Model & Feature Support Tiers](../README.md#model--feature-support-tiers) for the full caveat. |
| `bootOut.nCompleted` is far below `nRequested` (curvature or robust bootstrap), or `rOut.nCompleted` is far below the number of replicate columns supplied (`quaidsReplicateWeightFit`) | Individual replicates/resamples are failing to converge or hitting a low-effective-sample-size guard, and are dropped rather than retried (bootstrap resamples get up to `5x` attempts to reach `B`; replicate-weight columns are fixed and never redrawn) | A low completion count is itself informative -- it suggests the base model/data combination is fragile. Check `nFailed` too; if most replicates fail, treat the resulting SE with real caution rather than as a routine result. See [quaidsCurvatureBootstrapFit](command-reference/quaidsCurvatureBootstrapFit.md), [quaidsRobustBootstrapFit](command-reference/quaidsRobustBootstrapFit.md), or [quaidsReplicateWeightFit](command-reference/quaidsReplicateWeightFit.md). |
| `error G0025` for `ptFromQuaids`/`ptExport`/similar, or a `pubtable`/`optmt`-not-found error | The optional `pubtable`/`optmt` package is not installed, or was not loaded/`#include`d correctly | Install the optional package separately, then follow the exact `library`/`#include` pattern shown in [Reporting](../README.md#reporting-optional-pubtable) or [Curvature Imposition](../README.md#curvature-imposition-optional-optmt) -- both require the combined `library <pkg>, quaids;` form, not two separate `library` statements (a real GAUSS quirk: a second `library` statement can break an earlier one's own cross-file symbol resolution). |
| `hw.nInvalid > 0` from `quaidsHouseholdWelfareFit`, or a non-zero `inc.excludedWeightShare` | Some households are outside the fitted demand system's domain at their own prices and expenditure: `invalidReason` `1` (`ln x - a(p)` or the QUAIDS denominator near zero), `2` (non-finite CV/EV), `3` (a fitted base share outside `[0, 1]`), `4` (Slutsky matrix not NSD, only with `checkCurvature = 1`) | Inspect `hw.invalidReason` and `hw.w0` for those rows. They are excluded from every aggregate with their weight share reported, never silently. A large excluded share means the incidence table describes only part of the population; consider a better-fitting model, or `onInvalid = "error"` to stop instead. |
| `quaidsWelfareIncidence` stops with "a stratum has a single sampled PSU" | A stratum has one sampled PSU, so its variance contribution is not estimable; `des.singletonPSU` defaults to `"error"` | Set `des.singletonPSU = "certainty"` (the stratum contributes 0, for a certainty PSU) or `"centered"` (deviation from the grand mean, R `survey`'s `lonely.psu = "adjust"`), or collapse strata. |
| `quaidsWelfareIncidence` stops with "fpc is inconsistent" | `des.fpc` mixes fractions and counts, is not constant within a stratum, has a fraction outside `[0, 1]`, or has a PSU population count below the number of sampled PSUs | Give one value per stratum, either the sampling fraction or the stratum PSU population count. See [quaidsSurveyDesignCreate](command-reference/quaidsSurveyDesignCreate.md). |
| LA-AIDS household CV/EV change a lot with `aCtl.alpha0`, and the table prints a Stone-index `alpha0` note | Stone-index estimates have no deflator constant; any `alpha0 /= 0` is an assumption that moves the results without an error | Evaluate LA-AIDS (and TVP) coefficients at `aCtl.alpha0 = 0`, the default. |

## What Establishes a Result's Validity

Every estimation/post-estimation struct in this library carries explicit
fields that tell you whether its contents are trustworthy -- check these
*before* reading coefficients, elasticities, welfare measures, or
curvature results, not after:

- **[quaidsFit](command-reference/quaidsFit.md)** (`qOut`): check
  `qOut.converged` first (see the non-convergence rows above -- and note
  it proves tolerance convergence only, not correctness). If
  `quaidsSetRestrictions(aCtl, "homogeneity+symmetry")`, also check `qOut.symValid` before trusting
  `qOut.bS`/`qOut.vS`/`qOut.symStat`/`qOut.symPval` -- a failed symmetry
  restriction (e.g. a non-positive-definite intermediate matrix) leaves
  `symValid = 0` and falls back to the homogeneity-constrained estimate.
  `qOut.bestB`/`qOut.bestV` always reflect the most-constrained estimate
  that actually succeeded.
- **[quaidsPreflight](command-reference/quaidsPreflight.md)** (`pOut`):
  check `pOut.ok` before proceeding to fit at all -- `0` means a hard
  data/design problem (see the table above); a `1` with warnings is safe
  to proceed on but worth reading.
- **[quaidsWorkflowFit](command-reference/quaidsWorkflowFit.md)** /
  **[quaidsWorkflowWelfareFit](command-reference/quaidsWorkflowWelfareFit.md)**
  (`wfOut`): `wfOut.converged` gates everything else. `wfOut.postValid`
  must be `1` before reading `shares`/`incomeElas`/`priceElas`/
  `compPriceElas`; `wfOut.robustValid`/`postRobustValid` must be `1`
  before reading any `*RobustSE`/`*RobustV` field; `wfOut.welfareValid`/
  `welfareRobustValid` (only set by `quaidsWorkflowWelfareFit`) gate
  `cv`/`ev`/`seCV`/`seEV` and their robust counterparts respectively.
- **[quaidsCurvatureFit](command-reference/quaidsCurvatureFit.md)**
  (`cOut`): check `cOut.converged` -- the proc itself already refuses to
  run on a `qOut` that isn't converged with `symValid=1` (see the error
  rows above), but the curvature-imposition outer loop has its own,
  separate convergence question.
- **[quaidsZeroFit](command-reference/quaidsZeroFit.md)** (`zOut`): check
  `zOut.converged` first, then `zOut.probitConverged` (one flag per good
  -- a failed first-stage probit for any good undermines that good's
  correction specifically), then `zOut.symValid` if
  `quaidsSetRestrictions(aCtl, "homogeneity+symmetry")`, mirroring `qOut`'s own three-tier check above.
- **Bootstrap/replicate-weight structs**
  ([quaidsCurvatureBootstrapFit](command-reference/quaidsCurvatureBootstrapFit.md),
  [quaidsRobustBootstrapFit](command-reference/quaidsRobustBootstrapFit.md),
  [quaidsReplicateWeightFit](command-reference/quaidsReplicateWeightFit.md)):
  check `nCompleted` relative to `nRequested`/the number of supplied
  replicate columns (see the table above) before trusting the reported
  `seBoot`/`se`.
- **[quaidsElasFit](command-reference/quaidsElasFit.md)**,
  **[quaidsSharesFit](command-reference/quaidsSharesFit.md)**,
  **[quaidsWelfareFit](command-reference/quaidsWelfareFit.md)**: these
  are pure closed-form evaluations at a point, given an already-fitted
  `bestB`/`bestV` -- they carry no separate validity flag of their own;
  their trustworthiness is entirely inherited from whichever upstream
  `qOut`/`wfOut` you evaluated them against.

## Robust Sandwich vs. Bootstrap: Which Should I Use?

Both [quaidsRobustFit](command-reference/quaidsRobustFit.md) (closed-form
sandwich) and
[quaidsRobustBootstrapFit](command-reference/quaidsRobustBootstrapFit.md)
(resampling) answer the same question -- heteroskedasticity- or
cluster-robust standard errors -- but with a real, measured tradeoff:

- **The closed-form sandwich is fast** (one extra pass over already-fitted
  data, no refitting), but its **bread is a simplified formula**
  (`inv(gg)`-based, not `quaidsFit()`'s own nonlinear-price-index-feedback-
  corrected Jacobian, no restriction stage, no first-stage variance).
  It is the exact per-equation HC1/CR1 sandwich for LA-AIDS/QUAIDS with
  `aCtl.maxiter = 1` and `quaidsSetRestrictions(aCtl, "none")`. **If your robust SE are
  10-100x larger than `qOut`'s classical SE, you are on 0.6.0 or
  earlier**: those versions reported robust SE about `sqrt(nobs)` too
  large. Upgrade to 0.6.1 and rerun.
- **The bootstrap resamples and refits the actual estimator** (`B`
  replications of `quaidsFit()` on resampled data), so its `seBoot`
  includes the terms the simplified bread omits -- at the cost of
  real runtime (`B` full refits; a single QUAIDS fit is meaningfully
  slower than a single AIDS fit, so choose `B` deliberately, especially
  for QUAIDS).

**Recommendation**: the sandwich is **not** a conservative upper bound.
It differs from the full estimator's variance only by the terms its
simplified bread leaves out (the price-index feedback of the iterated
models, the homogeneity/symmetry restriction stage, and the first-stage
variance of the IV control function), and those terms do not have a
known sign, so the sandwich can be too small as well as too large. Use
`quaidsRobustFit()` alone when it is close to exact: one-step fits
(`aCtl.maxiter = 1`) without restrictions (`quaidsSetRestrictions(aCtl, "none")`), where
it is the per-equation HC1/CR1 sandwich and leaves out only the
first-stage variance, or a quick look at heteroskedasticity/clustering
before a final run. Run `quaidsRobustBootstrapFit()` and prefer `seBoot`
when the omitted terms can matter: iterated AIDS/QUAIDS, a restricted
fit, a weak or only moderately strong instrument, or SEs that go into a
paper. Both are silent, struct-returning, and can be run in the same
script.

## `library sslib` gives Undefined symbol in a tsmt procedure

**Symptom.** A TVP script (`library cmlmt, tsmt, sslib, quaids;`, for
example `examples/14_tvp_aids_estimation.e`) stops with a plain
`Undefined symbol` error for a TSMT procedure such as `cusum` or
`constrain_stationary`, with no other hint.

**Cause.** GAUSS resolves the `$(PACKAGEDIR)\*\lib` entry of
`extra_lib_path` in `gauss.cfg` alphabetically. If another installed
package (for example an older `timeseries` package) ships its own library
catalog also named `tsmt.lcg`, that catalog is found first and hides the
real `pkgs\tsmt\lib\tsmt.lcg`.

**Fix, without editing your shared `gauss.cfg`.** Copy `gauss.cfg` from
your GAUSS home to a new directory and, in the copy, list the TSMT library
directory explicitly before the wildcard:

```
extra_lib_path = $(GAUSSDIR)\gaussplot\lib;$(PACKAGEDIR)\tsmt\lib;$(PACKAGEDIR)\*\lib
```

Then point the `GAUSS26_CFG` environment variable at that directory for the
GAUSS session that runs the TVP script (for example, in PowerShell,
`$env:GAUSS26_CFG = "C:\path\to\cfg_dir"` before `tgauss -b -x ...`).
The source distribution ships a ready-made copy for the default install
layout in `tests/gauss26_cfg_override/`.

## See Also

- [Data Preparation Guide](DATA_PREPARATION_GUIDE.md) -- for data
  problems rather than error messages or code-level failures.
- [Feature support matrix](FEATURE_SUPPORT_MATRIX.md) -- what is and is
  not supported.
- [Model & Feature Support Tiers](../README.md#model--feature-support-tiers) --
  the full convergence-reliability data referenced throughout this guide.
