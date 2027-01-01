# Feature Support Matrix

This matrix summarizes the current public support surface across the three
model choices `quaidsFit()` (and its wrappers `quaids()`/`quaidsFullFit()`)
selects via `aCtl.linear`/`aCtl.maxiter` -- see the
[usage guide](USAGE_GUIDE.md#choosing-a-model-la-aids-vs-iterated-aids-vs-quaids)
for the exact switch values.

## Support Tier Summary

A new user should be able to identify the stable baseline and the extra
checks experimental estimators require without reading internal roadmap
files -- this section is that summary. See the README's own [Model &
Feature Support Tiers](../README.md#model--feature-support-tiers) for the
same table in a shorter form next to the quick start.

| Component | Tier | Why |
| --- | --- | --- |
| LA-AIDS (`aCtl.linear = 1`, `aCtl.maxiter = 1`) | **Stable** | One-step Stone price index -- no iteration, so no convergence-failure mode of this kind exists. Tradeoff: linear-approximation bias (see the synthetic-validation tolerance of 1.20 vs. 0.10 for the iterated models). |
| Stone QUAIDS (`aCtl.linear = 0`, `aCtl.maxiter = 1`; `qOut.model = "Stone QUAIDS"`) | Experimental | One-step Stone price index plus the quadratic term: a valid model, but **not** LA-AIDS, and no support tier has been measured for it. In 0.7.0 and earlier it was labelled `"LA-AIDS"`, and the scenario engine reported it as Stable. |
| Iterated AIDS (`aCtl.linear=1`, `aCtl.maxiter>1`) | Experimental | A committed 200-seed sweep measured 58% combined failure at default settings (39% never converges, 19% converges to a self-consistent but wrong answer). Always check `qOut.converged`; `aCtl.relax=.75` measurably helps (see Notes below). |
| QUAIDS (`aCtl.linear=0`, `aCtl.maxiter>1`) -- `quaidsControlCreate()`'s actual shipped default | Experimental (highest measured risk) | Same sweep measured 76% combined failure (54.5% never converges, 21.5% wrong). This is the library's own default combination -- do not rely on the coded defaults without explicitly checking `qOut.converged`. |
| Zero-share correction (`quaidsZeroFit`) | Experimental | Inherits the base model's convergence risk above (with `aCtl.maxiter > 1` it runs the same translog-price-index iteration), plus a simplified (non-sandwich) SE formula, approximate (not exact) adding-up in the corrected coefficients, and a known, non-trappable GAUSS `glm()` crash mode on some inputs -- see Notes below. |
| Curvature imposition (`quaidsCurvatureFit`, requires `optmt`) | Experimental | Delta-method standard errors are known-unreliable whenever the estimated Cholesky factor sits at the boundary of the negative-semidefinite cone, a common outcome in this library's own test fixtures -- prefer `quaidsCurvatureBootstrapFit`/`quaidsCurvatureBootstrapCI`. QUAIDS curvature additionally requires damping (`aCtl.relax=.25`-ish) to converge at all -- see Notes below. |
| Bootstrap / replicate-weight procedures (`quaidsCurvatureBootstrapFit`, `quaidsRobustBootstrapFit`, `quaidsReplicateWeightFit`) | Inherits the base model's tier | Each resample or caller-supplied replicate is an independent refit of the base model above -- a replicate that itself fails to converge (or falls below a minimum effective sample size) is dropped, not retried. Check the returned struct's `nCompleted`/`nFailed` (or `nRequested`/`nAttempts`) before trusting the reported SE. |
| Distributional scenario engine (`quaidsHouseholdWelfareFit`, `quaidsWelfareIncidence`, `quaidsWelfareIncidenceFit`, `quaidsScenarioWorkflowFit`; 0.7.0) | Inherits the base model's tier (point values only) | Exact household-level CV/EV, first- and second-order approximations, revenue and excess burden, and survey-weighted incidence tables, from any fitted coefficient matrix. The numbers are only as reliable as the fit: Stable for LA-AIDS (evaluate at `aCtl.alpha0 = 0`), Experimental for iterated AIDS and QUAIDS. Checked against an independent Python reference (R1: household values, groups, group statistics to `1e-8`, `seDesign` to `1e-6`) and, for `seDesign` with strata/PSU/FPC and both singleton-PSU options, against R `survey` (R2). `seParam` (delta method) and `seDesign` (linearization) are reported separately and never added. No coverage claim for any interval: the inherited tier applies to the point values, and the SE components carry no tier (the `tier` printed by `printQuaidsIncidence` above the SE columns refers to the point values). Strata/FPC enter the aggregation stage only, not the parameter covariance. Not in 0.7.0: refit-and-reaggregate replication, multi-scenario comparison, a `pubtable` adapter. See [methodology](METHODOLOGY_NOTES.md#distributional-welfare-and-incidence). |
| Time-varying-parameter estimation (`quaidsTVPFit`, requires `sslib`) | **Supported (scoped)** | Release-gated (2026-10-17; pinned `sslib` v2.1.2, whose library source is identical to v2.1.1; adoption re-gate passed 2026-10-19) only for a fixed, **diagonal** `H`, finite `tvpCtl.maxIters`/`tvpCtl.maxTime`, and a **mandatory** `tvOut.mleRetcode == 0` check on every fit. No convergence guarantee: on example 14's data, `n1=3` was measured not to converge within its caps. No standard-error claim and no IV/endogeneity treatment of total expenditure. A non-diagonal `H` is validated for the fixed-`Q` log-likelihood only (against statsmodels) and is outside the supported estimation scope. Full scope and measurements: [quaidsTVPFit](command-reference/quaidsTVPFit.md). |
| Exogenous-expenditure mode, endogeneity test and weak-IV statistics (`quaidsSetExpenditureMode`, `quaidsExogeneityTest`, `quaidsEndogeneityFit`, `quaidsWeakIVFit`) | Experimental | Opt-in alternative to the IV default; every exogenous fit prints a warning that cannot be switched off. The mode does not change any model's tier (it removes the control function, not the iteration). Exogenous LA-AIDS matches R `systemfit`/`micEconAids` on Blanciforti86 to `1e-9`; weak-IV statistics match R and `statsmodels` to `1e-8`. For all three models the endogeneity test met the frozen endogeneity-test protocol's pass rule (an overlap rule, not size control); the only permitted claim is the protocol's template sentence in the [methodology notes](METHODOLOGY_NOTES.md#expenditure-endogeneity-test-and-weak-instrument-statistics), and at T = 100 (outside the protocol envelope) it over-rejected (8.0% to 8.95% at 5%). The robust (HC1/CR1) endogeneity Wald is not reported in this release. Stock-Yogo values are guidance only. Not supported in exogenous mode: zero-share correction, trend screening, stability diagnostics, curvature. |
| Solution-stability diagnostic (`quaidsStabilityDiagnostics`, `quaidsStabilityMultiStart`; 0.6.0) | Experimental (held-out validation failed its 10% false-alarm ceiling for QUAIDS; no production claim) | Checks whether an iterated AIDS/QUAIDS fit should be trusted; it does not change the fit and never returns another estimate. The cheap tier is struct-only and never establishes stability. The opt-in multi-start tier runs 8 fixed restarts plus a direct-LM criterion probe. Calibrated on development seeds 1-30 only (one synthetic DGP, N = 5, T = 3000). There it flagged all 6 structurally wrong converged fits, 1 of 3 fits wrong only in the `u` row, and 0 of 19 clean correct fits; these are development results, not detection rates. The held-out evaluation (seeds 31-200 and 6001-6200, independently reviewed) **failed the binding false-alarm gate (at most 10% of correct fits flagged) for QUAIDS**: 13/95 = 13.7% (CP95 7.5-22.3%) of correctly converged QUAIDS fits were flagged, above the 10% ceiling. AIDS passed that gate at 2/159 = 1.3% (CP95 0.2-4.5%). Every known-wrong structural case was detected (AIDS 27/27, QUAIDS 51/51). Known limitation: fits wrong only in the `u` row were never flagged (0/57). The cheap tier alone does not detect wrong fits. Under the frozen protocol's fail rule the result is published as is, iterated AIDS and QUAIDS stay Experimental, and there is no production claim; no protocol revision is planned ([D5 results](https://github.com/ec78/gauss-aids-model/blob/master/dev/experiments/pr202_stability_d5/RESULTS.md)). See [what each flag proves](#what-each-stability-flag-proves) below. |
| TVP post-fit and multi-start diagnostics (`quaidsTVPDiagnostics`, `quaidsTVPMultiStartDiagnostics`; requires `sslib`) | **Supported (scoped)** | The post-fit tier is a cheap summary of convergence, `Q` validity, and start-relative scale. The opt-in tier runs the fixed `0.1x`/`1x`/`10x` start grid and compares observed filter likelihoods at `1e-6*nobs`. Neither is a global-optimum, identification, statistical-boundary, standard-error, or confidence-interval claim. `SCALE-CAUTION` can coexist with likelihood agreement. See [quaidsTVPDiagnostics](command-reference/quaidsTVPDiagnostics.md) and [quaidsTVPMultiStartDiagnostics](command-reference/quaidsTVPMultiStartDiagnostics.md). |

**What `qOut.converged == 1` proves, and what it does not**: for an
iterated fit it means the relative parameter change at the last iteration
(`err = max(abs((b-b0)/b0))`) was at most `aCtl.err`, possibly on the
final allowed iteration -- nothing more. It does
**not** prove the fixed point found is unique, or that it is the fixed
point you intended: the "converged-but-wrong" bucket in the sweep above is
defined as exactly this -- a fit that satisfies this tolerance test while
still landing far (>10x the normal structural tolerance) from the true
answer on a known synthetic DGP. Naive successive-substitution on this
nonlinear FGLS system can have multiple fixed points for a bad price draw;
no amount of tolerance-tightening or damping changes which basin of
attraction a given dataset's iteration falls into. For `aCtl.maxiter = 1`
(LA-AIDS, or the one-step Stone QUAIDS), `qOut.converged` is unconditionally `1` (there is no iteration
to fail) and this caveat does not apply.

### What each stability flag proves

The 0.6.0 solution-stability diagnostic adds flags on top of
`qOut.converged`. None of them is a correctness claim.

| Flag | Proves | Does not prove |
| --- | --- | --- |
| `qOut.converged == 1` | the iteration met `aCtl.err` within `aCtl.maxiter` | that the fixed point is unique or the intended one |
| `quaidsStabilityDiagnostics()` `NO-CAUTION` (status `0`) | no visible sign of failure in the returned `quaidsOut` (converged below the cap, finite coefficients and criterion, a valid symmetry block, and for QUAIDS no slow iteration tail or high iteration fraction) | stability or correctness: on the development seeds this tier detected none of the structurally wrong AIDS fits |
| `quaidsStabilityDiagnostics()` status `1`, `2`, `3` or `6` | a visible sign the fit should not be used as is | which other answer is right |
| `quaidsStabilityMultiStart()` `startStable == 1` | on the fixed grid (8 fixed-point restarts plus a 16-start direct-LM criterion probe), every valid candidate agreed with the caller's fit and none reached an exact criterion higher by more than `critTol = 0.12` | correctness, uniqueness, global optimality, recovery of the true parameters, valid standard errors, or validity outside the evidence envelope |
| `quaidsStabilityMultiStart()` `startStable == 0` | stability is not established (`DOMINATED`, `MULTIPLE-SOLUTIONS`, `PROBE-FAILED`, or an earlier failure); `dominated == 1` means a candidate found a materially better exact criterion | that the caller's fit is wrong in every case: a correct fit can be flagged (held-out false-alarm rate: QUAIDS 13/95 = 13.7%, above the 10% false-alarm ceiling; AIDS 2/159 = 1.3%) |
| `outsideEvidence == 0` | the call used the evidence configuration (homogeneity imposed, unweighted, and in the multi-start tier a default `b0`) | that the data are inside the evidence envelope: every dataset other than the synthetic calibration family, including all real data, is outside it |
| workflow `stabilityStatus`/`stabilityLabel` | the cheap-tier result for the workflow's core fit | anything more than the cheap tier above |
| workflow `stabilityEstablished` | always `0` in 0.6.0: the workflow helpers run only the cheap tier | -- |
| workflow `postValid == 1` | the core fit converged and post-estimation products were computed (unchanged from 0.5.0) | stability |

Evidence status: calibrated on development seeds 1-30, then evaluated on
held-out seeds 31-200 and 6001-6200 under the frozen protocol
[`dev/PR202_STABILITY_D2_PROTOCOL.md`](https://github.com/ec78/gauss-aids-model/blob/master/dev/PR202_STABILITY_D2_PROTOCOL.md), with an independent review
([results](https://github.com/ec78/gauss-aids-model/blob/master/dev/experiments/pr202_stability_d5/RESULTS.md)). The held-out evaluation **failed the binding
false-alarm gate for QUAIDS**: 13/95 = 13.7% (CP95 7.5-22.3%) of
correctly converged QUAIDS fits got `startStable = 0`, above the 10%
ceiling. AIDS passed that gate at 2/159 = 1.3% (CP95 0.2-4.5%). Every known-wrong
structural case was detected (AIDS 27/27, QUAIDS 51/51). Under the
protocol's fail rule the result is published as is, the gate is not
reinterpreted, iterated AIDS and QUAIDS stay Experimental, and the
diagnostic carries no production claim. No revision of the diagnostic
or its protocol is planned. Known limitation: a fit wrong only
in the nuisance `u` row was never flagged on the held-out seeds (0/57). The
cheap tier alone does not detect wrong fits (it returned `NO-CAUTION` for
every AIDS structurally wrong fit, 27/27).

| Feature | LA-AIDS | Iterated AIDS | QUAIDS |
| --- | --- | --- | --- |
| Estimator | `quaidsFit`/`quaids`/`quaidsFullFit` | `quaidsFit`/`quaids`/`quaidsFullFit` | `quaidsFit`/`quaids`/`quaidsFullFit` |
| Price index | Stone (one-step) | Nonlinear translog, iterated | Nonlinear translog, iterated |
| Quadratic log-expenditure term | No | No | Yes |
| IV treatment of total expenditure | IV by default (control-function) | IV by default (control-function) | IV by default (control-function) |
| Exogenous-expenditure mode (Experimental, warning on every fit) | Yes (`quaidsSetExpenditureMode`; matches R `systemfit` SUR on Blanciforti86) | Yes (matches `micEconAids` `IL` on Blanciforti86, no restrictions) | Yes (synthetic recovery and internal consistency only) |
| Expenditure-endogeneity test (Experimental) | Yes (`quaidsExogeneityTest`, `quaidsEndogeneityFit`; classical only, robust version not reported) | Yes (same) | Yes (same) |
| First-stage weak-instrument statistics (Experimental) | Yes (`quaidsWeakIVFit`: partial F, HC1/CR1 F, partial R-squared, Stock-Yogo guidance) | Yes (same) | Yes (same) |
| Overidentification test | Yes, if `ninst > nu` | Yes, if `ninst > nu` | Yes, if `ninst > nu` |
| Homogeneity imposition | Yes (`quaidsSetRestrictions(aCtl, "homogeneity+symmetry")`) | Yes (`quaidsSetRestrictions(aCtl, "homogeneity+symmetry")`) | Yes (`quaidsSetRestrictions(aCtl, "homogeneity+symmetry")`) |
| Symmetry imposition (given homogeneity) | Yes | Yes | Yes |
| Symmetry-given-homogeneity test | Yes (built into `quaidsFit`) | Yes (built into `quaidsFit`) | Yes (built into `quaidsFit`) |
| Standalone homogeneity test | Yes (`quaidsHomogeneityTest`, needs an unconstrained fit, `quaidsSetRestrictions(aCtl, "none")`) | Yes | Yes |
| Standalone joint homogeneity+symmetry test | Yes (`quaidsJointTest`) | Yes | Yes |
| Quadratic-term (AIDS-vs-QUAIDS) specification test | Not applicable (no quadratic term to test) | Not applicable | Yes (`quaidsQuadraticTest`) |
| Elasticities at arbitrary points | Yes (`quaidsElasFit`) | Yes | Yes |
| Delta-method elasticity standard errors | Yes | Yes | Yes |
| Predicted budget shares at arbitrary points | Yes (`quaidsSharesFit`, no extra dependency) | Yes | Yes |
| Exact algebraic identity validation (Engel/Cournot/homogeneity) | Yes | Yes | Yes |
| Slutzky negativity diagnostic | Yes (`quaidsSlutzky`) | Yes | Yes |
| Preflight data/design diagnostics | Yes (`quaidsPreflight`) | Yes | Yes |
| Welfare measures (exact CV/EV) | Yes (`quaidsWelfareFit`, no extra dependency) | Yes | Yes |
| Curvature imposition | Yes (`quaidsCurvatureFit`, sample mean, requires `optmt` -- see Notes) | Yes (same) | Yes, requires `aCtl.relax` -- see Notes |
| Curvature bootstrap standard errors | Yes (`quaidsCurvatureBootstrapFit` -- see Notes) | Yes (same) | Yes (same) |
| Curvature bootstrap percentile CIs | Yes (`quaidsCurvatureBootstrapCI`) | Yes (same) | Yes (same) |
| Dataframe/column-name entry point | Yes (`quaidsFullFit`) | Yes | Yes |
| Formula-string (`"y ~ x"`) API | Not applicable (multi-equation system) | Not applicable | Not applicable |
| `pubtable` export (LaTeX/Markdown/CSV/...) | Yes (`src/pubtable_quaids.src`, optional) | Yes | Yes |
| Synthetic deterministic validation | Yes (`tests/quaids_synthetic_validation_test.e`) | Yes | Yes |
| Published-data cross-validation vs. R | Yes (`Blanciforti86` vs. 3SLS, `tests/quaids_published_validation_test.e`) | Yes (`Blanciforti86` vs. `method="IL"`, wider tolerance -- see Notes) | No independent reference implementation exists (see Notes) |
| Iteration convergence guarantee | Not applicable (one-step) | No -- a 200-seed sweep measured a 58% failure rate (never-converges or converges to a wrong answer) at default settings; check `qOut.converged`. `aCtl.relax=.75` measurably reduces this -- see Notes | No -- same caveat, 76% failure rate measured |
| Zero budget share correction | Yes (`quaidsZeroFit`, unconstrained or homogeneity/symmetry -- see Notes) | Yes (same) | Yes (same) |
| Robust / cluster-robust standard errors | Yes (`quaidsRobustFit`, simplified bread -- see Notes) | Yes (same) | Yes (same) |
| Robust / cluster bootstrap | Yes (`quaidsRobustBootstrapFit`) | Yes (same) | Yes (same) |
| Robust covariance propagation to shares/elasticities/welfare | Yes (`quaidsRobustCovariance`/`quaidsRobustBootstrapCovariance`) | Yes (same) | Yes (same) |
| Applied workflow bundle | Yes (`quaidsWorkflowFit` with compact preflight summary; `quaidsWorkflowWelfareFit` for CV/EV scenarios) | Yes (same) | Yes (same) |
| Sampling-weighted point estimate + weighted/clustered SE | Yes (`quaidsFit`'s optional `weight` argument -- see Notes) | Yes (same) | Yes (same) |
| Sampling-weighted workflow (estimator + evaluation point) | Yes (`quaidsSurveyWorkflowFit` -- see Notes) | Yes (same) | Yes (same) |
| Replicate-weight (jackknife/BRR-style) standard errors | Yes (`quaidsReplicateWeightFit`, caller-supplied design only -- see Notes) | Yes (same) | Yes (same) |
| Household-level exact CV/EV under price and tax scenarios | Yes (`quaidsHouseholdWelfareFit`, `aCtl.alpha0 = 0`) | Yes (same) | Yes (same) |
| Survey-weighted welfare incidence (groups, weighted deciles) with `seParam` and `seDesign` (strata, PSU, FPC) | Yes (`quaidsWelfareIncidence`/`quaidsWelfareIncidenceFit`/`quaidsScenarioWorkflowFit`) | Yes (same) | Yes (same) |
| Installed-package (`library quaids;`) support | Yes | Yes | Yes |

## Notes

- **Iteration convergence guarantee**: a committed 200-seed x 2-model
  sweep (`tests/quaids_convergence_sweep.e`, default settings
  `aCtl.relax=1`, `aCtl.err=.0001`, `aCtl.maxiter=100`) measures: iterated
  AIDS never-converges 39% of the time and converges to a wrong answer (a
  self-consistent but incorrect fixed point, distinct from simply running
  out of iterations) another 19% (58% combined failure); QUAIDS
  never-converges 54.5% and converges wrong another 21.5% (76%
  combined). `aCtl.relax` under-relaxes the fixed-point update; `relax=.75`
  measurably improves the correct-convergence rate (iterated AIDS to 43%,
  QUAIDS to 26.5%), but more aggressive damping (`.5`, `.3`) does not help
  further and often makes things worse. This is a modest, evidence-backed
  mitigation, not a solved problem -- see
  [Usage guide](USAGE_GUIDE.md#choosing-a-model-la-aids-vs-iterated-aids-vs-quaids).
- "IV by default (control-function)" means `instr` is required in the
  default IV mode. The opt-in exogenous mode
  (`quaidsSetExpenditureMode(aCtl, "exogenous")`, Experimental) drops the
  control function, always prints a warning, and reports the endogeneity
  test when instruments are given; it is not supported by `quaidsZeroFit`,
  `quaidsTrendFit`, the stability diagnostics or curvature imposition. See
  the [usage guide](USAGE_GUIDE.md#instrumental-variables-default-and-exogenous-mode).
- Sampling-weighted estimation (`quaidsFit`'s optional `weight` argument)
  is a genuine weighted point estimate: every cross-product in the
  starting value, iteration loop, Jacobian-corrected variance, and
  overidentification test is pre-scaled by `sqrt(weight)`, the standard
  survey-WLS trick, an exact no-op when `weight` is uniform. `weight` is
  renormalized internally to sum to `nobs`. `quaidsRobustFit`/
  `quaidsRobustBootstrapFit` accept the same optional `weight` for a
  matching Horvitz-Thompson pweight-robust sandwich -- **a different
  scaling convention from the point estimate's own `sqrt(weight)`**: the
  bread keeps `sqrt(weight)`, but the per-observation score contribution
  uses plain `weight`. `quaidsPreflight` validates the same weight (a
  required positional argument there, mirroring `clusterId`'s convention)
  and `quaidsWorkflowFit` threads an optional `weight` through its own
  sub-calls. `quaidsSurveyWorkflowFit`'s own `weight` argument both fits
  the weighted estimator (via `quaidsWorkflowFit`'s argument) and
  recomputes the workflow's representative evaluation point as the
  weighted mean of intercept shifters, prices, and total expenditure.
  Strata, PSUs and a finite-population correction (FPC) enter only the
  design-based SE (`seDesign`) of distributional incidence tables; the
  parameter estimates and their covariance support sampling weights,
  clusters and replicate weights, but not strata or FPC.
- Replicate-weight (jackknife/BRR-style) standard errors
  (`quaidsReplicateWeightFit`) implement the shared linear form underlying
  every linearized replication variance estimator,
  `V = sum_r c_r * vec(b_r - b_full) * vec(b_r - b_full)'`, from a
  caller-supplied `TxR` matrix of replicate weight columns and a
  scale factor (scalar or `Rx1`) -- **no specific design (JK1, JKn, BRR,
  Fay's BRR) is implemented or auto-detected**; both inputs are always
  required. Unlike the bootstrap procs it otherwise resembles, there is no
  resampling loop, no `seed`, and no retry -- a failed replicate (fixed,
  caller-supplied, not random) is simply dropped from the sum, since the
  formal jackknife/BRR literature does not define a missing-replicate
  adjustment this library implements. `rOut.b`/`rOut.v` are already in
  `quaidsFit()`'s own full `bestB` basis, so -- unlike `quaidsRobustFit()`
  -- no expansion helper is needed before
  `quaidsSharesFit()`/`quaidsElasFit()`/`quaidsWelfareFit()`. A replicate
  weight concentrated on too few effectively-weighted rows is skipped
  before it can drive `quaidsFit()`'s iteration into a rank-deficient,
  crashing state. See
  [Methodology Notes](METHODOLOGY_NOTES.md#replicate-weight-jackknifebrr-variance-estimation).
- Welfare measures (`quaidsWelfareFit`) are exact, not approximated, for
  all three model choices -- unlike curvature imposition, computing CV/EV
  needs no new estimation, only a closed-form evaluation of the
  already-fitted expenditure function at two points, so QUAIDS needs no
  separate scoping. See [Methodology Notes](METHODOLOGY_NOTES.md#welfare-measures).
- The published-data cross-validation (`Blanciforti86` vs. R's
  `micEconAids`) covers both LA-AIDS (`aCtl.linear=1, aCtl.maxiter=1`, vs.
  `aidsEst(..., instNames=...)`, 3SLS -- max abs difference ~0.021) and
  iterated AIDS (`aCtl.linear=1, aCtl.maxiter>1`, vs.
  `aidsEst(method="IL", ...)`, the Iterated Linear Least Squares Estimator
  -- max abs difference ~0.11, tolerance `0.15`). The iterated-AIDS
  comparison has a wider gap for a real, understood reason, not
  approximation slop: `micEconAids`'s `method="IL"` does not support
  instrumental variables (combining it with `instNames` segfaults R's
  `aidsEst` rather than erroring cleanly), so that reference is
  SUR-estimated, while GAUSS's default iterated fit instruments log total
  expenditure. The comparison therefore spans both a different estimation
  algorithm *and* an IV-vs-no-IV difference. In exogenous mode the
  comparison is like-for-like: unrestricted exogenous iterated AIDS equals
  `aidsEst(method="IL")` to `1e-8` on the same data
  (`tests/quaids_exogenous_published_test.e`). **QUAIDS has no independent
  reference implementation available**: `micEconAids` does not implement a
  quadratic log-expenditure term at all, and no other comparably-established
  QUAIDS implementation was found. A from-scratch Python replica
  (`tests/fixtures/published/python_reference_check.py`) exists as
  supplementary evidence only, not a pass/fail assertion source -- see
  that script's own header comment for why.
  QUAIDS's validation is therefore the known-true synthetic-DGP recovery
  in `tests/quaids_synthetic_validation_test.e` -- a real, non-circular
  check (independently-generated data with known-true parameters, not
  just re-running the estimator on its own output), but a different,
  weaker tier of evidence than cross-implementation agreement on real
  published data. Documented here rather than silently claimed as
  equivalent.
- Curvature imposition (Diewert-Wales Cholesky reparametrization,
  `quaidsCurvatureFit`) is available for LA-AIDS/AIDS (`aCtl.linear=1`)
  and QUAIDS (`aCtl.linear=0`), imposed locally at the sample mean,
  requiring the `optmt` package -- an opt-in adapter
  (`src/quaidscurvature.src`, not in `package.json`'s `src` array, same
  treatment as the optional `pubtable` reporting adapter), not a
  `library quaids;` dependency; see `docs/public-api.json`'s
  `optional_modules` entry. QUAIDS's curvature outer loop is measurably
  less stable than AIDS's own: `aCtl.relax` is effectively required, not
  optional -- undamped runs on the validation fixture diverge to NaN
  within a handful of iterations. Standard errors from
  `quaidsCurvatureFit` are a simplified delta-method approximation, known
  to be unreliable when the estimated Cholesky factor has boundary
  (near-zero) entries (a standard complication of Cholesky-based
  negative-semidefinite-cone estimation) -- point estimates and the exact
  curvature property at the reference point are unaffected.
  `quaidsCurvatureBootstrapFit` closes this gap with a nonparametric
  i.i.d. row bootstrap (resample, refit the whole pipeline, take the
  empirical SE), reported alongside rather than replacing the delta-method
  SE; it has no default replication count, since a single AIDS curvature
  fit and a single QUAIDS curvature fit differ in runtime by roughly an
  order of magnitude, making a one-size-fits-all default misleading.
  `quaidsCurvatureBootstrapCI` adds percentile confidence intervals
  directly from the bootstrap's raw draws, no new resampling needed. There
  is no independent published/cross-implementation validation for the
  *imposed* estimator on either model: even the R `micEconAids` reference
  implementation used elsewhere in this library only diagnoses curvature,
  never imposes it. For QUAIDS specifically, `tests/quaids_curvature_test.e`
  validates convergence/exact negative-semidefiniteness/non-vacuousness/
  shape rather than "recovers a known true curvature-consistent gamma" the
  way the AIDS block does -- a deliberately weaker (but still real) tier
  of evidence, documented as such rather than silently equated with AIDS's.
  See [Methodology Notes](METHODOLOGY_NOTES.md#curvature-imposition-diewert-wales).

- Zero budget share correction (Shonkwiler-Yen, `quaidsZeroFit`)
  addresses real survey/microdata's corner solutions (zero-expenditure
  goods), which `quaidsFit()` does not model. A per-good first-stage
  probit's fitted probability `F_i` is divided into the second-stage share
  equation (`w_i/F_i = ...`), which avoids breaking the shared-design-
  matrix Kronecker-product identity every stage of `quaidsFit()` relies on
  -- a literal textbook implementation (rescaling every regressor by
  `F_i`) would not. `quaidsSetRestrictions(aCtl, "homogeneity+symmetry")` also imposes homogeneity/symmetry
  on the corrected model, in the same minimum-distance projection as the
  method's own diagonal-delta restriction. Standard errors are a
  simplified `S .*. inv(gg)` formula that does not correct for the
  nonlinear translog-price-index feedback or first-stage probit/IV
  generated-regressor uncertainty. Adding-up does not hold exactly for the
  corrected coefficients -- a real, known property of the method itself,
  not a bug. Validated on a synthetic fixture with a known latent
  (uncensored) DGP and a genuine, non-degenerate zero-share censoring
  pattern (`tests/quaids_zero_test.e`): the corrected fit recovers the
  true latent parameters measurably better than naively fitting
  `quaidsFit()` on the same censored data. GAUSS's built-in `glm()` (used
  for the first-stage probits, no new package dependency) can hard-crash
  on some degenerate inputs, a known non-trappable failure mode. See
  [Methodology Notes](METHODOLOGY_NOTES.md#zero-budget-share-correction-shonkwiler-yen).

- Robust / cluster-robust standard errors (`quaidsRobustFit`) generalize
  the pooled, homoskedastic `S.*.inv(gg)` sandwich every other covariance
  in this library uses to a per-observation (heteroskedasticity-robust) or
  per-cluster (cluster-robust, with a CR1 small-sample correction) score
  aggregation -- genuinely new math, since neither GAUSS's base runtime
  nor the `tsmt` package's single-equation `robustSE`/`clusterSE`
  generalize to this library's stacked multi-equation system. Robust is
  the literal `G=nobs` special case of cluster-robust, unified through one
  `clusterId` argument. Uses a **simplified bread** (per-equation
  `inv(X'X)`, conditional on the first-stage residual; it omits
  `quaidsFit()`'s price-index Jacobian for iterated models, the
  restriction stage, and first-stage variance). It is the exact OLS
  HC1/CR1 sandwich for LA-AIDS/QUAIDS with `aCtl.maxiter = 1` and
  `quaidsSetRestrictions(aCtl, "none")`, checked against R `sandwich` on published data.
  **In 0.6.0 and earlier every robust/cluster SE was about `sqrt(nobs)`
  too large** (fixed in 0.6.1; see `CHANGELOG.md`).
  `quaidsRobustBootstrapFit` offers a cluster-aware nonparametric
  bootstrap alternative that resamples whole clusters and refits
  `quaidsFit()` itself, so it includes the terms the simplified bread
  omits. The reduced robust coefficient table
  covers only the `n1` independently-estimated equations;
  `quaidsRobustCovariance`/`quaidsRobustBootstrapCovariance` expand the
  robust or bootstrap covariance into `qOut.bestB`'s full basis for
  elasticities, shares, and welfare. See
  [Methodology Notes](METHODOLOGY_NOTES.md#robust-and-cluster-robust-standard-errors).

Related documentation:

- [Usage guide](USAGE_GUIDE.md)
- [Methodology notes](METHODOLOGY_NOTES.md)
- [Command reference](COMMAND_REFERENCE.md)
