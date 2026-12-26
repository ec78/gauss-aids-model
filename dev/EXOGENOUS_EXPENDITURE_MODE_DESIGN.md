# Exogenous-expenditure mode, endogeneity test and weak-IV reporting: design

Status: **owner decisions taken** (2026-12-23; section 12 Q1-Q8 all
accepted as recommended). Awaiting owner approval of this PR. Roadmap stage **D-C2.1**
(`dev/ROADMAP.md`, workstream D, item C2). Design only: no `src/`, test,
public API or version change is made by this document. It plans work and
makes no claim about shipped behaviour.

Inputs: `dev/ROADMAP.md` sections 2.0 and D; research report
`dev/research/MODELLING_EXPANSIONS_RESEARCH.md` section C2; owner decisions
**O5** (no Stata licence; references come from published tables, R
`micEconAids` or other open software) and **O6** (exogenous mode offered
alongside the mandatory-IV default, with a printed warning and the
endogeneity test reported by default), both 2026-12-23.

## 1. Scope and claims

D-C2 adds three things:

1. **Exogenous-expenditure mode.** An opt-in way to estimate LA-AIDS,
   iterated AIDS and QUAIDS treating log total expenditure as exogenous
   (no control function). The mandatory-IV control-function path stays the
   default. Every exogenous fit prints a warning.
2. **Expenditure-endogeneity test.** A system Durbin-Wu-Hausman test in its
   control-function (augmented-regression) form: a joint Wald test that the
   coefficients on the first-stage residual `u` are zero in the `n-1`
   independently estimated share equations. Reported by default for
   exogenous fits that are given instruments, and by the workflow helpers
   for IV fits.
3. **Weak-instrument reporting** for the first stage of log total
   expenditure: the excluded-instrument (partial) F, its
   heteroskedasticity- or cluster-robust version, partial R-squared, and
   Stock-Yogo (2005) critical values as guidance.

It does **not** claim:
- that exogeneity holds in any dataset, or that the test has good power;
- weak-IV-robust inference (Anderson-Rubin or conditional LR confidence
  sets for the system) — out of scope, see section 10;
- that Stock-Yogo critical values are exact for this estimator. They are
  derived for linear 2SLS/LIML with homoskedastic errors; here the
  endogenous variable enters a nonlinear share system through a control
  function, so they are guidance only;
- any change to the reliability tier of iterated AIDS or QUAIDS
  (both stay **Experimental**; section 1.2 of the roadmap). Exogenous mode
  removes the control function, not the fixed-point iteration, so the
  58%/76% sweep failure rates are not expected to improve and no such
  claim is made;
- that QUAIDS in exogenous mode "matches Stata" (O5; section 7.4).

The only evidence claim D-C2 makes is the **size of the endogeneity test**
under exogeneity (and its power under a stated endogeneity), which needs a
frozen protocol (stage D-C2.2, section 7.3).

## 2. Current state (what exists, what GAUSS 26 already provides)

### 2.1 In this repository

- `_quaidsIVFirstStage()` (`src/quaidsiv.src`) regresses log total
  expenditure on `z = intcpt~prices~instr` (intercept shifters with the
  constant, `n-1` relative log prices plus the absolute reference price,
  instruments), weighted by `sqrt(weight)`. It returns the residual `u`,
  `zzi = inv(Z'WZ)`, the moment matrix and diagnostics.
- `quaidsFit()` (`src/quaids.src`) always calls it, includes `u` as the
  last regressor (`nu = 1` row) in every share equation, and adds the
  generated-regressor term `O.*.(D*zzi*D')` to the covariance, where
  `O = R'm[iu,iu]/nobs*R` and `R` holds the `u` coefficients. The `u`
  coefficients appear as the last row of `qOut.homogB`, `qOut.b`,
  `qOut.bS` and `qOut.bestB`, with covariance in the matching `*V`
  field.
- `qOut.ivFstat` is the **overall** first-stage regression F (all
  `nz-1` non-constant regressors, prices included), **not** the
  excluded-instrument F. Strong price effects can make it large even with
  irrelevant instruments.
- `quaidsPreflight()` (`src/quaidsdiagnostics.src`) sets
  `pOut.weakIV = minc(fstat) < 10` from that same overall F. **This is the
  wrong statistic for a weak-instrument flag** (a defect found while
  writing this design; see section 3.5 and owner question Q4).
- The overidentification test (`qOut.overidValid`, `ninst > nu`) and the
  Wald test pattern in `src/quaidstests.src` (selection matrix `L` on
  `vec(qOut.b)`, `stat = r' inv(L'VL) r`, `cdfchic`) already exist.
- `quaidsRobustFit()`/`quaidsRobustCovariance()`,
  `quaidsRobustBootstrapCovariance()` and `quaidsReplicateWeightFit()`
  already return alternative covariances for `bestB` (robust/cluster,
  cluster bootstrap, replicate weights). The design reuses them rather
  than adding new variance code.
- `quaidsTVPFit()` has no IV treatment at all; it is exogenous by
  construction (README, `docs/FEATURE_SUPPORT_MATRIX.md`).
- Six freeze manifests hash `src/quaids.sdf`, `src/quaids.src`,
  `src/quaidsiv.src` and `src/quaidsutil.src` (convergence-anderson,
  PR-202 D1/D2/D5, and the direct-LM symmetry manifest
  `dev/prototypes/aids_direct_lm/symmetry/SYM_FREEZE_MANIFEST.json`, which
  stage A0 is about to re-issue). Any change to those four files is
  manifest drift (section 9, risk R1; Q1).

### 2.2 What GAUSS 26 and installed packages provide (checked, not rebuilt)

Checked in `C:\gauss26\src` (read only) on 2026-12-23:

| Need | GAUSS 26 | Use here |
| --- | --- | --- |
| First-stage F / weak-IV statistics | **Not provided.** `gmmFitIV()` (`gmmfitiv.src`) returns `struct gmmOut` (`paramEst`, `covPar`, `jStat`, ...) with no first-stage fields; the research report's "`gmmFitIV` gives first-stage diagnostics" is not correct for 26.1.4. | Compute the partial F in this package (a few lines on the existing first-stage moments). |
| Single-equation IV/GMM estimates and robust covariance | `gmmFitIV()` | Test-only internal-consistency check of the robust partial F (section 7.2), not a runtime dependency. |
| Generic Wald test | `waldTest(sigma, params, R, q, df, varnames)` (`waldtest.src`, 25.0.0): string-formula restrictions, F-form p-value with a default 500 residual df. | Not used at runtime: the in-repo selection-matrix Wald (`quaidstests.src`) is simpler for hundreds of system coefficients and gives the chi-square form the other tests use. Used as a test-only cross-check of the Wald arithmetic. |
| OLS with robust SE | `olsmt` | Not needed; the first stage already exists. |
| Distribution functions | `cdfchic`, `cdffc` | Reused, as today. |
| Stock-Yogo critical values | Not provided. | Small table in the new source file, transcribed from Stock and Yogo (2005), double-entry checked (section 7.2). |

Nothing in this design rebuilds an optimizer, a regression engine or a
Wald engine.

## 3. Method

Notation: `n` goods, `n1 = n - homogenous`, `ng` regressors per
equation, `L = ninst` excluded instruments, one endogenous variable
`ln x` (log total expenditure). `nendog = 2 - linear` expenditure terms
(`ln x - ln a(p)` and, for QUAIDS, its square over `b(p)`).

### 3.1 Exogenous estimation

Identical to the current algorithm (Stone-index start, iterated FGLS with
the translog index when `maxiter > 1`, minimum-distance homogeneity and
symmetry, recovery to absolute prices) with the `u` column removed:
`nu = 0`, `ng = 1+nint+n1+nendog`, and the covariance is
`Sgma = S[1:n-1,1:n-1] .*. gg` with no generated-regressor term (`O = 0`).
No first stage is used for estimation. Relative-price conversion, which
today happens inside `_quaidsIVFirstStage`, is done by the same line of
code outside it.

Consequences, stated in the docs: estimates are consistent only if
`ln x` is uncorrelated with the share-equation errors; with endogenous
expenditure the expenditure (beta, lambda) and, through `a(p)`/`b(p)`,
all coefficients are biased.

### 3.2 Endogeneity test (system control-function DWH)

Run the IV (control-function) fit. Under H0 (`ln x` exogenous) the true
`u` coefficients `rho_i` are zero in every equation. Statistic:

```
r     = L' vec(bestB)            (u-row entries of equations 1..n-1)
W     = r' inv(L' V L) r         ~ chi2(n-1) under H0
```

with `V = qOut.bestV` by default, or a caller-supplied covariance in the
same basis (robust/cluster from `quaidsRobustCovariance()`, cluster
bootstrap from `quaidsRobustBootstrapCovariance()`, replicate-weight from
`quaidsReplicateWeightFit()`; that each is in the full `bestB` basis is
checked in D-C2.3, not assumed). Equation `n` is excluded by adding-up, as
in the existing tests. `df = n-1` regardless of homogeneity/symmetry,
because neither restriction involves `u`.

Why the existing covariance is valid for this test: the generated-
regressor term `O` is proportional to `R'...R`, which is zero at
`rho = 0`, so under H0 the corrected and uncorrected covariances coincide
asymptotically (Wooldridge 2010, section 6.2.1). The test is therefore
not sensitive to the generated-regressor correction that workstream A is
still studying. This is the Banks, Blundell and Lewbel (1997) /
Blundell and Robin (1999) augmented-regression exogeneity test for
demand systems, and the system analogue of Durbin (1954), Wu (1973) and
Hausman (1978).

Which fit the test uses: `bestB` (symmetry-constrained when
`homogenous = 1`, else unconstrained), so the test is conducted under the
same maintained restrictions as the reported estimates. A test on
`homogB` (before symmetry) is not offered separately (Q6).

The Hausman contrast form `(b_IV - b_ex)' inv(V_IV - V_ex) (b_IV - b_ex)`
is **not** implemented: the variance difference is often not positive
definite in systems, and the control-function form is asymptotically
equivalent under H0 and cheaper.

### 3.3 Endogeneity test for an exogenous fit

The test needs the IV fit. For an exogenous-mode fit given instruments,
an **auxiliary IV fit** is run on the same data and control settings,
started from the exogenous estimates with a zero `u` row appended
(`aCtl.b0 = homogB_ex | zeros(1,n)`, the existing `b0` feature). That is
exactly the H0 point, so the auxiliary fit starts where H0 says it should
end; this is expected to improve its convergence relative to a cold start
(measured in D-C2.4, not claimed). If the auxiliary fit does not converge
or its `u` block is not positive definite, the test is reported as
**unavailable** with the reason (`endogTestValid = 0`), never as a
p-value from a non-converged fit.

For iterated AIDS/QUAIDS the test inherits the estimator's convergence
failures. Size and power in D-C2.4 are therefore reported conditional on
both fits converging, together with the unavailable rate; the selection
this introduces is stated, not hidden.

### 3.4 Weak-instrument statistics (one endogenous regressor)

First stage: `ln x = Z1 pi1 + Z2 pi2 + v`, with included exogenous
`Z1 = intcpt~prices` (`k1 = 1+nint+n` columns) and excluded instruments
`Z2 = instr` (`L` columns), weighted by `sqrt(weight)` as now.

- **Partial F (classical)**: `F = (pi2' inv(V22) pi2)/L` with
  `V = s2 * inv(Z'WZ)`, `s2 = SSR/(T - k1 - L)`; equivalently
  `((SSR_r - SSR_u)/L)/(SSR_u/(T-k1-L))`. With one endogenous regressor
  this is also the Cragg-Donald Wald F and the Sanderson-Windmeijer (2016)
  conditional F (the SW statistic only differs from the plain partial F
  when there are several endogenous regressors), so one number covers all
  three names; the docs say so instead of printing three equal values.
- **Partial F (robust)**: the same Wald with a heteroskedasticity-robust
  (HC1) or, when `clusterId` is supplied, cluster-robust (CR1) covariance
  of `pi2`, divided by `L`. With one endogenous regressor this equals the
  Kleibergen-Paap (2006) rk Wald F. For `L = 1` it also equals the
  Montiel Olea-Pflueger (2013) effective F; for `L > 1` it does not, and
  the effective F is not computed (Q7).
- **Partial R-squared** of the excluded instruments (equals Shea's partial
  R-squared with one endogenous regressor).
- **Stock-Yogo critical values** for one endogenous regressor and `L`
  instruments: 2SLS maximal-size distortion 10/15/20/25%
  (Stock and Yogo 2005, Table 5.2; for example 16.38 at 10% for `L = 1`),
  and 2SLS relative bias 5/10/20/30% where defined (`L >= 3`, Table 5.1).
  For `L` beyond the table, values are missing and the printer says so.
  The printed flag compares the **classical** F with the 10% size value
  and labels the comparison "guidance (homoskedastic 2SLS thresholds)";
  the robust F is printed next to it, with the note (as in Stata's
  `ivreg2`) that Stock-Yogo values are not derived for it.
- With sampling weights: the classical F is printed but the robust F is
  labelled primary, because the homoskedastic F has no design-based
  meaning under survey weights.

### 3.5 Preflight weak-IV flag (existing defect)

`quaidsPreflight()`'s `weakIV` uses the overall first-stage F. The
correct input is the classical partial F of section 3.4. Fixing it is a
behaviour change to shipped output (some datasets currently flagged
"not weak" would be flagged weak) and therefore a CHANGELOG "Changed"
entry under the 0.7.0 bump. Recommended (Q4): switch `weakIV` to the
partial F against the Stock-Yogo 10% size value (fallback 10 when `L` is
beyond the table) and add `pOut.ivPartialF`, keeping `pOut.ivFstat`
unchanged in meaning.

## 4. Public API

### 4.1 Choice: control flag plus sibling procedures

**Recommended:** a new `quaidsControl` field switches the estimator, and
the tests are new sibling procedures in a new source file.

```
aCtl = quaidsControlCreate();
aCtl = quaidsSetExpenditureMode(aCtl, "exogenous");   // or "iv" (default)
qOut = quaidsFit(w, intcpt, prices, totexp, instr, aCtl);
```

- New field `quaidsControl.exogenous` (numeric; `0` = IV, the default set
  by `quaidsControlCreate()`; `1` = exogenous). An empty or missing value
  is treated as `0`, so a `struct quaidsControl` filled by hand without
  the new field keeps today's behaviour (to be confirmed with an isolated
  repro of GAUSS 26 struct default initialisation in D-C2.3).
- Public setter/getter `quaidsSetExpenditureMode(aCtl, mode)` /
  `quaidsGetExpenditureMode(aCtl)` with `mode` `"iv"` or `"exogenous"`
  (strings, so code reads clearly), mirroring
  `quaidsSetHomogeneity()`. The setter rejects anything else.
- `quaidsFit()`'s signature, defaults and every output field for
  `exogenous = 0` stay byte-identical (section 7.1, check G0).

Why a control flag rather than a sibling estimator (`quaidsExogFit()`):
every helper that refits — `quaidsRobustBootstrapFit`,
`quaidsReplicateWeightFit`, `quaidsWorkflowFit`,
`quaidsWorkflowScenarioFit`, `quaidsSurveyWorkflowFit`,
`quaidsStabilityMultiStart`, `quaidsCurvatureBootstrapFit`,
`quaidsFull` — already passes `aCtl` to `quaidsFit()`, so exogenous mode
reaches them without new signatures. A sibling would need either a copy
of `quaidsFit()`'s ~600-line iteration/restriction/recovery code (the
`quaidsZeroFit()` pattern, with its drift risk) or a new keyword on every
helper.

**Cost of the recommendation:** it edits `src/quaids.sdf` (one
`quaidsControl` field plus the additions in 4.3), `src/quaidsutil.src`
(default, setter/getter) and `src/quaids.src` (the exogenous branch).
These are frozen files (section 2.1). The edit is structured to keep the
IV path's code untouched: the body of `quaidsFit()` moves into a private
`_quaidsFitCore(w, intcpt, prices, totexp, instr, aCtl, weight, quiet,
skipTest)` and `quaidsFit()` becomes a one-line wrapper; the exogenous
branch is guarded by `if exog` blocks that the IV path never enters.
`src/quaidsiv.src` is not changed. Alternative if the owner wants zero
frozen-file drift (Q1): ship the tests and weak-IV report first (they
need no core change), and defer exogenous estimation until after the
workstream A freezes, or take the sibling-copy route.

### 4.2 Behaviour of `quaidsFit()` with `exogenous = 1`

| `instr` | Estimation | Test and weak-IV | Warning |
| --- | --- | --- | --- |
| `T x L` matrix | Exogenous (no `u`) | Auxiliary IV fit (3.3) and weak-IV statistics (3.4) computed by default, stored in `qOut` | "WARNING: log total expenditure treated as EXOGENOUS (no control function). Endogeneity test: chi2(df) = ..., p = ...." |
| scalar `0` | Exogenous | Not computed (no instruments) | "WARNING: log total expenditure treated as EXOGENOUS and exogeneity is UNTESTED (no instruments supplied). Estimates are inconsistent if expenditure is endogenous." |

- The warning is printed (to the console, like the existing `"ERROR - "`
  messages) on **every** exogenous call, as O6 requires; it cannot be
  switched off in 0.7.0 (Q2). This is the one place `quaidsFit()` prints;
  it does so only in the new mode, so the "no forced printing" contract
  holds for the default.
- Refitting helpers print it **once** per top-level call and call
  `_quaidsFitCore(..., quiet=1, skipTest=1)` inside their loops, so a
  1,000-replication bootstrap prints one warning and runs no auxiliary
  fits.
- `instr = 0` stays unsupported in IV mode; D-C2.3 adds an explicit
  guard with a clear message there (today's failure mode is not a
  documented contract). `instr = 0` is only meaningful with
  `exogenous = 1`.
- `quaids()` (legacy wrapper) and `printQuaids()` print the warning
  banner and, if available, the test line at the top of their output for
  exogenous fits; their IV output is unchanged.

### 4.3 New and changed output fields

`quaidsOut` (additions only; all IV-mode values of existing fields are
unchanged):

| Field | IV mode | Exogenous mode |
| --- | --- | --- |
| `exogenous` (new) | 0 | 1 |
| `nu` (existing) | 1 | 0 |
| `ninst` (existing) | `cols(instr)` | `cols(instr)`, or 0 for `instr = 0` |
| `u`, `unam` (existing) | as now | `u`: first-stage residual if instruments were given, else missing; not used in estimation |
| `iv*` (existing first-stage fields) | as now | filled from the first stage if instruments were given, else missing |
| `overid*` (existing) | as now | `overidValid = 0` |
| `homogB`, `b`, `bS`, `bestB` and covariances (existing) | as now | no `u` row (`ng` one smaller) |
| `endogTestValid`, `endogTestStat`, `endogTestPval`, `endogTestDf` (new) | missing (`valid = 0`); IV-mode tests come from the sibling procedure, see 4.4 | from the auxiliary IV fit, if instruments were given |
| `endogTestReason` (new, string) | `""` | `""`, `"no instruments"`, `"auxiliary IV fit did not converge"`, `"u-block covariance not positive definite"` |
| `ivPartialF`, `ivPartialFPval`, `ivPartialRsq` (new) | missing (IV path not touched; use 4.4) | from the first stage, if instruments were given |

Leaving the IV-mode values of the new fields missing is deliberate: it
keeps the IV path of `quaidsFit()` free of new code. The sibling
procedures below give IV fits the same numbers. (Q3 asks whether the
owner prefers `quaidsFit()` to fill them in IV mode too, which is cheap
but touches the IV path.)

### 4.4 New sibling procedures (new file `src/quaidsendog.src`)

All new structs are defined in this file, following
`quaidsstability.src`'s pattern, so `quaids.sdf` gains only the fields
above.

```
{ stat, pval, df } = quaidsExogeneityTest(qOut, v=0);
```
Wald test of 3.2 on an **IV** fit (`qOut.nu == 1`). `v = 0` uses
`qOut.bestV`; otherwise `v` must be a covariance of `vec(qOut.bestB)` in
the same basis (checked by size). Errors on an exogenous fit
(`qOut.nu == 0`) with a message pointing to `qOut.endogTest*`. Same
style as `quaidsHomogeneityTest()`.

```
ivOut = quaidsWeakIVFit(intcpt, prices, totexp, instr, clusterId=0, weight=0);
printQuaidsWeakIV(ivOut);
```
Weak-IV statistics of 3.4 from data, independent of any share-system
fit. `struct quaidsWeakIVOut`: `nobs`, `ninst`, `nincluded`, `weighted`,
`clustered`, `nClusters`, `partialF`, `partialFPval`, `partialFDf1`,
`partialFDf2`, `robustF`, `robustFPval`, `robustType` (`"HC1"`/`"CR1"`),
`partialRsq`, `syCritSize` (4x1: 10/15/20/25%), `syCritBias` (4x1:
5/10/20/30%, missing where undefined), `weak10Size` (classical F below
the 10% size value), `primaryStat` (`"classical"` or `"robust"`, 3.4).

```
eOut = quaidsEndogeneityFit(w, intcpt, prices, totexp, instr, aCtl, clusterId=0, weight=0);
printQuaidsEndogeneity(eOut);
```
One-call report bundle for either mode: the IV fit (the main fit in IV
mode, the auxiliary fit in exogenous mode), the classical test, the
cluster-robust test when `clusterId` is supplied (via
`quaidsRobustFit()`/`quaidsRobustCovariance()`), and the weak-IV report.
`struct quaidsEndogOut`: `mode`, `model`, `n`, `testValid`,
`testReason`, `stat`, `pval`, `df`, `robustValid`, `robustStat`,
`robustPval`, `ivConverged`, `ivIterations`, `uCoef` (`(n-1) x 1`),
`uSE`, plus a nested copy of the `quaidsWeakIVOut` fields flattened with a
`weak` prefix (flat, like `quaidsWorkflowOut`).

Bootstrap and replicate-weight versions of the test are obtained by
passing their covariance to `quaidsExogeneityTest(qOut, v)`; no new
bootstrap code.

### 4.5 Workflow helpers ("reported by default")

`quaidsWorkflowFit()`, `quaidsWorkflowScenarioFit()` and
`quaidsSurveyWorkflowFit()` call the test and the weak-IV report by
default, in both modes, and store them in new `quaidsWorkflowOut` fields
(additions to `quaids.sdf`): `expenditureMode`, `endogTestValid`,
`endogTestStat`, `endogTestPval`, `endogTestDf`, `endogTestReject05`,
`endogRobustStat`, `endogRobustPval` (cluster-robust when `clusterId` is
supplied; the workflow already computes the robust covariance),
`ivPartialF`, `ivRobustF`, `ivPartialRsq`, `ivWeak10Size`. In IV mode
the test reuses the already-computed IV fit, so the only extra cost is
the weak-IV first stage (one regression). The workflow's existing fields
keep their values.

## 5. Interaction with existing features

| Feature | Exogenous mode | Endogeneity test / weak IV |
| --- | --- | --- |
| **LA-AIDS** (`maxiter = 1`) | Supported. One FGLS step, no iteration; numerically equal to restricted SUR (7.2). | Supported; the test is a linear augmented-regression Wald. |
| **Iterated AIDS** (`linear = 1`, `maxiter > 1`) | Supported; Experimental tier unchanged; convergence behaviour reported, not claimed. | Test inherits the auxiliary fit's convergence (3.3). |
| **QUAIDS** | Supported; Experimental tier unchanged; weakest external validation (7.4). | As iterated AIDS. The single control function `u` for `ln x` also covers the quadratic term (BBL 1997 assumption `E[e|z,v] = rho v`); the weak-IV statistics refer to the `ln x` first stage only and say so. |
| **Homogeneity/symmetry tests** (`quaidsHomogeneityTest`, `quaidsJointTest`, `quaidsQuadraticTest`, symmetry-given-homogeneity) | Work unchanged: they index intercept/price/beta/lambda rows, which keep their positions; only the trailing `u` row disappears. Verified by test, not assumed. | n/a |
| **Overidentification test** | Not applicable (`overidValid = 0`). | Unchanged in IV mode. |
| **Elasticities, shares, Slutsky, welfare** (`quaidsElasFit`, `quaidsSharesFit`, `quaidsSlutzky`, `quaidsWelfareFit`) | Must work on `bestB` without a `u` row. They read fixed leading rows; any that read `rows(b)` to infer `ng` are found and fixed in D-C2.3 (audit item). | n/a |
| **Robust/cluster SE** (`quaidsRobustFit`) | Builds `X = ...~endog~qOut.u`; needs `nu = 0` handling (drop `u`). | Supplies the robust `v` for the test. |
| **Cluster bootstrap** (`quaidsRobustBootstrapFit`) | Refits propagate the flag through `aCtl`; one warning per call; no auxiliary fits inside the loop. | Bootstrap `v` can be passed to `quaidsExogeneityTest`. |
| **Replicate weights** (`quaidsReplicateWeightFit`) | `designCols` already uses `qOut.nu`; replicate refits propagate the flag. | Replicate `v` can be passed to the test. |
| **Sampling weights / survey workflow** | Weighted FGLS unchanged except for the dropped column. | Weighted first stage; robust F primary (3.4). |
| **Workflow helpers** | Propagate via `aCtl`; report test and weak IV (4.5). | Default reporting. |
| **`quaidsFull()`** (dataframe entry) | Works via `aCtl`; `instrVars` may be empty only in exogenous mode (D-C2.3 decides the empty-selector form). | As `quaidsFit`. |
| **`quaidsPreflight()`** | In exogenous mode with `instr = 0`, IV checks are skipped (it already detects scalar `instr == 0` and sets `ninst = 0`), with a warning count increment. | Partial-F fix (3.5, Q4). |
| **`quaidsZeroFit()`** (Shonkwiler-Yen) | **Not supported in 0.7.0**: a sibling with its own copy of the iteration; it errors clearly if `aCtl.exogenous = 1` (guard). | n/a |
| **`quaidsCurvatureFit()` / curvature bootstrap** | **Not supported in 0.7.0**: it profiles the `u` coefficient from `qOut.u`; errors clearly on `qOut.nu == 0` (guard). | n/a |
| **`quaidsTrendFit()`** | **Not supported in 0.7.0**: runs its own first stage; errors clearly (guard). | n/a |
| **PR-202 stability diagnostics** (`quaidsStabilityDiagnostics`, `quaidsStabilityMultiStart`) | **Not supported in 0.7.0**: the diagnostic and its frozen D2 evidence are defined for the IV fit (including `u`-row checks); errors clearly on an exogenous fit. Supporting it would need its own protocol. | n/a |
| **TVP-AIDS** (`quaidsTVPFit`) | Already exogenous by construction; no change in D-C2. IV treatment of expenditure is item C5 (TVP stages T3-T4). Whether TVP should also print the exogeneity warning is Q5. | Not provided for TVP. |
| **`pubtable` adapter** | Section 8. | Section 8. |

## 6. Version impact

**0.7.0** (minor bump, 0.x): new public procedures, new struct fields, a
new control field and setter, and a behaviour change in
`quaidsPreflight()`'s `weakIV` flag (if Q4 is accepted). The default IV
path of `quaidsFit()` is byte-identical, so no existing call changes its
numbers. CHANGELOG 0.7.0 gets "Added" (mode, procedures, fields),
"Changed" (preflight flag; "mandatory IV" wording becomes "IV by
default") and "Documentation" entries. `docs/public-api.json` gains the
new procedures and fields; `package.json` gains `src/quaidsendog.src`
after `quaidsrobust.src` (it calls `quaidsRobustFit`) and before
`quaidsworkflow.src` (which calls it).

## 7. Validation plan

Two independent checks per CLAUDE.md for each piece of new logic, plus a
no-regression check for the core edit.

### 7.1 No-regression check for the IV path (G0)

Before and after the core edit, dump every numeric field of `quaidsOut`
at full precision (`%.17g`) for LA-AIDS, iterated AIDS and QUAIDS ×
homogenous 0/1 × unweighted/weighted × `ninst` 1/2 on the existing
fixtures and on Blanciforti86; the dumps must be **bit-identical**. The
full existing suite (`tests/run_source_tests.ps1`) must pass unchanged,
and `tests/quaids_published_validation_test.e` must reproduce its current
numbers exactly. This is a hard gate for D-C2.3.

### 7.2 Checks per component

| Component | Check 1: synthetic, known answer | Check 2: independent implementation or sibling consistency |
| --- | --- | --- |
| **Exogenous LA-AIDS** | Noiseless LA-AIDS DGP with exogenous `ln x` (new fixture in `tests/quaidsfixtures.src`): exact recovery of alpha, beta, gamma to `1e-8`. | **R `micEconAids` `aidsEst(method = "LA", priceIndex = "Ls")` without `instNames`** (SUR via `systemfit`) on **Blanciforti86 rows 1-32** (`tests/fixtures/published/blanciforti86_food32.csv`, columns `pFood1-4`, `wFood1-4`, `xFood`), homogeneity and symmetry imposed. Because the regressors are identical across equations and the restriction is imposed by minimum distance with the same `S`, point estimates should agree to about `1e-6` (a constant rescaling of `Sigma` by a df correction does not change them). Standard errors agree after matching the df convention (`systemfit` `methodResidCov = "noDfCor"`); the tolerance is fixed in the test, and any residual gap is explained by hand before it is accepted. |
| **Exogenous iterated AIDS** | Noiseless AIDS DGP: exact recovery at convergence to `1e-6`. | **R `micEconAids` `aidsEst(method = "IL", priceIndex = "Ls")`** on Blanciforti86 (the reference `generate_r_reference.R` already produces). Today that comparison mixes IV and no-IV; in exogenous mode it becomes like-for-like. Expected agreement is "close", not bit-identical (different stopping rules); the tolerance is set from a hand-checked comparison of the two fixed-point equations, documented in the test. A Python `scipy` replica of the IL fixed point is the fallback second implementation if the R gap cannot be explained. |
| **Exogenous QUAIDS** | Noiseless QUAIDS DGP: exact recovery to `1e-6` (where the fit converges; seeds chosen and recorded in the fixture). | **Sibling consistency**: on an AIDS DGP (`lambda = 0`), exogenous QUAIDS gives lambda within sampling error of 0 and other coefficients within a stated tolerance of exogenous iterated AIDS (validated above). No open-source QUAIDS reference exists (O5); a published table (Poi 2012) is workstream E2/E3 and D-C1 work, not a D-C2 gate. Claim wording: "synthetic recovery and internal consistency only". |
| **Endogeneity test, statistic** | Synthetic DGP with known `rho`: under `rho = 0` and under `rho != 0`, the GAUSS statistic equals a hand-computed Wald from `qOut.bestB`/`bestV` (L'b, L'VL) to `1e-10`; GAUSS `waldTest(sigma, params)` gives the same chi-square (up to its F scaling). | **R on Blanciforti86, LA-AIDS**: first stage `lm(log(xFood) ~ log prices + log(xAgg))`, residual `u` added to the share equations, restricted SUR in `systemfit`, then `car::linearHypothesis` Wald on the `u` coefficients. Agreement to the df-convention tolerance. Robust version against `sandwich` HC0/HC1 where the library's robust estimator matches its definition (documented if it does not). |
| **Endogeneity test, size and power** | Frozen Monte Carlo (D-C2.2): LA-AIDS, iterated AIDS, QUAIDS; exogenous DGP (`rho = 0`) and an endogenous DGP (`rho` fixed in the protocol); fresh seeds; gates on empirical size at 5% (band fixed in the protocol, e.g. Clopper-Pearson interval must overlap [3%, 7%]) and on power reported descriptively. Conditional on convergence, with the unavailable rate reported. | n/a (the simulation is itself the evidence; reviewed independently per section 2.0). |
| **Weak-IV partial F** | DGP with known first-stage concentration parameter `mu2`: mean partial F close to `1 + mu2/L` over seeds (descriptive, with tolerance); `L = 1`: partial F equals `qOut.ivT^2` of the instrument (exact internal identity). | **R** `lm` + `car::linearHypothesis` (classical) and `sandwich::vcovHC(type = "HC1")` / `vcovCL` (robust, cluster) on Blanciforti86 (`log(xAgg)` as instrument) and on a synthetic `L = 3` dataset; **Python `statsmodels`** OLS Wald as a second open reference. GAUSS `gmmFitIV` robust covariance as an extra internal check. |
| **Stock-Yogo table** | n/a | Transcribed twice (two independent entries, compared byte for byte) from Stock and Yogo (2005) Tables 5.1-5.2; spot-checked against the values Stata's `ivreg2` documentation reprints. |

Reference scripts go in `tests/fixtures/published/`
(`generate_r_exogenous_reference.R`, and a Python check), with the
numbers hardcoded into a new test file, following the existing
`generate_r_reference.R` pattern. R 4.5.0 on this machine has
`micEconAids`, `systemfit`, `car`, `sandwich` and `lmtest`; Python 3.12
has `statsmodels`, `scipy`, `numpy` and `pandas` (checked 2026-12-23).
No Stata (O5).

### 7.3 Frozen protocol (D-C2.2)

Only the size/power study makes an evidence claim. Its protocol fixes,
before any run: DGPs (including `rho` and instrument strength), sample
sizes, number of replications, fresh seed ranges not used by any other
study, the size band and the stop rule, and a freeze manifest. The
protocol is reviewed by an independent agent before the run and the
results after (roadmap 2.0). Everything else in 7.2 is a deterministic
test, not an evidence claim.

### 7.4 What can be said after validation

- LA-AIDS exogenous: "matches R `micEconAids`/`systemfit` SUR on
  Blanciforti86 to <tol>".
- Iterated AIDS exogenous: "agrees with R `micEconAids` IL on
  Blanciforti86 to <tol>"; tier stays Experimental.
- QUAIDS exogenous: "synthetic recovery and internal consistency with
  exogenous AIDS"; no external reference; tier stays Experimental.
- Endogeneity test: "statistic matches R on Blanciforti86 (LA-AIDS);
  empirical size within <band> under the D-C2.2 protocol" (or the
  failure, published as is).
- Weak IV: "partial F matches R `car`/`sandwich` and `statsmodels`".

## 8. Tests, guards, docs and `pubtable`

### 8.1 New tests (`tests/`)

- `quaids_exogenous_test.e`: exogenous mode for LA-AIDS, AIDS, QUAIDS ×
  homogenous 0/1 × weighted; synthetic recovery; `nu = 0` shape checks;
  existing Wald tests, elasticities, shares, welfare on an exogenous fit;
  warning text captured where the harness allows; setter/getter.
- `quaids_exogenous_published_test.e`: Blanciforti86 against the R
  references (7.2).
- `quaids_endogeneity_test.e`: Wald statistic identities, auxiliary-fit
  path, `unavailable` reasons, robust `v` path, workflow fields.
- `quaids_weakiv_test.e`: partial F identities, R/Python references,
  weighted and clustered variants, Stock-Yogo lookup and missing values
  beyond the table.
- `quaids_iv_regression_golden_test.e` (or a script plus a committed
  golden dump): the bit-identical IV-path check G0 (7.1).
- Extensions to `quaids_preflight_test.e` (partial-F flag),
  `quaids_workflow_test.e`, `quaids_survey_workflow_test.e`,
  `quaids_robust_test.e`, `quaids_robust_bootstrap_test.e`,
  `quaids_replicate_test.e` (exogenous propagation, one warning per
  call), `quaids_schema_test.e` (new fields), `quaids_print_format_test.e`
  (warning banner; IV print unchanged), and the installed-API gates
  `package_public_api.e` / `package_public_api_core_only.e`.
- Example `examples/15_exogenous_and_endogeneity.e`: fit IV and
  exogenous on the example data, report the test and weak-IV block, and
  show how to read them. Added to `run_examples_smoke.ps1`'s set.

### 8.2 New guard scripts (`tests/guard_error_cases/`)

- `exog_set_mode_invalid.e`: `quaidsSetExpenditureMode(aCtl, "ols")`.
- `exog_instr_zero_iv_mode.e`: `instr = 0` with the default IV mode fails
  with the new explicit message.
- `exogtest_on_exogenous_fit.e`: `quaidsExogeneityTest` on `qOut.nu == 0`.
- `exogtest_bad_v_shape.e`: caller `v` of the wrong size.
- `weakiv_scalar_instr.e`: `quaidsWeakIVFit` with `instr = 0`.
- `weakiv_bad_cluster_length.e`, `weakiv_scalar_weight.e` (weight `1`,
  matching the existing scalar-weight guards).
- `zero_exogenous_unsupported.e`, `curvature_exogenous_unsupported.e`,
  `trend_exogenous_unsupported.e`, `stability_exogenous_unsupported.e`.

### 8.3 Documentation

- `docs/USAGE_GUIDE.md`: "Instrumental Variables Are Always Required"
  becomes "Instrumental Variables (default) and Exogenous Mode", with when
  exogenous mode is acceptable (comparisons with R/Stata, a non-rejected
  test with adequate instruments) and when it is not.
- `docs/METHODOLOGY_NOTES.md`: exogenous estimation, the control-function
  DWH test and why the generated-regressor correction does not matter
  under H0, weak-IV statistics and their limits.
- `docs/DATA_PREPARATION_GUIDE.md` line 118 and `README.md` line 218:
  "mandatory IV" becomes "IV by default".
- `docs/FEATURE_SUPPORT_MATRIX.md`: rows for exogenous mode (per model,
  tier unchanged), the endogeneity test and weak-IV reporting; the
  "no exogenous mode" note at line 131 is removed.
- `docs/TROUBLESHOOTING_GUIDE.md`: the warning text, an `unavailable`
  test, a weak-IV flag.
- `docs/COMMAND_REFERENCE.md` and new pages
  `docs/command-reference/{quaidsSetExpenditureMode, quaidsGetExpenditureMode,
  quaidsExogeneityTest, quaidsWeakIVFit, printQuaidsWeakIV,
  quaidsEndogeneityFit, printQuaidsEndogeneity}.md`; updated pages for
  `quaidsFit`, `quaidsControlCreate`, `quaidsPreflight`,
  `quaidsWorkflowFit`, `quaidsSurveyWorkflowFit`,
  `quaidsWorkflowScenarioFit`, `printQuaids`, and the four procedures that
  reject exogenous fits.
- `docs/public-api.json`: new procedures, fields and the control field;
  `verify_public_api.ps1`/`verify_docs_consistency.ps1` must pass.
- `dev/GOLD_STANDARD_TODO.md`: methodology extension 7 updated;
  `PROJECT_STATUS.md` and `dev/ROADMAP.md` status lines at each stage.

### 8.4 `pubtable` adapter (`src/pubtable_quaids.src`, optional module)

- `ptModelFromQuaids`/`ptFromQuaids`: the model note says "Expenditure:
  IV (control function)" or "Expenditure: exogenous (no IV)"; for
  exogenous fits the `u` row is absent; when available, footer statistics
  "Endogeneity test chi2(df)" and "p-value", and "First-stage partial F".
- `ptTablesFromQuaidsWorkflow`: the same statistics from the new
  workflow fields.
- No new adapter procedure is needed; `quaids_pubtable_test.e` gains the
  exogenous and footer cases.

## 9. Risks

| ID | Risk | Mitigation |
| --- | --- | --- |
| R1 | **Frozen-file drift.** The core edit changes `quaids.sdf`, `quaids.src` and `quaidsutil.src`, which six freeze manifests hash, including the symmetry manifest stage A0 is re-issuing and whatever manifest A1 freezes. | Additions only; IV path bit-identical (G0). Sequence with workstream A (Q1): either land D-C2.3 before A1's freeze so A1 hashes the new files, or after A's runs with an O1-style additions-only re-issue. |
| R2 | Editing the shipped estimation core (CLAUDE.md warns against it). | Private-core wrapper; exogenous code only inside `if exog` blocks; G0 golden dump; full suite and published validation unchanged. |
| R3 | Users switch to exogenous mode to get convergence or nicer numbers without justification. | Unsuppressible warning; test reported by default; docs say when it is not acceptable. |
| R4 | Auxiliary IV fit fails to converge (iterated AIDS/QUAIDS), leaving the test unavailable often. | Start at the H0 point (3.3); report `unavailable` with reason; measure the rate in D-C2.4; never fall back silently to a different model. |
| R5 | Stock-Yogo thresholds misread as exact for a nonlinear control-function system, or used with heteroskedastic/weighted data. | Labelled "guidance"; robust F printed alongside and made primary under weights; METHODOLOGY_NOTES explains. |
| R6 | Downstream procedures silently assume a `u` row (index arithmetic on `rows(b)`). | Audit every reader of `bestB`/`homogB`/`ng`/`nu` in D-C2.3; guards for unsupported procedures; tests run every post-estimation procedure on an exogenous fit. |
| R7 | GAUSS 26 empty-matrix or struct-default behaviour differs from what the design assumes (`u` absent, new control field unset on hand-built structs). | Isolated repro scripts before implementation; explicit `nu == 0` branches instead of relying on empty-matrix concatenation. |
| R8 | Test size distorted by conditioning on convergence. | Stated in the protocol and the results; unavailable rate reported. |
| R9 | Preflight flag change alters shipped output. | Documented under "Changed" in 0.7.0; old overall F kept in `ivFstat`. |

## 10. Out of scope

Weak-IV-robust inference (system Anderson-Rubin, CLR), the Montiel
Olea-Pflueger effective F for `L > 1`, several endogenous regressors
(for example `ln x` and `(ln x)^2` instrumented separately), 2SLS/3SLS
alternatives to the control function, price endogeneity, exogenous mode
for `quaidsZeroFit`/curvature/trend/stability diagnostics, and IV for
TVP-AIDS (C5).

## 11. Stages after this design

Per the roadmap template, each with the 2.0 gates:

1. **D-C2.2** frozen protocol for the size/power study (7.3).
2. **D-C2.3** implementation: isolated GAUSS repros (R7), core wrapper and
   exogenous branch, `quaidsendog.src`, preflight fix, workflow fields,
   guards, tests, G0 golden check, R/Python reference scripts.
3. **D-C2.4** validation run of the frozen protocol and independent
   review; results published as is.
4. **D-C2.5** public integration: docs, `docs/public-api.json`,
   command-reference pages, example 15, `pubtable`, CHANGELOG, version
   0.7.0, release scripts.
   *Note (2026-12-26, owner decisions, `dev/ROADMAP.md` section 4.1):*
   D-C2.5 ships the docs, `docs/public-api.json`, command-reference pages,
   example 15 and the installed-API gate blocks only. The `pubtable`
   adapter is left for after 0.7.0 (O11). The 0.7.0 version bump and
   release-script update are one separate release step after D-C4.5 and
   D-C2.5 merge (O12). The per-feature test extensions (workflow, survey,
   robust, replicate, schema, print format;
   `dev/experiments/dc2_exogenous/README.md` section 5 item 6) land in a
   follow-up stage before the 0.7.0 release (O13).

## 12. Owner questions (decided 2026-12-23)

The owner accepted every recommendation below on 2026-12-23. The
"Decision" column is binding for stages D-C2.2 to D-C2.5; where the
body of this document offers alternatives, the decision wins.

| ID | Question | Options | Recommendation | Decision (owner, 2026-12-23) |
| --- | --- | --- | --- | --- |
| Q1 | Accept additions-only edits to the frozen files (`quaids.sdf`, `quaids.src`, `quaidsutil.src`), and in what order relative to workstream A's freezes? | (a) control flag + core edit, land before A1 freezes; (b) same, land after A's runs with an O1-style manifest re-issue; (c) tests and weak IV first (no core edit), exogenous estimation later; (d) sibling estimator copying the iteration, no frozen-file edit. | (a) if A1 has not frozen when D-C2.3 starts, else (b). | **(a)**: core edits land before A1 freezes. |
| Q2 | Should the exogenous-mode warning be suppressible (for example in batch simulations)? | No (O6 literal); yes via a control field. | No in 0.7.0; helpers already print it once per call. | **Not suppressible.** |
| Q3 | Should `quaidsFit()` in IV mode also fill `endogTest*` and `ivPartialF` (touches the IV path, adds a little cost), or leave that to the sibling procedures and workflows? | Fill in IV mode; sibling/workflow only. | Sibling/workflow only in 0.7.0 (keeps the IV path untouched). | **`quaidsFit()` IV path untouched**; IV-mode tests via the sibling procedures and workflows only. |
| Q4 | Fix `quaidsPreflight()`'s `weakIV` flag to use the partial F (behaviour change)? | Fix and document; add a new flag and keep the old one. | Fix and document under "Changed". | **Fix** `weakIV` to use the partial F, documented under "Changed". |
| Q5 | Should `quaidsTVPFit()` print the exogeneity warning, since it is exogenous by construction? | Yes from 0.7.0; no, keep the existing documented scope note. | No; keep the documented scope note until C5. | **No TVP warning**; keep the documented scope note. |
| Q6 | Test on `bestB` only, or also offer the pre-symmetry (`homogB`) version? | `bestB` only; both. | `bestB` only. | **`bestB` only.** |
| Q7 | Add the Montiel Olea-Pflueger effective F (needs its own critical-value routine) for `L > 1`? | Now; later stage; never. | Later, as a separate small stage if users ask. | **Later**, and only if users ask. |
| Q8 | Allow `instr = 0` in exogenous mode (no test possible)? | Allow with the stronger "untested" warning; require instruments. | Allow: it is what like-for-like comparisons with R need. | **Allow** `instr = 0` with the stronger "untested" warning. |

## References

- Banks, J., Blundell, R. and Lewbel, A. (1997). Quadratic Engel curves
  and consumer demand. *Review of Economics and Statistics* 79(4).
- Blundell, R. and Robin, J.-M. (1999). Estimation in large and
  disaggregated demand systems: an estimator for conditionally linear
  systems. *Journal of Applied Econometrics* 14(3).
- Durbin, J. (1954); Wu, D.-M. (1973); Hausman, J. A. (1978).
  Specification tests in econometrics. *Econometrica* 46(6).
- Kleibergen, F. and Paap, R. (2006). Generalized reduced rank tests using
  the singular value decomposition. *Journal of Econometrics* 133(1).
- Montiel Olea, J. L. and Pflueger, C. (2013). A robust test for weak
  instruments. *Journal of Business & Economic Statistics* 31(3).
- Poi, B. P. (2012). Easy demand-system estimation with quaids.
  *Stata Journal* 12(3).
- Sanderson, E. and Windmeijer, F. (2016). A weak instrument F-test in
  linear IV models with multiple endogenous variables. *Journal of
  Econometrics* 190(2).
- Stock, J. H. and Yogo, M. (2005). Testing for weak instruments in linear
  IV regression. In *Identification and Inference for Econometric Models*,
  Cambridge University Press.
- Wooldridge, J. M. (2010). *Econometric Analysis of Cross Section and
  Panel Data*, 2nd ed., MIT Press, section 6.2.
- Henningsen, A. `micEconAids` and `systemfit` (R, CRAN);
  Blanciforti, Green and King (1986), via `micEconAids`'s `Blanciforti86`.
