# Changelog

All notable changes to this project are documented here. Public semantic
versioning begins with `0.1.0`; the higher-numbered entries below are retained
as internal milestone history and were never public compatibility promises.

## Unreleased

**For users.** 18 new procedures from stage C (see "Added"), all
additive. One changed output from stage
A: `linear = 0, maxiter = 1` now reports `qOut.model = "Stone QUAIDS"`
and tier Experimental instead of `"LA-AIDS"`/Stable. Upgrade: for LA-AIDS
use `aCtl = quaidsSetModel(quaidsControlCreate(), "la-aids")` (stage E; the same as
setting both `aCtl.linear = 1` and `aCtl.maxiter = 1`); set the
restrictions with `aCtl = quaidsSetRestrictions(aCtl, "homogeneity+symmetry")`
or `"none"`. Stage E renames several procedures and fields; every old
name keeps working until 1.0.0 and prints a one-time notice naming its
replacement (see "Deprecated" and its migration table). The examples and the getting-started
path now start from LA-AIDS. New shortcuts: `quaidsEvalPoint()` replaces
hand-slicing `meanc(qOut.intcptFull~prices~totexp)`; `quaidsSetNames()`
labels the printed and exported output; `printQuaidsWorkflow()` prints a
whole workflow; `quaidsSlutzkyFit()` gives the Slutzky matrix with SEs;
`quaidsFullFit()` is the dataframe entry point with `weight=` and names.

Documentation fixes from the fresh-user readiness audit (stage A, docs
correctness; stage B, onboarding and examples), one shipped-output
change: the model label and tier of the `aCtl.linear = 0`,
`aCtl.maxiter = 1` combination (see "Changed"), and stage C's additive API
(see "Added"), and stage D's behaviour changes (see "Changed": the
`quaidsSlutzky()` fix, the `quaidsRobustFit()` weight guard, `errorlog`
messages and row-count checks, the `printQuaids` convergence warning and
the `ptFromQuaids` guard), and stage E's renames (see "Changed" and
"Deprecated": every old name and signature keeps working until 1.0.0).
The version stays 0.7.0 in
`package.json` until the release; the new public API means the release is
0.8.0.

### Added

Stage C of the fresh-user audit (`dev/reviews/user_readiness_audit/REPORT.md`;
run record `STAGE_C_RUN.md`). All new code is in new files; no existing
source file changed (D-C2.2 freeze manifest: fourth re-issue, additions
only, owner decision O17).

- **`src/quaidspost.src`** (core, in the package's `src` array):
  - `{ intcpt, prices, totexp } = quaidsEvalPoint(qOut, prices, totexp, weight=0)`
    -- the sample-mean (or weighted-mean) evaluation point that
    `quaidsElasFit()`, `quaidsSharesFit()` and `quaidsWelfareFit()` take
    (audit U9).
  - `nm = quaidsNameVector(names)` and
    `qOut = quaidsSetNames(qOut, goodNames, shifterNames=0, instrNames=0)`
    -- label goods, shifters and instruments in `printQuaids`, the
    elasticity printers and the `pubtable` tables (U3). Names must be
    distinct in their first 8 characters (the legacy name cell).
  - `tier = quaidsTier(qOut)` and `tier = quaidsWorkflowTier(wfOut)` --
    the support tier (`"Stable"` / `"Experimental"`) of a fit (U10).
  - `qOut = quaidsAddEndogTest(qOut, v=0)` -- fills the `endogTest*`
    fields (the joint Wald test on the control-function residual) on an IV
    fit; `quaidsFit()` itself still leaves them empty (U14). A robust `v`
    is accepted but that test is not validated.
  - `rfOut = quaidsRobustFullFit(qOut, w, prices, totexp, aCtl, clusterId=0, weight=0)`
    -- robust (HC or cluster) covariance in the full equation basis,
    `rfOut.bestV`/`bestSE`, in one call instead of `quaidsRobustFit()` plus
    `quaidsRobustCovariance()` (U11). New struct `quaidsRobustFullOut`.
  - `printQuaidsWorkflow(wfOut, seType="classical")` -- prints the tier,
    preflight, convergence and stability, tests, evaluation point, shares
    and elasticities (classical or robust SEs) and welfare of a
    `quaidsWorkflowFit()` result (U2).
- **`src/quaidsslutzkyfit.src`** (core):
  - `sOut = quaidsSlutzkyFit(b, v, intcptPt, pricesPt, totexpPt, aCtl, tol=1e-8)`
    -- the share-form Slutzky matrix `s[i,j] = w_i * e^c_ij` at one point
    with delta-method SEs, its eigenvalues and a negative-semidefinite
    flag (U6). New struct `quaidsSlutzkyOut`.
  - `ssOut = quaidsSlutzkySampleFit(b, intcpt, prices, totexp, aCtl, tol=1e-8)`
    -- the largest Slutzky eigenvalue at every observation and the share
    of observations that violate curvature. New struct
    `quaidsSlutzkySampleOut`.
  - `printQuaidsSlutzky(sOut)`.
  - Note: the existing `quaidsSlutzky()` closed form equals this matrix
    only when gamma is symmetric; on an unconstrained fit they differ.
    `quaidsSlutzky()` is unchanged (recorded for stage D).
- **`src/quaidsdata.src`** (core):
  - `d = quaidsFullData(data, shareVars, extraVars, priceVars, totexpVar, instrVars)`
    (argument order as changed in stage E; see "Changed")
    -- the same column selection as `quaidsFull()`, returned as a
    `quaidsData` struct with the column names (new struct `quaidsData`).
  - `qOut = quaidsFullFit(data, shareVars, extraVars, priceVars, totexpVar, instrVars, aCtl, weight=0)`
    -- the dataframe entry point with sampling weights and the names set
    from the dataframe's columns (U12, U3). `quaidsFull()` is deprecated
    in stage E.
- **`src/pubtable_quaidsext.src`** (optional, like `pubtable_quaids.src`:
  `#include pubtable_quaidsext.src` after `pubtable_quaids.src`) (U4):
  `ptModelFromQuaidsV(name, qOut, eqIdx, v)`,
  `ptFromQuaidsV(qOut, v, seLabel)`,
  `ptTablesFromQuaidsWorkflowV(wfOut, seType)`,
  `ptFromQuaidsWelfare(wOut)` and
  `ptFromQuaidsIncidence(inc, seType)`. They take a covariance matrix or an
  SE type (robust tables), refuse a fit that did not converge, and note
  the support tier under each table. `ptFromQuaids()` and the other
  existing adapters are unchanged.
- Stage C review fixes (Codex review, before merge):
  - `printQuaidsWorkflow` prints symmetry, overidentification,
    quadratic-term and endogeneity results only for a converged fit. The
    first-stage F is reported separately. The report tells a failed
    symmetry inversion from homogeneity being off, and exogenous mode
    from exact identification. The overidentification statistic prints
    as `chi2(ninst - nu)` (it is a chi-square Wald statistic, not F).
  - `quaidsSlutzkyFit`/`quaidsSlutzkySampleFit` require the leading
    constant in the point (and in every sample row), and take the
    expected row count of `b` from the expenditure mode of `aCtl`. On an
    exogenous fit, a point with the constant left out used to shift the
    coefficient layout silently; it is now an error. A hand-built `b` for
    an IV control needs a `u` row.
  - The Slutzky matrix is computed directly, without dividing by the
    shares, so a zero fitted share gives a finite matrix, SEs and sample
    eigenvalues.
  - `quaidsSlutzkyFit` rejects a nonfinite `v` or a materially negative
    variance (in `v` or in `J v J'`). It clamps only rounding-sized
    negatives, in `v` and `se` alike. Before, `sqrt(abs(.))` hid them.
  - The pubtable extension builds `GAMMA_` row names as native strings,
    so Food and Footwear no longer both become `GAMMA_Fo`, and it rejects
    repeated row names. Incidence group labels keep enough digits for
    non-integer codes (1.1 and 1.2 used to both print as `G1`).
  - Explicit finiteness checks: the `quaidsEvalPoint` weights and their
    sum, the Slutzky tolerance and inputs (inf and NaN rejected).
  - The `quaidsSlutzkyFit` page and source now describe the matrix as the
    structural system evaluated at the supplied coefficients, which for
    LA-AIDS and Stone QUAIDS is not the derivative of the one-step
    regression. They also say symmetry holds only when imposed
    successfully, and that the zero eigenvalue from adding-up belongs to
    `s`, not necessarily to its symmetric part.
- Tests: `tests/quaids_post_test.e` (53 checks, including captured
  printer output for each test-reporting case and a chi2(2)
  overidentification tail), `tests/quaids_slutzkyfit_test.e` (73,
  including a hand-computed 3-good answer, the full `J v J'` against
  central differences, zero and near-zero shares, and exogenous fits),
  `tests/quaids_data_test.e` (11) and `tests/quaids_pubtable_ext_test.e`
  (22, pubtable-gated). There are 30 new guard scripts under
  `tests/guard_error_cases/`; a stage C block in
  `tests/package_public_api.e` and `package_public_api_core_only.e`.
  18 command-reference pages; `docs/public-api.json` lists the 18
  procedures, the 4 structs and the `pubtable_extension` optional module.
- Examples: `00`, `05`, `06`, `08` and `13` use `quaidsEvalPoint()`
  instead of slicing the mean by hand; `00` and `13` name the goods with
  `quaidsSetNames()`; `05` adds `quaidsSlutzkyFit()`; `08` adds
  `quaidsRobustFullFit()`; `13` adds robust-SE tables through the
  extension module.
- `tests/run_examples_smoke.ps1` now fails an example that stops before its
  last line (an `errorlog` guard followed by `end`, or an early `end`): each
  example runs as a temporary copy with a completion marker appended.

### Changed

- **`"Stone QUAIDS"` label (owner decision O16).** `quaidsFit()` with
  `aCtl.linear = 0` and `aCtl.maxiter = 1` (a one-step Stone-index fit
  that keeps the quadratic term) now sets `qOut.model = "Stone QUAIDS"`
  instead of `"LA-AIDS"`. The same label flows to `quaidsWorkflowFit()`,
  `quaidsEndogeneityFit()`, `printQuaids` and the `pubtable` titles. The
  scenario engine (`quaidsHouseholdWelfareFit`, `quaidsWelfareIncidence`,
  `quaidsScenarioWorkflowFit`) labels it the same way and reports tier
  **Experimental**, not Stable. `printQuaids` (and `quaids()`) print the
  heading `STONE QUAIDS (ONE STEP, STONE PRICE INDEX, QUADRATIC TERM)` for
  it instead of `LINEARIZED AIDS WITH STONE PRICE INDEX`, which LA-AIDS
  keeps. `"LA-AIDS"` (`linear = 1`, `maxiter = 1`),
  `"AIDS"` and `"QUAIDS"` are unchanged, and no estimate changes. Code
  that tested `qOut.model $== "LA-AIDS"` to mean "one-step fit" should
  test `qOut.maxiter == 1` instead. New test
  `tests/quaids_model_label_test.e`.

Stage D of the fresh-user audit (behaviour changes, owner decision O18;
run record `dev/reviews/user_readiness_audit/STAGE_D_RUN.md`):

- **`quaidsSlutzky()` is correct on unconstrained fits.** It now evaluates
  the share-form Slutzky matrix `s = dw/dln p' + (dw/dln x) w' - diag(w) +
  w w'` directly at each observation and prints the eigenvalues of its
  symmetric part. The old closed form equalled `s'` only for symmetric
  gamma: on an unconstrained fit it dropped `dw/dln x * p'(gamma -
  gamma')/2` and sent a nonsymmetric matrix to `eigh`, so the printed
  eigenvalues were wrong (by up to 0.07 on the test data). Fits with
  symmetry imposed print the same table as before. Also reached through
  the legacy `quaids()` wrapper's report. New test
  `tests/quaids_slutzky_legacy_test.e` (compensated finite differences on
  asymmetric gamma, AIDS and QUAIDS, independent of the elasticity code).
- **`quaidsRobustFit()` checks the sample and the weight against the fit
  (U8).** `quaidsFit()` now stores its weight, normalized to sum to `nobs`
  and in fit order, as the new field `qOut.weightNorm` (ones when
  unweighted). `quaidsRobustFit()` stops if `w` has a different number of
  rows from `qOut.nobs`, or if its `weight` (no weight counts as ones),
  normalized the same way, differs elementwise from `qOut.weightNorm` (the
  zero weights must be in the same rows, and each row must agree to `1e-10`
  times the larger of its two values): a missing weight for a weighted fit, a
  non-constant weight for an unweighted fit, a permutation, or a
  different vector, even one with the same Kish effective n. A rescaled
  copy of the fit's weight, a constant weight on an unweighted fit, and no
  weight on a constant-weight fit are still accepted, because the sandwich
  does not depend on them. Before, a weighted fit followed by
  `quaidsRobustFit(qOut, w, prices, totexp, aCtl)` returned an unweighted
  sandwich without a message. **`quaidsRobustFullFit()` is affected the
  same way**: it passes its own `weight` argument (default `0`) on, so
  `quaidsRobustFullFit(qOut, w, prices, totexp, aCtl)` on a weighted fit
  now stops instead of returning an unweighted sandwich; pass `weight=`.
  The workflows and the bootstrap pass the fit's weight and are
  unaffected.
- **`qOut.effN` no longer underflows for very small weight scales.** When
  every weight is below `1e-100` the weight is scaled by its largest value
  before squaring (a `1e-160` scale gave a visibly different Kish n).
  For every other weight the formula, and `effN`, are unchanged bit for
  bit.
- **Errors use `errorlog` and name the procedure (U13).** `quaidsFit`,
  `quaidsFull`, `quaidsHomogeneityTest`, `quaidsJointTest` and
  `quaidsQuadraticTest` used `print "ERROR - ..."; stop;`; they now use
  `errorlog "procName: ..."; end;` like the rest of the package. The test
  messages recommend `aCtl = quaidsSetHomogeneity(aCtl, 0)` instead of the
  deprecated `aCtl.homogenous = 0`, as do the `quaidsTrendFit`,
  `quaidsCurvatureFit` and `quaidsCurvatureBootstrapFit` messages.
- **`quaidsFit()` row-count guard (U13).** `prices` and `totexp` must have
  one row per row of `w` (`totexp` T x 1), and `intcpt` and `instr` too
  unless a nonmissing scalar `0` (any other scalar, including `1` and
  missing, is refused). `instr = 0` is still refused in the default IV
  mode with its own message. A mismatch used to fail with a raw GAUSS
  shape error.
- **`printQuaids()` warns on a fit that did not converge.** The report
  starts with a warning (iterations, last change, "not valid results")
  when `qOut.converged /= 1`. Converged fits print as before.
- **`ptFromQuaids()`/`ptModelFromQuaids()`** refuse a fit that did not
  converge; export an exogenous-mode fit (they used to stop with
  `ptModelSetNames: termNames must contain N labels.`); keep full-length
  `GAMMA_` row names (Food and Footwear used to collide as `GAMMA_Fo` and
  merge rows); and `ptFromQuaids` notes the SE type and the support tier
  under the table.
- **Added: `quaidsRobustBootstrapFit()` full-basis fields.**
  `rbOut.bestB`, `bestV` and `bestSE`: the bootstrap covariance in
  `qOut.bestB`'s basis, equal to `quaidsRobustBootstrapCovariance()` on the
  same draws (new struct fields at the end of `quaidsRobustBootOut`). With
  one completed draw `bestB = qOut.bestB` and `bestV`/`bestSE` are missing
  (as `seBoot` already was).
- **Added: `quaidsOut.weightNorm`** (new field at the end of `quaidsOut`),
  the fit's normalized weight, read by `quaidsRobustFit()`.
- `src/quaids.sdf` comments: internal history references replaced by
  one-line field meanings (P8). No code change.

Stage E of the fresh-user audit (renames and signature changes, owner
decision O19; run record `dev/reviews/user_readiness_audit/STAGE_E_RUN.md`).
Every old spelling keeps working until 1.0.0; see "Deprecated". No
estimate changes, and the old spellings give the same results.

- **`aCtl = quaidsSetModel(aCtl, model)` (U5).** `model = "la-aids"`,
  `"aids"`, `"stone-quaids"` or `"quaids"` (case-insensitive) sets
  `linear` and `maxiter` in one step; any other value is an error.
  `quaidsControlCreate()` itself is unchanged: it takes no arguments (a
  `model=` keyword on it was tried and dropped, because GAUSS then
  rejects the old spelling `aCtl = quaidsControlCreate;` without
  parentheses, which frozen tests use, with `G0159`), keeps iterated
  QUAIDS as its default and prints nothing; the default model becomes
  `"la-aids"` in 1.0.0. The docs and examples now start from
  `aCtl = quaidsSetModel(quaidsControlCreate(), "la-aids")`.
- **`quaidsSetRestrictions(aCtl, restrictions)` / `quaidsGetRestrictions(aCtl)`
  (U15).** Take and return `"homogeneity+symmetry"` or `"none"`, the two
  settings `aCtl.homogenous` has ever had (the 1 setting always imposed
  symmetry too). The error messages of `quaidsHomogeneityTest`,
  `quaidsJointTest`, `quaidsQuadraticTest`, `quaidsTrendFit` and the
  curvature procedures name it.
- **Names on the control (U3, the `othnam` type).** New `quaidsControl`
  fields `goodNames`, `shifterNames` and `instrNames` (at the end of the
  struct) and `aCtl = quaidsSetControlNames(aCtl, goodNames, shifterNames=0, instrNames=0)`.
  `quaidsFit`, `quaidsElasFit`, `quaidsSharesFit` and `quaidsTrendFit`
  read them; a count that does not match the fit is an error. `othnam`
  stays a string field (so `aCtl.othnam = ""` still compiles). A
  non-empty `othnam`, which before stopped with a raw GAUSS indexing error
  (a string cannot hold the name vector), is now read as names separated
  by spaces, commas or tabs in its documented layout (shifters, goods,
  instruments), with a one-time notice naming `quaidsSetControlNames()`;
  too few names is an error, and a set name field takes precedence.
- **`quaidsFullFit()`/`quaidsFullData()` argument order.** The column
  selections now come in `quaidsFit()`'s order: `(data, shareVars,
  extraVars, priceVars, totexpVar, instrVars, ...)`. Both were added in
  stage C and never released, so the order changed in place, with no
  alias. `quaidsFullFit()` is the documented dataframe entry point.
- **`quaidsWorkflowWelfareFit()` (U1).** The new name of
  `quaidsWorkflowScenarioFit()` (same arguments and result), so it is not
  confused with the scenario engine's `quaidsScenarioWorkflowFit()`. The
  pages of both carry a "Which workflow?" table.
- **`quaidsSurveyWorkflowFit(..., aCtl, weight=0, clusterId=0)` (U7).**
  `weight` is now a keyword; a positional weight still binds as before.
  A missing weight (the scalar default) on more than one row is an error:
  a survey workflow without a sampling weight is not a survey workflow.
- **`quaidsScenarioWorkflowFit()` clusterId default (U7).** Omitting
  `clusterId=` when `des.psu` is set still gives HC1 SEs, as before, but
  prints a one-time note: from 1.0.0 the default clusters on `des.psu`.
  Pass `clusterId=des.psu` (CR1) or `clusterId=0` (HC1) to choose now and
  silence the note. A string `clusterId` is an error.
- **`quaidsEndogOut` field names (U16).** New fields `endogTestValid`,
  `endogTestReason`, `endogTestStat`, `endogTestPval`, `endogTestDf`,
  `endogRobustValid`, `endogRobustType`, `endogRobustStat`,
  `endogRobustPval` and `endogRobustReason` (at the end of the struct),
  the names `quaidsOut` and `quaidsWorkflowOut` already use, with the same
  values as the short names.
- **Internal scenario helpers (P2).** `quaidsScenarioCompare`,
  `quaidsScenarioReplicateFit`, `quaidsScenarioBootstrapFit` and
  `printQuaidsScenarioCompare` were internal but installed without an
  underscore; they are now `_quaidsScenarioCompare` and so on. The old
  names are deprecated aliases that print a notice.
- **Deprecation notices.** Each deprecated procedure prints
  `NOTE: <old>() is deprecated and will be removed in 1.0.0; use <new> instead (shown once per session).`
  the first time it is called in a GAUSS session (`src/quaidsutil.src`,
  `_quaidsDeprecated`). Field reads and positional arguments cannot print
  a notice; they are listed in "Deprecated" and in `docs/public-api.json`.
- Tests: new `tests/quaids_stage_e_test.e` (54 checks: every old and new
  spelling gives identical results, each notice prints exactly once, the
  new names print none, and the dataframe migration with share columns
  that collide in 8 characters) and seven guard scripts
  (`setmodel_bad_model`, `setrestrictions_bad_value`,
  `othnam_too_few_names`, `controlnames_count_mismatch`,
  `survey_workflow_requires_weight`,
  `scenario_workflow_bad_cluster_string`, `fullfit_name_collision`). The O19
  reach screens require every D-C2.4 harness driver present at BASE and
  count bare (no-parentheses) references to deprecated names. Five new command-reference pages
  (`quaidsWorkflowWelfareFit`, `quaidsSetModel`, `quaidsSetRestrictions`,
  `quaidsGetRestrictions`, `quaidsSetControlNames`); the deprecated pages
  are short stubs pointing at their replacements.

### Deprecated

All deprecated in 0.8.0 and planned for removal in **1.0.0** (the audit
report's "deprecate in 0.8 and remove at 1.0"). Each old procedure still
works and gives the same results and output, plus a one-time notice.
`docs/public-api.json` lists them under `compatibility_procedures`,
`deprecated_internal_aliases`, `deprecated_fields` and
`deprecated_signatures`; `docs/COMMAND_REFERENCE.md` has the full
migration table.

| Old | New | Notice |
| --- | --- | --- |
| `getDefaultQuaidsControl()` | `quaidsControlCreate()` | yes |
| `quaidsControlCreate()` relied on for iterated QUAIDS | `quaidsSetModel(quaidsControlCreate(), "quaids")`, or the model you mean (`"la-aids"` is the Stable one) | no (default changes in 1.0.0) |
| `quaidsSetHomogeneity(aCtl, 1)` / `(aCtl, 0)` | `quaidsSetRestrictions(aCtl, "homogeneity+symmetry")` / `(aCtl, "none")` | yes |
| `quaidsGetHomogeneity(aCtl)` | `quaidsGetRestrictions(aCtl)` | yes |
| `aCtl.othnam` | `quaidsSetControlNames(aCtl, goodNames, shifterNames, instrNames)` | yes, when non-empty (read as space-separated names) |
| `quaidsFull(data, s, p, x, z, e, aCtl)` | `quaidsFullFit(data, s, e, p, x, z, aCtl)` (column names within a block distinct in 8 characters; otherwise `quaidsFullData` + `quaidsFit`) | yes |
| `quaidsWorkflowScenarioFit(...)` | `quaidsWorkflowWelfareFit(...)` | yes |
| `quaidsSurveyWorkflowFit(..., aCtl, wt)` | `quaidsSurveyWorkflowFit(..., aCtl, weight=wt)` | no |
| `quaidsScenarioWorkflowFit(...)` without `clusterId=` | `clusterId=des.psu` or `clusterId=0` | yes, when `des.psu` is set |
| `eOut.testValid`, `stat`, `pval`, `df`, `robustValid`, ... | `eOut.endogTestValid`, `endogTestStat`, ... | no |
| `{ er, ep, epc } = quaidsElas_(b, intcpt, prices, totexp, aCtl)` | `out = quaidsElasFit(b, v, intcpt, prices, totexp, aCtl)`, then `out.er`, `out.ep`, `out.epc` (needs the covariance `v`) | yes (new in stage E) |
| `quaidsFullFit(data, s, p, x, z, e, aCtl, weight=0)` (unreleased, stage C) | `quaidsFullFit(data, s, e, p, x, z, aCtl, weight=0)` | no (reordered in place) |
| `quaidsScenarioCompare`, `quaidsScenarioReplicateFit`, `quaidsScenarioBootstrapFit`, `printQuaidsScenarioCompare` | the same names with a leading `_` (internal) | yes |

`quaidsElas()` (the printing convenience) and `aCtl.homogenous` (already
deprecated) are kept.

### Documentation

- **E3 open-source reference numbers (dev/test fixtures only, no
  package change).** `tests/fixtures/published/micEconAids/`: R
  `micEconAids` LA-AIDS and iterated AIDS (homogeneity + symmetry, SUR) on
  Blanciforti86 and `food.dta`, pinned as JSON with versions and sha256s.
  `tests/fixtures/published/poi_quaids/`: the Poi (2002, 2008) QUAIDS and
  [R] nlsur Example 5 AIDS tables on `food.dta`, transcribed with page
  references. `tests/fixtures/published/replica_quaids/`: an independent
  Python QUAIDS/AIDS replica (iterated FGNLS = ML) that reproduces all three
  tables. Measured max abs differences: coefficients 5.5e-8, Gauss-Newton
  SEs 5e-8, Poi 2002 Hessian SEs 3.5e-7 (the last is not display
  rounding). No GAUSS comparison yet. The ENIGH fetch and derived subset
  (E2 decision 3) are still to do.
- **LA-AIDS needs both switches.** Every LA-AIDS recipe and tier table
  now sets `aCtl.linear = 1` *and* `aCtl.maxiter = 1`. With the default
  `aCtl.linear = 0`, `aCtl.maxiter = 1` fits a one-step Stone-index
  QUAIDS (with a `lambda` row), now labelled `"Stone QUAIDS"` (see
  "Changed"). The README and Feature Support Matrix list it as a separate,
  Experimental row. The README TVP snippet and
  `examples/14_tvp_aids_estimation.e` now fit their static model as
  LA-AIDS (`maxiter = 1`); before, example 14 fit iterated AIDS.
- **Stone index.** The methodology notes now say that the Stone index
  weights log prices by the unweighted sample-mean shares (one fixed
  weight vector), not by each observation's own shares.
- **Survey-design scope.** One statement everywhere: strata, PSUs and an
  FPC enter only the design-based SE (`seDesign`) of incidence tables;
  the parameter covariance supports weights, clusters and replicate
  weights, but not strata or FPC.
- **Robust SEs.** The troubleshooting guide no longer calls the
  closed-form sandwich a conservative upper bound. It now says what the
  simplified bread leaves out and when to use the bootstrap.
- Stale text: curvature imposition (`quaidsCurvatureFit`) and TVP
  estimation (`quaidsTVPFit`) are no longer described as out of scope or
  planned. Version strings say 0.7.0, not `0.1.0`. Example counts and
  the `CLAUDE.md` reference are fixed in `examples/README.md`. The
  preflight checklist points at `ivPartialF`. The elasticity section
  leads with `quaidsElasFit`. `quaidsWelfareFit` states the money units
  (`exp(totexpPt0)`) and the Stone-index `alpha0` caveat. The
  `quaidsElasFit` `b` argument and the Quick Start preflight message are
  clearer.
- **Onboarding and examples (audit stage B).**
  - Examples 01-09 and 11-13 now fit LA-AIDS (`linear = 1`,
    `maxiter = 1`), the Stable model, and say why. Example 01 explains the
    two switches and the four models with their tiers (including Stone
    QUAIDS), and adds a marked QUAIDS section that runs the convergence
    check, `quaidsStabilityDiagnostics` and `quaidsStabilityMultiStart`.
    Example 04 tests homogeneity and symmetry on LA-AIDS and the quadratic
    term on a checked QUAIDS fit. Example 10 keeps iterated AIDS/QUAIDS
    (the curvature estimator iterates) and now stops if a starting fit did
    not converge. Examples 11 and 12 print the `NOT-ITERATED` stability
    label correctly for LA-AIDS; example 12 says why `preflightOk` is 0 on
    the synthetic data, and example 01 and the examples index say so too.
    Example 06 prints the fitted Housing share and the first-order CV that
    explain the negative CV.
  - Every example and doc snippet sets homogeneity with
    `quaidsSetHomogeneity()` and reads `qOut.homogeneous`; the deprecated
    `aCtl.homogenous` field is named only in the compatibility notes. Doc
    snippets that called a bare `quaidsControlCreate()` now set the model
    explicitly (LA-AIDS, or QUAIDS where the feature needs it), including
    the `quaidsTVPFit` page's static fit (`maxiter = 1`).
  - Example 00 slices coefficients by `qOut.n`/`qOut.nint`, has an "adapt
    this to your CSV" note, and writes `blanciforti_results.csv` with
    `saved()` instead of a text file (the build, artifact and smoke
    scripts and `.gitignore` follow the new name).
  - README: a Getting Started reading order, a link to the Releases
    page, a one-line-per-row tier table (evidence stays in the Feature
    Support Matrix), Testing moved to CONTRIBUTING, and one References
    list. `examples/README.md`: reading order, which model each example
    fits and why, and the negative-share preflight note.
  - `docs/COMMAND_REFERENCE.md`: a task-to-procedure table, one line of
    purpose per procedure, and one canonical loading block per optional
    module (from `docs/public-api.json`), linked from the module pages
    whose examples omit it.
  - The `tsmt` catalog-shadowing workaround (`GAUSS26_CFG`) is in the
    troubleshooting guide instead of `CLAUDE.md`. `dev/` paths in user
    docs link to GitHub, and internal gate and decision codes (PR-202,
    G1/G2, P6/P8, D-C2.x, owner decisions) are replaced by plain words,
    except inside the frozen protocol template sentences. The `pubtable`
    pages no longer compare themselves with qardl. The `intcpt` argument
    is described as the shifters, not the constant.
- **Checked with GAUSS** (audit statements S1-S10, record in
  `dev/reviews/user_readiness_audit/STAGE_A_GAUSS_RUN.md`). The
  `ptFromQuaids` and `ptModelFromQuaids` examples now `#include
  quaids.sdf` after `library pubtable, quaids;` (without it every call
  stops with "QUAIDS not installed"), and `ptFromQuaids` says that an
  exogenous-mode fit stops with a row-name count error. The
  `quaidsControlCreate` `othnam` row says the field cannot be used yet.
  `quaidsRobustFit` says that its `weight` is not checked against the
  fit. Example 06 now explains a negative CV by the negative fitted
  Housing share, not by curvature.

## 0.7.0 - 2026-12-30

**For users.** New: the opt-in exogenous-expenditure mode
(`quaidsSetExpenditureMode`), the expenditure-endogeneity test and
weak-instrument statistics (`quaidsExogeneityTest`, `quaidsEndogeneityFit`,
`quaidsWeakIVFit`; example 15), and the distributional scenario engine:
household CV/EV and survey-weighted incidence tables
(`quaidsScenarioWorkflowFit` and its building blocks; example 16). Changed
output: `quaidsPreflight()`'s `weakIV` flag now uses the partial F against
Stock-Yogo values. Upgrade: no code change needed.

Minor release: exogenous-expenditure mode and applied welfare. New public
procedures, structs and struct fields; no existing signature changes. One
shipped output changes: `quaidsPreflight()`'s `weakIV` flag (see
"Changed" below).

- **Distributional scenario engine, public slice** (D-C4.5, validated in
  D-C4.4): household CV/EV, price and tax/subsidy scenarios, first- and
  second-order approximations, revenue and excess burden, and
  survey-weighted incidence tables with `seParam` and `seDesign`
  (strata/PSU/FPC), plus the scenario workflow entry point. The results
  inherit the fitted model's tier.
- **Exogenous-expenditure mode** (D-C2.3, public in D-C2.5),
  **Experimental**: offered alongside the IV default, with a printed
  warning on every exogenous fit, the expenditure-endogeneity test
  reported by default, and weak-instrument statistics. The D-C2.4
  size/power evidence is stated only in its protocol template wording.
- **Tests**: per-feature exogenous-mode test extensions (Stage O13) and
  the exogenous-mode guard scripts for `quaidsCurvatureBootstrapFit` and
  `quaidsStabilityMultiStart` (roadmap F8). Roadmap F7 records the T2
  harness follow-ups as notes for any future TVP protocol (dev-only).
- Not in 0.7.0: the `pubtable` adapter for these features (owner decision
  O11), scenario comparison and replication (internal, may change), and
  the robust endogeneity Wald (withheld).

### Release (0.7.0 release step, owner decision O12)

- Version 0.7.0 in `package.json`, `CITATION.cff` (date-released
  2026-12-30), `docs/public-api.json` and this heading; `README.md` states
  the package version. The release step set 2026-12-28; the date was
  changed to the publish day, 2026-12-30, before the merge (owner decision).
- `tests/run_examples_smoke.ps1` now runs
  `examples/15_exogenous_and_endogeneity.e` and
  `examples/16_distributional_scenarios.e`; both need the 0.7.0 install,
  so they were held back until this step.
- `docs/METHODOLOGY_NOTES.md`: the D-C2.4 results link now uses the
  GitHub URL, like `README.md`'s links into `dev/`; the relative
  `../dev/...` link failed the release artifact's archive-level link
  check, because `dev/` is not shipped.
- Release gate evidence in `dev/experiments/v070_release_gate/`.

### Fixed

- `quaidsFull()` stopped with `error G0071 : Type mismatch` when
  `instrVars` was one instrument name longer than 8 characters (for
  example `examples/02_dataframe_input.e`'s `"WageIncome"`). The D-C2.3
  check for scalar `instrVars = 0` compared the name with 0 inside the
  same `and` as the type test, and GAUSS evaluates both operands. The
  comparison now runs only for a numeric `instrVars`; selection is
  otherwise unchanged. Introduced in D-C2.3 (PR #22) and never released
  (not in 0.6.1). New test `tests/quaids_formula_instr_test.e` (one long
  and one short name, numeric indices, a two-name list, scalar 0 and a
  long name in exogenous mode, each equal to `quaidsFit()`; it fails
  before the fix) and guard `tests/guard_error_cases/formula_instr_zero_iv_mode.e`
  (scalar 0 in IV mode still stops with `quaidsFit()`'s error).
  `src/quaidsformula.src` is hashed by the D-C2.2 freeze manifest, so that
  manifest is re-issued for this one file only, pinned by content (owner
  decision O15 in `dev/ROADMAP.md` has the digests and evidence). No D-C2.4
  harness driver reaches the file. Its only frozen caller,
  `tests/quaids_exogenous_test.e`, passes `instrVars` values (`0`, `12`,
  `"z"`) that select identically before and after the fix.

### Development (dev-only, roadmap F7, owner decision O14)

- `dev/ROADMAP.md`: F7 now records the T2 harness follow-ups (the
  `Get-CalRecordDir` calibration-record bug and review nits N2, N5, N7) as
  required fixes for any future TVP protocol, and notes the known
  `--prerun-verify` failure on master; the frozen T2 files are unchanged.

### Added (D-C2.3, `dev/EXOGENOUS_EXPENDITURE_MODE_DESIGN.md`)

- Exogenous-expenditure mode: `quaidsControl.exogenous` (default 0, the IV
  mode), set with `quaidsSetExpenditureMode(aCtl, "iv" | "exogenous")` and
  read with `quaidsGetExpenditureMode()`. In exogenous mode `quaidsFit()`
  estimates without the control-function regressor (`nu = 0`, no u row in
  `bestB`). With instruments, the first stage still runs (`qOut.u` and the
  `iv*` fields are filled, and the weak-IV statistics are computed), but
  it does not enter estimation. It always prints a warning, which cannot
  be suppressed. The
  warning reports the endogeneity test from an auxiliary IV fit started at
  the H0 point, or says the exogeneity is untested when `instr = 0`.
  `instr = 0` is accepted only in exogenous mode. New `quaidsOut` fields:
  `exogenous`, `endogTestValid`, `endogTestStat`, `endogTestPval`,
  `endogTestDf`, `endogTestReason`, `ivPartialF`, `ivPartialFPval`,
  `ivPartialRsq`. The IV path is unchanged: `quaidsFit()` in IV mode is
  bit-identical on 28 golden fits (`tests/quaids_iv_regression_golden_test.e`).
- `src/quaidsendog.src` (added to `package.json`'s `src` array):
  - `quaidsWeakIVFit()` / `printQuaidsWeakIV()`: classical, HC1 and CR1
    excluded-instrument partial F, partial R-squared, and Stock-Yogo
    guidance (n = 1: 2SLS size for L = 1..30 and relative bias for
    L = 3..30, double-entry checked).
  - `quaidsExogeneityTest()`: control-function Wald test on the u row of an
    IV fit.
  - `quaidsEndogeneityFit()` / `printQuaidsEndogeneity()`: classical
    test plus weak-IV statistics, in either mode.
- Workflow fields `expenditureMode`, `endogTest*`, `endogRobustStat` /
  `endogRobustPval` / `endogRobustReason`, `ivPartialF`, `ivRobustF`,
  `ivPartialRsq`, `ivWeak10Size`.
- **The robust (HC1/CR1) endogeneity Wald is not reported.**
  `endogRobustStat` / `endogRobustPval` and `quaidsEndogeneityFit()`'s
  `robustStat` / `robustPval` are always missing (`robustValid = 0`), and
  `endogRobustReason` / `robustReason` say why. The covariance from
  `quaidsRobustFit()` that this test needs was mis-scaled (T times too
  large) up to 0.6.0. 0.6.1 fixes that bug, but re-enabling the robust
  Wald on the fixed covariance is a separate, still pending step (D-C2.4
  follow-up). The weak-IV robust F is not affected. Preflight fields `ivPartialF` and `ivWeakThreshold`.
  Robust, bootstrap, replicate-weight and workflow procedures support
  exogenous mode. `quaidsZeroFit`, `quaidsTrendFit`,
  `quaidsStabilityDiagnostics` / `quaidsStabilityMultiStart` and
  `quaidsCurvatureFit` / `quaidsCurvatureBootstrapFit` reject it with a
  clear error.
- Tests: G0 golden, exogenous synthetic recovery, published-data checks
  against R systemfit / micEconAids and numpy, weak-IV checks against R
  car / sandwich and statsmodels, endogeneity test, preflight extension,
  and 12 guard scripts. The R and Python reference scripts are in
  `tests/fixtures/published/`.

### Changed (D-C2.3, owner decision Q4)

- `quaidsPreflight()`'s `weakIV` flag now compares the classical
  excluded-instrument (partial) F with the Stock-Yogo 2SLS 10% maximal-size
  value for the number of instruments, or 10 only beyond the published
  table (L > 30). It used to compare the overall first-stage F (`ivFstat`)
  with 10, and strong price effects can make that F large even when the
  instruments are irrelevant. `ivFstat` keeps its meaning. With
  `instr = 0` in exogenous mode, preflight skips the IV checks and adds a
  warning.
- `quaidsFull()`: only scalar `instrVars = 0` means "no instruments" (for
  exogenous mode). Any other value selects columns as before, including a
  numeric column index.

### Added (D-C4.3 implementation, D-C4.5 public slice, `dev/SCENARIO_ENGINE_DESIGN.md`)

Distributional scenario engine, `src/quaidsscenario.src` (in
`package.json`'s `src` array since D-C4.3, PR #24; public API from
D-C4.5). New public procedures and structs; no existing signature or
output changes.

- Scenario builders `quaidsScenarioPrice()`, `quaidsScenarioAdValorem()`
  (pass-through `rho`), `quaidsScenarioSpecific()` (per-unit, price
  levels), `quaidsScenarioNewPrices()`, and `quaidsScenarioApply()`.
- `quaidsHouseholdWelfareFit()`: exact CV/EV for every household at its
  own shifters, prices and expenditure (LA-AIDS, iterated AIDS, QUAIDS;
  IV or exogenous-mode `bestB`), the first-order (Laspeyres) and
  second-order (Banks-Blundell-Lewbel 1996) approximations, revenue and
  excess burden for tax scenarios, and per-household validity flags
  (invalid households are excluded with their weight share reported,
  never dropped silently).
- `quaidsWeightedQuantileGroups()`, `quaidsSurveyDesignCreate()` (weight,
  strata, PSU, FPC, singleton-PSU rule), `quaidsWelfareIncidence()`
  (`seDesign`: Taylor linearization with strata, PSU and FPC),
  `quaidsWelfareIncidenceFit()` (adds `seParam`, delta method under a
  supplied covariance, `vSource` declared by the caller),
  `printQuaidsIncidence()`.
- `quaidsScenarioWorkflowFit()` / `printQuaidsScenarioWorkflow()`: weighted
  fit, refusal on a non-converged fit, household welfare and incidence with
  `seParam` from `bestV` and from the robust covariance.
- Structs `quaidsScenario`, `quaidsHHWelfareOut`, `quaidsSurveyDesign`,
  `quaidsIncidenceOut`, `quaidsScenarioWorkflowOut`, defined in
  `quaidsscenario.src` (`quaids.sdf` is freeze-locked), inventoried in
  `docs/public-api.json` via `public_structs.additional_sources`.
- `seParam` and `seDesign` are reported side by side and never added (owner
  decision Q3); no coverage claim is made. The model tier the results
  inherit (and that `printQuaidsIncidence()` prints) applies to the point
  values; the SE components carry no tier. Stone-index (LA-AIDS, TVP)
  coefficients should be evaluated at `aCtl.alpha0 = 0`; a different value
  is flagged (`stoneAlpha0`) and noted in the printout.
- Checks: household values, decile groups, all group statistics and
  `seDesign` agree with the independent Python reference R1
  (`tests/fixtures/scenario/scenario_reference.py`; `1e-8` relative on
  points, `1e-6` on SEs); `seDesign` agrees with R `survey` (R2,
  `tests/fixtures/scenario/generate_r_survey_reference.R`) for the
  strata/PSU/FPC design, without FPC, and for a singleton-PSU stratum under
  both options; closed-form CV against a Shephard path integral and EV by
  root finding; `seParam` against `quaidsWelfareFit()`. Tests
  `tests/quaids_scenario_test.e`, `quaids_incidence_test.e`,
  `quaids_scenario_approx_test.e`, `quaids_scenario_workflow_test.e`,
  `quaids_scenario_recovery_test.e`, 15 guard scripts
  (`tests/guard_error_cases/scenario_*.e`, `incidence_*.e`,
  `quantile_bad_k.e`; two of them, `scenario_replicate_rows.e` and
  `scenario_replicate_scale.e`, guard non-public procedures), and a contract block in
  `tests/package_public_api_core_only.e`.
- Docs: 13 command-reference pages, "Distributional Welfare and
  Incidence" sections in the methodology notes and usage guide, data
  preparation section 9, troubleshooting rows, feature support matrix and
  README rows, and `examples/16_distributional_scenarios.e` (added to
  `tests/run_examples_smoke.ps1` in the 0.7.0 release step: that list runs
  against the installed package).
- **Not public in 0.7.0** (installed with the file, undocumented, may
  change): `quaidsScenarioCompare()` / `printQuaidsScenarioCompare()`,
  `quaidsScenarioReplicateFit()` and `quaidsScenarioBootstrapFit()`, listed
  under `internal_procedures` in `docs/public-api.json`; and the 12
  replication fields of `quaidsIncidenceOut` (`cvSeRep`, `evSeRep`,
  `cvCiLow`, `cvCiHigh`, `evCiLow`, `evCiHigh`, `repMethod`, `nRequested`,
  `nCompleted`, `nFailed`, `repUsed`, `repWarning`), which the public
  procedures leave missing, empty or zero. Those fields are carved out of
  the all-declared-fields struct contract by a new
  `public_structs.excluded_fields` entry, checked by
  `scripts/verify_public_api.ps1` (each listed field must be declared in
  its struct, and no procedure may be both public and internal). Known limitation recorded at
  D-C4.3: replicate-weight LA-AIDS refits are not true delete-PSU refits.
  The `pubtable` adapter (design section 8.4) is left for after 0.7.0
  (owner decision O11, 2026-12-26); `src/pubtable_quaids.src` and the
  D-C2.2 freeze manifest stay unchanged. The D-C4.4 validation run is
  deferred to before the 0.7.0 release step (owner decision O10); it was
  done, reviewed and merged (PR #43) before the release.

### Development (dev-only, D-C4.4 scenario engine validation run)

- `dev/experiments/dc4_4_validation/`: the D-C4.4 run of
  `dev/SCENARIO_ENGINE_DESIGN.md`, deferred to before 0.7.0 by owner
  decision O10. It runs against the source tree; no `src/` or test change.
  - The six scenario test files and the 15 guard scripts: 21 of 21 pass.
  - K5 recovery: passes the 4 seParam threshold fixed in D-C4.3; the
    largest deviation is 2.32.
  - The R1 Python reference: self-test and rerun are identical to the
    committed outputs.
  - The R2 R `survey` rerun: identical after line-ending normalisation.
  - Timing on `H = 10,000` (the fixture stacked five times): descriptive
    only, with no threshold and no performance claim.
  - Drivers, raw logs and a README are included. Independent review
    `REVIEW_PR43.md` (merge after fixes); merged as PR #43.

### Documentation (D-C2.5, public integration of the exogenous-expenditure mode)

- The exogenous-expenditure mode, the expenditure-endogeneity test and the
  weak-instrument statistics are now documented public API, all
  **Experimental** (owner decision O6: IV stays the default, every
  exogenous fit prints a warning, the test is reported by default). No
  `src/` change and no change to any shipped behaviour in this stage.
- `docs/public-api.json`: 7 procedures (`quaidsSetExpenditureMode`,
  `quaidsGetExpenditureMode`, `quaidsExogeneityTest`, `quaidsWeakIVFit`,
  `printQuaidsWeakIV`, `quaidsEndogeneityFit`, `printQuaidsEndogeneity`)
  and 2 structs (`quaidsWeakIVOut`, `quaidsEndogOut`, defined in
  `src/quaidsendog.src`).
- New command-reference pages for the 7 procedures; updated pages for
  `quaidsFit`, `quaidsControlCreate` (field `exogenous`; `_exogInner`
  documented as private, never set by hand), `quaidsPreflight` (the
  `weakIV` change), `printQuaids`, `quaids`, `quaidsFull`, the three
  workflow helpers (new fields), `quaidsRobustFit`,
  `quaidsRobustBootstrapFit`, `quaidsReplicateWeightFit`, the six
  procedures that reject exogenous mode, and the `pubtable` adapter pages
  (mode not yet shown).
- `docs/USAGE_GUIDE.md`: "Instrumental Variables Are Always Required"
  becomes "Instrumental Variables (default) and Exogenous Mode", with when
  exogenous mode is and is not acceptable. `docs/METHODOLOGY_NOTES.md`:
  new sections on exogenous estimation, the control-function test and the
  weak-IV statistics, with the D-C2.4 evidence stated only as the
  protocol section 2.2 template sentence (one per model) and the T = 100
  over-rejection caveat. "Mandatory IV" wording becomes "IV by default"
  in `README.md`, `docs/DATA_PREPARATION_GUIDE.md` and
  `docs/FEATURE_SUPPORT_MATRIX.md` (new tier and feature rows);
  `docs/TROUBLESHOOTING_GUIDE.md` gains the warning, unavailable-test,
  withheld-robust-test and `weakIV` rows.
- New example `examples/15_exogenous_and_endogeneity.e`. It needs the
  0.7.0 install (examples use `library quaids;`), so its
  `tests/run_examples_smoke.ps1` entry landed with the 0.7.0 release step,
  not in D-C2.5 (CI ran the smoke list against the installed 0.6.1). The installed-API gates
  `tests/package_public_api.e` and `package_public_api_core_only.e`
  exercise the new procedures (checked against the source tree, and against the
  installed package at the 0.7.0 release gate).
- Not in this stage: the `pubtable` adapter (design section 8.4) is left
  for after 0.7.0 (owner decision O11, 2026-12-26); `src/pubtable_quaids.src`
  and the D-C2.2 freeze manifest stay unchanged.
  The robust endogeneity Wald stays withheld (pending follow-up).

### Tests (Stage O13, D-C2.5 per-feature test extensions, owner decision O13)

- Seven new test files check what the public docs state for exogenous
  mode, per feature. They are new sibling files: the existing exogenous
  test files are hashed by freeze manifests. No `src/` change. No test
  contradicted the public docs. One docs wording fix from the review
  (N4): `quaidsControlCreate.md` and `quaidsSetExpenditureMode.md` now say
  that with the private `_exogInner = 1` the reason is
  `"not computed for an internal refit"` only when instruments are given.
  With `instr = 0` it stays `"no instruments"`, as the code does and as
  the schema test now checks.
  - `quaids_exog_workflow_test.e` covers `quaidsWorkflowFit` and
    `quaidsWorkflowScenarioFit`. Their outputs equal the manual
    composition and `quaidsEndogeneityFit` exactly, plain, clustered and
    weighted. Through the workflow, Blanciforti86 reproduces the
    committed micEconAids A3 and B1 references, the numpy endogeneity
    Wald 24.9032733587 and the R/statsmodels D1 weak-IV F values, at
    their committed tolerances. It also covers `instr = 0`, preflight,
    the QUAIDS quadratic summary, welfare, and one warning per call.
  - `quaids_exog_survey_test.e` covers `quaidsSurveyWorkflowFit` and
    weighted exogenous fits. It checks a hand WLS per equation, the
    weighted weak-IV statistics (HC1 and CR1, equal to `quaidsWeakIVFit`)
    and the weighted endogeneity test. Rescaling the weights changes
    nothing, and uniform weights give the unweighted fit.
  - `quaids_exog_robust_test.e` covers `quaidsRobustFit` and
    `quaidsRobustCovariance`. The HC1 and CR1 SEs, weighted and
    unweighted, equal a per-equation sandwich computed by hand (LA-AIDS,
    and QUAIDS with `maxiter = 1`). The basis has no u column, and the
    functions print nothing.
  - `quaids_exog_robust_bootstrap_test.e` (in the `-SkipBootstrap`
    group) reproduces every i.i.d., cluster and weighted bootstrap
    replicate by hand.
  - `quaids_exog_replicate_test.e` rebuilds the JK1 replicate covariance
    by hand from direct exogenous refits, for LA-AIDS and iterated AIDS,
    with and without a base weight.
  - `quaids_exog_schema_test.e` covers the control defaults. IV fits are
    silent and their new fields default as documented. Exogenous shapes
    are checked for every model and both `homogenous` settings, along
    with each documented `endogTestReason` value, the private
    `_exogInner`, the legacy `quaids()` wrapper, and the
    `quaidsEndogOut` and `quaidsWeakIVOut` fields.
  - `quaids_exog_print_format_test.e` covers the `quaidsFit` warning
    lines, the `printQuaids` banner (test, untested, unavailable), and
    the `printQuaidsEndogeneity` and `printQuaidsWeakIV` output. Printed
    numbers are parsed back and compared with the stored values. The
    printers leave the print format unchanged.
- `tests/run_source_tests.ps1` runs all seven.

### Tests (roadmap F8, exogenous-mode guard gap)

- Two new guard scripts check that `quaidsCurvatureBootstrapFit` and
  `quaidsStabilityMultiStart` stop with the documented error when `aCtl`
  requests exogenous mode:
  `tests/guard_error_cases/curvature_bootstrap_exogenous_unsupported.e`
  and `tests/guard_error_cases/stability_multistart_exogenous_unsupported.e`,
  both run by `tests/run_source_tests.ps1`. No `src/` change.

### Documentation (design only)

- Refreshed `dev/ROADMAP.md` (adopted as the working plan; baseline 0.6.1; TVP speed-up parked as owner decision O9 after T2) and `PROJECT_STATUS.md` (status as of 2026-12-25).
- Added the roadmap stage D-C2.2 frozen protocol
  `dev/DC2_ENDOGENEITY_SIZE_POWER_PROTOCOL.md` (v1, frozen 2026-12-23 with
  freeze manifest `dev/experiments/dc2_size_power_d2/FREEZE_MANIFEST.json`
  after an independent pre-freeze review; no code, no study seed run): size and power study of the classical expenditure-
  endogeneity test on DGP catalogue designs, with seed blocks, size band,
  stop rules, runtime budget, freeze-manifest plan and owner questions Q1-Q10
  (all decided as recommended on 2026-12-23).
- Added the roadmap stage D-C4.1 design `dev/SCENARIO_ENGINE_DESIGN.md`
  (design only, no code): a distributional scenario engine with exact
  household-level CV/EV, price and tax/subsidy scenarios, first- and
  second-order approximations, survey-weighted incidence tables by groups
  such as expenditure deciles, design-based standard errors with strata,
  PSU and finite-population correction, replicate-weight and bootstrap
  uncertainty, validation plan, and owner questions Q1-Q9 (all decided as recommended
  on 2026-12-23). First public slice planned for 0.7.0.
- Added the roadmap stage T1 TVP speed design `dev/TVP_SPEED_DESIGN.md`
  and the draft (not frozen) T2 protocol `dev/TVP_SPEED_PROTOCOL.md`
  (design only, no `src/` change). The profile finds that over 99% of
  `quaidsTVPFit()` time goes to CMLMT objective evaluations under its
  default Newton start. The chosen candidate is CMLMT BFGS (quaids-only,
  no sslib repin). No speed claim is made until the frozen T2 study
  passes.
- Froze `dev/TVP_SPEED_PROTOCOL.md` at v0.2 (owner approval, 2026-12-24),
  after the independent pre-freeze review and its two re-checks (findings
  F1-F15, R1-R5 and S1-S5 applied; review committed under
  `dev/experiments/tvp_speed_t2/reviews/`). Added
  `dev/experiments/tvp_speed_t2/make_freeze_manifest.py` and wrote
  `FREEZE_MANIFEST.json` (35 repository files, 5 binding and 8
  informational installed CMLMT/TSMT files; digest
  `066fabf5d4b92d579e48bca1e9860ef5108fe297a3b5b25a00b9b4c62b479aeb`) and its sidecar. The T2 harness and calibration
  record go into a pre-run manifest before the first study seed. No study
  seed run; no `src/` change.
- Added the T2 harness under `dev/experiments/tvp_speed_t2/` (protocol
  section 9 step 2): `t2_lib.src` (one private copy of
  `_quaidsTVPMLEFit()` with the SHIP/BFGS arm switch), the job templates,
  `t2_equiv.e` (P0: arm SHIP reproduces `quaidsTVPFit()` and
  `_quaidsTVPMLEFit()` exactly), the driver `run_t2.ps1` (stage order,
  automatic N4 decision, load controls, outlier redo, mandatory resumption,
  gate/integrity/budget stops, calibration mode), `analyze_t2.py` with 26
  unit tests, and a fake-tgauss control-flow self-test (60 checks). Not yet
  independently reviewed or calibrated; tested only on the Stage 6 fixture
  and Phase C seed 1001 and on synthetic inputs. No calibration or study
  seed run; no `src/` change; no freeze-covered file changed.
- T2 harness revised for the independent harness review (CHANGES
  REQUESTED at `4f5def4`): a started job that does not finish (also a
  redo) is an integrity stop recoverable only by `-IntegrityRerun`, never
  a silent rerun (B1); `-Calibration` refuses unless the committed review
  record names an `Approved commit:` that is an ancestor of HEAD with
  nothing else under `tvp_speed_t2/` changed since (C1); `analyze_t2.py`
  computes no ratio while the study is still running (exit 6; C2); plus
  the 10 nits (budget counts the load check, no P0 when a stage has no
  GAUSS job left, first-attempt `r` of redone cells reported, route (b)
  record must be committed, a zero median is a clear error (exit 7), no
  wall times in `run_log.txt`, `git status -z` clean-tree check, README
  notes on `flagged` and later-stage P0 stops). 33 unit tests and 72
  self-test checks; the new ones fail on `4f5def4`.
- T2 harness revised for re-check 1 of the harness review (at `0422db2`):
  `analyze_t2.py` treats an integrity stop as not terminal and refuses it
  (exit 6), and `-IntegrityRerun` accepts only the affected stage the stop
  recorded (R1); `--smoke` no longer bypasses the running-study guard on a
  study-mode state (R2); a stale `REFERENCE_BASELINE.json` is refused at
  calibration start-up, an interrupted calibration recovers with
  `-Calibration -IntegrityRerun CAL`, and the `Get-ApprovedHarness`
  comment matches the code (nits). 37 unit tests and 79 self-test
  checks; the new ones fail on `0422db2`.

### Development (dev-only, TVP speed stage T2 results)

- Ran the T2 TVP-AIDS speed study under the frozen protocol
  `dev/TVP_SPEED_PROTOCOL.md` v0.2 (freeze manifest `066fabf5...479aeb`,
  harness approved at `5f5488f`, pre-run manifest `09b9d530...c39e87`
  committed at `079f843`; PR #35, merged with a merge commit as
  `e693d25`). Results as run, published as is:
  `dev/experiments/tvp_speed_t2/RESULTS.md` (generated tables in
  `results/analysis.md`). The independent section 8 results review found
  no blocking finding (verdict MERGE,
  `reviews/INDEPENDENT_RESULTS_REVIEW_T2.md`).
  - **BFGS does not ship.** The section 8 ship rule needs every `n1` that
    ran to be MATERIAL GAIN, and none is, so the fail rule applies.
  - `n1 = 2`: **GAIN BELOW THRESHOLD.** All 72 cells pass E1-E4. The
    geometric mean of per-cell `r` is 1.6434 (at least 1.50), but 4 cells
    have `r` below 1.00 (minimum 0.7319), so the floor fails.
  - `n1 = 3`: **NOT EQUIVALENT.** The study halted on an E2 gate stop in
    `N3-n13-t200-s7003-Horacle-q1` (BFGS converged 0.017 below SHIP,
    against a tolerance of 2e-4). The owner decided to publish as is, with
    no rerun and no setting changed (`results/OWNER_DECISION_GATE_STOP.md`).
  - `n1 = 4`: **INCOMPLETE (no claim).** The N4 decision was never reached.
  - `src/` is unchanged, the "no speed claim" caveat for `quaidsTVPFit()`
    stays, and the 1.50 / 1.00 threshold is not reinterpreted.
  - A harness defect was found in calibration: `run_t2.ps1`
    `Get-CalRecordDir` (line 893) reads the internal `$resultsDir`
    instead of the `-ResultsDir` parameter (PowerShell names are
    case-insensitive), so the calibration record went to
    `results/calibration_run/calibration_record/`. Study mode is
    unaffected. The five record files were copied byte for byte into
    `calibration/` before the pre-run manifest, with no harness file
    changed. The fix is a follow-up that needs its own review.
  - Added `results/make_final_manifest.py` and the final manifest
    `results/FINAL_MANIFEST.json` (117 files, digest `bc50e682...35587f`).
    It verifies at `fb80e50`, the merged run head; the follow-up edit to
    `RESULTS.md` changes one hashed file, so it does not verify on
    `master`. No `src/` change.

### Development (dev-only, roadmap A1)

- Ran stage A2, the direct-LM covariance study, under protocol v2.3
  (`dev/experiments/a2_covariance/RESULTS.md`). The pre-run manifest v1 is
  `748fe21`. A2-dev closed with no fixes. The confirmatory run took
  16.2 h, with no integrity failure and no abort, and I1 passed on 12
  reruns. The analysis verdict is **PASS** (k = 1..8 pass C1-C3 in both
  families). The A2 independent review
  (`dev/experiments/a2_covariance/INDEPENDENT_REVIEW.md`) found no blocking
  finding, so the PASS is final under protocol section 9. The section 2.1
  claim is in `RESULTS.md`, in its exact wording. No `src/` change.
- Added the A2 covariance-study harness (prerequisite P3, PR #29) in
  `dev/experiments/a2_covariance/`: the job templates, runner, preflight,
  analysis, pre-run/final manifests and their tests, for protocol v2.3.
  P2's `_quaidsSymMvpCov` (`a0a2797`) is swapped in (`SWAP_IN.md`). This
  includes the fixes for the independent review of PR #29 (findings 1-18):
  - a partial analysis cannot give a verdict;
  - stale isolated-rerun files are never reused, and an abort and a timeout
    must reproduce as the same kind;
  - the stand-in guard checks `_a2CovImpl()` at the job, runner and
    manifest layers;
  - several designs can be retired for one failure;
  - every integrity failure is counted;
  - a revision run gets its own I1 reruns (`detrev`);
  - run order is enforced;
  - the elapsed time is reported against the 72 h cap;
  - PB completeness and RNG checks are part of the integrity gate;
  - the pre-run order is checked;
  - the 13.1 CSVs are exported;
  - the aborts log says which fit stopped.

  Exercised on the smoke block only: no study seed has been run, and there
  is no `src/` change.
- Froze `dev/AIDS_DIRECT_LM_COVARIANCE_PROTOCOL.md` at v2.3 (owner approval,
  2026-12-23): added the reviewed P3 freeze-time items from PR #29 (`1f5fd5f`)
  to `dev/experiments/a1_covariance/` (`a1_seeds.py`, `test_a1_seeds.py`,
  `seeds.csv`, `make_freeze_manifest.py`) and wrote `FREEZE_MANIFEST.json` and
  its sidecar there. No study seed run; no `src/` change.
- Drafted `dev/AIDS_DIRECT_LM_COVARIANCE_PROTOCOL.md` (draft v2.3 after the
  independent pre-freeze review, findings F1-F22 answered in its section 16; not frozen,
  no study seed run; owner accepted Q1-Q10 as recommended on 2026-12-23): the coverage protocol for the private AIDS direct-LM
  symmetric MVP (two-step-corrected sandwich primary, full-procedure
  bootstrap as the check), with prerequisite stages P1-P3 and owner
  decisions Q1-Q10. Designs checked against the DGP catalogue at PR #21
  merge `55dd33e` (D21 HET-AIDS, D22 CLUSTER-AIDS; revised D16, D17). No
  `src/` change.

### Development (dev-only, A1 covariance protocol stage P2)

- Private two-step-corrected sandwich covariance for the symmetric
  direct-LM MVP, `_quaidsSymMvpCov()` in
  `dev/prototypes/aids_direct_lm/quaidsdirectcov.src` (not in `src/`, not
  public API, no version bump): stacked-GMM sandwich with Gauss-Newton
  bread (HC and cluster forms), naive/inverse-information/0.6.1-HC1
  comparators, and delta-method elasticities at the population reference
  point (A1 protocol draft v2.3, merged in `8fc4eb9`). Checked against the
  P2 reviewer's different-agent numpy replica
  (`cov_reference/independent/`, the protocol's test 1) and, as a second
  check, the implementer's own numpy replica, on Blanciforti86 and
  catalogue D01 seed 5 (`dev/prototypes/aids_direct_lm/quaidsdirectcov_test.e`,
  6 `directlm_cov_*.e` guards). No coverage claim: that is the A2 study.

### Development (dev-only, D-C2.4 endogeneity-test size and power study)

- Ran the D-C2.4 study under the frozen D-C2.2 protocol v1 (freeze
  `f0769df`, PR #34, merged with a merge commit as `3f09b88`). Results as
  run, published as is: `dev/experiments/dc2_size_power_d4/RESULTS.md`
  (tables in `out/`). The independent section 12 results review found no
  blocking finding (verdict MERGE, rounds 1 and 2 in
  `INDEPENDENT_REVIEW.md` there).
  - LA-AIDS, iterated AIDS and QUAIDS all pass the frozen gates (G-SIZE for
    V1 and V2, G-ID, G-DET, G-COMPAT; 0 unavailable in 258,000
    replications).
  - All 36 gated (cell, variant) pairs pass the section 8.1 overlap rule,
    but 10 of them are not clean (Clopper-Pearson upper end above 7%:
    cells 101, 113, 114, 125 and 129, each for V1 and V2). As section 2.2
    says, the overlap rule does not establish a size within [3%, 7%];
    these cells are compatible with a size somewhat above 7%.
  - Not gated: at T = 100 (cells 141-143) V1/V2 over-reject at 8.00-8.95%,
    outside the section 2.2 envelope. Weak- and very-weak-instrument
    cells, V3 and power are descriptive only.
  - Two harness defects were fixed mid-run within the protocol (section 9),
    each with a test and a new pre-run manifest: the G-COMPAT pathspec
    (found at study start, before any cell) and GAUSS's `+DEN` text for
    denormal V3 p-values (found at the final analysis; cell files kept as
    run). Neither changed a GAUSS file, cell file, seed or protocol
    constant, and no cell was rerun.
  - Any claim from this study may only use the protocol's section 2.2
    template sentence in its exact wording, as quoted in `RESULTS.md` (not
    "size between 3% and 7%" or "empirical size within [3%, 7%]").
  - The freeze manifest, the pre-run/final manifest and G-COMPAT verify on
    the run branch (final head `a343c4d`), not on `master`, where the
    freeze manifest is the additions-only re-issue. No `src/` change.

### Development (dev-only, D-C2.3)

- The additions-only edits to frozen files (`src/quaids.sdf`, `quaids.src`,
  `quaidsutil.src`, `quaidsstability.src`, `tests/quaidsfixtures.src`) are
  accepted in a re-issue of the six freeze manifests that hash them, by
  `dev/experiments/dc2_exogenous/reissue_frozen_manifests.py`. Earlier
  additions-only drift left un-re-issued is accepted in the same step and
  recorded separately. Record: `dev/experiments/dc2_exogenous/README.md`.

### Development (dev-only, D-C2.2 freeze manifest re-issue)

- The D-C2.2 endogeneity size/power freeze manifest
  (`dev/experiments/dc2_size_power_d2/`) has been re-issued, additions only
  (owner-approved 2026-12-24, A0 precedent), so PR #24 can merge: it adds
  `src/quaidsscenario.src` at the PR #24 head blob (SHA-256 `6a4a9de7…`).
  The 42 original entries and digests are unchanged. The v1 manifest is
  kept as `FREEZE_MANIFEST.v1.json` (`0017b9c0…d89219`); the new digest is
  `7d6ffde6…a089`. The new tool `dc2_reissue_manifest.py` checks and
  verifies it. No protocol, seed, gate or design change; the study run
  branches from the freeze commit (G-COMPAT), so it is unaffected.
- `dc2_reissue_manifest.py` now pins the approved addition by its git blob
  id (`d28b383`) and LF SHA-256 (`6a4a9de7…`) instead of reading it from
  PR #24 head `5f04e44`, which is unreachable from `master` after the squash
  merge `c81dc7d`, so `check` and `verify` failed on a fresh clone. Manifest,
  sidecar and digest unchanged.

## 0.6.1 - 2026-12-23

**For users.** Robust and cluster-robust standard errors were about
`sqrt(nobs)` too large in 0.6.0 and earlier; they are fixed. Upgrade: no
code change; rerun any robust-SE results.

Patch release. Fixes a shipped bug in the robust and cluster-robust
standard errors. No public API or struct change; only the numbers in
robust/cluster-robust output change. Classical (non-robust) output,
bootstrap SE and replicate-weight SE are unchanged.

### Fixed

- **Robust and cluster-robust standard errors in 0.6.0 and earlier were
  about `sqrt(T)` too large** (`T` = number of observations), so every
  robust or cluster-robust test was far too conservative: Wald
  statistics were about `T` times too small and p-values near 1.
  `quaidsRobustFit()` divided both the bread (`gg = X'X/T`) and the meat
  by `T`, which gives `T*Var(b)`, and reported it as `Var(b)`. Example:
  at `T = 1000` the shipped robust SE were about 32 times the correct
  values. The bug has been present since robust SE were added
  (Milestone 20).
  - **Who is affected**: anyone who used `quaidsRobustFit()` (`rOut.se`,
    `rOut.v`), `quaidsRobustCovariance()`, `printQuaidsRobust()`, the
    `seRobust` column of `quaidsRobustBootstrapFit()`, or the workflow
    `robust*` fields of `quaidsWorkflowFit()`, `quaidsWorkflowScenarioFit()`
    and `quaidsSurveyWorkflowFit()` (`robustSE`, `robustV`, `robustBestV`,
    `sharesRobustSE`/`V`, `incomeElasRobustSE`, `priceElasRobustSE`,
    `compPriceElasRobustSE`, `seCVRobust`, `seEVRobust`), including any
    shares, elasticity or welfare SE computed from
    `quaidsRobustCovariance()` output. Point estimates are not affected.
    Classical SE (`qOut.homogSE`, `symcSE`, `bestV` and everything built
    on them), bootstrap SE (`seBoot`, `quaidsRobustBootstrapCovariance()`)
    and replicate-weight SE (`quaidsReplicateWeightFit()`) are not
    affected.
  - **What to rerun**: any analysis that reports or tests with the
    robust or cluster-robust SE listed above. Conclusions of the form
    "not significant under robust SE" from 0.6.0 or earlier should be
    rechecked.
  - The robust test in `tests/quaids_robust_test.e` re-typed the same
    formula, so it did not catch this, and the documentation described
    the resulting "10-100x larger than classical SE" gap as an expected
    property of the simplified bread. That claim is withdrawn.
- `quaidsRobustFit()` now builds the meat from the residual that was
  actually estimated. Three smaller defects are fixed with it:
  - the fitted shares now include the control-function term `u*rho`
    (before, the IV residual effect stayed in the residual, inflating the
    meat when total expenditure is endogenous);
  - LA-AIDS (`aCtl.maxiter = 1`) now deflates by the Stone index used in
    estimation (and uses plain `lx^2` for the quadratic term), not the
    translog `a(p)`;
  - with `aCtl.homogenous = 0` the price regressors are now the absolute
    log prices, so `rOut.v` is in the same basis as `rOut.b` and
    `qOut.bestB`. Before, the last gamma row's variance belonged to
    `sum_j gamma_ij`, not to `gamma_in`, and `quaidsRobustCovariance()`
    passed it through unchanged.
- The HC1/CR1 small-sample factor now uses the per-equation regressor
  count `k` (`T/(T-k)`; `(G/(G-1))((T-1)/(T-k))` for clusters), the
  convention of R `sandwich` (HC1) and Stata `regress`/`suest`, instead of
  `n1*k`. In small samples the old factor inflated SE further (Blanciforti86, `T = 32`:
  by a factor of 2.5), so users with small `T`, or with few clusters and
  many regressors, see a change beyond `sqrt(T)`. Samples with
  `T <= n1*k`, which 0.6.0 rejected with "not enough observations",
  now run.

### Tests

- `tests/quaids_robust_test.e` replaces the self-referential hand check
  with an external reference: on the published Blanciforti86 data
  (LA-AIDS and QUAIDS, `aCtl.maxiter = 1`, `aCtl.homogenous = 0`, IV
  control function), HC1 and CR1 SE match R `sandwich::vcovHC` and
  `sandwich::vcovCL` (type `"HC1"`) per equation to `1e-7` relative.
  The R script is `tests/fixtures/published/generate_r_robust_reference.R`.
  It also checks that robust and classical SE agree on a homoskedastic
  fixture (the old code gave a ratio of about 32). Against the 0.6.0
  source these checks fail.

### Documentation

- `quaidsRobustFit`, `quaidsRobustBootstrapFit`,
  `quaidsRobustBootstrapCovariance` reference pages, `USAGE_GUIDE.md`,
  `METHODOLOGY_NOTES.md`, `TROUBLESHOOTING_GUIDE.md`,
  `FEATURE_SUPPORT_MATRIX.md` and `examples/08_robust_standard_errors.e`
  now describe the corrected scale, state the 0.6.0 bug, and drop the
  claim that robust SE are expected to be much larger than classical SE.
- Added the strategic roadmap `dev/ROADMAP.md`: goal and support tiers with
  a definition of production-ready per model (LA-AIDS, iterated
  AIDS/QUAIDS, TVP-AIDS), six workstreams (convergence correctness,
  diagnostics after PR-202, TVP-AIDS, modelling expansions, production
  evidence, release and maintenance) with staged gates, a recommended
  sequence for 0.7.0-0.9.0, and the owner decisions of 2026-12-23 plus the
  ones still open.
- Added its input, the modelling expansions research report
  `dev/research/MODELLING_EXPANSIONS_RESEARCH.md` (2026-12-23).
- `PROJECT_STATUS.md` now names 0.6.0 as the shipped release and points to
  the roadmap.
- Added the roadmap stage D-C2.1 design `dev/EXOGENOUS_EXPENDITURE_MODE_DESIGN.md`
  (design only, no code): an opt-in exogenous-expenditure mode next to the
  IV default, a system control-function endogeneity test, weak-instrument
  reporting, validation plan and owner questions. Planned for 0.7.0.

### Development evidence (dev-only)

- Merged the boundary-aware TVP-AIDS `Q` inference track (phases B0-B3,
  branch `ec78/tvp-boundary-inference-b0`, tip `62a24e7`) into
  `dev/experiments/tvp_boundary_inference_*` as dev-only evidence (roadmap
  stage T0, owner decision O2). Dev-only, no public inference claim: no
  inference, size or coverage claim, and no `src/`, docs, public API or
  example change.

### Development (dev-only, not shipped)

- Roadmap stage A0 (owner decision O1): the private AIDS direct-LM
  symmetry freeze manifest has been re-issued. It accepts the
  additions-only changes to `src/quaids.sdf` and
  `tests/quaidsfixtures.src` made after the freeze; the other 23 entries
  are unchanged. The original manifest is kept as
  `SYM_FREEZE_MANIFEST.v1.json`. The new tool
  `dev/prototypes/aids_direct_lm/sym_reissue_manifest.py` checks and
  verifies the re-issue. Details are in `dev/AIDS_DIRECT_LM_DESIGN.md`
  section 14.
- Roadmap stage E1: DGP catalogue for demand-system evidence.
  `dev/DGP_CATALOGUE.md` documents 24 designs (D01-D24) varying the number
  of goods, sample size, price variation, instrument strength (one and three
  instruments), endogeneity (stated as correlations), heteroskedastic and
  clustered errors, curvature (interior, near boundary, violated), a
  near-zero share, and two misspecifications (strong QUAIDS truth fitted by
  AIDS, omitted demographics) with their pseudo-true values. For each design
  it gives true parameters, true reference elasticities, guaranteed share
  bounds, intended uses (A1, D-C1, D-C2, E4, with scope limits) and expected
  difficulty. Generator in the new test-only file `tests/quaidsdgp.src`
  (seed-deterministic, isolated from the global RNG stream);
  `tests/quaidsfixtures.src` is unchanged. Calibration script
  `dev/dgp_catalogue_calibrate.e` regenerates every catalogue table. New
  test `tests/quaids_dgp_test.e` and guards `dgp_invalid_data.e`,
  `dgp_unknown_id.e`, `dgp_bad_spec.e`, registered in
  `tests/run_source_tests.ps1`. Revised after independent review (findings
  1-11). No estimator change, no evidence claim.

## 0.6.0 - 2026-12-23

**For users.** New: the solution-stability diagnostic for iterated AIDS and
QUAIDS (`quaidsStabilityDiagnostics`, cheap; `quaidsStabilityMultiStart`,
opt-in), echoed by the workflow helpers in `wfOut.stabilityStatus`/
`stabilityLabel`. It failed its held-out false-alarm gate for QUAIDS, so
iterated AIDS and QUAIDS stay Experimental. Upgrade: no code change needed.

PR-202 stage D5, the held-out evaluation on seeds
31-200 and 6001-6200 under the frozen protocol
`dev/PR202_STABILITY_D2_PROTOCOL.md`, is complete and its independent review
is on record. The binding false-alarm gate G2 failed for QUAIDS, so under
the protocol's fail rule iterated AIDS and QUAIDS stay **Experimental** and
the stability diagnostic may ship only with that failure stated. The public
docs now state it (see "Documentation" below). There is no production
claim for the stability diagnostic or for iterated AIDS/QUAIDS.
PR-202 is closed as is: the result is published, iterated AIDS and QUAIDS
stay Experimental, and no protocol revision is planned.

### Added

- `quaidsStabilityDiagnostics()` and `quaidsStabilityDiagOut` (PR-202): a
  cheap, struct-only check of one `quaidsFit()` result for visible signs
  that an iterated AIDS/QUAIDS fit should not be trusted (not converged or
  at the iteration cap, invalid coefficients or symmetry block, invalid
  criterion, and for QUAIDS a slow iteration tail or a high iteration
  fraction). `NO-CAUTION` is not evidence of correctness: stability is not
  established by this tier, and on the development seeds it detected none
  of the structurally wrong AIDS fits.
- `quaidsStabilityMultiStart()` and `quaidsStabilityMultiStartOut`
  (PR-202): an opt-in tier that refits the caller's configuration, runs 8
  fixed fixed-point restarts and a private direct-LM criterion probe (a
  reference criterion only, never returned as an estimate), and reports
  `DOMINATED`, `MULTIPLE-SOLUTIONS`, `PROBE-FAILED`, `CAUTION` or
  `START-STABLE-OBSERVED` with an always-0/1 `startStable`. Frozen
  constants: `critTol = 0.12`, `coefTol = 0.05`, `shareTol = 1e-3`,
  `minValid = 2`. Development-seed evidence only (seeds 1-30, one
  synthetic DGP family, N = 5, T = 3000): all 6 structurally wrong
  converged fits flagged, 1 of 3 u-row-only wrong fits flagged, 0 of 19
  clean correct fits flagged. These are calibration results, not
  detection rates. The held-out evaluation (D5) failed the false-alarm
  gate G2 for QUAIDS (13/95 = 13.7%, above the 10% ceiling); see below.
  `startStable = 1` means only that no instability was observed on the
  fixed grid. It is not proof of correctness, uniqueness or global
  optimality. Known limitation: fits wrong only in the nuisance `u` row are
  usually not flagged.
- `quaidsWorkflowOut.stabilityStatus`, `stabilityLabel` and
  `stabilityEstablished` (owner decision Q4: additive fields only).
  `quaidsWorkflowFit()`, `quaidsWorkflowScenarioFit()` and
  `quaidsSurveyWorkflowFit()` now run the cheap tier on their core fit and
  echo its status and label (`NOT-ITERATED` for LA-AIDS).
  `stabilityEstablished` is always `0` from these helpers, because the
  cheap tier never establishes stability; the multi-start tier stays
  opt-in and is not run by any workflow helper.
- Command-reference pages for both procedures, a usage-guide section,
  "what each flag proves" in `docs/FEATURE_SUPPORT_MATRIX.md`, a README
  tier note, `docs/public-api.json` entries, and installed-package checks
  of both procedures and the new workflow fields.

### Changed

- `scripts/verify_public_api.ps1` now accepts
  `public_structs.additional_sources`: a public struct may be defined in an
  installed source file other than `src/quaids.sdf`. The two stability
  structs are defined at the top of `src/quaidsstability.src`. Each such
  file must be in `package.json`'s `src` array.
- PR-202 D2 freeze manifest re-issued (owner-approved 2026-12-18): only
  the hash of `src/quaids.sdf` changed, for the three appended
  `quaidsWorkflowOut` fields. The protocol text, constants and every other
  frozen file are unchanged; this is not a protocol revision.

### Compatibility

- Additive relative to 0.5.0. `quaidsFit()`, `quaidsControl`,
  `quaidsOut`, `quaidsControlCreate()` defaults and every existing
  `quaidsWorkflowOut` field are unchanged; `postValid` still means
  exactly "the core fit converged". No new dependency.


### Changed (tooling)

- Release assurance (tooling only, no package API change):
  `tests/run_source_tests.ps1` now runs `scripts/verify_sslib_pin.ps1`
  with `-Strict` before the sslib-dependent TVP tests, failing immediately
  on a missing or drifted sslib install. `-Strict` also now fails when
  `sslib.pin.json` has no `verifiedFiles` entries instead of silently
  passing; without `-Strict` the check stays advisory (warning, exit 0).
- PR-202 stability summary in the release gate (design section 7.5;
  tooling only, no package API change): `tests/quaids_convergence_sweep.e`
  now also runs `quaidsStabilityDiagnostics()` and
  `quaidsStabilityMultiStart()` on every sweep fit and prints a
  per-model `STABILITY:` block (status counts per tier, `startStable`
  counts overall and per sweep bucket). `scripts/run_release_gate.ps1`
  item 9 parses it into the release record's
  `convergenceSweep.stabilitySummary` and prints it. Captured, never
  gated, like the rest of the sweep; `-SkipConvergenceSweep` still skips
  it. The sweep's buckets and `SUMMARY` lines are unchanged. Adds about
  15 minutes to the gate.

### Documentation

- PR-202 D5 public-docs update (review finding F9, no package API change):
  `README.md`, `docs/FEATURE_SUPPORT_MATRIX.md`, `docs/USAGE_GUIDE.md`,
  `docs/COMMAND_REFERENCE.md` and the `quaidsStabilityMultiStart`,
  `quaidsStabilityDiagnostics` and `quaidsWorkflowFit` command pages no
  longer say held-out validation is pending. They state the D5 result as
  the protocol's fail rule requires: G2 false alarm FAILED for QUAIDS
  (13/95 = 13.7%, CP95 7.5-22.3%, above the 10% ceiling); AIDS passed
  (2/159 = 1.3%); every known-wrong structural case detected (AIDS 27/27,
  QUAIDS 51/51); u-row-only wrong fits 0/57 detected (known limitation);
  the cheap tier alone does not detect wrong fits. Iterated AIDS and
  QUAIDS stay Experimental, with no production claim, and the gate is not
  reinterpreted. Each page links the D5 `RESULTS.md`. The docs also record
  that PR-202 is closed as is: no protocol revision is planned.
- PR-202 design draft (maintainer note, no package API change): added
  `dev/PR202_STABILITY_DIAGNOSTIC_DESIGN.md`, the D0 design for a
  solution-stability diagnostic for iterated AIDS/QUAIDS. Not approved
  and not implemented.
- PR-202 D2 protocol draft (maintainer note, no package API change):
  added `dev/PR202_STABILITY_D2_PROTOCOL.md` (frozen API semantics,
  starts, critTol = 0.12, labels, gates G1-G6, held-out seed sets, stop
  rules, D5 independent review) and its SHA-256 freeze manifest under
  `dev/experiments/pr202_stability_d2/`; recorded the owner's D1 decisions
  in the design's §12.0a. Owner-approved and frozen 2026-12-18.
- D5 evidence records (no package API change): recorded the D5 protocol
  time-cap unit correction as an explicit amendment, added payload
  provenance, and pinned the D5 payload to LF so its recorded hash
  matches on Windows checkouts. Reworded "bounded" for the multi-start
  diagnostic to name its real caps. Relabelled the internal pubtable
  milestone heading so it no longer collides with public 0.5.0.
- PR-202 D5 evidence records (no package API change): added the held-out
  evaluation under `dev/experiments/pr202_stability_d5/` (`RESULTS.md`,
  raw per-seed outputs, analysis, SHA-256 manifest, independent review
  with author responses). G2 false alarm **FAILS for QUAIDS**: 13/95 =
  13.7% (CP95 7.5-22.3%) of correctly converged fits flagged, against the
  10% ceiling; AIDS passes at 2/159 = 1.3% (CP95 0.2-4.5%). Fits wrong
  only in the u row (UO, known limitation, not gated) were never flagged:
  0/57. G1 detection, G3 non-convergence, G4 determinism and G5
  compatibility pass.

### Maintainer notes (no user-facing change)

- Private symmetric point-estimate MVP wrapper for the experimental AIDS
  direct-LM prototype: `_quaidsSymMvpFit()` in
  `dev/prototypes/aids_direct_lm/quaidsdirectmvp.src` (owner decisions
  D1-D6 in `dev/AIDS_DIRECT_LM_DESIGN.md` section 12; implementation in
  section 14). It runs the frozen in-objective symmetry procedure
  unchanged and returns its own private struct with the symmetric
  estimates, the homogeneity-only endpoint and selection diagnostics;
  it refuses weights, `homogenous = 0`, a user `b0` and QUAIDS. Point
  estimates only. It is outside `src/`, not in any release artifact, and
  has no public API or documentation; the package version is unchanged.
  `tests/run_source_tests.ps1` now also runs its test
  (`quaidsdirectmvp_test.e`, which reproduces stored study results
  exactly) and four refusal guards.
- PR-202 stage D3, solution-stability diagnostic implementation (documented
  as public API by D4 in this release; D4 did the docs, `docs/public-api.json`,
  workflow integration and the version bump): new
  `src/quaidsstability.src` (in `package.json`'s `src` array after
  `quaids.src`) with `quaidsStabilityDiagnostics()` (cheap, struct-only)
  and `quaidsStabilityMultiStart()` (8 fixed restarts plus a private
  direct-LM criterion probe, a reference criterion only) and their result
  structs, exactly as frozen in `dev/PR202_STABILITY_D2_PROTOCOL.md`.
  `quaidsFit()`, `quaidsControl`, `quaidsOut` and `src/quaids.sdf` are
  unchanged. New `tests/quaids_stability_test.e`, six
  `guard_error_cases/stability_*.e` guards, an installed-package check in
  `tests/package_public_api_core_only.e`, and a dev-only exact-equivalence
  test plus dev-seed evidence under `dev/experiments/pr202_stability_d3/`.
  No held-out seed was run.

## 0.5.0 - 2026-10-23

**For users.** New: two TVP-AIDS fit checks, `quaidsTVPDiagnostics()`
(cheap, no refit) and `quaidsTVPMultiStartDiagnostics()` (opt-in, about
three full fits; set finite `tvpCtl.maxIters`/`maxTime`). Both need the
optional `sslib` TVP module. Neither proves a global optimum. Upgrade: no
code change needed.

### Added

- `quaidsTVPDiagnostics()` and `quaidsTVPDiagOut`: a cheap, no-refit
  post-estimation check for optimizer success, usable fitted/starting `Q`,
  and start-relative `Q` scale collapse.
- `quaidsTVPMultiStartDiagnostics()` and `quaidsTVPMultiStartOut`: an opt-in
  three-fit diagnostic over the fixed `0.1x`, `1x`, and `10x` `q0` grid. Each
  fit is capped only by `tvpCtl.maxIters`/`maxTime`, so set finite caps. It compares common-scale fixed-`Q` filter likelihoods at tolerance
  `1e-6*nobs` and reports start-relative scale caution independently.
- Public command-reference pages, usage guidance, example-14 coverage, API
  inventory entries, and installed optional-TVP smoke coverage for both
  diagnostics.

### Changed

- Example 14 now runs the cheap diagnostic after its primary TVP fit. The
  three-fit diagnostic remains opt-in and is not part of routine example
  smoke because it can cost roughly three complete MLE fits.

### Compatibility

- Additive relative to 0.4.0. Existing procedures, structures, estimation
  behavior, the optional TVP include chain, and core package dependencies are
  unchanged. The diagnostics require the existing optional `sslib` TVP module.
- Neither diagnostic proves global optimality, identifies a statistical
  boundary, supplies `Q` inference, or requires fitted `Q` vectors to agree.

## 0.4.0 - 2026-10-19

**For users.** New: `tvpCtl.maxIters` and `tvpCtl.maxTime` cap the
`quaidsTVPFit()` likelihood step; an exhausted cap returns with
`tvOut.mleRetcode /= 0`. TVP-AIDS is now Supported within a narrow scope:
diagonal `H`, finite caps, and a `tvOut.mleRetcode == 0` check on every
fit, with no standard-error claim and no IV treatment of expenditure. Upgrade:
no code change needed; the defaults give the same results as 0.3.0.

### Added

- `quaidsTVPControl.maxIters` and `quaidsTVPControl.maxTime` (TVP-AIDS
  promotion P3): caps on the CMLMT iterations and wall-clock minutes of
  `quaidsTVPFit()`'s `Q` maximum-likelihood step, written into the CMLMT
  control `ssFitTVP()` uses. With the pinned `sslib` v2.1.2, `ssFitTVP()`
  runs **one** CMLMT pass, so the caps bound the whole MLE, plus up to
  one iteration of overrun (`maxTime` is checked once per iteration).
  Defaults (`1e5`, `1e8`) are CMLMT's own, so existing calls give
  identical results. An exhausted cap returns normally with
  `tvOut.mleRetcode /= 0` (`2` iterations, `11` time). Invalid caps
  (non-scalar, zero, negative, fractional `maxIters`, missing, NaN or
  infinite) stop the call with a clear `quaidsTVPFit:
  tvpCtl.maxIters/maxTime ...` error before estimation; a struct
  declared without `quaidsTVPControlCreate()` (empty fields) uses the
  defaults.
- `examples/14_tvp_aids_estimation.e` sets explicit, practical caps
  (`maxIters = 500`, `maxTime = 5` minutes) and explains them. This
  example now needs the 0.4.0 package installed, because the cap fields
  do not exist in 0.3.0.

### Changed

- **TVP-AIDS support tier: Experimental -> Supported (scoped)**
  (TVP-AIDS promotion P8). The full local release gate passed in one
  session on the pinned `sslib` v2.1.1 baseline. That run included
  `verify_sslib_pin.ps1 -Strict`, the source suite with every TVP test
  and guard, all examples including 14, the build, install and
  installed-package tests, and `run_release_gate.ps1` reporting GO. The
  supported scope is exactly:
  - a fixed, **diagonal** `H`;
  - finite `tvpCtl.maxIters`/`tvpCtl.maxTime`;
  - a mandatory `tvOut.mleRetcode == 0` check on every fit.

  It carries no convergence guarantee, no standard-error claim and no
  IV/endogeneity treatment of total expenditure. A non-diagonal `H` is
  validated for the fixed-`Q` log-likelihood only and stays outside the
  supported estimation scope. The README, `docs/FEATURE_SUPPORT_MATRIX.md`
  (new TVP row) and the `quaidsTVPFit`/`quaidsTVPControlCreate` pages
  state this scope. No code, API or version change.
- Final `sslib` baseline pinned to release tag **v2.1.2**
  (`a32885be37544c41e6379ffda1505f19b66855cb`, GAUSS 26.1.4+) on
  2026-10-19. The shared installation was rebuilt from the immutable tag
  after a full 263-file hash-verified backup of v2.1.1. All nine library
  source files are byte-identical between v2.1.1 and v2.1.2; the patch
  updates documentation, examples and package metadata. The full local
  adoption release gate reported GO on 2026-10-19, including the complete
  source/guard suite, artifact and installed-package verification, and
  all 15 examples. v2.1.0
  (`7d0e042`) had been pinned first, as the first release with the exact
  diffuse filter's diffuse-phase termination fix. v2.1.1 adds two
  changes that `quaidsTVPFit()` depends on and v2.1.2 retains unchanged:
  - The exact diffuse filter no longer takes a spurious diffuse update
    with a **non-diagonal `H`** (found by P5, below). With a correlated
    `H`, log-likelihoods, `Q` estimates and state paths can differ from
    v2.1.0. Diagonal-`H` results on this package's fixtures are
    bit-identical.
  - `ssFitTVP()` converts the covariance of the positivity-transformed
    `Q` by the delta method instead of a second, untransformed CMLMT
    pass. That is why one CMLMT pass is run, and `mleRetcode` is that
    pass's code. Example 14 no longer prints the `function evaluated as
    complex` and "covariance failed to invert" warnings seen on v2.1.0.
    The `Q` covariance is not part of `quaidsTVPOut`.

  `sslib.pin.json` records `pinnedTag`/`pinnedVersion`, and its
  `verifiedFiles` hash every source file of the pinned commit plus
  `package.json`. `scripts/verify_sslib_pin.ps1` checks the installed
  `package.json` version against `pinnedVersion` as well as the hashes,
  and flags any installed `src/*.src`/`*.sdf` file the pin does not
  list. `scripts/sync_sslib.ps1` keeps both fields current on a repin.
  The generated `lib/sslib.lcg` catalog is deliberately not hashed,
  because its byte-for-byte determinism has not been established.
- `tests/quaidstvpfit_test.e` now runs on a deterministic, correctly
  specified raw-input TVP-AIDS DGP (`_quaidsTVPRawSyntheticDGP` in
  `tests/quaidsfixtures.src`; all shares strictly inside (0,1)) instead
  of random shares. The old fixture never converged and could run for
  hours. The test now asserts convergence, a per-fit wall-clock budget,
  that finite caps leave a converged fit unchanged, and the
  iteration/time cap return codes: 30 checks in about 6 seconds.
- TVP-AIDS promotion P5: new `tests/quaidstvp_loglik_xcheck_test.e`, an
  independent fixed-`Q` log-likelihood cross-check against statsmodels'
  exact diffuse Kalman filter. It runs on a committed deterministic
  fixture (`tests/fixtures/tvp_loglik/`: the P4 DGP, 120 periods,
  `n1 = 2`, `k_states = 7`) and is registered in `run_source_tests.ps1`'s
  sslib group. 12 checks.
  - All three cases agree with statsmodels 0.15.0 over the full sample,
    within the documented 1e-9 absolute tolerance: two **diagonal `H`**
    cases (at most 4.0e-13 per period, 6.3e-13 on a total) and one
    **non-diagonal `H`** case (674.2112678504466 in both, at most
    1.7e-13 per period).
  - On sslib v2.1.0 the non-diagonal case took a spurious diffuse update
    at period 4 (+13.82 on the total; hand-verified in
    `tests/fixtures/tvp_loglik/sslib_nondiag_h_repro.py`). v2.1.1 fixes
    it, and the case is now a counted full-sample check. The committed
    reference and the tolerance did not change.
  - A wiring check confirms that sslib's `_tvpLFNImpl()`, run with
    `transformed = 0`, equals the filter path exactly. Both sides call
    the same sslib filter, so this is not an independent numerical check,
    and it does not exercise the transformed, maximizing objective.
  - Python (numpy, statsmodels) is needed only to regenerate the
    committed reference, never by package users or at test time.
- TVP-AIDS promotion P6: the `n1` scale remarks in the README support-tier
  row, `docs/command-reference/quaidsTVPFit.md` and example 14's comments
  state only measured behaviour. The bounded re-measurement
  (`dev/experiments/tvp_p6_scale/`, sslib v2.1.1, example 14's data and
  setup, caps 500 iterations / 5 min, outer 900 s timeout, never hit)
  found:
  - `n1=4` converges (`mleRetcode = 0`) in 93 iterations, about 3.5-3.9
    min, with byte-identical output in all 5 runs;
  - `n1=3` stops at the time cap (`mleRetcode = 11`) with a
    timing-dependent endpoint, or at an iteration cap (`mleRetcode = 2`)
    deterministically.

  The earlier "pathologically slow above `n1=2`-`3`" claim is withdrawn.
  It was measured unbounded, on sslib before v2.1.0.
- `tests/run_source_tests.ps1` has a per-test timeout
  (`-TestTimeoutSeconds`, default 1800, `0` disables). A test still
  running at the limit has its `tgauss` process tree killed and is
  reported as FAIL, so one hung GAUSS job can no longer stall the suite.
  Nine new guard cases (`tvpfit_*_maxiters.e`/`tvpfit_*_maxtime.e`)
  cover the invalid-cap errors, including missing and NaN values.
- The same per-job timeout now also covers `tests/run_examples_smoke.ps1`
  (`-TestTimeoutSeconds`, plus `-ExamplesDir`/`-ExampleList` overrides)
  and the installed-package API tests in
  `scripts/run_release_verification.ps1`. `run_release_verification.ps1`
  and `run_release_gate.ps1` accept `-TestTimeoutSeconds` and pass it to
  every stage that runs GAUSS. The installed-package test runner also
  switched from sequential `ReadToEnd()` calls to the async stream drain
  the other runners use.
- New `tests/verify_runner_timeouts.ps1`: a negative control that runs
  each runner's committed `Invoke-GaussBatch` against a scratch GAUSS
  job that hangs on a grandchild process. It checks that the job is
  killed with its whole process tree and reported as a failure, that
  quick jobs are unaffected, and that the release scripts pass the
  timeout through. It takes about 4 minutes.
- All three runners' `Invoke-GaussBatch` no longer make an unbounded
  `WaitForExit()` call while a timeout is active. A process outside the
  killed tree (for example an orphaned grandchild) that inherited the
  stdout/stderr pipes could otherwise keep the runner waiting
  indefinitely, even after a timeout kill. The stream drain is now
  bounded to 30 s after exit. If the streams are still open then, the
  readers are detached, the output already received is kept, and a
  `NOTE:` line is added. `-TestTimeoutSeconds 0` keeps the old
  unbounded wait. `verify_runner_timeouts.ps1` covers this case for
  both a timed-out job and a normally exiting one.

### Maintainer notes (no user-facing change)

- Private, experimental AIDS direct Levenberg-Marquardt prototype added
  under `dev/prototypes/aids_direct_lm/` (design and accepted scope:
  `dev/AIDS_DIRECT_LM_DESIGN.md`). It is not part of the package: it is
  outside `src/`, not loaded by `library quaids;`, not included in
  release artifacts, and has no public API or documentation. No shipped
  procedure, default or output changed, and the package version is
  unchanged.
- `tests/run_source_tests.ps1` no longer hard-references the unshipped
  `dev/prototypes/aids_direct_lm/` files: when that directory is absent
  outside a git checkout (an extracted release artifact) it prints an
  explicit `SKIP` line for the prototype's two tests and five guard
  cases instead of failing; in a git checkout the directory is still
  required and its absence fails the run.
- `scripts/sync_sslib.ps1` failed under Windows PowerShell 5.1 before
  doing anything ("Cannot bind argument to parameter 'Path' because it is
  an empty string"). Its `[Parameter(Mandatory)]` attribute makes it an
  advanced script, and 5.1 leaves `$PSScriptRoot` empty while binding an
  advanced script's param defaults. `$RepoRoot` is now resolved in the
  script body.
- The release gate's install step can fail to wipe
  `C:\gauss26\pkgs\quaids` ("being used by another process") and then
  extracts over the old directory. In the P8 gate run, a content diff
  found the installed copy identical to the artifact (210/210 files, plus
  the generated `lib/quaids.lcg`).
## 0.3.0 - 2026-09-17

**For users.** New: `quaidsTVPFit()`, `printQuaidsTVP()` and
`quaidsTVPControlCreate()` estimate a time-varying-parameter AIDS model by
Kalman filter, and `quaidsTVPStateToFullB()`/`quaidsTVPElasFit()` recover
coefficients and elasticities. They are an optional module that needs the
separately installed `sslib` package; core estimation does not. Upgrade: no
code change needed.

### Added

- `quaidsTVPFit()`/`printQuaidsTVP()`/`quaidsTVPControlCreate()`
  (`src/quaidstvpfit.src`) -- TVP-AIDS initiative, Stage 6: the
  consolidated public entry point for genuine time-varying-parameter
  (Kalman-filter-based) AIDS estimation, publishing Stages 1-5's
  already-validated private machinery (reduced homogeneity/symmetry-
  respecting state-vector construction, the diffuse Kalman filter,
  MLE-fitted state innovation covariance `Q` against a caller-fixed
  observation covariance `H`, the RTS smoother, state-to-coefficients
  recovery) as one clean `Fit()`-style call. Adds no new estimation math
  of its own -- pure orchestration over already-tested pieces. New
  structs `quaidsTVPControl`/`quaidsTVPOut`.
- `quaidsTVPStateToFullB()` (`src/quaidstvp.src`) and `quaidsTVPElasFit()`
  (`src/quaidstvpelas.src`) promoted from private (`_`-prefixed) to public
  API -- same procs, same behavior, TVP-AIDS Stages 1/5's own recovery and
  elasticity logic respectively.
- New third `optional_modules` entry (`"tvp"`) in `docs/public-api.json`,
  alongside the existing `pubtable_adapter`/`curvature` entries -- the
  TVP-AIDS public surface requires the separately-installed `sslib`
  (`gauss-state-space`) package, the same "optional adapter, not a core
  dependency" pattern already used for `optmt`/`pubtable`. All six
  TVP-AIDS `.src` files stay out of `package.json`'s `src` array
  permanently, by design (see `CLAUDE.md`'s "Optional modules" section).
- `sslib.pin.json` plus `scripts/sync_sslib.ps1`/
  `scripts/verify_sslib_pin.ps1` -- a real, automated commit-pinning
  mechanism for the `sslib` dependency, replacing the ad hoc
  `git archive`-by-hand process used every TVP-AIDS stage so far. The
  `sslib` install had already drifted past its documented pin twice this
  initiative, each time silently breaking previously-passing tests;
  `verify_sslib_pin.ps1` now warns up front instead.
- `examples/14_tvp_aids_estimation.e` -- full runnable example.
- `scripts/verify_public_api.ps1`'s `optional_modules` handling now
  supports a module's public API spanning multiple source files (`source`
  as an array, not just a single string) -- needed because the TVP-AIDS
  optional module's public procs are spread across six files, unlike
  `curvature`/`pubtable_adapter`'s one file each.

## 0.2.0 - 2026-09-11

**For users.** New: `quaidsTrendFit()`/`printQuaidsTrend()`, a quick
LA-AIDS check for a linear time trend in the demand coefficients (one Wald
test of the whole trend block). It needs homogeneity imposed and uses
simplified standard errors. Upgrade: no code change needed.

### Added

- `quaidsTrendFit()`/`printQuaidsTrend()` (`src/quaidstrend.src`) --
  TVP-AIDS initiative, Stage 0: a cheap, one-shot LA-AIDS/Stone-index
  screening diagnostic for whether a demand system's coefficients show a
  linear trend over time, ahead of the much larger Kalman-filter-based
  genuine time-varying-parameter estimator (`quaidsTVPFit()`, planned,
  not yet implemented -- see the project's TVP design report). Widens
  the shared GLS design matrix with trend-interacted price/expenditure
  regressors and returns a joint Wald test of whether the whole trend
  block is zero, plus the individual trend-slope coefficients and SEs
  for inspection. Requires `aCtl.homogenous == 1` -- the exact (to
  floating-point precision) adding-up/homogeneity guarantee on both the
  level and trend-slope coefficient blocks falls directly out of the
  same shared-design-matrix GLS mechanism every AIDS estimate in this
  library already relies on, verified directly against both a
  no-true-trend and a genuine-trend synthetic fixture, not just asserted.
  Uses a simplified covariance (no generated-regressor correction for the
  IV first stage's own sampling variability), the same class of
  documented simplification `quaidsRobustFit()`/`quaidsZeroFit()` already
  ship. New struct `quaidsTrendOut`.

### Changed

- Repo hygiene: moved the maintainer-only planning documents
  `GOLD_STANDARD_TODO.md` and `PUBLIC_RELEASE_ROADMAP.md` into a new
  `dev/` directory, separating them from the shipped/customer-facing
  repo root. `CLAUDE.md` stays at the repo root (Claude Code auto-loads
  it from there).

## 0.1.0 - 2026-09-10

**For users.** The first public release and the first with a
compatibility promise. Start from the README Quick Start and
`docs/USAGE_GUIDE.md`; model support tiers are in
`docs/FEATURE_SUPPORT_MATRIX.md`. Set homogeneity with
`quaidsSetHomogeneity()`.

First public alpha, completing every phase of `PUBLIC_RELEASE_ROADMAP.md`
(PR-001 through PR-601, with PR-202 explicitly deferred and PR-203 handled
as a documentation-only fix -- see the roadmap's own First Public Alpha
Exit Criteria and each PR's status note for the full detail): the public
API contract, a reproducible `optmt`-free installation, an honest
numerical-reliability posture, corrected and reorganized documentation,
a complete customer implementation path (recommended workflow, a
real-data example, data-preparation and troubleshooting guides,
location-independent smoke-tested examples), support/contributor
guidance, and a single automated release gate. Everything below this
point, including internal-milestone-numbered work that predates the
public-release effort, ships as part of `0.1.0` since this is the first
version with any public compatibility promise at all.

### Public release contract

- Synchronized the version (`0.1.0`) across `package.json`, `CITATION.cff`,
  `docs/public-api.json`, and this changelog entry's own heading, and
  added `scripts/verify_public_api.ps1` -- an automated check, run as
  part of `tests/run_source_tests.ps1` (and therefore CI) -- that fails
  if those versions ever drift apart.
- Documented the GAUSS/operating-system support matrix (README
  Requirements table) and the `0.x` compatibility policy (README
  Compatibility Policy section): patch releases stay backward compatible,
  minor `0.x` releases may contain documented breaking changes, and
  nothing deprecated is removed before `1.0.0`.
- Added `quaidsSetHomogeneity()`/`quaidsGetHomogeneity()` as the correctly
  spelled control setter/getter for the historical, misspelled
  `aCtl.homogenous` field (kept, unavoidably, since GAUSS struct fields
  cannot be renamed without breaking source compatibility). Returned
  `quaidsOut`, `quaidsZeroOut`, and `quaidsWorkflowOut` structs now also
  expose a correctly spelled `homogeneous` field alongside the deprecated
  `homogenous` alias (both populated with the same value).
- Classified `quaidsElas_()` as a deprecated compatibility procedure in
  favor of `quaidsElasFit()`; its implementation moved to a private
  `_quaidsElas()` helper with `quaidsElas_()` now a thin wrapper around
  it, confirmed byte-identical to the pre-rename behavior.
- Added `docs/public-api.json`, a machine-readable inventory of supported
  procedures, deprecated/compatibility procedures, and public structs,
  reconciled against `src/` and `docs/COMMAND_REFERENCE.md` by
  `scripts/verify_public_api.ps1`. Added `docs/command-reference/`
  pages for `quaidsSetHomogeneity`, `quaidsGetHomogeneity`, and
  `quaidsElas_`, and a new "Compatibility (Deprecated)" section in
  `docs/COMMAND_REFERENCE.md`.
- Added `tests/quaids_compatibility_test.e` (15 checks) and
  `tests/guard_error_cases/quaids_set_homogeneity_invalid.e`, exercising
  the setter/getter, both structs' dual homogeneity fields, and
  `quaidsElas_()`'s continued exact equivalence to `quaidsElasFit()`; both
  run as part of `tests/run_source_tests.ps1`. Also extended
  `tests/package_public_api.e` to exercise the same compatibility surface
  against the real installed package, not just the source tree.
- Corrected `docs/command-reference/quaidsControlCreate.md`'s `aCtl.b0`
  description for `quaidsZeroFit()`: the required warm-start shape/basis
  is `zOut.bRaw`, not `zOut.b` (matching Milestone 30's own fix to the
  code and every other doc page -- this one page had been missed).

### Changed (breaking)

- **`quaidsCurvatureFit()`/`printQuaidsCurvature()`/
  `quaidsCurvatureBootstrapFit()`/`printQuaidsCurvatureBootstrap()`/
  `quaidsCurvatureBootstrapCI()` are no longer loaded by `library
  quaids;` alone.** `src/quaidscurvature.src` has a hard compile-time
  dependency on `optmt`'s struct types, so keeping it in `package.json`'s
  `src` array forced `optmt` on every `quaids` user, including those who
  never touch curvature imposition -- confirmed as the only real barrier
  to `optmt`-free core installation (PR-101's acceptance evidence: "a
  clean machine without QUAIDS or optmt can install and run the core
  quick start"). `package.json`'s `deps` array is empty again as a
  result. `quaidscurvature.src` is now an opt-in adapter, physically
  shipped in the installed package (like the existing `pubtable`
  reporting adapter) but requiring an explicit `#include`:
  ```gauss
  library optmt, quaids;
  #include quaidscurvature.src
  ```
  Confirmed via a real end-to-end run (fit, impose curvature, bootstrap,
  percentile CI) that this pattern reproduces the exact previously-shipped
  behavior. Every curvature `docs/command-reference/*.md` page,
  `docs/USAGE_GUIDE.md`, `docs/FEATURE_SUPPORT_MATRIX.md`, `README.md`,
  and `examples/10_curvature_imposition.e` updated to the new setup.
  `docs/public-api.json` gained a generalized `optional_modules` array
  (schema v2) covering both the `pubtable` and `curvature` adapters, each
  reconciled against its own source file by `scripts/verify_public_api.ps1`.
- Added `tests/package_public_api_core_only.e`, a genuinely separate
  installed-package test file (not a refactor splitting the existing one)
  that loads only `library quaids;` -- `optmt` is never loaded or
  referenced anywhere in the file -- proving core independence directly,
  since `tests/package_public_api.e` itself still loads `library optmt,
  quaids;` for its own curvature block and so cannot demonstrate that
  independence on its own. Confirmed empirically, not assumed, that this
  needed to be a separate file: an earlier attempt to issue `library
  quaids;` alone, call `quaidsFit()` for real, and only later add a
  second `library optmt;` statement before an isolated curvature block
  broke compilation of `quaids.src`'s own cross-file references (`error
  G0025: Undefined symbol '_quaidsIVFirstStage'`/`'quaidsElas'`/
  `'quaidsSlutzky'`) -- a real, reproducible GAUSS quirk where a second
  `library` statement anywhere in a script disrupts an earlier
  `library`-loaded package's own cross-file symbol resolution, not
  something to work around by careful in-file ordering. Wired into
  `scripts/run_release_verification.ps1`'s installed-package gate as a
  second, separately-wrapped invocation -- found and fixed a related
  discovery along the way: GAUSS's `run` statement does not return to the
  calling script afterward (closer to `exec` than call/return), so a
  single wrapper chaining `run "a.e"; new; run "b.e";` silently only ever
  executed `a.e`, with `b.e` never running despite the overall step still
  reporting success.

### Documentation (numerical reliability contract, PR-201)

- Added a "Model & Feature Support Tiers" table directly to `README.md`,
  next to the Quick Start rather than only in a deep reference doc:
  LA-AIDS is **Stable** (one-step Stone index, no iteration, no
  convergence-failure mode); iterated AIDS, QUAIDS, zero-share correction,
  and curvature imposition are **Experimental**; QUAIDS is called out as
  the highest measured risk (76% combined convergence-failure rate in the
  committed 200-seed sweep) and as `quaidsControlCreate()`'s actual
  shipped default; bootstrap/replicate-weight procedures are documented as
  inheriting their base model's tier (a failed replicate is dropped, not
  retried). The same table, with full rationale, was added as a new
  "Support Tier Summary" section at the top of
  `docs/FEATURE_SUPPORT_MATRIX.md`. `docs/USAGE_GUIDE.md`'s "Choosing A
  Model" table gained an explicit tier column, and
  `docs/command-reference/quaidsControlCreate.md` now warns directly on
  the documented `linear`/`maxiter` defaults.
- All of the above now explain, in the same place a user reads model
  selection guidance, exactly what `qOut.converged == 1` proves and does
  not prove: tolerance convergence only, not solution uniqueness or
  recovery of the intended fixed point -- using the sweep's own
  "converged-but-wrong" bucket as the concrete counterexample.
- Changed the README Quick Start's own example to lead with LA-AIDS
  (`aCtl.maxiter = 1`) instead of QUAIDS, and added a `qOut.converged`
  check before proceeding -- the documented default entry point no longer
  silently demonstrates the highest-risk estimator combination. This also
  satisfies PR-203's "the default quick start does not silently enter the
  highest-risk estimator" acceptance evidence without changing
  `quaidsControlCreate()`'s actual coded defaults, per an explicit,
  documentation-only scoping decision (PR-202's solution-stability
  diagnostic and PR-203's "change the coded default" option were both
  deferred/declined).

### Fixed (documentation contradictions, PR-301)

- `docs/command-reference/quaidsZeroFit.md` claimed `aCtl.homogenous = 0`
  is the default; the real coded default (`src/quaidsutil.src`) is `1`.
- `docs/USAGE_GUIDE.md`'s Zero Budget Shares section claimed
  homogeneity/symmetry imposition is out of scope for `quaidsZeroFit()`
  -- stale since Milestone 30 added it (the section's own code example
  already correctly demonstrated `aCtl.homogenous = 1`).
- The same file's survey-workflow section claimed replicate-weight
  (BRR/jackknife) variance remains a roadmap item -- stale since
  `quaidsReplicateWeightFit()` (Milestone 27) already ships it.
- Added `scripts/verify_docs_consistency.ps1` (run as part of
  `tests/run_source_tests.ps1`, and therefore CI) so these three classes
  of contradiction cannot silently reappear: it cross-checks
  `docs/command-reference/quaidsControlCreate.md`'s documented defaults
  table against `quaidsControlCreate()`'s actual coded defaults, scans
  every doc page for any other stale `aCtl.homogenous`-default claim, and
  carries direct regression guards for the two prose contradictions
  above. Verified each guard by deliberately reintroducing each bug and
  confirming the script fails before confirming the corrected state
  passes -- found and fixed one real bug in the check itself this way (a
  literal-space regex did not tolerate markdown's line-wrapped text).

### Changed (documentation history separation, PR-302)

- Removed milestone chronology, "found and fixed" bug-archaeology
  narrative, and "since Milestone N"/"(Milestone N)" tags from every
  primary customer page -- `README.md`, `docs/USAGE_GUIDE.md`,
  `docs/FEATURE_SUPPORT_MATRIX.md`, `docs/METHODOLOGY_NOTES.md`, and all
  47 `docs/command-reference/*.md` pages -- roughly 100 mentions removed.
  Each was replaced with the current-state technical fact it was wrapped
  around (kept) rather than the historical narrative of how or when it
  was built (dropped -- that history already lives in `CLAUDE.md`,
  `GOLD_STANDARD_TODO.md`, and this changelog, this project's established
  engineering-history home).
- Rewrote `README.md`'s intro paragraph from a "Milestones 11-30 are
  complete" chronology into a current-state maturity and feature-pointer
  paragraph.

### Added (documentation quality gates, PR-303)

- Added `scripts/verify_docs_quality.ps1` (run as part of
  `tests/run_source_tests.ps1`, and therefore CI), covering three
  dimensions no existing check covered: (1) every command-reference
  page's Purpose/Format/Parameters/Returns/Remarks/Examples/Source/See
  Also heading structure -- found and fixed 4 real, pre-existing
  deviations (`## Example` instead of `## Examples`) while building this
  check; (2) internal markdown link and `#anchor` integrity across every
  doc page, using GitHub's own heading-to-anchor slug algorithm; (3)
  keyword-argument spelling in every ` ```gauss ` code fence, cross-checked
  against each called procedure's actual declared parameter list.
  Verified each of the three checks by deliberately reintroducing one
  instance of its target error class and confirming the script fails
  before confirming the corrected state passes clean.

### Changed (recommended workflow quick start, PR-401)

- README's Quick Start now leads with `quaidsWorkflowFit()` -- one call
  bundling preflight diagnostics, estimation, a convergence check,
  mean-point predicted shares, elasticities, and heteroskedasticity-/
  cluster-robust standard errors -- instead of five separately chained
  calls. The manual step-by-step version and the legacy `quaids()`
  wrapper moved to a new "Advanced and Compatibility Usage" section.

### Added (real-data example, PR-402)

- Added `examples/00_real_data_quickstart.e`: loads the published
  Blanciforti86 food-consumption dataset via `loadd()`, preflights, fits
  the stable LA-AIDS baseline, interprets the symmetry test, prints a
  comparison against the independent R reference already asserted by
  `tests/quaids_published_validation_test.e`, computes elasticities, and
  exports a plain-text results table -- no optional package required.

### Fixed (real bugs found while building the real-data example)

- `printQuaids()` crashed with `error G0058: Index out of range` on any
  fit with zero extra intercept shifters (`nint==0`) -- real published
  data with no demographic variables hits this immediately. Fixed in
  `src/quaids.src` (two call sites, IV and homogeneity-constrained
  blocks).
- Eight printer procs across six files (`printQuaidsElas`,
  `printQuaidsShares`, `printQuaidsRobust`/`printQuaidsRobustBootstrap`,
  `printQuaidsReplicateWeight`, `printQuaidsZero`,
  `printQuaidsCurvature`/`printQuaidsCurvatureBootstrap`) set GAUSS's
  *global* print `format` state for their own tables and never restored
  it, so a plain `print` statement anywhere later in a calling script
  silently rounded its output (a fitted coefficient like `-0.3465`
  printed as `0`) -- invisible to this project's own `check()`-based
  test harness, which compares stored values, never printed text. Added
  `tests/quaids_print_format_test.e` as a regression guard (verified to
  fail when the fix is reverted), covering both bugs.

### Added (data preparation guide, PR-403)

- Added `docs/DATA_PREPARATION_GUIDE.md`: budget shares/total-expenditure
  construction, price/expenditure transformations and unit consistency,
  good/category ordering, missing/zero values and corner solutions,
  instrument selection and weak-IV diagnostics, demographic intercept
  shifters, sampling weights/clusters/replicate weights/strata, and
  minimum sample/design-size considerations via `quaidsPreflight`, ending
  with a final input-contract checklist. `examples/00_real_data_quickstart.e`
  now links to the specific guide section at each real preparation
  decision it makes.

### Added (troubleshooting and interpretation guide, PR-404)

- Added `docs/TROUBLESHOOTING_GUIDE.md`: a 16-row symptom-to-action table
  (installation failures, undefined structs, missing includes,
  dataframe/shape mismatches, every existing named input-validation guard
  message, weak instruments, invalid shares, non-convergence, the
  distinct "converged-but-wrong" multiple-solutions failure mode, failed
  bootstrap/replicate-weight completions, and optional-package errors),
  each with one recommended action and a command-page link; a "What
  Establishes a Result's Validity" section covering every output struct's
  own validity fields; and a "Robust Sandwich vs. Bootstrap" section
  explaining that tradeoff plainly.

### Changed (location-independent, smoke-tested examples, PR-405)

- `examples/10_curvature_imposition.e` and
  `examples/13_pubtable_reporting.e` changed from `#include
  ../src/quaidscurvature.src`/`#include ../src/pubtable_quaids.src`
  (source-tree-relative, only resolves when the working directory happens
  to already be `examples/`) to bare `#include
  quaidscurvature.src`/`#include pubtable_quaids.src` (matching README's
  own documented pattern) -- confirmed, via direct testing from an
  unrelated directory and via an absolute script path, to now resolve
  location-independently through the installed package's own search
  path. `examples/00_real_data_quickstart.e`'s `loadd()` call remains
  genuinely working-directory-dependent, a real GAUSS/OS file-I/O
  limitation with no package-search fallback (confirmed directly, not
  assumed) -- documented honestly in that example's own header rather
  than silently claimed as fixed.
- Added `tests/run_examples_smoke.ps1`, smoke-testing all 14 examples
  (each via its own process `WorkingDirectory`, checking for a GAUSS
  compile/execute error, cleaning up generated exports afterward).
  Verified it actually catches a failure by deliberately breaking one
  example and confirming it fails before restoring it. Wired into CI
  (`-SkipCurvature`, mirroring the existing `-SkipBootstrap` rationale)
  and the release gate (unskipped, confirmed via a full build/install
  run).
- Extended `scripts/verify_release_artifact.ps1`'s forbidden-generated-
  artifacts check to also cover every file an example can generate, kept
  in sync by hand with `build_package.ps1`'s and the new runner's own
  cleanup lists.

### Fixed (self-contained release artifact, PR-103)

- Removed 8 dangling references to `CLAUDE.md`/`GOLD_STANDARD_TODO.md`
  from `README.md` and 6 `docs/**/*.md` pages -- neither file is shipped
  in the release archive (confirmed against `build_package.ps1`'s own
  `$rootFiles` list), so every one was a dead link in the actual
  distributed artifact despite resolving fine against the git working
  tree. Most were removed outright (optional elaboration, not
  operational guidance); one redirected to an already-shipped file
  covering the same ground
  (`tests/fixtures/published/python_reference_check.py`); one redirected
  to an already-shipped `README.md` section. Removed README's own direct
  link to `CLAUDE.md` from its `## Documentation` list (contributor/
  AI-agent-facing content that never ships, not customer documentation).
- Added an archive-level local-link check to
  `scripts/verify_release_artifact.ps1`: it now opens the built `.zip`
  itself and resolves every markdown link and `#anchor` in every shipped
  `README.md`/`docs/**/*.md` entry against the archive's own contents,
  not the filesystem -- a genuinely different, stricter data source than
  `scripts/verify_docs_quality.ps1`'s existing repo-level check, which
  would have missed every one of the 8 references above. Verified it
  catches both a missing-entry reference and a broken-anchor reference by
  deliberately reintroducing each and confirming the release build fails
  with the correct diagnostic.

### Added (support and contributor guidance, PR-501/PR-502)

- Added `SUPPORT.md` (supported environment, where to report a problem,
  what to include in a bug report, this project's actual support
  boundaries) and `.github/ISSUE_TEMPLATE/bug_report.yml` (a structured
  issue form capturing package version, GAUSS version, OS, model
  controls, convergence/diagnostic fields, and a minimal reproduction as
  required fields), plus `.github/ISSUE_TEMPLATE/config.yml`. Linked from
  a new README `## Support` section.
- Added `CONTRIBUTING.md`: test commands, a self-contained style summary
  of this codebase's established conventions, the full release-
  verification workflow, how release artifacts and tags are produced,
  and a security/private-reporting section scoped honestly to a local-
  data numerical research library's actual attack surface.
- `SUPPORT.md`/`CONTRIBUTING.md` added to `build_package.ps1`'s
  `$rootFiles` and `verify_release_artifact.ps1`'s required-entries list
  (README, which ships, now links to both); also added
  `docs/DATA_PREPARATION_GUIDE.md`/`docs/TROUBLESHOOTING_GUIDE.md` to
  that same list, a real gap left over from PR-403/PR-404. Extended both
  `scripts/verify_docs_quality.ps1` and
  `scripts/verify_release_artifact.ps1`'s archive-level check to scan
  the two new root-level docs.

### Added (single go/no-go release gate, PR-601)

- Added `scripts/run_release_gate.ps1`: a thin orchestrator around the
  already-existing `scripts/run_release_verification.ps1` pipeline
  (manifest/API/documentation checks, the full source-tree suite
  including bootstrap tests, artifact build and self-verification, clean
  install, installed-package API test, all example smoke tests), adding
  a clean-worktree check, the 200-seed convergence sweep (captured in the
  release record, not gated -- no predeclared numeric threshold exists at
  the public-alpha tier), a SHA256 artifact checksum, and release notes
  extracted from `CHANGELOG.md`. Exits nonzero on the first failed gate
  and writes a structured JSON release record (`release_records/`,
  gitignored) capturing tool versions, the source commit, the
  convergence-sweep summary, and the artifact checksum either way.
  Verified end to end: a correct `NO-GO` with a written record against a
  genuinely dirty worktree, then a full, real `GO` run producing a
  complete release record -- found and fixed three real bugs along the
  way (a `2>&1`-plus-`$ErrorActionPreference` PowerShell native-command
  gotcha, hashtable splatting not surviving a `powershell -File`
  subprocess boundary, and a convergence-sweep summary regex that didn't
  account for the model name itself containing spaces and parentheses).

The three release-packaging fixes and the Milestone 31 example suite
below predate the public-release effort and were originally recorded
under an "Unreleased" heading with no version bump of their own (no
`.src`/`.sdf` file gained or lost a struct field or a computational
change) -- folded into this `0.1.0` entry unchanged rather than
re-litigated, per PR-001's "move every change included in the artifact
out of Unreleased into the selected release entry."

### Added
- Milestone 31: `examples/` grew from 3 terse, sparsely-commented
  scripts (covering basic estimation, the applied workflow, and
  pubtable reporting) to a numbered, 13-file, read-in-order suite
  covering every major feature area -- dataframe input, preflight
  diagnostics, hypothesis tests, elasticities/shares/Slutzky, welfare
  analysis, zero-share correction, robust/cluster-robust standard
  errors, replicate weights, curvature imposition, survey-weighted
  estimation, the applied workflow, and pubtable reporting -- sharing
  one well-commented synthetic-data generator
  (`examples/example_data.src`, 6 procs, each mathematically identical
  to an already-validated `tests/quaidsfixtures.src` fixture). Every
  example was individually run and verified via real `tgauss -b -x`
  invocations, not just written. New `examples/README.md` reading-order
  index. See CLAUDE.md's "Milestone 31: comprehensive example suite"
  section for real findings from building it: a disclosed (not hidden)
  synthetic-data limitation, a stale-installed-`.lcg`-catalog red
  herring, and a genuine curvature-imposition dataset-choice finding.

### Fixed
- Every `.src` file in `package.json`'s `src` array (16 files) now opens
  with `#include quaids.sdf`, guarded safely by the file's own existing
  `#ifndef QUAIDS_SDF_INCLUDED` reinclusion guard (Milestone 6). Root
  cause, reported directly by the repo owner with a real error
  (`error G0507: Undefined structure 'quaidsOut'` at `quaids.src` line
  107 -- the `proc (struct quaidsOut) = quaidsFit(...)` declaration
  itself): unlike this repo's own test/verification pipeline (which
  always `#include`s all 16 files together in `package.json` order, or
  loads via `library quaids;` against a catalog this repo's own
  `build_lcg.ps1` generates), a real end-user install via GAUSS's
  official Package Manager / Tools > Install Application evidently does
  not guarantee `quaids.sdf`'s structs are registered before some other
  file's structs are referenced at compile time. This repo's own
  `library`-based release-verification pipeline (`build_lcg.ps1` +
  `package_public_api.e`) was not able to reproduce the exact failure
  the repo owner saw -- this fix removes the dependency on load order
  entirely rather than chasing why the two loading paths differ, the
  same "reduce load-order sensitivity across module boundaries" fix
  `pubtable_quaids.src`'s callers already need per Milestone 9's own
  finding that `library quaids;` alone does not activate `quaids.sdf`'s
  `#define` for a file outside the package. Confirmed no regression: full
  18-file source-tree suite and the installed-package gate
  (`tests/package_public_api.e` via `library quaids;`) both pass clean
  after the change.
- `scripts/build_package.ps1` built its release `.zip` via
  `Compress-Archive`, which -- confirmed directly against a scratch
  fixture on this machine, not assumed -- writes entry names using the
  platform path separator (backslashes on Windows), not the
  ZIP-spec-mandated forward slash. `System.IO.Compression.ZipFile
  .CreateFromDirectory()` was checked too and has the identical problem
  under the .NET Framework this Windows PowerShell 5.1 host runs on. A
  strict or cross-platform unzip implementation can fail to recognize
  backslash-separated entries as nested paths, extracting
  `src\quaids.sdf` etc. as flat, literally-backslashed filenames instead
  of populating `src/`/`docs/`/`tests/`/`examples/` subdirectories --
  plausible root cause of an install failure. `build_package.ps1` now
  builds the archive entry-by-entry via `System.IO.Compression.ZipArchive`
  with explicit forward-slash relative paths; verified the rebuilt
  artifact has zero backslash-containing entries.
- `package.json`'s `deps` entries were bare package-name strings
  (`"optmt"`), which cannot pin a required dependency version. Changed to
  `{ "optmt": "2.0.3" }`. **Caveat**: unlike the zip-separator fix above,
  this format was not independently verifiable against any evidence
  available in this environment -- every package installed on this
  machine, and every public Aptech GAUSS package.json found, has an empty
  `deps` array with no real-world precedent for a populated one in either
  string or object form, and Aptech's own documentation does not specify
  the `deps` schema. Applied on the strength of the reported feedback
  alone; the `"2.0.3"` version string is likewise taken as given, not
  independently confirmed as `optmt`'s actual current published version
  (the copy installed on this machine reports `"version": "0.0.0"`, an
  older auto-generated artifact). `tests/verify_package_manifest.ps1`
  now rejects any `deps` entry that is a bare string, guarding against a
  silent regression back to the old form regardless of which format
  turns out to be the actually-correct one.
- `scripts/build_package.ps1`'s generated-artifact cleanup list
  (`$generatedTestFiles`) did not include `examples/quaids_workflow`,
  a file `13_pubtable_reporting.e`'s `ptExportAll()` call writes when run
  during development -- found by directly inspecting a built release
  `.zip`'s contents after adding Milestone 31's example suite, not
  assumed clean. Added to the cleanup list, matching the existing
  entries for `examples/quaids_coefficients.tex`/`.md`/`.csv` etc.;
  confirmed via a fresh rebuild that the artifact no longer appears in
  the `.zip`.

## 0.24.0 - 2026-08-08

Milestone 30: homogeneity/symmetry imposition for `quaidsZeroFit()`,
requested directly by the repo owner, closing the follow-up Milestone
19's own header explicitly deferred ("combining two different
minimum-distance restrictions in the same pass" was left for later).

### Added
- `quaidsZeroFit()`: `aCtl.homogenous = 1` now imposes homogeneity (via
  the same `n1 = n - aCtl.homogenous` reparametrization `quaidsFit()`
  itself uses) and symmetry (via a new combined symmetry+diagonal-delta
  minimum-distance restriction, `_quaidsZeroSymDiagRestrict()`) on the
  Shonkwiler-Yen-corrected model, instead of hard-erroring.
- New `quaidsZeroOut` fields: `n1`, `homogenous`, `bRaw` (the raw,
  pre-recovery coefficient matrix -- the only valid shape/basis for a
  supplied `aCtl.b0`, mirroring `quaidsFit()`'s own `qOut.homogB`/
  `aCtl.b0` pairing), `symValid`, `symStat`, `symPval`, `symDf`
  (`= n1*(n1+1)/2`), `bS`/`vS`/`seS` (the homogeneity+symmetry+
  diagonal-delta-constrained estimates), `bestB`/`bestV`.
- `printQuaidsZero()`: prints the symmetry-given-homogeneity Wald test
  and the constrained coefficient table when `zOut.symValid`.

### Fixed (breaking)
- `quaidsZeroFit()`'s `b` (and now `bS`) previously reported gamma
  coefficients in a mixed relative/absolute price basis (columns
  `1..n-1` held `gamma_ij-gamma_in`, not genuine `gamma_ij`) --
  `quaidsZeroFit()` never had an analog of `quaidsFit()`'s own
  "RECOVERS ABSOLUTE PRICE EFFECTS FROM RELATIVE" conversion. This was a
  real, previously-undetected bug present since the original (Milestone
  19) release, not something introduced by this milestone. Fixed via a
  new `_quaidsZeroRecoverAbsolute()` helper, applied in **both**
  unconstrained and homogeneous modes -- confirmed with the repo owner
  as in-scope, since implementing homogeneity support requires this same
  recovery machinery anyway. **This changes `zOut.b`'s VALUES (not its
  shape -- confirmed independent of `aCtl.homogenous`, always
  `1+nint+nendog+nu+2n` rows) for existing unconstrained callers.**
- A related consequence: `aCtl.b0` now expects `zOut.bRaw`'s shape/basis,
  not `zOut.b`'s -- `zOut.b` is no longer the raw internal form `aCtl.b0`
  needs to match.

### Notes
- A genuine missing cross-constraint was found and fixed in this
  milestone's own first symmetry-restriction draft (not a pre-existing
  bug): an initial design symmetrized only the `n1 x n1` gamma sub-block
  and left the redundant price row's column entries "free," reasoning
  they had no symmetric partner pre-recovery. Direct testing against a
  known-symmetric synthetic DGP found the *recovered* gamma measurably
  asymmetric (~0.05-0.8 depending on the cell). Root cause: those
  "free" entries have an implicit symmetric partner after recovery, via
  homogeneity's own row-sum-zero identity -- fixed by expressing both
  the sub-block and the redundant column as functions of the same
  `vech(gammaSym)` parameters. This is why `symDf = n1*(n1+1)/2`, not
  the smaller `n1*(n1-1)/2` the incomplete design implied (independently
  confirmed via a free-parameter count matching the standard AIDS
  homogeneity+symmetry result). After the fix, recovered gamma is
  exactly symmetric to floating-point precision.
- The relative-price recovery step (`_quaidsZeroRecoverAbsolute()`) was
  implemented via direct per-column matrix left-multiplication rather
  than `quaidsFit()`'s own vec/sortind selection-matrix idiom -- a first
  attempt mirroring that idiom line-for-line produced badly scrambled
  output, found via an isolated unit test using a hand-constructed
  matrix with distinctive per-cell marker values; the simpler
  reformulation was verified correct on the same test before trusting it
  against real data.
- `tests/quaids_zero_test.e` grew from 19 to 41 checks: the existing
  unconstrained-mode battery re-verified against the bugfixed values,
  the identical battery for the new homogeneous path, an exact-symmetry
  regression guard on the recovered gamma block, and `symDf`/`symStat`/
  `symPval` checks. The existing `_quaidsZeroSyntheticDGP()` fixture was
  reused unchanged (already genuinely symmetric by construction).
  Naive-vs-corrected comparison numbers were re-derived (not assumed)
  after the bugfix in both modes; "corrected beats naive" still holds on
  both metrics. Full local suite (19 files, no skips) passed after every
  change.

## 0.23.0 - 2026-08-04

Milestone 28: keyword-argument API conversion, requested directly by the
repo owner ("the API is not making use of GAUSS's named, optional
argument... update it to use named keyword arguments"), explicitly
authorized as a breaking change since this package has not yet been
publicly released.

### Changed (breaking)
- `quaidsFit()`: `weight` converted from an optional trailing dynargs
  argument to a genuine keyword-defaulted parameter, `weight=0`. No
  reorder -- `weight` was already the last argument.
- `quaidsPreflight()`: `clusterId`/`weight` converted from required-
  positional `0`-sentinel arguments to `clusterId=0, weight=0`. No
  reorder.
- `quaidsRobustFit()`: `clusterId` (required-positional `0`-sentinel) and
  `weight` (dynargs) converted to `clusterId=0, weight=0`. No reorder.
- `quaidsRobustBootstrapFit()`: **parameter order changed.** Was
  `(w, intcpt, prices, totexp, instr, aCtl, clusterId, B, seed, ...weight)`;
  now `(w, intcpt, prices, totexp, instr, aCtl, B, clusterId=0, seed=0,
  weight=0)`. `B` (required, no default) moved ahead of `clusterId`/
  `seed`/`weight`, since GAUSS requires required parameters to precede
  keyword-defaulted ones. **Old positional calls passing `clusterId`/`B`/
  `seed` in the original order will silently misbind and must be
  updated.**
- `quaidsCurvatureBootstrapFit()`: `seed` converted from a required-
  positional argument to `seed=0`. No reorder -- `B` already preceded
  `seed`.
- `quaidsWorkflowFit()`: `clusterId` (required-positional `0`-sentinel)
  and `weight` (dynargs) converted to `clusterId=0, weight=0`. No
  reorder.
- `quaidsWorkflowScenarioFit()`: **parameter order changed.** Was
  `(w, intcpt, prices, totexp, instr, aCtl, clusterId, intcptPt,
  pricesPt0, pricesPt1, totexpPt0, ...weight)`; now
  `(w, intcpt, prices, totexp, instr, aCtl, intcptPt, pricesPt0,
  pricesPt1, totexpPt0, clusterId=0, weight=0)`. The four required
  scenario arguments moved ahead of `clusterId`. **Old positional calls
  will silently misbind and must be updated.**
- `quaidsSurveyWorkflowFit()`: **parameter order changed.** Was
  `(w, intcpt, prices, totexp, instr, aCtl, clusterId, weight)`; now
  `(w, intcpt, prices, totexp, instr, aCtl, weight, clusterId=0)`.
  `weight` stays required (it is the entire purpose of this proc);
  `clusterId` moved after it and became keyword-defaulted. **Old
  positional calls will silently misbind and must be updated.**
- `quaidsReplicateWeightFit()`: **parameter order changed.** Was
  `(w, intcpt, prices, totexp, instr, aCtl, weight, replicateWeights,
  scaleFactor, method)`; now `(w, intcpt, prices, totexp, instr, aCtl,
  replicateWeights, scaleFactor, weight=0, method="custom")`.
  `replicateWeights`/`scaleFactor` stay required (per Milestone 27's own
  "never guess" precedent); `weight`/`method` became keyword-defaulted
  and moved after them. **Old positional calls will silently misbind and
  must be updated.**

### Fixed
- Removed now-dead `dynargsGet()` calls and duplicate `local weight;`
  declarations left over from the dynargs idiom in every converted proc.
- Simplified `quaidsWorkflowScenarioFit()`'s body: the old
  `isWeighted`-branching dynargs logic collapsed into one unconditional
  forwarding call to `quaidsWorkflowFit()`, since `weight=0` already hits
  that proc's own unweighted path.
- `scripts/build_lcg.ps1`'s proc-detection regex only scans the single
  line containing `proc (...) = name(`, so four converted procs whose
  signature wrapped onto a second line (`quaidsPreflight`,
  `quaidsWorkflowScenarioFit`, `quaidsSurveyWorkflowFit`,
  `quaidsReplicateWeightFit`) had their `param=default` markers land
  unscanned, missing the `: keywords` catalog tag GAUSS's `library`
  autoloader needs to allow fewer-than-full-arity calls -- caught only by
  running the installed-package release gate
  (`tests/package_public_api.e` via `library quaids;`), not the
  `#include`-based source-tree suite. Fixed by reformatting those four
  signatures onto a single line.

### Notes
- No estimation math changed -- this is a pure call-signature conversion.
  Every real call site in `tests/` and `examples/` for the four reordered
  procs was found and fixed; the full local test suite (19 files, no
  `-SkipBootstrap`, plus all `tests/guard_error_cases/` scripts) passed
  with zero regressions after the conversion.
- GAUSS keyword-argument mechanics confirmed empirically before this
  conversion began: a parameter is keyword-callable only with an explicit
  default; keyword-defaulted parameters and `...`/dynargs cannot coexist
  in the same proc (`error G0742`); a required (non-defaulted) parameter
  cannot be called by name (`error G0739`); required parameters must
  precede defaulted ones for positional calls to bind safely.

Milestone 29 (2026-08-07): caller-side struct auto-declaration cleanup,
requested directly by the repo owner. No version bump -- pure ergonomics
cleanup plus one bugfix to an optional adapter file, no public signature
changed.

### Fixed
- `src/pubtable_quaids.src`'s `ptFromQuaidsElas()` returned
  `retp(ptModelTable(ptModelFromQuaidsElas(...)))` directly -- a call
  into an external `pubtable` package proc with no intermediate local
  `struct ptTable` variable -- which broke GAUSS's caller-side struct-
  inference for anyone assigning its result without pre-declaring the
  target variable (`error G0008` on first field access), and, since
  `ptTablesFromQuaidsElas()` calls it internally, the same failure
  propagated into that proc's own callers' indexed field access too.
  Fixed by giving it a local `struct ptTable tbl;`, matching every other
  struct-returning proc in this codebase's own convention. Confirmed via
  isolated reproduction that single-level delegation to one of this
  library's own already-typed procs (as `getDefaultQuaidsControl()`,
  `quaidsFull()`, and `ptFromQuaidsFamily()` already did) is unaffected --
  the bug was specific to delegating through an external package's proc
  with no intermediate local variable.

### Notes
- Confirmed every struct-returning proc already used the inference-
  enabling `proc (struct T) = name(...);` declaration form (no variable
  name in the return slot) -- the standing convention since Milestone 5's
  `quaidsControlCreate()`. No proc-declaration changes were needed; the
  actual gap was entirely on the caller side.
- Removed 230 now-redundant `struct T var;` pre-declarations across
  `tests/*.e`/`tests/guard_error_cases/*.e`/`examples/*.e`, and 122 more
  (scoped per fenced code block, since docs legitimately reuse variable
  names across independent snippets) across
  `docs/command-reference/*.md`/`docs/USAGE_GUIDE.md`/`README.md` -- 352
  total, via a script-verified removal pass, not manual editing.
- Empirically confirmed real GAUSS caveats before removing anything:
  inference does not survive a plain struct-to-struct copy (`error
  G0008`); an already-inferred variable cannot be retyped by a later,
  different struct-returning call in the same scope (`error G0504`); and
  a struct declaration inside a proc body is never optional regardless of
  inference, since it doubles as the required local-variable declaration
  (`error G0025` if removed) -- caught by an early, proc-body-unaware
  removal pass that broke `quaids_synthetic_validation_test.e`, fixed
  before reapplying.
- Full local test suite (19 files, no skips) and all three `examples/*.e`
  scripts re-ran clean after the cleanup and the bugfix.

## 0.22.0 - 2026-08-04

Milestone 27: replicate-weight (jackknife/BRR-style) variance estimation --
the item Milestone 26's own follow-up note flagged as the next
explicitly-unstarted piece of survey/microdata support ("replicate weights
(BRR/jackknife)... remain open").

### Added
- `quaidsReplicateWeightFit()` (new file, `src/quaidsreplicate.src`):
  replicate-weight standard errors for `quaidsFit()`, from a caller-
  supplied `TxR` matrix of pre-computed replicate weight columns and a
  scale factor (positive scalar or `Rx1` vector, always required -- no
  design is auto-detected or assumed). Implements the general linearized
  replication-variance formula `V = sum_r c_r * vec(b_r - b_full) *
  vec(b_r - b_full)'` underlying jackknife (JK1/JKn), BRR, and Fay's BRR
  alike; reuses Milestone 26's `quaidsFit()` `weight` argument unchanged
  for both the full-sample point estimate and every replicate refit --
  no new estimation logic. Unlike the bootstrap procs it otherwise
  resembles, there is no resampling loop, no `seed`, and no retry (fixed,
  caller-supplied replicate columns cannot be redrawn); a replicate that
  fails to converge is simply dropped from the sum, a documented
  simplification. `rOut.b`/`rOut.v` are already in `quaidsFit()`'s own
  full `bestB` basis, so -- unlike `quaidsRobustFit()` -- no expansion
  helper is needed before `quaidsSharesFit()`/`quaidsElasFit()`/
  `quaidsWelfareFit()`.
- `printQuaidsReplicateWeight()`: the separated console printer.
- New `quaidsReplicateOut` struct (`src/quaids.sdf`).
- A real, non-trappable crash mode found and guarded against while
  building this: a replicate weight column concentrated on too few
  effectively-weighted observations (Kish's effective sample size) can
  drive `quaidsFit()`'s internal iteration into a rank-deficient state
  and fail with a plain GAUSS indexing error (`error G0058`) that
  `trap 1` does not catch -- confirmed by direct reproduction, the same
  class of non-trappable failure already documented for `eighv()`/
  `glm()`. A pre-call effective-sample-size check (`effN < 2x design
  columns`) now skips (counts as failed, no crash) any such replicate
  before `quaidsFit()` is ever called.
- `tests/quaids_replicate_test.e` (28 checks): base-fit parity (weighted
  and unweighted), shape/finiteness/non-negativity/symmetry, the
  reshape/cell-position regression guard, scalar- and vector-form
  `scaleFactor`, an EXACT zero-variance identity check (replicate weights
  identical to the base weight give exactly-zero `v`/`se`, the strongest
  possible correctness check of the variance formula) contrasted against
  a genuine JK1-style non-vacuous design, deterministic repeatability,
  direct `quaidsSharesFit()`/`quaidsElasFit()`/`quaidsWelfareFit()`
  parity with no expansion step, and partial-failure handling via the new
  effN pre-check.
- Two new `tests/guard_error_cases/` scripts:
  `replicate_bad_weights_shape.e`, `replicate_negative_scale_factor.e`.
- `tests/package_public_api.e` gained a real `quaidsReplicateWeightFit()`/
  `printQuaidsReplicateWeight()` exercise (weighted base fit, 3-column
  JK1-style replicate design) against the real installed package.
- Command-reference pages `quaidsReplicateWeightFit.md`,
  `printQuaidsReplicateWeight.md`; new "Replicate-Weight (Jackknife/BRR)
  Standard Errors" sections in `docs/USAGE_GUIDE.md` and
  `docs/METHODOLOGY_NOTES.md`; new `docs/FEATURE_SUPPORT_MATRIX.md` row
  and Notes entry.

## 0.21.0 - 2026-08-03

Milestone 26: sampling-weighted estimation and a matching weighted/clustered
standard error -- the item Milestone 25's own "Follow-ups" note flagged as
the next high-value roadmap item.

### Added
- `quaidsFit()` gains an optional trailing `weight` argument (GAUSS
  dynargs; omit for the pre-Milestone-26 unweighted estimator, byte-
  identical when omitted or passed a uniform weight). Applies the standard
  survey-WLS `sqrt(weight)` cross-product scaling at every moment/
  cross-product site in the starting value, iteration loop, Jacobian-
  corrected variance, and overidentification test; the symmetry-
  restriction stage needed no change (a pure function of already-computed
  `b`/`v`). `weight` is renormalized internally to sum to `nobs`. New
  `quaidsOut` fields `weighted`, `weightSum`, `effN` (Kish's effective
  sample size) report the weighting.
- `_quaidsIVFirstStage()` gains a required `weight` argument (private
  helper; all three of its callers -- `quaidsFit()`, `quaidsPreflight()`,
  `quaidsZeroFit()` -- updated).
- `quaidsRobustFit()`/`quaidsRobustBootstrapFit()` gain the same optional
  `weight` argument, using a DIFFERENT scaling convention from the point
  estimate: the sandwich's bread keeps `sqrt(weight)` (matching the
  weighted design), but the per-observation score contribution uses
  PLAIN `weight` -- the standard Horvitz-Thompson pweight-robust-sandwich
  convention. Checked directly in `tests/quaids_survey_test.e` against a
  deliberately-wrong alternative, not just derived on paper.
- `quaidsPreflight()` gains a required `weight` argument (mirroring
  `clusterId`'s own required-positional convention in this proc) with the
  same validation and `weightValid`/`weightSum`/`effN` fields.
- `quaidsWorkflowFit()`/`quaidsWorkflowScenarioFit()` gain an optional
  `weight` argument, threaded into their own `quaidsFit()`/
  `quaidsPreflight()`/`quaidsRobustFit()` calls. New `quaidsWorkflowOut`
  fields: `weighted`, `weightSum`, `effN`, `preflightWeightValid`,
  `preflightWeightSum`, `preflightEffN`.
- `tests/quaidsfixtures.src` gains `_quaidsSurveyWeightedDGP()`, an
  informatively-sampled fixture (selection on an unobserved error term,
  not an included covariate -- selection on an included regressor does
  not bias regression coefficients, a real finding from this milestone's
  own fixture design work) with known true population parameters, used by
  the new `tests/quaids_survey_test.e` (19 checks) to confirm weighted
  recovery measurably beats naive on the same biased sample.

### Changed
- `quaidsSurveyWorkflowFit()`'s `weight` argument now does double duty: it
  both fits the weighted estimator (forwarded into `quaidsWorkflowFit()`'s
  new argument) and, as before, recomputes the representative post-
  estimation evaluation point. This is a deliberate, documented behavior
  change from the original Milestone 25 release, which left the estimator
  unweighted -- `tests/quaids_survey_workflow_test.e` updated accordingly
  (15 -> 17 checks).

## 0.20.0 - 2026-07-31

Bundles Milestones 21-25 (applied workflow driver, robust inference
propagation, preflight diagnostics, workflow preflight summary, and
sampling-weighted workflow evaluation) plus a round of correctness fixes
to already-shipped code, all previously accumulated under an
`## Unreleased` heading across several sessions without an incremental
version bump each time. Reconciled into a single dated release here
rather than split retroactively across five version numbers.

### Fixed
- `quaidsFit()` now correctly honors documented `aCtl.b0` starting values by
  initializing the shared Stone-index design state regardless of whether
  the start matrix is caller-supplied or internally estimated. Supplied
  `b0` matrices are now shape-validated with a clear diagnostic.
- Corrected first-stage IV and homogeneity-stage diagnostic degrees of
  freedom, which previously subtracted an extra constant even though the
  design matrices already included one.
- `quaidsRobustFit()` and `quaidsRobustBootstrapFit()` now fail fast with
  explicit diagnostics for non-converged base fits, malformed cluster
  vectors, one-cluster inputs, insufficient CR1 degrees of freedom, and
  singular robust-covariance bread matrices.
- `quaidsCurvatureFit()` now rejects non-converged or invalid
  symmetry-constrained fits before imposing curvature.
- `quaidsSharesFit()`, `quaidsElasFit()`, and `quaidsWelfareFit()` now build
  finite-difference perturbation directions elementwise, avoiding scalar
  vector-condition behavior when coefficient vectors mix zero and nonzero
  entries.
- `quaidsZeroFit()` now accepts and validates compatible `aCtl.b0` starting
  matrices instead of silently ignoring the shared control field.
- README, CLAUDE orientation notes, and command-reference pages now reflect
  package version `0.15.0`, installability, `optmt` dependency scope, and
  the refined `b0` contracts.

### Added
- `quaidsSurveyWorkflowFit()` (`src/quaidssurvey.src`): an opt-in
  survey/microdata workflow wrapper that keeps `quaidsFit()`'s estimator
  unchanged but evaluates predicted shares and elasticities at a
  sampling-weighted representative point.
- `quaidsWorkflowOut` survey metadata fields:
  `surveyWeighted`, `surveyWeightValid`, `surveyWeightSum`,
  `surveyWeightNPositive`, `surveyWeightMin`, and `surveyWeightMax`.
- `tests/quaids_survey_workflow_test.e` (15 checks): verifies the weighted
  evaluation point against a manual weighted mean, proves post-estimation
  parity with direct shares/elasticity calls, and confirms constant weights
  reproduce the default workflow up to numerical tolerance.
- Installed-package smoke coverage for `quaidsSurveyWorkflowFit()` in
  `tests/package_public_api.e`.
- `quaidsPreflight()`/`printQuaidsPreflight()` (`src/quaidsdiagnostics.src`)
  as Milestone 23's first data/design diagnostics layer: dimensions,
  finite-value checks, share adding-up, zero/negative shares, low variation,
  first-stage IV strength, basic design invertibility, cluster counts, and
  a convergence-risk flag.
- `quaidsWorkflowFit()`/`quaidsWorkflowScenarioFit()` now echo compact
  preflight summary fields in `quaidsWorkflowOut` while preserving the
  workflow's existing non-gating estimation behavior.
- `tests/quaids_preflight_test.e` plus installed-package smoke coverage for
  the new preflight API.
- `quaidsRobustCovariance()` expands `quaidsRobustFit()`'s reduced
  robust/cluster covariance into `qOut.bestB`'s full coefficient basis for
  shares, elasticities, and welfare delta-method standard errors.
- `quaidsRobustBootstrapCovariance()` computes the empirical covariance of
  `quaidsRobustBootstrapFit()` draws and expands it into the same full
  post-estimation basis.
- `quaidsWorkflowFit()` now propagates robust/cluster-robust covariance
  into mean-point share and elasticity standard errors, and
  `quaidsWorkflowScenarioFit()` now reports robust CV/EV welfare standard
  errors.
- `quaidsWorkflowFit()`/`quaidsWorkflowOut` as the first Milestone 21
  applied workflow bundle, composing `quaidsFit()`, `quaidsSharesFit()`,
  `quaidsElasFit()`, and `quaidsRobustFit()` into one silent,
  struct-returning call.
- `quaidsWorkflowFit()` now includes restriction/model-choice summary
  fields for symmetry, overidentification, and unconstrained-QUAIDS
  quadratic-term tests.
- `quaidsWorkflowScenarioFit()` fills the workflow struct's exact CV/EV
  welfare fields for one explicit price-change scenario while preserving
  `quaidsWorkflowFit()`'s shorter base signature.
- `ptTablesFromQuaidsWorkflow()` in the optional `pubtable_quaids.src`
  adapter exports workflow shares, elasticities, and welfare-scenario
  outputs without manual reshaping.
- `examples/workflow_example.e` demonstrates the installed-package workflow
  path.
- `tests/quaids_workflow_test.e` parity coverage proving workflow output
  matches explicit calls to the underlying public APIs, including welfare
  scenario parity.
- `tests/package_public_api.e` now exercises the workflow procs against
  the installed package release gate.
- Source-test harness coverage for expected guard failures, including
  invalid robust/cluster inputs, invalid curvature inputs, and malformed
  `aCtl.b0` matrices.

### Documentation
- README, usage guide, feature matrix, command reference, `CLAUDE.md`, and
  `GOLD_STANDARD_TODO.md` now describe the post-20 roadmap, Milestone 21
  workflow work, Milestone 22 robust inference propagation, Milestone 23
  preflight diagnostics, and Milestone 25 sampling-weighted workflow
  evaluation.

## 0.15.0 - 2026-07-28

### Added
- `quaidsRobustFit()`/`printQuaidsRobust()` (`src/quaidsrobust.src`, new
  file): heteroskedasticity-robust and cluster-robust standard errors for
  an already-fitted `quaidsFit()` result, generalizing the pooled,
  homoskedastic `S.*.inv(gg)` sandwich every other covariance in this
  library uses to a per-observation or per-cluster score aggregation.
  Genuinely new math -- neither GAUSS's base runtime nor the `tsmt`
  package's single-equation `robustSE`/`clusterSE` generalize to this
  library's stacked multi-equation system. Robust and cluster-robust are
  unified through one `clusterId` argument (`0` = robust, a `Tx1` group
  vector = cluster-robust with a CR1 correction), confirmed to be
  literally the same formula (an exact-identity regression test).
- `quaidsRobustBootstrapFit()`/`printQuaidsRobustBootstrap()` (same
  file): a cluster-aware nonparametric bootstrap alternative, resampling
  whole clusters (or plain rows) and refitting `quaidsFit()` itself.
- New `quaidsRobustOut`/`quaidsRobustBootOut` structs (`src/quaids.sdf`).
- `tests/quaidsfixtures.src`: `_quaidsClusterSyntheticDGP()`, a 5-good
  fixture with a genuine within-cluster-correlated noise component,
  needed to make the "cluster-robust se exceeds naive se" check
  non-vacuous.
- `tests/quaids_robust_test.e` (17 checks) and
  `tests/quaids_robust_bootstrap_test.e` (13 checks, added to the
  existing `-SkipBootstrap`-gated group).
- `tests/package_public_api.e` extended to exercise the four new procs.
- New docs: `docs/command-reference/quaidsRobustFit.md`,
  `printQuaidsRobust.md`, `quaidsRobustBootstrapFit.md`,
  `printQuaidsRobustBootstrap.md`; new sections in
  `docs/USAGE_GUIDE.md` and `docs/METHODOLOGY_NOTES.md`; new rows in
  `docs/FEATURE_SUPPORT_MATRIX.md`.

### Found (documented, not a defect)
- `quaidsRobustFit()`'s simplified bread (`inv(gg)`-based, not
  `quaidsFit()`'s own nonlinear-feedback-corrected Jacobian) makes its
  `se` dramatically more conservative (often 10-100x larger) than
  `qOut.homogSE`/`symcSE` -- confirmed, via an independent hand-
  derivation using the same regressors/residuals, to be an expected
  consequence of comparing a simple equation-by-equation sandwich against
  the full cross-equation-efficient FGLS system, not a bug.
  `quaidsRobustBootstrapFit()`'s bootstrap SE does not share this gap.

### Fixed (found and fixed before shipping)
- An early version of the bootstrap tracked the point estimate in
  `qOut.bestB`'s full (adding-up-recovered) shape while
  `quaidsRobustFit()`'s own SE is in a reduced form with one fewer row --
  a genuine shape mismatch caught by running
  `printQuaidsRobustBootstrap()` against real data
  (`error G0058: Index out of range`), not by re-reading the code. Fixed
  by sharing one reduction helper (`_quaidsRobustReduceB()`) between both
  procs.
- `tests/quaidsfixtures.src`'s new `_quaidsClusterSyntheticDGP()` drew its
  `clusterId` via unseeded `rndu()`, unlike every other draw in this
  codebase's fixtures (`rndns(rows,cols,seed)`'s explicit-seed form) --
  `rndu()` has no such seeded form, so this one draw depended on GAUSS's
  ambient global random state, making
  `tests/quaids_robust_bootstrap_test.e`'s core check genuinely flaky
  (confirmed by running it three times in a row: pass, fail, fail).
  Fixed with one `rndseed seed;` call at the top of the fixture.
- `tests/package_public_api.e`'s `quaidsRobustBootstrapFit()` block reused
  a known non-converging fixture (fine for `quaidsRobustFit()`, which
  needs no convergence, but not for `quaidsRobustBootstrapFit()`, which
  requires its own base fit to converge) -- caught by the release-
  verification gate against the real installed package. Fixed by reusing
  the file's own already-converging seed=500 AIDS fixture instead.

This milestone completes the five-item full-demand-system-workflow
outline (predicted shares, a quadratic-term specification test, bootstrap
percentile CIs, zero-share correction, and now robust/cluster standard
errors) worked through in order since Milestone 16.

## 0.14.0 - 2026-07-27

### Added
- `quaidsZeroFit()`/`printQuaidsZero()` (`src/quaidszerocorrect.src`, new
  file): AIDS/QUAIDS estimation corrected for zero budget shares (corner
  solutions) via the Shonkwiler & Yen (1999) two-step procedure. A
  per-good first-stage probit's fitted probability is divided into the
  second-stage share equation, turning what would otherwise be a
  regressor-rescaling problem (incompatible with the shared-design-matrix
  Kronecker-product identity every stage of `quaidsFit()` relies on) into
  a dependent-variable transform plus one new shared regressor column per
  equation. A new minimum-distance restriction (mirroring `quaidsFit()`'s
  own symmetry-restriction machinery) forces the resulting hazard-
  coefficient block to be diagonal, as the method requires. Unconstrained
  only in this pass (errors if `aCtl.homogenous=1`); standard errors are a
  simplified `S .*. inv(gg)` formula; adding-up does not hold exactly for
  the corrected coefficients (a real property of the method itself, not a
  bug) -- all documented explicitly, not silently absent. Uses GAUSS's
  built-in `glm()` for the probit stage, no new package dependency.
- New `quaidsZeroOut` struct (`src/quaids.sdf`).
- `tests/quaidsfixtures.src`: `_quaidsZeroSyntheticDGP()`, a 5-good QUAIDS
  fixture with a known latent (uncensored) DGP, censored the economically
  correct way (`w_i = max(0,latent_i) / sum_j max(0,latent_j)`) to
  produce a genuine, non-degenerate zero-share pattern.
- `tests/quaids_zero_test.e` (17 checks): diagonal-delta restriction
  correctness, shape/finiteness, and the core validation -- corrected
  recovery of the true latent-DGP parameters beats naive `quaidsFit()` on
  the same censored data, on both a max- and mean-absolute-difference
  basis.
- `tests/package_public_api.e` extended to exercise `quaidsZeroFit()`/
  `printQuaidsZero()` against the installed package.
- New docs: `docs/command-reference/quaidsZeroFit.md`,
  `printQuaidsZero.md`; new sections in `docs/USAGE_GUIDE.md` and
  `docs/METHODOLOGY_NOTES.md`; new row in
  `docs/FEATURE_SUPPORT_MATRIX.md`.

### Known limitation
- GAUSS's built-in `glm()` (used for the first-stage probits) can
  hard-crash on some degenerate inputs (`Intel MKL ERROR ... DGELS`), a
  failure mode not intercepted by this codebase's usual `trap`/`scalmiss`
  guard -- the same class of non-trappable failure already documented for
  `eighv()` inside `quaidsCurvatureBootstrapFit()`. Not hardened against
  in this pass.

## 0.13.0 - 2026-07-27

### Added
- `quaidsCurvatureBootstrapCI()` (`src/quaidscurvature.src`): percentile
  bootstrap confidence intervals for a `quaidsCurvatureFit()` coefficient
  vector, computed directly from an already-computed
  `quaidsCurvatureBootstrapFit()` result's raw draws (`bootOut.bBoot`) --
  no new resampling or refitting. Returns a bare `(ciLower, ciUpper)`
  tuple, matching this codebase's existing bare-tuple hypothesis-test
  convention. `alpha` is required, no default.
- `tests/quaids_curvature_bootstrap_test.e` gained 11 checks (26 -> 37):
  shape/ordering/containment checks for the new CI proc, plus a direct
  `quantile()` cross-check at a specific flattened index verifying the
  reshape/index mapping.

### Fixed
- **A real, silent bug present since Milestone 10/15**:
  `quaidsCurvatureFit()`'s `se` and `quaidsCurvatureBootstrapFit()`'s
  `seBoot` had their individual cells scrambled relative to `b`/`bootOut.b`
  -- GAUSS's `reshape()` fills row-major, not column-major like `vec()`,
  and both procs' reshape calls had dropped the transpose needed to
  correctly invert `vec()`'s ordering. Invisible to existing shape/sign/
  finiteness checks (all permutation-invariant). Confirmed directly
  against real fitted data: `se`'s cells did not match
  `sqrt(diag(v))` at the correct positions until fixed; `v` (the full
  covariance) was never affected. Found while building
  `quaidsCurvatureBootstrapCI()`'s own ground-truth cross-check. Both
  `tests/quaids_curvature_test.e` and `tests/
  quaids_curvature_bootstrap_test.e` gained explicit cell-position
  regression guards (2 and part of the 11 checks above, respectively) so
  this bug class cannot silently return.

## 0.12.0 - 2026-07-27

### Added
- `quaidsQuadraticTest()` (`src/quaidstests.src`): a standalone Wald test
  of whether the QUAIDS quadratic log-expenditure term (`lambda`) is
  needed at all, or whether plain AIDS would fit equally well. Mirrors
  `quaidsHomogeneityTest()`/`quaidsJointTest()` exactly (same file, same
  `(stat, pval, df)` return, same unconstrained-fit guard), plus an
  additional guard requiring `qOut.linear == 0` -- an AIDS fit never
  estimates `lambda` at all, so there is nothing to test. `df = n-1`.
- `tests/quaids_hypothesis_tests_test.e` gained 3 checks (19 -> 22): size
  and power for the new test, reusing the file's existing `quadratic=1`
  fixture for power and a fresh `quadratic=0` fixture for size.

## 0.11.0 - 2026-07-26

### Added
- `quaidsSharesFit()` and `printQuaidsShares()` (`src/quaidsshares.src`),
  plus a new `quaidsSharesOut` struct (`src/quaids.sdf`): the model-
  implied predicted budget share vector, and its full delta-method
  covariance, at an arbitrary evaluation point -- useful for out-of-
  sample prediction and policy simulation without hand-deriving the
  share equation. Reports the full `n x n` covariance of `w` (not just
  marginal SEs), built via a numerical Jacobian propagated as
  `jacW*v*jacW'`. A deliberately independent third implementation of the
  share formula (already duplicated in `quaidsElas_()` and a test-only
  helper) rather than a refactor of shipped code -- see
  `GOLD_STANDARD_TODO.md`'s Milestone 16 section.
- `tests/quaids_shares_test.e` (21 checks): point-estimate correctness
  against an independent hand-evaluated formula (AIDS and QUAIDS
  fixtures), exact adding-up, SE/covariance shape and consistency,
  non-vacuousness.

### Changed
- `tests/quaids_elasticities_test.e`'s private `modelShareAt()` helper
  removed; its Engel/Cournot/homogeneity identity checks now use the
  public `quaidsSharesFit()` directly, removing a formula duplicated
  three times across the codebase down to two (the estimator's own
  internal share equation, and `quaidsSharesFit()`).

## 0.10.0 - 2026-07-26

### Added
- `quaidsCurvatureBootstrapFit()` and `printQuaidsCurvatureBootstrap()`
  (`src/quaidscurvature.src`), plus a new `quaidsCurvBootOut` struct
  (`src/quaids.sdf`): a nonparametric i.i.d. row (pairs) bootstrap
  standard error for `quaidsCurvatureFit()`'s coefficient vector,
  reported alongside (not replacing) the existing delta-method SE. Closes
  a gap documented since Milestone 10: the delta-method SE is known to be
  unreliable whenever the estimated Cholesky factor sits at the boundary
  of the negative-semidefinite cone. Resamples rows of `(w, intcpt,
  prices, totexp, instr)` with replacement and refits the whole pipeline
  (`quaidsFit()` then `quaidsCurvatureFit()`) on each resample. No default
  replication count (`B` is required) given a roughly order-of-magnitude
  timing gap between a single AIDS curvature fit (~0.9s) and a single
  QUAIDS curvature fit (~7.3s).
- `tests/quaids_curvature_bootstrap_test.e` (26 checks; opt-in via a new
  `-SkipBootstrap` flag in `tests/run_source_tests.ps1`, since it adds
  ~45-50s to that script's runtime even at a small `B`).
- `.github/workflows/tests.yml` (Milestone 14, no version bump of its own
  at the time): push-triggered CI on a self-hosted GitHub Actions runner,
  since this repo's tests require licensed GAUSS unavailable on GitHub-
  hosted runners. Triggers on `push` to `master` only (never
  `pull_request`), a deliberate mitigation for the fork/PR code-execution
  risk self-hosted runners carry on public repositories. Passes
  `-SkipBootstrap` to keep the routine per-push run fast.

### Fixed
- `quaidsCurvatureFit()`'s two internal `eighv()` calls (the warm-start
  and the Hessian-based standard error) could crash the entire calling
  job on a sufficiently degenerate input (`error G0528: More returns than
  targets`) -- a call-arity failure mode that this codebase's usual
  `trap`/`scalmiss` guard does not intercept. Found by stress-testing
  under bootstrap resampling. Fixed with an explicit pre-call finiteness
  check (both NaN and plain `Inf`, which `x .eq x` alone does not catch)
  ahead of both calls, falling back to a harmless identity decomposition
  on failure.
- `tests/run_source_tests.ps1`'s `Invoke-GaussBatch` helper could deadlock
  (child process hangs indefinitely, observed for over eight hours before
  being killed) when a test produces enough combined stdout+stderr output
  to fill both OS pipe buffers -- a classic .NET `Process` issue caused by
  reading stdout fully before stderr. `quaids_curvature_bootstrap_test.e`
  is the first test file to produce enough stderr volume (harmless
  "Optmt: function evaluation failed" diagnostics from bad bootstrap
  resamples) to trigger it. Fixed by draining both streams asynchronously
  via `OutputDataReceived`/`ErrorDataReceived` events instead of
  sequential `ReadToEnd()` calls.

### Notes
- Building the bootstrap's plausibility test found that the delta-method
  SE's boundary-inference unreliability does not stay confined to the
  specific gamma row/column tied to a boundary Cholesky entry -- it can
  inflate the reported SE anywhere in the coefficient vector, since the
  classical NLS covariance is for the whole `vech(A)` vector at once. See
  `GOLD_STANDARD_TODO.md`'s Milestone 15 section.

## 0.9.0 - 2026-07-25

### Added
- `quaidsCurvatureFit()` (`src/quaidscurvature.src`) now accepts QUAIDS
  fits (`aCtl.linear=0`), not just AIDS -- deferred at Milestone 10
  because QUAIDS's Slutzky matrix has an extra `lambda`-dependent cross-
  term. Resolved using the same lag-then-solve trick `quaidsFit()`'s own
  iteration already uses: `beta`/`lambda` are profiled out by OLS every
  outer round rather than joining `optmt`'s searched parameter set, which
  stays `vech(A)`-only, unchanged in size. `quaidsCurvatureFit()`'s
  signature is unchanged; no new proc, no new required struct field --
  version bumped anyway, since this is a real capability addition (QUAIDS
  curvature imposition going from unsupported to supported), not a bugfix.
- `tests/quaids_curvature_test.e` extended (17 -> 31 checks) with a QUAIDS
  block: convergence, exact negative-semidefiniteness at the reference
  point, non-vacuousness, shape/finiteness -- deliberately does NOT test
  "recovers a known true curvature-consistent gamma" the way the AIDS
  block does (see Notes).

### Fixed
- A real, pre-existing bug in `_quaidsCurvRecoverFull()`, latent since
  Milestone 10: the adding-up recovery for extra intercept-shifter rows
  (`aCtl`'s `intcpt` argument with `nint>0`) incorrectly applied the
  CONSTANT row's "sums to 1" formula to every intercept row, including
  shifter rows that must sum to 0. Never triggered before because the
  AIDS-only curvature fixture deliberately has no intercept shifters
  (`nint=0`); found only once a `nint>0` QUAIDS fixture was tried.

### Notes
- QUAIDS's curvature outer loop is measurably less stable than AIDS's own
  two-block version (found empirically) -- `aCtl.relax` (Milestone 12)
  is effectively required, not just optional, for QUAIDS; `maxOuterIter`
  (an internal constant) was bumped from 50 to 300 to accommodate the
  slower damped convergence this requires. AIDS is unaffected (still
  converges in ~10-20 iterations, well under either cap).
- A dedicated QUAIDS analog of the AIDS-only curvature fixture (a true
  gamma that is curvature-consistent at its own self-consistent sample
  mean) was attempted but not shipped: a broad screen found dozens of
  seeds where the construction is numerically self-consistent and
  genuinely negative-semidefinite, but every one implied economically
  implausible mean budget shares. The QUAIDS test instead validates
  against the existing general QUAIDS fixture, checking convergence/NSD/
  shape rather than true-parameter recovery -- a real, documented,
  weaker tier of evidence than the AIDS block's. See
  `GOLD_STANDARD_TODO.md`'s Milestone 13 section.

## 0.8.0 - 2026-07-23

### Added
- `aCtl.relax` (`src/quaids.sdf`/`quaidsutil.src`): optional under-
  relaxation (damping) of `quaidsFit()`'s iterated translog-price-index
  fixed-point update, `(0,1]`, default `1` (no damping, byte-identical to
  every prior release). Empirically the one mitigation of three tested
  that measurably reduced the iterated estimator's convergence-failure
  rate, at `relax=.75` -- see `GOLD_STANDARD_TODO.md`'s Milestone 12.
- `tests/quaids_convergence_sweep.e`/`tests/run_convergence_sweep.ps1`: a
  real, committed 200-seed x 2-model convergence-reliability diagnostic,
  replacing an informal 8-seed probe referenced since Milestone 3 that
  never survived as a repo artifact. Diagnostic only, not a pass/fail
  gate.
- `tests/quaids_reliability_regression_test.e` (8 checks): regression
  guard for the fixes below.

### Fixed
- A real crash: an unguarded `invpd()` in `quaidsFit()`'s symmetry-test
  block threw `error G0121: Matrix not positive definite` and aborted the
  entire call for the caller whenever a badly-diverged iterated fit
  produced a non-positive-definite variance block -- found by the new
  200-seed sweep, not a hypothetical. Now degrades gracefully
  (`qOut.symValid=0`, `qOut.converged` reflects the iteration's own
  state) instead of crashing.
- A near-zero-denominator guard on `quaidsFit()`'s convergence check
  (`b0 + (b0 .== 0)`, matching `quaidscurvature.src`'s own analogous
  guard) -- a real correctness gap (this codebase's own synthetic
  fixtures round true coefficients to the nearest 0.1, so exact zeros are
  a real occurrence), but measured via the sweep to have **zero effect**
  on the observed failure rate. Kept and documented as an honest
  non-result, not omitted.

### Notes
- The 200-seed sweep replaced "roughly half of seeds fail" with precise,
  reproducible numbers: iterated AIDS fails (never-converges or converges
  to a wrong answer) 58% of the time at default settings, QUAIDS 76% --
  see `docs/USAGE_GUIDE.md` and `docs/FEATURE_SUPPORT_MATRIX.md`. This
  milestone characterizes and partially mitigates the instability; it
  does not claim to solve it.

## 0.7.0 - 2026-07-23

### Added
- `quaidsWelfareFit()`/`printQuaidsWelfare()` (`src/quaidswelfare.src`):
  exact compensating variation (CV) and equivalent variation (EV) for a
  price change, holding nominal expenditure fixed, with delta-method
  standard errors. Works for LA-AIDS, iterated AIDS, and QUAIDS alike --
  a closed-form evaluation of the already-fitted expenditure function at
  two points, no new estimation and no new package dependency (unlike
  Milestone 10's curvature imposition).
- `quaidsWelfareOut` struct (`src/quaids.sdf`).
- `tests/quaids_welfare_test.e` (20 checks): exact zero-price-change
  identity, exact round-trip inverse-function identity, first-order
  (Marshallian) limiting-case consistency, and sign-agreement between CV
  and EV -- exercised on both a QUAIDS and an AIDS/LA-AIDS fit from the
  existing `_quaidsSyntheticDGP` fixture.

### Notes
- The QUAIDS expenditure-function inversion (Banks, Blundell & Lewbel
  1997) was verified by Shephard's-lemma cross-check against the already-
  validated QUAIDS share equation before implementation, after an initial
  from-memory attempt failed that same check (a sign/inversion error,
  caught before any code was written). See `docs/METHODOLOGY_NOTES.md`.

## 0.6.0 - 2026-07-22

### Added
- `quaidsCurvatureFit()`/`printQuaidsCurvature()` (`src/quaidscurvature.src`):
  local curvature (Slutzky negative semidefiniteness) imposition for
  LA-AIDS/AIDS via the Diewert-Wales (1987) Cholesky reparametrization,
  evaluated at the sample mean. Built on GAUSS's `optmt` package (now a
  real package dependency -- `package.json`'s `deps` array is no longer
  empty) for the small (`vech(A)`-only) profiled nonlinear IV step; the
  remaining coefficients are exactly identified by OLS once the
  reparametrized `gamma` is substituted in, reusing the same
  `moment`/`solpd` primitives as `quaidsFit()` itself.
- `quaidsCurvOut` struct (`src/quaids.sdf`).
- `tests/quaidsfixtures.src`: `_quaidsCurvatureSyntheticDGP()`, a
  synthetic dataset whose true gamma is curvature-consistent at its own
  sample mean by construction, found by direct seed screening (most seeds
  make the underlying nonlinear system numerically unstable -- the same
  kind of iteration sensitivity already documented for the main estimator).
- `tests/quaids_curvature_test.e` (17 checks): recovery, exact adding-up/
  homogeneity/symmetry, near-exact negative-semidefiniteness at the
  reference point, and a non-vacuousness check confirming the
  unconstrained fit genuinely violates curvature on this fixture.
- QUAIDS (the quadratic extension) curvature imposition is explicitly
  deferred, not silently absent -- see `docs/FEATURE_SUPPORT_MATRIX.md`
  and `GOLD_STANDARD_TODO.md`'s Milestone 10 section.

### Known limitation
- Standard errors from `quaidsCurvatureFit()` are a simplified,
  homoskedastic-NLS delta-method approximation, not a full SUR/GMM
  sandwich, and are unreliable specifically when the estimated Cholesky
  factor has boundary (near-zero) entries -- a known, documented
  complication of Cholesky-based negative-semidefinite-cone estimation,
  not unique to this implementation. Point estimates and the exact
  curvature property are unaffected.

## Internal milestone 0.5.0 - 2026-07-20

### Added
- `src/pubtable_quaids.src`: optional adapter onto the `pubtable` package
  for LaTeX/Markdown/CSV/RTF/HTML/XLSX export. `ptModelFromQuaids`/
  `ptFromQuaids` build coefficient tables (one comparison column per good)
  from `quaidsOut`; `ptModelFromQuaidsElas`/`ptFromQuaidsElas`/
  `ptTablesFromQuaidsElas` build income/uncompensated/compensated
  elasticity tables from `quaidsElasOut`; `ptFromQuaidsFamily` dispatches
  on either struct type. Guarded by `#ifDef QUAIDS_SDF_INCLUDED`, following
  the same pattern as `pubtable`'s own bundled `pubtable_qardl.src`, but
  kept inside this repo rather than the installed `pubtable` package (see
  `GOLD_STANDARD_TODO.md`'s Milestone 6 section for why).
- `examples/pubtable_export_example.e`: exports a coefficient table and all
  three elasticity tables to `.tex`/`.md`/`.csv`.
- `tests/quaids_pubtable_test.e` (30 checks): exact numeric parity between
  `pubtable`'s `ptModel.estimates`/`stdErrors` and the `quaidsOut`/
  `quaidsElasOut` values they're built from, plus an end-to-end export
  smoke test that reads the generated files back.
- `#ifndef`/`#define QUAIDS_SDF_INCLUDED`/`#endif` include guard on
  `src/quaids.sdf`, so `pubtable_quaids.src` has a symbol to detect.
- Package build/release tooling (`scripts/build_lcg.ps1`,
  `scripts/build_package.ps1`, `scripts/verify_release_artifact.ps1`,
  `scripts/run_release_verification.ps1`, `tests/verify_package_manifest.ps1`,
  `tests/run_source_tests.ps1`) and an installed-package public API gate
  (`tests/package_public_api.e`). The package is now actually installed and
  loadable via `library quaids;`.
- Full documentation set: `README.md`, `docs/COMMAND_REFERENCE.md` plus 18
  `docs/command-reference/*.md` pages, `docs/USAGE_GUIDE.md`,
  `docs/METHODOLOGY_NOTES.md`, `docs/FEATURE_SUPPORT_MATRIX.md`.
- Published-data validation extended to iterated AIDS (`aCtl.linear=1,
  aCtl.maxiter>1`) against R's `micEconAids::aidsEst(method="IL", ...)`,
  alongside the existing LA-AIDS check
  (`tests/quaids_published_validation_test.e`, now 19 checks).

### Changed
- `examples/quaids_example.e` and `examples/pubtable_export_example.e` now
  use `library quaids;` against the installed package, matching
  README.md/USAGE_GUIDE.md's documented usage pattern, instead of
  `#include`-ing the source tree directly (only meaningful once the
  package became installable).

### Fixed
- `tests/package_public_api.e` now actually calls `printQuaids()` and
  `quaidsElas()` -- both are required, `package.json`-listed public procs
  that the installed-package gate exercised only indirectly (via their
  split `quaidsFit`/`quaidsElasFit`/`printQuaidsElas` components) until the
  final integration pass found the gap.

No public API in `src/` changed across this tooling/documentation/testing
work, so the package version did not bump for it -- see
`GOLD_STANDARD_TODO.md`'s Milestones 7-9 for the full writeups.

## 0.4.0 - 2026-07-20

### Added
- `quaidsElasFit(b, v, intcpt, prices, totexp, aCtl)`: silent,
  struct-returning elasticity computation (`quaidsElasOut`: point estimates
  plus delta-method standard errors) at any evaluation point.
- `printQuaidsElas(elasOut)`: separated console printer for a
  `quaidsElasOut`.
- `tests/quaids_elasticities_test.e` (17 checks): parity between
  `quaidsElasFit()`/`printQuaidsElas()` and the pre-split `quaidsElas_()`,
  plus three exact algebraic identities (Engel aggregation, Cournot
  aggregation, elasticity homogeneity) checked at an out-of-sample
  observation and a synthetic counterfactual price scenario.

### Changed
- `quaidsElas(b, v, intcpt, prices, totexp, aCtl)` is now a thin wrapper
  (`quaidsElasFit()` then `printQuaidsElas()`); its signature and printed
  output are unchanged.

## 0.3.0 - 2026-07-20

### Added
- `src/quaidstests.src`: `quaidsHomogeneityTest(qOut)` and
  `quaidsJointTest(qOut)`, standalone Wald chi-squared tests against an
  unconstrained (`aCtl.homogenous == 0`) `quaidsOut` fit.
- `tests/quaids_hypothesis_tests_test.e` (19 checks): size and power for
  both new tests, a power check for the existing symmetry-given-homogeneity
  test, and the first exercise in this repo's history of the
  overidentification test (`ninst > nu`).

## 0.2.0 - 2026-07-20

### Added
- `src/quaids.src` split into `quaidsiv.src` (`_quaidsIVFirstStage()`),
  `quaidselas.src` (elasticities), `quaidsslutzky.src` (Slutzky negativity
  diagnostic), and `quaids.src` (core estimation, printing, legacy
  wrapper).
- `quaidsFull(data, shareVars, priceVars, totexpVar, instrVars, extraVars,
  aCtl)`: dataframe/column-name entry point (`src/quaidsformula.src`).
- `tests/quaids_formula_parity_test.e` (17 checks): `quaidsFull()` vs.
  `quaidsFit()` parity, including the `extraVars == 0` path.
- `tests/quaidsfixtures.src`: shared synthetic 5-good AIDS/QUAIDS data
  generator used by the validation test suite below.
- `tests/quaids_synthetic_validation_test.e` (22 checks): recovers true DGP
  parameters within a documented tolerance across LA-AIDS/iterated-AIDS/
  QUAIDS x with/without-IV.
- `tests/quaids_published_validation_test.e` (11 checks): cross-checks
  `quaidsFit()` against an independent R (`micEconAids`) reference on
  published `Blanciforti86` food-demand data.

### Fixed
- Stone price index starting value (`quaidsFit()`'s "STARTING VALUE"
  block): was computed on a partially-relative, partially-absolute price
  matrix, silently producing wrong results for every `aCtl.maxiter==1`
  (LA-AIDS) call using default starting values, and a bad (though
  self-correcting via iteration) starting point for `aCtl.maxiter>1`
  calls. Found via the published-data cross-check against R (~5x
  discrepancy), confirmed by isolating the formula in Python. After the
  fix, GAUSS matches the R reference to within ~0.021 max absolute
  difference (was ~5x off before).
- Two dead-code bugs in `quaidsFit()`'s `intcpt == 0` branch (uninitialized
  `xnam`; a `G0071 Type mismatch` assigning a native string literal into a
  `matrix`-typed struct field), surfaced by the first-ever exercise of that
  code path in `quaids_formula_parity_test.e`.

## Internal milestone 0.1.0 - 2026-07-20

### Added
- Initial `quaids` package scaffold: renamed from `aids` (Milestone 0;
  QUAIDS is the more general model actually implemented, and `aids` risked
  colliding as a bare identifier). Dead code removed (`rankControl`/
  `latentControl` structs and their unused constructors). `package.json`,
  `LICENSE` (MIT), `CITATION.cff`, `.gitignore`, `CLAUDE.md` added.
- `quaidsFit(w, intcpt, prices, totexp, instr, aCtl)`: silent,
  struct-returning estimation core (`quaidsOut`, ~75 fields), split out of
  the original combined estimate-and-print `quaids()`/`aids()` proc.
- `printQuaids(qOut)`: separated console estimation-report printer.
- `tests/quaids_schema_test.e` (34 checks): `quaidsOut` field values/
  shapes, that `quaidsFit()` prints nothing, and that the legacy `quaids()`
  wrapper's returned matrices are byte-identical to the struct fields
  they're drawn from.

### Changed
- `quaids(w, intcpt, prices, totexp, instr, aCtl)` (formerly `aids()`) is
  now a thin wrapper: `quaidsFit()` then `printQuaids()` then the legacy
  elasticities-at-four-points/descriptive-statistics/Slutzky report.
  Signature and printed output verified byte-for-byte identical to the
  pre-split code at the time of the split.
