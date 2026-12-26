# GAUSS AIDS Library Gold Standard Roadmap

Status date: 2026-12-18 (header refresh only). The milestone snapshot and
release-status sections below date from 2026-09-03 (internal milestone
version `0.24.0`) and are kept as history. Public semantic versioning began
at `0.1.0` (2026-09-10); the current shipped public release is `0.5.0`
(tag `v0.5.0`, 2026-10-23). For current work state, read
`PROJECT_STATUS.md`.

This is the release-readiness checklist and roadmap for turning this repository
into the reference GAUSS implementation of the Almost Ideal Demand System (AIDS)
model family: LA-AIDS, iterated (nonlinear price index) AIDS, and QUAIDS, with
instrumental-variables treatment of total expenditure. It follows the same
structure as `GOLD_STANDARD_TODO.md` in the `gauss-qardl` repository so the two
libraries stay consistent to maintain and to use.

## Current Status Snapshot

_Historical snapshot as of 2026-09-03; see the status note at the top._

The repository is pre-alpha, package version `0.24.0`. **The original ten-
milestone roadmap is complete, plus Milestones 11-31**, as of
2026-09-03: 0
(repository hygiene), 1 (API/output-schema baseline), 2 (modular source
split + dataframe entry point), 3 (validation fixtures), 4 (hypothesis
testing completeness), 5 (elasticities/diagnostics generalization), 6
(reporting via `pubtable`), 7 (package build and release tooling), 8
(documentation), 9 (final gold standard integration gate — see that
section below for three real gaps the gate itself found and fixed, plus
one honestly-documented gap it could not close: QUAIDS has no independent
published/cross-implementation validation reference available), 10 (local
curvature imposition for LA-AIDS/AIDS via the Diewert-Wales Cholesky
reparametrization, requested directly by the repo owner and built on
GAUSS's `optmt` package — this library's first real external dependency),
11 (exact welfare measures — compensating/equivalent variation — for
all three model choices, requested directly by the repo owner as the next
expansion step; see that section below for a real correctness risk found
and resolved *before* any code was written, by checking a from-memory
formula against Shephard's lemma and catching it wrong), and 12
(numerical reliability of the iterated estimator — a real, committed
200-seed convergence sweep replacing an informal probe that never
survived in this repo's history, one confirmed crash bugfix, and one
modest evidence-backed opt-in damping mitigation; see that section below
for why "convergence guaranteed" was never a realistic exit criterion),
and 13 (QUAIDS curvature imposition — extending Milestone 10's AIDS-only
`quaidsCurvatureFit()` to QUAIDS too, resolving the extra `lambda`-
cross-term entanglement via the same lag-then-solve trick used throughout
this codebase, plus a real pre-existing adding-up bug found and fixed
along the way; see that section below for why a fully curvature-
consistent QUAIDS synthetic fixture was attempted but not shipped), 14
(continuous integration via a self-hosted GitHub Actions runner — the
repo owner's chosen next step after Milestone 13, ahead of bootstrap
standard errors; see that section below for the public-repo self-hosted-
runner security tradeoff and a real GitHub-Actions shell-invocation bug
found and fixed by reading a failed run's log directly), and 15
(bootstrap standard errors for `quaidsCurvatureFit()`, closing the gap
Milestone 10 first documented; see that section below for two real,
non-obvious GAUSS `trap`/`eighv()` failure-mode findings from stress-
testing under resampling, and a test-design lesson about how the delta
method's boundary-inference unreliability actually propagates), and 16
(predicted budget shares at an arbitrary point, `quaidsSharesFit` --
the first item of a full-demand-system-workflow outline the repo owner
asked for after Milestone 15 closed, being worked through in order; see
that section below for why this is a deliberately independent third copy
of a formula already duplicated twice elsewhere, not a refactor), 17
(a standalone AIDS-vs-QUAIDS specification test, `quaidsQuadraticTest` --
a Wald test of whether the quadratic log-expenditure term is needed, the
second item of that same outline; see that section below for why this
test additionally requires an unconstrained QUAIDS fit specifically,
since an AIDS fit never estimates the parameter being tested at all),
18 (percentile bootstrap confidence intervals,
`quaidsCurvatureBootstrapCI`, the third item of that outline -- building
it found and fixed a real, silent bug present since Milestone 10/15: a
row-major-vs-column-major `reshape()` mismatch had scrambled
`quaidsCurvatureFit()`'s `se` and `quaidsCurvatureBootstrapFit()`'s
`seBoot` cell positions, invisible to permutation-invariant shape/sign/
finiteness checks; see that section below for the full finding and the
regression guards added), and 19 (zero-budget-share correction via
Shonkwiler-Yen, `quaidsZeroFit`, the fourth and largest item of that
outline -- required reformulating the textbook method to divide by the
first-stage probit's fitted probability rather than rescale every
regressor, preserving the shared-design-matrix Kronecker-product identity
every other estimation stage relies on; see that section below for the
full derivation, the fixture-calibration screening process, and why this
pass is deliberately unconstrained-only), and 20 (robust and cluster-
robust standard errors, `quaidsRobustFit`/`quaidsRobustBootstrapFit`, the
fifth and final item of that outline -- genuinely new math generalizing
every other covariance in this library's pooled, homoskedastic sandwich
to a per-observation or per-cluster score aggregation, unified through
one `clusterId` argument, with a cluster-aware bootstrap shipped in the
same pass; see that section below for the empirically-confirmed finding
that the closed-form sandwich's simplified bread makes it dramatically
more conservative than `qOut`'s own classical SE -- this completes the
originally-outlined five-item full-demand-system-workflow), 21 (the
applied workflow driver, `quaidsWorkflowFit`/`quaidsWorkflowScenarioFit`,
bundling the fit and its most common post-estimation outputs into one
call), 22 (robust inference propagation, `quaidsRobustCovariance`/
`quaidsRobustBootstrapCovariance`, closing Milestone 20's own "does not
propagate automatically" gap on request), 23 (preflight data/design
diagnostics, `quaidsPreflight`, a non-gating pre-estimation check layer),
24 (a compact preflight summary echoed into the workflow output), 25
(an opt-in sampling-weighted workflow evaluation point,
`quaidsSurveyWorkflowFit`, explicitly scoped short of full survey-design
estimation), and 26 (sampling-weighted estimation itself -- an optional
`weight` argument on `quaidsFit()`, with a matching weighted/clustered
sandwich SE on `quaidsRobustFit()`/`quaidsRobustBootstrapFit()` using a
deliberately different sqrt(weight)-bread/plain-weight-meat convention,
closing Milestone 25's own biggest deferred item and this project's
biggest departure yet from the "new sibling proc, don't touch shipped
code" convention; see that section below for the real fixture-design
finding that selecting a biased sample on an included covariate does not
bias naive estimation, the standard Heckman result, and why
`quaidsSurveyWorkflowFit()`'s own existing test needed a behavior-change
fix as a result), and 27 (replicate-weight standard errors,
`quaidsReplicateWeightFit` -- closing Milestone 26's own next-flagged
follow-up item, a genuine new sibling proc reusing Milestone 26's
`weight` argument unchanged rather than touching any already-shipped
estimation code; see that section below for a real, non-trappable
`error G0058` crash mode found and guarded against with a pre-call
effective-sample-size check, the third time in this project's history
`trap 1` was found not to be a universal safety net for a GAUSS-internal
failure), and 28 (a repo-owner-requested keyword-argument API conversion --
nine already-shipped public procs converted from dynargs/`0`-sentinel
optional arguments to genuine GAUSS `param=default` keyword arguments,
four requiring a real parameter reorder since GAUSS requires required
parameters to precede defaulted ones, explicitly authorized as a breaking
change since this package has not yet been publicly released; see that
section below for the empirically-confirmed GAUSS language constraints
this conversion is built on, most notably that keyword-defaulted
parameters and `...`/dynargs cannot coexist in the same proc), and 29 (a
repo-owner-requested review of every procedure for GAUSS's caller-side
struct auto-declaration -- found the proc-declaration side already fully
compliant since Milestone 5, so the real work was a script-verified
cleanup of 352 now-redundant pre-declarations across tests/examples/docs,
plus one real, previously-undetected bug found and fixed along the way
in already-shipped `pubtable_quaids.src` code; see that section below for
the exact GAUSS caveats found empirically -- type-locking across a
reused variable name, and inference not surviving a `retp()` of an
external package's proc without an intermediate local variable), and 30
(homogeneity/symmetry imposition for `quaidsZeroFit()`, closing
Milestone 19's own explicitly-deferred follow-up -- planned via
`EnterPlanMode`/`ExitPlanMode` given the size of the estimation-math
change, and found two more real bugs along the way: a previously-
undetected relative-vs-absolute-price basis error in `quaidsZeroFit()`'s
already-shipped unconstrained mode (fixed in both modes, a real
value-changing behavior change confirmed with the repo owner first), and
a genuine missing cross-constraint in this milestone's own first
symmetry-restriction draft, caught only by direct empirical testing
against a known-symmetric synthetic DGP -- see that section below for
both derivations).

> **Superseded (0.6.1):** the Milestone 20 claim in this paragraph, that the closed-form sandwich's simplified bread makes it dramatically more conservative than classical SE, was a bug: `gg = X'X/nobs` and `Meat/nobs` made `rOut.v` = nobs*Var(b), so robust SE were about sqrt(nobs) too large. See CHANGELOG 0.6.1.

The post-20 roadmap shifted from individual post-estimation procs to full
applied workflow support. `quaidsWorkflowFit()` is the first seed of that
layer, bundling `quaidsFit()`, mean-point shares, elasticities, and
robust/cluster-robust SE in one silent struct-returning call. Milestone
22 extends that workflow by propagating robust/cluster-robust covariance
into shares, elasticities, and welfare standard errors. Milestones 21-25
were built and pushed across several sessions without an incremental
version bump each time (a process gap during a session handoff); that
status snapshot and `package.json`'s `0.20.0` were reconciled together
after the fact rather than rewriting already-pushed commit history.
Milestone 26 then closed the biggest piece of the remaining survey-design
gap: `quaidsFit()`'s own estimator moments are now genuinely weighted, not
just the post-estimation evaluation point. Milestone 27 closed the
replicate-weight (jackknife/BRR-style) piece of that same gap. Formal
strata as a concept distinct from clustering, and design-based
finite-population correction, remain the next explicitly-flagged,
unstarted items -- see Milestone 27's own "Follow-ups" note below.
Milestone 28 was a repo-owner-requested API ergonomics pass (keyword
arguments), not a roadmap item -- it changed nine call signatures but no
estimation math, and does not affect the survey-design follow-ups above.
Milestone 29 was a second repo-owner-requested ergonomics pass (caller-
side struct auto-declaration), also not a roadmap item and also with no
effect on estimation math or the survey-design follow-ups -- its one real
finding was a pre-existing bug in `pubtable_quaids.src`'s
`ptFromQuaidsElas()`, unrelated to the survey/design-based work.
Milestone 30 returned to the original roadmap outline's own last-flagged
item: `quaidsZeroFit()` (Milestone 19) is no longer unconstrained-only --
`aCtl.homogenous=1` now imposes homogeneity and symmetry on the
Shonkwiler-Yen-corrected model, via the same reparametrization
`quaidsFit()` itself uses plus a combined symmetry+diagonal-delta
minimum-distance restriction. Building it also fixed a real,
previously-undetected bug in the already-shipped unconstrained mode
(gamma reported in a mixed relative/absolute price basis, never
converted to genuine absolute-price form) -- unrelated to the survey/
design-based work, which remains the next explicitly-flagged, unstarted
item (formal strata, finite-population correction).

- Milestone 0: dead code removed, files moved into `src/`/`examples/`,
  package/proc naming decided (`quaids`), license decided (MIT).
  `package.json`, `LICENSE`, `CITATION.cff`, `.gitignore`, and `CLAUDE.md`
  exist at the repo root.
- Milestone 1: estimation split from printing. `quaidsFit()` is a new,
  silent, struct-returning entry point (`quaidsOut`, ~75 fields). `quaids()`
  remains the original call (unchanged signature, unchanged printed
  behavior, verified byte-for-byte against the pre-Milestone-1 baseline). A
  first automated test, `tests/quaids_schema_test.e`, checks `quaidsOut`
  field shapes/values, silence, and wrapper/struct consistency.
- Milestone 2: `src/quaids.src` split into `quaidsiv.src` (IV first stage),
  `quaidselas.src` (elasticities), `quaidsslutzky.src` (Slutzky diagnostic),
  and `quaids.src` (core estimation + printing + legacy wrapper) — see the
  Milestone 2 entry below for why the rest of the estimation core stayed
  together. `gmmFitIV` evaluated and explicitly not adopted (documented
  reasons in `CLAUDE.md`). New dataframe entry point `quaidsFull()`
  (`quaidsformula.src`), verified against the matrix API by a new
  `tests/quaids_formula_parity_test.e` (17 checks) — which in the process
  caught and fixed two real pre-existing bugs in a previously-untested code
  path (`intcpt == 0`).
- Milestone 3: deterministic synthetic recovery fixtures across all 6
  model/endogeneity combinations (`tests/quaids_synthetic_validation_test.e`,
  22 checks), which surfaced a real numerical-reliability finding (the
  iterative estimator fails to converge cleanly for roughly half of random
  seeds in this DGP family). Tolerance policy documented. Published
  replication against `Blanciforti86` (Blanciforti, Green & King 1986;
  bundled in R's `micEconAids`), committed with repo-owner approval, plus a
  cross-implementation comparison against R (close agreement, ~0.021 max
  abs difference) and Python (broadly consistent, documented caveat on one
  equation) — `tests/quaids_published_validation_test.e`, 11 checks. This
  comparison **found and fixed a real correctness bug**: `quaidsFit()`'s
  Stone-index starting value used a mutated (partly relative, partly
  absolute) price matrix, silently producing wrong results for every
  `aCtl.maxiter==1` (LA-AIDS) call with default starting values. See the
  Milestone 3 entry below for the full writeup — this fix changes numerical
  output relative to every prior milestone's frozen baseline, intentionally
  and correctly.
- Milestone 4: two new standalone Wald tests, `quaidsHomogeneityTest()` and
  `quaidsJointTest()` (`src/quaidstests.src`), both validated for size and
  power (not just "it runs"). Strengthened the existing symmetry-given-
  homogeneity test with a power check, and exercised the overidentification
  test for the first time ever in this repo (every prior fixture was
  exactly identified, `ninst==nu`) — `tests/quaids_hypothesis_tests_test.e`,
  19 checks. The first implementation attempt at the homogeneity test was
  wrong (misread the `quaidsFit()` docstring) and was caught immediately by
  the size check rejecting a true null — see the Milestone 4 entry below.
- Milestone 5: split `quaidsElas()` into `quaidsElasFit()` (silent,
  struct-returning) and `printQuaidsElas()`, mirroring the Milestone 1
  `quaidsFit()`/`printQuaids()` split — verified byte-for-byte identical
  printed output. Validated correctness away from the four standard
  evaluation points (mean/Q1/median/Q3) using three *exact* algebraic
  identities (Engel aggregation, Cournot aggregation, elasticity
  homogeneity), not tolerance-based approximations —
  `tests/quaids_elasticities_test.e`, 17 checks. `quaidsSlutzky()` needed
  no change (already accepted arbitrary points). Curvature imposition
  scoped and explicitly deferred — even the reference implementation used
  for Milestone 3 validation only diagnoses curvature, doesn't impose it.
- Milestone 6: `src/pubtable_quaids.src`, an optional `pubtable` adapter
  (`ptModelFromQuaids`/`ptFromQuaids` for coefficient tables,
  `ptModelFromQuaidsElas`/`ptFromQuaidsElas`/`ptTablesFromQuaidsElas` for
  elasticity tables, `ptFromQuaidsFamily` dispatcher) enabling
  LaTeX/Markdown/CSV export, following the `pubtable_qardl.src` pattern —
  see the Milestone 6 entry below for why it lives in this repo's own
  `src/` rather than physically bundled inside the installed `pubtable`
  package the way `pubtable_qardl.src` is. Added a `#ifndef`/`#define`
  include guard to `src/quaids.sdf` (`QUAIDS_SDF_INCLUDED`) so the adapter
  has a symbol to detect. Found and worked around a real, empirically-
  verified type-system gap (no builtin converts a legacy character-matrix
  name vector to `pubtable`'s native `string`/`string array` fields) and a
  real row-count bug (the IV control-function residual coefficient rows
  were missing from the first draft's row names) — both caught by running
  the adapter against a real `quaidsFit()` result, not by inspection.
  `tests/quaids_pubtable_test.e`, 30 checks, including an end-to-end export
  smoke test that reads the generated files back.
- Milestone 7: package build/release tooling (`scripts/build_lcg.ps1`,
  `scripts/build_package.ps1`, `scripts/verify_release_artifact.ps1`,
  `scripts/run_release_verification.ps1`, `tests/verify_package_manifest.ps1`,
  `tests/run_source_tests.ps1`) and an installed-package public API gate
  (`tests/package_public_api.e`, run via `library quaids;` against a real
  install at `c:\gauss26\pkgs\quaids`), adapted from `gauss-qardl`.
  `CHANGELOG.md` added, reconstructing the 0.1.0-0.5.0 history. Found and
  fixed 3 real pre-existing/newly-introduced bugs by actually building,
  installing, and running the package (not by re-reading the scripts) —
  see the Milestone 7 entry below, including a genuinely pre-existing
  dead-but-accidentally-live `quantile()` duplicate in `src/quaids.src`
  dating from before Milestone 0, invisible to every `#include`-based test
  but not to `library`-based loading.
- Milestone 8: full documentation set -- `README.md`,
  `docs/COMMAND_REFERENCE.md` plus 18 `docs/command-reference/*.md` pages
  (one per public proc, including the optional `pubtable` adapter),
  `docs/USAGE_GUIDE.md`, `docs/METHODOLOGY_NOTES.md`,
  `docs/FEATURE_SUPPORT_MATRIX.md`. Followed through on two Milestone
  7-deferred TODOs: `tests/verify_package_manifest.ps1` now cross-checks
  `docs/COMMAND_REFERENCE.md` against the actual source (verified the
  check catches a real problem, not just that it runs), and
  `scripts/verify_release_artifact.ps1`'s required-entries list now
  includes `README.md`/`docs/*.md`. Full release pipeline re-run end to
  end afterward (rebuild, real reinstall to `c:\gauss26\pkgs\quaids`,
  `tests/package_public_api.e`) to confirm nothing broke.
- Milestone 9: final integration gate. Found and fixed three real gaps by
  actually running the full pipeline rather than checking boxes: (1)
  `examples/*.e` still `#include`d the source tree instead of using
  `library quaids;`, inconsistent with what Milestone 8's own docs
  document as the primary usage pattern; (2) `tests/package_public_api.e`
  never actually called `printQuaids()`/`quaidsElas()`, two required
  `package.json`-listed public procs; (3) published-data validation only
  covered LA-AIDS -- extended to iterated AIDS against R
  `micEconAids::aidsEst(method="IL", ...)` (8 new checks). Also
  reconciled two stale, unsatisfiable Definition-of-Done aspirations
  ("with and without IV," "standalone" symmetry/overidentification procs)
  against the actual, deliberate, already-tested design. **One gap
  remains, documented rather than papered over**: QUAIDS has no
  independent published/cross-implementation validation reference
  available (`micEconAids` doesn't implement a quadratic term, and no
  other established QUAIDS implementation exists) -- see the Milestone 9
  entry below and `docs/FEATURE_SUPPORT_MATRIX.md`.
- Milestone 10: local curvature imposition for LA-AIDS/AIDS via the
  Diewert-Wales Cholesky reparametrization (`quaidsCurvatureFit`), built
  on GAUSS's `optmt` package -- this library's first real external
  dependency. QUAIDS deferred (harder *estimation* problem, not scoped
  out casually). See the Milestone 10 entry below.
- Milestone 11: exact welfare measures (compensating/equivalent
  variation, `quaidsWelfareFit`) for all three model choices, needing no
  new estimation or dependency -- a closed-form evaluation of the
  already-fitted expenditure function. Caught and fixed a real formula
  error (a QUAIDS expenditure-function sign/inversion mistake) via
  Shephard's-lemma cross-check *before* writing any code, not after. See
  the Milestone 11 entry below.
- Milestone 12: numerical reliability of the iterated estimator. A real,
  committed 200-seed sweep (`tests/quaids_convergence_sweep.e`) replaced
  an informal 8-seed probe that never survived in this repo's history,
  precisely characterizing "roughly half of seeds fail" as 58% (iterated
  AIDS) / 76% (QUAIDS) at default settings, split into three distinct
  failure buckets. Fixed a real crash (an unguarded `invpd()` that could
  abort the entire `quaidsFit()` call) found by running the sweep at
  scale, and added an opt-in damping field (`aCtl.relax`, default `1`)
  that measurably, modestly reduces the failure rate. Does not claim the
  underlying instability is solved. See the Milestone 12 entry below.
- Milestone 13: QUAIDS curvature imposition. Extended
  `quaidsCurvatureFit()` (Milestone 10, AIDS-only) to QUAIDS, resolving
  the deferred `lambda`-cross-term entanglement via the same lag-then-
  solve trick used throughout this codebase -- verified via an exact
  algebraic identity check before implementation. Found and fixed a real
  pre-existing adding-up bug (latent since Milestone 10, never triggered
  until a `nint>0` QUAIDS fixture was tried) and a genuine QUAIDS-specific
  numerical instability (fixed via `aCtl.relax`, reusing Milestone 12's
  field). A fully curvature-consistent QUAIDS synthetic fixture was
  attempted (tens of thousands of seeds screened) but not shipped --
  every numerically self-consistent, genuinely NSD candidate implied
  economically implausible shares -- so the QUAIDS test validates
  convergence/NSD/shape against the general QUAIDS fixture instead, a
  real but weaker tier of evidence than AIDS's, documented as such. See
  the Milestone 13 entry below.

`docs/` now exists (Milestone 8, above).

- `src/quaids.src` (formerly `aids_rev.src`) — one ~1,300-line proc, `quaids()`
  (formerly `aids()`), that does everything:
  IV first-stage regression for log total expenditure, iterated FGLS-style
  estimation of the AIDS/QUAIDS share system, homogeneity imposition,
  symmetry-constrained re-estimation via minimum distance, an
  overidentification test, absolute-price-effect recovery, elasticities at
  four fixed evaluation points (mean/Q1/Q2/Q3) with delta-method standard
  errors, descriptive statistics, and a Slutzky-negativity eigenvalue
  diagnostic. Estimation and printing are interleaved throughout — there is
  no way to run the model and get back a result object without triggering
  ~10 pages of console output.
- `src/quaidsutil.src` (formerly `aidsutil.src`) — `quaidsControlCreate()`
  (formerly `aidsControlCreate()`, used), plus formerly also
  `rankControlCreate()` and `latentControlCreate()`, which built control
  structures that nothing in this repo called. **Removed at Milestone 0** —
  dead code, likely copied from a template.
- `src/quaids.sdf` (formerly `aid_model.sdf`) — formerly three structs:
  `aidsControl` (used, renamed to `quaidsControl`), plus `rankControl` and
  `latentControl` (both dead, matching the unused constructors above).
  **`rankControl`/`latentControl` removed at Milestone 0.**
- `examples/quaids_example.e` (formerly `aids_example.e`) — one synthetic
  5-good dataset with parameters chosen to satisfy homogeneity/symmetry by
  construction, run through `quaids()` with
  eyeball comparison of printed estimates to true values. No assertions, no
  pass/fail signal, not runnable as a regression test.
- Still missing: `README.md`, `CHANGELOG.md`, `docs/`, `tests/` — see
  Milestones 7–8.

## What GAUSS Already Provides — Do Not Duplicate

Checked against the installed GAUSS 26 runtime (`src/`) and installed
packages (`pkgs/`), and against `aptech/gauss-llm-reference`.

- **No built-in SUR / systems-of-equations estimator and no existing
  AIDS/QUAIDS/demand-system implementation anywhere in the GAUSS runtime or
  shipped packages.** The iterated, cross-equation-restricted (homogeneity +
  symmetry) FGLS core in `src/quaids.src` is genuinely new functionality — it
  is this library's reason to exist. Keep and harden it; do not look for a
  built-in replacement.
- **`gmmFitIV` / `gmm.sdf` / `gmm_est.src` / `gmm_hac.src` /
  `gmm_weight_mat.src`** — a full single-equation IV-GMM estimator with
  robust/HAC weighting and formula-string/dataset support. The hand-rolled
  first-stage 2SLS block at the top of `quaids()` (moment-matrix IV regression
  of log total expenditure on instruments) is a candidate to route through
  `gmmFitIV` instead of hand-coded `moment()`/`invpd()` algebra — but this
  needs an explicit evaluation (Milestone 2), because the multi-equation
  system needs raw residuals and moment blocks threaded into the share-system
  normal equations in a specific layout that `gmmFitIV`'s single-equation
  output may not expose directly. Decide, don't assume.
- **`pubtable` (`pkgs/pubtable`)** — a complete publication-table engine:
  LaTeX/HTML/RTF/CSV/XLS/Markdown export, model-comparison tables,
  significance stars, GOF rows. It already ships an adapter pattern for other
  in-house libraries (`pubtable_qardl.src`, `pubtable_cmlmt.src`,
  `pubtable_maxlikmt.src`, `pubtable_tsmt.src`, `pubtable_optmt.src`) guarded
  by `#ifDef <LIB>_SDF_INCLUDED`. Build `pubtable_quaids.src` the same way
  instead of hand-rolling any LaTeX/CSV/Markdown export. All of the current
  `printfm()`-based console tables in `src/quaids.src` should eventually be
  reachable through `pubtable` model objects as well as the current console
  form.
- **Dataframes and formula strings** — `loadd()`, `asdf()`, formula parsing
  (`"w1 + w2 + w3 ~ p1 + p2 + p3 + totexp"`-style), `getColNames()`,
  `getColTypes()`, `selif()`/`packr()` for missing-data handling. The current
  API is matrix-only and positional (`w, intcpt, prices, totexp, instr,
  aCtl`). Add a formula/dataframe entry point on top of the matrix core,
  mirroring `qardl`'s `applyQARDLFormula()` / `qardlFull(..., formula=...)`
  pattern, rather than writing a bespoke formula parser.
- **Core primitives already used correctly** in `src/quaids.src` — `moment()`,
  `invpd()`, `solpd()`, `design()`/`vech()`/`xpnd()` for the symmetric-matrix
  restriction algebra, `eigh()` for the Slutzky check, `cdfchic`/`cdftc`/
  `cdffc`/`cdfnc`, `printfm()`, `quantile()`. Keep using these; no rewrite
  needed here.
- **No built-in curvature/negativity imposition.** GAUSS has generic NLP
  solvers (`sqpSolveMT`/`cmlmt`/`optmt`) but nothing AIDS-specific. Imposing
  local curvature (Diewert-Wales Cholesky reparametrization) would be new
  work built on top of `optmt`/`cmlmt`, not a duplicate of anything existing.
  Treat as a P2 feature, not a release blocker.

## Target Model Coverage

- **LA-AIDS** (linearized, Stone price index, one-step): already reachable
  via `aCtl.maxiter = 1`, but not documented, named, or tested as a distinct,
  supported entry point.
- **Iterated AIDS** (nonlinear translog price index, iterated FGLS): the main
  loop already does this when `aCtl.linear = 1`.
- **QUAIDS** (Banks-Blundell-Lewbel 1997 quadratic log-expenditure term): the
  `lx2`/`lambda` block already implements this when `aCtl.linear = 0`, but it
  is an implicit branch of one giant proc, not a named, independently tested
  model choice.
- **Restriction levels**: unconstrained, homogeneity-constrained, and
  homogeneity+symmetry-constrained estimation are all already computed in one
  pass. Needs: a standalone homogeneity test (currently only visible
  qualitatively as "does the reference absolute-price effect look like
  zero"), formalized alongside the existing symmetry-given-homogeneity Wald
  test and the existing overidentification test.
- **IV treatment of total expenditure**: already present and a genuine
  differentiator versus textbook AIDS code most researchers pass around.
  Keep, document explicitly, and add weak-instrument guidance around the
  first-stage F-statistic that is already computed.
- **Elasticities**: income, uncompensated price, compensated price, with
  delta-method standard errors — already implemented but hardcoded to four
  evaluation points (mean, Q1, median, Q3). Generalize to arbitrary
  user-supplied points/covariate profiles.
- **Curvature imposition** (P2, optional): local negativity imposition as an
  opt-in estimation mode, with the existing Slutzky-eigenvalue diagnostic
  kept as the always-available post hoc check.

## Roadmap

### Post-20 Development Roadmap

The original gold-standard roadmap and the five-item full-demand-system
workflow outline are complete. The next phase should prioritize full applied
workflows and methodology extensions in this order:

1. **Workflow driver**: build `quaidsWorkflowFit()` into the default
   one-call applied path. The first increment is now present: it fits the
   system and, when the base fit converges, returns mean-point predicted
   shares, elasticities, and robust/cluster-robust SE. Follow-up work should
   add model-choice summaries, restriction-test bundles, optional welfare
   scenarios, and export-ready result bundles.
2. **Inference unification**: centralize bootstrap/robust options, seed
   handling, cluster validation, failure accounting, percentile CIs, and
   reporting across curvature, robust SE, welfare, shares, elasticities, and
   zero-share correction. The first increment is now present: robust and
   robust-bootstrap covariance can be expanded into the full post-estimation
   basis via `quaidsRobustCovariance()` and
   `quaidsRobustBootstrapCovariance()`.
3. **Data validation and diagnostics**: add a preflight diagnostic layer for
   share adding-up, zero/negative shares, weak instruments, collinearity,
   missing values, price variation, convergence risk, and cluster counts.
   The first increment is now present via `quaidsPreflight()` and
   `printQuaidsPreflight()`. Milestone 24 wires a compact, non-gating
   summary of those diagnostics into the applied workflow output.
4. **Survey/microdata support**: support sampling weights, clusters, strata,
   replicate weights, and population aggregation workflows. This is the
   highest practical value for household expenditure data. Milestone 25
   added a sampling-weighted workflow evaluation point; Milestone 26 added
   genuine sampling-weighted estimation (`quaidsFit()`'s optional `weight`
   argument, plus a matching weighted/clustered sandwich SE via
   `quaidsRobustFit()`/`quaidsRobustBootstrapFit()`); Milestone 27 added
   replicate-weight (jackknife/BRR-style) standard errors
   (`quaidsReplicateWeightFit()`) from a caller-supplied replicate design.
   Formal strata as a concept distinct from clustering, and
   finite-population correction, remain open.
5. **Zero-share restrictions**: Milestone 30 extended `quaidsZeroFit()` to
   support homogeneity/symmetry. The remaining optional extension is whether
   local curvature imposition is feasible on the corrected system.
6. **Scenario engine**: add reusable price/tax/subsidy scenario APIs for
   predicted shares, elasticities, compensating/equivalent variation,
   household-level aggregation, and export-ready tables.
7. **Methodology extensions**: evaluate demographic translation/scaling,
   weak-IV diagnostics or alternative IV/GMM estimators, an explicitly
   documented no-IV/exogenous-expenditure mode for comparability, and larger
   model-family extensions such as EASI only after the applied workflow layer
   is stable.
   *Status (2026-12-26):* the weak-IV diagnostics and the documented
   exogenous-expenditure mode, with the expenditure-endogeneity test, are
   done as roadmap item D-C2 (`dev/EXOGENOUS_EXPENDITURE_MODE_DESIGN.md`;
   public integration D-C2.5, Experimental). Alternative IV/GMM estimators
   and demographic scaling remain open (`dev/ROADMAP.md` workstream D).

Each milestone should exit with source tests, examples, and docs updated
together — no milestone is "done" with code alone. (Milestones 21-26
themselves are documented in chronological order in the milestone archive
below, alongside Milestones 0-20, rather than here in the living roadmap
section -- moved during the 2026-07-31 documentation cleanup handoff so
the archive reads consistently oldest-to-newest in one place.)

### Milestone 0 — Repository Hygiene — COMPLETE (2026-07-19)

- [x] Remove or justify `rankControl`/`latentControl` and their constructors
  in `aid_model.sdf`/`aidsutil.src` — dead code from an unrelated template.
  Removed both structs and both constructors; `quaidsControl`/
  `quaidsControlCreate()` are the only surviving struct/constructor.
- [x] Decide the package name/public proc prefix. **Decision: `quaids`.**
  QUAIDS is the more general model actually implemented (linear AIDS is a
  special case), and `aids` was judged too likely to collide/confuse as a
  bare identifier. All public procs renamed: `aids()` -> `quaids()`,
  `slutzky()` -> `quaidsSlutzky()`, `elas()` -> `quaidsElas()`, `elas_()` ->
  `quaidsElas_()`, `aidsControlCreate()` -> `quaidsControlCreate()`. The
  `aidsControl` struct is renamed to `quaidsControl`. The now-vestigial
  `aCtl.aids` field is unchanged (still unread; see Milestone 1) and no
  longer collides with the package name.
- [x] Add `.gitignore`, `LICENSE` decision, `CITATION.cff`.
  **License decision: MIT** (matches `gauss-qardl`), copyright Eric Clower.
- [x] Move the current root-level `.e`/`.src`/`.sdf` files into `src/` and
  `examples/` to match `dccelib`/`qardl` layout, renaming files to match the
  new `quaids` prefix: `aid_model.sdf` -> `src/quaids.sdf`, `aidsutil.src` ->
  `src/quaidsutil.src`, `aids_rev.src` -> `src/quaids.src`, `aids_example.e`
  -> `examples/quaids_example.e`.
- [x] Verify `examples/quaids_example.e` still runs correctly against the
  renamed/relocated source via `tgauss -b -x` after the rename, and that the
  renamed/relocated codebase compiles cleanly and produces byte-identical
  output to the pre-Milestone-0 baseline (see Milestone 0 Verification
  below).

#### Milestone 0 Verification

Two independent checks were run with GAUSS 26.1.1's console runner
(`tgauss.exe -b -x`), since this repository has no test harness yet
(Milestone 3/7):

1. **Compile check** — `#include`d `src/quaids.sdf`, `src/quaidsutil.src`,
   and `src/quaids.src` together from a fresh `tgauss -b -x -e "..."`
   invocation with no other statements. **Result: PASS** — compiled and ran
   with no parse/link errors, confirming the renamed procs/structs
   (`quaids()`, `quaidsSlutzky()`, `quaidsElas()`, `quaidsElas_()`,
   `quaidsControl`, `quaidsControlCreate()`) all resolve correctly with no
   duplicate or dangling identifiers left over from the rename.
2. **Behavioral parity check** — ran the pre-Milestone-0 code
   (`aids_rev.src`/`aidsutil.src`/`aid_model.sdf`/`aids_example.e`, checked
   out from commit `ac5d924` into a scratch directory) and the
   post-Milestone-0 code (`src/quaids.src`/`src/quaidsutil.src`/
   `src/quaids.sdf`/`examples/quaids_example.e`) side by side, both via
   `tgauss -b -x`, both against the same fixed-seed (`seed = 11`) synthetic
   5-good dataset generated inside the example script. Diffed the two
   captured `output file=out` result files byte-for-byte.
   **Result: PASS** — `diff` reported zero differences (656/656 lines
   identical) across the full instrumental-regression tables, iteration log,
   homogeneity/symmetry-constrained coefficient tables, overidentification
   test, elasticities at all four evaluation points, descriptive statistics,
   and Slutzky-eigenvalue diagnostic. This confirms Milestone 0 was a pure
   rename/reorganization with no change to numerical behavior.

**Standard applied**: Milestone 0 is repository hygiene only (renaming,
moving files, deleting dead code, adding metadata) — no estimation logic
should change. The pass bar was therefore "compiles and runs" (compile
check) plus "identical numerical output on identical input" (parity check),
rather than a correctness check against an external/published benchmark,
which is out of scope until Milestone 3.

### Milestone 1 — API and Output Schema Baseline — COMPLETE (2026-07-19)

Goal: make `quaids()` callable without side-effect printing and return a
predictable structure, before anything else is built on top of it.

**Design decision, stated explicitly since it reads as a deviation from the
literal wording below**: `quaids()` itself was *not* changed to return a
struct instead of its four legacy matrices, because that would have broken
`{ b1, v1, b2, v2 } = quaids(...)`-style calls (the "keep the current
positional call signature working" requirement, immediately below).
Instead, a new proc `quaidsFit()` was added as the silent, struct-returning
primary entry point, and `quaids()` became a thin backward-compatible
wrapper around it (calls `quaidsFit()`, calls `printQuaids()`, reproduces
the legacy elasticities/descriptive-stats/Slutzky report, returns the same
four matrices). This mirrors the `predictQARDL`/`predictARDL` legacy-wrapper
pattern already used in `gauss-qardl`.

- [x] Split estimation from printing: `quaidsFit()` returns a struct
  (`quaidsOut`) with parameter estimates/covariances/fit stats/residuals/
  model metadata; printing is `printQuaids(quaidsOut)`, a separate proc,
  following the `qardl`/`printQARDL` split. `printQuaids()` covers the
  estimation-stage report (IV first stage, iteration summary,
  homogeneity-constrained table, overidentification test, symmetry test +
  symmetry-constrained table). Elasticities/descriptive-stats/Slutzky remain
  separate, explicitly-callable reports (`quaidsElas()`, `quaidsSlutzky()`),
  not part of `quaidsOut`, since Milestone 5 plans to generalize
  elasticities to arbitrary evaluation points rather than bake a fixed set
  into the struct now.
- [x] Define `quaidsOut` fields: model family (`qOut.model`,
  `"LA-AIDS"|"AIDS"|"QUAIDS"`), homogeneity/symmetry validity flags
  (`homogenous`, `symValid`), `n` goods, sample size (`nobs`), instrument
  list (`ninst`, `znam`), coefficient/covariance blocks for every stage
  (IV first-stage `iv*`, homogeneity-constrained `homog*`, overidentification
  `overid*`, symmetry test `sym*`, symmetry-constrained `symc*`), residuals
  (`u`), first-stage IV diagnostics (`ivRsq`/`ivFstat`/`ivPvf`/...),
  log-det-sigma fit criteria (`homogCrit`, `symcCrit`), and the raw
  `b`/`v`/`bS`/`vS` matrices for backward compatibility (exactly what
  `quaids()` returns as `b1`/`v1`/`b2`/`v2`). ~75 fields total; see
  `src/quaids.sdf` and the field-by-field notes in `CLAUDE.md`.
- [x] Add `getDefaultQuaidsControl()` alongside the existing
  `quaidsControlCreate()`, aligned with `qardl`'s `getDefault...Control`
  convention (a thin alias). Also upgraded both to GAUSS structure-inference
  return typing (`proc (struct quaidsControl) = ...`).
- [x] Add schema tests asserting `quaidsOut` field names/shapes:
  `tests/quaids_schema_test.e`, 34 checks (see Milestone 1 Verification).
- [x] Keep the current positional call signature working: `quaids()`'s
  signature, return values, and full printed console report are unchanged —
  verified byte-for-byte identical to the pre-Milestone-1 code on the same
  fixed-seed synthetic dataset (see Milestone 1 Verification).

Also folded in while touching `quaidsControl`: removed the `stone`, `aids`,
and `varname` fields flagged as dead-but-kept at Milestone 0 (confirmed
still unread; no external consumers of this pre-alpha struct exist yet, so
removing was safe and was re-verified against the same parity/schema tests).

#### Milestone 1 Verification

Same standard as Milestone 0 (compiles/runs, plus deterministic parity
where behavior must not change), extended with a real schema/unit test
since there is now a struct-shaped output to assert against.

1. **Compile check** — as at Milestone 0, `#include`d all three source files
   and ran with no other statements. **PASS.**
2. **Behavioral parity check (`quaids()` legacy wrapper)** — reran the exact
   Milestone 0 procedure: same fixed-seed (`seed = 11`) synthetic dataset,
   `tgauss -b -x examples/quaids_example.e`, diffed the captured
   `output file=out` result against the untouched Milestone-0-era baseline
   (itself already diffed against the original pre-Milestone-0 code).
   **PASS — zero differences across all 656 lines**, including the
   per-iteration convergence log, which `quaidsFit()` cannot print directly
   (it doesn't print at all) but reconstructs faithfully from a stored
   `qOut.iterHistory` matrix so `printQuaids()` reproduces it unchanged. This
   was re-run again after removing the three dead `quaidsControl` fields,
   with the same zero-diff result.
3. **New: `tests/quaids_schema_test.e`** — 34 checks against a `quaidsFit()`
   call on the same synthetic dataset:
   - A "silence window" check: nothing prints between calling `quaidsFit()`
     and it returning.
   - Metadata/shape checks: `model`, `homogenous`/`linear` echoing,
     dimension fields (`nobs`/`n`/`nint`/`ninst`/`nu`), name-vector lengths,
     `intcptFull`/`u` shapes.
   - Iteration bookkeeping: this particular fixture (`err=.001`,
     `maxiter=100`) does not actually converge within the iteration cap
     (confirmed against the printed log: iteration 99, err≈20.9) — the test
     asserts `quaidsFit()` honestly reports `converged == 0` and
     `iterations == maxiter`, rather than assuming convergence.
   - Per-stage shape checks: `ivB`, `homogB`, `symcB` dimensions;
     `overidValid == 0` (correctly, since `ninst == nu` here — exactly
     identified); `symValid == 1`; `symDf`/`symStat`/`symPval` sanity.
   - Final-output shape checks: `b`/`bS`/`bestB` all reshape to `(ng+1) x n`
     after absolute-price recovery, as expected when `homogenous == 1`.
   - **Cross-check**: calls the legacy `quaids()` wrapper on the identical
     inputs and asserts its four returned matrices are *exactly* equal
     (`maxc(maxc(abs(...))) == 0`, not just close) to `qOut.b`/`qOut.v`/
     `qOut.bS`/`qOut.vS` — i.e., the wrapper and the new struct-returning
     core are provably drawing from the same numbers, not two independently
     drifting code paths.
   **PASS — all 34 checks pass** (`SCHEMA TEST: ALL 34 CHECKS PASSED`).

**Standard applied**: Milestone 1 is a structure-preserving refactor of a
correctness-sensitive estimator, so the bar was deliberately strict —
`quaids()`'s output had to remain byte-identical (not just "close enough"),
and the new struct's fields had to be checked both for internal consistency
(shapes, flags) and for consistency with the legacy code path they replace
(the exact-equality cross-check), not merely "did it run."

**One real bug caught and fixed during this work**: the first `quaidsOut`
draft declared the name-vector fields (`xnam`, `wnam`, `znam`, `unam`,
`enam`) as `string array`, which produced a hard `G0071 Type mismatch`
runtime error — GAUSS's classic `0$+"X"$+ftocv(...)` idiom produces a
character matrix, not the newer native `string array` type. Fixed by
declaring those fields `matrix`. Documented in `CLAUDE.md` so it isn't
rediscovered the hard way again.

**A pre-existing anomaly identified, not fixed**: while relocating the
symmetry-constrained table's print logic, noticed that the original code
pairs the *homogeneity-stage* `b`'s IV-residual-block point estimates with
the *symmetry-stage*'s standard errors/t/p-values in that one table row.
This was carried over unchanged (correct per the "structure-preserving, not
correctness-fixing" scope of this milestone) and flagged in `CLAUDE.md` for
review during Milestone 3/4 validation.

### Milestone 2 — Modular Source Split + Formula/Dataframe Entry Point — COMPLETE (2026-07-19)

**Scoping decision, stated explicitly**: the checklist below names six
things to split into separate files ("core estimation, IV first stage,
homogeneity/symmetry testing, elasticities, Slutzky diagnostics, printing").
Elasticities, Slutzky, printing, and the IV first stage were split out.
Homogeneity/symmetry testing was **not** split out of `quaidsFit()`'s core,
because unlike the IV first stage it is not cleanly separable: the starting
values, iteration loop, variance computation, overidentification test, and
symmetry test/symmetry-constrained stage all share heavily mutated
intermediate state (`m`, `gg`, `gw`, `ng`, and iteration-final `_beta`/
`lambda`/`lx`/`b_p`/`lx2`, which the variance and overidentification-test
formulas both need). Forcing a split now would mean either a long, brittle
inter-proc parameter list or inventing an "in-progress fit state" struct —
real maintainability value, but not urgent on pre-alpha code with no other
consumers, and safer to attempt after Milestone 3 gives this a validation
harness to catch regressions in a deeper refactor. This matches
`gauss-qardl`'s own stated "Roadmap Rules": build fixture infrastructure
before a broad rewrite, prefer small releasable increments. Full reasoning
in `CLAUDE.md`.

- [x] Split `src/quaids.src` into focused files: **done for IV first stage**
  (`quaidsiv.src`, private `_quaidsIVFirstStage()`), **elasticities**
  (`quaidselas.src`), and **Slutzky diagnostics** (`quaidsslutzky.src`).
  **Deferred** for "core estimation, homogeneity/symmetry testing" — see
  scoping decision above; these plus printing (`printQuaids()`) and the
  legacy wrapper (`quaids()`) remain in `quaids.src` as one cohesive unit,
  matching how `gauss-qardl`'s own `qardl.src` bundles `qardl()`/
  `qardlECM()`/`plotQARDL()`/etc. together while giving genuinely distinct
  features (`icmean.src`, `wtestlrb.src`, `ardlbounds.src`, `qirf.src`)
  their own files.
- [x] Evaluate routing the IV first-stage regression through `gmmFitIV`.
  **Decision: not adopted.** `gmmFitIV` is single-equation and, under
  `"onestep"`/`"unadj"` settings, mathematically identical to the classical
  2SLS already computed — no accuracy difference — but it does not expose
  the raw `zzi`/moment-matrix building blocks that `quaidsFit()`'s
  downstream system covariance and overidentification-test formulas need in
  a specific layout. Adopting it would add a package dependency for zero
  net simplification. Full reasoning in `CLAUDE.md`.
- [x] Add a dataframe entry point: `quaidsFull(data, shareVars, priceVars,
  totexpVar, instrVars, extraVars, aCtl)` (`src/quaidsformula.src`).
  **Not** a `"y ~ x1 + x2"` formula string, by design: AIDS/QUAIDS is a
  multi-equation system (N shares against N parallel prices) with no
  natural single-equation-formula representation. Column-name string
  arrays, matched by position, are the fit instead — documented in
  `quaidsformula.src`'s header and in `CLAUDE.md`.
- [x] Add formula-vs-matrix parity tests: `tests/quaids_formula_parity_test.e`,
  17 checks, including the `extraVars == 0` path — see Milestone 2
  Verification below.

#### Milestone 2 Verification

1. **Compile check** — all seven source files together. **PASS.**
2. **Behavioral parity (`quaids()` legacy wrapper)** — same procedure as
   Milestones 0/1: fixed-seed synthetic dataset, diffed against the
   untouched Milestone-0-era baseline. **PASS — zero differences**, run
   after the file split and again after the two bug fixes below.
3. **Schema test** (`tests/quaids_schema_test.e`, 34 checks) — re-run after
   the file split. **PASS.**
4. **New: formula parity test** (`tests/quaids_formula_parity_test.e`, 17
   checks) — builds the identical synthetic dataset as both plain matrices
   and a named-column dataframe (`asDF`/`dfaddcol`), estimates both ways,
   and asserts exact equality on `u`, `ivB`, `homogB`, `homogV`, `symcB`,
   `symStat`, and the final `b`/`v`/`bS`/`vS`, plus the `extraVars == 0`
   path against `quaidsFit(..., intcpt=0, ...)`. **PASS — 17/17**, after
   two real bug fixes (below).

**Two pre-existing bugs found and fixed**, both in the `intcpt == 0` branch
of `quaidsFit()`'s name-setup block — a branch that existed unchanged since
the original `aids_rev.src` but had never been exercised by any test or
example in this repo, because the synthetic fixture always passes a
non-zero `intcpt`:

1. `xnam` was read uninitialized (`G0152`) when `intcpt == 0`, since it was
   only assigned in the `else` branch.
2. After fixing #1 with a native string-literal assignment, assigning that
   into the `matrix`-typed `qOut.xnam` field threw `G0071 Type mismatch` —
   same class of bug as the Milestone 1 `string array` vs. `matrix` issue,
   different specific cause (native `string` literal vs. the legacy
   `0$+"X"`-built character-matrix type). Fixed with the `0$+` idiom.

Both fixes are scoped to the previously-dead branch; the already-tested
`else` branch was untouched, and re-running the Milestone 0/1 parity and
schema tests after the fix confirmed zero change to already-verified
behavior. See `CLAUDE.md` for the full GAUSS type-system notes this
surfaced (`type()` codes for matrix/string/string array, dataframe column
selections being plain type-6 matrices, and where GAUSS does vs. doesn't
coerce between the legacy character-matrix and native string types).

**Standard applied**: same as Milestones 0/1 — behavior-preserving changes
(file moves, the IV extraction) had to produce zero-diff output; genuinely
new code (`quaidsFull()`) had to be verified against the existing matrix API
on identical data, not just "ran without error." The two bugs found here
are a direct product of that standard: a parity test that actually exercises
a previously-dead code path is what caught them, not code review.

### Milestone 3 — Validation Fixture and Benchmark Harness — COMPLETE (2026-07-20)

- [x] Add deterministic synthetic fixtures (expand on `quaids_example.e`
  with actual pass/fail assertions instead of eyeballed printouts),
  covering LA-AIDS, iterated AIDS, and QUAIDS, each with and without IV.
  `tests/quaidsfixtures.src` (`_quaidsSyntheticDGP()`, a shared 5-good
  homogeneity/adding-up-true-by-construction generator, parameterized by
  quadratic-term and endogeneity switches) plus
  `tests/quaids_synthetic_validation_test.e` (22 checks across all 6
  model/endogeneity combinations). See "Seed sensitivity finding" below —
  this surfaced a real numerical-reliability issue in the iterative
  estimator, not just a green checkmark.
- [x] Identify a published-replication target, with explicit repo-owner
  approval before committing external data (given 2026-07-20). Used
  `Blanciforti86` (annual U.S. food-consumption data, 1947–1978, 4 food
  groups) bundled in the R package `micEconAids` (Arne Henningsen, GPL ≥ 2
  on CRAN), sourced from Blanciforti, Green & King (1986), *U.S. Consumer
  Behavior Over the Postwar Period: An Almost Ideal Demand System
  Analysis*, Giannini Foundation Monograph No. 40. Committed as
  `tests/fixtures/published/blanciforti86_food32.csv`, attribution and
  license note in `tests/fixtures/published/SOURCE.md`.
- [x] Add a cross-implementation comparison against R and Python (given
  explicit go-ahead to install both, 2026-07-20). R: installed
  `micEconAids` (CRAN, binary packages, no compilation needed) and ran
  `aidsEst(..., instNames=...)` (3SLS) with the same identification
  strategy GAUSS uses (instrument `log(xFood)` with `log(xAgg)`).
  **Result: close agreement, max abs difference ≈0.021** across
  alpha/beta/gamma, after fixing a real bug this comparison surfaced (see
  below). Python: hand-coded (no comparably-established Python AIDS
  package exists) independent replica of the same specification;
  broadly consistent but with larger residual differences on one equation,
  attributed to the from-scratch replica rather than to GAUSS since R
  agrees closely with GAUSS on exactly the coefficients where the Python
  replica diverges most (see `tests/fixtures/published/
  python_reference_check.py`'s header for the full accounting). Committed
  as `tests/quaids_published_validation_test.e` (11 checks, R numbers used
  as the hard assertion target; Python kept as documented supplementary
  evidence, not an assertion source, given the above caveat). Reference
  scripts (`generate_r_reference.R`, `python_reference_check.py`) are
  committed alongside the data for reproducibility.
- [x] Document tolerance policy for deterministic expected-output tests —
  see "Tolerance Policy" below.

#### Real bug found and fixed: Stone-index starting value used the wrong price matrix

The published-data cross-check (GAUSS vs. R, both on `Blanciforti86`, same
identification strategy) initially disagreed by an order of magnitude —
`beta` off by roughly 5x, not the few-percent gap expected between two
different-but-valid IV algorithms. Root cause, in `quaidsFit()`'s
"STARTING VALUE" block (`src/quaids.src`): `stone = prices*meanc(w)` was
applied to `prices` *after* it had already been converted to relative form
in columns `1:n-1` (each minus the reference good's price) while column
`n` stayed absolute — a mutation done earlier, for the homogeneity
reparametrization. Weighting that mixed relative/absolute matrix by mean
shares does not compute the Stone price index; algebraically (verified by
direct derivation, not just observation) it computes
`StandardStoneIndex − ln(p_n)·(1 − meanShare_n)`, a distortion that tracks
the reference good's own price trend rather than a valid deflator.

**Impact**: since `aCtl.maxiter == 1` (LA-AIDS, the Stone-index one-step
model) never iterates past this starting value, the distorted deflator
*was* the final answer for every LA-AIDS call using default (`aCtl.b0==0`)
starting values — not an occasional glitch. For `aCtl.maxiter > 1`
(iterated AIDS/QUAIDS), this only supplied a bad *starting point*; the
correct nonlinear `a(p)` formula used inside the iteration loop itself was
never affected. This likely also explains part of why the Milestone-3
seed-sensitivity probe (below) found so many non-converging seeds: a
materially-wrong starting point makes convergence failure more likely, on
top of whatever intrinsic conditioning issues remain.

**Fix**: reconstruct absolute prices before computing `stone`
(`(prices[.,1:n-1] + prices[.,n])~prices[.,n]`) rather than changing
anything about the relative-price convention used elsewhere in the proc —
confirmed correct by an isolated Python check (patch the formula, rerun,
watch the gap with R close from ~5x-off to matching within normal
cross-implementation noise) before touching `src/quaids.src`.

**This changes numerical output** for `aCtl.maxiter==1` calls (and, to a
lesser extent, shifts the iteration path — not necessarily the converged
answer — for `aCtl.maxiter>1` calls) relative to every prior milestone's
frozen baseline. That is expected and correct: those baselines were
captured from the original, buggy `aids_rev.src`. **The Milestone 0/1/2
"verified byte-for-byte identical" claims elsewhere in this document remain
true as historical statements about those specific milestones (structure-
preserving refactors of the code as it existed then) — they are not claims
that current output matches that old baseline anymore, and it
intentionally no longer does for `aCtl.maxiter==1`.** `examples/
quaids_example.e` (seed 11, `aCtl.maxiter=100`) was already one of the
non-converging seeds identified below even before this fix, so its
iteration path and final numbers changed too; this was not re-tuned to a
better-behaved seed as part of this fix, since doing so wasn't necessary to
validate the fix itself.

#### Seed sensitivity finding (numerical reliability)

While calibrating the synthetic fixtures' tolerances, a multi-seed probe
(8 seeds, `tobs=3000`, `aCtl.err=.0001`, `aCtl.maxiter=100`) found that the
**iterative estimator (QUAIDS and iterated linear AIDS) fails to converge,
or converges to numerically nonsensical estimates (errors of magnitude
200–2500 against true parameters of magnitude ~0.1–2), for roughly half of
random seeds** in this DGP family — independent of whether the model has a
quadratic term or genuine endogeneity (the same seeds failed or succeeded
across both `quadratic`/`endogenous` settings, holding `prices` fixed for a
given seed, which points at price-draw-dependent conditioning of the
iteration rather than something specific to QUAIDS or IV). The synthetic
fixtures deliberately use `seed=204`, one of the seeds confirmed to converge
cleanly across all six model/endogeneity combinations, and that choice is
called out in `quaids_synthetic_validation_test.e`'s own comments — this is
not silently cherry-picked. This finding itself is valuable Milestone-3
output: it identifies a real robustness gap (the iterated FGLS estimator
has no globally-convergent guarantee and no fallback/damping for bad
starting points) worth a dedicated numerical-reliability pass once more of
the roadmap is built out — likely as part of hardening work analogous to
`gauss-qardl`'s Milestone 13. Not fixed here beyond the one confirmed
starting-value bug above; a full numerical-reliability pass (e.g. damped
iteration, multiple starting points, convergence diagnostics surfaced to
the caller) is out of scope for a validation milestone.

**Update, Milestone 12 (2026-07-23)**: this informal 8-seed probe never
survived as a committed artifact anywhere in this repo's history (its
exact numbers could not even be independently reproduced when this was
checked). Milestone 12 replaced it with a real, committed 200-seed sweep
(`tests/quaids_convergence_sweep.e`) and applied one confirmed bugfix plus
one evidence-backed opt-in mitigation (`aCtl.relax`) — see the Milestone
12 section below for the full, precise breakdown (this "roughly half"
estimate turned out to understate iterated AIDS's failure rate somewhat
and QUAIDS's failure rate substantially: 58%/76% measured at default
settings, not ~50%/~50%).

#### Tolerance Policy

Deterministic synthetic-fixture tests in this repo (`tests/*_test.e`)
follow two different standards depending on what's being checked:

- **Structure-preserving refactors** (Milestones 0–2: renames, file moves,
  the `quaidsFit()`/`printQuaids()`/`quaids()` split, the IV-stage
  extraction) are held to **exact/byte-identical equality** against a
  frozen prior-behavior baseline. Nothing here should introduce numerical
  drift, so any difference at all is a fail. This is what
  `examples/quaids_example.e`'s parity check and
  `quaids_formula_parity_test.e`'s cross-API checks do
  (`maxc(maxc(abs(a-b))) == 0`). This standard applies to *structural*
  changes, not correctness fixes: the confirmed Stone-index bug fix
  documented above intentionally breaks byte-parity against the
  pre-fix/pre-Milestone-0 baseline for `aCtl.maxiter==1` calls, because the
  old baseline was itself wrong. After a correctness fix, future structural
  refactors should be checked for byte-parity against a freshly captured
  *post-fix* baseline, not the old one.
- **Statistical recovery fixtures** (Milestone 3 synthetic validation) use
  an **absolute-error tolerance calibrated against an observed multi-seed
  probe, not a guessed number** — see `quaids_synthetic_validation_test.e`.
  Structural coefficient rows: `0.10`. The IV-residual coefficient row
  (consistently ~10x noisier than every other row across every
  model/endogeneity combination tested — see the seed-sensitivity finding
  above): `0.50`. LA-AIDS (Stone index, one-step): `1.20` throughout,
  looser because Stone-index approximation bias is a real, expected
  property of that method, not test slack. Sample size (`tobs=3000`) and
  seed (`204`) are fixed and documented, not swept — this is a regression
  guard against the *implementation* drifting from correct behavior on a
  known-good case, not a power analysis of the estimator.
- Tolerances are **not** meant to certify general-purpose statistical
  accuracy across arbitrary data — that is what the deferred
  published-replication and cross-implementation comparisons above are for.

### Milestone 4 — Hypothesis Testing Completeness — COMPLETE (2026-07-20)

- [x] Add a standalone homogeneity Wald/LR test (unrestricted vs.
  homogeneity-constrained), not just the qualitative "near-zero reference
  price effect" signal. New `quaidsHomogeneityTest(qOut)`
  (`src/quaidstests.src`), a Wald test on an unconstrained
  (`aCtl.homogenous=0`) fit's recovered gamma matrix: `df = n-1`. Validated
  for both **size** (fails to reject, p=0.63, on a homogeneity-true-by-
  construction fixture) and **power** (rejects, p≈0, on a fixture with a
  deliberate, clean homogeneity violation injected into the observed
  shares) — see "New hypothesis tests" below for how the exact restriction
  vector/covariance were derived and why the first attempt was wrong.
- [x] Add a joint homogeneity+symmetry test. New `quaidsJointTest(qOut)`
  (`src/quaidstests.src`), same unconstrained-fit input, `df = (n-1) +
  (n-1)(n-2)/2`. Also validated for size and power.
- [x] Formalize the existing symmetry-given-homogeneity test and the
  existing overidentification test as independently tested (not
  necessarily independently *callable* as separate procs — see the scoping
  note below, which extends Milestone 2's coupling finding).
  `tests/quaids_hypothesis_tests_test.e` adds: a **power** check for the
  symmetry-given-homogeneity test (previously only implicitly
  size-checked; now confirmed to reject on a deliberately asymmetric-but-
  homogeneous fixture, p≈0), and the **first-ever exercise of the
  overidentification test** in this repo's history — every fixture through
  Milestone 3 used exactly-identified instruments (`ninst==nu`), so
  `qOut.overidValid` was always `0` and that branch had literally never
  run. A new 2-instrument fixture confirms it runs, has the right shape/df,
  and doesn't spuriously reject when both instruments are valid by
  construction.
- [x] Document degrees of freedom and asymptotic assumptions for each test
  — see "New hypothesis tests" below and the header comment of
  `src/quaidstests.src`.

#### Scoping note: why the existing tests weren't extracted into standalone procs

Milestone 2 declined to split `quaidsFit()`'s overidentification-test and
symmetry-test computations out of the main estimation proc, because they
depend on heavily mutated intermediate state from the iteration/variance
stages (`Ji`, `Sgma`, `S`, `O`, `D`, `zzi`, `m1`, and iteration-final
`_beta`/`lambda`/`lx`/`b_p`/`lx2`) that would otherwise need threading
through a long, brittle parameter list. That coupling is unchanged by this
milestone (nothing about the estimation core moved), so the same reasoning
applies here: those two tests remain computed inline as part of
`quaidsFit()`, exposed as `qOut` fields, not as separate callable procs.
The two genuinely *new* tests (`quaidsHomogeneityTest`, `quaidsJointTest`)
**are** standalone, independently callable procs — they only need the
*already-finished* `qOut.b`/`qOut.v` from an unconstrained fit, not any
of that intermediate iteration state, so there was no coupling problem to
work around for them.

#### New hypothesis tests: derivation and validation

Both new tests are Wald tests built the same way: extract a linear
combination `L` such that `L'*vec(qOut.b)` is the vector of restrictions
being tested, use `L'*qOut.v*L` as its covariance (`qOut.b`/`qOut.v` here
must come from an **unconstrained**, `aCtl.homogenous=0` fit — the final,
absolute-price-form gamma matrix and its covariance), and compute
`stat = r'*inv(V)*r ~ chi2(df)`.

- **Homogeneity** (`df = n-1`): the restriction is `sum_j gamma_ij = 0` for
  each independently-estimated equation `i = 1..n-1` (equation `n` is
  recovered from the others via adding-up and contributes no new
  information to a Wald test, matching the `n1 = n-1` convention used
  throughout this library).
- **Joint** (`df = (n-1) + (n-1)(n-2)/2`): homogeneity's `n-1` restrictions
  plus symmetry restrictions `gamma_ij = gamma_ji` for `i<j`,
  `i,j = 1..n-1`. Note a **symmetric** gamma matrix with adding-up already
  imposed automatically satisfies homogeneity too (row `i` sum = `sum_j
  gamma_ij` = `sum_j gamma_ji` [symmetry] = column `i` sum = 0 by
  adding-up) — so there is no separate "symmetry only, given adding-up, on
  a fully unconstrained fit" test offered; test joint, or use the existing
  symmetry-given-homogeneity test if homogeneity itself is not in
  question.

**The first implementation attempt was wrong**, caught by validating size
before trusting the formula: the docstring for `quaidsFit()` describes an
internal *reparametrized* representation (used mid-computation, before the
"recovers absolute price effects" step) where a row sum stands in for one
of the raw price coefficients. Reading that as describing `qOut.b`
directly (i.e., assuming a single row already *was* the row-sum statistic)
gave a homogeneity test that rejected with `p ≈ 0` on a fixture where
homogeneity is true by construction — a dead giveaway of a wrong formula,
not a real finding. Re-deriving from the actual recovery code (`qOut.b`
holds the raw, non-reparametrized gamma post-recovery) and summing
*across* the price rows for each equation, rather than reading a single
row, fixed it: `p = 0.63` on the true-null fixture, `p ≈ 0` on a
deliberately-violated one. Constructing that violated fixture also took
two attempts — a hand-built asymmetric gamma matrix turned out to be
internally inconsistent (the price aggregator `a_p` uses a quadratic form
`p'*Γ*p`, which is mathematically invariant to using `Γ` or `Γ'`, so an
asymmetric "true" gamma silently degenerates to its own symmetrized
average inside `a_p` while the share equations still see the full
asymmetric version — not wrong, just not what was intended, and reflected
in bad recovery). Injecting a clean, explicit violation directly into the
observed shares instead (`w[.,1] += c*prices[.,1]`, `w[.,2] -=
c*prices[.,1]`, preserving adding-up exactly) sidestepped that and gave a
fixture that worked as intended. Both dead ends are a demonstration of why
size *and* power checks matter — a formula that merely "runs" proves
nothing.

### Milestone 5 — Elasticities and Diagnostics Generalization — COMPLETE (2026-07-20)

- [x] Generalize `elas()`/`elas_()` to accept arbitrary evaluation points
  (currently hardcoded to mean/Q1/median/Q3 inside `quaids()`).
  **Re-scoped based on what the code actually did**: `quaidsElas_()`
  already accepted any point as an argument (`intcpt`/`prices`/`totexp` are
  point values, not sample statistics) — the real gap was that
  `quaidsElas()` mixed computation with printing, and `quaids()` only ever
  called it at four fixed points, so there was no clean, silent,
  struct-returning way to ask for elasticities anywhere else. Split
  `quaidsElas()` into `quaidsElasFit()` (silent, returns `quaidsElasOut`:
  point estimates + delta-method standard errors, no printing) and
  `printQuaidsElas()` (the separated printer), mirroring the
  `quaidsFit()`/`printQuaids()` split from Milestone 1. `quaidsElas()`
  itself is now a thin wrapper (`quaidsElasFit()` then
  `printQuaidsElas()`) — unchanged signature, **verified byte-for-byte**
  identical printed output on `examples/quaids_example.e`.
  `tests/quaids_elasticities_test.e` (17 checks) validates the split
  (parity against `quaidsElas_()` directly) and, more importantly,
  validates *correctness away from the four standard points* using three
  **exact** algebraic identities (Engel aggregation, Cournot aggregation,
  elasticity homogeneity — consequences of adding-up/homogeneity holding,
  not approximations) at a real out-of-sample observation and at a fully
  synthetic counterfactual price scenario. All held to floating-point
  precision (~1e-16).
- [x] Keep the Slutzky-eigenvalue negativity diagnostic as the default
  always-on check. Unchanged — `quaidsSlutzky()` already accepted an
  arbitrary `intcpt`/`prices`/`totexp` sample (any number of rows) as
  input, so it was already general in the same sense the elasticities
  functions needed to become; no code change was needed here, and
  `quaids()` still calls it unconditionally. Confirmed unaffected by the
  full regression suite.
- [x] Scope and, if justified, implement optional local curvature imposition
  (Diewert-Wales Cholesky reparametrization) as an opt-in estimation mode
  built on `optmt`/`cmlmt` — P2, not a release blocker. **Scoped, not
  implemented.** Even the reference implementation used for Milestone 3's
  validation, R's `micEconAids`, only offers curvature *diagnosis*
  (`aidsMono()`, `aidsConcav()` — check monotonicity/concavity post-hoc,
  matching what `quaidsSlutzky()` already does here) and does not offer
  curvature *imposition* as a constrained-estimation mode. That weakens the
  case for this GAUSS library needing to leap ahead of the reference
  implementation on a P2, "if justified" item. Revisit if a concrete use
  case emerges; not pursued now.

### Milestone 6 — Reporting via `pubtable` — COMPLETE (2026-07-20)

- [x] Add `pubtable_quaids.src` following the `pubtable_qardl.src` pattern
  (`#ifDef QUAIDS_SDF_INCLUDED` guard, `ptModelFromQuaids`, `ptFromQuaids`).
- [x] Route elasticity tables and coefficient tables through `pubtable`
  model objects in addition to the console `printfm()` output.
- [x] Add LaTeX/Markdown/CSV export examples.

**Where the adapter lives, and why that diverges from the `pubtable_qardl.src`
precedent**: `pubtable_qardl.src` is not part of the `gauss-qardl` git repo
at all — it is bundled *inside the installed pubtable package itself*
(`c:\gauss26\pkgs\pubtable\src\pubtable_qardl.src`, listed in pubtable's own
`package.json` `src` array alongside its Aptech-authored `cmlmt`/`maxlikmt`/
`optmt`/`tsmt` adapters). Physically matching that precedent for
`pubtable_quaids.src` would have meant writing into a shared, installed
package outside this repo's git history — a change that would affect every
other project on this machine that loads `pubtable`, not something
reversible by a normal `git` operation in `gauss-aids-model`. Given the
choice (explicitly asked of the repo owner rather than assumed), the adapter
instead lives at `src/pubtable_quaids.src`, self-contained and git-tracked
in this repo, following the same "no file self-includes another" convention
already used by every other file in `src/` (see the "GAUSS language
conventions" section of `CLAUDE.md`) — a caller `#include`s `quaids.sdf`,
`quaids.src` (or at least `quaidselas.src`), `pubtable.sdf`/`pubtable.src`
(or `library pubtable;`), and finally `pubtable_quaids.src`, in that order.
It matches the *pattern* (naming, `#ifDef QUAIDS_SDF_INCLUDED` guard,
`ptModelFromX`/`ptFromX` function shapes, `dynargsGet`) exactly, just not
the physical file location. Not added to `package.json`'s `src` array,
since (unlike every other file there) it has a hard compile-time dependency
on `pubtable.sdf`'s `ptModel`/`ptTable` struct types (the proc return-type
annotations `proc (struct ptModel) = ...` are outside the `#ifDef` guard,
so they need those types declared regardless of whether `QUAIDS_SDF_INCLUDED`
is defined) — adding it to `src` would make `pubtable` a hard dependency for
the whole package to even compile, contradicting `package.json`'s empty
`deps` array. This mirrors how `tests/fixtures/published/generate_r_reference.R`/
`python_reference_check.py` are real, working, documented parts of this
repo without being part of the installable package.

**A required include-guard addition**: `pubtable_quaids.src`'s `#ifDef
QUAIDS_SDF_INCLUDED` branches need that symbol defined by something —
`quaids.sdf` did not previously guard itself the way `qardl.sdf` does
(`#ifndef QARDL_SDF_INCLUDED` / `#define QARDL_SDF_INCLUDED` / ... /
`#endif`). Added the same guard to `src/quaids.sdf` (harmless for every
existing caller, since none of them included it twice) specifically so
`pubtable_quaids.src` has a symbol to test.

**A real, empirically-verified type-system finding — not just an analogy
to the Milestone 1 lesson**: `quaidsOut`/`quaidsElasOut` name vectors
(`xnam`, `wnam`, `unam`, ...) are legacy character matrices (GAUSS type 6),
but `pubtable`'s `ptModel.termNames`/`ptTable.rowNames`/`colNames` are
natively typed `string array` (type 15), and `ptModel.name`/`ptTable.title`
are scalar native `string` (type 13). CLAUDE.md already documented that
assigning a bare native `string` into a `matrix`-typed struct field throws
`G0071 Type mismatch`; this milestone needed the *reverse* direction (a
legacy char-matrix into a `string array`/`string`-typed field), which is a
different code path and was not previously verified — so it was tested
directly with `tgauss`, not assumed. Confirmed empirically: direct
assignment throws `G0071` there too. **There is no dedicated conversion
builtin** (`strtrim()` was tried first, since it looked like the obvious
candidate — it errors with "Invalid argument type" on a legacy char-matrix
input). The working idiom, also confirmed empirically: concatenating a
legacy char-matrix with a native string via `$|` forces element-wise
conversion to a native string array (`cm $| ""`, then slice off the trailing
blank row: `(cm $| "")[1:rows(cm)]`); indexing a *single* row of the result
with a scalar index (`sa[1]`, not `sa[1:1]`) further demotes it to a true
scalar `string` (type 13) for `ptModel.name`/`ptTable.title`. Both idioms
are `_ptQuaidsToStrArray()`/`_ptQuaidsToStr()` in `pubtable_quaids.src`.

**A real row-count bug found by running against a real fit, not by
inspection**: the first draft of `ptModelFromQuaids()` built row names from
only the "structurally interpretable" blocks (`qOut.xnam` | `GAMMA_`+
`qOut.wnam` | `BETA_LX` | `LAMBDA_LX2`), mirroring how `quaidsElas_()` reads
`b` — but `quaidsElas_()` only *reads* the first `1+nint+n+nendog` rows of
`b` and silently ignores the rest; it does not mean `qOut.bestB` has only
that many rows. `qOut.bestB`/`qOut.bS` always have `nu` additional trailing
rows for the IV control-function residual coefficient(s) (`qOut.unam`,
always `nu >= 1` since `quaidsFit()` always treats log total expenditure as
endogenous — see `qOut.ng = 1+nint+n1+nendog+nu` in `src/quaids.src`).
Running the adapter against a real `quaidsFit()` QUAIDS/IV result
immediately threw `ptModelSetNames: termNames must contain 10 labels` (9
built vs. 10 actual) — caught by testing against real output, not by
re-reading the formula. Fixed by appending `qOut.unam`-derived names for
the trailing block; a coefficient *report* arguably should show the fitted
residual coefficients anyway, since `printQuaids()`'s own console table
already reports them (the "Residuals of instrumental regressions" row).
Re-verified against LA-AIDS (`linear=1`), QUAIDS (`linear=0`), and both
`homogenous=1`/`homogenous=0` fits to confirm the row-count formula holds
across all four combinations, not just the one that first exposed the bug.

**What was built**:
- `src/pubtable_quaids.src`: `ptModelFromQuaids(name, qOut, eqIdx)` /
  `ptFromQuaids(qOut)` (one coefficient column per good via
  `ptModelCompare`, mirroring `pubtable_qardl.src`'s per-quantile
  `ptFromQardl`) for `quaidsOut`; `ptModelFromQuaidsElas(name, elasOut)` /
  `ptFromQuaidsElas(elasOut)` (income elasticities) and
  `ptTablesFromQuaidsElas(elasOut)` (3-table bundle: income elasticities,
  uncompensated/Marshallian price elasticities, compensated/Hicksian price
  elasticities — the latter two built directly as `ptTable`s via the
  internal `_ptQuaidsElasMatrixTable()` helper, since an `n x n` matrix
  with a value row and an `(se)` row per good does not fit `ptModel`'s
  single-coefficient-vector shape) for `quaidsElasOut`; and
  `ptFromQuaidsFamily(x)` (an `isStructType`-based dispatcher, mirroring
  `ptFromArdlFamily`).
- `examples/pubtable_export_example.e`: manual, eyeball-comparison example
  (no assertions, matching `quaids_example.e`'s own style) exporting a
  coefficient table and all three elasticity tables to `.tex`/`.md`/`.csv`.
- `tests/quaids_pubtable_test.e` (30 checks): exact numeric parity between
  `ptModel.estimates`/`stdErrors` and the `qOut.bestB`/`qOut.bestV`/
  `elasOut.er`/`elasOut.ser` values they're built from (not just "it
  runs"); row/column shape and title checks; the dispatcher tested against
  both struct types; and an end-to-end export smoke test that writes real
  `.tex`/`.md`/`.csv` files, reads them back, and checks their content
  (booktabs `\begin{tabular}`, Markdown pipes, CSV commas, and specific
  row-label substrings) — not just that `ptExport()` returns without
  error.
- `.gitignore`: added the specific generated export filenames from both
  the example and the test (not a blanket `*.tex`/`*.md`/`*.csv` pattern,
  which would have also hidden `CLAUDE.md`/`GOLD_STANDARD_TODO.md` and the
  committed `tests/fixtures/published/blanciforti86_food32.csv`).

**Requires `pubtable` installed** (this machine has it at
`c:\gauss26\pkgs\pubtable`) to run the new example/test — same "installed
locally, not a repo dependency" status as R/Python for the Milestone 3
published-data cross-checks. `package.json`'s `deps` stays empty; this is
optional, activated-by-inclusion functionality, not a hard package
dependency.

### Milestone 7 — Package Build and Release Tooling — COMPLETE (2026-07-20)

- [x] `package.json` (name, version, `src` array, deps, keywords, license)
  matching `dccelib`/`qardl` conventions — already existed since Milestone
  0; re-verified consistent.
- [x] `tests/run_source_tests.ps1`-style runner and a package-manifest
  consistency check (`tests/verify_package_manifest.ps1`).
- [x] Repeatable package build/install scripts (`scripts/build_lcg.ps1`,
  `scripts/build_package.ps1`, `scripts/verify_release_artifact.ps1`,
  `scripts/run_release_verification.ps1`) and an installed-package smoke
  test (`library quaids;` public API gate, `tests/package_public_api.e`),
  matching `qardl`'s `tests/package_public_api.e`.
- [x] `CHANGELOG.md`, reconstructing the 0.1.0-0.5.0 version history from
  `GOLD_STANDARD_TODO.md`'s own milestone records. **Not tagging a git
  release as part of this milestone** — nothing in this repo has been
  committed yet (every milestone's changes, 0 through 7, are staged but
  uncommitted, per the "never commit unless asked" policy this whole
  engagement has followed), and a tag requires a commit to point at.
  Version-numbering infrastructure (`CHANGELOG.md`, `package.json`) is in
  place; the actual `git commit`/`git tag` is a repo-owner decision for
  whenever they choose to commit this work.

Scripts adapted from `gauss-qardl`'s `scripts/`/`tests/` tooling
(`build_lcg.ps1`, `build_package.ps1`, `verify_release_artifact.ps1`,
`run_release_verification.ps1`, `verify_package_manifest.ps1`,
`run_source_tests.ps1`, `package_public_api.e`), scaled down for this
repo's smaller current scope:

- `verify_release_artifact.ps1`'s `requiredEntries` list omits
  `README.md`/`docs/COMMAND_REFERENCE.md` (Milestone 8, not built yet) —
  add them once Milestone 8 lands, noted in that script's own header
  comment.
- `run_release_verification.ps1` omits `gauss-qardl`'s separate
  new-model-benchmark/validation-benchmark/examples-smoke scripts, since
  the equivalent validation already lives inside `run_source_tests.ps1`'s
  7 tgauss test files (in particular `quaids_synthetic_validation_test.e`
  and `quaids_published_validation_test.e`).
- `run_source_tests.ps1` checks this repo's own `PASS`/`FAIL`-line and
  `ALL N CHECKS PASSED`/`N CHECKS FAILED` convention (documented in
  `CLAUDE.md`'s "Testing status" section as more reliable than `tgauss`'s
  process exit code for this harness), not just GAUSS-level compile/
  execute error text the way `gauss-qardl`'s version does.
- `tests/package_public_api.e` builds its own small inline synthetic
  dataset (the same DGP shape as `examples/quaids_example.e`) rather than
  reusing `tests/quaidsfixtures.src`'s private `_quaidsSyntheticDGP()` --
  that helper is tests/-only source, not part of the installed package,
  and the point of this test is to exercise exactly what an
  installed-package consumer actually has available.
- `pubtable_quaids.src` is deliberately not exercised by
  `package_public_api.e`: it is not in `package.json`'s `src` array (see
  Milestone 6), so `library quaids;` does not load it.

**No version bump for this milestone**: build/release tooling and
`CHANGELOG.md` don't change GAUSS public API surface (no new/changed
procs in `src/`), so per this repo's established policy (version bumps
are keyed to public API surface changes, not every milestone — see
Milestone 3's R/Python reference scripts, which also didn't bump the
version), the package stays at `0.5.0`.

**Real bugs found by actually building, installing, and running the
package — not by re-reading the scripts**, following this repo's
established validation standard (never trust a derived formula or script
without running it against a real case first):

1. **`build_package.ps1`'s cleanup step deleted the entire staged
   `examples/`/`tests/` directories**, not just the generated run
   artifacts it was meant to strip. `Get-ChildItem -LiteralPath <dir>
   -Include <patterns> -Recurse` silently ignores `-Include` when the base
   path isn't itself a wildcard — a known PowerShell footgun — so
   `-Recurse` returned every file with no effective filter, and
   `Remove-Item -Force` deleted all of them. Caught immediately by
   `verify_release_artifact.ps1` failing with "missing required entry:
   examples/quaids_example.e" the first time the script actually ran.
   Fixed by removing named files by explicit literal path (no
   `-Include`/`-Recurse` combination) plus a `-Filter` (not `-Include`)
   pass for `*.log`, which does not have this bug.
2. **`build_lcg.ps1`'s proc-detection regex only matched one of the three
   GAUSS proc-declaration forms actually used in this codebase**:
   `proc (struct X) = name(...)` (matched), but not `proc N = name(...)`
   (bare digit return count, e.g. `proc 3 = quaidsElas_(...)`) or
   `proc name(...)` (no return spec at all, e.g. `proc quantile(x, s);`).
   This silently dropped `quaidsSlutzky`, `_quaidsIVFirstStage`, the
   legacy `quaids()` wrapper, `printQuaids`, `quaidsElas_`,
   `printQuaidsElas`, `quaidsElas`, and a private `quantile` helper from
   the generated `.lcg` catalog — invisible via every source-tree
   `#include`-based test (which doesn't go through the catalog at all),
   surfaced only as `Undefined symbol` errors from `library quaids;` when
   `tests/package_public_api.e` actually called them against a real
   install. Fixed by extending the regex to match all three forms;
   verified the regenerated catalog lists every proc in every `src/` file.
3. **A genuinely pre-existing, previously-invisible bug in
   `src/quaids.src` itself**: a private `quantile(x, s)` helper
   (duplicating GAUSS's builtin `quantile()`) that the original author
   clearly intended to delete was left accidentally live, because GAUSS
   comments do not nest and the wrapping "delete this" comment's own
   doc-header used an inner `/**...**/`-style block whose closing marker
   closed the *outer* comment early. This has been silently live and
   silently duplicating the builtin's behavior at its 3 call sites (in the
   legacy `quaids()` wrapper's elasticities-at-four-points block) since
   before Milestone 0 — invisible via `#include`-based compilation (which
   just locally shadows the builtin name within that compile unit), but a
   real GAUSS builtin name cannot be redefined via `library`-based lazy
   loading, so it surfaced as `Undefined symbol: 'quantile'` resolving
   `quaids.src`'s *own* proc definition once the catalog fix above let
   `library quaids;` actually try to load it. Fixed by deleting the dead
   code outright (matching the original author's evident intent) rather
   than just repairing the comment nesting — the 3 call sites now
   correctly resolve to the GAUSS builtin, the same as
   `quaidsslutzky.src`'s identical `quantile()` calls already did. Full
   regression suite (all 7 source-tree tests) re-run afterward to confirm
   no numeric-output regression outside the (expected, and previously
   untested) legacy quartile-elasticities block.
4. A minor self-inflicted bug while writing bug #3's own explanatory
   comment: GAUSS's lexer does not tolerate literal `"` characters inside
   a `/* ... */` block comment (an odd count breaks it with `error G0097
   String not closed`, even though the characters are inside a comment,
   not a string) — caught immediately by re-running the test suite, fixed
   by rephrasing the comment without quote characters.

**A real install location decision, asked of the repo owner rather than
assumed**: fully validating `tests/package_public_api.e` requires
`library quaids;` to resolve, which means installing the built package
into GAUSS's real, shared package directory (`c:\gauss26\pkgs\quaids`) --
not touching any existing package, but still writing outside this git
repo into shared machine state, the same category of decision as the
`pubtable_quaids.src` location question at Milestone 6. Asked; repo owner
chose a real install. `c:\gauss26\pkgs\quaids` now exists as a working
installed copy of the package (verified via `library quaids;` +
`tests/package_public_api.e`), alongside `qardl` and `pubtable`.

**Verification**: `scripts/run_release_verification.ps1 -BuildArtifact
-ForceArtifact -InstallArtifact` run end to end -- all 7 source-tree tests
(150 checks) pass, the release `.zip` is built and verified (contains
every file `package.json`'s `src` array promises plus the root files/dirs
this repo currently ships), the artifact is installed to
`c:\gauss26\pkgs\quaids`, and `tests/package_public_api.e` passes against
that real installed copy via `library quaids;` (`quaidsControlCreate`/
`getDefaultQuaidsControl`, `quaidsFit`/`quaids`, `quaidsFull`,
`quaidsElasFit`/`quaidsElas`/`printQuaidsElas`, `quaidsSlutzky`,
`quaidsHomogeneityTest`/`quaidsJointTest`).

### Milestone 8 — Documentation — COMPLETE (2026-07-21)

- [x] `README.md` as the front door (install, quick start, model choices).
- [x] `docs/COMMAND_REFERENCE.md` plus one `docs/command-reference/*.md` page
  per public proc.
- [x] `docs/USAGE_GUIDE.md` covering LA-AIDS vs. iterated AIDS vs. QUAIDS,
  with/without IV, formula vs. matrix API.
- [x] `docs/METHODOLOGY_NOTES.md` documenting the exact estimator (iterated
  linearized/nonlinear FGLS with cross-equation homogeneity/symmetry
  restrictions imposed via minimum distance), citing Deaton & Muellbauer
  (1980) and Banks, Blundell & Lewbel (1997).
- [x] `docs/FEATURE_SUPPORT_MATRIX.md` (model family x
  diagnostics/tests/elasticities/export/IV support).
- [x] `CLAUDE.md` context file for future Claude Code sessions, matching the
  one in `gauss-qardl` — already existed and has been kept synchronized
  with every milestone since Milestone 0; no further action needed beyond
  what already happens as part of each milestone's own write-up.

**Scope**: 18 command-reference pages, one per public proc across
`quaids.sdf`'s load-bearing `src/` files (`quaidsControlCreate`,
`getDefaultQuaidsControl`, `quaidsFit`, `printQuaids`, `quaids`,
`quaidsFull`, `quaidsHomogeneityTest`, `quaidsJointTest`, `quaidsElasFit`,
`printQuaidsElas`, `quaidsElas`, `quaidsSlutzky`) plus the optional
`pubtable_quaids.src` adapter (`ptModelFromQuaids`, `ptFromQuaids`,
`ptModelFromQuaidsElas`, `ptFromQuaidsElas`, `ptTablesFromQuaidsElas`,
`ptFromQuaidsFamily`) — documented despite being outside `package.json`'s
`src` array, since they're real, working, public API surface (mirroring
how `README.md`/`USAGE_GUIDE.md` also cover the optional `pubtable`
export path).

**Followed through on two Milestone 7 promises rather than leaving them as
stale TODOs**: both `tests/verify_package_manifest.ps1`'s header comment
("Add that check here once docs/COMMAND_REFERENCE.md exists") and
`scripts/verify_release_artifact.ps1`'s header comment ("Add `README.md`
and `docs/COMMAND_REFERENCE.md` to requiredEntries once Milestone 8
lands") explicitly deferred work to this milestone. Both are now done:

- `tests/verify_package_manifest.ps1` cross-checks docs/COMMAND_REFERENCE.md
  against the actual source the same way `gauss-qardl`'s version does:
  every documented proc must actually be defined somewhere in `src/`
  (including `pubtable_quaids.src`, via the same intentionally-unlisted
  allowlist the src-array check already uses), and every linked
  command-reference page must exist. **Verified the check actually
  catches a real problem**, not just that it runs: temporarily renamed one
  documented link to a nonexistent proc name, confirmed the script threw
  with a clear error identifying it, then reverted.
- `scripts/verify_release_artifact.ps1`'s `requiredEntries` now includes
  `README.md` and all four top-level `docs/*.md` files.
- Full release pipeline (`scripts/run_release_verification.ps1
  -InstallArtifact`) re-run end to end afterward to confirm the rebuilt
  artifact (now including `docs/`), the real reinstall to
  `c:\gauss26\pkgs\quaids`, and `tests/package_public_api.e` against it all
  still pass — not just that the new docs render.

**No version bump**: documentation doesn't change GAUSS public API
surface, so per this repo's established policy the package stays at
`0.5.0`.

### Milestone 9 — Final Gold Standard Integration Gate — COMPLETE (2026-07-22)

- [x] Source tests pass; installed-package tests pass; all examples run
  against the installed package.
- [x] Package exports match public docs.
- [x] At least one published or independently reproduced validation exists
  per model family (LA-AIDS, iterated AIDS, QUAIDS) — **with one honestly
  documented exception**; see below.
- [x] Remaining unsupported features (e.g. curvature imposition, if deferred)
  are explicitly documented rather than silently absent.
- [x] Package artifact, metadata, changelog, and docs have matching version
  numbers.

This milestone is a genuine gate, not a rubber stamp: running it surfaced
three real, previously-undetected gaps, each found by actually exercising
the system rather than re-reading it — the same standard applied at every
prior milestone.

**Finding 1 — examples didn't match what the docs promised.** README.md,
USAGE_GUIDE.md, and every command-reference page (all written at
Milestone 8) document `library quaids;` as the primary usage pattern, since
the package became genuinely installable at Milestone 7. But
`examples/quaids_example.e` and `examples/pubtable_export_example.e` still
`#include`d the source tree directly — a leftover from before Milestone 7,
when there was no installable package to load. Fixed: both examples now use
`library quaids;` (`pubtable_export_example.e` additionally needs a bare
`#include quaids.sdf` — confirmed empirically that `library quaids;` alone
does not activate `pubtable_quaids.src`'s `#ifDef QUAIDS_SDF_INCLUDED`
guard, since `library` lazily compiles individual procs on demand rather
than eagerly running `quaids.sdf`'s `#define`; explicitly including the
`.sdf`, resolved via the installed package's search path, does activate it
— matching exactly what `pubtable`'s own bundled `pubtable_qardl.src`
documents as required for `qardl.sdf`). Both examples re-run against the
freshly rebuilt/reinstalled package and produce the same output as before.
CLAUDE.md's examples/ rationale updated to match (the "no installable
package build yet" justification was itself stale since Milestone 7).

**Finding 2 — the installed-package gate didn't exercise two of its own
required procs.** Auditing "package exports match public docs" line by
line (every proc documented in `docs/command-reference/*.md` that's in
`package.json`'s `src` array) found that `tests/package_public_api.e` never
actually called `printQuaids()` or `quaidsElas()` directly — only their
split components (`quaidsFit`+manual field checks, `quaidsElasFit`+
`printQuaidsElas`). Both are real, required, `package.json`-listed public
procs; a stale `.lcg` catalog entry or load-order bug affecting either one
specifically would have passed this gate undetected. Fixed by adding direct
calls to both; re-ran the full pipeline (rebuild, reinstall, gate) to
confirm the fix and that nothing else broke.

**Finding 3 — published-data validation only covered one of three model
families**, honestly assessed rather than checked off by assumption.
Extended `tests/quaids_published_validation_test.e` to also validate
**iterated AIDS** (`aCtl.linear=1, aCtl.maxiter>1`) against R
`micEconAids::aidsEst(method="IL", ...)` — the Iterated Linear Least
Squares Estimator (Blundell & Robin 1999), which uses the same
starting-value/iteration structure as `quaidsFit()` (LA-AIDS starting
point, then iterate with the translog price index). Observed max absolute
difference ~0.11 (vs. ~0.021 for the LA-AIDS/3SLS comparison), tolerance
set to `0.15` — wider for a real, understood reason: `micEconAids`'s
`method="IL"` does not support instrumental variables (confirmed by
direct testing — combining `method="IL"` with `instNames` **segfaults**
R's `aidsEst` rather than erroring cleanly), so that reference is SUR-only,
while GAUSS's iterated fit always instruments log total expenditure. The
comparison therefore spans both a different estimation algorithm and an
IV-vs-no-IV difference, not just the former. 8 new checks, all pass
(`tests/quaids_published_validation_test.e` is now 19 checks total).
**QUAIDS has no independent reference implementation available** —
`micEconAids` does not implement a quadratic log-expenditure term at all,
and no other comparably-established QUAIDS implementation exists (per the
Milestone 3 search that also produced the from-scratch Python replica,
kept as supplementary evidence only, not a QUAIDS reference). QUAIDS's
validation remains the known-true synthetic-DGP recovery in
`tests/quaids_synthetic_validation_test.e` — a real, non-circular check,
but a different and weaker tier of evidence than cross-implementation
agreement on real published data. Documented explicitly in
`docs/FEATURE_SUPPORT_MATRIX.md` rather than silently equated with the
other two model families' validation. `CHANGELOG.md`'s 0.5.0 entry updated
with `### Added`/`### Changed`/`### Fixed` sections covering Milestones
7-9 (no version bump — no `src/` public API changed).

**Version consistency verified directly**, not assumed: `package.json`
(`0.5.0`), the rebuilt artifact filename (`quaids 0.5.0.zip`), the
installed copy's `package.json` (`0.5.0`), and `CHANGELOG.md`'s `## 0.5.0`
entry all agree — checked by reading each one, not just trusting
`verify_release_artifact.ps1`'s own pass (which checks the same thing, but
independently confirmed here since this is the final gate).

### Milestone 10 — Curvature Imposition (Diewert-Wales) — COMPLETE (2026-07-22)

- [x] Local curvature (Slutzky negative semidefiniteness) imposition for
  LA-AIDS/AIDS via the Diewert-Wales (1987) Cholesky reparametrization,
  evaluated at the sample mean.
- [x] New standalone entry point (`quaidsCurvatureFit`/
  `printQuaidsCurvature`, `src/quaidscurvature.src`), not a new
  `quaidsFit()` branch — matching the precedent already set by
  `quaidsHomogeneityTest`/`quaidsJointTest`.
- [x] Synthetic validation with a known-curvature-consistent true DGP
  (`tests/quaidsfixtures.src`'s `_quaidsCurvatureSyntheticDGP`,
  `tests/quaids_curvature_test.e`, 17 checks), including a non-vacuousness
  check (the unconstrained fit genuinely violates curvature on this
  fixture).
- [x] QUAIDS curvature imposition -- initially scoped out and documented
  as deferred (not silently absent), then implemented at Milestone 13
  (see that section below); its validation deliberately checks
  convergence/NSD/shape rather than true-gamma recovery, a real, weaker,
  documented tier of evidence than AIDS's own.

This was requested directly by the repo owner after Milestone 9 closed
("are there any next-level extensions that make sense?" → curvature
imposition, already flagged as P2/deferred since Milestone 0) — planned
via `EnterPlanMode`/`ExitPlanMode` before any code was written, with two
explicit scope questions put to the repo owner up front: (1) LA-AIDS/AIDS
only vs. also QUAIDS in the same pass (chose AIDS-only, QUAIDS deferred —
its Slutzky matrix has an extra `lambda`-dependent cross-term entangling
three nonlinear parameter blocks instead of two); (2) full Diewert-Wales
nonlinear reparametrization with rigorous delta-method standard errors vs.
a cheaper eigenvalue-clipping projection heuristic with informal SEs
(chose full Diewert-Wales, consistent with this project's established
standard of real statistical rigor over shortcuts).

**The math**: `quaidsSlutzky()` already computes, per observation, the
matrix that must be negative semidefinite for concavity:
`wepc = -diag(w) + w*w' + gama + (beta'beta)*lx` (AIDS: no quadratic
cross-term). Diewert-Wales imposes this *locally*, at one reference point
— concavity cannot be imposed globally for a flexible functional form
without over-restricting it, a standard result, not a gap here. This
implementation uses the **observed sample mean** as that point (matching
Diewert & Wales' own practice, and `quaidsElasFit()`'s "evaluate at a
given point" convention), reparametrizing gamma's upper-left `(n-1)x(n-1)`
block as `-A*A' - K0` (`A` lower triangular, `K0` the matrix's non-gamma
part at the reference point) — negative semidefinite by construction, for
any `A`.

**A real design refinement found during implementation, not in the
approved plan verbatim, but squarely within its intent**: the plan
described the inner nonlinear step as "GMM/IV via `optmt` over the full
parameter vector." Implementation found a materially better-conditioned
formulation: for *any* candidate `A`, the remaining coefficients (alpha,
beta, IV-residual coefficients) are *exactly identified* by ordinary least
squares once `gama(A)` is substituted in as a fixed offset (a
profiled/concentrated nonlinear least squares problem) — so `optmt` only
ever searches over `vech(A)` (as few as 6-15 free parameters for typical
good counts), not the full coefficient vector, reusing the exact
`moment()`/`solpd()` primitives `quaidsFit()` itself already uses for the
"given A" regression. Documented here since it's a genuine refinement of
the approved design, not just an implementation detail.

**Two real numerical-methods findings from actually building and testing
this, not from reading the algebra**:

1. **The synthetic fixture required a self-consistent fixed-point
   construction, not the population-mean-based one first attempted.**
   Building a curvature-consistent true gamma against an *idealized*
   population reference point (e.g. uniform shares, or the DGP's
   analytically-derived population mean) left a persistent, seed-
   independent gap of several tenths to units between the constructed
   gamma's curvature property and the *actual* simulated sample's
   behavior — confirmed empirically, not assumed, and unaffected by the
   Cholesky factor's scale. Root cause: the translog price index's own
   nonlinearity in gamma means the "reference point" is not fixed
   independent of gamma. Fixed by a short fixed-point iteration
   (simulate → recompute the reference point from the *realized* sample →
   rebuild gamma → repeat), which converges to floating-point-level
   agreement (Slutzky eigenvalues ~1e-16) within 5-8 rounds for a
   well-behaved seed — and diverges to astronomical magnitudes within a
   handful of rounds for most seeds, the same kind of iteration
   instability already documented for the main estimator (Milestone 3).
   `seed=500` was found by direct screening (dozens of seeds tried, not
   guessed) to converge cleanly, and was separately verified to be a
   genuinely non-vacuous test case: the *existing, unconstrained*
   `quaidsFit()` recovers this DGP's structural parameters reasonably
   (max abs diff ~0.16) but its own Slutzky matrix at the sample mean has
   a positive eigenvalue (~+0.17) — i.e. it really does violate curvature
   here, even though the truth does not.
2. **Standard errors expose a real, known boundary-inference complication,
   not a bug to chase away.** The estimated Cholesky factor frequently
   converges with some entries at exactly zero — the constrained optimum
   sits on the *edge* of the negative-semidefinite cone rather than its
   interior. Classical delta-method inference is unreliable exactly at
   such boundary points (the same complication that arises for non-
   negativity-constrained variance components elsewhere in econometrics),
   and this run's own estimated Cholesky factor was confirmed (not
   assumed) to have this property. Rather than force a false sense of
   precision, this is documented explicitly wherever standard errors are
   discussed (command reference, methodology notes, usage guide,
   `CHANGELOG.md`) — point estimates and the exact curvature property at
   the reference point are unaffected by this caveat.

**What GAUSS already provides, reused rather than duplicated**: GAUSS's
installed `optmt` package (`c:\gauss26\pkgs\optmt`) provides the nonlinear
optimization engine, exactly as flagged in this roadmap's very first
draft (Milestone 0's "Target Model Coverage" section) — no solver was
hand-rolled. `package.json`'s `deps` array is no longer empty (`optmt`
added); this is this library's first real external package dependency.

**Version bump to `0.6.0`**: unlike Milestones 7-9 (pure tooling/docs/
testing, no version bump), this milestone adds real, required new public
API (`quaidsCurvatureFit`/`printQuaidsCurvature`, listed in `package.json`'s
`src` array) and a new package dependency, matching this project's
established policy of bumping the version when public API surface
changes.

### Milestone 11 — Welfare Measures (Compensating/Equivalent Variation) — COMPLETE (2026-07-23)

- [x] Exact compensating variation (CV) and equivalent variation (EV) for
  a price change, holding nominal expenditure fixed
  (`quaidsWelfareFit`/`printQuaidsWelfare`, `src/quaidswelfare.src`).
- [x] Works for LA-AIDS, iterated AIDS, and QUAIDS with one unified
  implementation — no scoping-out needed, unlike Milestone 10.
- [x] Validated via exact algebraic identities plus one limiting-case
  numerical check (`tests/quaids_welfare_test.e`, 20 checks).

Requested by the repo owner after Milestone 10 closed ("what's next on
the expansion dev path?"), following a recommendation made directly (not
solicited via a scoping question this time, since — unlike curvature
imposition — welfare measures don't require a hard choice between model
families or between estimation rigor levels; the closed-form formula
either works correctly for both AIDS and QUAIDS or it doesn't).

**A real correctness risk was found and resolved before any code was
written, not after**: deriving the QUAIDS closed-form expenditure
function from memory (inverting Banks, Blundell & Lewbel (1997)'s
indirect utility function) initially produced a formula that failed a
direct verification check — Shephard's lemma applied to that formula
(`w_i = d ln(e)/d ln(p_i)`, holding utility fixed) did **not** reproduce
the already-validated, already-tested QUAIDS share equation used
everywhere else in this codebase. Re-derived carefully, with the base
indirect utility function itself cross-checked against a web search
(a misreading of which term was inverted — `b(p)/L` vs `L/b(p)` inside
the formula — was the actual bug), the corrected formula:

```
ln V(x,p) = 1 / ( b(p)/L(p,x) + lambda(p) )      [indirect utility, confirmed via web search]
ln e(u,p) = a(p) + b(p) / ( 1/u - lambda(p) )     [this milestone's verified inversion]
```

passes the same Shephard's-lemma check exactly (term by term, not
approximately) and collapses correctly to the simpler, independently-
verified AIDS expenditure function `a(p) + u*b(p)` when `lambda=0`. This
is the same "verify before implementing, not after" discipline this
whole project has followed since Milestone 3 (the Stone-index bug), just
applied at the *design* stage this time rather than caught by a test
after the fact — the error was found by direct derivation-checking before
`src/quaidswelfare.src` had a single line written.

**Verification strategy avoids needing any external reference** (unlike
the published-data validation gaps documented at Milestones 9-10): three
*exact* algebraic identities plus one numerical limiting case, mirroring
Milestone 5's elasticities-identity approach rather than Milestone 3's
published-data-comparison approach:

1. Zero price change implies `CV == EV == 0` exactly.
2. Feeding `e(p1,u0)` back into the *original* indirect utility formula
   at `p1` returns `u0` exactly — the defining inverse-function property
   of an expenditure function, checked to floating-point precision, not
   assumed to hold just because the algebra was checked by hand.
3. For a small price change, `CV`/`EV` converge to the standard
   Marshallian first-order (share-weighted expenditure change)
   approximation as the change shrinks toward zero — ties the exact
   measure back to a well-known limiting case.

Delta-method standard errors reuse the exact numerical-Jacobian-
perturbation technique already validated twice (`quaidsElasFit`,
`quaidsCurvatureFit`) — no new SE machinery, and none of Milestone 10's
boundary-inference complications apply here (no constrained/reparametrized
optimization, just a closed-form evaluation).

**No new package dependency**: pure closed-form algebra, `package.json`'s
`deps` stays at `["optmt"]` (from Milestone 10 only). Version bumped to
`0.7.0` (real new required public API, `quaidswelfare.src` added to
`package.json`'s `src` array), matching established policy.

**A note on version control**: this session discovered (via `git log`,
not something done by any tool call in this conversation) that this repo
has an automated commit/push process that already captured Milestones
8-10 (`local master` and `origin/master` confirmed in sync before this
milestone started) — the "repository has not been committed" language in
prior milestones' write-ups is now stale. This milestone's changes were
committed and pushed explicitly (see the repo's commit history for the
exact commit) per the repo owner's request to commit/push at milestone
breakpoints going forward.

### Milestone 12 — Numerical Reliability of the Iterated Estimator — COMPLETE (2026-07-23)

**Context**: after Milestone 11 closed, the repo owner asked what's next.
This closed the loop on a problem documented but never root-caused since
Milestone 3: the iterated estimator (`quaidsFit()`, `aCtl.maxiter>1`)
fails to converge, or converges to a wrong answer, for a large fraction of
random seeds — previously described only as "roughly half," with the
original 8-seed probe behind that number never surviving as a committed
artifact (confirmed by a full git-history search: it does not exist
anywhere in this repo).

**Stage 1 — a real, committed diagnostic** (`tests/quaids_convergence_sweep.e`,
`tests/run_convergence_sweep.ps1`): sweeps 200 seeds x 2 models
(iterated AIDS, QUAIDS) at the original probe's exact settings
(`tobs=3000`, `aCtl.err=.0001`, `aCtl.maxiter=100`), classifying each
fit into one of three buckets that the old "roughly half" phrasing
conflated: **never-converged** (hit `aCtl.maxiter` without meeting
tolerance), **converged-but-wrong** (`qOut.converged==1` but the
recovered coefficients are >10x the normal structural tolerance from the
truth — a genuinely different failure mode, a self-consistent but wrong
fixed point, not simply running out of iterations), and
**converged-correctly**. Deliberately a diagnostic report generator, not
a pass/fail gate (not wired into `run_source_tests.ps1`) — there is no
convergence guarantee to gate on.

**Measured baseline** (default settings, `aCtl.relax=1`):

| Model | never-converged | converged-but-wrong | converged-correctly |
| --- | --- | --- | --- |
| Iterated AIDS | 39% | 19% | 42% |
| QUAIDS | 54.5% | 21.5% | 24% |

**A real crash, found by running the sweep at scale, not a hypothetical**:
partway through the first 200-seed run, `quaidsFit()` itself threw
`error G0121: Matrix not positive definite` and aborted the entire batch.
Root cause: an unguarded `invpd()` in the symmetry-test block
(`src/quaids.src`, `vi = invpd(v[1:n1*ng, 1:n1*ng])`) crashes the whole
call — not just returns a bad answer — whenever a badly-diverged iterated
fit produces a non-positive-definite variance block. Confirmed the fix
via GAUSS's own `trap`/`scalmiss` idiom (the exact pattern GAUSS's
shipped `gdaols.src` uses for the identical situation) first in an
isolated reproduction, then applied inside `quaidsFit()` itself so no
caller needs to trap anything: on failure, `qOut.symValid` is set to `0`
and the symmetry-constrained refit falls back to the homogeneity-
constrained estimate as "best available" — the same fallback already used
when `aCtl.homogenous==0`. `printQuaids()` already gates the entire
symmetry-constrained report on `qOut.symValid` (confirmed by reading it,
not assumed), so the degenerate fallback values are never surfaced to a
human reader. This is an unconditional bugfix (no version bump on its
own, no back-compat flag), same precedent as the Milestone 3 Stone-index
fix — a crash on unlucky-but-valid input is unambiguously a bug.

**Fix candidate (a): near-zero-denominator guard on the convergence
check** (`src/quaids.src`: `err = maxc(maxc(abs((b-b0)./(b0 + (b0 .==
0)))))`, matching the identical guard `src/quaidscurvature.src`'s own
analogous outer-loop check already uses). Real motivation, not
hypothetical: this codebase's own synthetic fixtures build true
coefficients via `round(rndns(...)*10)/10`, so exact/near-zero true
values are a frequent, reproducible occurrence. **Result, verified by
re-running the sweep before/after: zero measurable effect** — the
post-fix sweep output was byte-identical to the pre-fix baseline across
all 400 fits. Kept anyway as a legitimate, unconditional defensive fix
(protects against a literal zero denominator, which is still possible in
principle), and documented honestly as a non-result rather than omitted
or oversold — the same "verify before trusting a derived fix" standard
this project has applied since Milestone 3. Likely explanation: the
*true* DGP parameter can be exactly zero by construction, but the
*estimated* `b0` during iteration is a continuous, noisy value that
essentially never lands on literal `0.0` in floating point — so the exact-
zero guard's trigger condition rarely if ever fires in practice, even
though near-zero true coefficients are common.

**Fix candidate (b): optional damping** (`aCtl.relax`, new
`quaidsControl` field, `(0,1]`, default `1` = no damping, byte-identical
to every prior release unless a caller opts in — `src/quaids.sdf`,
`src/quaidsutil.src`, one new line in `src/quaids.src`'s loop:
`b = aCtl.relax*b + (1-aCtl.relax)*b0;`, applied before the convergence
check so `qOut.converged`/`iterations` reflect the coefficients actually
returned). Verified by re-running the sweep at `aCtl.relax` in
`{1.0, .75, .5, .3}`:

| relax | Iterated AIDS correct | QUAIDS correct |
| --- | --- | --- |
| 1.0 (default) | 42% | 24% |
| **.75** | **43%** | **26.5%** |
| .5 | 39% | 25% |
| .3 | 29% | 19% |

Damping reduces the never-converged rate substantially at every setting
tested, but mostly by converting "never converges" into "converges to a
wrong answer" rather than into a correct fit — heavier damping does not
help further and clearly hurts at `.3`. `relax=.75` is a real, modest,
evidence-backed improvement (documented as such, not oversold), not a
fix for the underlying instability. A concrete example is pinned as a
regression check: seed 2 (QUAIDS) never-converges at the default
`relax=1` but converges correctly in 78 iterations at `relax=.75`.

**This milestone does not claim the instability is solved.** Naive
successive-substitution on this nonlinear FGLS system can genuinely have
multiple fixed points for a bad price draw — no amount of denominator-
guarding or mild damping changes which basin of attraction the iteration
falls into. The honest exit criteria here, matching this project's
established standard for partial fixes (the boundary-inference caveat on
`quaidsCurvatureFit`'s standard errors, the "no QUAIDS reference
implementation" caveat on published-data validation): **characterized
precisely with real, reproducible numbers (replacing "roughly half" with
a real sweep and a three-way failure taxonomy), fixed the one confirmed
crash bug, and added one modest, evidence-backed opt-in mitigation** — not
"convergence guaranteed."

**Regression testing**: `tests/quaids_reliability_regression_test.e` (8
checks) — `aCtl.relax=1` reproduces byte-identical output to leaving
`aCtl.relax` unset (confirms the new field is a true no-op at its
default); the previously-crashing seed (QUAIDS, seed 43) no longer
crashes and correctly reports `qOut.converged==0`/`qOut.symValid==0`
rather than silently-wrong output; the seed-2 damping example above is
pinned exactly. The full existing 9-file suite (`quaids_synthetic_
validation_test.e`'s `seed=204` fixtures, `quaids_published_validation_
test.e`'s Blanciforti86 cross-check, and all others) re-ran clean with
unchanged tolerances after all three changes — no pinned "golden" numbers
from before this milestone were needed as a separate check, since the
existing tolerance-based fixtures already cover that ground.

**Version bump to `0.8.0`**: `aCtl.relax` is a new field on the public
`quaidsControl` struct — real new public API surface, matching the
Milestone 10/11 precedent of bumping on any new public struct field or
proc, regardless of whether the field's default changes any existing
caller's behavior. (The crash fix and denominator guard alone would not
have warranted a bump, per the Milestone 3/7-9 precedent for pure
bugfixes with no new API surface — the bump here is attributable
specifically to `aCtl.relax`.)

### Milestone 13 — QUAIDS Curvature Imposition — COMPLETE (2026-07-25)

**Context**: after Milestone 12 closed, the repo owner asked what's next.
Recommended extending `quaidsCurvatureFit()` (Milestone 10) to QUAIDS —
it had hard-errored on any QUAIDS fit (`qOut.linear /= 1`), deferred at
the time because QUAIDS's Slutzky matrix has an extra `lambda`-dependent
cross-term "entangling three nonlinear parameter blocks instead of two."

**The simplification, verified before implementation**: the apparent
three-way entanglement resolves via the *same* lag-then-solve trick
`quaidsFit()`'s own main iteration loop already uses everywhere else in
this codebase — `beta`/`lambda` never need to join `optmt`'s searched
parameter set alongside `vech(A)`. Confirmed by direct code reading (not
assumed) against both `src/quaids.src` (the main loop reads `_beta` from
the *previous* round's `b` to build `b_p`/`lx2`, then re-estimates a
*fresh* `beta`/`lambda`/`gamma` jointly via one `solpd()`) and
`src/quaidscurvature.src` (which already lags `beta` by one outer round
when building `K0`, the identical pattern). `a_p`/`lx` have no `lambda`
dependence at all, so the existing deflator plumbing needed no change.

**Exact algebraic identity check, before touching any production code**:
hand-transcribed the K0-split version of `quaidsSlutzky()`'s QUAIDS
formula (`wepc = -diag(w)+w*w'+gama+(beta'beta+beta'mu+mu'beta+2*mu'mu)*lx`,
`mu=lambda*lx/b(p)`) and confirmed it exactly reproduces
`quaidsSlutzky()`'s own formula (copied verbatim for the comparison side,
not re-derived, to avoid making the same transcription error twice) —
match to ~3.5e-15, floating-point noise. This is the same "verify before
trusting a derived formula" discipline as Milestone 11's welfare-formula
check.

**Implementation** (`src/quaidscurvature.src`): `_quaidsCurvGivenA()`
gained an `lx2Fixed` regressor column (built from the previous round's
`beta`, exactly mirroring `quaids.src:279-280`'s own `b_p`/`lx2`
construction) so the same one-shot OLS solve now also estimates `lambda`;
`_quaidsCurvRecoverFull()` gained a third output (`lambda`, adding-up
recovered the same way `beta` already is); the outer loop's `K0`/warm-
start construction gained the `mu`-cross-term, using the previous round's
`beta`/`lambda`. The Hessian's dimensionality (over `vech(A)`) is
unchanged — confirmed, not assumed, since this was the plan's most
load-bearing "genuinely doesn't need to change" claim.

**A real crash-adjacent numerical-instability finding, found only by
running it, not by re-reading the algebra**: the very first attempt (a
generic QUAIDS fixture, `seed=204`, `aCtl.relax=1` default) diverged —
`beta`/`gamma` grew geometrically each outer round (0.36→2.1→6.5→66→NaN
within 8 rounds) before crashing. Root cause: `b(p)=exp(prices*beta')`
inside the lagged `lx2Fixed`/`mu` construction creates a genuinely
stronger feedback loop than AIDS's own `beta'beta` term (which has no
exponential amplification). Applying `aCtl.relax` (Milestone 12) to the
curvature loop's own `alpha`/`beta`/`lambda` update (deliberately *not*
`gama`, which must stay exactly `-A*A'-K0` by construction) stabilized
it; `relax=.25` converged cleanly (`maxEig≈8.5e-8`) but needed ~185
outer rounds, well past the original AIDS-only `maxOuterIter=50` cap —
bumped to 300 (a no-op for AIDS, which still converges in ~10-20 rounds
either way).

**A second, real, pre-existing bug found along the way, not introduced by
this milestone**: `_quaidsCurvRecoverFull()`'s adding-up recovery applied
the CONSTANT row's "sums to 1" formula (`1 - sumc(...)`) to *every*
intercept-related row, including any extra demographic-shifter rows
(`nint>0`), which must instead sum to 0 (a shifter reallocates shares, it
doesn't change their total — the same distinction
`tests/quaidsfixtures.src`'s own `al`/`al1` construction already draws).
Latent since Milestone 10, never triggered because the AIDS-only
curvature fixture deliberately has no intercept shifters (`nint=0`) —
surfaced only once a `nint>0` QUAIDS fixture was tried, causing `sum(wPt)
≈ 2.99` instead of `1` and a spurious `+23` Slutzky eigenvalue that took
substantial isolation work to trace back to this one-line bug (ruled out,
in order: a staleness mismatch between the loop's `wPt` and freshly-
computed `gama`; the general "does the full n×n matrix inherit NSD from
its (n-1)×(n-1) block" property, verified separately via a clean
self-consistent-K0 check that *did* hold for arbitrary parameters — which
correctly indicated the reparametrization itself was fine and the bug lay
elsewhere). Fixed with a one-line change (only the first intercept row
uses the constant-row formula); verified as a pure no-op for `nint=0`
(the AIDS fixture's exact case), so zero regression risk.

**The QUAIDS-analog curvature-consistent fixture was attempted but not
shipped, documented honestly rather than forced**: mirroring
`_quaidsCurvatureSyntheticDGP()`'s AIDS-only self-consistent fixed-point
construction (extended with the `mu`-cross-term in its own per-round
`K0`), a broad screen (tens of thousands of seed/`aScale`/starting-point
combinations, multiple `lambda`-scale and initial-guess variants) found
dozens of seeds where the fixed-point construction is numerically
self-consistent (to floating-point precision) *and* genuinely negative-
semidefinite (`maxEig` ~1e-16) — but **every single one** implied
economically nonsensical mean budget shares (large negative entries,
entries exceeding 1). This was confirmed to be a structural property of
this fixed-point map for this DGP family (persisted across `aScale`
0.01–0.15, `lambda`-scale reduced 20x, and an alternative "start from the
true alpha" initial guess), not a "wrong seed" problem — unlike AIDS's
own construction, which found a working seed (`500`) after screening
"dozens," not tens of thousands, and landed on plausible shares. Rather
than force an implausible fixture, `tests/quaids_curvature_test.e`'s
QUAIDS block instead validates against the library's own already-
validated general QUAIDS fixture (`_quaidsSyntheticDGP(seed=204)`),
checking convergence, exact negative-semidefiniteness at the reference
point, non-vacuousness (the unconstrained fit really does violate
curvature), and shape/finiteness — a real, deliberately weaker tier of
evidence than the AIDS block's "recovers a known true gamma" check,
documented as such rather than silently equated with it. This mirrors
this project's established honesty standard for partial results (the
curvature-SE boundary-inference caveat, QUAIDS's own "no independent
reference implementation" gap in published-data validation).

**Testing**: `tests/quaids_curvature_test.e` extended in place (not a
new file — the existing AIDS block's checks and the new QUAIDS block's
checks are different in kind, so no shared helper was forced; each
block stays self-contained) from 17 to 31 checks, all passing.
`tests/package_public_api.e` gained a third inline dataset (`seed=204`
QUAIDS, mirroring `_quaidsSyntheticDGP`) exercising the QUAIDS curvature
path against the real installed package. The full existing 10-file
source-tree suite (all AIDS/QUAIDS estimation, hypothesis-test,
elasticities, welfare, and reliability-regression tests) re-ran clean
with unchanged tolerances — the crash-history/instability fixes only
touch `not aCtl.linear` branches or new lines, and the `nint>0` recovery
fix is a proven no-op at `nint=0`.

**Version bump to `0.9.0`**: `quaidsCurvatureFit()`'s signature is
unchanged (no new proc, no new required `quaidsControl` field — it
reuses `aCtl.relax` from Milestone 12), so this doesn't meet the letter
of the established "new proc/new field" bump policy. Bumped anyway,
since QUAIDS curvature support going from unsupported (hard error) to
supported is a real, user-facing capability addition, not a bugfix —
judged closer in spirit to Milestone 10/11's additions than to Milestone
3/7-9's non-bumping pure-bugfix/tooling precedent.

### Milestone 14 — Continuous Integration — COMPLETE (2026-07-25)

**Context**: after Milestone 13 closed, the repo owner asked what's next;
offered a choice between bootstrap standard errors for
`quaidsCurvatureFit()` and setting up CI, and the repo owner chose CI
first, bootstrap SEs as an explicit follow-up (Milestone 15, below).

**The constraint that shaped this milestone**: this repo's tests require
GAUSS (`tgauss.exe`), a commercial, licensed product installed only on
the maintainer's machine — GitHub-hosted runners cannot run it, so CI
requires a **self-hosted runner on this machine**. Confirmed with the
repo owner rather than assumed, given the real, standing system-change
implications of installing a persistent background service (this was
discussed explicitly before any elevated/admin steps were taken).

**A real, load-bearing security finding**: `gh repo view` confirmed this
repository is public. Self-hosted runners on public repos are a real,
standard-guidance security risk — a fork could open a pull request that
runs arbitrary workflow code on the runner machine. Mitigation: the
workflow (`.github/workflows/tests.yml`) triggers on `push` to `master`
only (plus manual `workflow_dispatch`), never `pull_request` — push
access is restricted to repo collaborators, closing the fork/PR attack
vector entirely. Branch protection requiring status checks was
considered when the repo owner asked about it directly, and explicitly
**not** enabled: doing so would require the workflow to also trigger on
`pull_request` to gate merges, reopening exactly the risk the push-only
design avoids — a genuine design tension surfaced by asking, not a
simple, costless add-on.

**Runner setup**: GitHub Actions runner v2.336.0, registered at the repo
level via a short-lived token (`gh api repos/.../actions/runners/
registration-token -X POST`, ~1 hour expiry — regenerated twice after the
first two attempts used stale tokens), installed and started as a
Windows service via `config.cmd --runasservice` in one step (not the
separate `svc.cmd`/`RunnerService.exe install` two-step this runner
version does not support the same way — confirmed via a web search after
`RunnerService.exe install` produced a Windows Forms error dialog rather
than installing anything). Installing a Windows service requires an
elevated shell; confirmed directly (`[Security.Principal.WindowsPrincipal]
::GetCurrent()...IsInRole(Administrator)` returned `False`) that the
assistant's own shell was not elevated, so this one step was handed to
the repo owner to run themselves in their own elevated PowerShell session
— no self-elevation or bypass was attempted.

**A real bug found by reading a failed run's log, not by guessing**: the
first real CI run failed with `PSSecurityException: UnauthorizedAccess`
(the runner service's account, `NT AUTHORITY\NETWORK SERVICE`, has a
restrictive default PowerShell execution policy). Adding
`-ExecutionPolicy Bypass` directly inside the workflow's `run:` block
under the default `shell: powershell` did **not** fix it — re-running
produced the identical error. Root cause, found by examining the log
closely: GitHub Actions' `shell: powershell` wraps the entire `run:`
block into a temp `.ps1` file and invokes it via a bare, unqualified
`powershell -command ". 'tempfile.ps1'"` — this OUTER invocation has no
bypass flag of its own, so it hits the policy wall before the inner
command (even one that itself specifies `-ExecutionPolicy Bypass`) is
ever reached. Fixed by switching the step to `shell: cmd` (no PowerShell
execution-policy layer at all for the outer invocation), with the actual
command being an explicit `powershell -ExecutionPolicy Bypass -File
tests\run_source_tests.ps1` — now the first and only PowerShell
invocation, and the bypass applies correctly. Verified via `gh run view
--log` showing genuine execution of all test files with correct PASS
summaries (not a silently-skipped success).

**Scope, deliberately**: only `tests/run_source_tests.ps1` (the fast,
read-only source-tree suite) runs automatically — not the full release-
verification/rebuild-and-reinstall pipeline, which mutates the shared,
installed GAUSS package directory (`c:\gauss26\pkgs\quaids`) and stays a
manually-run command, consistent with "don't mutate shared machine state
on every push."

**No version bump**: CI tooling doesn't change GAUSS public API surface,
matching this project's established policy (version bumps track public
API changes, not every milestone) — package stayed at `0.9.0`.

### Milestone 15 — Bootstrap Standard Errors — COMPLETE (2026-07-26)

**Context**: after Milestone 14 closed, the repo owner asked to continue
with bootstrap standard errors, per the ordering established when
Milestone 14 itself was scoped. Closes a gap `quaidsCurvatureFit()`'s own
header has documented since Milestone 10: its classical delta-method
standard error is known to be unreliable whenever the estimated Cholesky
factor sits at the boundary (a near-zero entry) of the negative-
semidefinite cone — a frequent, confirmed occurrence in both the AIDS and
QUAIDS test fixtures. A bootstrap (resample, refit, take the empirical
spread) is the standard fix for exactly this class of boundary-
constrained-estimation inference problem.

**A real timing measurement, gathered before designing anything, shaped
the whole milestone**: a single AIDS curvature fit measures ~0.87s (23
outer iterations); a single QUAIDS curvature fit measures ~7.26s (185
outer iterations, needs `aCtl.relax=.25` per Milestone 13's own finding).
At conventional bootstrap replication counts (200-1000), QUAIDS alone
would take 24 minutes to 2 hours. This directly motivated four explicit
scoping questions put to the repo owner (via `AskUserQuestion`) rather
than silently decided: (1) no default `B` — the caller must choose
deliberately, confirmed as the preferred option; (2) no default progress
printing during the loop, matching this codebase's own silent-Fit-proc
convention and this author's own sibling-repo bootstrap precedents in
`gauss-qardl`/`dccelib`, both of which stay silent despite non-trivial
runtime; (3) no in-proc percentile confidence intervals in this pass,
though raw draws are kept (`bootOut.bBoot`) for a caller or a later
milestone to use; (4) the new automated test stays opt-in via a new
`-SkipBootstrap` flag rather than running in the default per-push CI,
since it adds ~45-50s — roughly doubling `run_source_tests.ps1`'s
baseline runtime even at a small `B`.

**Design, informed by this same author's existing GAUSS bootstrap code in
sibling repos** (`gauss-qardl`'s `blockBootstrapQARDLDiag`, `dccelib`'s
`mgBootstrap`/`mgBootstrapSE`) rather than invented from scratch: a
nonparametric i.i.d. row (pairs) bootstrap — the correct choice for this
cross-sectional data, as opposed to `gauss-qardl`'s block bootstrap,
which exists there for genuine time-series dependence not present here.
One draw of row indices is applied identically to `w`/`intcpt`/`prices`/
`totexp`/`instr`; the *whole* pipeline (`quaidsFit()` then
`quaidsCurvatureFit()`) is refit on each resample rather than re-
perturbing the already-fitted curvature struct, so first-stage IV
sampling variability is captured too. A replication counts only if both
stages converge and the resulting coefficient vector is finite — up to
`5*B` total resamples are attempted before giving up on reaching `B`
completed replications, the same attempt-cap convention
`blockBootstrapQARDLDiag` already uses. The `intcpt == 0` ("no extra
intercept shifters") convention is preserved during resampling — caught
by actually running the AIDS fixture (which uses this convention) and
seeing `error G0058: Index out of range` from indexing a scalar `0` with
row indices, not by reasoning about it in advance.

**Two real, non-obvious GAUSS failure modes found and fixed while
building this, both found by running real stress tests, not by reasoning
about the language spec**:

1. **A struct-returning proc call CAN be safely wrapped in this
   codebase's `trap`/`scalmiss` idiom** (Milestone 12's pattern,
   `src/quaids.src:552-563`) — confirmed empirically with a small
   isolated probe before relying on it: GAUSS does not abort the whole
   statement when a trapped error occurs inside a called proc, it
   substitutes a scalar-missing value for the erroring expression and
   lets that proc's own execution continue to its `retp()`, so checking
   the specific fields a caller reads afterward (e.g. `converged`) is
   sufficient — there is no way to `scalmiss()` a whole struct directly
   (it takes a matrix, not a struct). This let both `quaidsFit()` and
   `quaidsCurvatureFit()` be wrapped per bootstrap replication (a new
   private helper, `_quaidsCurvBootOneRep()`) without modifying either
   proc's own signature.
2. **`trap 1` does NOT catch every failure mode** — a real crash
   (`error G0528: More returns than targets`) surfaced when stress-
   testing the QUAIDS path under resampling, inside
   `quaidsCurvatureFit()`'s own `{ va, ve } = eighv(...)` calls (the
   warm-start and the Hessian-based SE block), **even with the whole
   call wrapped in `trap 1`**. Root cause, confirmed by direct probing
   (not assumed): on a sufficiently degenerate input, `eighv()` itself
   returns *fewer* values than the destructuring assignment expects — a
   call-arity mismatch, not a trappable numerical error, so `trap` does
   not intercept it. Narrowed the trigger with a focused probe script: a
   zero matrix and a singular (rank-deficient) matrix both still return
   2 values fine; a matrix containing a plain `Inf` does not. A
   `x .eq x` NaN-detection pre-check alone was **not enough**, since
   `Inf .eq Inf` is `TRUE` under IEEE 754 — a separate `abs(x) < 1e100`
   magnitude bound was needed too. Fixed by pre-checking finiteness
   (both NaN and Inf) before ever calling `eighv()` in both places inside
   `quaidsCurvatureFit()` itself, falling back to a harmless identity
   decomposition (`va=1s, ve=I`) on failure. This is a real, general
   robustness improvement to `quaidsCurvatureFit()` itself, not just a
   bootstrap-specific workaround — the underlying gap (no internal guard
   around these two calls) predates this milestone and was explicitly
   flagged as a plausible risk during this milestone's own design review,
   before any resampling was ever run.

**A test-design lesson, found while writing the plausibility check, not
assumed going in**: the delta-method SE's boundary-inference
unreliability does **not** stay confined to the specific gamma row/column
tied to a boundary Cholesky entry — the classical NLS covariance is for
the *whole* `vech(A)` vector at once, and the numerical-Jacobian delta
method mixes every `vech(A)` parameter into every reported coefficient's
SE, so a single boundary entry can inflate `seDelta` anywhere in the
vector (confirmed directly: `seDelta` reached into the hundreds on rows
with no boundary-adjacent Cholesky entry of their own, on the very
fixture this test uses). An initial per-cell "same order of magnitude,
excluding boundary rows" check was written, run, and found to fail for
exactly this reason — replaced with a plausibility check on the concrete
thing this milestone is actually for: `seBoot` itself stays well-behaved
and bounded where `seDelta` does not.

**Implementation**: `quaidsCurvatureBootstrapFit()` (silent, struct-
returning, new `quaidsCurvBootOut` struct) and
`printQuaidsCurvatureBootstrap()` (the separated printer, showing the
delta-method and bootstrap SE side by side per coefficient, never
replacing the existing SE), both in `src/quaidscurvature.src` — the same
`...Fit()`/`print...()` split convention as every other estimation proc
in this codebase.

**Testing**: `tests/quaids_curvature_bootstrap_test.e` (26 checks) —
bootstrap run bookkeeping, shape/finiteness of the bootstrap SE, exact
echo of the base point estimate/delta-method SE, and the well-behaved-SE
plausibility check above, on both an AIDS (`B=15`, ~13s) and QUAIDS
(`B=5`, ~36s) fixture reusing `tests/quaidsfixtures.src`'s existing
`tobs=3000` datasets unchanged (only `B` was kept small, not `tobs` —
shrinking `tobs` risked changing convergence behavior already validated
at that size). Not part of `run_source_tests.ps1`'s default run (see the
new `-SkipBootstrap` flag, passed explicitly by
`.github/workflows/tests.yml` to keep the routine push-triggered CI run
fast — see Milestone 14 above).

**A third real bug, found only by running the full local suite for
real, not by re-reading either script**: `tests/run_source_tests.ps1`'s
`Invoke-GaussBatch` helper (Milestone 7) read the child `tgauss.exe`
process's stdout fully (`$proc.StandardOutput.ReadToEnd()`) before
touching its stderr — a classic .NET `Process` deadlock precondition: if
a child writes enough to *both* streams to fill their OS pipe buffers
before either is drained, the child blocks mid-write on whichever pipe
filled first while the parent blocks reading the other, and neither side
ever proceeds. Every test file before this milestone produced too little
combined output to trigger it. `quaids_curvature_bootstrap_test.e`'s
QUAIDS block does not: a bad bootstrap resample routinely makes `optmt`
print dozens to hundreds of "Optmt: function evaluation failed" lines to
stderr (an expected, harmless side effect already documented in that test
file's own header), which was enough volume to hit the deadlock —
confirmed directly: running the exact same test file directly via
`tgauss -b -x quaids_curvature_bootstrap_test.e` (a real console, no
pipe buffer to fill) completed normally in under a minute, while running
it through `run_source_tests.ps1` left the child process sitting
completely idle for over eight hours before the hang was noticed and the
process killed. Fixed by draining both streams asynchronously via
`OutputDataReceived`/`ErrorDataReceived` events
(`BeginOutputReadLine()`/`BeginErrorReadLine()`) instead of two sequential
`ReadToEnd()` calls — the same fix pattern used broadly for this exact
well-known .NET pitfall. Re-verified: the full local suite (11 files, no
skips) then completed without hanging.

**Version bump to `0.10.0`**: a new required public proc
(`quaidsCurvatureBootstrapFit`) and a new required public struct
(`quaidsCurvBootOut`), matching this project's established policy of
bumping on real new public API surface. No new package dependency — pure
GAUSS built-ins plus the already-required `optmt`.

### Milestone 16 — Predicted Budget Shares — COMPLETE (2026-07-26)

**Context**: after Milestone 15 closed, the repo owner asked for a
broader outline of what a "full demand-system workflow" would still
need, then asked to work through the resulting list in order. First
item: expose the model's predicted budget share at an arbitrary point as
a standalone public proc — useful for out-of-sample prediction and
policy simulation, previously only available by hand-deriving the share
equation.

**Not a new formula — a third, deliberately independent copy of an
existing one**: exploration confirmed the exact share equation already
exists as an intermediate step inside `quaidsElas_()`
(`src/quaidselas.src:49-61`, on the way to elasticities), and was
independently duplicated a second time in
`tests/quaids_elasticities_test.e`'s own private `modelShareAt()` helper
(needed only so that test could check its Engel/Cournot/homogeneity
identities against the right `w`). Confirmed via a direct code
comparison, not re-derived. Three explicit scoping questions were put to
the repo owner before writing any code: (1) naming
(`quaidsSharesFit`/`printQuaidsShares`, matching the existing noun-based
`quaidsCurvatureFit`/`quaidsElasFit`/`quaidsWelfareFit` convention, chosen
over a `quaidsPredictFit` alternative); (2) scope (budget shares only,
not derived physical quantities — `q_i = w_i*exp(totexp)/exp(price_i)`
would require assuming `prices`/`totexp` are logs of levels in mutually
consistent units, which nothing else in this library requires of the
caller); (3) whether to refactor `quaidsElas_()` to share code with the
new proc, or implement independently — chose independent, matching this
project's established preference (Milestone 2's scoping note) against
touching already-shipped, tested code without a strong reason. The new
proc's own private helper (`_quaidsSharesAt()`, `src/quaidsshares.src`)
is therefore a third copy of the same ~13-line formula, honestly
documented as such rather than silently duplicated.

**Standard errors differ in kind from `quaidsElasFit`/`quaidsWelfareFit`**:
those two only ever need marginal standard errors, so they accumulate
variances via a cheaper recursive formula (`vt = vt + 2*dtk.*(dt*v[...])
+ v[k,k]*dtk^2`). `quaidsSharesFit()` instead reports the full `n x n`
covariance of the predicted share vector — built via an explicit
numerical Jacobian (`jacW`, same finite-difference stepsize as the other
two procs) propagated as `jacW*v*jacW'`, the same matrix-form delta
method `quaidsCurvatureFit()` already uses — so a caller can correctly
test hypotheses spanning more than one good (e.g. whether two goods'
shares differ significantly, or the variance of an aggregated group),
not just read off marginal SEs.

**Testing**: `tests/quaids_shares_test.e` (21 checks, new) — the point
estimate matches a *fresh*, independently hand-evaluated version of the
share formula (written directly in the test, not calling any `src/`
proc) on both an AIDS (`nint=0`) and QUAIDS (`nint=1`) fixture; exact
adding-up (`sum(w)==1`, a direct consequence of `qOut.bestB`'s own
adding-up construction, holding regardless of evaluation point); shape/
finiteness/non-negativity of `se`/`v`, and `se` exactly equals
`sqrt(diag(v))`; a shifted evaluation point gives a genuinely different
predicted share (non-vacuous). `tests/quaids_elasticities_test.e`'s
private `modelShareAt()` helper was removed and replaced with direct
calls to the new `quaidsSharesFit()` — its existing Engel/Cournot/
homogeneity exact-identity checks (which only hold given the *correct*
model-implied `w`) re-ran clean (17/17), a real cross-check that the new
proc's point estimate is right, not just that it compiles.
`tests/package_public_api.e` gained a call to
`quaidsSharesFit()`/`printQuaidsShares()` too, exercising it through the
installed-package gate. `tests/run_source_tests.ps1` gained
`quaids_shares_test.e` in its default (unflagged) list — no
`-Skip...` flag warranted, since a single point evaluation has no heavy
per-call cost unlike curvature/bootstrap.

**Version bump to `0.11.0`**: a new required public proc
(`quaidsSharesFit`) and a new required public struct (`quaidsSharesOut`),
matching this project's established policy of bumping on real new public
API surface. No new package dependency.

### Milestone 17 — AIDS-vs-QUAIDS Specification Test — COMPLETE (2026-07-27)

**Context**: second item of the full-demand-system-workflow outline the
repo owner asked to work through in order after Milestone 15 closed
(first was Milestone 16's `quaidsSharesFit`). Closes a real workflow gap:
a user fitting QUAIDS had no formal way to check whether the quadratic
log-expenditure term's extra complexity was actually justified by the
data, only informal before/after comparison.

**Mirrors `quaidsHomogeneityTest()`/`quaidsJointTest()` exactly**
(confirmed via direct exploration of `src/quaidstests.src`, both existing
tests, lines 60-166): same file, same `proc (3) =
...(struct quaidsOut qOut);` returning a bare `(stat, pval, df)` tuple
(not a struct), same `qOut.homogenous /= 0` guard and `"ERROR - ...";
stop;` idiom, same standard Wald construction (`L`, a selection matrix
such that `L'*vec(qOut.b)` is the restriction vector, covariance
`L'*qOut.v*L`). `quaidsQuadraticTest()`'s own `L` is structurally simpler
than the sibling tests', since `lambda_i` is already a single scalar
coefficient per equation (one row per equation's column block of
`vec(qOut.b)`), not a row-sum across several gamma columns needing
summation. `df = n-1`, same reasoning as the existing tests: equation
`n`'s restriction is implied by adding-up once the other `n-1` hold, so
it adds no independent information.

**A second guard, not present on the sibling tests**: also requires
`qOut.linear == 0`. Confirmed by direct exploration of `src/quaids.src`
(the `qOut.b`/`qOut.v` population, guarded throughout by `if not
aCtl.linear`, lines 233-690) that when `aCtl.linear = 1` (AIDS), `lambda`
is not a nuisance parameter fixed at zero -- it is **not estimated at
all**, and `qOut.b` is one row shorter with no lambda row to select.
There is no way to "test whether QUAIDS is needed starting from an AIDS
fit"; this test only makes sense as a check on an already-fitted QUAIDS
model, telling a user whether the simpler AIDS specification would have
done just as well. The row position (`lambdaRow = 1+nint+n+2`,
immediately after beta and immediately before the u-residual rows) was
confirmed against `src/quaids.src`'s own recovery step and independently
corroborated by `quaidsCurvOut`'s doc comment (`src/quaids.sdf`)
describing the identical "trailing lambda row" convention from Milestone
10/13's curvature work.

**A real test-design finding**: GAUSS's `stop` (used by this file's
existing guard idiom, and reused here for consistency) halts the *entire
batch job*, not just the current proc call -- confirmed directly with a
small probe before attempting to write a "confirm it errors" check, which
turned out to be impossible to express in this project's `check()`-based
test harness (there is no way to assert a call errors and then continue
to the next check in the same script). Neither `quaidsHomogeneityTest`'s
nor `quaidsJointTest`'s own guards have such a check in
`tests/quaids_hypothesis_tests_test.e` either -- consistent with this,
not an oversight specific to this milestone.

**Testing**: `tests/quaids_hypothesis_tests_test.e` extended in place
(19 -> 22 checks) -- reuses the file's *existing* `qOutTrue` fixture
(`_quaidsSyntheticDGP(3000, 204, 1, 1)`, `quadratic=1`, true `lambda`
genuinely nonzero) directly for the POWER check (no new fit needed,
confirmed by direct exploration that this fixture already fits exactly
what was needed), plus one fresh `quadratic=0` fixture (true `lambda`
forced to exact zero) for SIZE, both fit with `aCtl.linear=0` (required
either way, per the guard above). `tests/package_public_api.e` gained a
call to `quaidsQuadraticTest()` against its own QUAIDS fixture, matching
this project's standard of exercising every public proc through the
installed-package gate.

**Version bump to `0.12.0`**: a new required public proc
(`quaidsQuadraticTest`), matching this project's established policy of
bumping on real new public API surface. No new struct, no new file, no
new package dependency.

### Milestone 18 — Percentile Bootstrap Confidence Intervals — COMPLETE (2026-07-27)

**Context**: third item of the full-demand-system-workflow outline the
repo owner asked to work through in order (after Milestone 16's
`quaidsSharesFit` and Milestone 17's `quaidsQuadraticTest`). Milestone
15's own header comment had explicitly scoped this out at the time: "no
in-proc percentile confidence intervals in this pass, though raw draws
are kept in `bootOut.bBoot` for a caller or a later milestone to use" --
this milestone is exactly that follow-on. No new resampling or refitting
needed: `bootOut.bBoot` already holds every completed replication's
coefficient vector.

**New proc, not a signature change to `quaidsCurvatureBootstrapFit()`**:
changing that already-shipped (v0.10.0) proc's signature would be a
breaking change to released public API for a purely additive feature.
`quaidsCurvatureBootstrapCI(bootOut, alpha)` is a separate consumer proc,
returning a bare `(ciLower, ciUpper)` tuple -- mirrors
`quaidsHomogeneityTest`/`quaidsJointTest`/`quaidsQuadraticTest`'s
existing bare-tuple, no-struct, no-printer convention for a derived-
quantity utility proc, not the heavier struct+printer "Fit" convention.
`alpha` is required (no default), matching
`quaidsCurvatureBootstrapFit()`'s own `B`/`seed` philosophy. Mechanics
mirror `gauss-qardl`'s own `blockBootstrapQARDLDiag` quantile-CI idiom
(`quantile(boot_beta[.,jj], q_lo)`, looped per column) rather than
inventing a new one.

**A real, significant bug found and fixed, spanning two already-shipped
milestones**: building this proc's own ground-truth cross-check (does
`ciLower`/`ciUpper` actually bracket the point estimate at the *correct*
cell?) surfaced that GAUSS's `reshape()` fills row-major, not
column-major like `vec()` -- confirmed empirically with a small,
synthetic, hand-verifiable example: `X = {1 2 3, 4 5 6}`,
`reshape(vec(X), rows(X), cols(X))` does **not** recover `X` (it returns
`{1 4 2, 5 3 6}`); the correct inverse is `reshape(v, cols(X),
rows(X))'` -- reshape into the *transposed* shape, then transpose back.
`src/quaids.src`'s own pre-existing code already used this correct
transpose-based idiom consistently (e.g. `reshape(stderr, n, ng)'`, in
several places) -- but `quaidsCurvatureFit()`'s `seAll = reshape(seAll,
rows(bstack0), cols(alpha));` (Milestone 10, shipped since v0.6.0) and
`quaidsCurvatureBootstrapFit()`'s `seBoot = reshape(stdc(bBoot), bDim1,
bDim2);` (Milestone 15, shipped since v0.10.0) both dropped the
transpose when they were written, silently scrambling `cOut.se`/
`bootOut.seBoot`'s individual cells relative to `cOut.b`/`bootOut.b`
ever since.

**Invisible to every existing test, and why**: every existing check on
these fields tests shape (`rows`/`cols` match), sign (non-negative), and
finiteness (no NaN) -- all *permutation-invariant* properties that pass
identically whether or not the individual cells are scrambled to the
wrong position. Confirmed directly against real fitted data, not just
reasoned about: `cOut.se[i,j]` did **not** equal `sqrt(cOut.v[k,k])` at
the true vec-order position `k` for `cOut.b[i,j]` (by a wide margin --
values from entirely different coefficients), until fixed; after the
fix, the max absolute difference across every cell is exactly `0`.
`cOut.v` (the full covariance matrix) was never affected -- only the
reshaped `se`/`seBoot` display convenience derived from its diagonal.
Fixed in all three places: `quaidsCurvatureFit`'s `seAll`,
`quaidsCurvatureBootstrapFit`'s `seBoot`, and this milestone's own
`quaidsCurvatureBootstrapCI` (caught in the last before it ever shipped,
since its own first implementation attempt had the identical bug).

**Regression guards added, not just a silent fix**: `tests/
quaids_curvature_test.e` and `tests/quaids_curvature_bootstrap_test.e`
both gained an explicit cell-position check -- `cOut.se` (respectively
`seBoot`) compared directly against a fresh, independent
`reshape(sqrt(diag(cOut.v)), cols(b), rows(b))'` (respectively
`reshape(stdc(bBoot), cols(b), rows(b))'`) recomputation -- checking the
*specific* property the existing shape/sign/finiteness checks could not
catch, so this exact bug class cannot silently return.

**Testing**: `tests/quaids_curvature_bootstrap_test.e` extended in place
(26 -> 37 checks) -- `quaidsCurvatureBootstrapCI()` shape/ordering
(`ciUpper >= ciLower` elementwise)/containment (`ciLower <= b <=
ciUpper` at every cell) checks, and a direct `quantile()` cross-check at
one specific flattened index against the correctly-mapped `(row, col)`
cell of `ciLower` -- verifying the reshape/index mapping itself, not
just "it runs". `tests/quaids_curvature_test.e` gained the `cOut.se`
position-correctness regression guard described above on both its AIDS
and QUAIDS blocks (31 -> 33 total checks). `tests/package_public_api.e`
gained a call to `quaidsCurvatureBootstrapCI()` too, exercising it
through the installed-package gate.

**Version bump to `0.13.0`**: a new required public proc
(`quaidsCurvatureBootstrapCI`), matching this project's established
policy of bumping on real new public API surface -- bundled with the
reshape bugfix in the same release, per this project's practice of not
holding a real correctness fix for a separate release when a version
bump is already warranted.

### Milestone 19 — Zero Budget Share Correction (Shonkwiler-Yen) — COMPLETE (2026-07-27)

**Context**: fourth item of the full-demand-system-workflow outline the
repo owner asked to work through in order (after Milestone 16's
`quaidsSharesFit`, Milestone 17's `quaidsQuadraticTest`, and Milestone
18's `quaidsCurvatureBootstrapCI`), and, by direct exploration of
`quaidsFit()`'s own body before planning began, the largest single
addition to this library to date. Real survey/microdata routinely has
corner solutions (households reporting zero expenditure on some goods),
which the linear/log-linear AIDS/QUAIDS share equation has no mechanism
for -- fitting `quaidsFit()` directly on such data is a known source of
bias.

**The architectural obstacle**: every stage of `quaidsFit()` (the GLS
coefficient solve, the variance formula, the homogeneity/symmetry
minimum-distance restriction, the overidentification test, the absolute-
price recovery) is built on a Kronecker-product identity
(`S[1:n-1,1:n-1].*.gg`, `src/quaids.src`) that holds only because every
equation shares the *same* design matrix `X`. A literal, textbook
Shonkwiler & Yen (1999) correction rescales *every* regressor in equation
`i` by that equation's own first-stage probability `F_i`, which breaks
that shared-`X` assumption outright and would require rewriting the whole
Kronecker-based core into a genuine block system.

**The reformulation, derived and confirmed mathematically sound before
implementation** (the same "verify before trusting a derived formula"
discipline as Milestone 3's Stone-index bug and Milestone 11's
welfare-formula check): dividing the whole Shonkwiler-Yen equation

```
w_i = F_i*(alpha_i + sum_j gamma_ij*ln(p_j) + beta_i*lx [+ lambda_i*lx2]) + f_i*delta_i + e_i
```

by `F_i` (a known, first-stage-fitted quantity, held fixed during the
second stage) gives

```
w_i/F_i = alpha_i + sum_j gamma_ij*ln(p_j) + beta_i*lx [+ lambda_i*lx2] + (f_i/F_i)*delta_i + e_i/F_i
```

turning the problematic *regressor* rescaling into a **dependent-variable
transform** (`wTilde_i = w_i/F_i`, computed once) plus **one new shared
regressor column per equation** (`h_i = f_i/F_i`) -- structurally the
same kind of addition as the `u` (IV-residual) column `quaidsFit()`
already appends to its own shared `X`. The shared-`X` machinery, and
every downstream formula built on it, survives untouched; the whole
translog-price-index outer iteration is reused essentially unchanged
(`src/quaidszerocorrect.src` structurally mirrors `src/quaids.src`'s
starting-value and iteration blocks), just fed `wTilde`/`h` instead of
`w`.

**The complication this does not remove**: appending `n` hazard columns
to a shared `X` means the one-shot GLS solve initially estimates a full
`n x n` cross-equation `delta` block (every equation's response to every
good's hazard term), when Shonkwiler-Yen only wants the diagonal.
`_quaidsZeroDiagRestrict()` imposes this via the same `design()`-based
selection-matrix minimum-distance idiom `quaidsFit()`'s own symmetry-
restriction stage uses (`src/quaids.src:526-614`), with a diagonal
restriction pattern instead of `gamma_ij=gamma_ji`, and the same `trap
1,1;`/`scalmiss()`-guarded graceful degradation Milestone 12 established
for the analogous `invpd()` calls.

**Decisions confirmed with the repo owner (`AskUserQuestion`) before
implementation**: full implementation in one milestone, not split into
sub-steps; adding-up honestly documented as approximate for the corrected
coefficients (a real, known property of Shonkwiler-Yen itself, not forced
exact via post-hoc renormalization); probit regressors reuse
`intcpt`/`prices`/`totexp` already passed to the estimator, no new
required argument.

**Scope, deliberately limited, mirroring the Milestone 10-then-13
AIDS-then-QUAIDS curvature precedent**: **unconstrained only** in this
pass -- `quaidsZeroFit()` errors clearly if `aCtl.homogenous = 1`.
Imposing homogeneity/symmetry *on top of* the correction is real,
additional work (combining two different minimum-distance restrictions
simultaneously), left for a follow-up. **Update, Milestone 30**: this
follow-up is resolved -- see that section for the design and two more
real bugs found along the way, including one in this milestone's own
shipped unconstrained mode. Standard errors use a simplified
`V(vec(b)) = S .*. inv(gg)` formula -- honestly documented as not
correcting for the nonlinear translog-price-index feedback the way
`quaidsFit()`'s own Jacobian-corrected variance does, nor for first-stage
probit/IV generated-regressor uncertainty, matching the established
precedent for `quaidsCurvatureFit()`'s own "simplified, not a full
sandwich" SE.

**Real bugs found and fixed while building this, all via direct empirical
testing**:

1. `struct glmControl gCtl;`/`struct glmOut gOut;` declared *inside* the
   per-good probit `do while` loop threw "Invalid structure redefinition"
   on the second pass through the loop -- GAUSS does not allow a struct
   type to be redeclared inside a loop body. Fixed by hoisting both
   declarations above the loop.
2. A local variable named `f` (the probit density) triggered "Duplicate
   definition of local 'f'" -- renamed to `fDens` throughout.
3. `F[., i] = maxc((gOut.yhat)'|(1e-3*ones(1, nobs)))';` had a stray
   trailing transpose: `maxc()` on a `2 x nobs` input already returns the
   correct `nobs x 1` column, and the extra `'` flipped it to `1 x nobs`,
   throwing "Rows don't match" on assignment. Fixed by removing it.

**A known, unresolved limitation, found by running a seed screen**:
GAUSS's built-in `glm()` (used for the first-stage probits, no new
package dependency) can hard-crash on some inputs with an uncatchable
`Intel MKL ERROR: Parameter 5 was incorrect on entry to DGELS` -- confirmed
this is **not** trappable via this codebase's usual `trap 1,1;`/
`scalmiss()` guard idiom, the same class of non-trappable failure already
documented for `eighv()`'s call-arity mismatch inside
`quaidsCurvatureBootstrapFit()` (Milestone 15). Some seeds (e.g. seed=2)
trigger it, the shipped seed=1 fixture does not. Time-boxed decision: pick
a working seed rather than hardening `quaidsZeroFit()` against this
failure mode in this pass -- documented as a real, known limitation in
`docs/USAGE_GUIDE.md`/`docs/METHODOLOGY_NOTES.md`, not silently absent.

**Fixture calibration, screened empirically, not guessed**:
`tests/quaidsfixtures.src`'s new `_quaidsZeroSyntheticDGP(tobs, seed)`
generates a latent (uncensored) 5-good QUAIDS share the same way
`_quaidsSyntheticDGP()` does, then censors it the economically correct
way -- `w_i = max(0, latent_i) / sum_j max(0, latent_j)`, an accounting
identity (what real survey shares actually are), not an ad hoc
redistribution, so adding-up holds exactly in the *observed* data by
construction. Getting a genuine, non-degenerate censoring rate required
real experimentation: reducing the noise term alone (tried at `.12` then
`.04` against `_quaidsSyntheticDGP`'s own `2`) had almost no effect on
zero-share fractions (confirmed empirically); reducing price variance
instead made things *worse*, not better (also confirmed, then reverted).
The combination that worked -- full price variance kept, structural
coefficients (`gamma`/`beta`/`lambda`/`al1`) scaled to `0.25x` their
`_quaidsSyntheticDGP()` magnitudes -- confirmed that the **deterministic**
`price*gamma`/`expenditure*beta` structural swing, not noise or price
variance, is the dominant driver of negative latent shares in this DGP
family at the original scale. `seed=1` (found by direct screening 1-30,
not arbitrary) gives per-good zero-share fractions `[0.843, 0.184, 0.817,
0.211, 0.171]` -- genuinely uneven but non-degenerate, and both
`quaidsZeroFit()` and naive `quaidsFit()` converge cleanly on it.

**The core empirical validation, confirmed via a direct seed-level
comparison before writing the formal test suite**: on this fixture,
`quaidsZeroFit()`'s corrected coefficients recover the true *latent*
(uncensored) DGP parameters better than naively fitting `quaidsFit()` on
the same *censored* data, on **both** metrics -- max absolute difference
`2.0262317` (corrected) vs. `2.1677279` (naive); mean absolute difference
`0.40114995` (corrected) vs. `0.40335223` (naive). A real, if modest,
improvement -- consistent with Shonkwiler-Yen being a known approximation
to a fully efficient censored-system estimator, and with the high
per-good censoring rates this fixture has. Documented honestly rather
than searching for a seed with a more dramatic-looking gap.

**Testing**: `tests/quaids_zero_test.e` (17 checks) -- the fixture's own
exact adding-up identity; the diagonal-delta restriction holds exactly
(off-diagonal entries exactly `0`, on-diagonal entries genuinely
estimated); shape/finiteness of `probitB`/`se`/`b`; all `n` first-stage
probits converged; and the core recovery-comparison validation above.
Added to `tests/run_source_tests.ps1`'s default list. `tests/
package_public_api.e` gained a fourth inline dataset (mirroring
`_quaidsZeroSyntheticDGP(3000, 1)`, duplicated inline per that file's own
"no dependency on tests/-only fixture code" principle) exercising
`quaidsZeroFit()`/`printQuaidsZero()` against the real installed package.

**Version bump to `0.14.0`**: a new required public proc (`quaidsZeroFit`,
plus its paired printer `printQuaidsZero`) and a new required public
struct (`quaidsZeroOut`), matching this project's established policy of
bumping on real new public API surface. No new package dependency --
`glm()` is part of GAUSS's own base runtime.

### Milestone 20 — Robust and Cluster-Robust Standard Errors — COMPLETE (2026-07-28)

> **Erratum (0.6.1):** the closed-form robust/cluster SE shipped by this milestone were about sqrt(nobs) too large (bread and meat both divided by nobs), and the residual omitted `u*rho`; the "dramatically more conservative than classical SE" finding recorded below was that bug, and the hand check re-typed the same formula. Fixed and checked against R `sandwich` in 0.6.1 (see CHANGELOG 0.6.1).

**Context**: fifth and final item of the full-demand-system-workflow
outline being worked through in order (after Milestone 16's
`quaidsSharesFit`, Milestone 17's `quaidsQuadraticTest`, Milestone 18's
`quaidsCurvatureBootstrapCI`, and Milestone 19's `quaidsZeroFit`). Direct
exploration, before any planning, confirmed every covariance in this
library (`quaidsFit()`'s `qOut.homogV`/`symcV`, the IV first stage,
`quaidsCurvatureFit()`'s `cOut.v`, `quaidsZeroFit()`'s `zOut.v`) rests on
a single pooled, homoskedastic `S = sse/nobs` combined with the shared-
design-matrix `S.*.inv(gg)` Kronecker sandwich -- no heteroskedasticity-
robust or cluster-robust computation existed anywhere in this library.

**Neither GAUSS's base runtime nor the installed `tsmt` package could be
adopted directly**: `c:\gauss26\src\robust.src`'s `robustSE`/`clusterSE`/
`hacSE` and `tsmt`'s near-identical procs are both single-equation
`(X'X)^-1 (...) (X'X)^-1` sandwiches for one dependent variable and
shared regressors -- neither generalizes to this library's stacked
multi-equation system, where `n1` share equations share one design matrix
`X`. Adopting either would mean unpacking into exactly the same
per-cluster score-aggregation math this milestone builds directly, for
zero net simplification -- the same conclusion this project reached about
`gmmFitIV` at Milestone 2. This was genuinely new math, not a reuse-an-
existing-utility milestone.

**Decisions, confirmed with the repo owner via `AskUserQuestion` before
implementation**:

1. **A new standalone `quaidsRobustFit()` sibling proc**, not a
   modification of `quaids.src` -- matching this project's dominant
   precedent since Milestone 16 (curvature, welfare, shares, zero-
   correction are all self-contained siblings) over Milestone 12's
   narrower "modify shipped code" exception. Accepted trade-off: a
   **simplified bread** (`inv(gg)`-based, not `quaidsFit()`'s own
   intricate nonlinear-price-index-feedback Jacobian correction), the
   same class of honestly-documented simplification
   `quaidsCurvatureFit()`/`quaidsZeroFit()` already ship.
2. **Robust and cluster-robust unified through one `clusterId`
   argument**, not two separate code paths: `clusterId = 0` means
   heteroskedasticity-robust (every observation its own cluster,
   `G = nobs`); a supplied `Tx1` group-label vector means cluster-robust
   with a CR1 small-sample correction -- marginal extra complexity over
   robust-only, since `clusterId = 0` is the literal `G = nobs` special
   case of the same formula.
3. **A cluster-aware bootstrap ships in this same milestone** -- the
   repo owner chose to include this now rather than defer it as a
   separate follow-up, unlike the Milestone 10/15 curvature/bootstrap
   split.

**The math**, given an already-fitted `qOut` and the raw sample: rebuild
per-observation model-implied fitted shares at `qOut.bestB` (a fourth
independent copy of the share formula already duplicated in
`quaidsElas_()`/`quaidsSharesFit()`, vectorized across the whole sample);
residuals `U = w[.,1:n1] - fittedW[.,1:n1]`; rebuild the shared regressor
block `X = intcptFull~pricesHybrid[.,1:n1]~endog~qOut.u` at the converged
point, mirroring `quaidsFit()`'s own STARTING VALUE block's
`prices[.,1:n1]` regressor construction for either `aCtl.homogenous`
value; `Infl[.,(i-1)*k+1:i*k] = X.*U[.,i]` for each of the `n1` equations
(the standard per-observation score contribution); aggregate `Infl`'s
rows by `clusterId` (confirmed via a small hand-verifiable example that
`un = unique(clusterId,1); D = clusterId .== un'; InflG = D'Infl;`
correctly sums each group's rows, not assumed); `Meat =
c*(InflG'InflG)/nobs`, `c = (G/(G-1))*((nobs-1)/(nobs-K))` (the standard
CR1 correction); `bread = eye(n1).*.inv(gg)`; `v = bread*Meat*bread`.
`rOut.b` is an exact (not approximate) re-expression of `qOut.bestB`'s
first `n1` columns in the `k`-row reduced-form basis `X`'s own columns
use -- confirmed by direct algebraic derivation (under homogeneity,
`gamaFull[.,i]'*prices` collapses exactly to
`pricesRel[.,1:n1]*gama[1:n1,i]`) before writing the slicing code.

> **Superseded (0.6.1):** the `/nobs` in `gg` and `Meat` above was the 0.6.0 scale bug (rOut.v = nobs*Var(b)), and K is now the per-equation k, not n1*k. Since 0.6.1: `gg = X'X`, `Meat = c*(InflG'InflG)`, `K = k`. See CHANGELOG 0.6.1.

**Real bugs found and fixed while building this, all via direct
empirical testing**:

1. **GAUSS identifiers are case-insensitive** -- a local named `K`
   silently collided with an already-declared local `k`
   (`error G0089: Duplicate definition of local 'K'`), and the subsequent
   `K = n1*k;` assignment overwrote `k` itself, corrupting the
   `Infl[.,(i-1)*k+1:i*k]` column-range construction downstream
   (`error G0046: Columns don't match`). Fixed by renaming to `Kdof`,
   distinct in more than case from `k`.
2. **A genuine shape mismatch between the bootstrap and the closed-form
   sandwich**: an early version of `quaidsRobustBootstrapFit()` tracked
   `vec(qOut.bestB)`'s full, adding-up-recovered shape as its bootstrap
   draws, while `quaidsRobustFit()`'s own `se` is in the reduced form,
   one fewer row. Invisible until `printQuaidsRobustBootstrap()` was
   actually run against real data (`error G0058: Index out of range`,
   not a silently-wrong number). Fixed by extracting a shared private
   helper, `_quaidsRobustReduceB()`, called identically by both procs.
3. **A genuinely flaky test, found only by running it repeatedly**:
   `tests/quaids_robust_bootstrap_test.e`'s core "cluster seBoot > naive
   seBoot" check passed on the first full-suite run but failed on the
   very next release-verification run with identical code and seed --
   confirmed nondeterministic by running the file three times in a row
   directly (pass, fail, fail), not a one-off fluke. Root cause: `tests/
   quaidsfixtures.src`'s new `_quaidsClusterSyntheticDGP()` drew
   `clusterId` via bare `ceil(rndu(tobs,1)*nClusters)`, unlike every other
   draw in this file's fixtures, which all use `rndns(rows,cols,seed)`'s
   explicit-seed form -- `rndu()` has no such form (confirmed empirically:
   `rndu(r,c,seed)` throws `error G0136`), so this one draw depended on
   GAUSS's ambient global random state rather than the fixture's own
   `seed` argument. Fixed with one `rndseed seed;` call at the top of the
   proc; re-running the bootstrap test four times afterward all passed
   identically.
4. **`tests/package_public_api.e` reused the wrong fixture**: the new
   `quaidsRobustBootstrapFit()` block initially reused this file's main
   seed=11 dataset (documented as "a known non-converging seed") -- but
   the robust APIs require a converged base fit: `quaidsRobustFit()`
   requires the caller's `qOut` to have converged, and
   `quaidsRobustBootstrapFit()` explicitly requires its own internal base
   `quaidsFit()` call to converge, throwing `"the base (unresampled)
   quaidsFit() did not converge"` against the real installed package,
   caught by the release-verification gate itself. Fixed by reusing the
   file's own already-converging seed=500 AIDS fixture instead.

**A real, empirically-confirmed finding about the simplified bread's
practical consequence**: comparing `quaidsRobustFit()`'s closed-form `se`
(`clusterId=0`) against `qOut.homogSE` on a real fitted dataset showed
the closed-form SE was dramatically more conservative -- often more than
an order of magnitude larger, especially for the IV-residual coefficient
(low marginal variance by this fixture family's own strong-instrument
design). Checked directly rather than assumed to be a bug: an
independent hand-derivation of a classical (non-robust) `S.*.gg`-style
formula, built from the *same* `X`/`U` `quaidsRobustFit()` itself uses,
landed within roughly a factor of 1-3 of the robust `se` -- confirming
the huge gap against `qOut.homogSE` is entirely attributable to comparing
a simple equation-by-equation sandwich against the full cross-equation-
efficient FGLS system, not a defect in the sandwich formula.
`quaidsRobustBootstrapFit()`'s bootstrap SE, which resamples and refits
the actual efficient estimator, confirmed this: it landed much closer to
`qOut.homogSE` than the closed-form sandwich did on the same data.
Documented prominently in `CLAUDE.md`, `docs/USAGE_GUIDE.md`,
`docs/METHODOLOGY_NOTES.md`, and `quaidsRobustFit()`'s own command-
reference page.

> **Superseded (0.6.1):** this robust-vs-classical gap was not a property of the simplified bread. It was a bug: `gg = X'X/nobs` and `Meat/nobs` made `rOut.v` = nobs*Var(b), so robust SE were about sqrt(nobs) too large. See CHANGELOG 0.6.1.

**Testing**: `tests/quaids_robust_test.e` (26 checks after Milestone 22)
-- point-estimate
cross-check against a fresh, independent hand-evaluation; the exact-
identity regression guard (`clusterId=0` vs. an explicit
`seqa(1,1,nobs)` per-row label); the "same order of magnitude as an
independently-derived classical formula" check described above; the
reshape/cell-position regression guard (written from day one, not found
the hard way a third time); shape/finiteness/non-negativity; and the
core non-vacuous check on a new fixture,
`_quaidsClusterSyntheticDGP()` (`tests/quaidsfixtures.src`, a genuine
within-cluster-correlated noise component, needed because every other
fixture in this file has plain i.i.d. noise) -- cluster-robust `se`
measurably exceeds the naive `se`. Milestone 22 extends this with
full-basis covariance expansion checks for robust shares, elasticities,
and welfare. `tests/quaids_robust_bootstrap_test.e` (17 checks after
Milestone 22, added to the existing `-SkipBootstrap`-gated group) mirrors
this with the bootstrap variant and full-basis bootstrap covariance
expansion. `tests/package_public_api.e` gained calls to all four new procs
(`clusterId=0` only, since cluster-specific
behavior is already thoroughly validated in the two dedicated test files).

**Version bump to `0.15.0`**: two new required public procs
(`quaidsRobustFit`, `quaidsRobustBootstrapFit`, plus their paired
printers) and two new required public structs (`quaidsRobustOut`,
`quaidsRobustBootOut`), matching this project's established policy of
bumping on real new public API surface. No new package dependency.

**This completes the originally-outlined five-item full-demand-system-
workflow**: predicted shares (Milestone 16), a quadratic-term
specification test (Milestone 17), bootstrap percentile confidence
intervals (Milestone 18), zero-share correction (Milestone 19), and now
robust/cluster standard errors (Milestone 20). One still-unrequested
follow-up remains, flagged at Milestone 19: homogeneity/symmetry
imposition on top of the Shonkwiler-Yen zero-share correction.

### Milestone 21 — Applied Workflow Driver — COMPLETE

- [x] Add the first workflow-layer proc, `quaidsWorkflowFit()`, as a thin
  composition wrapper around existing public APIs rather than a new
  estimator.
- [x] Return a flat `quaidsWorkflowOut` structure with core fit fields,
  sample-mean evaluation point, predicted shares, elasticities, and robust/
  cluster-robust SE when the base fit converges.
- [x] Add source-tree parity coverage proving the workflow output matches
  explicit manual calls to `quaidsFit()`, `quaidsSharesFit()`,
  `quaidsElasFit()`, and `quaidsRobustFit()`.
- [x] Add model-choice and restriction-test summaries, including a convenient
  path for `quaidsQuadraticTest()` on an unconstrained QUAIDS comparison fit.
- [x] Add optional welfare scenario inputs and output fields via
  `quaidsWorkflowScenarioFit()`, preserving `quaidsWorkflowFit()`'s shorter
  signature.
- [x] Add export-ready result bundles or adapters so workflow output can feed
  `pubtable` without manual reshaping.
- [x] Add installed-package public API coverage before closing this milestone.
- [x] Add examples before closing this milestone.

### Milestone 22 — Robust Inference Propagation — COMPLETE

- [x] Add `quaidsRobustCovariance(qOut, rOut, aCtl)` to expand
  `quaidsRobustFit()`'s reduced robust/cluster covariance into
  `qOut.bestB`'s full coefficient basis for downstream delta-method procs.
- [x] Add `quaidsRobustBootstrapCovariance(qOut, rbOut, aCtl)` to compute
  the empirical covariance of `quaidsRobustBootstrapFit()` draws and expand
  it into the same full basis.
- [x] Wire `quaidsWorkflowFit()` to return robust propagated SE for
  predicted shares and elasticities, with `postRobustValid`,
  `robustBestB`, and `robustBestV` fields.
- [x] Wire `quaidsWorkflowScenarioFit()` to return robust propagated
  welfare SE (`welfareRobustValid`, `seCVRobust`, `seEVRobust`).
- [x] Add source-tree parity/regression coverage for closed-form robust
  propagation, bootstrap covariance expansion, and workflow robust
  post-estimation fields.
- [x] Add installed-package public API smoke calls and command-reference
  documentation for both new helpers.

### Milestone 23 -- Preflight Data/Design Diagnostics -- COMPLETE

- [x] Add `quaidsPreflight()` as a silent, struct-returning diagnostic pass
  that runs before estimation and does not mutate inputs or call
  `quaidsFit()`.
- [x] Add `quaidsPreflightOut` fields for dimensions, finite-value checks,
  share adding-up, zero/negative shares, price/expenditure/instrument
  variation, first-stage IV F statistics, design invertibility, cluster
  counts, and convergence-risk screening.
- [x] Add `printQuaidsPreflight()` as the separated console printer,
  preserving the package's Fit/print split.
- [x] Add focused source-tree coverage in `tests/quaids_preflight_test.e`
  and installed-package smoke coverage in `tests/package_public_api.e`.
- [x] Add command-reference, usage-guide, feature-matrix, README, changelog,
  and CLAUDE orientation updates.

Follow-ups: richer weak-IV diagnostics, user-configurable tolerances, and
survey-design-aware preflight checks should be considered with the
survey/microdata milestone rather than forced into this first diagnostic
slice. A compact workflow summary is now present via Milestone 24; a full
nested `quaidsPreflightOut` field remains intentionally out of scope for the
flat workflow struct.

### Milestone 24 -- Workflow Preflight Summary -- COMPLETE

- [x] Wire `quaidsWorkflowFit()` to call `quaidsPreflight()` before
  estimation and echo a compact summary in `quaidsWorkflowOut`.
- [x] Preserve existing behavior: preflight is diagnostic and non-gating,
  and the workflow still calls `quaidsFit()` rather than becoming a
  bad-input-safe wrapper.
- [x] Add workflow parity checks proving the new fields match a direct
  `quaidsPreflight()` call, plus installed-package smoke assertions.
- [x] Update command-reference, usage-guide, feature-matrix, README,
  changelog, roadmap, and CLAUDE orientation notes.

Follow-ups: full nested preflight structs and opt-in workflow gating should
be treated as a future API design question, not added implicitly to the flat
workflow output. The next high-value roadmap item is survey/microdata support:
sampling weights, strata, replicate weights, and population aggregation.

### Milestone 25 -- Sampling-Weighted Workflow Evaluation -- COMPLETE

- [x] Add `quaidsSurveyWorkflowFit()` as an opt-in survey/microdata workflow
  wrapper that keeps `quaidsFit()`'s estimator unchanged but evaluates
  predicted shares and elasticities at a sampling-weighted representative
  point.
- [x] Add survey metadata fields to `quaidsWorkflowOut`:
  `surveyWeighted`, `surveyWeightValid`, `surveyWeightSum`,
  `surveyWeightNPositive`, `surveyWeightMin`, and `surveyWeightMax`.
- [x] Validate sampling weights with clear fail-fast diagnostics:
  `Tx1`, finite/non-missing, nonnegative, and positive total weight.
- [x] Add focused source-tree coverage in
  `tests/quaids_survey_workflow_test.e` proving weighted evaluation parity
  with a manual weighted mean and direct `quaidsSharesFit()`/
  `quaidsElasFit()` calls, plus installed-package smoke coverage.
- [x] Update command-reference, usage-guide, feature-matrix, README,
  changelog, roadmap, and CLAUDE orientation notes.

Follow-ups: full survey-design estimation remains deliberately open:
weighted moment conditions inside `quaidsFit()`, strata, replicate weights,
design-based covariance, and weighted population aggregation beyond a single
representative evaluation point should be handled as separate milestones.
This is the next high-value roadmap item (see the "Post-20 Development
Roadmap" section above, item 4). **Update, Milestone 26**: the "weighted
moment conditions inside `quaidsFit()`" item is resolved -- see below.

### Milestone 26 -- Sampling-Weighted Estimation and Design-Based SE -- COMPLETE

Closes Milestone 25's own biggest deferred item: the estimator itself is
now genuinely sampling-weighted, not just the post-estimation evaluation
point.

- [x] Add an optional `weight` argument to `quaidsFit()` (GAUSS dynargs;
  byte-identical when omitted or uniform), applying the standard
  survey-WLS `sqrt(weight)`-scaled cross-product at every moment/
  cross-product site in the starting value, iteration loop, Jacobian-
  corrected variance, and overidentification test. Confirmed the
  symmetry-restriction stage needs no change (a pure function of already-
  computed `b`/`v`).
- [x] Add a required `weight` argument to the private
  `_quaidsIVFirstStage()` helper (all three callers updated: `quaidsFit()`,
  `quaidsPreflight()`, `quaidsZeroFit()`).
- [x] Add `weighted`/`weightSum`/`effN` (Kish's effective sample size) to
  `quaidsOut`.
- [x] Add a required `weight` argument (mirroring `clusterId`'s own
  convention in this proc) plus `weightValid`/`weightSum`/`effN` to
  `quaidsPreflight()`/`quaidsPreflightOut`.
- [x] Add an optional `weight` argument to `quaidsRobustFit()`/
  `quaidsRobustBootstrapFit()`, using the Horvitz-Thompson pweight-robust
  convention (bread scaled by `sqrt(weight)`, score contribution scaled by
  PLAIN `weight` -- a deliberately different convention from the point
  estimate's own, checked directly against a wrong alternative in the new
  test file, not just derived on paper).
- [x] Thread an optional `weight` argument through `quaidsWorkflowFit()`/
  `quaidsWorkflowScenarioFit()` into their own `quaidsFit()`/
  `quaidsPreflight()`/`quaidsRobustFit()` calls; add matching
  `weighted`/`weightSum`/`effN`/`preflightWeightValid`/
  `preflightWeightSum`/`preflightEffN` fields to `quaidsWorkflowOut`.
- [x] Update `quaidsSurveyWorkflowFit()` so its own `weight` argument also
  fits the estimator (forwarded into `quaidsWorkflowFit()`'s new argument),
  not just the evaluation point -- a deliberate, documented behavior
  change from the Milestone 25 release.
- [x] Add `_quaidsSurveyWeightedDGP()` to `tests/quaidsfixtures.src`: an
  informatively-sampled fixture (selection on an unobserved error term,
  not an included covariate) with known true population parameters, for a
  genuine "weighted beats naive" recovery check.
- [x] Add `tests/quaids_survey_test.e` (19 checks): exact-identity
  regression guard, invalid-weight preflight error, the sqrt-vs-plain
  sandwich convention checked directly, and the core non-vacuous
  weighted-beats-naive check.
- [x] Update `tests/quaids_workflow_test.e` (27 -> 32 checks),
  `tests/quaids_preflight_test.e` (13 -> 16 checks), and
  `tests/quaids_survey_workflow_test.e` (15 -> 17 checks, replacing its
  now-incorrect "leaves the estimator unchanged" assertion).
- [x] Update `tests/package_public_api.e` with real weight exercises
  against the installed package.
- [x] Run the full existing test suite (18 files, no `-SkipBootstrap`)
  immediately after the core estimator changes, before writing any new
  weighted-specific tests, to confirm byte-identical unweighted behavior
  -- confirmed only `quaids_survey_workflow_test.e` needed updating,
  everything else stayed byte-identical.
- [x] Update command-reference, usage-guide, methodology-notes (the
  sqrt-vs-plain-weight derivation), feature-matrix, README, changelog,
  roadmap, and CLAUDE orientation notes.

Follow-ups: formal strata as a concept distinct from clustering,
finite-population correction, and weighted population-total aggregation
beyond a single representative evaluation point all remain open.
**Update, Milestone 27**: the "replicate-weight (BRR/jackknife/Fay's
BRR) variance" item is resolved -- see below.

### Milestone 27 -- Replicate-Weight (Jackknife/BRR) Variance Estimation -- COMPLETE

Closes the item Milestone 26's own "Follow-ups" note flagged as the next
explicitly-unstarted piece of survey/microdata support.

- [x] Add `quaidsReplicateWeightFit()` (new file, `src/quaidsreplicate.src`):
  replicate-weight standard errors from a caller-supplied `TxR` matrix of
  pre-computed replicate weight columns and a scale factor (positive
  scalar or `Rx1` vector, always required -- no design auto-detected).
  Reuses Milestone 26's `quaidsFit()` `weight` argument unchanged for
  both the full-sample point estimate and every replicate refit.
- [x] Implement the general linearized replication-variance formula
  `V = sum_r c_r * vec(b_r - b_full) * vec(b_r - b_full)'` underlying
  jackknife (JK1/JKn), BRR, and Fay's BRR alike.
- [x] Add `printQuaidsReplicateWeight()` and the new `quaidsReplicateOut`
  struct (`src/quaids.sdf`).
- [x] Find and guard against a real, non-trappable `error G0058` crash
  mode (a replicate weight concentrated on too few effectively-weighted
  rows can drive `quaidsFit()`'s iteration into a rank-deficient state)
  via a pre-call effective-sample-size check (`effN < 2x design columns`)
  -- confirmed by direct reproduction that `trap 1` does not catch this
  failure, the same class already documented for `eighv()`/`glm()`.
- [x] Add `tests/quaids_replicate_test.e` (28 checks), including an EXACT
  zero-variance identity check (replicate weights identical to the base
  weight give exactly-zero `v`/`se`) contrasted against a genuine
  JK1-style non-vacuous design, and partial-failure handling via the new
  `effN` pre-check.
- [x] Add two `tests/guard_error_cases/` scripts
  (`replicate_bad_weights_shape.e`, `replicate_negative_scale_factor.e`).
- [x] Add a real `quaidsReplicateWeightFit()`/`printQuaidsReplicateWeight()`
  exercise to `tests/package_public_api.e` against the installed package.
- [x] Run the full existing test suite (19 files, no `-SkipBootstrap`)
  after every change, confirming zero regressions.
- [x] Update command-reference (two new pages), usage-guide,
  methodology-notes (the general replication-variance derivation and the
  `error G0058` finding), feature-matrix, README, changelog, roadmap, and
  CLAUDE orientation notes.

Follow-ups: formal strata as a concept distinct from clustering, and
design-based finite-population correction, remain open -- the last two
items from Milestone 25/26's own original survey/microdata scope.
`quaidsReplicateWeightFit()` is not wired into `quaidsWorkflowFit()`/
`quaidsSurveyWorkflowFit()` in this pass (a deliberate, minimal-footprint
choice, matching the "new sibling proc first, workflow integration later
if wanted" precedent set by most milestones since 16) -- a future
milestone could add an optional replicate-weight SE path to the applied
workflow layer if a real use case asks for it.

### Milestone 28 -- Keyword-Argument API Conversion -- COMPLETE

Requested directly by the repo owner (not from the roadmap outline):
convert the public API to use GAUSS's named/optional (`param=default`)
argument syntax where appropriate, explicitly authorized as a breaking
change since the package has not yet been publicly released.

- [x] Confirm GAUSS's keyword-argument mechanics empirically before
  converting any real source file: a parameter is keyword-callable only
  with an explicit default; keyword-defaulted parameters and `...`
  (dynargs) cannot coexist in the same proc (`error G0742`); a required
  parameter cannot be called by name (`error G0739`); required parameters
  must precede defaulted ones in the declaration for positional calls to
  bind safely.
- [x] Convert nine public procs' optional arguments (previously either a
  dynargs trailing `weight`, or a required-positional argument using a
  `0`-sentinel convention) to genuine keyword-defaulted parameters:
  `quaidsFit` (`weight=0`), `quaidsPreflight` (`clusterId=0, weight=0`),
  `quaidsRobustFit` (`clusterId=0, weight=0`),
  `quaidsRobustBootstrapFit` (`clusterId=0, seed=0, weight=0`),
  `quaidsCurvatureBootstrapFit` (`seed=0`), `quaidsWorkflowFit`
  (`clusterId=0, weight=0`), `quaidsWorkflowScenarioFit`
  (`clusterId=0, weight=0`), `quaidsSurveyWorkflowFit` (`clusterId=0`),
  `quaidsReplicateWeightFit` (`weight=0, method="custom"`).
- [x] Reorder parameters in four procs where a required argument
  originally sat after what became a defaulted one:
  `quaidsRobustBootstrapFit` (`B` moved before `clusterId`/`seed`/
  `weight`), `quaidsWorkflowScenarioFit` (`intcptPt`/`pricesPt0`/
  `pricesPt1`/`totexpPt0` moved before `clusterId`),
  `quaidsSurveyWorkflowFit` (`clusterId` moved after the required
  `weight`), `quaidsReplicateWeightFit` (`replicateWeights`/
  `scaleFactor` moved before `weight`/`method`).
- [x] Leave every parameter this project already deliberately made
  required-with-no-default (`B` in both bootstrap procs,
  `replicateWeights`/`scaleFactor` in `quaidsReplicateWeightFit`) as
  plain required, non-keyword-callable positional arguments, matching
  the established "never silently guess an inference-affecting
  parameter" precedent.
- [x] Remove dead `dynargsGet()` calls and `local weight;` declarations
  from every converted proc's body (leaving the old `local` entry throws
  `error G0089: Duplicate definition`, since `weight` is now a formal
  parameter). Simplify `quaidsWorkflowScenarioFit()`'s body: the old
  `isWeighted`-branching dynargs logic collapsed into one unconditional
  forwarding call, since `weight=0` already hits `quaidsWorkflowFit()`'s
  own unweighted path.
- [x] Find every real call site for the four reordered procs across
  `tests/` and `examples/` and fix each one (an unfixed old positional
  call would silently misbind values into the wrong slots, not throw a
  compile error).
- [x] Run the full existing test suite (19 files, no `-SkipBootstrap`, plus
  all `tests/guard_error_cases/` scripts) after every source and call-site
  change, confirming zero regressions.
- [x] Found and fixed a real gap between `#include`-compiled and
  `library`-loaded keyword defaults, caught only by running the full
  installed-package release gate (`tests/package_public_api.e` against a
  real `library quaids;` load), not by the source-tree suite:
  `scripts/build_lcg.ps1`'s proc-detection regex only scans the single
  line containing `proc (...) = name(`, so any of the four converted
  procs whose signature wrapped onto a second line had its trailing
  `param=default` markers land unscanned, silently missing the `: keywords`
  tag GAUSS's `library` autoloader needs to allow a call with fewer than
  the full parameter count. Fixed by reformatting those four signatures
  (`quaidsPreflight`, `quaidsWorkflowScenarioFit`,
  `quaidsSurveyWorkflowFit`, `quaidsReplicateWeightFit`) onto a single
  line rather than patching the regex itself.
- [x] Update command-reference pages, usage guide, CLAUDE orientation
  notes, and this roadmap for the new keyword-argument signatures and the
  four reordered parameter lists.

Follow-ups: none identified -- this milestone is a pure API-ergonomics
conversion with no new computation and no open design question. Existing
non-reordered call sites elsewhere in `tests/`/`examples/` that still pass
a trailing `0`/`0, 0` sentinel positionally were left as-is where they
still bind correctly (only the four reordered procs required real fixes);
they remain valid GAUSS, just not updated to the newer keyword style,
since doing so was not required for correctness.

### Milestone 29 -- Caller-Side Struct Auto-Declaration Cleanup -- COMPLETE

Requested directly by the repo owner: review every procedure for GAUSS's
struct-inference return typing (`proc (struct T) = name(...);`, no
variable name in the return slot) "where ever applicable," with an
example from a sibling project (`dccelib`'s `cce_mg()`).

- [x] Confirmed by direct `grep` that every struct-returning proc in this
  library already uses the inference-enabling declaration form -- the
  standing convention since Milestone 5's `quaidsControlCreate()`. No
  proc-declaration changes were needed.
- [x] Empirically verified GAUSS's actual auto-declaration mechanics
  before touching any file: caller-side inference works via both
  `#include` and `library quaids;`; does NOT survive a plain struct-to-
  struct copy (`b = a;`, throws `error G0008` on first field access);
  does NOT allow retyping an already-inferred variable from a second,
  different struct-returning call in the same scope (`error G0504`); and
  is never optional for a struct local declared INSIDE a proc body
  (doubles as the required local-variable declaration, `error G0025` if
  removed).
- [x] Confirmed cleanup scope with the repo owner via `AskUserQuestion`:
  tests + examples + docs (the user-facing surface), not internal
  `src/`-to-`src/` calls.
- [x] Built a script-verified removal pass (not manual file-by-file
  editing) applying the three safety rules above across
  `tests/*.e`/`tests/guard_error_cases/*.e`/`examples/*.e` (230 removable
  pre-declarations) and, with per-fenced-code-block scoping (docs
  legitimately reuse the same variable name across independent Format/
  Examples snippets), `docs/command-reference/*.md`/
  `docs/USAGE_GUIDE.md`/`README.md` (122 more).
- [x] Found and fixed a real, previously-undetected bug in already-
  shipped `src/pubtable_quaids.src`: `ptFromQuaidsElas()` returned
  `retp(ptModelTable(ptModelFromQuaidsElas(...)))` directly -- a call
  into an EXTERNAL `pubtable` package proc with no intermediate local
  `struct ptTable` variable of its own -- which genuinely breaks caller-
  side inference (confirmed by isolated reproduction), and, since
  `ptTablesFromQuaidsElas()` calls `ptFromQuaidsElas()` internally, the
  same failure propagated into ITS callers' indexed field access too.
  Narrowed the exact trigger (single-level delegation to one of this
  library's OWN already-typed procs works fine; only the external-
  package/no-local-variable combination breaks) before fixing it the same
  way every other struct-returning proc in this codebase already does:
  local `struct ptTable tbl;`, assign, `retp(tbl);`.
- [x] Re-ran the full local suite (19 files, no skips) after the removal
  pass and the bugfix, confirming zero regressions -- including the two
  files that caught real problems during this milestone
  (`quaids_pubtable_test.e` for the bug, `quaids_synthetic_validation_test.e`
  for an early proc-body-unaware removal pass that had to be corrected
  before reapplying).
- [x] Ran all three `examples/*.e` scripts directly and confirmed clean
  output with no errors.

Follow-ups: none identified. No package rebuild/reinstall was needed
(`pubtable_quaids.src` is not in `package.json`'s `src` array), and no
version bump (pure ergonomics cleanup plus one bugfix to an optional
adapter file, no public signature changed).

### Milestone 30 -- Homogeneity/Symmetry for quaidsZeroFit() -- COMPLETE

Closes the item Milestone 19's own header flagged as a deliberate
follow-up: `aCtl.homogenous=1` was a hard error in `quaidsZeroFit()`;
combining a symmetry restriction with the existing diagonal-delta
restriction "in the same pass" was explicitly called out as real,
additional work at the time.

- [x] Planned via `EnterPlanMode`/`ExitPlanMode` before writing code,
  given the size of the estimation-math change -- research for the plan
  surfaced a second, independent, real bug (see below), confirmed with
  the repo owner via `AskUserQuestion` before folding its fix into this
  milestone's scope.
- [x] Generalized `quaidsZeroFit()`'s estimation core to
  `n1 = n - aCtl.homogenous` (only `n1` relative price columns used as
  regressors under homogeneity), mirroring `quaidsFit()`'s own
  reparametrization exactly. Verified as a byte-identical no-op refactor
  for the unconstrained case before extending to homogeneous mode.
- [x] Found and fixed a real, previously-undetected bug in the already-
  shipped Milestone 19 unconstrained mode: `quaidsZeroFit()` never
  converted its estimated gamma coefficients out of the internal
  relative-price basis into genuine absolute-price form (unlike
  `quaidsFit()`, which has a dedicated recovery block for exactly this).
  Fixed via a new `_quaidsZeroRecoverAbsolute()` helper, in **both**
  modes (confirmed with the repo owner as in-scope, a real value-
  changing behavior change to already-shipped output).
- [x] Implemented the recovery step via direct per-column matrix
  left-multiplication rather than `quaidsFit()`'s own vec/sortind
  selection-matrix idiom -- found, by building an isolated unit test with
  a hand-constructed matrix carrying distinctive per-cell marker values,
  that a first attempt mirroring `quaidsFit()`'s pattern line-for-line
  produced badly scrambled output; the simpler direct-matrix
  reformulation was verified correct on the same marker test before
  trusting it against real data.
- [x] Added `_quaidsZeroSymDiagRestrict()`, a new sibling proc imposing
  symmetry and the existing diagonal-delta restriction simultaneously in
  one minimum-distance GLS projection. Found and fixed a genuine missing
  cross-constraint in the first working draft (which left the redundant
  price row's column entries "free"): by direct testing against a
  known-symmetric synthetic DGP, the recovered gamma matrix was
  measurably asymmetric; derived and fixed the correct constraint
  (`symDf = n1*(n1+1)/2`, not `n1*(n1-1)/2`), confirmed independently via
  a free-parameter count matching the standard AIDS homogeneity+symmetry
  result. After the fix, recovered gamma is exactly symmetric to
  floating-point precision.
- [x] Added `zOut.bRaw` (the raw, pre-recovery coefficient matrix) so
  `aCtl.b0` has a valid, correctly-shaped warm-start input to target --
  mirroring `quaidsFit()`'s own `qOut.homogB`/`aCtl.b0` pairing, a direct
  consequence of `zOut.b` no longer being in that raw internal form.
- [x] Added `zOut.n1`/`homogenous`/`symValid`/`symStat`/`symPval`/
  `symDf`/`bS`/`vS`/`seS`/`bestB`/`bestV` to `quaidsZeroOut`
  (`src/quaids.sdf`), mirroring `quaidsOut`'s own naming. Confirmed
  `zOut.b`'s shape (`1+nint+nendog+nu+2n` rows) is independent of
  `aCtl.homogenous` -- a direct regression test, not just a comment.
- [x] `printQuaidsZero()` gained a symmetry-test print block mirroring
  `printQuaids()`'s own, shown only when `zOut.symValid`.
- [x] `tests/quaids_zero_test.e` grew from 19 to 41 checks: the full
  existing battery re-verified against the bugfixed (recovered) values,
  the identical battery for the new homogeneous path, an exact-symmetry
  regression guard on the recovered gamma block, and `symDf`/`symStat`/
  `symPval` checks. Reused the existing `_quaidsZeroSyntheticDGP()`
  fixture unchanged (already genuinely symmetric by construction) --
  no new fixture needed. Re-derived (not assumed) the naive-vs-corrected
  comparison numbers after the bugfix in both modes; "corrected beats
  naive" still holds on both metrics.
- [x] Added a homogeneous-mode `quaidsZeroFit()`/`printQuaidsZero()`
  exercise to `tests/package_public_api.e` against the real installed
  package.
- [x] Ran the full local suite (19 files, no skips) after every change,
  confirming zero regressions.
- [x] Updated `docs/command-reference/quaidsZeroFit.md`/
  `printQuaidsZero.md`, `docs/METHODOLOGY_NOTES.md`'s zero-share section,
  CLAUDE.md, this roadmap, and `CHANGELOG.md` for the new capability and
  both bugs found along the way.

Follow-ups: formal strata as a concept distinct from clustering, and
design-based finite-population correction, remain the next explicitly-
flagged, unstarted items in the separate survey/design-based estimation
thread (unaffected by this milestone). No other homogeneity/symmetry
follow-up items are outstanding for `quaidsZeroFit()`.

### Milestone 31 -- Comprehensive Example Suite -- COMPLETE

Requested directly by the repo owner after noticing `examples/` had only
3 terse, sparsely-commented scripts covering 3 of the library's ~12
major feature areas. Asked for a suite that "balances simplicity and
transparency" and is "well annotated," demonstrating the full
functionality documented in `docs/USAGE_GUIDE.md`.

- [x] Planned via `EnterPlanMode`/`ExitPlanMode`, with 4 scoping
  questions confirmed via `AskUserQuestion` before writing anything:
  full coverage (~12-13 files, not a curated subset), one shared
  synthetic-data generator file (not duplicated per example), a
  numbered read-in-order sequence (renaming the 3 existing examples),
  and realistic budget-category names.
- [x] Built `examples/example_data.src` (6 procs: `quaidsExampleGoodNames`,
  `quaidsExampleData`, `quaidsExampleZeroData`, `quaidsExampleClusterData`,
  `quaidsExampleSurveyData`, `quaidsExampleCurvatureData`), each
  mathematically identical to an already-validated
  `tests/quaidsfixtures.src` fixture at the exact `(tobs, seed)`
  combination already proven to converge, reusing validated randomness
  rather than re-screening seeds from scratch.
- [x] Wrote and individually verified (via real `tgauss -b -x` runs, not
  just written and assumed correct) 13 numbered examples
  (`01_basic_estimation.e` .. `13_pubtable_reporting.e`), replacing the
  3 existing ones, covering every major feature area: basic estimation,
  dataframe input, preflight diagnostics, hypothesis tests, elasticities/
  shares/Slutzky, welfare analysis, zero-share correction, robust/
  cluster-robust SE, replicate weights, curvature imposition (`optmt`),
  survey-weighted estimation, applied workflow, and pubtable reporting.
- [x] Found and disclosed, rather than hid, a real limitation of the
  reused synthetic dataset: individual budget shares can fall outside
  `[0,1]` (adding-up still holds exactly) -- confirmed by direct testing
  that this is a deterministic structural property, not fixable by
  reducing noise alone. Documented in `example_data.src`'s header and
  referenced at each point a reader might otherwise wonder if something
  were broken.
- [x] Found and fixed a real, reproducible red herring while building
  the curvature example: `quaidsCurvatureFit()` intermittently threw
  "Undefined symbol" errors unrelated to any example code -- traced to
  a STALE installed `.lcg` catalog (missing 5 real procs despite
  `build_lcg.ps1`'s regex matching them correctly when tested directly);
  fixed by a fresh package rebuild/reinstall.
- [x] Found a genuine, confirmed (not assumed) dataset-choice issue for
  curvature imposition: the general-purpose dataset is numerically
  unreliable for AIDS curvature imposition (deterministic `NaN`/`Inf`
  failures inside `optmt`'s search) and chaining a failing AIDS call
  before a QUAIDS one made the QUAIDS call fail unpredictably too (an
  `optmt` state-leakage effect across calls, not further diagnosed).
  Fixed by adding `quaidsExampleCurvatureData()` (mirroring the already-
  validated `_quaidsCurvatureSyntheticDGP()` fixture) for the AIDS
  section and reordering the example so QUAIDS (reliable on the general
  dataset) runs before AIDS (on the specialized one).
- [x] Added `examples/README.md` (reading-order index, run instructions,
  optional-package requirements) and updated `README.md`,
  `docs/USAGE_GUIDE.md`, `scripts/verify_release_artifact.ps1` (its
  required-entry check, functionally load-bearing, not just docs), and
  `.gitignore` for the new generated pubtable-export artifact.
- [x] Re-ran `tests/run_source_tests.ps1` (18 files) and the full
  `run_release_verification.ps1 -BuildArtifact -ForceArtifact
  -InstallArtifact` pipeline after every change, confirming zero
  regressions and that the renamed required release-artifact entry
  resolves correctly.

No follow-ups: this milestone's scope (a full-coverage example suite)
is complete as defined; future new public procs should get their own
new numbered example following the same pattern.

## Definition of Done for a Gold Standard Release

- [x] `quaids()` (and formula-based `quaidsFull()`) return structured output with
  no forced console printing.
- [x] LA-AIDS, iterated AIDS, and QUAIDS are each documented, tested, and
  independently callable model choices. **Reconciled against a stale
  aspiration**: this line originally said "with and without IV," but
  `instr` has been a required argument since Milestone 2/3 by deliberate,
  documented, tested design (log total expenditure is always treated as
  endogenous — see the Usage Guide's "Instrumental Variables Are Always
  Required" section) — there is no exogenous-total-expenditure mode to be
  "with and without" of. Corrected the aspiration to match the shipped,
  tested design rather than leave an unsatisfiable checkbox.
- [x] Homogeneity, symmetry, and overidentification are each tested.
  **Reconciled against a stale aspiration**: only homogeneity
  (`quaidsHomogeneityTest`) and joint homogeneity+symmetry
  (`quaidsJointTest`) are standalone, separately-callable procs — this was
  a deliberate Milestone 4 scoping decision (a "symmetry-only, given
  adding-up" test on a fully unconstrained fit is not a separately useful
  restriction; symmetry-given-homogeneity and overidentification are
  automatically computed and reported as part of `quaidsFit()` itself,
  `qOut.symStat`/`qOut.symPval` and `qOut.overidValid`/`qOut.overidGamma`/
  `qOut.overidFstat`/`qOut.overidPvf`, not separate procs to call). All
  four (homogeneity, joint, symmetry-given-homogeneity, overidentification)
  are validated for size and/or power in
  `tests/quaids_hypothesis_tests_test.e`. Corrected the aspiration from
  "standalone... procs" (literally false for two of the three) to
  "tested" (true for all). A fifth standalone test, `quaidsQuadraticTest`
  (Milestone 17), additionally checks whether QUAIDS's quadratic term is
  needed at all over plain AIDS.
- [x] Elasticities are computable at arbitrary evaluation points with
  delta-method standard errors. Predicted budget shares themselves (not
  just elasticities) are also directly computable at an arbitrary point,
  with a full delta-method covariance (`quaidsSharesFit`, Milestone 16).
- [x] Slutzky negativity diagnostics ship by default; curvature imposition
  is implemented for both AIDS (`quaidsCurvatureFit`, Milestone 10) and
  QUAIDS (Milestone 13), at the sample mean, standard-error caveats
  documented for both, and a bootstrap alternative to the delta-method SE
  is available (`quaidsCurvatureBootstrapFit`, Milestone 15) that does not
  share its boundary-inference weakness, with percentile confidence
  intervals available too (`quaidsCurvatureBootstrapCI`, Milestone 18).
  Milestone 18 also fixed a real, silent bug (present since Milestone
  10/15) that had scrambled `cOut.se`/`bootOut.seBoot`'s individual cell
  positions relative to `cOut.b`/`bootOut.b`.
- [x] `pubtable_quaids.src` provides LaTeX/Markdown/CSV export.
- [x] Zero budget shares (corner solutions) are correctable via a
  Shonkwiler-Yen two-step procedure (`quaidsZeroFit`, Milestone 19),
  reformulated to preserve the shared-design-matrix Kronecker-product
  identity every other estimation stage relies on, with homogeneity and
  symmetry imposable on top of the correction (Milestone 30) via a
  combined minimum-distance restriction and the same `n1=n-aCtl.homogenous`
  reparametrization `quaidsFit()` itself uses. **Deliberately scoped**,
  not silently incomplete: a simplified delta-method standard error, and
  adding-up does not hold exactly for the corrected coefficients (a real
  property of the method itself).
- [x] Robust and cluster-robust standard errors (`quaidsRobustFit`,
  Milestone 20) generalize the pooled, homoskedastic sandwich every other
  covariance in this library uses, unified through one `clusterId`
  argument, with a cluster-aware bootstrap alternative
  (`quaidsRobustBootstrapFit`). **Deliberately scoped**: a simplified
  bread makes the closed-form SE dramatically more conservative than
  `qOut`'s own classical SE (an empirically-confirmed, expected property,
  not a bug); does not propagate automatically into `qOut.symcV` or into
  elasticities/shares/welfare's own delta-method SEs -- Milestone 22
  (below) adds an explicit, opt-in path for that propagation.
- [x] A one-call applied workflow (`quaidsWorkflowFit`/
  `quaidsWorkflowScenarioFit`, Milestone 21) bundles the fit, mean-point
  shares/elasticities, robust/cluster-robust SE, model-choice/restriction
  summaries, and an optional welfare scenario into one silent,
  struct-returning call, with a `pubtable` export adapter
  (`ptTablesFromQuaidsWorkflow`).
- [x] Robust/cluster-robust covariance can be expanded into `qOut.bestB`'s
  full coefficient basis (`quaidsRobustCovariance`/
  `quaidsRobustBootstrapCovariance`, Milestone 22) for use by
  `quaidsSharesFit`/`quaidsElasFit`/`quaidsWelfareFit`, and
  `quaidsWorkflowFit`/`quaidsWorkflowScenarioFit` propagate it
  automatically into their own mean-point/welfare standard errors.
- [x] A preflight diagnostic layer (`quaidsPreflight`/
  `printQuaidsPreflight`, Milestone 23) checks dimensions, finite values,
  share adding-up, zero/negative shares, variation, first-stage IV
  strength, design invertibility, cluster counts, and convergence risk
  before estimation; `quaidsWorkflowFit` echoes a compact, non-gating
  summary of it (Milestone 24).
- [x] An opt-in sampling-weighted workflow evaluation point
  (`quaidsSurveyWorkflowFit`, Milestone 25) recomputes mean-point shares/
  elasticities at a weighted representative point.
- [x] Genuine sampling-weighted estimation: `quaidsFit()`'s own optional
  `weight` argument (Milestone 26) is a real weighted point estimate
  (standard survey-WLS `sqrt(weight)`-scaled cross-products), with a
  matching weighted/clustered sandwich SE via `quaidsRobustFit`/
  `quaidsRobustBootstrapFit`, and `quaidsSurveyWorkflowFit` now fits this
  weighted estimator too, not just the evaluation point.
- [x] Replicate-weight (jackknife/BRR-style) standard errors
  (`quaidsReplicateWeightFit`, Milestone 27) from a caller-supplied set of
  pre-computed replicate weight columns and scale factor. **Deliberately
  scoped**: formal strata as a concept distinct from clustering, and
  design-based finite-population correction, are explicitly left for a
  follow-up milestone.
- [x] Package builds, installs, and passes an installed-package public API
  test, matching the `qardl`/`dccelib` release process.
- [ ] Before any tag or public release, rerun the installed-package gate
  against a real installed copy (`scripts/run_release_verification.ps1
  -InstallArtifact` or equivalent), not just source-tree CI. Push CI
  intentionally runs `tests/run_source_tests.ps1 -SkipBootstrap` and does
  not exercise `library quaids;` or the generated `.lcg` catalog.
- [x] Full doc set (`README`, command reference, usage guide, methodology
  notes, feature support matrix, `CLAUDE.md`) exists and is synchronized with
  the code.

> **Superseded (0.6.1):** this robust-vs-classical gap was not a property of the simplified bread. It was a bug: `gg = X'X/nobs` and `Meat/nobs` made `rOut.v` = nobs*Var(b), so robust SE were about sqrt(nobs) too large. See CHANGELOG 0.6.1.

## Release Status

The original ten-milestone gold-standard roadmap is complete, and
Milestones 11-31 extend it beyond the original scope, as of 2026-09-03
(package version `0.24.0`). Commits are now being made (and pushed to
`origin/master`) at milestone breakpoints, per the repo owner's request —
see the repo's commit history rather than treating "not yet committed" as
current status (that language in earlier milestone write-ups reflected
the state at the time, before an automated commit/push process was
discovered to already be capturing this work, and before the repo owner
asked for explicit commits at breakpoints going forward). One
substantive, honestly-documented gap remains, explicitly scoped rather
than silently absent: QUAIDS's lack of an independent published/
cross-implementation validation reference (Milestone 9,
`docs/FEATURE_SUPPORT_MATRIX.md`) — not a blocker with tools currently
available, since no comparably-established QUAIDS reference
implementation exists. Welfare measures (Milestone 11) needed no such
scoping gap — the closed-form formula is unified across all three model
choices. QUAIDS curvature imposition (Milestone 10's original gap) was
closed at Milestone 13, though its own validation is a real, documented,
weaker tier of evidence than AIDS's (convergence/NSD/shape, not
true-gamma recovery — no curvature-consistent QUAIDS synthetic fixture
with plausible economic values was found despite a broad screen). Push-
triggered CI now runs the source-tree test suite on a self-hosted runner
(Milestone 14), and the curvature imposition's own delta-method standard-
error weakness now has a bootstrap alternative (Milestone 15). Predicted
budget shares at an arbitrary point are now directly computable
(Milestone 16), the first item of a broader full-workflow outline being
worked through in order with the repo owner. Whether QUAIDS's quadratic
term is actually needed over plain AIDS is now a formal, testable
question (`quaidsQuadraticTest`, Milestone 17), the second item of that
outline. Percentile bootstrap confidence intervals are now available for
curvature-constrained coefficients (`quaidsCurvatureBootstrapCI`,
Milestone 18), the third item of that outline -- building it also found
and fixed a real, silent cell-position bug in `cOut.se`/`bootOut.seBoot`
present since Milestone 10/15. Zero budget shares (corner solutions) are
now correctable via a Shonkwiler-Yen two-step procedure (`quaidsZeroFit`,
Milestone 19), the fourth and largest item of that outline -- required a
real reformulation of the textbook method (dividing by the first-stage
probit's fitted probability rather than rescaling every regressor) to
preserve the shared-design-matrix Kronecker-product identity every other
estimation stage relies on; deliberately unconstrained-only in this first
pass, with homogeneity/symmetry imposition on the corrected model left
for a follow-up. Robust and cluster-robust standard errors are now
available (`quaidsRobustFit`/`quaidsRobustBootstrapFit`, Milestone 20),
the fifth and final item of that outline -- genuinely new math
generalizing every other covariance in this library's pooled,
homoskedastic sandwich to a per-observation or per-cluster score
aggregation, unified through one `clusterId` argument; a cluster-aware
bootstrap shipped in the same pass rather than a later follow-up.
Building it found that the closed-form sandwich's simplified bread makes
its SE dramatically more conservative than `qOut`'s own classical SE, an
empirically-confirmed, expected property, not a bug. **This completes the
originally-outlined five-item full-demand-system-workflow.**

> **Superseded (0.6.1):** this robust-vs-classical gap was not a property of the simplified bread. It was a bug: `gg = X'X/nobs` and `Meat/nobs` made `rOut.v` = nobs*Var(b), so robust SE were about sqrt(nobs) too large. See CHANGELOG 0.6.1.

With that outline complete, Milestones 21-25 opened a second phase --
applied workflow support -- handed off between sessions and consolidated
into this single `0.20.0` release rather than five separate version
bumps (a process gap during the handoff, resolved retroactively rather
than rewriting already-pushed history). `quaidsWorkflowFit()`/
`quaidsWorkflowScenarioFit()` (Milestone 21) bundle the fit and its most
common post-estimation outputs into one call; `quaidsRobustCovariance()`/
`quaidsRobustBootstrapCovariance()` (Milestone 22) close Milestone 20's
own "does not propagate automatically" gap by expanding robust/cluster
covariance into the full coefficient basis on request; `quaidsPreflight()`
(Milestone 23), echoed compactly in the workflow output (Milestone 24),
adds a non-gating pre-estimation diagnostic layer; and
`quaidsSurveyWorkflowFit()` (Milestone 25) adds an opt-in sampling-
weighted evaluation point, explicitly scoped short of full survey-design
estimation. Building Milestones 21-25 also surfaced and fixed real
correctness issues in already-shipped code -- `aCtl.b0` starting-value
handling in `quaidsFit()`/`quaidsZeroFit()`, IV/homogeneity-stage
degrees-of-freedom, missing fail-fast validation in `quaidsRobustFit()`/
`quaidsRobustBootstrapFit()`/`quaidsCurvatureFit()`, and a shared
finite-difference-direction bug across `quaidsSharesFit()`/
`quaidsElasFit()`/`quaidsWelfareFit()` -- with a new
`tests/guard_error_cases/` suite added specifically to exercise the new
guards directly.

Milestone 26 then closed the biggest piece of the remaining survey-design
gap: `quaidsFit()` gained a genuine optional sampling `weight` argument
(standard survey-WLS `sqrt(weight)`-scaled cross-products, byte-identical
when omitted or uniform), with `quaidsRobustFit()`/
`quaidsRobustBootstrapFit()` gaining a matching weighted/clustered
sandwich SE under a deliberately different convention (plain-weight
score contribution, Horvitz-Thompson pweight-robust style) -- the
biggest departure yet from this project's "new sibling proc, don't touch
shipped code" convention, since weighting genuinely touches the whole
estimation core rather than one separable phase. `quaidsSurveyWorkflowFit()`
(Milestone 25) now fits this weighted estimator too, not just the
evaluation point -- a deliberate, documented behavior change from its
original release. Formal strata as a concept distinct from clustering,
replicate weights (BRR/jackknife), and design-based finite-population
correction remain the next explicitly-flagged, unstarted items.

Milestone 27 closed the replicate-weight piece: `quaidsReplicateWeightFit()`
(new file `src/quaidsreplicate.src`) implements the general linearized
replication-variance formula underlying jackknife (JK1/JKn), BRR, and
Fay's BRR alike, from a caller-supplied `TxR` matrix of pre-computed
replicate weight columns and scale factor -- reusing Milestone 26's
`quaidsFit()` `weight` argument completely unchanged, a genuine new
sibling proc rather than another touch to shipped estimation code.
Building it found and guarded against a third real, non-trappable
GAUSS crash mode in this project's history (`error G0058`, from a
replicate weight concentrated on too few effectively-weighted rows) via
a pre-call effective-sample-size check, the same defensive pattern
already used for `eighv()`/`glm()`. Formal strata as a concept distinct
from clustering, and design-based finite-population correction, remain
the next explicitly-flagged, unstarted items.

Milestone 28, requested directly by the repo owner rather than from the
roadmap outline, converted nine already-shipped public procs' optional
arguments from GAUSS's `...`/dynargs idiom or a required-positional
`0`-sentinel convention to genuine `param=default` keyword arguments,
confirming several real GAUSS language constraints empirically along the
way (most notably that keyword-defaulted parameters and dynargs cannot
coexist in the same proc). Four procs required a real parameter reorder
(`quaidsRobustBootstrapFit`, `quaidsWorkflowScenarioFit`,
`quaidsSurveyWorkflowFit`, `quaidsReplicateWeightFit`) since GAUSS
requires required parameters to precede defaulted ones -- a deliberate,
explicitly-authorized breaking change to those four signatures, not an
additive release, since the package has not yet been publicly released.
No estimation math changed.

Milestone 29, also requested directly by the repo owner, reviewed every
procedure for GAUSS's caller-side struct auto-declaration (`proc
(struct T) = name(...);`, no variable name in the return slot). Found
the proc-declaration side already fully compliant since Milestone 5 --
the real work was a script-verified cleanup of 352 now-redundant
`struct T var;` pre-declarations across `tests/`/`examples/`/docs, plus
one real, previously-undetected bug found and fixed along the way in
already-shipped `pubtable_quaids.src` code (`ptFromQuaidsElas()` broke
caller-side inference by `retp()`-ing an external package's proc call
with no intermediate local variable). No estimation math changed, no
version bump (pure ergonomics cleanup plus an adapter-file bugfix).

Milestone 30 returned to the original roadmap outline's own last-flagged
item: `quaidsZeroFit()` (Milestone 19) is no longer unconstrained-only.
`aCtl.homogenous=1` now imposes homogeneity (via the same
`n1=n-aCtl.homogenous` reparametrization `quaidsFit()` itself uses) and
symmetry (via a new combined symmetry+diagonal-delta minimum-distance
restriction) on the Shonkwiler-Yen-corrected model. Planned via
`EnterPlanMode`/`ExitPlanMode` given the size of the change. Building it
found and fixed two more real bugs: a previously-undetected relative-
vs-absolute-price basis error in the already-shipped unconstrained mode
(fixed in both modes, confirmed with the repo owner as an in-scope,
value-changing behavior change), and a genuine missing cross-constraint
in this milestone's own first symmetry-restriction draft (gamma's
redundant-row column entries are not actually free under symmetry --
caught only by direct empirical testing against a known-symmetric
synthetic DGP, not algebra alone). `quaidsZeroFit()`'s own test suite
grew from 19 to 41 checks.

Milestone 31, requested directly by the repo owner after noticing
`examples/` had grown stale (3 terse scripts covering 3 of ~12 major
feature areas), replaced it with a numbered, 13-file, read-in-order
suite covering every major feature area, sharing one well-commented
synthetic-data generator (`examples/example_data.src`). Every example
was individually run and verified, not just written -- this surfaced a
real, disclosed (not hidden) limitation of the reused synthetic dataset
(individual shares can fall outside `[0,1]`, though adding-up always
holds exactly), a stale-installed-`.lcg`-catalog red herring while
debugging the curvature example, and a genuine, confirmed dataset-choice
finding for curvature imposition (the general-purpose dataset is
numerically unreliable for AIDS curvature specifically; fixed with a new
specialized fixture matching the already-validated one in
`tests/quaidsfixtures.src`). No estimation math changed, no version
bump (pure examples/documentation work, matching Milestone 8's
precedent).

## TVP-AIDS initiative (complete)

Requested by the repo owner: extend this library to support genuine
time-varying-parameter (TVP) AIDS -- coefficients evolving over time via
a state-space/Kalman-filter treatment, explicitly distinct from ordinary
fixed-coefficient AIDS's already-existing observation-specific
elasticities. A full research/design report (repo architecture, an
econometric literature review centered on Leybourne 1993, Mazzocchi
2003, and Barnett & Kalonda-Kanyama 2012, and a GAUSS implementation
strategy) was produced and approved before any code was written, per the
repo owner's explicit instruction. See CLAUDE.md's own "TVP-AIDS
initiative" section for the full account, including the major finding
that GAUSS already ships a purpose-built TVP-native state-space package
(`sslib`) that the planned `quaidsTVPFit()` will build on rather than
hand-rolling a Kalman filter, missing only a period-varying smoother.

- [x] **Stage 0**: `quaidsTrendFit()`/`printQuaidsTrend()`
  (`src/quaidstrend.src`) -- a cheap, one-shot LA-AIDS-based screening
  diagnostic for linear coefficient drift, ahead of the much larger
  Kalman-filter effort. Verified, not just asserted, that adding-up and
  homogeneity hold exactly on both the level and trend-slope coefficient
  blocks with no separate restriction-imposition step -- a direct
  consequence of the shared-design-matrix GLS mechanism every AIDS
  estimate here already uses. New struct `quaidsTrendOut`; new fixture
  `_quaidsTrendSyntheticDGP()`; 21-check test file plus one guard-error
  case. Version bump to `0.2.0` (new required public API surface).
- [x] **Stage 1**: reduced state-vector plumbing (`src/quaidstvp.src`,
  private helpers only, no public API yet) -- relative-price homogeneity,
  unique-`γ` symmetry (a hard shared-parameter constraint in `Z_t`, not a
  post-hoc projection), Stone price index (a real, disclosed course
  correction from the design report's original full-translog-index
  recommendation -- that index's own bilinear-in-the-state term breaks a
  standard Kalman filter's linear-Gaussian measurement equation once
  alpha/gamma/beta are all genuinely time-varying; approved by the repo
  owner). No Kalman filter/MLE yet (Stage 2). Original completion
  criterion ("`Q=0` forced exactly reproduces `quaidsFit()`'s `qOut.bestB`")
  turned out not to apply: a noiseless synthetic-recovery test confirmed
  the state construction is exactly correct (diff ~6.9e-17), and the
  same test proved the real, non-vacuous ~0.17-0.28 gap against
  `quaidsFit()`'s real-data `bestB` is an expected divergence between two
  different, both legitimate, ways of imposing symmetry (hard-constrained
  OLS vs. GLS-projected minimum distance), not a bug -- so the actual
  completion criterion became "noiseless recovery exact + real-data
  result in the same broad neighborhood," not exact `bestB` equality.
  Two real bugs found and fixed (a Stone-index formula bug from copying
  `quaidsFit()`'s own relative-price-basis formula verbatim into a
  proc whose contract takes absolute prices; `gamma` is a GAUSS reserved
  word) plus one real test-fixture bug (a `vech()`-ordering mismatch
  against the library's own row-major upper-triangular gamma-index
  convention). New fixture `_quaidsTVPStaticSyntheticDGP()`
  (`tests/quaidsfixtures.src`); 56-check `tests/quaidstvp_test.e`, wired
  into `run_source_tests.ps1`'s default list. No version bump (no public
  API surface yet). See CLAUDE.md's own "Stage 1" write-up for the full
  account.
- [x] **Stage 2**: wire `sslib`'s `kalmanFilterTVP`/`kalmanFilterDiffuseTVP`
  with fixed `Q`/`H` -- new file `src/quaidstvpkalman.src`
  (`_quaidsTVPBuildModel()`/`_quaidsTVPKalmanFit()`/
  `_quaidsTVPReplicateConstant()`), deliberately SEPARATE from
  `quaidstvp.src` (Stage 1): putting Stage 2 in the same file was tried
  first and broke Stage 1's own sslib-free compilation (`quaidstvp_test.e`
  failed with "Undefined structure 'tvpModel'"), reverted before
  committing, in favor of the same per-file optional-adapter split
  `quaidscurvature.src`/`pubtable_quaids.src` already use for
  optmt/pubtable. Random-walk state transition (`T=I`, `c=0`, `R=I`);
  diffuse initialization (`kalmanFilterDiffuseTVP` + sslib's own
  `init_diffTVP`) is the intended default, not just a convenience, since
  a pure random walk has no stationary distribution for a proper prior to
  fall back on. Validated against a real `tgauss` run: diffuse filter with
  `Q`/`H` forced to ~0 recovers Stage 1's own noiseless synthetic true
  state to floating-point precision (~8e-17), independently confirming
  the filter wiring without re-deriving Stage 1's own OLS check. New test
  `tests/quaidstvp_kalman_test.e` (8 checks) + two guard cases
  (`tvp_bad_Q_shape.e`/`tvp_bad_H_shape.e`), gated behind a new
  `-SkipTVPKalman` flag in `run_source_tests.ps1` (CI passes it: `sslib`
  is not a package.json dependency and was found missing from this
  machine's own `C:\gauss26\pkgs` once already this initiative, so its
  presence is not yet a safe CI assumption). `sslib` deliberately stays
  out of `package.json`'s `deps`, and `quaidstvpkalman.src` out of `src`,
  for the same "don't force an optional adapter's dependency on the whole
  package" reasoning already applied to optmt/pubtable. No version bump
  (no public API -- every new proc is private). Committed as `086c97a`
  and pushed to `origin/master`.
- [x] **Stage 3**: hyperparameter MLE via `sslib`'s `ssFitTVP`/`cmlmt` --
  new file `src/quaidstvpmle.src` (`_quaidsTVPQUpdate()`/
  `_quaidsTVPMLEFit()`), depending directly on Stage 2's own
  `_quaidsTVPBuildModel()`/`_quaidsTVPReplicateConstant()` (unlike Stage
  2's own deliberately Stage-1-decoupled design). Scope decided with
  repo-owner sign-off before any code was written: Q ONLY is estimated
  (H stays caller-fixed, same as Stage 2) and Q is DIAGONAL (not a full
  covariance) -- both to sidestep the classic state-space Q/H
  variance-identification problem `sslib`'s own `test/sstvpfit.inc`
  documents (joint Q/H MLE never converged on even a univariate
  local-level model). Positivity via `sslib`'s own `positive_vars`
  squaring transform, not a hand-rolled log-variance parameterization.
  Real API gotcha found and fixed: `ssFitTVP()`'s `y` is `nobs x
  k_endog` and transposes internally, the OPPOSITE of
  `_quaidsTVPKalmanFit()`'s `k_endog x nobs` -- now a durable CLAUDE.md
  gotcha. New fixture `_quaidsTVPDynamicSyntheticDGP()` (genuine
  random-walk state, known Q/H) in `tests/quaidsfixtures.src`; new test
  `tests/quaidstvp_mle_test.e` (7 checks -- convergence, positivity/
  no-blowup sanity, MEAN-of-Q recovery (empirically found: individual
  per-state Q elements are only loosely identified even at `tobs=500`,
  the aggregate mean much better so -- test tolerance reflects this
  honestly rather than weakening to pass), an EXACT internal-consistency
  check against Stage 2's own `_quaidsTVPKalmanFit()` at the fitted Q,
  and a loose final-state plausibility check) plus four new guard cases
  (`tvp_mle_bad_q0_shape.e`/`tvp_mle_nonpositive_q0.e`/
  `tvp_mle_bad_H_shape.e`/`tvp_mle_bad_y_shape.e`), reusing Stage 2's
  existing `-SkipTVPKalman` flag rather than a new one. No version bump
  (no public API -- every new proc is private). Also fixed, mid-session:
  the shared `C:\gauss26\pkgs\sslib` install had drifted past this
  repo's documented `9132c35` pin (an upstream `init_diffTVP` signature
  change landed in the installed copy independent of any local change),
  breaking Stage 2's own test -- coordinated with a concurrent session
  via `ListAgents`/`SendMessage` rather than guessing, fixed with a
  one-line call-site update in `src/quaidstvpkalman.src`. Committed as
  `a36c7a6` and pushed to `origin/master`; CI confirmed `success`.
- [x] **Stage 4**: the fixed-interval (Rauch-Tung-Striebel) smoother, via
  `sslib`'s `ssKalmanSmoothTVP()` -- new file `src/quaidstvpsmooth.src`
  (`_quaidsTVPSmoothFit()`), turning Stage 2's/Stage 3's filtered
  (real-time-causal) state path into a full-sample smoothed one. Unlike
  Stage 3, has NO real proc-level dependency on either prior stage's own
  procs -- only on `struct tvpModel`/`struct kalmanResult` (sslib) -- so a
  caller feeds it whichever (tvpm, rslt) pair it has: Stage 2's own
  `tvpm`/`_quaidsTVPKalmanFit()` result directly, or Stage 3's
  `sOut.tvpFinal`/`sOut.kfResults` (NOT the pre-fit `tvpm` passed into
  `_quaidsTVPMLEFit()`, which still holds the STARTING Q). Deliberately
  does not accept a raw data matrix in place of `rslt` the way
  `ssKalmanSmoothTVP()` itself optionally does -- that branch re-filters
  via the ORDINARY (non-diffuse) filter using `tvpm.a_0`/`tvpm.p_0`, which
  are meaningless zeros defaults under this codebase's diffuse-only design
  (see Stage 2's own header) -- so it's narrowed to the kalmanResult-only
  form, which every actual caller already has anyway.
  - Read `sslib`'s own `ssKalmanSmoothTVP()` source directly
    (`C:\gauss26\pkgs\sslib\src\sstvp.src`) before writing any code, per
    the repo owner's explicit instruction, rather than assuming its
    contract by analogy from Stage 2/3's own conventions -- confirmed its
    exact signature (`{ a_TS, p_TS } = ssKalmanSmoothTVP(tvpm, rsltOrY)`)
    and both accepted second-argument forms directly from source.
  - **Real, empirically-confirmed finding, not assumed**: the RTS
    "smoothed variance <= filtered variance" tightening property, while
    holding everywhere in the ordinary (already-de-diffused) regime, can
    genuinely FAIL by a small amount during the exact-diffuse
    initialization burn-in (confirmed: one violation, ~0.01 absolute, one
    state element, at period 3 of a `k_states=7`/`n1=2` model needing
    `ceil(7/2)=4` periods to fully de-diffuse) -- because
    `ssKalmanSmoothTVP()` runs the ORDINARY RTS backward recursion
    throughout (per its own doc comment: "unchanged from
    `ssKalmanSmooth`"), not a specialized diffuse-smoother algorithm (e.g.
    de Jong's) a still-diffuse filtered covariance would technically call
    for. A property of `sslib`'s own implementation, not a bug in this
    wrapper -- confirmed by locating the exact violating period AND by an
    independent exact-match check (below) against `sslib`'s own
    established time-invariant smoother fed the identical input.
    `tests/quaidstvp_smooth_test.e`'s own tightening-property check is
    therefore scoped to `period >= ceil(k_states/n1)` (documented
    reasoning inline), not weakened silently.
  - New test `tests/quaidstvp_smooth_test.e` (8 checks: dimensions; the
    exact final-period state/covariance invariant the backward recursion
    guarantees structurally; the RTS tightening property outside the
    diffuse burn-in, per the finding above; an EXACT internal-consistency
    check against `sslib`'s own already-established time-invariant
    `ssKalmanSmooth()` -- built from page 1 of `_quaidsTVPBuildModel()`'s
    always-constant array fields, fed the SAME `kalmanResult` so the check
    isolates the backward-recursion logic alone, independent of the
    filter -- matching to floating-point precision at every period; and a
    loose plausibility check that the smoothed path's mean absolute error
    against the DGP's true state is no worse than the filtered path's
    own) plus two new guard cases (`tvp_smooth_bad_state_rows.e`/
    `tvp_smooth_bad_state_cols.e`, a mismatched tvpm/kalmanResult pair),
    reusing Stage 2's existing `-SkipTVPKalman` flag rather than a new
    one. No version bump (no public API -- the new proc is private).
  - **Secondary finding, fixed locally, flagged as a broader latent
    issue**: GAUSS's `print` statement, given a SINGLE bare expression
    that is a `string`-typed (type 6, e.g. from `ftocv()`/`$+`
    concatenation) value with no leading string literal in the same
    `print` statement, misformats it as raw numeric garbage (e.g.
    `+DEN`/`1.7771282e+93`) instead of the string's text -- confirmed
    directly and narrowly (a bare `print stringVar;` or
    `print ftocv(x,w,d) $+ "suffix";` both reproduce it; prefixing with a
    literal, even `""`, e.g. `print "" $+ ftocv(...) $+ "suffix";`, fixes
    it). This affects the "N CHECKS FAILED" branch of the shared
    PASS/FAIL-summary idiom used across most `tests/quaids*_test.e` files
    (`print ftocv(nfail, 1, 0) $+ " CHECKS FAILED";`, no leading literal)
    -- latent because no committed test has actually failed in practice,
    so this branch has never rendered. Confirmed NOT a false-negative risk
    for `run_source_tests.ps1` itself: its own pass/fail detection keys
    off the ABSENCE of `"ALL \d+ CHECKS PASSED"` (plus a separate
    `hasGaussError`/`hasFailSummary` OR), so a garbled failure count still
    correctly marks the test failed -- this is a cosmetic/diagnostic-
    readability bug only, not a harness-reliability one. Fixed in this
    stage's own new test file; NOT swept across the other ~30 existing
    test files (out of this stage's scope) -- worth a repo-wide pass if
    it ever actually bites during real debugging.
- [x] **Stage 5**: elasticities at a chosen period's (filtered or
  smoothed) state, reusing `src/quaidselas.src`'s existing `_quaidsElas()`
  rather than hand-rolling new elasticity math -- new proc
  `_quaidsTVPStateToFullB()` added to `src/quaidstvp.src`, new private
  file `src/quaidstvpelas.src` (`_quaidsTVPElasFit()`). NO `sslib`
  dependency at all (unlike Stages 2-4) -- a state is accepted as a plain
  `k_states x 1` vector, not any `sslib` struct, so "filtered vs.
  smoothed" is entirely the caller's own choice of which column of Stage
  2/3's `rslt.filtered_state` or Stage 4's `a_TS` to pass in. Both new
  procs stay `_`-prefixed/private, matching Stages 1-4's own disposition
  (Stage 6 is what actually publishes a public `quaidsTVPElasFit()`
  wrapper, docs, printer, example).
  - `_quaidsTVPStateToFullB()` closes the two gaps
    `_quaidsTVPStateToB()`'s own header (Stage 1) already flagged as
    deliberately deferred: (1) equation n's own adding-up-implied
    coefficients (never separately estimated in this reduced-state design
    -- `alpha_n = 1 - sum(alpha_1..n1)`, `beta_n = -sum(beta_1..n1)`) and
    (2) converting the state's RELATIVE-price gamma sub-block to
    ABSOLUTE-price gammas, via homogeneity's own row-sum-zero identity
    applied per row (INCLUDING row n itself, recovered via symmetry from
    column n: `gamma_abs[n,j] = gamma_abs[j,n]`, then
    `gamma_abs[n,n] = -sum_j gamma_abs[n,j]`). Adding-up on gamma (column
    sums zero) is deliberately NOT separately imposed -- it falls out
    automatically once symmetry+homogeneity both hold
    (`sum_i gamma_ij = sum_i gamma_ji = 0` by homogeneity on row `j`), and
    `tests/quaidstvp_elas_test.e` checks this identity directly on the
    recovered output rather than just trusting the derivation.
  - `src/quaids.src`'s own "RECOVERS ABSOLUTE PRICE EFFECTS FROM
    RELATIVE" block was read directly and consulted for the underlying
    math (per the repo owner's explicit instruction: check it, don't edit
    it), but `_quaidsTVPStateToFullB()` is fresh, much simpler direct
    formulas rather than a port of that block's general-case
    reshape/Kronecker machinery -- that machinery also handles
    `quaidsFit()`'s own separate `ng`/nonlinear-`u`-block dimensions,
    which this reduced TVP state doesn't have at all.
  - `_quaidsTVPElasFit()` hardcodes `intcpt = 1` (Stage 1's own `nint=0`
    scope decision -- no extra intercept shifters in this design) and
    guards `aCtl.linear == 1` explicitly (the recovered `b` has no lambda
    row for `_quaidsElas()` to read if `aCtl.linear` is left at
    `quaidsControlCreate()`'s own default of 0 -- without the guard this
    would silently read a wrong/out-of-bounds row instead of erroring
    clearly). Point elasticities only, deliberately -- no delta-method
    SEs (unlike `quaidsElasFit()`), matching the plan's own choice of
    `_quaidsElas()` (not `quaidsElasFit()`) as the sibling to reuse.
    Propagating the reduced state's own filtered/smoothed covariance
    through `_quaidsTVPStateToFullB()`'s recovery step is real, tractable
    future work (that recovery is itself linear in the state) -- not
    attempted this stage.
  - New test `tests/quaidstvp_elas_test.e` (13 checks, no `library`
    statement -- genuinely no `sslib` dependency, so NOT gated behind
    `-SkipTVPKalman` unlike Stages 2-4's own tests): builds a full n x n
    TRUE absolute-price gamma matrix directly (symmetric, exact
    zero-row-sum by double-centering a random symmetric matrix -- an
    INDEPENDENT construction, not `_quaidsTVPStateToFullB()`'s own
    recovery formula) plus true full alpha/beta vectors (equation n's own
    values set by hand via the adding-up identities, not by calling any
    library proc), derives the n1-equation reduced system used to
    generate noiseless data as a trivial submatrix/subvector extraction
    from those true full values, recovers `stateHat` via plain pooled OLS
    (same pattern as Stage 1's own test), and checks the recovered
    `bFull` matches the independently-built true full system to
    floating-point precision -- a real correctness claim about the
    recovery logic, not a tautology. Plus a regression guard confirming
    homogeneity/symmetry/adding-up all hold exactly on the recovered
    output, and an exact internal-consistency check
    (`_quaidsTVPElasFit()`'s own output vs. a direct `_quaidsElas()` call
    fed the same recovered `bFull`) -- CLAUDE.md's "two independent
    checks" requirement for new estimation logic. Three new guard cases
    (`tvp_elas_bad_linear.e`/`tvp_elas_bad_state_length.e`/
    `tvp_elas_bad_prices_length.e`), also not gated behind
    `-SkipTVPKalman`. `src/quaidstvpelas.src` added to
    `verify_package_manifest.ps1`'s `intentionallyUnlisted` allowlist. No
    version bump (no public API surface -- every new proc is private,
    `_`-prefixed).
  - **Real language-gotcha found and now in CLAUDE.md**: `mSym` (any
    case) as an assignment TARGET is a reserved identifier in GAUSS 26 --
    `mSym = (a + a')/2;` fails with a generic `error G0008 : Syntax error
    '= (a + a')/2'` (pointing at the RHS, not naming the reserved
    identifier) plus a cascading spurious error on the following line.
    Found while writing this stage's own test fixture (`mSym` was the
    first natural name for a symmetric-matrix intermediate); bisected by
    varying only the assignment-target name in an isolated `tgauss` repro
    before assuming the expression syntax itself was at fault. Renamed to
    `symMat` in the committed test.
  - `run_source_tests.ps1 -SkipBootstrap`, WITHOUT `-SkipTVPKalman` (the
    full local gate, no TVP flags skipped at all) run clean with Stage
    5's new test and three new guard cases included -- this also
    re-verified Stages 2-4's own `sslib`-dependent tests still pass
    against the currently-installed `sslib` copy.
  - Committed as `c58c511` and pushed to `origin/master`; the self-hosted
    push-triggered CI run completed `success` (confirmed via
    `gh run list`, run id `34841421508`).
- [x] **Stage 6**: the final stage -- publishes real public API, docs, an
  example, the `sslib` package dependency, and a version bump, closing
  out the initiative. A repo-owner design plan was written and approved
  (plan-mode review) before any code was written, settling two explicit
  decisions up front: the public surface stays MINIMAL (one consolidated
  `quaidsTVPFit()`, not every stage exposed separately) and the `sslib`
  pin gets a real automated mechanism, not just better documentation.
  - New public API: `quaidsTVPFit()`/`printQuaidsTVP()`/
    `quaidsTVPControlCreate()` (new file `src/quaidstvpfit.src` -- pure
    orchestration over Stages 1/3/4/5's already-tested pieces: Stone
    index + Z-build, MLE-fitted Q against a caller-fixed H via Stage 2's
    filter internally, the RTS smoother if `tvpCtl.smooth`,
    `quaidsTVPStateToFullB()` at the final period -- no new estimation
    math introduced), plus `quaidsTVPStateToFullB()`/`quaidsTVPElasFit()`
    promoted from private to public in place (dropped their leading
    underscore in `quaidstvp.src`/`quaidstvpelas.src`, same behavior).
    New structs `quaidsTVPControl`/`quaidsTVPOut` in `quaids.sdf`
    (matrix/array/string fields only, same optmt/sslib-independent
    pattern `quaidsCurvOut` already uses -- core `quaids.sdf` stays
    compilable without `sslib`). Every Stage 2-4 building block
    (`_quaidsTVPBuildModel`/`_quaidsTVPKalmanFit`/`_quaidsTVPMLEFit`/
    `_quaidsTVPSmoothFit`) stays private, called only internally --
    matches this library's existing one-clean-`Fit()`-per-feature
    convention rather than exposing every intermediate stage.
  - A real, automated `sslib` commit-pinning mechanism: `sslib.pin.json`
    (repo root) plus `scripts/sync_sslib.ps1` (resync or deliberate
    repin, via `git archive` of a LOCAL checkout -- never the live
    install, never that repo's own working tree) and
    `scripts/verify_sslib_pin.ps1` (sha256 drift check, wired into
    `run_source_tests.ps1`'s `-SkipTVPKalman`-false branch), replacing
    the ad hoc `git archive`-by-hand process that had already silently
    broken passing tests twice earlier in this initiative (Stages 3-4).
    The mechanism proved its own value immediately: it caught the shared
    install drifting TWICE MORE live during this very stage, even after
    already being used once. Root cause, diagnosed jointly with the
    concurrent `gauss-state-space-1a` session rather than guessed: their
    own test runner mirrors THEIR working tree into
    `C:\gauss26\pkgs\sslib` via `robocopy /MIR` on every run of their own
    gate, while they were mid-flight on a deliberately breaking `v2.0.0`
    line (`feature/v2-modern-api-components` -- minimum GAUSS 26.1.4, a
    reshaped `ssOut` with a new nested `structural` field, typed-struct-
    return/keyword-argument public procs) -- a fundamentally different,
    harder failure mode than "someone forgot to refresh the install." A
    real `error G0507 : Undefined structure 'ssStructuralInfo'` hit
    mid-session was diagnosed together with them as a stale-`.lcg`-vs-
    new-source generation-mismatch timing issue on their side, not a bug
    here. Repinned to their explicit recommendation, `gauss-state-space`'s
    tagged, stable `v1.0.0` release (`ad15626`) rather than a bare commit
    hash on their moving branch -- confirmed with them that
    `sync_sslib.ps1`'s hand-built `.lcg` generator (a full source scan,
    not GAUSS's own `lib` command) is strictly more robust than `lib` for
    `v1.0.0` specifically, though a future move to `v2` would need `lib`
    or the GAUSS Package Manager instead (v2's own `typed_returns`/
    `keywords` catalog annotations are load-bearing there; a hand-built
    generator doesn't emit them).
  - `sslib` deliberately stays OUT of `package.json`'s `deps` array, and
    all six TVP-AIDS `.src` files (including the new
    `quaidstvpfit.src`) stay unlisted in its `src` array permanently --
    same "optional adapter" reasoning that already keeps
    `optmt`/`pubtable` and `quaidscurvature.src`/`pubtable_quaids.src`
    out, even though this is now real, intentional public API rather than
    WIP. New third `docs/public-api.json` `optional_modules` entry
    (`"tvp"`), whose `source` is genuinely an ARRAY of six files (unlike
    `curvature`/`pubtable_adapter`'s one file each) -- required a real
    code change to `scripts/verify_public_api.ps1` (previously assumed a
    single-string `source`), extended to accept a string or an array,
    keyed by module name instead.
  - Five new `docs/command-reference/*.md` pages, a new
    "Time-Varying-Parameter Estimation (optional, `sslib`)" section in
    both `README.md` and `docs/COMMAND_REFERENCE.md`, a new runnable
    `examples/14_tvp_aids_estimation.e`, and `tests/run_examples_smoke.ps1`
    gaining its own `-SkipTVPKalman`/`GAUSS26_CFG` wiring for it. New
    `tests/quaidstvpfit_test.e` (16 checks, all INTERNAL CONSISTENCY --
    `quaidsTVPFit()`'s output vs. the same already-validated Stage 1/3/4/5
    procs called directly on identical inputs, since Stage 6 adds no new
    math) plus two new guard cases
    (`tvpfit_bad_H_shape.e`/`tvpfit_bad_q0_shape.e`, reusing
    `_quaidsTVPMLEFit`'s own existing error messages). Version bump
    `0.2.0` → `0.3.0` (`package.json`/`CITATION.cff`/`docs/public-api.json`)
    plus a `CHANGELOG.md` entry.
  - **Six real bugs found and fixed, every one of them only catchable by
    actually building, installing, and running against a real `sslib`
    install and the installed package** -- none were catchable by the
    `#include`-based source-tree testing this initiative had relied on
    through Stage 5:
    1. `quaidsTVPOut.smoothedStateCov` is `array`-typed (matching
       `sslib`'s own `kalmanResult.filtered_state_cov`); a bare
       `tvOut.smoothedStateCov = 0;` "not smoothed" sentinel hits the
       same "Illegal assignment - type mismatch" `quaidstvpkalman.src`'s
       own header already documents for array fields -- fixed with a
       placeholder `arrayinit(1|1|1, 0)` instead.
    2. `quaidsTVPControl.othnam` needed to be `matrix`-typed, not
       `string`-typed like `quaidsControl.othnam` -- a `string` field
       rejects a real character-matrix assignment outright
       (`error G0071 : Type mismatch`), found via
       `examples/14_tvp_aids_estimation.e`, the first place in this
       codebase's history either `othnam` field was ever assigned a real
       (non-default) value.
    3. A SEPARATE, related gotcha: a value built with `$|` (vertical
       string concatenation, e.g. `quaidsExampleGoodNames()`'s own
       construction) is rejected even by a `matrix`-typed field, or by
       `print$`/`~` horzcat (`error G0165`, same root cause) -- only the
       legacy `$+`/`ftocv()` character-matrix form works; fixed with a
       leading `0$+` coercion at both call sites, confirmed via isolated
       scratch repro scripts before touching any real file.
    4. `H = diag(vector)` does NOT build a diagonal matrix from a vector
       in GAUSS (that's `diagrv(eye(n), vector)`) -- `_quaidsTVPMLEFit`'s
       own shape guard correctly caught the resulting malformed `H`
       rather than silently misbehaving; fixed in the example and in the
       two doc pages that had copied the same mistake.
    5. The full 5-good `quaidsExampleData()` dataset (`n1=4`,
       `k_states=18`) makes `ssFitTVP()`'s CMLMT optimization
       pathologically slow/non-terminating -- confirmed directly by
       letting a run burn roughly 24 hours of real CPU time before
       killing it, then isolating the cause with short-timeout scratch
       scripts (still hung at `n1=4`/`tobs=200` within 100s; converged in
       ~34s at `n1=2`/`tobs=500`). Fixed by restricting the example to a
       3-good subset (`n1=2`), matching every other test/example in this
       initiative, and documented as a real, confirmed scale limit
       (`quaidsTVPFit.md`'s Remarks, a new README support-tier table
       row) -- not merely an untested configuration.
    6. `printQuaidsTVP()`'s Q-diagonal-block printing originally
       concatenated a label with a multi-element `ftocv()` result via
       `$+`, which BROADCASTS the label across every element instead of
       joining one string (confirmed via an isolated repro, not assumed
       from the garbled output alone) -- fixed by printing the label and
       its row of values as two separate `print`/`print$` calls, matching
       every existing multi-row printer in this codebase.
    All six are now durable `CLAUDE.md` language gotchas.
  - Full `scripts\run_release_verification.ps1 -BuildArtifact
    -ForceArtifact -InstallArtifact` pipeline confirmed green end to end:
    every source test, every guard case, the build, the install, the
    installed-package public API test, and all 15 example smoke tests
    (including the new TVP-AIDS one) -- zero failures anywhere in the
    full output. This was the first time in this initiative any
    `sslib`-dependent code was validated against a real install and a
    real package rebuild/reinstall, not just `#include`-based source-tree
    tests.
  - Committed as `4129201` and pushed to `origin/master`; the self-hosted
    push-triggered CI run completed `success` (confirmed via
    `gh run list`, run id `35878499421`, 1m28s).

## TVP boundary-aware Q inference (B0-B3, dev-only)

Pointer entry only, with no public inference claim. Phases B0-B3 ran on
branch `ec78/tvp-boundary-inference-b0` (tip `62a24e7`, 2026-10-23 to
2026-10-29). They were merged into `master` as dev-only evidence by roadmap
stage T0 (PR #19; owner decision O2, 2026-12-23).

- Evidence: `dev/experiments/tvp_boundary_inference_{b0,b1,b2,b3,b3_v2,b3_v3,b3_v31}/`
  (`PROTOCOL.md`, `DECISION.md`, `AUTHORIZATION.txt`, `RESULTS*.md`). The
  READMEs in b0 and b3_v31 explain the layout.
- Stage-by-stage log: the branch's `PROJECT_STATUS.md` at `62a24e7`
  (`git show 62a24e7:PROJECT_STATUS.md`, about lines 19-487). The T0 merge
  replaced that file with master's version.
- Outcome:
  - B2 calibration failed (REDESIGN).
  - B3 v1 and v2 stopped at S1, and their tracks were locked.
  - B3 v3 locked after an S0 driver error.
  - B3 v3.1 completed S0-S4 with verdict `NOMINAL`, on its frozen designs
    only.
- Public `Q` inference remains out of scope (`dev/ROADMAP.md` T4).
