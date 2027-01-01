# Stage C: additive API

Branch `ec78/stage-c-api` from `master` `dc14119` (2027-01-01), GAUSS
26.1.4. This is stage C of [REPORT.md](REPORT.md)'s staging plan: the
additive API. The owner approved stages C, D and E; this branch is C only.
Rules: additions only, so every existing call and output behaves as
before. Reach analysis comes before any `src/` edit. A hashed file may
change only by additions, re-issued in the O16 pattern. New procedures go
in `docs/public-api.json`, the command reference, CHANGELOG Unreleased and
the tests.

**Design choice: no existing source file was edited.** All new API is in
four new files. Where the audit proposed a new struct field, or an edit
to a freeze-hashed file, stage C uses a new helper procedure instead.
Existing procedures, structs and outputs are byte-for-byte unchanged.

## Setup (GAUSS)

- This session held the only GAUSS slot. It used a private GAUSS home,
  `C:\tmp\stagec_gauss\{pkgs,cfg}`, copied from stage B's private home with
  the paths rewritten. The private package copy is
  `C:\tmp\stagec_gauss\pkgs\quaids`, with the new `src` files and
  `package.json` copied in and the `.lcg` rebuilt by
  `scripts\build_lcg.ps1 -PackageRoot` there. Every run set
  `GAUSS26_CFG=C:\tmp\stagec_gauss\cfg`.
- Nothing was installed into or rebuilt in `C:\gauss26\pkgs`. No
  reservoir-simulator process or `C:\gauss27` job was touched.
- For the sslib-dependent tests and example 14, `tests/gauss26_cfg_override/gauss.cfg`
  was temporarily replaced by the private cfg. It was restored byte for
  byte before the commit (checked with `cmp` against the saved copy).

## Findings

| ID | Done as | Notes |
| --- | --- | --- |
| U2 | `printQuaidsWorkflow(wfOut, seType="classical")` | Prints, in order: the tier, preflight, convergence and stability, tests, the evaluation point, a shares and income-elasticities table (classical or robust SEs), the elasticity matrices (through `printQuaidsElas`) and welfare. |
| U9 | `quaidsEvalPoint(qOut, prices, totexp, weight=0)` | Gives the mean point, or the weighted mean (the survey workflow's formula). Examples 00, 05, 06, 08 and 13, the README Quick Start and USAGE_GUIDE (elasticities, welfare) now use it instead of slicing `meanc(...)` by hand. |
| U6 | `quaidsSlutzkyFit` (one point, delta-method SEs, eigenvalues, NSD flag), `quaidsSlutzkySampleFit` (every observation), `printQuaidsSlutzky` | Share form `s = diag(w) * e^c`. **Found:** the existing `quaidsSlutzky()` closed form equals this only when gamma is symmetric. On an unconstrained fit the gap is about 0.09 on entries up to 13. `quaidsSlutzky()` is unchanged; this is left for stage D. |
| U3 | `quaidsSetNames(qOut, goodNames, shifterNames=0, instrNames=0)`, `quaidsNameVector(names)`; `quaidsFullFit` sets the names from the dataframe's columns | Names go into `qOut.wnam`, `xnam` and `znam`, which `printQuaids`, the elasticity printers and `pubtable` already read. Names must be distinct in their first 8 characters, because a legacy cell holds 8; duplicates are an error. There is no new control field, and the `othnam` type change is left for stage E. |
| U4 | `pubtable_quaidsext.src`: `ptModelFromQuaidsV`, `ptFromQuaidsV`, `ptTablesFromQuaidsWorkflowV`, `ptFromQuaidsWelfare`, `ptFromQuaidsIncidence` | These take a covariance matrix `v` or an SE type. They refuse a fit that did not converge, and note the SE type and the support tier under each table. `ptFromQuaids()` and the other existing adapters are unchanged, with no guard (see "Left for D and E"). |
| U10 | `quaidsTier(qOut)`, `quaidsWorkflowTier(wfOut)` | A helper, not a `qOut.tier` field (`quaids.sdf` is freeze-hashed). "Stable" is returned only for LA-AIDS with IV expenditure, as in the scenario engine. |
| U11 | `quaidsRobustFullFit(qOut, w, prices, totexp, aCtl, clusterId=0, weight=0)`, struct `quaidsRobustFullOut` | Combines `quaidsRobustFit` and `quaidsRobustCovariance` in one call, giving `bestV`/`bestSE` in the full basis. The bootstrap is not wrapped, because it takes its own two steps. |
| U14 | `quaidsAddEndogTest(qOut, v=0)` | Fills `endogTest*` on an IV fit with the joint Wald test on the control-function residual. It equals `quaidsExogeneityTest`'s statistic (checked). A non-converged fit gets `endogTestValid = 0`. Per owner decision Q3, `quaidsFit()` still leaves the fields empty. A robust `v` is accepted, but that test is not validated (this is stated on the page). |
| U12 | `quaidsFullFit(data, ..., aCtl, weight=0)`, `quaidsFullData(...)`, struct `quaidsData` | Uses the same column selection as `quaidsFull()`. Adding `weight=` to `quaidsFull()` itself would change a freeze-hashed file and its argument order, so it was not done. |
| Smoke script (stage B leftover) | `tests/run_examples_smoke.ps1` runs each example as a temporary copy, outside the repo, with a completion marker appended, and FAILs a run without the marker | Negative check: a scratch `errorlog`+`end` script FAILs and a clean one PASSes. |
| U13 (stage B leftover) | **Not done** | The legacy `print`+`stop` errors are in `src/quaids.src`, `quaidsformula.src` and `quaidstests.src`. Converting them replaces lines in freeze-hashed files, so it is not additions only. It stays in stage D, as REPORT.md already plans. |
| P8 (stage B leftover) | **Not done** | The history comments are in `src/quaids.sdf`. Removing them deletes lines in a file that 28 manifest references hash. That needs an owner decision (or it waits for stage E); it was recorded here rather than asked about, as the task allowed. |

## Review fixes (Codex review: FIX FIRST, 3 high, 4 medium, 2 low)

All nine are fixed inside the four new files. No existing source file
changed; `quaidsworkflow.src` was not needed.

| # | Severity | Fix | Evidence |
| --- | --- | --- | --- |
| 1 | High | `printQuaidsWorkflow` prints symmetry, overidentification, quadratic and endogeneity results only for a converged fit. First-stage F and partial R2 get their own "FIRST STAGE" block, printed either way. It tells a failed symmetry inversion (`homogeneous = 1`, `symValid = 0`) from homogeneity being off, and exogenous mode from exact identification. The quadratic line gives its reason. Page updated, with a table of the lines. | `quaids_post_test.e` asserts the captured output in each case: converged; a real non-converged fit; a forged failed iterate with filled test fields; a failed symmetry inversion; homogeneity off; exogenous; exactly identified; robust SEs available and unavailable. |
| 2 | High | Overidentification prints as `chi2(wfOut.overidDf)` with the existing statistic and p-value. F stays for the first stage. | With three instruments (df = 2), `overidPvf == cdfchic(stat, 2)` to 1e-14; the captured line is `chi2(2) = <stat>, p = <p>`, and no ": F =" appears. |
| 3 | High | `quaidsSlutzkyFit`/`quaidsSlutzkySampleFit` require the leading constant 1 (tolerance 1e-10, for weighted-mean rounding) at the point and in every sample row. The expected row count of `b` comes from the expenditure mode of `aCtl` (IV: k + 1 with the u row; exogenous: k). A hand-built `b` for an IV control needs a u row; this is documented. | Exogenous fit with one shifter: the correct point gives `s == diag(w)*epc`. Guards: `slutzkyfit_exog_no_constant` (raw shifter first), `slutzkyfit_exog_dropped_shifter` (constant kept, shifter dropped: the row count is refused), `slutzkysample_exog_no_constant`, and the two IV guards with their new messages. |
| 4 | Medium | `s = M - diag(w) + (w + dw/dln x) w'`, computed directly, with no division by w. | With alpha = (0, .5, .5) and zero gamma and beta, and again with a 1e-12 share: `s`, `se`, the eigenvalues and the sample eigenvalues are finite and equal the hand formula `-diag(w) + w w'`, and the full `J v J'` equals central differences. |
| 5 | Medium | Rejects a nonfinite `v`, a materially negative diagonal of `v`, and a materially negative diagonal of `J v J'` (relative 1e-10). Only rounding-sized negatives are clamped to 0, in `v`, so `se = sqrt(diag(v))` stays consistent. A singular `v` is still accepted. | The full `J v J'`, off-diagonal elements included, matches central differences on the known answer, all four fitted systems and the zero-share cases. `se^2 == diag(v)` holds, including for a rounding-sized negative input. Guards: `slutzkyfit_negative_variance` (minus the identity), `slutzkyfit_indefinite_jvj` (positive diagonal, indefinite along the Jacobian), `slutzkyfit_nonfinite_v`. |
| 6 | Medium | `GAMMA_` row names are native strings. Repeated row names (case-insensitive) are an error. | Food and Footwear give `GAMMA_Food` and `GAMMA_Footwear` in the model and in the final `ptModelCompare` table: no repeated label, and the same row count as without names. Guard: `ptmodelv_duplicate_names` (a shifter named `BETA_LX`). |
| 7 | Medium | Incidence labels use `%.15g`, then `%.17g` if labels still collide; a remaining collision is an error. | Codes 1.1, 1.2 and 1.3 give `G1.1`, `G1.2`, `G1.3` and `All` for both SE sources, with the same cells as codes 1..3 (which still give `G1`..`G3`). Codes 1 and 1 + 1e-9 stay distinct. |
| 8 | Low | Explicit finiteness checks: `quaidsEvalPoint` weights and a finite positive weight sum; the Slutzky tolerance, `b`, `v` and the point. | Guards: `evalpoint_inf_weight`, `evalpoint_nan_weight`, `evalpoint_weight_sum_overflow`, `slutzkyfit_inf_tol`, `slutzkysample_nan_tol`. In-test checks reject inf, -inf, NaN and missing. |
| 9 | Low | `quaidsSlutzkyFit.md` and the source header describe the matrix as the structural system at the supplied coefficients, which for LA-AIDS and Stone QUAIDS is not the derivative of the one-step regression (fixed mean-share Stone index, plain squared deflated expenditure). Symmetry is qualified by successful imposition. The zero eigenvalue from adding-up belongs to `s`, and to the symmetric part only when the rows also sum to zero. The NSD flag is a numerical check. | The docs checks pass. |

Coverage guards from the review: `slutzkyfit_bad_v_dims`,
`slutzkyfit_nonscalar_tol`, `ptworkflowv_no_robust` (robust tables
without robust SEs), and the invalid selectors
`printworkflow_bad_setype`, `ptworkflowv_bad_setype`,
`ptincidence_bad_setype` and `ptmodelv_bad_eqidx`. That makes 19 new
guard scripts in the review round, 30 in all for stage C.

O17 after the fixes: three of the four pinned files changed
(`quaidspost`, `quaidsslutzkyfit`, `pubtable_quaidsext`). The fourth
re-issue had not left the branch, so it was regenerated through the same
pinned tool. FREEZE_MANIFEST.json was restored from the kept
`FREEZE_MANIFEST.r3.json` (the third issue, `aede2818…`), the
`ADDED_O17` pins were set to the new committed blobs, and
`reissue-added-o17` was rerun. The kept r3 copy and every earlier issue
are unchanged. A fixture for deleting an older entry was added to
`test_dc2_reissue_o17.py`, for a v1 entry and for the first re-issue's
addition.

## New API

Core, in the `package.json` `src` array after `quaidstrend.src`:

```
src/quaidspost.src
  { intcpt, prices, totexp } = quaidsEvalPoint(struct quaidsOut qOut, prices, totexp, weight=0)
  nm     = quaidsNameVector(names)
  qOut   = quaidsSetNames(struct quaidsOut qOut, goodNames, shifterNames=0, instrNames=0)
  tier   = quaidsTier(struct quaidsOut qOut)
  tier   = quaidsWorkflowTier(struct quaidsWorkflowOut wfOut)
  qOut   = quaidsAddEndogTest(struct quaidsOut qOut, v=0)
  rfOut  = quaidsRobustFullFit(struct quaidsOut qOut, w, prices, totexp, struct quaidsControl aCtl, clusterId=0, weight=0)
           struct quaidsRobustFullOut { n, nint, n1, nobs, nClusters, wnam, b, v, se, bestB, bestV, bestSE }
  printQuaidsWorkflow(struct quaidsWorkflowOut wfOut, seType="classical")
src/quaidsslutzkyfit.src
  sOut   = quaidsSlutzkyFit(b, v, intcptPt, pricesPt, totexpPt, struct quaidsControl aCtl, tol=1e-8)
           struct quaidsSlutzkyOut { n, wnam, s, se, v, shares, eigval, maxEig, nsd, tol }
  ssOut  = quaidsSlutzkySampleFit(b, intcpt, prices, totexp, struct quaidsControl aCtl, tol=1e-8)
           struct quaidsSlutzkySampleOut { n, nobs, eigval, maxEig, violates, nViolate, shareViolate, tol }
  printQuaidsSlutzky(struct quaidsSlutzkyOut sOut)
src/quaidsdata.src
  d      = quaidsFullData(data, shareVars, priceVars, totexpVar, instrVars, extraVars)
           struct quaidsData { w, intcpt, prices, totexp, instr, goodNames, priceNames,
                               shifterNames, instrNames, totexpName, nobs }
  qOut   = quaidsFullFit(data, shareVars, priceVars, totexpVar, instrVars, extraVars, struct quaidsControl aCtl, weight=0)
```

This optional module is not in the `src` array, like `pubtable_quaids.src`:
`library pubtable, quaids; #include quaids.sdf; #include pubtable_quaids.src;
#include pubtable_quaidsext.src`.

```
src/pubtable_quaidsext.src
  mdl = ptModelFromQuaidsV(name, qOut, eqIdx, v)
  tbl = ptFromQuaidsV(qOut, v, seLabel)
  tbl = ptTablesFromQuaidsWorkflowV(wfOut, seType)        // "classical" | "robust"
  tbl = ptFromQuaidsWelfare(wOut)
  tbl = ptFromQuaidsIncidence(inc, seType)                // "param" | "design"
```

Every procedure has a command-reference page (18 new pages) and an entry
in `docs/public-api.json`: 18 `supported_procedures`, 4 `public_structs`
and the `pubtable_extension` optional module. COMMAND_REFERENCE has new
task-table rows and section entries. Version: `package.json` stays 0.7.0
with CHANGELOG Unreleased entries. The new public API means the next
release is 0.8.0.

## Files changed

- New src: `src/quaidspost.src`, `src/quaidsslutzkyfit.src`,
  `src/quaidsdata.src`, `src/pubtable_quaidsext.src`.
- New tests: `tests/quaids_post_test.e`, `tests/quaids_slutzkyfit_test.e`,
  `tests/quaids_data_test.e` and `tests/quaids_pubtable_ext_test.e`. Eleven
  new guard scripts in `tests/guard_error_cases/`: `evalpoint_bad_prices`,
  `evalpoint_negative_weight`, `setnames_bad_count`, `setnames_no_shifters`,
  `namevector_duplicate`, `addendog_bad_v`, `slutzkyfit_no_constant`,
  `slutzkyfit_bad_tol`, `slutzkysample_no_constant`,
  `fulldata_length_mismatch` and `ptfromquaidsv_nonconverged` (gated on
  pubtable).
- Modified: `package.json` (src array), `docs/public-api.json`,
  `docs/COMMAND_REFERENCE.md`, 18 new `docs/command-reference/*.md` pages,
  `README.md` and `docs/USAGE_GUIDE.md` (`quaidsEvalPoint`), `CHANGELOG.md`,
  `CLAUDE.md` (layout, optional modules, and the new `proc (0)` keyword
  gotcha and the reserved `line`), `PROJECT_STATUS.md` and `dev/ROADMAP.md`
  (O17).
- Tests: `tests/run_source_tests.ps1` (the new tests and guards),
  `tests/package_public_api.e` and `package_public_api_core_only.e` (a
  stage C block), `tests/verify_package_manifest.ps1` (the optional file
  allowlisted) and `tests/run_examples_smoke.ps1` (completion marker and
  new output names).
- Examples: `00`, `05`, `06`, `08` and `13`. The new example 13 output
  files are listed in `.gitignore`, `scripts/build_package.ps1` and the
  smoke cleanup list. `scripts/verify_release_artifact.ps1` also excludes
  the pubtable-extension test's output files.
- Freeze: `dev/experiments/dc2_size_power_d2/dc2_reissue_manifest.py`
  (O17 issue), `FREEZE_MANIFEST.json`/`.sha256` (fourth re-issue),
  `FREEZE_MANIFEST.r3.json` (kept third issue) and
  `test_dc2_reissue_o17.py`.

## Reach analysis and re-issue

The reach analysis was done before any `src/` edit, across every manifest
under `dev/experiments` and `dev/prototypes`:

- **D-C2.2** (`dc2_size_power_d2`) hashes the whole `src/` tree, and its
  `make_freeze_manifest.py --verify` reports any new file. It is the only
  manifest the four new files reach.
- The D-C2.3 chain (convergence-anderson, PR-202 D1/D2/D5 and the D5
  pre-run, symmetry), A1, A2 and TVP T2 hash named files only: `quaids.sdf`,
  `quaids.src`, `quaidselas`, `quaidsiv`, `quaidsslutzky`, `quaidsutil`
  (28 references), `quaidsrobust`, `quaidsstability`, the TVP files,
  `tests/quaidsfixtures.src` and `examples/example_data.src`. **None of
  them changed.**
- No manifest lists `tests/`, `docs/`, `package.json` or the example `.e`
  files by directory. A2's pattern list covers only
  `dev/prototypes/aids_direct_lm`.

**Re-issue (owner decision O17, `dev/ROADMAP.md`).** This is the fourth
D-C2.2 re-issue, made by `dc2_reissue_manifest.py reissue-added-o17`:

- The four files are added with git blob and LF SHA-256 pins. No earlier
  digest changes. The third issue is kept as `FREEZE_MANIFEST.r3.json`
  (`aede2818…`).
- `check` (issue 4, the default) adds an O17 screen. None of the four
  files is a harness src include. No harness driver, and no frozen `src/`
  file (the v1 entries plus `quaidsscenario.src`), names any of the four
  files or any of the 33 names they define, comments included.
- `verify` accepts four records and rebuilds the chain: v1, r1, r2, r3,
  then the current issue, which is r3 plus only the approved additions.
- `test_dc2_reissue_o17.py` has 12 unit tests, run without GAUSS: the
  baseline, the record, a changed added file, an extra `src/` file, a
  frozen file naming a new procedure, a harness driver naming a new file,
  a dropped entry, a changed earlier entry, an unapproved addition, a
  tampered r3 copy, a sidecar mismatch, and the issue-3 state rejecting
  the new files.

## Test results

### Review round (code under test: `a1729cc`)

All runs used the private cfg, and the private package copy was refreshed
with the fixed files and a rebuilt `.lcg`.

| Run | Result |
| --- | --- |
| `tests/quaids_post_test.e` | ALL 53 CHECKS PASSED |
| `tests/quaids_slutzkyfit_test.e` | ALL 73 CHECKS PASSED |
| `tests/quaids_data_test.e` | ALL 11 CHECKS PASSED |
| `tests/quaids_pubtable_ext_test.e` | ALL 22 CHECKS PASSED |
| 19 new guard scripts, plus the 2 Slutzky guards with new messages | each fails with its expected diagnostic, checked one by one and again in the suite |
| `tests/package_public_api.e` / `package_public_api_core_only.e` (private package) | PASS / ALL CHECKS PASSED |
| `tests/run_source_tests.ps1` (full) | **PASS**: 62 test files with `ALL N CHECKS PASSED` and 125 guard diagnostics observed (106 + 19); `verify_sslib_pin.ps1 -Strict` PASS |
| `tests/run_examples_smoke.ps1` | **PASS (17 examples)** |
| The four checks (`verify_package_manifest`, `verify_public_api`, `verify_docs_consistency`, `verify_docs_quality`) | all PASS |
| `dc2_reissue_manifest.py verify` / `check` | `manifest OK against committed blobs at HEAD (47 files; sidecar d9c45af1…)` / OK |
| `make_freeze_manifest.py --verify` | `MANIFEST OK (47 files)` |
| `test_dc2_reissue_o17.py` | 14 tests OK (12 before, plus the two deleted-older-entry fixtures) |
| `reissue_o16.py verify` / `test_reissue_o16.py` | OK / 11 tests OK |
| `a2 --verify-prerun` | PRERUN FAILED, "an A1 re-issue", by design (unchanged) |
| `verify_b3_freeze.py` | fails as on `master` (unchanged, see below) |

`tests/gauss26_cfg_override/gauss.cfg` was restored before the commits
(checked with `cmp` against the saved copy).

### First round (code under test: `63bbea5`)

All runs used the private cfg. The code under test is commit `63bbea5`;
the later commits change only the freeze tool pins, the manifest and this
record.

| Run | Result |
| --- | --- |
| `tests/quaids_post_test.e` | ALL 41 CHECKS PASSED |
| `tests/quaids_slutzkyfit_test.e` | ALL 47 CHECKS PASSED |
| `tests/quaids_data_test.e` | ALL 11 CHECKS PASSED |
| `tests/quaids_pubtable_ext_test.e` | ALL 17 CHECKS PASSED |
| 11 new guard scripts | each fails with its expected diagnostic |
| `tests/package_public_api.e` / `package_public_api_core_only.e` against the private package copy | PASS / ALL CHECKS PASSED (stage C block included) |
| `tests/run_source_tests.ps1` (full: bootstrap, curvature, pubtable, TVP/sslib) | **PASS**: 62 `ALL N CHECKS PASSED` test files and 106 guard diagnostics observed; `verify_sslib_pin.ps1 -Strict` PASS. No failures, including no known master failures in this run. |
| `tests/run_examples_smoke.ps1` (with the new completion marker) | **PASS (17 examples)**. Example 08 prints `quaidsRobustFullFit bestV equals the two-step result: 1`; example 05 prints the Slutzky matrix with SEs; example 13 writes the robust-SE tables. |
| Smoke negative check (scratch `errorlog`+`end` script) | FAIL as intended ("stopped before its last line"); the clean scratch script PASSes |
| `tests/verify_runner_timeouts.ps1` | PASS |
| `verify_package_manifest.ps1`, `verify_public_api.ps1`, `verify_docs_consistency.ps1`, `verify_docs_quality.ps1` (rerun after the last docs edit) | all PASS |
| `dc2_reissue_manifest.py check` (issue 4) / `verify` | OK / `manifest OK against committed blobs at HEAD (47 files; sidecar 13f0e67d…)` |
| `make_freeze_manifest.py --verify` (stock D-C2.2, working tree) | `MANIFEST OK (47 files)` |
| `test_dc2_reissue_o17.py` | 12 tests OK |
| `reissue_o16.py verify` / `test_reissue_o16.py` | `verify OK at HEAD`, `O16 verify OK at HEAD` / 11 tests OK |
| `a2_covariance/make_manifest.py --verify-prerun` | PRERUN FAILED, "an A1 re-issue". This is by design (O16) and unchanged. |
| `tvp_boundary_inference_b3_v31/verify_b3_freeze.py` | `B3V31_FREEZE_FAIL unexpected content in results/`. This already fails on `master`: the B3 v3.1 results were committed after the freeze (`62a24e7`), and this branch does not touch that directory. |

`tests/gauss26_cfg_override/gauss.cfg` was restored before the first
commit and is unchanged on the branch.

## Left for stages D and E

- **D:** `printQuaids` and `ptFromQuaids` should state the tier and refuse,
  or flag, a non-converged fit. Stage C put this only in the new
  procedures.
- **D:** `quaidsSlutzky()`'s closed form is wrong on unconstrained fits
  (it assumes symmetric gamma). Fix it, or point it to `quaidsSlutzkyFit`.
  The closed form is in `src/quaidsslutzky.src`, which is hashed by the
  D-C2.3 chain.
- **D:** U13, the legacy `print`+`stop` errors and the `quaidsFit` row-count
  guard (frozen files), and U8.
- **D/E:** P8, the history comments in `quaids.sdf` (deletions in a
  heavily hashed file).
- **E:** the `othnam` type (U3), the `quaidsFull()` signature, `weight=` and
  argument order (U12/U7), and the full-basis fields on the bootstrap output
  (U11).
- **E2 generator:** `examples/example_data.src` is still freeze-hashed and
  was not changed.
