# Stage D: behaviour changes

Branch `ec78/stage-d-behaviour` from `origin/master` `177816f` (stage C,
PR #54), 2027-01-01, GAUSS 26.1.4. This is stage D of
[REPORT.md](REPORT.md)'s staging plan. The owner approved stages C, D and
E; this branch is D only. It is committed on the branch and not pushed;
there is no PR and no merge.

Rules: every behaviour change gets a CHANGELOG "Changed" entry and a test
that fails before the fix and passes after. A reach analysis comes before
each change. Where nothing frozen depends on a change, the affected
manifests are re-issued in the O16 pattern and recorded in one ROADMAP
decision row (O18). Where a frozen result or gate depends on it, the
owner is asked. No frozen protocol was edited. Renames and signature
changes that break callers are listed for stage E and not done here.

## Setup (GAUSS)

- A private GAUSS home, `C:\tmp\staged_gauss\{pkgs,cfg}`, was copied from
  stage C's private home with the paths rewritten in `gauss.cfg` and the
  `.lcg` files. The private package copy is
  `C:\tmp\staged_gauss\pkgs\quaids`; the changed `src` files and
  `package.json` were copied in and the `.lcg` rebuilt with
  `scripts\build_lcg.ps1 -PackageRoot`. Every run set
  `GAUSS26_CFG=C:\tmp\staged_gauss\cfg`.
- Nothing was installed into or rebuilt in `C:\gauss26\pkgs`. No
  reservoir-simulator process or `C:\gauss27` job was touched.
- `tests/gauss26_cfg_override/gauss.cfg` was replaced by the private cfg
  for the suite and example runs, and restored byte for byte (checked
  with `cmp` against the saved copy) before every commit.
- The base runs used a detached worktree of `177816f` at
  `C:\tmp\staged_base`, removed at the end.

## Findings fixed

| ID | Done as | Test (fails at `177816f`, passes at head) |
| --- | --- | --- |
| D1 (API half) | Already done by O16 on master: `linear = 0, maxiter = 1` is labelled "Stone QUAIDS". Stage D only updates the `quaids.sdf` model comment to list it. | `tests/quaids_model_label_test.e` (O16), still 19/19. |
| U8 | `quaidsRobustFit` stops if `w` does not have `qOut.nobs` rows, or if the weight is not the fit's up to scale. The weight check compares Kish's effective n, with no weight and a constant weight both counting as `nobs`. A rescaled copy of the fit's weight and a constant weight on an unweighted fit are still accepted, because the sandwich does not depend on either. | Four guard scripts `robust_*` (none fire at base; the two weight cases silently returned a sandwich). `tests/quaids_stage_d_test.e` checks that matching, rescaled and constant calls still run and are unchanged. |
| U13 | `quaidsFit`, `quaidsFull`, `quaidsHomogeneityTest`, `quaidsJointTest`, `quaidsQuadraticTest`: `print "ERROR - ..."; stop;` became `errorlog "<proc>: ..."; end;`. `quaidsFit` gains row-count guards for `prices`, `totexp`, `intcpt` and `instr` (scalar `intcpt = 0` and exogenous `instr = 0` still accepted). `quaidsQuadraticTest` also refuses an AIDS fit. | Ten guard scripts (`quaidsfit_*`, `quaidsfull_length_mismatch`, `*test_requires_*`); at base the row cases failed deep inside the estimator with a generic GAUSS error, the rest printed the old text. |
| U13 leftover | Messages that recommended setting `aCtl.homogenous` now name the setter `quaidsSetHomogeneity(aCtl, 0/1)`: the three tests, `quaidsTrendFit`, `quaidsCurvatureFit`/`quaidsCurvatureBootstrapFit`. | `curvature_requires_homogeneity` guard; the trend guard expectation in `run_source_tests.ps1`. |
| P8 | History comments in `src/quaids.sdf` replaced by one-line field meanings. Comments only. | n/a (no behaviour); the manifests that hash `quaids.sdf` are re-issued. |
| U6 leftover (`quaidsSlutzky`) | `quaidsSlutzky()` assumed symmetric gamma. It now builds the direct compensated derivative per observation (`_quaidsSlutzkyEigObs`) and prints the eigenvalues of its symmetric part. It is self-contained (it does not call `quaidsslutzkyfit.src`), so a harness that includes only `quaidsslutzky.src` still compiles. | `tests/quaids_slutzky_legacy_test.e`, 14 checks: an independent share function and compensated central finite differences on asymmetric gamma (AIDS and QUAIDS), the printed table, the review's two-good example (the omitted `S[1,2]` term is `-0.0075`), and equality with the old form for symmetric gamma. 5 checks fail at base. |
| Stage C leftover: tier and convergence | `printQuaids` prints a 4-line warning before the tables when `qOut.converged /= 1` (no tier line; owner option A). `ptFromQuaids`/`ptModelFromQuaids` refuse a fit that did not converge, and `ptFromQuaids` notes the SE type and support tier. `ptModelFromQuaids` also exports exogenous fits (no `unam` row when `qOut.nu = 0`) and keeps full `GAMMA_<good>` names (native strings, not 8-character cells). | `tests/quaids_stage_d_test.e` (warning present and first on a non-converged fit, absent on a converged one; fails at base); `tests/quaids_pubtable_test.e` (notes, exogenous export, `GAMMA_Food`/`GAMMA_Footwear`; the notes check fails at base); guards `ptfromquaids_nonconverged`, `ptmodelfromquaids_nonconverged`. |
| Stage C leftover: bootstrap full basis (U11) | `quaidsRobustBootOut` gains `bestB`, `bestV`, `bestSE` (additions at the end of the struct), filled through `quaidsRobustBootstrapCovariance` when at least two replicates completed; otherwise `bestB = qOut.bestB` and `bestV`/`bestSE` are missing. | `tests/quaids_stage_d_test.e` (the fields equal `quaidsRobustBootstrapCovariance`, unweighted and weighted; the fields do not exist at base). |

The docs that described the old behaviour were updated: the
command-reference pages of `quaidsSlutzky`, `quaidsSlutzkyFit`,
`quaidsRobustFit`, `quaidsRobustFullFit`, `quaidsRobustBootstrapFit`,
`printQuaids`, `ptFromQuaids`, `ptModelFromQuaids`, `ptModelFromQuaidsV`,
`ptFromQuaidsV`, `quaidsFit`, `quaidsFull` and the three tests, and
`docs/TROUBLESHOOTING_GUIDE.md`. No example described the old behaviour;
all of them still pass.

## Behaviour changes and reach

Reach was checked before editing, against every manifest under
`dev/experiments` and `dev/prototypes` and every harness driver of the
D-C2.2/D-C2.4, D-C2.3 chain, A1, A2 and T2 studies.

| Change | Frozen dependants | Result |
| --- | --- | --- |
| `quaidsSlutzky` direct form | Only `convergence-anderson/slutzky_eig_check.e`. It fits with symmetry imposed (gamma symmetric, the two forms agree to 3e-16), records no output, and the study's curvature results use its own replica `_slutzkyMaxEig`. `quaids()` calls it only in printed reports. The DGP and calibration code use their own formulas. | No frozen result depends on it. Re-issue. |
| U8 guard | Only `aids_direct_lm/quaidsdirectcov_test.e`, on an unweighted fit with its own full sample, so unchanged. The D-C2.4 harness has its own sandwich (`dc2_lib.src`). | None. Re-issue. |
| U13 errors and row guards | Error paths only. No harness passes inconsistent shapes. `quaidsfit_anderson_prototype.src` has its own `ERROR -` copy, unaffected. The G0 numeric golden (28 IV fits, 260958 values, every field) stays bit-identical. | None. Re-issue. |
| `printQuaids` warning | **The D-C2.3 G0 print golden** depends on it: two of its five fits do not converge. | Asked the owner; option A: keep the old golden, re-issue additions only (below). |
| pubtable guards, notes, names | No harness calls `ptFromQuaids`/`ptModelFromQuaids`. | None. Re-issue (A1 hashes only core files; the pubtable file is hashed by the whole-tree D-C2.2 manifest). |
| Bootstrap fields | Additions to `quaids.sdf`; no harness builds `quaidsRobustBootOut`. | None. Re-issue. |
| P8 and other comments | Comments only (`quaids.sdf`, `quaidsslutzkyfit.src`, `quaidspost.src`, `pubtable_quaidsext.src`). | None. Re-issue. |
| D-C2.4 drivers | `dc2_guard_check.e`, `dc2_harness.e`, `dc2_prereq.e`, `dc2_lib.src`, `dc2_includes.inc` call none of the changed procedures; the shadowing screen's only added name is `_quaidsSlutzkyEigObs`. | None. |

## Re-issues (O18)

Tool `dev/experiments/o18_stage_d_behaviour/reissue_o18.py`, tests
`test_reissue_o18.py`, decision row O18 in `dev/ROADMAP.md`. The tool
imports the frozen D-C2.3 tool, `reissue_o16.py` and
`dc2_reissue_manifest.py` unchanged.

- Every changed `src` file is pinned: git blob id and LF sha256 at
  `177816f` and at head (12 files). `check` refuses any other content.
- D-C2.3 chain, A1 and T2 (anderson, d1, sym, d2, prerun, d5, a1, t2,
  t2prerun): each manifest is re-issued with only the pinned hashes
  changed; the pre-O18 manifest is kept as `<stem>.pre-o18.json` (`sym`
  as `SYM_FREEZE_MANIFEST.v4.json`, T2 under `kept/`). `verify` rebuilds
  each new manifest from its kept copy and the pins.
- D-C2.2 (`dc2_size_power_d2/FREEZE_MANIFEST.json`, hashes the whole
  `src` tree): re-issued as its fifth issue; the fourth is kept as
  `FREEZE_MANIFEST.r4.json`.
- G0 print golden: `tests/fixtures/g0/g0_print_golden.pre-o18.txt` is a
  byte copy of the old golden (CRLF sha256 `a81f52c4…`, as recorded; LF
  `39548e82…`). The new golden (LF `e4934f88…`, blob `0c097e48…`) is the
  old one plus exactly two 4-line warning blocks, before old lines 348 and
  844. `tests/quaids_iv_regression_golden_test.e` checks that the output
  equals the new golden and that the new golden is the old one plus those
  blocks, with seven negative cases (changed line, moved block, late
  block, extra line, changed warning text, missing block, changed count);
  `reissue_o18.py verify` checks the same.

Re-issue run (`reissue_o18.py reissue --decision "owner decision O18
(2027-01-01), dev/ROADMAP.md" --date 2027-01-01`, on a clean tree at
`4d81bcf`, committed as `659ea5d`):

| Manifest | Entries re-issued | Digest before -> after |
| --- | --- | --- |
| anderson (`convergence-anderson/FREEZE_MANIFEST.json`) | 3 | `e9fbbc62` -> `b3e62575` |
| d1 (`pr202_stability_d1/MANIFEST.json`) | 3 | `f877799a` -> `781a83ad` |
| sym (`aids_direct_lm/symmetry/SYM_FREEZE_MANIFEST.json`) | 3 | `7d73150c` -> `a690c907` |
| d2 (`pr202_stability_d2/FREEZE_MANIFEST.json`) | 5 | `8bda4040` -> `ea833c4a` |
| prerun (`pr202_stability_d5/PRERUN_MANIFEST.json`) | 6 | `70afdb7e` -> `d8d9022a` |
| d5 (`pr202_stability_d5/MANIFEST.json`) | 6 | `44405850` -> `38003a7b` |
| a1 (`a1_covariance/FREEZE_MANIFEST.json`) | 7 | `ecc5c449` -> `8b632a49` |
| t2 (`tvp_speed_t2/FREEZE_MANIFEST.json`) | 3 | `52e9e8b2` -> `0e55e8a5` |
| t2prerun (`tvp_speed_t2/PRERUN_MANIFEST.json`) | 1 | `8499212d` -> `2547509f` |
| D-C2.2 (`dc2_size_power_d2/FREEZE_MANIFEST.json`) | fifth issue | sidecar `d9c45af1` -> `11050624` |

The D-C2.3 no-shadowing screen reports `quaidsSlutzky` as an added
definition in `quaidsslutzky.src`; it is the same procedure redefined in
place (defined there at `177816f`), and the tool accepts it only for a
pinned file. The D-C2.4 driver screen finds only `_quaidsSlutzkyEigObs`
added, and no driver calls a changed procedure.

## Test results

All GAUSS runs used the private cfg and the private package copy (which
matches `src/` and `package.json` byte for byte). The code under test is
`4d81bcf`; `659ea5d` changes only manifests, sidecars and kept copies.

**A fix found by the suite.** The first full run (at `9f53efc`) failed
`quaids_survey_test.e` and `quaids_exog_robust_test.e`: the first U8
weight check compared the raw weight sum with `qOut.weightSum`, so it
rejected a constant weight on an unweighted fit and a rescaled copy of the
fit's weight. Both are tested behaviours, and the sandwich does not
depend on either. The check now compares Kish's effective n (`dc34b8a`).
The guard script `robust_different_weight.e` now passes `wt^2` (a
different vector), not `2*wt`, and `quaids_stage_d_test.e` gained two
checks that the rescaled and constant calls are accepted and unchanged.
The same run failed `quaids_exog_print_format_test.e`, which expected the
banner first on a fit that did not converge; it now expects the warning
first.

| Run | Result at head |
| --- | --- |
| `tests/quaids_slutzky_legacy_test.e` (new) | ALL 14 CHECKS PASSED |
| `tests/quaids_stage_d_test.e` (new) | ALL 15 CHECKS PASSED |
| `tests/quaids_iv_regression_golden_test.e` (print golden, with the O18 structure check and seven negative cases) | ALL 15 CHECKS PASSED; numeric golden bit-identical |
| `tests/quaids_pubtable_test.e` / `quaids_pubtable_ext_test.e` | ALL 42 / ALL 22 CHECKS PASSED |
| `tests/quaids_model_label_test.e` (O16) | ALL 19 CHECKS PASSED |
| `tests/quaids_exog_print_format_test.e`, `quaids_survey_test.e`, `quaids_exog_robust_test.e`, `quaids_robust_bootstrap_test.e` | ALL 25 / 19 / 16 / 17 CHECKS PASSED |
| 17 new guard scripts | each fails with its expected diagnostic |
| `tests/run_source_tests.ps1` (full: bootstrap, curvature, pubtable, TVP/sslib), rerun at `4d81bcf` | **PASS**: 64 test files with `ALL N CHECKS PASSED`, 142 guard diagnostics observed; `verify_sslib_pin.ps1 -Strict` PASS |
| `tests/run_examples_smoke.ps1`, rerun at `4d81bcf` | **PASS (17 examples)** |
| `verify_package_manifest`, `verify_public_api`, `verify_docs_consistency`, `verify_docs_quality` (after the last docs edit) | all PASS |
| `tests/package_public_api.e` / `package_public_api_core_only.e` (private package) | PASS / ALL CHECKS PASSED |
| `reissue_o18.py check` / `verify` | OK / `O18 verify OK at HEAD` (rebuilds every chain, A1 and T2 manifest from its kept copy, the D-C2.2 fifth issue from r4, and the golden structure; also runs the O16, D-C2.3 and D-C2.2 verifies at `177816f`) |
| `test_reissue_o18.py` | 23 tests OK (chain 10, D-C2.2 9, golden 4) |
| `test_reissue_o16.py` / `test_dc2_reissue_o17.py` (now pinned to `177816f`, overridable by `O16_TEST_REV`/`O17_TEST_REV`) | 11 tests OK / 14 tests OK |
| `reissue_o16.py verify --rev 177816f` | `O16 verify OK` |
| `dc2_reissue_manifest.py verify --rev 177816f` | `manifest OK ... (47 files; sidecar d9c45af1…)` |
| `dc2_reissue_manifest.py verify` at HEAD | FAILED, by design: the unchanged O17 tool knows issues 1-4 only and rejects the fifth; the fifth issue is checked by `reissue_o18.py verify` |
| `make_freeze_manifest.py --verify` (stock D-C2.2, working tree) | `MANIFEST OK (47 files)` |
| `a2_covariance/make_manifest.py --verify-prerun` | PRERUN FAILED, "an A1 re-issue" (now digest `8b632a49`). Expected, by design as under O16. |
| `tvp_boundary_inference_b3_v31/verify_b3_freeze.py` | `B3V31_FREEZE_FAIL unexpected content in results/`. Expected: already fails on `master`; not touched here. |

**Before the fix (detached worktree at `177816f`, the new tests copied
in):**

| Run | Result at `177816f` |
| --- | --- |
| `quaids_slutzky_legacy_test.e` (helper calls replaced by the old closed form, since the helper does not exist there) | 5 CHECKS FAILED: every asymmetric-gamma comparison with finite differences and the printed table; the symmetric cases pass |
| `quaids_stage_d_test.e` (bootstrap section removed, as the fields do not exist) | 1 CHECK FAILED: no warning on a non-converged fit |
| `quaids_pubtable_test.e` (stage D version) | FAIL: the notes check (SE type and tier) |
| G0 golden test with the O18 golden | FAIL: the output equals the old golden, not the new one |
| 17 new guard scripts | none shows its message: the row guards fail inside the estimator with a generic error, the test and setter guards print the old text, and the U8 weight and pubtable cases run with no error |

## Head

Code and freeze state: `659ea5d` on `ec78/stage-d-behaviour`
(commits `9f53efc`, `dc34b8a`, `4d81bcf`, `659ea5d`), with this record
committed on top. Not pushed; no PR; no merge.
`tests/gauss26_cfg_override/gauss.cfg` is unchanged on the branch.

## For stage E (breaking; not done here)

- U3: the `othnam` type. Declaring it `matrix` breaks callers:
  `aCtl.othnam = "";` into a `matrix` field fails with G0071 (checked
  with an isolated script).
- U12/U7: the `quaidsFull()` signature, `weight=` and argument order;
  keyword-only `weight=`/`clusterId=`; the scenario workflow's cluster
  default `des.psu`.
- U1: rename `quaidsWorkflowScenarioFit`, with a deprecated alias.
- U5: the `quaidsControlCreate()` default model (LA-AIDS), or `model=`.
- U15 (restrictions alias), U16 (field-name alignment), P1/P2 (namespace).
- E2 generator: `examples/example_data.src` is still freeze-hashed.
- `quaidsStabilityMultiStart`'s message still names the `homogenous`
  field. It is a descriptive field list in a PR-202-hashed file and was
  left alone.
- `quaidsscenario.src`'s own curvature check was not examined.
- The U8 check cannot see a permutation of the fit's weights (same
  effective n). A stricter check needs the fit's weight vector in
  `quaidsOut`, which is a new field.
