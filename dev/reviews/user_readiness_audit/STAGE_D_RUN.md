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
  `C:\tmp\staged_base`, removed at the end. After the review the base
  comparison is a script,
  [`stage_d_base/run_base_comparison.py`](stage_d_base/run_base_comparison.py),
  which creates that worktree, copies the stage D tests and every new
  guard script in, applies the two documented adaptations and runs them.

**Review round (2027-01-01).** An independent review of `177816f..b25bae7`
returned FIX FIRST with seven findings (2 high, 3 medium, 2 low). It
independently confirmed the `quaidsSlutzky` formula and the bootstrap
expansion. All seven are fixed on this branch (`b5ff6f4` and later); the
section [Review fixes](#review-fixes) lists them, and the tables below
describe the state after the fixes.

## Findings fixed

| ID | Done as | Test (fails at `177816f`, passes at head) |
| --- | --- | --- |
| D1 (API half) | Already done by O16 on master: `linear = 0, maxiter = 1` is labelled "Stone QUAIDS". Stage D only updates the `quaids.sdf` model comment to list it. | `tests/quaids_model_label_test.e` (O16), still 19/19. |
| U8 | `quaidsFit` stores its weight, normalized to sum to `nobs` and in fit order, as the new field `qOut.weightNorm` (ones when unweighted). `quaidsRobustFit` stops if `w` does not have `qOut.nobs` rows, or if its own weight, normalized the same way (no weight = ones), differs from `qOut.weightNorm`: the zero weights must be in the same rows, and each row must agree to `1e-10` times the larger of its two values (since the recheck; a global tolerance let a zero and a tiny weight swap). A rescaled copy of the fit's weight (including a `1e-160` scale), a constant weight on an unweighted fit, and no weight on a constant-weight fit are accepted, because the sandwich does not depend on them. `quaidsRobustFullFit` forwards its `weight` (default `0`), so it now stops on a weighted fit without `weight=`. Kish's n is scaled before squaring when every weight is below `1e-100`, and otherwise unchanged bit for bit. | Nine guard scripts: `robust_weighted_fit_no_weight`, `robust_unweighted_fit_with_weight`, `robust_different_weight`, `robust_rows_mismatch`, `robust_kish_collision` ((1,4,4) vs (2,2,5), equal Kish n), `robust_permuted_weight`, `robust_near_constant_weight` (1 +/- 5e-6), `robust_zero_weight_swap`, `robust_tiny_weight_swap` (both pass the global check at `0793ef3`), `robustfull_weighted_fit_no_weight`; none fires at base. `tests/quaids_stage_d_test.e` checks the accepted calls (matching, rescaled, `1e-160` scale, constant, constant-weight omission) give the same sandwich, `weightNorm`, and that `effN` does not depend on a `1e-160` scale (fails at base). |
| U13 | `quaidsFit`, `quaidsFull`, `quaidsHomogeneityTest`, `quaidsJointTest`, `quaidsQuadraticTest`: `print "ERROR - ..."; stop;` became `errorlog "<proc>: ..."; end;`. `quaidsQuadraticTest`'s existing refusal of an AIDS fit (`aCtl.linear = 1`, already checked at base) is now an `errorlog` message that names the switch. `quaidsFit` gains row-count guards for `prices`, `totexp` (T x 1), `intcpt` and `instr`; only a nonmissing scalar `0` is exempt (any other scalar, including `1` and missing, is refused), and `instr = 0` keeps its own IV-mode refusal. | Fifteen guard scripts (`quaidsfit_*` including the scalar `1`, scalar missing and T x 2 `totexp` cases, `quaidsfull_length_mismatch`, `*test_requires_*`); at base the row and scalar cases failed deep inside the estimator with a generic GAUSS error, the rest printed the old text. The existing `exog_instr_zero_iv_mode` guard still sees the IV-mode refusal. |
| U13 leftover | Messages that recommended setting `aCtl.homogenous` now name the setter `quaidsSetHomogeneity(aCtl, 0/1)`: the three tests, `quaidsTrendFit`, `quaidsCurvatureFit`/`quaidsCurvatureBootstrapFit`. | Guards `curvature_fit_requires_homogeneity` (ordinary fit) and `curvature_requires_homogeneity` (bootstrap); the trend guard expectation in `run_source_tests.ps1`. |
| P8 | History comments in `src/quaids.sdf` replaced by one-line field meanings. Comments only. | n/a (no behaviour); the manifests that hash `quaids.sdf` are re-issued. |
| U6 leftover (`quaidsSlutzky`) | `quaidsSlutzky()` assumed symmetric gamma. It now builds the direct compensated derivative per observation (`_quaidsSlutzkyEigObs`) and prints the eigenvalues of its symmetric part. It is self-contained (it does not call `quaidsslutzkyfit.src`), so a harness that includes only `quaidsslutzky.src` still compiles. | `tests/quaids_slutzky_legacy_test.e`, 14 checks: an independent share function and compensated central finite differences on asymmetric gamma (AIDS and QUAIDS), the printed table, the review's two-good example (the omitted `S[1,2]` term is `-0.0075`), and equality with the old form for symmetric gamma. 5 checks fail at base. |
| Stage C leftover: tier and convergence | `printQuaids` prints a 4-line warning before the tables when `qOut.converged /= 1` (no tier line; owner option A). `ptFromQuaids`/`ptModelFromQuaids` refuse a fit that did not converge, and `ptFromQuaids` notes the SE type and support tier. `ptModelFromQuaids` also exports exogenous fits (no `unam` row when `qOut.nu = 0`) and keeps full `GAMMA_<good>` names (native strings, not 8-character cells). | `tests/quaids_stage_d_test.e` (warning present and first on a non-converged fit, absent on a converged one; fails at base); `tests/quaids_pubtable_test.e` (notes, exogenous export, `GAMMA_Food`/`GAMMA_Footwear`; at base the notes check fails and the exogenous export stops); `tests/quaids_pubtable_names_test.e` (the long names on an IV fit only, so it runs to the end at base, where 2 of its 3 checks fail); guards `ptfromquaids_nonconverged`, `ptmodelfromquaids_nonconverged`. |
| Stage C leftover: bootstrap full basis (U11) | `quaidsRobustBootOut` gains `bestB`, `bestV`, `bestSE` (additions at the end of the struct), filled through `quaidsRobustBootstrapCovariance` when at least two replicates completed; otherwise `bestB = qOut.bestB` and `bestV`/`bestSE` are missing (`seBoot` is already missing for one draw: `stdc` of one row returns missing values). | `tests/quaids_stage_d_test.e`: the fields equal `quaidsRobustBootstrapCovariance`, unweighted and weighted; `bestV` also equals a direct reference, the covariance (B - 1 denominator) of every draw reconstructed in the full basis from the adding-up and homogeneity restrictions, written in the test, not through `_quaidsRobustExpansionT`; a one-draw run returns `bestB = qOut.bestB` with `bestV`, `bestSE` and `seBoot` missing. The fields do not exist at base. |

The docs that described the old behaviour were updated: the
command-reference pages of `quaidsSlutzky`, `quaidsSlutzkyFit`,
`quaidsRobustFit`, `quaidsRobustFullFit` (its default `weight = 0` now stops on a weighted fit), `quaidsRobustBootstrapFit`,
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
| U8 guard and `weightNorm` | Only `aids_direct_lm/quaidsdirectcov_test.e` calls `quaidsRobustFit`, on an unweighted fit with its own full sample, so unchanged. The D-C2.4 harness has its own sandwich (`dc2_lib.src`). `weightNorm` is a new field at the end of `quaidsOut`; no file in the repository saves or loads a struct (`savestruct`/`loadstruct`), and the only frozen `quaidsRobustFit` caller passes a `quaidsFit()` result, which has the field. | None. Re-issue. |
| Kish n scaling | Only when every weight is below `1e-100`; otherwise bit-identical. The G0 numeric golden dumps `effN` for 24 weighted fits and stays bit-identical (an unconditional rescaling, tried first, changed those values in the last bits and failed it, so it was not kept). The only weighted frozen `quaidsFit` caller, `dc4_4_validation/timing_h10000.e`, uses ordinary weights. | None. Re-issue. |
| U13 errors and row guards | Error paths only. A case-insensitive scan of every driver under `dev/experiments` and `dev/prototypes` finds 164 files calling `quaidsFit`, always with matrix or scalar-0 shifters and instruments (no other scalar). `quaidsfit_anderson_prototype.src` has its own `ERROR -` copy and its own copy of `quaidsFit`, unaffected. The G0 numeric golden (28 IV fits, 260958 values, every field) stays bit-identical. | None. Re-issue. |
| `printQuaids` warning | **The D-C2.3 G0 print golden** depends on it: two of its five fits do not converge. | Asked the owner; option A: keep the old golden, re-issue additions only (below). |
| pubtable guards, notes, names | No harness calls `ptFromQuaids`/`ptModelFromQuaids`. | None. Re-issue (A1 hashes only core files; the pubtable file is hashed by the whole-tree D-C2.2 manifest). |
| Bootstrap fields | Additions to `quaids.sdf`; no harness builds `quaidsRobustBootOut`. | None. Re-issue. |
| P8 and other comments | Comments only (`quaids.sdf`, `quaidsslutzkyfit.src`, `quaidspost.src`, `pubtable_quaidsext.src`). | None. Re-issue. |
| D-C2.4 drivers | Screened case-insensitively (string literals and comments removed) against the directly changed procedures plus every `src` procedure that calls one, transitively: 38 names at head, including the legacy `quaids()` wrapper (it calls `printQuaids` and `quaidsSlutzky`), `quaidsRobustFullFit`, the workflows and the scenario procedures. The drivers call only allow-listed compatible procedures, each with its exact call count and reason, and (since the recheck) each driver with allow-listed calls must equal its BASE content and each allowed call, arguments included, must be the BASE call: `dc2_lib.src` `quaidsFit` x2, `_quaidsAuxIVFit` x1 (refits `quaidsFit`), `_quaidsNormalizeWeight` x1 and `quaidsWeakIVFit` x1 (both with weight 0, whose branch is unchanged); `dc2_prereq.e` `quaidsFit` x2. Every `quaidsFit` call uses the fit's own consistent, unweighted sample, where the new guards pass and no estimate changes. The earlier claim that no driver calls a changed procedure was wrong: it missed these `quaidsFit` calls (the reviewer's finding 3). The shadowing screen's only added name is `_quaidsSlutzkyEigObs`. | None. |

## Re-issues (O18)

Tool `dev/experiments/o18_stage_d_behaviour/reissue_o18.py`, tests
`test_reissue_o18.py`, decision row O18 in `dev/ROADMAP.md`. The tool
imports the frozen D-C2.3 tool, `reissue_o16.py` and
`dc2_reissue_manifest.py` unchanged.

- Every changed `src` file is pinned: git blob id and LF sha256 at
  `177816f` and at head (13 files; `quaidsutil.src` since the review).
  `check` refuses any other content.
- D-C2.3 chain, A1 and T2 (anderson, d1, sym, d2, prerun, d5, a1, t2,
  t2prerun): each manifest is re-issued with only the pinned hashes
  changed; the pre-O18 manifest is kept as `<stem>.pre-o18.json` (`sym`
  as `SYM_FREEZE_MANIFEST.v4.json`, T2 under `kept/`). The chain pins are
  `quaids.sdf`, `quaids.src`, `quaidsslutzky.src`, `quaidsutil.src` and (A1)
  `quaidsrobust.src`.
- **Verification (after the review).** `verify` no longer trusts any field
  of the committed record. It finds the authorized revision from git
  history (the parent of the last commit that changed a re-issued
  manifest), checks that the re-issue preconditions hold there, rebuilds
  the complete O18 issue of every manifest from the manifests and sources
  at that revision, the pins and the approved decision and date (pinned in
  the tool; `reissue` refuses any other), and compares each manifest and
  sidecar byte for byte. Before the review it appended the candidate
  record after checking selected keys, so forged `linesDeleted`,
  `frozenBase`, `hashForm`, `decision`, `gitHead`, `checkedRevision`,
  `reach` or `provenance` values passed, as did a D-C2.2 sidecar with the
  right digest and a wrong file name.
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

The first re-issue (`659ea5d`, at `4d81bcf`) was withdrawn by the review
fix commit `b5ff6f4`: every manifest and sidecar was restored to its
`177816f` content and the kept copies removed, so no record of it remains
in the manifests. The pins were refreshed (`0d4d3ba`) and the manifests
re-issued through the fixed tool (`reissue_o18.py reissue`, on a clean
tree at `0d4d3ba`, committed as `4c16c0c`):

| Manifest | Entries re-issued | Digest before -> after |
| --- | --- | --- |
| anderson (`convergence-anderson/FREEZE_MANIFEST.json`) | 4 | `e9fbbc62` -> `e39ec684` |
| d1 (`pr202_stability_d1/MANIFEST.json`) | 4 | `f877799a` -> `e7a3bdb8` |
| sym (`aids_direct_lm/symmetry/SYM_FREEZE_MANIFEST.json`) | 4 | `7d73150c` -> `adb5ac27` |
| d2 (`pr202_stability_d2/FREEZE_MANIFEST.json`) | 6 | `8bda4040` -> `9819b440` |
| prerun (`pr202_stability_d5/PRERUN_MANIFEST.json`) | 7 | `70afdb7e` -> `696ead46` |
| d5 (`pr202_stability_d5/MANIFEST.json`) | 7 | `44405850` -> `e9d5f593` |
| a1 (`a1_covariance/FREEZE_MANIFEST.json`) | 8 | `ecc5c449` -> `1e01f0a0` |
| t2 (`tvp_speed_t2/FREEZE_MANIFEST.json`) | 4 | `52e9e8b2` -> `d964446a` |
| t2prerun (`tvp_speed_t2/PRERUN_MANIFEST.json`) | 1 | `8499212d` -> `327f5197` |
| D-C2.2 (`dc2_size_power_d2/FREEZE_MANIFEST.json`) | fifth issue | sidecar `d9c45af1` -> `a6a1759f` |

The D-C2.3 no-shadowing screen reports `quaidsSlutzky` as an added
definition in `quaidsslutzky.src`; it is the same procedure redefined in
place (defined there at `177816f`), and the tool accepts it only for a
pinned file. The D-C2.4 driver screen finds only `_quaidsSlutzkyEigObs`
added, and the drivers call only the allow-listed compatible procedures
(see the reach table).

## Review fixes

| # | Severity | Finding | Fix |
| --- | --- | --- | --- |
| 1 | High | U8 weight identity: equal Kish n does not prove equal weights ((1,4,4) vs (2,2,5), a row permutation, a near-constant weight as unweighted), and direct squaring mis-handles tiny scales. | `qOut.weightNorm` (new `quaidsOut` field: the normalized fit weight, in fit order, ones when unweighted); `quaidsRobustFit` compares normalized weights elementwise at `1e-10` relative, absent = ones; Kish n scaled before squaring when every weight is below `1e-100` (only there: an unconditional rescaling changed the frozen G0 numeric golden's `effN` in the last bits). Guards `robust_kish_collision`, `robust_permuted_weight`, `robust_near_constant_weight`; in-process checks for the `1e-160` scale and constant-weight omission. Adding the field breaks nothing: no file saves or loads a struct, and only `quaidsFit()` results reach `quaidsRobustFit` (`package_public_api.e` and the full suite pass). |
| 2 | High | The O18 verifier appended the candidate record verbatim after checking selected keys. | The complete expected record and sidecar are rebuilt from the authorized revision (from git history), the pins and the approved decision and date, and compared byte for byte; forged-record tests on the terminal manifests (A1 `linesDeleted`, `frozenBase`, `hashForm`, `provenance`; T2 pre-run `decision`, `gitHead`, `reach`, an extra field; D-C2.2 `decision`, `checkedRevision`, `reach`, `provenance`; digest followed by `wrong.json` on both families). The test named for forged deletions, which changed `blob`, is now `test_record_entry_blob_forged`, and `test_a1_lines_deleted_forged` changes `linesDeleted`. |
| 3 | Medium | The D-C2.4 reach screen was case-sensitive, missed the legacy `quaids()` wrapper and indirect entry points, and the "no driver calls a changed procedure" claim overlooked `quaidsFit`. | Case-insensitive call-graph closure over `src` (38 names), string literals and comments removed, with an allow-list of the compatible driver calls (exact counts and reasons). Negative tests: upper-case `QUAIDSSLUTZKY`, a `quaids()` call, a `quaidsRobustFullFit` call, an extra `quaidsFit` call, and a name inside a string (not a call). The claim above is corrected. |
| 4 | Medium | Any scalar `intcpt`/`instr` (including `1` and missing) skipped the row guards. | Only a nonmissing scalar 0 is exempt; `instr = 0` keeps its IV-mode refusal. Guards for scalar `1` and missing `intcpt` and `instr`, and a T x 2 `totexp`. |
| 5 | Medium | `quaidsRobustFit`'s parameter list still described the silent unweighted sandwich; the CHANGELOG said `quaidsRobustFullFit` was unaffected; an obsolete test comment; the U13 row called the AIDS refusal new. | Both pages and the CHANGELOG describe the elementwise check, the accepted rescaled and constant cases, the tolerance, the messages and the wrapper's new stop; the obsolete comment is removed; the U13 row now says the AIDS refusal already existed and only its message changed. Guard `robustfull_weighted_fit_no_weight`. |
| 6 | Low | No evidence for the one-draw bootstrap branch; the bootstrap checks reused the production helper. | A `B = 1` run checks `bestB = qOut.bestB` and missing `bestV`, `bestSE` and `seBoot` (`stdc` of one row returns missing values, so no extra guard was needed); a direct reference rebuilds every draw in the full basis from the adding-up and homogeneity restrictions and checks `bestV` against their covariance. |
| 7 | Low | No assertion for the ordinary curvature homogeneity message; no isolated base result for the long pubtable names. | Guard `curvature_fit_requires_homogeneity`; `tests/quaids_pubtable_names_test.e` (IV fit only) fails 2 of 3 at base; the base comparison is now the reproducible script `stage_d_base/run_base_comparison.py`. |

### Recheck (of `0793ef3`)

The recheck resolved five findings and left two partial, fixed in `d1dee2e`:

| # | Finding | Fix |
| --- | --- | --- |
| 1 (U8) | One global tolerance (`1e-10` times the largest weight) let a zero and a tiny positive weight swap rows and still pass. | The zero weights must be in the same rows, and each row's absolute difference must be at most `1e-10` times the larger of its two magnitudes. Guards `robust_zero_weight_swap` (100, 0, 5e-9 vs 100, 5e-9, 0) and `robust_tiny_weight_swap` (100, 1e-9, 5e-9 vs 100, 5e-9, 1e-9); both print "guard did not fire" at `0793ef3`. `quaids_stage_d_test.e` checks that a rescaled weight with zeros in the same rows is accepted with the same sandwich. |
| 2 (reach) | The allow-list checked call counts only, so a same-count argument change passed (`_quaidsNormalizeWeight(0, ...)` to `seqa(1, 1, nobs)` at `dc2_lib.src:302`). | A driver with allow-listed calls must equal its BASE content (LF), and each allowed procedure's calls, arguments included (whitespace collapsed, case-insensitive), must equal BASE's. Negative tests `test_same_count_argument_substitution` and `test_allow_listed_driver_other_change`. |

Because `src/quaidsrobust.src` changed, the O18 issue was withdrawn again in
`d1dee2e` (manifests restored to their `177816f` content, kept copies
removed), the pin refreshed (`2cac67c`) and every manifest re-issued through
the verifier (`a41991f`).

## Test results

All GAUSS runs used the private cfg and the private package copy (which
matches `src/` and `package.json` byte for byte). The code under test is
`2cac67c` (the recheck fixes `d1dee2e` plus the pin); `a41991f` changes
only manifests, sidecars and kept copies, and the later commit only the
records.

Earlier rounds, for the record: the first full run (at `9f53efc`) found
that a raw-sum weight check rejected a constant and a rescaled weight
(fixed in `dc34b8a` with a Kish-n check, which the review then showed to
be too weak; finding 1) and that `quaids_exog_print_format_test.e`
expected the banner before the new warning. The first run of the new
O18 negative tests after the review showed 18 tampered cases passing:
the tool's `install()` cleared the blob cache that the tests substitute
into, so the rebuilt comparison read the real blobs; it now clears the
cache only when switching configuration, and D-C2.2's sidecar is also
checked against the committed manifest itself.

| Run | Result at head |
| --- | --- |
| `tests/quaids_stage_d_test.e` | ALL 24 CHECKS PASSED |
| `tests/quaids_slutzky_legacy_test.e` | ALL 14 CHECKS PASSED |
| `tests/quaids_iv_regression_golden_test.e` (print golden with the O18 structure check and seven negative cases; numeric golden) | ALL 15 CHECKS PASSED; numeric golden bit-identical |
| `tests/quaids_pubtable_test.e` / `quaids_pubtable_names_test.e` | ALL 42 / ALL 3 CHECKS PASSED |
| 29 stage D guard scripts (17 before the review, 10 added, 2 in the recheck) | each fails with its expected diagnostic |
| `tests/run_source_tests.ps1` (full: bootstrap, curvature, pubtable, TVP/sslib) at `a41991f` | **PASS**: 65 test files with `ALL N CHECKS PASSED`, 154 guard diagnostics observed; `verify_sslib_pin.ps1 -Strict` PASS |
| `tests/run_examples_smoke.ps1` at `a41991f` | **PASS (17 examples)** |
| `verify_package_manifest`, `verify_public_api`, `verify_docs_consistency`, `verify_docs_quality` | all PASS |
| `tests/package_public_api.e` / `package_public_api_core_only.e` (private package) | PASS / ALL CHECKS PASSED |
| `reissue_o18.py check` (before the re-issue) / `verify` | OK / `O18 verify OK at HEAD` (rebuilds every record and sidecar from the authorized revision `2cac67c`; also the O16, D-C2.3 and D-C2.2 verifies at `177816f`) |
| `test_reissue_o18.py` | 45 tests OK (chain 19, D-C2.2 22, golden 4) |
| `test_reissue_o16.py` / `test_dc2_reissue_o17.py` (pinned to `177816f`) | 11 tests OK / 14 tests OK |
| `reissue_o16.py verify --rev 177816f` | `O16 verify OK` |
| `dc2_reissue_manifest.py verify --rev 177816f` | `manifest OK ... (47 files; sidecar d9c45af1…)` |
| `dc2_reissue_manifest.py verify` at HEAD | FAILED on the branch: the O17 tool knew issues 1-4 only, and the fifth was checked only by `reissue_o18.py verify`. Since the post-merge fix it defers the fifth issue (see below) and passes |
| `make_freeze_manifest.py --verify` (stock D-C2.2, working tree) | `MANIFEST OK (47 files)` |
| `a2_covariance/make_manifest.py --verify-prerun` | PRERUN FAILED, "an A1 re-issue" (now digest `1e01f0a0`). Expected, by design as under O16. |
| `tvp_boundary_inference_b3_v31/verify_b3_freeze.py` | `B3V31_FREEZE_FAIL unexpected content in results/`. Expected: already fails on `master`; not touched here. |

**Before the fix** (`stage_d_base/run_base_comparison.py`, worktree of
`177816f` with the stage D tests and every new guard copied in; the two
adaptations are documented in the script):

| Run | Result at `177816f` |
| --- | --- |
| `quaids_slutzky_legacy_test.e` (helper calls replaced by the old closed form) | 5 CHECKS FAILED: every asymmetric-gamma comparison with finite differences and the printed table |
| `quaids_stage_d_test.e` (HEAD-ONLY blocks removed: `weightNorm` and bootstrap fields) | 2 CHECKS FAILED: no warning on a non-converged fit; `effN` changes with a `1e-160` weight scale |
| `quaids_pubtable_test.e` | FAIL: the notes check; then stops at the exogenous export (`ptModelSetNames: termNames must contain 9 labels.`) |
| `quaids_pubtable_names_test.e` | 2 CHECKS FAILED: `GAMMA_Food` and `GAMMA_Footwear` are cut to 8 characters |
| `quaids_iv_regression_golden_test.e` | 1 CHECK FAILED: the output equals the old golden, not the O18 one |
| 27 stage D guard scripts (the two recheck guards: run at `0793ef3`, where neither fires) | none shows its expected message |

## Head

Code and freeze state: `a41991f`, plus the records
in the commit that adds this section (`ec78/stage-d-behaviour`). Not
pushed; no PR; no merge. `tests/gauss26_cfg_override/gauss.cfg` is
unchanged on the branch.

## Post-merge fix (after the PR #55 squash merge)

PR #55 was squash-merged as `4e447ab`, and the branch was deleted. On a
fresh clone of master, three things failed:
- `reissue_o18.py verify`: no expected issue could be built for the nine
  chain manifests, and the D-C2.2 manifest and sidecar were not the
  expected fifth issue;
- the stock `dc2_reissue_manifest.py verify` and `check`;
- `test_reissue_o18.py`, which took more than 10 minutes.

**Cause (reproduced on a fresh clone of `origin/master`, `core.autocrlf=true`).**
- The verifier took its authorized revision from git history: the parent
  of the last commit that changed a re-issued manifest. On the branch that
  was `2cac67c`, the pin commit, and every O18 record names it (`gitHead`,
  D-C2.2 `checkedRevision`). After the squash, the last such commit is
  `4e447ab`, whose parent is `177816f`. There the sources are unchanged, so
  nothing could be re-issued, and the D-C2.2 record was rebuilt with
  `checkedRevision` `177816f` (`ca1bed15…` instead of the committed
  `856e4443…`). Neither `core.autocrlf` nor other local git state plays a
  part; the failure depends only on which commits exist.
- The stock O17 tool knew issues 1-4 only, so the fifth issue failed there
  (already on the branch, as recorded above). The claim that the stock
  verify and check were OK held only at `--rev 177816f`.
- Slowness: the imported tools ran one `git show` subprocess per blob,
  about 11 800 of them at roughly 30 ms each. The verify took 5.5 minutes,
  and the tests rebuilt it many times.

**Fix (`ec78/o18-postmerge-fix` from `4e447ab`; no manifest, record,
protocol or result changes).**
- `reissue_o18.py` rebuilds from the *authorized state*: `BASE`'s tree
  with exactly the 13 pinned blobs substituted. This is a commit made in a
  private temporary object directory, with the repository's objects as an
  alternate, so nothing is written to the repository. It needs only
  `177816f` and the pinned blobs, which are in master's tree since
  `4e447ab`.
- `2cac67c` is pinned in the tool as `RECORDED_REVISION`: the text the
  records carry. It is never read, and a forged `gitHead` or
  `checkedRevision` still fails.
- Proof that the two rebuilds agree: in a workspace that still has
  `2cac67c`, the chain and D-C2.2 rebuilds from `2cac67c` and from the
  authorized state are byte-identical for all ten manifests and sidecars.
  The two trees differ in 63 paths, none of which any of these manifests
  hashes.
- Git transport: the imported tools' `git()` (their files are unchanged)
  is replaced by one `git cat-file --batch`/`--batch-check` process plus
  memoized read-only commands. A test checks that it returns the same bytes
  as `git show` / `git rev-parse`.
- The stock `dc2_reissue_manifest.py` defers when the fifth `reissues`
  record is the O18 one (its `stage` is `O18` and its `tool` is
  `reissue_o18.py`; this record in the D-C2.2 chain is the key):
  - `verify` checks issues 1-4 at `177816f` with its own logic, then calls
    `reissue_o18.py` `dc22_verify`;
  - `check` defaults to that issue and calls `dc22_state` (entry hashes,
    src/ tree, pins, reach);
  - `--issue 2/3/4` are unchanged.
- New tests:
  - stock deferral: passes, a forged fifth record fails, a changed entry
    fails, and no deferral happens without the O18 record;
  - the authorized state is `BASE` plus the pins;
  - no git call names the recorded revision;
  - a missing pinned blob is reported;
  - cat-file returns the same bytes as `git show`.

**Squash simulation.** A fresh clone of `origin/master` with the branch
squashed onto `4e447ab`, the branch ref deleted and its objects pruned (so
neither `2cac67c` nor any branch commit exists):

| Run | Result |
| --- | --- |
| `reissue_o18.py verify` | `O18 verify OK at HEAD` (8.6 s) |
| `dc2_reissue_manifest.py verify` / `check` | `manifest OK ... at HEAD (... fifth issue O18, verified by reissue_o18.py)` / `check OK` |
| `dc2_reissue_manifest.py check --issue 5 --rev 177816f` / `check --issue 4` at HEAD | FAILED / FAILED, as they should |
| `test_reissue_o18.py` | 54 tests OK in 21 s (before: 45 tests, 357 s on the branch, more than 10 min on a fresh clone) |
| `test_reissue_o16.py` / `test_dc2_reissue_o17.py` | 11 OK (141 s) / 14 OK (145 s); these are O16/O17 tools with their own transport, not changed here |
| `reissue_o16.py verify --rev 177816f`, `dc2_reissue_manifest.py verify --rev 177816f`, `make_freeze_manifest.py --verify` (D-C2.2) | OK, OK, `MANIFEST OK (47 files)` |
| `a3_comparison/verify_manifests.py` (20 verifiers) | 13 OK. The 7 failures are the same at `177816f`, run in the same way on a clone: `a2` pre-run, the `convergence-anderson` stock verify (`MISMATCH tests/quaidsfixtures.src`), the `dc2_size_power_d4` pre-run, the T2 `--prerun-verify` and final manifest, `verify_b3_freeze` v31 and `sym_analyze.py verify-manifest`. None is caused by stage D, and they are not touched here |

**Review of `7a3dbd0` (FIX FIRST, two findings in the stock deferral), fixed
in `3d786e3`:**

| # | Severity | Finding | Fix |
| --- | --- | --- | --- |
| 1 | High | The stock `check` trusted the candidate. It dispatched on the candidate's record, and `dc22_state` took the file list and digests from the same candidate. A fake fifth record (only `stage` O18 and the tool) with an empty `files` map and a recomputed sidecar passed `check`. | `dc22_state` derives the expected 47-entry map from the fourth issue at BASE (authenticated by its digest) plus the 13 pins, and rejects missing, extra and rehashed entries. The stock `check` for issue 5, whether by default or with `--issue 5`, runs the complete `dc22_verify`, so a forged record can neither trigger nor satisfy a weaker check. |
| 2 | Medium | The stock `verify` returned through the O18 branch before it checked the retained copies, so deleting `FREEZE_MANIFEST.r3.json` passed. | `dc22_verify` requires `FREEZE_MANIFEST.v1/r1/r2/r3.json` at REV to equal the BASE copies byte for byte (LF), as r4 already was. |

Tests (`test_reissue_o18.py`, now 62):
- the fake record with empty files (default dispatch and `--issue 5`);
- a dropped entry, an extra entry, and an unpinned change with an updated
  digest;
- r3 deleted, all retained copies hidden, and r1 altered;
- the retained copies unchanged (passes).

The reviewer's two commit-level probes (scratch script `probe.py`, in
scratch clones):

| Probe | At the `7a3dbd0` squash | At the `3d786e3` squash |
| --- | --- | --- |
| fake O18 record, empty `files`: stock `check` / `check --issue 5` / `verify` | exit 0 / exit 0 / exit 1 | exit 1 / exit 1 / exit 1 |
| `FREEZE_MANIFEST.r3.json` deleted: stock `verify` / `check` | exit 0 / exit 0 | exit 1 / exit 1 |
| clean: stock `verify` / `check` | exit 0 / exit 0 | exit 0 / exit 0 |

On the new squash clone (branch commits and `2cac67c` absent):
- `reissue_o18.py verify`: OK;
- `test_reissue_o18.py`: 62/62 OK in 42 s;
- `test_reissue_o16.py`: 11/11 OK;
- `test_dc2_reissue_o17.py`: 14/14 OK.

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
- The U8 row check does not prove that `w`, `prices` and `totexp` are the
  fit's own rows (the weight check now does compare the weights
  elementwise, in fit order).
