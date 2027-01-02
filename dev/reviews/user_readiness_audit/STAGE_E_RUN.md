# Stage E run record: renames and signature changes (0.8.0)

Branch `ec78/stage-e-renames`, rebased onto `master` `67f4808` (stage D
merged as PR #55, then the O18 post-merge fix PR #56). Committed, not pushed, no PR, no merge. Owner decision O19
(`dev/ROADMAP.md`). Scope: the REPORT.md staging plan's stage E (U1, U7,
U5, U3, U15, U16, P1/P2) plus the stage E list in `STAGE_D_RUN.md` (the
`othnam` type, the `quaidsFull` signature).

## Renames and signature changes

Every old name, control member and signature keeps working until
**1.0.0** (the report's "deprecate in 0.8 and remove at 1.0"). Deprecated
procedures give the same results and output as before, plus a one-time
notice:
`NOTE: <old>() is deprecated and will be removed in 1.0.0; use <new> instead (shown once per session).`
(`_quaidsDeprecated`/`_quaidsNoticeOnce` in `src/quaidsutil.src`; a
session-global list of the keys already shown). The new names are the
documented ones; the old ones are in the Deprecated sections of
`docs/COMMAND_REFERENCE.md` (with a migration table), `CHANGELOG.md` and
`docs/public-api.json` (`compatibility_procedures`,
`deprecated_internal_aliases`, `deprecated_fields`, `deprecated_signatures`).

| Finding | Old | New | Deprecation |
| --- | --- | --- | --- |
| U5 | `quaidsControlCreate()` with its iterated-QUAIDS default | `aCtl = quaidsSetModel(quaidsControlCreate(), "la-aids")` (`"aids"`, `"stone-quaids"`, `"quaids"`) | `quaidsControlCreate()` unchanged, zero-argument and silent; its default model becomes `"la-aids"` in 1.0.0 (docs only). See "Finding during the run". |
| P1 | `getDefaultQuaidsControl()` | `quaidsControlCreate()` | notice, same struct |
| U15 | `quaidsSetHomogeneity(aCtl, 1/0)`, `quaidsGetHomogeneity(aCtl)` | `quaidsSetRestrictions(aCtl, "homogeneity+symmetry"/"none")`, `quaidsGetRestrictions(aCtl)` | notice, same setting; error messages of the tests, `quaidsTrendFit` and curvature name the new setter |
| U3 | `aCtl.othnam` (a `string` field that could never hold names) | `quaidsSetControlNames(aCtl, goodNames, shifterNames=0, instrNames=0)` and the new `quaidsControl` fields `goodNames`/`shifterNames`/`instrNames` | `othnam` stays `string`, so `aCtl.othnam = ""` still compiles (a `matrix` field rejects it, G0071). A non-empty value, which crashed with G0053 at BASE, is now **mapped**: when the new name field is unset, the fit splits `othnam` on spaces, commas and tabs into the shifter, good and instrument names in that order (the order the name block prints), each cut to 8 characters, and prints a one-time notice naming `quaidsSetControlNames`. Too few names, or duplicates, is an error naming the setter. A set `goodNames`/`shifterNames`/`instrNames` takes precedence over `othnam`. |
| U12 | `quaidsFull(data, s, p, x, z, e, aCtl)` | `quaidsFullFit(data, s, e, p, x, z, aCtl, weight=0)` | notice, body unchanged |
| U12 | `quaidsFullFit`/`quaidsFullData` stage C order `(data, s, p, x, z, e, ...)` | `(data, s, e, p, x, z, ...)` | **no alias**: added in stage C, never released, reordered in place |
| U1 | `quaidsWorkflowScenarioFit(...)` | `quaidsWorkflowWelfareFit(...)` | alias with notice, same arguments and result |
| U7 | `quaidsSurveyWorkflowFit(..., aCtl, wt)` positional | `quaidsSurveyWorkflowFit(..., aCtl, weight=wt, clusterId=0)` | positional still binds (no notice possible); a missing weight on more than one row is now an error |
| U7 | `quaidsScenarioWorkflowFit(...)` without `clusterId=` and `des.psu` set | `clusterId=des.psu` (CR1) or `clusterId=0` (HC1) | still HC1 as before, plus a one-time note that the default clusters on `des.psu` from 1.0.0; a string `clusterId` is an error |
| U16 | `eOut.testValid`, `testReason`, `stat`, `pval`, `df`, `robustValid`, `robustType`, `robustStat`, `robustPval`, `robustReason` | `eOut.endogTestValid`, ... `endogRobustReason` (new fields at the end of `quaidsEndogOut`) | both filled, same values; a field read cannot print a notice |
| P1 | `quaidsElas_()` | `quaidsElasFit()` | notice added (already deprecated) |
| P2 | `quaidsScenarioCompare`, `quaidsScenarioReplicateFit`, `quaidsScenarioBootstrapFit`, `printQuaidsScenarioCompare` (internal, installed without underscore) | `_quaidsScenarioCompare`, ... | aliases with the old signatures and a notice naming the internal name |

Kept as they are: `quaidsElas()` (console convenience), the
already-deprecated `aCtl.homogenous`, the TVP control's own `othnam`
(a `matrix` field), `quaidsSurveyDesignCreate(weight)` and
`quaidsWeightedQuantileGroups(y, weight, k)` (the weight is their main
input, not an option; every other public `weight`/`clusterId` is already
a keyword).

## Finding during the run: no keyword on `quaidsControlCreate`

The first implementation gave `quaidsControlCreate` a `model=""` keyword.
The first full suite run failed 14 test files, all with
`error G0159 : Wrong number of parameters 'quaidsControlCreate' expected 1 argument, received 0`:
they use the old spelling `aCtl = quaidsControlCreate;` without
parentheses, and GAUSS does not allow that for a procedure with a
keyword parameter. Three of them are frozen (`quaids_dgp_test.e` is
hashed by D-C2.3, and the `pr202_stability_d3` and `aids_direct_lm`
evidence tests). So `quaidsControlCreate()` keeps its empty parameter
list and the model choice is the setter `quaidsSetModel()` (parallel to
`quaidsSetRestrictions`). The O19 tool now checks that every changed
signature is on an expected list and that no frozen file names one of
those procedures without parentheses. The gotcha is in `CLAUDE.md`.

## Frozen evidence (reach analysis, O19)

`dev/experiments/o19_stage_e_renames/reissue_o19.py`, modelled on the
fixed O18 verifier (imports `reissue_o18.py`, and through it the frozen
D-C2.3 tool and `dc2_reissue_manifest.py`, unchanged):

- **Pins.** Fifteen `src/` files, content-pinned on both sides (blob and
  LF SHA-256 at BASE `67f4808` and after). No `src/` file added.
- **Anchoring (squash-safe).** Every rebuild and verify uses the
  *authorized state*: BASE `67f4808` (on master) plus the fifteen pinned
  blobs, built as a private commit in a temporary object directory. The
  revision the records name (`RECORDED_REVISION`, `68d567d`) is text
  compared with the records and never read, so the branch commits can be
  squashed or dropped. The O18 verify runs at BASE `67f4808`, as PR #56
  does on master (O18 from `177816f` plus its pins). No branch-only
  commit or extra ref is needed. Git reads use O18's `cat-file`
  transport; the full verify takes about 20 s.
- **D-C2.4 harness screen.** The changed procedures are derived from the
  pinned bodies (comments and strings stripped) and must equal the tool's
  list. Their transitive `src` callers are added, case-insensitively. The
  only calls allowed: `dc2_lib.src` `quaidsFit` x2, `_quaidsAuxIVFit`,
  bare `quaidsControlCreate()`; `dc2_prereq.e` `quaidsFit` x2, bare
  `quaidsControlCreate()`. Each has an exact count and is compared with
  BASE including its arguments. The twelve new definitions do not occur
  in the frozen set.
- **Frozen callers.** The scan covers every `.e`/`.src`/`.inc` under
  `dev/experiments` and `dev/prototypes` and every manifest-hashed
  `tests/`/`examples/` file, case-insensitively, with comments and
  strings stripped:
  - every `quaidsControlCreate` call is bare;
  - no frozen file sets a `quaidsControl` `othnam` to anything but `""`
    (so the new mapping and its notice reach no frozen run; the TVP
    control's own matrix `othnam` is set in
    `tvp_p6_scale/p6_fit_body.inc` and `tests/quaidstvpfit_test.e`,
    allow-listed);
  - the new control fields are never named;
  - no changed-signature procedure is named without parentheses.
- **Calls of renamed or re-signed names.** Only these are allowed:
  - `dev/experiments/dc4_4_validation/timing_h10000.e`:
    `quaidsScenarioWorkflowFit` without `clusterId` and
    `quaidsScenarioReplicateFit`. It is a descriptive timing run; no gate
    compares its output, and `reference_rerun_hashes.txt` covers only the
    R1/R2 Python references. If rerun, it gives the same numbers and
    prints the clusterId note and one deprecation notice.
  - the hashed `tests/quaids_exogenous_test.e`: `quaidsFull` x3,
    `quaidsWorkflowScenarioFit`, and `quaidsSurveyWorkflowFit` with a
    positional weight. Same results; it prints notices, which no check
    compares. It passes: 52 checks.
- **G0 print golden.** Unchanged; it must stay the O18 golden, blob for
  blob. The bare `quaidsControlCreate()` that `tests/quaidsg0print.src`
  calls inside the capture prints nothing.
- **No frozen result or gate changes and no frozen protocol was edited,**
  so nothing needed an owner stop.

**Re-issues** (`fc6dfac`, `reissue_o19.py reissue` at `68d567d`, built
from the authorized state; the pre-rebase issue was discarded):

| Manifest | Old | New | Kept copy |
| --- | --- | --- | --- |
| convergence-anderson | `2cce974c` | `978213d4` | `FREEZE_MANIFEST.pre-o19.json` |
| pr202 d1 | `db7c5549` | `ac4a39fe` | `MANIFEST.pre-o19.json` |
| symmetry | `9447dda9` | `15a2f560` | `SYM_FREEZE_MANIFEST.v5.json` |
| pr202 d2 | `10ab6214` | `0f5d7a47` | `FREEZE_MANIFEST.pre-o19.json` |
| pr202 d5 pre-run | `356963eb` | `5d605b55` | `PRERUN_MANIFEST.pre-o19.json` |
| pr202 d5 | `6ba29f22` | `b35cb480` | `MANIFEST.pre-o19.json` |
| A1 | `b3868f2b` | `620bdfa4` | `FREEZE_MANIFEST.pre-o19.json` |
| TVP T2 / T2 pre-run | `32b023ec` / `96c2f6bb` | `2096bcec` / `d8e6bfe4` | `o19_stage_e_renames/kept/` |
| D-C2.2 (sixth issue) | `856e4443` | `95c22937` | `FREEZE_MANIFEST.r5.json` |

**Rebase.** The first issue was built on `4e447ab` and ran O18 at the
stage D branch head `0eb1a31`, a branch-only commit. After PR #56 the
branch was rebased onto `67f4808` and the whole O19 issue rebuilt from
the authorized state above, so nothing depends on `0eb1a31`.
`test_reissue_o18.py` defaults to `67f4808` (`O18_TEST_REV`). The
pre-rebase branch is kept locally as `backup/stage-e-pre-rebase`
(`8ca66d1`) and can be deleted.

**Squash proof.** In a temporary clone of `origin/master` (`67f4808`), the
branch was squashed into one commit on top of master. `FETCH_HEAD` and
the reflogs were dropped and the objects pruned, and all five branch
commits were confirmed absent. Then, in that clone:

- `reissue_o19.py verify`: `O19 verify OK at HEAD`, including `O18 verify OK at 67f4808`;
- `reissue_o18.py verify --rev 67f4808`: OK;
- stock `dc2_reissue_manifest.py verify`: OK for the fifth issue (O18) and the sixth (O19);
- `dc2_reissue_manifest.py check` and `check --issue 6`: OK;
- tests: `test_reissue_o16.py` 11, `test_dc2_reissue_o17.py` 14, `test_reissue_o18.py` 62 and `test_reissue_o19.py` 62, all OK.

The clone was then deleted.

## GAUSS setup

- I held the only GAUSS slot. The private GAUSS home is
  `C:\tmp\stage_e_gauss\{pkgs,cfg}`, with paths rewritten, and every run
  used `GAUSS26_CFG=C:\tmp\stage_e_gauss\cfg`.
- The private package copy's `src/` and `package.json` were replaced
  from the branch and the `.lcg` rebuilt with
  `scripts\build_lcg.ps1 -PackageRoot`.
- Nothing in `C:\gauss26\pkgs` was touched, and no reservoir-simulator or
  `C:\gauss27` job.
- `tests/gauss26_cfg_override/gauss.cfg` was replaced for the runs and
  restored byte for byte before each commit (git shows it unchanged).

## Test results (code `68d567d`, manifests `fc6dfac`, tool tests `5548334`)

| Run | Result |
| --- | --- |
| `tests/quaids_stage_e_test.e` | ALL 51 CHECKS PASSED. Old and new spellings give identical results; each deprecated name's notice appears exactly once over two calls; new names print none; the no-parentheses spelling works. A mapped `othnam` gives the same fit and names as `quaidsSetControlNames`, in `quaidsFit`, elasticities and shares, with one notice; a set `goodNames` wins over `othnam`. |
| 6 new guards (`setmodel_bad_model`, `setrestrictions_bad_value`, `othnam_too_few_names`, `controlnames_count_mismatch`, `survey_workflow_requires_weight`, `scenario_workflow_bad_cluster_string`) | each fires its expected message |
| `tests/run_source_tests.ps1`, full (bootstrap, curvature, pubtable, TVP/sslib) | **PASS**: 66 files with `ALL N CHECKS PASSED`, 160 guard diagnostics observed (154 + 6), `verify_sslib_pin.ps1 -Strict` PASS. The first run, with the `model=` keyword, failed 14 files with G0159 (above). |
| `tests/quaids_iv_regression_golden_test.e` | ALL 15 CHECKS PASSED: print output identical to the O18 golden; numeric golden bit-identical (28 fits) |
| `tests/run_examples_smoke.ps1` | **PASS (17 examples)**; no deprecation notice printed |
| `verify_package_manifest`, `verify_public_api`, `verify_docs_consistency`, `verify_docs_quality` | all PASS |
| `tests/package_public_api.e` / `package_public_api_core_only.e` (private package) | PASS / ALL CHECKS PASSED |
| `reissue_o19.py check` (before the re-issue) / `verify` | `check OK` / `O19 verify OK at HEAD` (20.6 s): rebuilds every record and sidecar from the authorized state; runs the frozen-caller scan, the golden check, and O18 at `67f4808`, which runs O16, D-C2.3 and D-C2.2 at `177816f` |
| `test_reissue_o19.py` | 62 tests OK, including the state tests: the state is BASE plus the pins, HEAD matches it outside the re-issue outputs, BASE is on HEAD's history, and a forged `RECORDED_REVISION` fails |
| `test_reissue_o18.py` (at `67f4808`) / `test_reissue_o16.py` / `test_dc2_reissue_o17.py` | 62 / 11 / 14 tests OK |
| squash-clone proof | all OK (above) |
| `make_freeze_manifest.py --verify` (stock D-C2.2) | `MANIFEST OK (47 files)` |
| `a2_covariance/make_manifest.py --verify-prerun` | PRERUN FAILED, "an A1 re-issue" (recorded `095789d5`, now `620bdfa4`). Expected, by design, as after every A1 re-issue. |
| `tvp_boundary_inference_b3_v31/verify_b3_freeze.py` | `B3V31_FREEZE_FAIL unexpected content in results/`. Expected, as on master. |
| `convergence-anderson/make_freeze_manifest.py --verify` (stock) | 7 `src`/fixture mismatches, the same 7 on a clean `67f4808` checkout: it checks the pre-D-C2.3 hashes; the current issue is checked by the chain verifiers. |

## Review fixes (Codex review of `4723b18`, FIX FIRST)

The review found no break of a released signature (`quaidsFull` keeps its
0.7.0 order; only the unreleased `quaidsFullData`/`quaidsFullFit` moved) and
no estimator change. Its four findings are fixed in `e0fd5e8`:

1. **High: a missing D-C2.4 driver passed.** `dc22_reach` (which the O19
   verify and the stock `check`/`check --issue 6` both run) looked only at
   drivers that still existed, so deleting `dc2_lib.src` passed. Now every
   driver present at BASE must be present under its BASE path, and the
   complete observed (driver, procedure, count) set is compared with
   `REACH_ALLOWED` after the loop. Tests delete and rename `dc2_lib.src`
   and `dc2_prereq.e`, running each through the reach screen,
   `dc22_verify`, the stock check (default and `--issue 6`), the stock
   verify and the O19 verify. A further test edits the allow-listed calls
   out of a driver.
2. **Medium: a bare deprecated call passed.** The screens counted only
   calls with parentheses, so `aCtl = getDefaultQuaidsControl;` was not
   seen, although it runs the procedure and prints its notice. Both reach
   screens now count every reference, case-insensitively. Comments,
   strings, definitions, member reads and preprocessor lines (which name
   files) are left out. The bare `quaidsControlCreate;` stays permitted in
   frozen files. Tests cover mixed case, a comment or string, a definition,
   and a bare deprecated call next to the permitted bare constructor. The
   clean frozen inputs still pass: no deprecated bare call exists there.
3. **Low: migration table.** It now has rows for the unreleased
   `quaidsFullFit(data, s, p, x, z, e, aCtl, weight=0)` order and for
   `{ er, ep, epc } = quaidsElas_(...)` to
   `out = quaidsElasFit(b, v, ...)` with `out.er`/`ep`/`epc`; the
   replacement needs the covariance `v`. This is in
   `docs/COMMAND_REFERENCE.md` and `CHANGELOG.md`, and
   `quaidsElas_.md` has a code example. The removal of `quaidsElas_` is now
   `1.0.0` in `public-api.json` and its page, as the notice says.
4. **Low: colliding column names.** `quaidsFullFit` names the goods after
   their columns, so shares named `food_exp1`, `food_exp2`, ... stop with
   the 8-character uniqueness message; `quaidsFull` accepts them.
   `quaidsFullFit.md` and `quaidsFull.md` now document this, with the
   workaround: rename the columns, or use `quaidsFullData` + `quaidsFit`,
   then `quaidsSetNames`. The new guard `fullfit_name_collision.e` checks
   the message. Three new stage E checks confirm that `quaidsFull` accepts
   such columns, that the workaround gives the same fit exactly, and that
   `quaidsSetNames` then sets distinct names (54 checks).

No record text changed, so the O19 issue at `fc6dfac` stands unchanged: no
re-issue was needed. Results at `e0fd5e8`:

| Run | Result |
| --- | --- |
| `tests/run_source_tests.ps1`, full | **PASS**: 66 files `ALL N CHECKS PASSED`, 161 guard diagnostics (160 + `fullfit_name_collision`), stage E 54/54, G0 golden 15/15, `verify_sslib_pin.ps1 -Strict` PASS |
| `quaids_stage_e_test.e` / new guard, run directly | ALL 54 CHECKS PASSED / `quaidsNameVector: names must be distinct in their first 8 characters` |
| the four checks (public API, docs consistency, docs quality, package manifest) | all PASS |
| `test_reissue_o19.py` / `test_reissue_o18.py` | 75 / 62 tests OK |
| squash proof (temp clone of `origin/master` `67f4808`; the branch squashed into one commit; the 7 branch commits pruned and confirmed absent) | O19 verify, O18 verify at `67f4808`, and the stock dc2 verify, check and `check --issue 6`: all OK. Tests O16 11, O17 14, O18 62, O19 75: all OK. Clone deleted afterwards. |
| negative controls in that clone (child commits of the squash) | deleting or renaming `dc2_lib.src` or `dc2_prereq.e`: the stock check, `check --issue 6` and O19 verify all FAIL ("present at BASE ... is missing"). A new `dc4_4_validation/review.e` with `aCtl = getDefaultQuaidsControl;`: O19 verify FAILS in its frozen scan. The stock check passes there, because it covers the D-C2.4 harness screen only; a bare use inside a harness driver fails that screen (tested). `aCtl = quaidsControlCreate;` in the same file: frozen scan passes. |

## Head

On `67f4808`: `7fe79dd` (renames), `277856f` (run record), `68d567d`
(the `othnam` mapping and squash-safe O19 anchoring), `fc6dfac` (the O19
re-issue), `5548334` (the state test after the re-issue, and the O18 test
naming its revision), `4723b18` (record), `e0fd5e8` (review fixes). The
head commit updates this record. Not pushed, no PR, no merge.

## Left over

- **Owner decision: the 1.0.0 defaults.** `quaidsControlCreate()`'s
  default model (`"la-aids"`) and `quaidsScenarioWorkflowFit`'s default
  cluster (`des.psu`) are announced in the docs and the note, not
  changed. Flipping them in 1.0.0 changes output for callers that rely
  on the defaults, and the G0 print golden captures a bare
  `quaidsControlCreate()`.
- **Reordered in place, no alias.** `quaidsFullFit`/`quaidsFullData`
  were reordered without an alias because they were never released.
- **No ref to keep.** O19 depends only on master history (`67f4808`,
  `177816f`) and pinned blobs (squash proof above). The local
  `backup/stage-e-pre-rebase` branch can be deleted.
- `quaidsStabilityMultiStart`'s message still names the `homogenous`
  field (PR-202-hashed file; left alone, as in stage D).
- `quaidsscenario.src`'s own curvature check is not examined.
- The `quaidsWeakIVFit` missing `w`/`aCtl` point is docs only.
- `examples/example_data.src` (E2 generator) is still freeze-hashed (T2)
  and untouched.
