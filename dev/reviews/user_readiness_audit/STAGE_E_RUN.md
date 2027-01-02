# Stage E run record: renames and signature changes (0.8.0)

Branch `ec78/stage-e-renames` from `master` `4e447ab` (stage D merged,
PR #55). Committed, not pushed, no PR, no merge. Owner decision O19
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
| U3 | `aCtl.othnam` (a `string` field that could never hold names) | `quaidsSetControlNames(aCtl, goodNames, shifterNames=0, instrNames=0)` and the new `quaidsControl` fields `goodNames`/`shifterNames`/`instrNames` | `othnam` stays `string`, so `aCtl.othnam = ""` still compiles (a `matrix` field rejects it, G0071); a non-empty value, which crashed with G0053 at BASE, is refused with a message naming the setter |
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
  LF SHA-256 at BASE `4e447ab` and after). No `src/` file added.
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
  - no `quaidsControl` `othnam` is set to anything but `""` (the TVP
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

**Re-issues** (`c281ed1`, `reissue_o19.py reissue` at `59682e3`):

| Manifest | Old | New | Kept copy |
| --- | --- | --- | --- |
| convergence-anderson | `2cce974c` | `51e538fe` | `FREEZE_MANIFEST.pre-o19.json` |
| pr202 d1 | `db7c5549` | `6fadf21b` | `MANIFEST.pre-o19.json` |
| symmetry | `9447dda9` | `c4712c6a` | `SYM_FREEZE_MANIFEST.v5.json` |
| pr202 d2 | `10ab6214` | `acee9b93` | `FREEZE_MANIFEST.pre-o19.json` |
| pr202 d5 pre-run | `356963eb` | `bc3acec8` | `PRERUN_MANIFEST.pre-o19.json` |
| pr202 d5 | `6ba29f22` | `ebaf4db3` | `MANIFEST.pre-o19.json` |
| A1 | `b3868f2b` | `8a25ee75` | `FREEZE_MANIFEST.pre-o19.json` |
| TVP T2 / T2 pre-run | `32b023ec` / `96c2f6bb` | `87ff1ab6` / `6c6c4e25` | `o19_stage_e_renames/kept/` |
| D-C2.2 (sixth issue) | `856e4443` | `da6cbd5f` | `FREEZE_MANIFEST.r5.json` |

**O18 at BASE.** BASE is the squash merge of stage D. O18's verify takes
its authorized revision from history, as the parent of the last manifest
commit. On master that parent is `177816f`, while the records name the
branch commit `2cac67c`, so `reissue_o18.py verify --rev 4e447ab` fails
on master independently of stage E. O19 therefore runs the O18 verify at
the stage D branch head `0eb1a31`, after checking that its tree is
exactly BASE's (`af279d8`). `test_reissue_o18.py` now defaults to that
revision (`O18_TEST_REV`). `0eb1a31` exists only in the local branch
`ec78/stage-d-behaviour`, not on the remote (see Left over).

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

## Test results (code `59682e3`, manifests `c281ed1`)

| Run | Result |
| --- | --- |
| `tests/quaids_stage_e_test.e` | ALL 47 CHECKS PASSED. Old and new spellings give identical results; each deprecated name's notice appears exactly once over two calls; new names print none; the no-parentheses spelling works. |
| 6 new guards (`setmodel_bad_model`, `setrestrictions_bad_value`, `othnam_nonempty_refused`, `controlnames_count_mismatch`, `survey_workflow_requires_weight`, `scenario_workflow_bad_cluster_string`) | each fires its expected message |
| `tests/run_source_tests.ps1`, full (bootstrap, curvature, pubtable, TVP/sslib) | **PASS**: 66 files with `ALL N CHECKS PASSED`, 160 guard diagnostics observed (154 + 6), `verify_sslib_pin.ps1 -Strict` PASS. The first run, with the `model=` keyword, failed 14 files with G0159 (above). |
| `tests/quaids_iv_regression_golden_test.e` | ALL 15 CHECKS PASSED: print output identical to the O18 golden; numeric golden bit-identical (28 fits) |
| `tests/run_examples_smoke.ps1` | **PASS (17 examples)**; no deprecation notice printed |
| `verify_package_manifest`, `verify_public_api`, `verify_docs_consistency`, `verify_docs_quality` | all PASS |
| `tests/package_public_api.e` / `package_public_api_core_only.e` (private package) | PASS / ALL CHECKS PASSED |
| `reissue_o19.py check` (before the re-issue) / `verify` | `check OK` / `O19 verify OK at HEAD`: rebuilds every record and sidecar; runs the frozen-caller scan, the golden check, and O18 at `0eb1a31`, which runs O16, D-C2.3 and D-C2.2 at `177816f` |
| `test_reissue_o19.py` | 57 tests OK: chain 19, D-C2.2 22, golden 4, frozen scan 12 |
| `test_reissue_o18.py` (at `0eb1a31`) / `test_reissue_o16.py` / `test_dc2_reissue_o17.py` | 45 / 11 / 14 tests OK |
| `make_freeze_manifest.py --verify` (stock D-C2.2) | `MANIFEST OK (47 files)` |
| `a2_covariance/make_manifest.py --verify-prerun` | PRERUN FAILED, "an A1 re-issue" (now `8a25ee75`). Expected, by design. |
| `tvp_boundary_inference_b3_v31/verify_b3_freeze.py` | `B3V31_FREEZE_FAIL unexpected content in results/`. Expected, as on master. |

## Head

The head commit adds this record. Before it, the code is at `59682e3`
and the manifests at `c281ed1`; the record commit also carries the O19
tool fix (O18 verified at `0eb1a31`, plus a test assertion) and the O18
test pin. Not pushed, no PR, no merge.

## Left over

- **Owner decision: the 1.0.0 defaults.** `quaidsControlCreate()`'s
  default model (`"la-aids"`) and `quaidsScenarioWorkflowFit`'s default
  cluster (`des.psu`) are announced in the docs and the note, not
  changed. Flipping them in 1.0.0 changes output for callers that rely
  on the defaults, and the G0 print golden captures a bare
  `quaidsControlCreate()`.
- **Reordered in place, no alias.** `quaidsFullFit`/`quaidsFullData`
  were reordered without an alias because they were never released.
- **Keep the stage D branch head.** `0eb1a31` is needed to rebuild O18
  (squash merge). It exists only in the local branch
  `ec78/stage-d-behaviour`. Keep a ref to it (a tag or the branch), or
  O18/O19 verify will fail in a fresh clone. The O19 tool reports that
  case explicitly.
- `quaidsStabilityMultiStart`'s message still names the `homogenous`
  field (PR-202-hashed file; left alone, as in stage D).
- `quaidsscenario.src`'s own curvature check is not examined.
- The `quaidsWeakIVFit` missing `w`/`aCtl` point is docs only.
- `examples/example_data.src` (E2 generator) is still freeze-hashed (T2)
  and untouched.
