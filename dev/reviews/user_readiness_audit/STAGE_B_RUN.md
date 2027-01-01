# Stage B: onboarding and examples

Branch `ec78/stage-b-examples`, first cut from `master` `efbf870` and rebased onto `fcfb912` (A3) (2026-12-31),
GAUSS 26.1.4. Stage B of [REPORT.md](REPORT.md)'s staging plan: docs and
examples only, no `src/` change, no version bump. Owner direction: the
examples impose homogeneity with `quaidsSetHomogeneity`, start from a
Stable model and say why (the tiers, and the Stone QUAIDS / LA-AIDS
distinction from O16), and the onboarding path (README, getting started,
example index) reads in order for a new user.

## Findings

| ID | What changed |
| --- | --- |
| D2 | Every assignment to `aCtl.homogenous` in the examples, README and docs is now `aCtl = quaidsSetHomogeneity(aCtl, v);`; conditions read `qOut.homogeneous` (or `quaidsGetHomogeneity(aCtl)`). The field is named only in the two compatibility notes (README "Compatibility Policy", `quaidsControlCreate.md`) and on the setter/getter pages. The `src/quaidstests.src` error strings that recommend the field are U13 (stage D). |
| D7 | Examples 02, 03, 05-09, 11-13 fit LA-AIDS (`linear = 1`, `maxiter = 1`). Example 01 explains both switches, the four models and their tiers (including Stone QUAIDS), fits LA-AIDS, and has one marked QUAIDS section that runs `converged`, `quaidsStabilityDiagnostics` and `quaidsStabilityMultiStart`. Example 04 runs the homogeneity and joint tests on unconstrained LA-AIDS and the quadratic-term test on a checked, unconstrained QUAIDS fit. Example 10 keeps iterated AIDS/QUAIDS (the curvature estimator iterates the translog index), says so, and stops if a starting fit did not converge. Examples 11 and 12 handle the `NOT-ITERATED` stability label. |
| U5 (docs half) | Doc snippets with a bare `quaidsControlCreate()` now set the model: LA-AIDS in USAGE_GUIDE (Choosing An API, IV, homogeneity), `quaidsFull`, `quaids`, `quaidsPreflight`, `quaidsRobustFit`, the homogeneity/joint test pages, the setter/getter pages, the README `quaidsFull` and curvature snippets; iterated QUAIDS, explicitly, on `quaidsQuadraticTest` and the two stability pages; `maxiter = 1` for the static fit on `quaidsTVPFit.md` (the same issue as E1). |
| D6 | The `tsmt`/`GAUSS26_CFG` workaround is a TROUBLESHOOTING section (and table row), linked from example 14, the examples index and COMMAND_REFERENCE. Plain `dev/...` paths in user docs are absolute GitHub links (link text unchanged, so the frozen template sentences in METHODOLOGY_NOTES read the same). Gate and decision codes (PR-202, G1/G2, P6/P8, D-C2.x, owner decisions Q2-Q6, O16) are plain words outside the frozen template sentences; "Milestone 26" is gone from example 11. |
| D13 | COMMAND_REFERENCE starts with a task-to-procedure table (the audit's nine tasks plus tests, endogeneity and tables) and gives a one-line purpose for every entry. |
| D14 | README tier table: one line per component (tier plus the field to check); the evidence stays in FEATURE_SUPPORT_MATRIX, with the failure rates in one sentence. |
| D15 | README: Releases link, build-from-repo and Testing moved to CONTRIBUTING pointers, Citation points at References instead of repeating them, and a Getting Started reading order. |
| E2 | Example 01, 12 and the examples index say the synthetic data fails preflight (negative shares) and what to do with real data; example 03 already did. `example_data.src` is freeze-hashed, so the generator is not changed. |
| E3 | Example 00 slices by `qOut.n`/`qOut.nint`, has an "adapt to your CSV" block, drops the wrong `#include example_data.src above` note, and writes a CSV with `saved()`. The new file name is in `.gitignore`, `build_package.ps1`, `verify_release_artifact.ps1` and `run_examples_smoke.ps1`. |
| E4 | Example 14's header: one sentence on timing and a pointer to `quaidsTVPFit.md`'s Remarks. |
| D12 | COMMAND_REFERENCE "Loading Optional Modules": the three `setup` blocks from `public-api.json`; the 12 module pages whose examples omit the block link to it. The README, USAGE_GUIDE and pages that show a block already matched. |
| D18 | Done in stage A after S6. Example 06 (now LA-AIDS) prints the fitted Housing share and the first-order CV instead of asserting the sign. |
| D19 | CHANGELOG: a "For users" paragraph at the top of Unreleased, 0.7.0, 0.6.1 and 0.6.0. |
| P3 | The pubtable pages (and `getDefaultQuaidsControl`, a METHODOLOGY note) no longer compare with qardl. |
| P6 | `quaidsFit.md`, DATA_PREPARATION_GUIDE section 6 and the README Quick Start describe `intcpt` as the shifters, not the constant. |
| P7 | Example 00's working-directory note is one sentence; the examples index "Running" section is two. |
| P8 | **Not done**: the history comments are in `src/quaids.sdf`, which is out of scope for stage B and hashed by freeze manifests. |

## GAUSS runs

Private package copy, as in [STAGE_A_GAUSS_RUN.md](STAGE_A_GAUSS_RUN.md):
`C:\tmp\o16_gauss\pkgs` (which carries `master`'s `src/` exactly; checked
file by file) copied to `C:\tmp\stageb_gauss\pkgs`, `.lcg` paths
rewritten, `GAUSS26_CFG` pointed at a private `gauss.cfg` listing each
package directory explicitly (tsmt first). For example 14, which sets its
own `GAUSS26_CFG` to `tests/gauss26_cfg_override`, that file was replaced by
the private one for the runs and restored afterwards. `C:\gauss26\pkgs` was
not touched; the `C:\gauss27` jobs were left alone.

| Run | Result |
| --- | --- |
| `tests/run_examples_smoke.ps1` (all 17 examples), twice: after the example edits and on the final tree | PASS (17 examples) both times |
| Example 00 run by hand, to read the new CSV (the smoke script deletes it) | `blanciforti_results.csv` written: header `Food1..Food4`, rows alpha, 4 gamma rows, beta, income elasticity |
| `scripts/verify_public_api.ps1`, `verify_docs_consistency.ps1`, `verify_docs_quality.ps1`, `tests/verify_package_manifest.ps1` | all PASS |

The smoke script passes any run without a GAUSS `error G...` line, so the
outputs were also read: every changed example reaches its last print, and
no `errorlog` guard, "not converged" exit or "not installed" message appears.
Points checked in the output: example 01 prints `LA-AIDS`, then QUAIDS
converged in 29 of 100 iterations, `NO-CAUTION`, `START-STABLE-OBSERVED`;
example 04 prints homogeneity p = 0.032 and joint p = 6e-31 on LA-AIDS,
and quadratic chi2(4) = 6435 on QUAIDS; example 06 (LA-AIDS) prints
fitted Housing share -0.247, CV -1.82 and first-order CV -1.71; examples
07, 08, 09 and 11-13 run on LA-AIDS; examples 11 and 12 print
`NOT-ITERATED`; example 12 prints `ok: 0` next to the new explanation;
example 14 runs in about 30 s.

## Left for stages C to E

- P8 (`src/quaids.sdf` history comments): needs a `src/` edit to a
  freeze-hashed file.
- D2/U13: the `src/quaidstests.src` error strings still recommend
  `aCtl.homogenous = 0`.
- U9: every example still builds the mean point by hand
  (`meanc(qOut.intcptFull~prices~totexp)` slicing); `quaidsEvalPoint`
  would remove it.
- U3: goods still print as `W1..Wn` (example 00's elasticity table).
- U4: example 13 exports classical SEs only.
- E2 (alternative fix): a generator that produces valid shares is not
  possible without changing the freeze-hashed `examples/example_data.src`.
- The smoke script does not catch an `errorlog`+`end` guard or an early
  `end`; a per-example completion marker would (tooling, any stage).

