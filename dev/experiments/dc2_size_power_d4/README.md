# D-C2.4: run harness for the D-C2.2 endogeneity-test size and power study

Protocol: `dev/DC2_ENDOGENEITY_SIZE_POWER_PROTOCOL.md` **v1**, frozen at
`f0769df` (freeze manifest `dev/experiments/dc2_size_power_d2/`, digest
`0017b9c0...d89219`). Section numbers below (sN) refer to it.

**Branch rule (G-COMPAT, s8.2).** The run happens on a branch from the
freeze commit `f0769df` whose only additions are files in this directory.
This branch must **not** be merged into `master` before the run: `master`
has later commits (for example PR #24's `src/quaidsscenario.src`), and the
run commit must differ from `f0769df` only under
`dev/experiments/dc2_size_power_d4/`.

Status: **phase 1 (harness built, prerequisites 0, 1, 3, 4 and the step 5
smoke run done on catalogue seeds 1-5).** No study seed (31,010,001 -
33,801,000) has been generated, read or scored. The pre-run manifest
(s11.3 step 2) is not written yet; the runner refuses a study run without
it.

## Files

| File | Role |
| --- | --- |
| `dc2_includes.inc` | include list (`src/` as in `quaids_exogenous_published_test.e`, plus `tests/quaidsdgp.src`) |
| `dc2_lib.src` | the harness: cells (s5), specs (s4), seeds and the seed guard (s7.2, s11.1), the V3 replay (s3.3, s11.2), one replication (s4.4), one cell |
| `dc2_harness.e` | one cell per process; job read from `dc2_job.txt` (written by the runner) |
| `run_dc2.ps1` | runner: smoke / study / det modes, guard check, stop rules of s9.3, projection of s10.2 |
| `dc2_runner_lib.ps1` | the runner's decision logic (projection, R = 500 trigger, check order, integrity reruns, two-failure stop), side-effect free |
| `test_run_dc2.ps1` | its tests (no GAUSS): `powershell -ExecutionPolicy Bypass -File test_run_dc2.ps1` |
| `dc2_prereq.e` | prerequisite 4, GAUSS part: cell-layout self-checks and the two V3 checks of s11.2 |
| `dc2_guard_check.e` | prerequisite 5, seed-guard part: a study-mode call with seed 1 |
| `dc2_analyze.py` | analysis (s11.4): `--mode final`, `--mode interim`, `--mode det-check` |
| `test_dc2_analyze.py` | its unit tests on synthetic CSVs with known rates |
| `make_prerun_manifest.py` | pre-run manifest (s11.3 step 2): `--write` (clean tree only) / `--verify` |
| `test_make_prerun_manifest.py` | its unit tests (tamper detection, dirty-tree refusal, committed manifest, detected GAUSS version) on a throwaway git repository |
| `out_smoke/` | smoke output (seeds 1-5; refused by `dc2_analyze.py`) |
| `out/` | study output (not created yet) |

## Commands (from this directory)

```powershell
tgauss -b -x dc2_prereq.e                                   # prerequisite 4 (GAUSS)
python -I test_dc2_analyze.py                               # prerequisite 4 (analysis)
powershell -ExecutionPolicy Bypass -File run_dc2.ps1 -Mode smoke     # prerequisite 5
powershell -ExecutionPolicy Bypass -File run_dc2.ps1 -GuardCheck     # prerequisite 5, seed guard
python -I dc2_analyze.py --mode final --out out_smoke       # must print REFUSED (exit 2)

# run phase only (after the pre-run manifest is committed):
powershell -ExecutionPolicy Bypass -File run_dc2.ps1 -Mode study -StudyRun
python -I dc2_analyze.py --mode interim                     # after cell 101 (the one interim look)
powershell -ExecutionPolicy Bypass -File run_dc2.ps1 -Mode study -StudyRun
powershell -ExecutionPolicy Bypass -File run_dc2.ps1 -Mode det -StudyRun
# only after a first G-DET FAIL (rerun exactly the cells it names, then det again):
powershell -ExecutionPolicy Bypass -File run_dc2.ps1 -Mode study -StudyRun -RerunCells 136,201 -Reason "<diagnosis>"
powershell -ExecutionPolicy Bypass -File run_dc2.ps1 -Mode det -StudyRun
python -I dc2_analyze.py --mode final
```

## How the harness implements the protocol

- **One replication** (s4.4): `_quaidsDGPGenerate(spec, seed)` (the
  checked generator: a validity stop ends the job, an integrity failure,
  s9.2); the IV fit and V1 (`quaidsExogeneityTest`); V3 from the replay;
  the exogenous-mode fit (V2 = `endogTestStat`/`endogTestPval`); the
  harness rerun of `_quaidsAuxIVFit(qE, w, d, lnp, totexp, z, aE, 0)`,
  exactly the call `_quaidsExogFinish()` makes; `quaidsWeakIVFit()`. Fits
  run under `trap 1` and `screen off` (the exogenous-mode warning is not
  printed 258,000 times).
- **V3** (s3.3): `_dc2Replay` is a statement-by-statement copy of
  `quaidsFit()`'s IV path (first stage, Stone start, iteration loop,
  variance block; `src/quaids.src` lines 124-492, source line numbers in
  comments), returning the homogeneity-stage covariance with and without
  `O`. `_dc2SymRecover` applies the symmetry-MD covariance step (lines
  643-703, `b_s` not recomputed) and the recovery (lines 739-796).
  V3 = `_quaidsUWald(qOut.bestB, H0 covariance, n)`.
- **Availability and reasons** (s9.1), precedence TRAPPED > NC-IV/NC-AUX >
  NO-SYM > NOT-PD:
  - V1: TRAPPED (IV fit), NC-IV (`converged /= 1`), NO-SYM
    (`symValid /= 1`), NOT-PD (statistic missing).
  - V3: V1's reason if V1 is unavailable; else TRAPPED if the replay
    failed, NOT-PD if either step-2 inversion or the `u`-block inversion
    of the O = 0 covariance fails.
  - V2: TRAPPED (exogenous fit or auxiliary rerun), NC-AUX (rerun not
    converged), NO-SYM (rerun `symValid /= 1`), NOT-PD (`endogTestValid /= 1`).
  - **TRAPPED** is detected after the trapped call: `converged` is not a
    finite 0/1 scalar, or some element of `bestB` is missing, NaN or
    +-Inf (`_dc2AllFinite`; `scalinfnanmiss()` returns 0 for any
    non-scalar matrix, so it is not used for this, review item 8). For
    V3, a replay covariance (with or without `O`) that is not finite is
    TRAPPED.
  - **Untrappable triggers** (s9.1, CLAUDE.md): the known untrappable
    triggers in this codebase are `eighv()` call-arity failures and
    `glm()`/deep-indexing engine errors. Neither `quaidsFit()`'s IV and
    exogenous paths, `_quaidsAuxIVFit()`, `quaidsWeakIVFit()` nor the
    replay calls `eighv` or `glm`, so no pre-check applies; any other
    GAUSS abort ends the job without its DONE line and is an integrity
    failure (s9.2) (review nit 18).
  - `stat*`/`p*` are written as `NA` when the variant is unavailable, so
    no p-value from a non-converged fit is in the files.
- **G-ID** (s8.2), checked per replication; a violation is logged as
  `INTEGRITY G-ID` in `run_log.txt` and the job ends (the runner stops):
  V1 against an independent hand Wald (`inv` instead of `invpd`), within
  1e-10 **relative to max(1, |W|)** (s8.2 says "to 1e-10" without a basis;
  for |W| <= 1 this is the absolute 1e-10, for larger W it allows the
  rounding that grows with W; RESULTS.md states the same basis, review
  nit 11). As s8.2 says "every replication", it is checked whenever V1's
  statistic exists, also on a replication unavailable for V1 (observed
  maxima are about 1e-15). The auxiliary rerun's statistic and p-value are
  bit-identical to `endogTestStat`/`endogTestPval`, with the same
  availability, whenever either is available. LA-AIDS: V1 = V2 within
  1e-8 relative, and since both come from the same fit a difference in
  availability is also a violation (`laV1V2Rel = 1`, review nit 12). Each cell's `HARNESS ... DONE` line in `run_log.txt` records
  the maxima and, descriptively, the replay's max difference from
  `homogV`/`bestV`, and the GAUSS version of the running process
(`gauss=26.1.4`, from `sysstate(1, 0)`).
- **G-ID in the final analysis** is conservative: any `INTEGRITY G-ID`
  line ever logged makes `gates["G-ID"]` FAILS, even if the cell was then
  fixed and rerun under s9.3 (`"G-ID events logged (history)"` counts
  them). RESULTS.md then reports the event, the diagnosis, the fix (new
  pre-run manifest) and the rerun cell's clean `HARNESS` line, and states
  whether G-ID holds for the outputs analysed (review nit 13).
- **Seed guard** (s7.2, s11.1): before any data are generated, every seed
  of the job must be the mode's: smoke seed = r in 1-5; study seed =
  30,000,000 + 10,000c + r with 1 <= r <= R_c; det only cells 101, 136,
  143, 201, 380 at r in {1, R_c}, plus r = 500 for a power cell (R after
  the s9.3 reduction) (review nit 10). Output roots are
  fixed by mode (`out_smoke/` for smoke). `dc2_analyze.py` refuses any
  path under `out_smoke/`, any row whose seed is not block P's for its
  cell and r, and a study cell file whose r column is not exactly 1..n in
  order (review nit 15).
- **Atomic cells and stop rules** (s9.3; logic in `dc2_runner_lib.ps1`,
  tested by `test_run_dc2.ps1`): one fresh `tgauss` per cell at
  below-normal priority, written to `cNNN.csv.tmp` and renamed only after
  the DONE line and the exact row count.
  - Any harness failure (no DONE line, wrong rows, G-ID, seed-guard trip,
    timeout) is logged `INTEGRITY c=N mode=M sec=S manifest=<git_head>`
    and the runner stops. That cell is rerun (from r = 1, its `.tmp` moved
    to `out/aborted/`, logged `INTEGRITY-RERUN`) only once the committed
    pre-run manifest has a new `git_head` (the fix of s9.3), or with
    `-AfterIntegrityFix -Reason "<text>"` (logged); otherwise refused
    (review item 6). A `.tmp` of a cell that did not fail is an external
    interruption (`INTERRUPTION`, not an integrity failure).
  - `-AfterIntegrityFix` is only for a diagnosed cause that changed **no
    harness file** (for example a per-cell timeout from memory pressure on
    the shared machine). Before using it, add the s9.3 diagnosis note to
    `out/run_log.txt` (a line `<timestamp> DIAGNOSIS c=N <cause and why no
    file changes>`); `-Reason` repeats it on the `INTEGRITY-RERUN` line.
    The runner enforces this: `-AfterIntegrityFix` is refused unless a
    non-empty `DIAGNOSIS c=N` line for that cell follows its latest
    INTEGRITY line (review round 3, N3-1; `test_run_dc2.ps1`).
    It reuses the same seeds and still counts toward the two-failure stop.
    Any fix that changes a file needs a new committed pre-run manifest
    instead: `--verify` fails on any harness file that differs from the
    manifest, so the runner refuses until it is rewritten (review R2-3).
  - Writing a new pre-run manifest mid-run: `--write` refuses a dirty
    tree, and the partial `out/` is untracked (it is not in `.gitignore`),
    so first commit `out/` as it is (`git add out; git commit`), then the
    fix, then `--write` and commit `PRERUN_MANIFEST.json` on its own.
    `--verify` accepts later commits that touch only the manifest and
    `out/` (review R2-4).
  - LA-AIDS: a replication whose exogenous fit is trapped while the IV fit
    is fine is a G-ID violation (V1 and V2 must agree, s8.2), so it stops
    the run as an integrity failure rather than being a V2 unavailability.
    LA-AIDS fits are linear, so this is not expected; if it happens, the
    `INTEGRITY G-ID` line shows `laV1V2Rel=1` (review R2-5).
  - Two integrity failures (runner INTEGRITY events and G-DET FAIL) log
    `STOPPED-REVISION`; the runner then refuses to start (item 6).
  - After every study cell: the s10.2 projection is logged and acted on
    first, so also at the interim look after cell 101 (item 5): over 6 h
    before cell 201 with power R = 1000 the runner stops and `-PowerR 500`
    is then accepted (only after that logged trigger, item 4; recorded
    once); still over 6 h at R = 500 it logs `STOPPED-REVISION`. Then the
    interim stop after cell 101, then the 6 h pause (`-ContinueAfterCap`
    continues; `-DeclareRemainderNotRun`, after a PAUSE only and before
    G-DET, records that the remaining cells are never run).
  - **A closed run is terminal** (review R2-1): once `run_log.txt` has
    `STOPPED-REVISION`, `DECISION remaining cells never run`, or a latest
    G-DET line that is PASS, every study and det invocation is refused
    (including `-ContinueAfterCap` and `-RerunCells`) before any GAUSS,
    git or manifest step, so the remainder decision cannot be undone after
    `--mode final` has been seen.
  - **G-DET FAIL** (s8.2, s9.2, review R2-2): a first FAIL is an integrity
    failure and does not close the run. Only the cells it names are rerun:
    `-Mode study -StudyRun -RerunCells <exactly those cells> -Reason
    "<diagnosis>"` moves their `cells/` and `determinism/` files to
    `out/aborted/`, logs one `INTEGRITY-RERUN ... (gdet-rerun ...)` line per
    cell, and reruns them from r = 1 with the same seeds (no projection or
    cap actions on this pass). Then `-Mode det -StudyRun` reruns only their
    determinism seeds and `det-check` logs a new G-DET line. Until the rerun
    is logged, plain study runs, `-Mode det`, `det-check`,
    `-DeclareRemainderNotRun` and `--mode final` are refused; a second
    `-RerunCells` for the same FAIL is refused. A PASS closes the run; a
    second FAIL is the second integrity failure and logs
    `STOPPED-REVISION`. If the cause needs a file change, the new
    committed manifest comes first, as above.
  - Closing events are matched only in their own position (G-DET lines at
    the start of a line, runner events right after the timestamp), so the
    same words inside a `-Reason` text do not close the run.
  - Elapsed time counts completed study cells and failed (INTEGRITY) study
    attempts, not det/smoke lines or interruptions (nit 14).
  - A study or det run refuses to start while any other `tgauss.exe` is
    running, without G-COMPAT, without `MANIFEST OK`, or without a
    verifying, committed pre-run manifest.
- **Final analysis** (`--mode final`) is refused until the run is closed:
  a latest `G-DET` line that is PASS, `DECISION remaining cells never
  run`, or `STOPPED-REVISION` in `run_log.txt` (review item 7, R2-2); a
  G-DET FAIL whose rerun is still owed does not close it. `summary.json` is
  strict JSON (NaN/Inf written as null, nit 17) and has `verdictInputs`
  per model: G-SIZE, G-ID, G-DET, G-COMPAT and a recorded full
  source-test PASS (`SOURCE-TESTS PASS ...` line in `run_log.txt`),
  combined into `passCandidate`; the s8.3 pass also needs the independent
  review (nit 16).
- **Timing**: `secIV`, `secEX`, `secAux` come from `hsec` (0.01 s
  resolution, midnight wrap handled); excluded from G-DET.

## Phase 1 record (2026-12-24)

GAUSS 26.1.4, Python 3.12.0 (scipy 1.18.0, pandas 3.0.3). Every GAUSS job
was a single `tgauss` process at below-normal priority, while the A2
covariance study was running on the same machine.

- **Prerequisite 0, G-COMPAT:** `git diff --exit-code f0769df <head> -- .
  ':(exclude)dev/experiments/dc2_size_power_d4/'` is empty on this
  branch.
- **Prerequisite 1:** `make_freeze_manifest.py --verify` prints
  `MANIFEST OK (42 files)`, sidecar digest `0017b9c0...d89219`.
- **Prerequisite 3:** `tests/run_source_tests.ps1` (result in the PR
  description). It was run with `-SkipBootstrap -SkipTVPKalman
  -SkipDirectEvidence` to keep the load on the shared machine low; the
  protocol's named tests (`quaids_dgp_test.e`, the D-C2.3 tests) are not
  in the skipped groups. The full run with no skip is still owed on the
  run commit (G-COMPAT, checked again at the end).
- **Prerequisite 4:** `dc2_prereq.e`: ALL 34 CHECKS PASSED. The replay
  reproduces `homogB`, `homogV` and `bestV` with max abs difference 0 (bit
  for bit) for LA-AIDS, iterated AIDS and QUAIDS on cells 101, 113, 125
  (D13 / D02-rho0, T = 250), seeds 1-5. Blanciforti86, LA-AIDS,
  `homogenous = 0`: V3 = 98.3790538649 against numpy 98.3790538654
  (relative difference 5.5e-12; V1 = 24.9032733590). `test_dc2_analyze.py`:
  22 tests OK (CP 0/R and R/R, the s8.1 fail thresholds 164/2000 and
  45/2000, availability, bounds, G-SIZE, paired counts, refusals, interim
  without p-values, G-DET).
- **Prerequisite 5 (smoke):** 13 cells covering every block, model, T,
  instrument level and both ends of the `rhoMult` grid (101, 104, 113, 125,
  136, 141, 142, 143, 201, 205, 261, 321, 380), seeds 1-5: 39 columns, every
  replication available for V1/V2/V3, G-ID maxima at most 1.1e-15 (V1 hand
  Wald), 0 (auxiliary rerun), 0 (LA-AIDS V1 = V2), replay difference 0.
  Only the "available" branch was exercised (no seed 1-5 fit failed); the
  unavailable-reason branches are covered by the analysis unit tests, not
  by a GAUSS run. Seed guard: the study-mode call with seed 1 printed
  `DC2 SEED GUARD: REFUSED` and wrote no file. `dc2_analyze.py` refused
  `out_smoke/` (exit 2) and a smoke file copied to a directory named
  `out` (seed outside block P, exit 2).

## Independent harness review (2026-12-24, PR #34 at 334e268)

Verdict READY FOR RUN, no blocking finding. Fixed in the follow-up commit:
before-run items 2, 4-9 and nits 10-18 (see the sections above; each
behaviour change has a test: `dc2_prereq.e` A5b-A5f, `test_run_dc2.ps1`,
`test_dc2_analyze.py`, `test_make_prerun_manifest.py`). After the fixes:
`dc2_prereq.e` ALL 39 CHECKS PASSED; `test_run_dc2.ps1` ALL 34 CHECKS
PASSED; `test_dc2_analyze.py` 27 tests OK; `test_make_prerun_manifest.py`
26 tests OK. A verification rerun of the 13 smoke cells with the fixed
harness matched the committed `out_smoke/` in every non-timing column
(the committed files were then restored; the formal redo is item 1), and
`-GuardCheck` passed. Items 1 and 3 are run-time steps (below).

## Independent harness review, round 2 (2026-12-24, PR #34 at a588f7d)

Verdict NOT READY until R2-1 and R2-2; every round-1 finding closed. Fixed
in the follow-up commit (see "Atomic cells and stop rules" and "Final
analysis" above): R2-1 (a closed run, including the remainder decision, is
terminal for the runner), R2-2 (only a latest G-DET PASS closes the run;
the logged `-RerunCells` path for the cells of a G-DET FAIL; `det-check`
refuses on a closed run and on a FAIL whose cells are not rerun), and the
nits R2-3, R2-4 and R2-5 (README only). Tests: `test_run_dc2.ps1` ALL 66
CHECKS PASSED (32 new, 9 of them run the real `run_dc2.ps1` on a scratch
log), `test_dc2_analyze.py` 32 tests OK (5 new). Against the a588f7d code
the new tests fail (5 Python failures; the runner tests stop on the missing
functions, and with the a588f7d `run_dc2.ps1` all 9 end-to-end checks
fail). No GAUSS file changed, so `dc2_prereq.e` and the smoke are not
affected.

## Run-start defect (2026-12-25)

The first `-Mode study -StudyRun` on the first pre-run manifest commit
(3835d8c) was refused by the runner's own G-COMPAT guard, before any cell
ran: its `git diff ... -- . ':(exclude)dev/...'` pathspecs were relative
to this directory, so `.` meant this directory only and the exclude
matched nothing. `dc2_analyze.py`'s `git_compat()` had the same defect
(it would have reported G-COMPAT FAIL in `summary.json`). Both now use
top-relative pathspecs (`:/`, `:(exclude,top)...`; `Test-GCompat` in
`dc2_runner_lib.ps1`), with tests that run from this directory. Following
the mid-run manifest procedure above: `out/` committed as it was, the fix,
then a new pre-run manifest; the smoke, `-GuardCheck` and `dc2_prereq.e`
checks were redone on it, and `run_source_tests.ps1` (first passed on
3835d8c, same tree outside this directory) is rerun on the final run
commit. No study seed was used before the fix.

## Final-analysis defect (2026-12-25)

After the study and G-DET PASS, `--mode final` stopped with a ValueError on
the token `+DEN` in `pV3` (1604 rows of the 12 k = 5 power cells at T = 250
and T = 1000 of all three models; `statV3` >= 1430 there). GAUSS
`sprintf("%.17g")` prints a positive denormal (0 < p < 2.2251e-308) as
`+DEN` (probe `out/prerun_checks/denprobe.e`). The cell files are kept as
run. `dc2_analyze.py` now reads `+DEN`/`-DEN` as +-5e-324: any value in
that interval gives the same decision at every level, V3 is reported, not
gated, and no size cell has the token. Test:
`test_gauss_denormal_token_is_a_tiny_positive_p`. Procedure as above:
`out/` committed as run, the fix, a new pre-run manifest, then the final
analysis.

## Still to do (run phase)

1. A check of the round-2 fixes if the owner wants one.
2. `python -I make_prerun_manifest.py --write` on a clean tree, then
   commit `PRERUN_MANIFEST.json` on its own (s11.3 step 2) before the run;
   then redo prerequisite 5 on that commit (smoke, `-GuardCheck`, the
   `out_smoke` refusal, `dc2_prereq.e`) and record it (review item 1).
   The manifest hashes (CRLF -> LF) the 12 harness files listed in
   `HARNESS_FILES`; it records the D-C2.2 v1 freeze digest (pinned, and
   checked against `FREEZE_MANIFEST.json`), git HEAD, the
   Python/numpy/pandas/scipy versions and the GAUSS version detected from
   `tgauss -v` (item 9). `--verify` (run by `run_dc2.ps1`) also fails on
   any unhashed `*.e`/`*.src`/`*.inc`/`*.py`/`*.ps1` in this directory, on
   a recorded HEAD that is not an ancestor of HEAD, on a manifest that is
   not committed or differs from its committed copy, on later commits
   touching anything but the manifest and `out/` (item 2), and on a
   different installed GAUSS version.
3. Full `tests/run_source_tests.ps1` (no skips) on the run commit,
   recorded as a `SOURCE-TESTS PASS ...` line in `out/run_log.txt`
   (review item 3).
4. After the A2 study has finished: the study run, the interim look, G-DET,
   the final analysis, `RESULTS.md` and `INDEPENDENT_REVIEW.md`.
