# TVP-AIDS Phase B3, protocol v2 (B3-W/O): Stage S1 results (operational checkpoint, STOPPED)

_Measured 2026-10-27 under the frozen v2 protocol (`PROTOCOL.md` = v1 +
Amendment A1, freeze hash
`865a5ff246da5892c8f5fe50ff901f938077420a8dea3c8bd546392c2561983f`, freeze
commit `02f3dba`, v2 S0 passed at `b0a5223`, S1 authorization commit
`66bc5f3` = measurement HEAD, Orca task `task_2e1bf34edfba`). Private
dev-only operational evidence. No LR level, p value, S_W, S_O, Delta,
quantile law, calibration verdict, size, coverage, identification or speed
claim is computed, reported or implied._

## Verdict

**v2 S1 STOPPED: "second host kill in one S1 session after its documented
restart".** The stop is operational. No statistical threshold fired.

1. **First host kill (positively observed), 07:06:28.** Claude Code's
   memory-pressure reaper killed the background shell running the driver.
   It reported that the host was critically low on memory. The host had
   15.35 GB of RAM and about 2.5 GB free; desktop applications held most of
   the rest, and the GAUSS jobs peaked at 46 MB. The kill came mid-job, in
   `moracle-s1-r35`. That job has no `jobs.csv` row and no extracted rows.
   The coordinator, relaying the owner's explicit "Continue", authorized the
   protocol's single documented `-Resume`, launched detached from the
   Claude Code shell.
2. **Second interruption, 07:17:22.** The resumed driver (launched 07:16:44)
   logged `RESUME ... (session restart 1)` and passed the first preflight
   gates: freeze hashes, reused files, `verify_b3_freeze.py`, seeds,
   protected paths and the strict SSLib pin, all by 07:16:52. It then died
   while running the analyzer fixtures. Its stdout ends in `^C`. There was
   no exit line, and the process tree was gone. **The cause was not
   observed.** No reaper notice was issued this time. The Application log
   shows only an unrelated `tcollect.exe` crash (the owner's GAUSS GUI
   helper) at 07:21:56. No job, fit or measurement clock time ran in the
   resumed session.
3. **Stop recorded through the frozen path.** As the coordinator directed,
   `run_b3.ps1 -Stage S1 -Resume` was invoked once more, at 07:24:08. Its
   main-entry guard (restarts already 1) called `Stop-Study` before any
   preflight or job. It wrote `STOP.txt`, set `stopped = true` and ran the
   partial operational analysis (`summary_S1.json`). The driver exited with
   code 2. `jobs.csv` stayed at 120 rows and `fitstarts.csv` at 654 rows, and
   no preflight row was added.

The B3 v2 track is now **locked**: the driver refuses every stage. S2, S3,
S4 and cell K were never run.

## Authorization (pre-run commit `66bc5f3`)

`AUTHORIZATION.txt` was changed from `AUTHORIZE B3V2 S0` to exactly
`AUTHORIZE B3V2 S1` and committed on its own before any S1 job. The file is
outside the freeze manifest. Refusals were checked before the commit with
`-DryRun`:

| invocation | result |
|---|---|
| `-Stage S0` | `B3V2_REFUSED` (no S0 line, exit 4); with a temporary, uncommitted, reverted S0 line: `stage S0 already completed` (exit 4) |
| `-Stage S2` / `S3` / `S4` | `B3V2_REFUSED ... requires the line 'AUTHORIZE B3V2 S<k>'` (exit 4) |
| `-Stage K` | rejected by `ValidateSet` (not a stage) |
| `-Stage S1 -DryRun` | 600 jobs, 3,720 fit starts; plan total 14,625 |

`-PlanOnly` for S1 showed 200 `mout` jobs (40 with the floor arm, 9 fits
each), 200 `mwarp` jobs and 200 `moracle` jobs. All 200 study `moracle` jobs
had `needs=-` (a non-null empty list), 0 missing inputs and `omode=1`. Each
one's boot seeds equaled its `mwarp` seeds (200/200 CRN). That is the
Amendment A1 fix, as planned.

## Preflight (before execution)

| gate | standalone | driver session 1 | resumed session |
|---|---|---|---|
| `verify_b3_freeze.py` (manifest, 800 seeds, 6 copies, 23 same as v1, 98 v1 evidence pins, v1 `b0ed260a`, B2 `0e892a0a`) | `B3V2_FREEZE_OK 865a5ff2...` | pass | pass |
| v1 verifier | `B3_FREEZE_OK b0ed260a...` | (inside v2 verifier) | (inside) |
| driver frozen hashes (24), reused Q0/Phase C files, seeds regenerated | n/a | pass | pass |
| protected paths since `8b5774a`, clean tree | pass | pass (HEAD `66bc5f3`) | pass |
| `verify_sslib_pin.ps1 -Strict` | PASS (`a32885be`, 10 files, 2.1.2) | PASS | PASS |
| `test_analyze_b3.py` | 94/94 | 94/94 | interrupted here |
| `test_b3.py` | 30/30 | 30/30 | not reached |
| `test_run_b3_guards.ps1` (S1 line committed) | 31/31 | 31/31 | not reached |
| Stage 6 `quaidstvpfit_test.e` | 30/30 (3.8 s) | 30/30 | not reached |
| P5 `quaidstvp_loglik_xcheck_test.e` | 12/12 (1.0 s) | 12/12 | not reached |

The guard count was 40 under the S0 line and 31 under the S1 line. The
fixture set depends on which stage is authorized, and it passed in full both
times.

## What ran (session 1, 06:39:02 to 07:06:28)

The driver ran in plan order: slot 1 (design 1001), r = 1..35. Slots 2-4 and
slot 1 r 36..50 were not reached.

| quantity | value | frozen limit |
|---|---|---|
| planned S1 jobs | 600 (200 per family) | 600 |
| jobs recorded (`jobs.csv`, S1) | **104**: `mout` 35, `mwarp` 35, `moracle` 34; all `done`, 0 GAUSS errors, 0 timeouts, 0 budget kills, 0 memory kills | |
| jobs skipped (`skipped.csv`) | **0** | A1: skips count in the budget |
| jobs interrupted, unrecorded | **1** (`moracle-s1-r35`, host kill 1) | |
| planned jobs not run (stop) | 495 + the interrupted one = 496 (`NOT_RUN`) | |
| recorded fits in S1 (`fitstarts.csv` / `fits.csv`) | **654 / 654** = 35 x 6 + 10 x 3 (floor) + 35 x 6 + 34 x 6 | S1 3,720 |
| unrecorded optimizer starts | **6** (interrupted `moracle-s1-r35`: 6 starts begun, 5 FIT rows printed, no `B2_JOB_DONE`) | |
| optimizer starts actually executed in S1 | **660** (654 recorded + 6 interrupted) | <= 3,720 |
| v2 fits counted toward the ceiling | 759 (105 S0 + 654 S1) | 14,625 |
| study `moracle` jobs run in study mode (A1 path) | 34, all with an empty dependency list and executed (none skipped) | |

The interrupted job's partial stdout and stderr are preserved verbatim in
`results/hostkill_S1/`. The SHA-256 of `moracle-s1-r35.interrupted.stdout.txt`
is `dded832c...1ba4`, and of `.stderr.txt` it is `304f8331...394b`. The
resumed driver's stdout is in `resume_driver.interrupted.stdout.txt`. None of
these rows were extracted into the result tables. Its generated script
`gen/moracle-s1-r35.e` and dataset `work/y_1_1_2_35_3.fmt` (gitignored) were
left as they are.

## Failure budget (statuses only; B2 taxonomy)

| family | COMPLETE | non-COMPLETE in S1 | of which | per-stage limit (stop at >) | overall (stop at 17th) |
|---|---:|---:|---|---:|---:|
| outer (`mout`) | 35 | 0 | | 4 | 0 of 16 |
| warp (`mwarp`) | 35 | 0 | | 4 | 0 of 16 |
| oracle (`moracle`) | 33 | **1** | `LR_VIOLATION` at slot 1, r 18 (detail: "null LL exceeds alternative LL by more than tol") | 4 | 1 of 16 |

There were 0 INVALID, 0 CAPPED, 0 TIMEOUT, 0 REPLAY_MISMATCH and 0 SKIPPED
units. No unit had a capped start, and 0 clipped. The largest valid-start
gap the analyzer reports (`max_valid_start_gap`) is 0.476. That is an
operational optimizer-agreement diagnostic, recorded as reported and not
interpreted here. The analyzer returned `B3_CONTINUE` after every job up to
and including `mwarp-s1-r35` (`fits=759 skipped=0`). No failure-budget
threshold was approached.

## Floor checks (reoptimized floor arm, r <= 10)

10 of the planned 40 checks ran (slot 1, r = 1..10). **0 were material**
(`|dLR| > 4e-4`), and the largest `|dLR|` was 1.16e-8. The other 30 checks
(slots 2-4) were never reached. The stop rule (more than 2 material results)
was not triggered.

## Seeds and CRN

- Every recorded dataset carries its frozen `seeds.csv` seeds. The analyzer
  consistency check passed after every job.
- **CRN: 34/34 pairs pass.** Every study `moracle` `sims` row carries the
  boot seeds of its unit's `mwarp` row.
- `sims.csv` has 104 rows: kind 1 = 35, kind 2 = 35, kind 3 = 34. Replay
  happens only in S4, so 0 rows were replayed.
- INV-E-lite (S0) is unchanged: 240/240, max `|dLL|` 4.09e-12. Its 10 slot-1
  datasets equal the study `mout` datasets (10/10 sums).

## Wall, memory, session and checkpoint/resume history

| quantity | value | frozen limit |
|---|---|---|
| S1 measurement clock (session 1) | **27.28 min** | session 240 min |
| accumulated v2 wall (S0 + S1) | **33.04 min** | 795 min |
| resumed session | preflight only (07:16:47 to 07:17:22); measurement never started, clock unchanged | |
| sum of S1 GAUSS job walls | 1,157.3 s (19.3 min) | |
| mean (max) job wall | `mout` 11.6 (19.1) s; `mwarp` 11.0 (15.7) s; `moracle` 10.8 (16.4) s | outer timeout 900 s |
| peak working set | 46 MB max per job | 6,144 MB |
| free memory at job start | 1.81 to 2.76 GB | >= 1 GB |
| GAUSS processes | one tgauss at a time (driver-enforced). The owner's GAUSS GUI (PID 16204) was open throughout and was not touched. The other-GAUSS gate admitted every job. | 1 |
| restarts | 1 (the documented `-Resume` after host kill 1) | 1 per session |
| host kills in the S1 session | 2. Kill 1 was observed (reaper). Kill 2 is an unexplained `^C` during the resumed preflight. | second = stop |
| `-Continue` | not used (no session cap reached) | |
| reruns | **none**. No job id in `jobs.csv` was re-planned or rerun. The interrupted `moracle-s1-r35` was never recorded and was never re-executed. | never |

`run_state.json`: `stopped = true`, `stop_reason = "second host kill in one
S1 session after its documented restart"`, `restarts = 1`, S1 session
`end_reason = "stop"`, `stages_done = [S0]`.

## Integrity after the run

| check | result |
|---|---|
| `verify_b3_freeze.py` (v2) | `B3V2_FREEZE_OK 865a5ff2...` |
| v1 verifier | `B3_FREEZE_OK b0ed260a...` (98 v1 evidence pins pass inside the v2 verifier) |
| `verify_sslib_pin.ps1 -Strict` | PASS (`a32885be`) |
| paths changed since `8b5774a` outside this directory / `PROJECT_STATUS.md` | none |
| frozen files (`PROTOCOL.md`, `FREEZE.sha256`, seeds, harness, analyzer, driver), v1, B0/B1/B2, `src/`, `docs/`, `examples/`, `tests/`, `package.json`, `CHANGELOG.md` | unchanged |
| `git diff --check` | clean |

Committed evidence follows the S0 convention: the results CSVs
(`jobs.csv`, `fits.csv`, `fitstarts.csv`, `fitq.csv`, `sims.csv`,
`init.csv`, `nullq.csv`, `design.csv`, `outer.csv`, `warp.csv`,
`oracle.csv`, `floor.csv`), `run_log.txt`, `run_state.json`,
`preflight.csv`, `STOP.txt`, `summary_S1.json`, `gen/` and
`hostkill_S1/`. Per-job logs (`*.log`), `results/work/` and the
driver's `_job_*` temporaries stay local and gitignored. The temporaries
are byte-identical to the preserved copies in `hostkill_S1/`.

## Scope confirmation

- Run: v2 S1 only, partially (slot 1, r 1..35). There was one driver session
  plus one documented resume that ended in preflight, and one guard
  invocation that recorded the stop.
- Not run: S2, S3, S4, cell K, replay, the final B3 analysis, performance
  work. No LR level, p value, S_W, S_O, Delta, quantile law, verdict or
  claim was computed or reported. `outer.csv`, `warp.csv` and `oracle.csv`
  carry operational columns only. `summary_S1.json` has no LR column.
- No push, merge, tag or publication. The B2 REDESIGN verdict remains final.

## Residual risks and notes for the owner

1. **The track is locked by an operational stop, not a statistical one.**
   Under the frozen protocol, any continuation of B3 needs a new dated
   amendment and owner decision. Nothing here proposes one.
2. **The host environment is the binding risk.** Kill 1 came from Claude
   Code's memory reaper while the host had about 2.5 GB free. Detaching the
   resumed driver (WMI process creation) did not prevent kill 2, whose cause
   is unknown. A future run would need a quieter host (more free RAM, no
   reaper-managed parent process) to finish an S1-sized stage.
3. **Accounting nuance.** The 6 optimizer starts of the interrupted
   `moracle-s1-r35` ran but are not counted by the driver's fit counter,
   which counts recorded `fitstarts.csv` rows. Recorded starts are 654;
   executed starts are 660. Both are far below the 3,720 S1 and 14,625 total
   ceilings.
4. One oracle unit (slot 1, r 18) has status `LR_VIOLATION`. It counts in
   the failure budget (1 of 4 per stage, 1 of 16 overall). Its LR value was
   not inspected.
