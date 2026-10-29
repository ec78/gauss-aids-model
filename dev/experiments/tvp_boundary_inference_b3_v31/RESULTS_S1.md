# TVP-AIDS Phase B3, protocol v3.1: Stage S1 results (operational checkpoint)

_Measured 2026-10-28 (local; 2026-10-29 UTC) under the frozen v3.1 protocol
(`PROTOCOL.md` = v1 + Amendment A1, HI-1, HF-1; freeze hash
`aea512920e831c197a9d374391d632dc36a608d9c2a7e1116c540871f2554f82`,
authorization commit `22a6300` = measurement HEAD). Run by the owner's
one-shot scheduled task `GAUSS-B3V31-S1-20261028-2200`, supervisor session
`20261029T030000Z-S1-e0278efa`. Audited read-only by Orca task
`task_b6e0cb7ac0f7`. Private dev-only checkpoint evidence. Per `PROTOCOL.md`
("Stages S1-S4"), checkpoints use operational quantities only: no LR level of
any COMPLETE unit, p value, S_W, S_O, Delta, size, coverage, calibration,
identification, boundary, convergence-speed or performance quantity is
computed, inspected or claimed._

## Verdict

**v3.1 S1 COMPLETED with no stop; the frozen S1 checkpoint gate passes.**
The HI-1.6 host gate passed all 11 items with a 60.78 s identical-path
canary (>= 60 s at S1). The supervisor classified the driver exit
`stage_done` (not locking). All 34 S1 preflight checks passed. Exactly the
600 planned S1 jobs ran once (all `done`, none timed out, budget-, memory- or
GAUSS-error-killed, skipped, duplicated or rerun) and all 3,720 planned S1
fits were recorded (`rc` 0, `valid` 1). The analyzer printed `B3_CONTINUE`
after every job and the stage-completeness check, then `B3_FINAL stage=S1
fits=3825`. Unit statuses: outer 197 COMPLETE + 3 LR_VIOLATION, warp 200
COMPLETE, oracle 199 COMPLETE + 1 LR_VIOLATION; every family is within the
frozen failure budgets. Floor 40/40 checked, 0 material. CRN 200/200. No
`STOP.txt`, `skipped.csv` or `LOCKED.json`, no restart, no session cap.

This licenses only asking the owner for an explicit, separate **v3.1 S2
authorization**. S2-S4 and cell K remain unrun and refused.
`AUTHORIZATION.txt` is still exactly `AUTHORIZE B3V31 S1`.

## Scheduler and supervisor isolation

| item | evidence |
|---|---|
| scheduled task | `\GAUSS-B3V31-S1-20261028-2200`: One Time Only, 2026-10-28 22:00, Last Run 22:00:00, Last Result 0, Next Run N/A, Status Ready, Start In = this directory, action `pythonw.exe -I -B b3v3_supervisor.py run-stage --stage S1` (read by `schtasks /query`; not changed) |
| supervisor | `pythonw.exe` PID 18252, stage mode, production config (canary **60 s**, heartbeat 30/90 s, RAM 4.0 GiB / 10 s / 300 s, flags `0x08000200`, `enforce_isolation` true, probe real, no `wrapper_extra`), `resume_of` null, `continue` false |
| ancestry | `pythonw.exe < svchost.exe < services.exe < wininit.exe` (no agent image) |
| console / job | `console_hwnd` 0, not visible; own job, 1 member, limit flags `0x0`, `job_agent_owned` false, 0 foreign non-agent members |
| host-file hashes in `start.json` | equal `FREEZE.sha256` for `b3v3_canary.ps1` (`8f080b24...`), `b3v3_host.py` (`d55ded0a...`), `b3v3_launch_driver.ps1` (`acd3ec49...`), `b3v3_supervisor.py` (`777047a6...`) |
| canary and driver children | both `powershell.exe -NoProfile -NonInteractive -ExecutionPolicy Bypass -File b3v3_launch_driver.ps1 -Stage S1` (canary adds `-Canary -Seconds 60`; driver has no `-Resume`/`-Continue`), flags `0x08000200`, parent 18252, `console_hwnd` 0, in job (4 members, as at S0), `job_agent_owned` false, 0 foreign non-agent members, no agents in job |
| heartbeat | 212 beats 03:00:00.923Z-04:45:28.318Z, max gap 30.08 s (stale limit 90 s), 0 power events (canary and driver) |

## Host gate (HI-1.6), `gate.json` passed = true

| # | item | evidence |
|---|---|---|
| 1 | `ram_floor` | 31 samples over 300 s, min 6.899 GiB (floor 4.0) |
| 2 | `ac_power` | ACLineStatus=1, battery 100% |
| 3 | `sleep_disabled` | AC standby idle 0, hibernate idle 0 |
| 4 | `no_pending_reboot` | indicators [] |
| 5 | `no_update_install` | procs [] |
| 6 | `no_resource_exhaustion` | 0 events in prior 3,600 s |
| 7 | `supervisor_fresh` | heartbeat age 0.9 s |
| 8 | `no_console` | `console_hwnd` 0, not visible |
| 9 | `no_agent_ancestry` | chain above, agents [] |
| 10 | `no_agent_job` | in job, flags 0x0, 1 member, not agent-owned, 0 foreign non-agent |
| 11 | `canary` | `canary_ok`, rc 0, marker true, **60.78 s** (>= 60, identical launch path) |

Canary: PID 22632, 03:05:01.109Z-03:06:01.889Z, stdout `CANARY_OK
seconds=60.1 steps=2`, `canary_exit.json` code 0 `returned`, stderr empty,
max heartbeat gap 30.01 s. Gate window: supervisor start 03:00:00.900Z to
`gate.json` 03:06:01.982Z (about 6.0 min: 300 s RAM window, then the 60 s
canary).

## Driver and exit classification

| item | value |
|---|---|
| driver child | PID 13720, 03:06:01.987Z-04:45:28.206Z, **5,966.22 s** (99.44 min) |
| `driver_exit.json` | code 0, `returned`; equals rc 0 (`0x00000000`) |
| `exit.json` | class **`stage_done`**, launched true, **locking false**, `jobs_at_exit` 616 rows, SHA-256 `c15753af...a5be8b` = raw SHA-256 of `results/jobs.csv` now |
| driver stderr | empty |
| preflight | 22:06:03-22:09:28 local (3 min 25 s), 34/34 PASS |
| measurement | 22:09:28-23:45:28 local; `session_min` **95.9838**; S1 job walls sum 5,563.61 s |
| `run_state.json` | `stages_done` [S0, S1], `s0_passed` true, `restarts` 0, `stopped` false, two sessions (S0 `stage_done` at `9d17fbc`, S1 `stage_done` at `22a6300`), `elapsed_min` 98.4487 |
| lock / stop | no `results/supervisor/LOCKED.json`, no `results/STOP.txt`, no `skipped.csv`; exactly one S1 supervisor session directory (plus the committed S0 one) |
| one-shot / no rerun | task Next Run N/A; one S1 session, 0 restarts, 616 unique job ids, no `-Resume`/`-Continue`; no `tgauss`/`gauss`/`pythonw` process running at audit time |

## Preflight (34 S1 rows, all PASS)

The same 34 checks as S0, re-run for S1: 15 driver host-layer checks
(session dir, stage mode, driver parent is the supervisor, helper is the
driver's child, wrapper start record, supervisor fresh, gate recorded, the 11
gate items, driver no agent ancestry / no console / no agent job, ledger),
then driver freeze hashes, reused Q0/Phase C files, `verify_b3_freeze.py`,
seeds regenerated identical, protected paths, strict sslib pin,
`test_analyze_b3.py`, `test_b3.py`, `test_b3v3_host.py`,
`test_run_b3_guards.ps1`, Stage 6 `quaidstvpfit_test.e` and P5
`quaidstvp_loglik_xcheck_test.e`. Their logs are
`results/logs/preflight_S1_*.log` (8 files).

## Jobs and fits

| family | job type | S1 jobs | S1 fits | walls (s) |
|---|---|---:|---:|---|
| outer | `mout-sD-rR` (D 1..4, R 1..50) | 200 | 1,320 (6 each + 3-fit floor arm for R <= 10: 40 x 3 = 120) | sum 1,909.84, max 13.97 |
| warp | `mwarp-sD-rR` | 200 | 1,200 (6 each) | sum 1,852.32, max 13.97 |
| oracle | `moracle-sD-rR` (study mode) | 200 | 1,200 (6 each) | sum 1,801.45, max 13.53 |
| **S1 total** | | **600** | **3,720** | 5,563.61 |
| S0 (committed, unchanged) | `inve`, `geq-*` | 16 | 105 (in `geq/`) | 143.46 |
| **v3.1 to date** | | **616** | **3,825** | |

Fits by (kind, arm): (1,1) 600, (1,2) 600, (1,3) 120, (2,1) 600, (2,2) 600,
(3,1) 600, (3,2) 600. All 3,720 S1 fits have `rc` 0 and `valid` 1; no
duplicate (slot, hyp, r, kind, arm, start) key in `fits`, `fitq` or
`fitstarts`, and the three tables carry the identical key set. The S1 job
set equals the planned set (4 designs x 50 r x 3 kinds) exactly. Every job:
`done` True; `timed_out`, `budget_killed`, `mem_killed`, `gauss_error` all
False; outer timeout 900 s; peak working set max 46 MB (cap 6 GB); free
memory at job start min 3.12 GB (`moracle-s2-r36`; a stretch of slot-2 jobs
r 36-43 started at 3.12-3.55 GB), above the frozen 1 GB gate, no wait.
Capped starts 0, clipped units 0, max valid-start gap 0.737 (operational,
from `summary_S1.json`).

## Unit statuses and failure budget

| family | COMPLETE | LR_VIOLATION | INVALID / CAPPED / TIMEOUT / REPLAY_MISMATCH / NOT_RUN / SKIPPED | planned (S1) |
|---|---:|---:|---:|---:|
| outer | 197 | 3 | 0 | 200 |
| warp | 200 | 0 | 0 | 200 |
| oracle | 199 | 1 | 0 | 200 |

Frozen budget (`PROTOCOL.md` stop rules; `analyze_b3.py` `MAX_BAD_STAGE` 4,
`MAX_BAD_TOTAL` 16; LR violations count): a stop at more than 4
non-COMPLETE units of one family in one stage, or at the 17th of one family
overall. S1: outer 3 of 4 allowed (1 of slack), warp 0, oracle 1. Overall
to date: outer 3, warp 0, oracle 1 of 16. **Within budget; no stop.**

### The four LR_VIOLATION units (recorded, not repaired, rerun or excluded)

The frozen B2 rule (`analyze_b2.lr_from`, imported unchanged): with
d = best-valid `LL_H1` (unrestricted, arm 2) - best-valid `LL_H0`
(gamma-null, arm 1), `d < -tol` is `LR_VIOLATION`, with
`tol = 1e-6 x tobs = 2e-4` total-LL units (LR scale 4e-4). Each unit below
had 3/3 valid starts per arm, `rc` 0 everywhere, no capped start, and all
three starts of each arm converged to the same LL to the printed digits;
the unrestricted arm's common optimum lies below the null arm's.

| unit (cell, slot, hyp, r, kind) | job | best `LL_H0` (start) | best `LL_H1` (start) | d | 2d | \|d\| / tol |
|---|---|---:|---:|---:|---:|---:|
| (1, 1, 2, 40, 1) outer | `mout-s1-r40` | 1507.3692796451 (2) | 1507.1784104252 (2) | -1.9087e-01 | -3.8174e-01 | 954 |
| (1, 2, 2, 24, 1) outer | `mout-s2-r24` | 1484.1797945999 (1) | 1484.1731633777 (1) | -6.6312e-03 | -1.3262e-02 | 33 |
| (1, 3, 2, 24, 1) outer | `mout-s3-r24` | 1502.3757195130 (1) | 1502.3693470341 (1) | -6.3725e-03 | -1.2745e-02 | 32 |
| (1, 1, 2, 18, 3) oracle | `moracle-s1-r18` | 1497.1900090906 (2) | 1496.9772585455 (3) | -2.1275e-01 | -4.2550e-01 | 1,064 |

All four exceed the tolerance by one to three orders of magnitude, so the
classification is unambiguous, and it is the expected frozen classification:
`LR_VIOLATION` is a status in the frozen B2 taxonomy, counted in the failure
budget, and B2's own committed `outer.csv` holds 3 such rows. The other two
family members of each of these units are COMPLETE (the `mwarp` jobs of the
three outer units ran from their saved theta_hat: `init`/`nullq` records
exist for all 200 outer units). The numbers above were recomputed by
this audit from `fits.csv` and agree with the analyzer's statuses; d is the
violation amount only, not an LR level, and no COMPLETE unit's LR was formed.
How these units enter the S4 pools and estimands is fixed by the frozen
analysis and is not evaluated here.

## Floor, CRN, seeds and design

| check | result |
|---|---|
| floor (reoptimized arm, r <= 10 per design) | 40/40 checked (10 per slot), all finite, **0 material** (material = abs(dLR) > 4e-4 or unevaluable), max abs(dLR) 3.38e-8; stop only at > 2 |
| CRN | every `moracle` `sims` row carries its unit's `mwarp` boot seeds: **200/200** |
| seeds | all 600 `sims` rows equal the frozen seed rule (kind 1 streams 1/2, kinds 2/3 streams 3/4), 0 mismatches, all in `seeds.csv`; no duplicate dataset |
| design | 600 S1 rows (150 per slot) + the S0 row; exactly 4 distinct design checksums (one per slot, slot 1 equal to S0's) |
| INV-E-lite datasets vs study `mout` | 10/10 slot-1 datasets equal (`summary_S1.json` `sim_match`) |
| replay | 600 simulated, 0 replayed (replay is S4-only by protocol) |

## Row counts and "empirical_rows"

`verify_b3_freeze.py` now prints `empirical_rows=14682` = 682 S0 gate rows
(see `RESULTS_S0.md`) + 14,000 S1 rows:

| file | S0 rows | S1 rows | now |
|---|---:|---:|---:|
| `jobs.csv` | 16 | 600 | 616 |
| `fits.csv`, `fitq.csv`, `fitstarts.csv` | 0 each | 3,720 each | 3,720 each |
| `sims.csv` | 0 | 600 | 600 |
| `design.csv` | 1 | 600 | 601 |
| `init.csv`, `nullq.csv` | 0 each | 200 each | 200 each |
| `outer.csv`, `warp.csv`, `oracle.csv` (analyzer) | - | 200 each | 200 each |
| `floor.csv` (analyzer) | - | 40 | 40 |
| `preflight.csv` (not counted) | 34 | 34 | 68 |

The unit tables carry operational columns only (`status`, `detail`,
`clipped`, gaps, capped starts, iterations, wall); the LR columns appear in
S4 only.

## What S1 establishes and what it does not

Establishes: the v3.1 supervised, console-less launch path ran a full
600-job / 3,720-fit study stage on this host to `stage_done` without a host
kill, restart, stop, memory event or skipped job; the frozen operational
checks (statuses, failure budget, floor, CRN, seeds, design) hold for
r = 1..50 in all four designs; the stage's evidence is complete and pinned.

Does not establish: any LR distribution, p value, `warpSizeEstimate`,
`oracleWarpSizeEstimate`, `nuisanceEffect`, NC range check, decision-rule
verdict, boundary stratification, calibration, size, coverage or speed
result. Those are formed once, at the S4 final analysis, only if S2-S4
complete with no stop and every dataset replays exactly. S1 is a quarter of
the sample and is never analyzed inferentially on its own.

## Budget and cumulative cost (restated per HI-1.3)

| quantity | value |
|---|---|
| v3.1 fits | 3,825 of 14,625 (S0 105 + S1 3,720); **10,800 remaining** = exactly the S2-S4 plan (3 x 3,600) |
| v3.1 accumulated wall | 98.45 of 795 min (S0 2.46 + S1 95.98); **696.55 min remaining** |
| S1 session | 95.98 of 240 min (cap not reached) |
| failure budget remaining | per stage: 4 per family in each of S2, S3, S4 (S1's unused slack does not carry over); overall (stop at the 17th): outer 13, warp 16, oracle 15 more non-COMPLETE units tolerated |

Before v3: 978 recorded fits + 6 interrupted starts, 38.97 min. v3: 0 fits,
0 measurement min. v3.1: 3,825 fits, 98.45 min. **B3 project to date: 4,803
recorded fits + 6 interrupted starts, about 137.42 min.**

## Evidence committed

Committed unchanged: the S1-appended top-level tables and logs (`design`,
`fits`, `fitq`, `fitstarts`, `init`, `jobs`, `nullq`, `preflight`, `sims`,
`run_log.txt`, `run_state.json`), the new analyzer outputs (`outer.csv`,
`warp.csv`, `oracle.csv`, `floor.csv`, `summary_S1.json`), `gen/*.e` (600
S1 job scripts) and all 15 S1 supervisor session files (`heartbeat.log`
force-added past the repository-wide `*.log` ignore, as for S0).
`results/logs/*.log` (632: 24 S0 + 608 S1, `*.log` ignore) and
`results/work/` (1,230 `.fmt`: 30 S0 + 1,200 S1, namespace ignore) stay
untracked. All 2,540 non-README files under `results/`, the ignored ones
included, are pinned by raw-byte SHA-256 in `S1_EVIDENCE.sha256` (SHA-256 of
that manifest: `18e27f93a60c615e65c2db4fdcdb5d5ddccb91fe11d9314d66a999d8c235cfcb`).
As for S0, the hashes are of the working-tree bytes as the run wrote them; a
fresh checkout under `* text=auto` may differ in CR bytes.

S0 evidence: `S0_EVIDENCE.sha256` (112 files) re-checked: 101 files
byte-identical; 10 files that S1 appended to (`design`, `fitq`, `fits`,
`fitstarts`, `init`, `jobs`, `nullq`, `preflight`, `sims`, `run_log.txt`)
still begin with exactly the pinned S0 bytes (raw-byte prefix hash match at
a line boundary); `run_state.json` is the driver's state file, rewritten in
place by design, and its S0 version committed at `0db630e` still hashes to
the pinned value (CRLF restored). The diff of `results/` against `22a6300`
has 0 deleted lines outside `run_state.json`'s 3 updated fields; the S0
supervisor session and every other committed S0 byte are unchanged.

## Audit commands (read-only; no GAUSS launch)

| command (from this directory unless noted) | result |
|---|---|
| `python -I -B verify_b3_freeze.py` | `B3V31_FREEZE_OK aea512920e83... files=35 same_as_v3=30 derived=7 new=4 seeds=800 v3_evidence=68 ... v3_lock=driver_error authorization=S1 measurement=started empirical_rows=14682` |
| `python -I -B test_analyze_b3.py` | ALL 94 CHECKS PASSED |
| `python -I -B test_b3.py` | ALL 30 CHECKS PASSED |
| `python -I -B test_b3v31_wrapper_path.py` | ALL 43 CHECKS PASSED (stand-in driver, throwaway dirs) |
| `powershell -File test_run_b3_guards.ps1` | ALL 31 CHECKS PASSED (temp dirs) |
| `powershell -File scripts\verify_sslib_pin.ps1 -Strict` (repo root) | PASS (`a32885be...`, 10 files, 2.1.2) |
| v1 / v2 / v3 `verify_b3_freeze.py` | `B3_FREEZE_OK b0ed260a...`, `B3V2_FREEZE_OK 865a5ff2...`, `B3V3_FREEZE_OK 8dec086b...` |
| `schtasks /query /tn GAUSS-B3V31-S1-20261028-2200 /v` | as in the table above |
| independent scratch Python audit (CSV reads only) | jobs/fits/keys/statuses/violations/floor/CRN/seeds/design as reported above |
| SHA-256 of every `results/` file before and after the tests | identical (2,541 files incl. README) |

Not run: `test_b3v3_host.py` (it starts TEST-mode supervisor and canary
processes; its pass is the in-session preflight row), `analyze_b3.py`
(writes summaries and unit tables), any `run_b3.ps1` invocation in this
directory (including `-DryRun`), and anything that launches GAUSS.

## Next owner decision gate

Whether to authorize **v3.1 S2** (a committed `AUTHORIZE B3V31 S2` line,
then a new one-shot task `GAUSS-B3V31-S2-<date>-<hhmm>` registered from the
owner's own shell with `--stage S2` and no mode argument, per HI-1.8;
r = 51..100, 600 jobs / 3,600 fits, 240-min session, 60 s canary). Nothing
here authorizes it.
