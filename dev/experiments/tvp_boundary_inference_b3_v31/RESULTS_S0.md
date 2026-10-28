# TVP-AIDS Phase B3, protocol v3.1: Stage S0 results (gates only)

_Measured 2026-10-28 under the frozen v3.1 protocol (`PROTOCOL.md` = v1 +
Amendment A1, HI-1, HF-1; freeze hash
`aea512920e831c197a9d374391d632dc36a608d9c2a7e1116c540871f2554f82`,
authorization commit `9d17fbc` = measurement HEAD). Run by the owner's
one-shot scheduled task `GAUSS-B3V31-S0-20261028-1730`, supervisor session
`20261028T223001Z-S0-ce900f01`. Audited read-only by Orca task
`task_66b5e376f6d3`. Private dev-only gate evidence. No LR level, p value,
size, coverage, calibration, identification, boundary, convergence-speed or
performance quantity is computed, inspected or claimed._

## Verdict

**v3.1 S0 PASSED.** The HI-1.6 host gate passed all 11 items with a 601.44 s
identical-path canary. The supervisor classified the driver exit
`stage_done` (not locking). All 34 preflight checks passed. G-EQ reproduced
the committed B2 rows bitwise (30/30 table comparisons), the theta_hat-mode
oracle equaled the warp rows (15/15), and INV-E-lite passed (240/240, max
`|dLL|` 4.09e-12). All 16 planned jobs ran once, and all 105 planned fits
were attempted and completed. No job failed, timed out, was skipped,
duplicated or rerun. There is no `STOP.txt`, `skipped.csv` or `LOCKED.json`,
no restart and no session cap.

Analyzer gate line: `B3_S0_GATES_PASS inv_e_lite_max_abs_dll=4.093e-12
inv_e_lite_rows=240 geq_equal=45/45 geq_fits=105 crn_pairs=5`.

This licenses only asking the owner for an explicit, separate **v3.1 S1
authorization** (`AUTHORIZE B3V31 S1`, its own one-shot task). S1-S4 and
cell K remain unrun and refused. `AUTHORIZATION.txt` is still exactly
`AUTHORIZE B3V31 S0`.

## Scheduler and supervisor isolation

| item | evidence |
|---|---|
| scheduled task | `\GAUSS-B3V31-S0-20261028-1730`: One Time Only, 2026-10-28 17:30, Last Run 17:30:00, Last Result 0, Next Run N/A, Start In = this directory, action `pythonw.exe -I -B b3v3_supervisor.py run-stage --stage S0` (read by `schtasks /query`; not changed) |
| supervisor | `pythonw.exe` PID 27420, stage mode, production config (canary 600 s, heartbeat 30/90 s, RAM 4.0 GiB / 10 s / 300 s, flags `0x08000200`, `enforce_isolation` true, probe real), `resume_of` null, `continue` false |
| ancestry | `pythonw.exe < svchost.exe < services.exe < wininit.exe` (no agent image) |
| console / job | `console_hwnd` 0; own job, 1 member, `job_agent_owned` false, 0 foreign members |
| host-file hashes in `start.json` | equal the frozen manifest for `b3v3_canary.ps1`, `b3v3_host.py`, `b3v3_launch_driver.ps1`, `b3v3_supervisor.py` |
| canary and driver children | both `powershell.exe -NoProfile -NonInteractive -File b3v3_launch_driver.ps1`, flags `0x08000200`, parent 27420, `console_hwnd` 0, `job_agent_owned` false, 0 foreign members, no agents in job |
| heartbeat | 44 beats 22:30:01Z-22:51:10Z, max gap 30.04 s (stale limit 90 s), 0 power events |

## Host gate (HI-1.6), `gate.json` passed = true

| # | item | evidence |
|---|---|---|
| 1 | `ram_floor` | 31 samples over 300 s, min 6.975 GiB (floor 4.0) |
| 2 | `ac_power` | ACLineStatus=1, battery 100% |
| 3 | `sleep_disabled` | AC standby idle 0, hibernate idle 0 |
| 4 | `no_pending_reboot` | indicators [] |
| 5 | `no_update_install` | procs [] |
| 6 | `no_resource_exhaustion` | 0 events in prior 3,600 s |
| 7 | `supervisor_fresh` | heartbeat age 1.2 s |
| 8 | `no_console` | `console_hwnd` 0, not visible |
| 9 | `no_agent_ancestry` | chain above, agents [] |
| 10 | `no_agent_job` | in job, flags 0x0, 1 member, not agent-owned |
| 11 | `canary` | `canary_ok`, rc 0, marker true, 601.44 s (>= 600) |

Canary: PID 12344, 22:35:01.247Z-22:45:02.683Z, stdout `CANARY_OK
seconds=600.8 steps=20`, `canary_exit.json` code 0 returned, stderr empty.
Gate window: supervisor start 22:30:01Z to `gate.json` 22:45:02.778Z
(about 15.0 min: 300 s RAM window, then the 600 s canary).

## Driver and exit classification

| item | value |
|---|---|
| driver child | PID 9524, 22:45:02.787Z-22:51:10.174Z, **367.39 s** |
| `driver_exit.json` | code 0, `returned`; equals rc 0 (`0x00000000`) |
| `exit.json` | class **`stage_done`**, launched true, **locking false**, `jobs_at_exit` 16 rows, SHA-256 `771e2914...751e1` = raw SHA-256 of `results/jobs.csv` now |
| driver stderr | empty |
| preflight | 17:45:04-17:48:41 local (3 min 37 s), 34/34 PASS |
| measurement | 17:48:41-17:51:10 local; `session_min` 2.4649; job walls sum 143.46 s |
| `run_state.json` | `stages_done` [S0], `s0_passed` true, `restarts` 0, `stopped` false, one session, `end_reason` `stage_done`, head `9d17fbc` |
| lock / stop | no `results/supervisor/LOCKED.json`, no `results/STOP.txt`, no `skipped.csv`; exactly one supervisor session directory |
| one-shot / no rerun | the task's Next Run is N/A; one session, 16 unique job ids, 0 restarts; no GAUSS process running at audit time |

## Preflight (34 rows, all PASS)

15 driver host-layer checks (session dir, stage mode, driver parent is the
supervisor, helper is the driver's child, wrapper start record, supervisor
fresh, gate recorded 11 items / age 1.7 s / canary 601.44 s, the 11 gate items
re-recorded, driver no agent ancestry / no console / no agent job, ledger),
then: driver freeze hashes (35 files, `aea51292...`), reused Q0/Phase C
files, `verify_b3_freeze.py` (`authorization=S0 measurement=started
empirical_rows=0`), seeds regenerated identical, protected paths since
`0613c3f` and clean tree, strict sslib pin (`a32885be...`, 2.1.2),
`test_analyze_b3.py` 94/94, `test_b3.py` 30/30, `test_b3v3_host.py` 70/70,
`test_run_b3_guards.ps1` 40/40, Stage 6 `quaidstvpfit_test.e` 30/30 (6.76 s),
P5 `quaidstvp_loglik_xcheck_test.e` 12/12 (1.12 s).

## Jobs and fits

| job type | jobs | fits | walls (s) |
|---|---:|---:|---|
| `inve-s1` (INV-E-lite) | 1 | 0 | 2.21 |
| `geq-mout-s1-r1..5` | 5 | 45 (9 each) | sum 56.24, max 13.01 |
| `geq-mwarp-s1-r1..5` | 5 | 30 (6 each) | sum 42.51, max 10.09 |
| `geq-moracle-s1-r1..5` (theta_hat) | 5 | 30 (6 each) | sum 42.50, max 10.13 |
| **total** | **16** | **105** | 143.46 |

Every job: `done` True, `timed_out`, `budget_killed`, `mem_killed`,
`gauss_error` all False; peak working set max 46 MB; free memory at start
min 6.81 GB. All 105 fits have `rc` 0 and `valid` 1; no duplicate
(slot, hyp, r, kind, arm, start) key. Analyzer after every job:
`B3_CONTINUE`. Fit ceiling 14,625 respected (105 used).

## G-EQ and invariance

| check | result |
|---|---|
| B3 vs B2 (slot 1, hyp 2, r 1..5, kinds `mout`/`mwarp`; `fits`, `fitq`, `sims`; text-equal except `fits.sec`) | 30/30 equal, row counts 9 + 6 per unit |
| theta_hat oracle vs B3 `mwarp` (except `kind`, `fits.sec`) | 15/15 equal |
| `geq_units.csv` | 15 units, all `COMPLETE` (outer 5, warp 5, oracle 5); 0 INVALID / CAPPED / TIMEOUT / LR_VIOLATION / REPLAY_MISMATCH / NOT_RUN / SKIPPED |
| CRN pairs on oracle rows | 5 |
| INV-E-lite | 240/240 rows (10 datasets x 3 Q x 8 c), all finite, max `|dLL|` 4.0927e-12, 0 over 1e-7 |

Independent re-check (this audit, a scratch Python script reading the CSVs
only): B3-vs-B2 30/30 and oracle-vs-warp 15/15 reproduced field by field
against `../tvp_boundary_inference_b2/results/`; INV-E-lite 240 rows, 10
datasets, 3 Q ids, 8 c ids, no duplicate key, same max `|dLL|`.

## What the 682 "empirical rows" are

`verify_b3_freeze.py` now prints `empirical_rows=682`: the data rows (header
excluded) of its study-table list, summed over `results/` and
`results/geq/`. `preflight.csv` (34) is not in the list. They are **all
S0 gate rows**, not S1-S4 study rows:

| file | rows | content |
|---|---:|---|
| `jobs.csv` | 16 | the 16 S0 job records |
| `inve.csv` | 240 | INV-E-lite LL comparisons |
| `invsim.csv` | 10 | INV-E-lite dataset checksums |
| `design.csv` | 1 | cell-1 slot-1 design checksum used by INV-E-lite |
| `geq.csv` | 45 | G-EQ comparison verdicts |
| `geq_units.csv` | 15 | G-EQ unit statuses |
| `geq/fits.csv`, `geq/fitq.csv`, `geq/fitstarts.csv` | 105 each | the 105 G-EQ fits (B2 seeds) |
| `geq/sims.csv` | 15 | G-EQ simulated-dataset checksums |
| `geq/design.csv` | 15 | G-EQ design checksums |
| `geq/init.csv`, `geq/nullq.csv` | 5 each | G-EQ `mout` init / null-Q records |
| `fits.csv`, `fitq.csv`, `fitstarts.csv`, `sims.csv`, `init.csv`, `nullq.csv`, `replay.csv`, `geq/inve.csv`, `geq/invsim.csv`, `geq/replay.csv` | 0 | header only |

327 top-level + 355 under `geq/` = 682. The study tables (`fits`, `fitq`,
`sims`, `init`, `nullq`, `replay`) are empty and no `outer.csv`,
`warp.csv`, `oracle.csv` or `floor.csv` exists: no study unit ran. The G-EQ
rows reuse B2 tags and seeds and are never pooled into study inference. No
LR, p value, size or calibration quantity was formed from any of them.

## Cumulative B3 cost (restated per HI-1.3)

Before v3: 978 recorded fits + 6 interrupted starts, 38.97 min. v3: 0 fits,
0 measurement min (locked `driver_error`). v3.1 S0: 105 fits, 2.46 min
(`session_min` 2.4649). **B3 project to date: 1,083 recorded fits + 6
interrupted starts, about 41.43 min.** v3.1 remaining ceilings: 14,520 fits
and about 792.5 of 795 min.

## Evidence committed

58 `results/` files are committed unchanged: the 14 CSVs at top level and
10 under `geq/`, `gen/*.e` (16), `run_log.txt`, `run_state.json`,
`summary_S0.json`, and all 15 supervisor session files (`heartbeat.log`
force-added past the repository-wide `*.log` ignore, as for the v3 session
evidence in `a797a10`). `results/logs/*.log` (24, `*.log` ignore) and
`results/work/` (30 `.fmt`, namespace ignore) stay untracked, as in the v1
and v2 S0 commits. All 112 non-README files under `results/`, the ignored
ones included, are pinned by raw-byte SHA-256 in `S0_EVIDENCE.sha256`
(SHA-256 of that manifest: `21df5cdb...60314`). The hashes are of the
working-tree bytes as the run wrote them; the repository's `* text=auto` /
`core.autocrlf` stores text normalized, so a fresh checkout may differ in
CR bytes and should be compared with CR removed. Every `results/` file was
byte-identical before and after this audit's tests.

## Audit commands (read-only; no GAUSS launch)

| command (from this directory unless noted) | result |
|---|---|
| `python -I -B verify_b3_freeze.py` | `B3V31_FREEZE_OK aea512920e83... files=35 same_as_v3=30 derived=7 new=4 seeds=800 v3_evidence=68 ... v3_lock=driver_error authorization=S0 measurement=started empirical_rows=682` |
| `python -I -B test_analyze_b3.py` | ALL 94 CHECKS PASSED |
| `python -I -B test_b3.py` | ALL 30 CHECKS PASSED |
| `python -I -B test_b3v31_wrapper_path.py` | ALL 43 CHECKS PASSED (stand-in driver, throwaway dirs) |
| `powershell -File test_run_b3_guards.ps1` | ALL 40 CHECKS PASSED (temp dirs) |
| `powershell -File scripts\verify_sslib_pin.ps1 -Strict` (repo root) | PASS (`a32885be...`, 10 files, 2.1.2) |
| v1 / v2 / v3 `verify_b3_freeze.py` | `B3_FREEZE_OK b0ed260a...`, `B3V2_FREEZE_OK 865a5ff2...`, `B3V3_FREEZE_OK 8dec086b...` |
| `schtasks /query /tn GAUSS-B3V31-S0-20261028-1730 /v` | as in the table above |
| SHA-256 of every `results/` file before and after the tests | identical (113 files) |

Not run: `test_b3v3_host.py` (it starts TEST-mode supervisor and canary
processes; its 70/70 is the in-session preflight row), `analyze_b3.py`
(writes summaries and `geq*.csv`), any `run_b3.ps1` invocation in this
directory (including `-DryRun`), and anything that launches GAUSS.

## Next owner decision gate

Whether to authorize **v3.1 S1** (a committed `AUTHORIZE B3V31 S1` line,
then a new one-shot task `GAUSS-B3V31-S1-<date>-<hhmm>` registered from the
owner's own shell with `--stage S1`, per HI-1.8; 600 jobs / 3,720 fits,
240-min session, 60 s canary). Nothing here authorizes it.
