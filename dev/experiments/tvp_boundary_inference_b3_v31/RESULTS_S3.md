# TVP-AIDS Phase B3, protocol v3.1: Stage S3 results (operational checkpoint)

_Measured 2026-10-29 (local; 16:20-18:15 UTC) under the frozen v3.1 protocol
(`PROTOCOL.md` = v1 + Amendment A1, HI-1, HF-1; freeze hash
`aea512920e831c197a9d374391d632dc36a608d9c2a7e1116c540871f2554f82`,
authorization commit `08ec300` = measurement HEAD). Run by the owner's
one-shot scheduled task `GAUSS-B3V31-S3-20261029-1120`, supervisor session
`20261029T162000Z-S3-796e1f19`. Audited read-only and recorded by Orca task
`task_72dce6daf43f`. Private dev-only checkpoint evidence. Per `PROTOCOL.md`
("Stages S1-S4"), checkpoints use operational quantities only: no LR level of
any COMPLETE unit, p value, S_W, S_O, Delta, size, coverage, calibration,
identification, boundary, convergence-speed or performance quantity is
computed, inspected or claimed._

## Verdict

**v3.1 S3 COMPLETED with no stop; the frozen S3 checkpoint gate passes.**
The HI-1.6 host gate passed all 11 items with a 60.82 s identical-path
canary (>= 60 s). The supervisor classified the driver exit `stage_done`
(not locking). All 34 S3 preflight checks passed. Exactly the 600 planned S3
jobs ran once (all `done`, none timed out, budget-, memory- or
GAUSS-error-killed, skipped, duplicated or rerun) and all 3,600 planned S3
fit starts were recorded: 3,594 with `rc` 0 / `valid` 1 and 6 with `rc` 2
(the frozen CMLMT iteration cap) / `valid` 0, all six in one warp unit. The
analyzer printed `B3_CONTINUE` after every job and the stage-completeness
check, then `B3_FINAL stage=S3 fits=11025`. S3 unit statuses: outer 200
COMPLETE, warp 198 COMPLETE + 1 LR_VIOLATION + 1 CAPPED, oracle 199 COMPLETE
+ 1 LR_VIOLATION; every family is within the frozen failure budgets. CRN
200/200 (S3), 600/600 cumulative. S3 has no floor checks by design (r <= 10
only; the 40 S1 checks are unchanged). No `STOP.txt`, `skipped.csv` or
`LOCKED.json`, no restart, no session cap.

This licenses only asking the owner for an explicit, separate **v3.1 S4
authorization**. S4 and cell K remain unrun; S4 is refused at this commit.
`AUTHORIZATION.txt` is still exactly `AUTHORIZE B3V31 S3`.

## Scheduler and supervisor isolation

| item | evidence |
|---|---|
| scheduled task | `\GAUSS-B3V31-S3-20261029-1120`: One Time Only, 2026-10-29 11:20, Last Run 11:20:00, Last Result 0, Next Run N/A, Status Ready, Start In = this directory, action `pythonw.exe -I -B b3v3_supervisor.py run-stage --stage S3` (read by `schtasks /query /v`; not changed) |
| supervisor | `pythonw.exe` PID 21552, stage mode, production config (canary **60 s**, heartbeat 30/90 s, RAM 4.0 GiB / 10 s / 300 s, flags `0x08000200`, `enforce_isolation` true, probe real, no `wrapper_extra`), `resume_of` null, `continue` false, started 16:20:00.619Z |
| ancestry | `pythonw.exe` (21552) `< svchost.exe` (2424) `< services.exe` (1488) `< wininit.exe` (1364); no agent image |
| console / job | `console_hwnd` 0, not visible; own job, 1 member, limit flags `0x0`, `job_agent_owned` false, 0 foreign non-agent members |
| host-file hashes in `start.json` | equal `FREEZE.sha256` (and S1/S2's) for `b3v3_canary.ps1` (`8f080b24...`), `b3v3_host.py` (`d55ded0a...`), `b3v3_launch_driver.ps1` (`acd3ec49...`), `b3v3_supervisor.py` (`777047a6...`) |
| canary and driver children | both `powershell.exe -NoProfile -NonInteractive -ExecutionPolicy Bypass -File b3v3_launch_driver.ps1 -Stage S3` (canary adds `-Canary -Seconds 60`; driver has no `-Resume`/`-Continue`, start records `resume` false, `continue` false), flags `0x08000200`, parent 21552, `console_hwnd` 0, in job (4 members, as at S0-S2), `job_agent_owned` false, 0 foreign non-agent members, no agents in job |
| heartbeat | 232 beats 16:20:00.656Z-18:15:09.233Z, max gap 30.07 s (stale limit 90 s), 0 power events (canary and driver) |

## Host gate (HI-1.6), `gate.json` passed = true

| # | item | evidence |
|---|---|---|
| 1 | `ram_floor` | 31 samples over 300 s, min 6.478 GiB (floor 4.0) |
| 2 | `ac_power` | ACLineStatus=1, battery 100% |
| 3 | `sleep_disabled` | AC standby idle 0, hibernate idle 0 |
| 4 | `no_pending_reboot` | indicators [] |
| 5 | `no_update_install` | procs [] |
| 6 | `no_resource_exhaustion` | 0 events in prior 3,600 s |
| 7 | `supervisor_fresh` | heartbeat age 0.7 s |
| 8 | `no_console` | `console_hwnd` 0, not visible |
| 9 | `no_agent_ancestry` | chain above, agents [] |
| 10 | `no_agent_job` | in job, flags 0x0, 1 member, not agent-owned, 0 foreign non-agent |
| 11 | `canary` | `canary_ok`, rc 0, marker true, **60.82 s** (>= 60, identical launch path) |

Canary: PID 10432, 16:25:00.852Z-16:26:01.671Z, stdout `CANARY_OK
seconds=60.1 steps=2`, `canary_exit.json` code 0 `returned`, stderr empty,
max heartbeat gap 30.01 s. Gate window: supervisor start 16:20:00.619Z to
`gate.json` 16:26:01.761Z (about 6.0 min: 300 s RAM window, then the 60 s
canary).

## Driver and exit classification

| item | value |
|---|---|
| driver child | PID 24996, 16:26:01.771Z-18:15:09.107Z, **6,547.34 s** (109.12 min) |
| `driver_exit.json` | code 0, `returned`; equals rc 0 (`0x00000000`) |
| `exit.json` | class **`stage_done`**, launched true, **locking false**, `jobs_at_exit` 1,816 rows, SHA-256 `63f9941b...7798cf` = raw SHA-256 of `results/jobs.csv` now |
| driver stderr | empty; `driver.stdout.txt` (1,205 lines) is byte-identical to the 1,205 `[S3]` lines of `run_log.txt` |
| preflight | 11:26:03-11:29:28 local (3 min 25 s), 34/34 PASS (HEAD `08ec3005`) |
| measurement | 11:29:28-13:15:09 local; `session_min` **105.6609**; S3 job walls sum 5,864.75 s |
| `run_state.json` | `stages_done` [S0, S1, S2, S3], `s0_passed` true, `restarts` 0, `stopped` false, four sessions (S0 `stage_done` at `9d17fbc`, S1 at `22a6300`, S2 at `22b5749`, S3 at `08ec300`, each 0 restarts), `elapsed_min` 297.6600 |
| lock / stop | no `results/supervisor/*/LOCKED.json`, no `results/STOP.txt`, no `skipped.csv`; exactly one S3 supervisor session directory (plus the committed S0, S1 and S2 ones) |
| one-shot / no rerun | task Next Run N/A; one S3 session, 0 restarts, 1,816 unique job ids (no duplicate), no `-Resume`/`-Continue`; 0 S3 `run_log` lines mention restart/resume/stop/error/lock; no `tgauss`/`gauss`/`pythonw` process running at audit time |

## Preflight (34 S3 rows, all PASS)

The same 34 checks as S0-S2 (host-layer items, the 11 gate items, freeze
hashes, reused Q0/Phase C files, `verify_b3_freeze.py`, seeds regenerated
identical, protected paths, strict sslib pin, analyzer/design/host/guard
fixtures, Stage 6 30/30, P5 12/12). Logs `results/logs/preflight_S3_*.log`
(8 files). `preflight.csv` now 136 rows (34 per stage S0-S3).

## Jobs and fits

| family | job type | S3 jobs | S3 fit starts | walls (s) |
|---|---|---:|---:|---|
| outer | `mout-sD-rR` (D 1..4, R 101..150) | 200 | 1,200 (6 each; no floor arm, r > 10) | sum 1,912.49, max 15.16 |
| warp | `mwarp-sD-rR` | 200 | 1,200 (6 each) | sum 2,075.42, max 179.91 (`mwarp-s4-r142`, the CAPPED unit below) |
| oracle | `moracle-sD-rR` (study mode) | 200 | 1,200 (6 each) | sum 1,876.84, max 14.88 |
| **S3 total** | | **600** | **3,600** | 5,864.75 |
| S2 (committed, unchanged) | `mout`/`mwarp`/`moracle`, r 51..100 | 600 | 3,600 | 5,295.11 |
| S1 (committed, unchanged) | `mout`/`mwarp`/`moracle`, r 1..50 | 600 | 3,720 | 5,563.61 |
| S0 (committed, unchanged) | `inve`, `geq-*` | 16 | 105 (in `geq/`) | 143.46 |
| **v3.1 to date** | | **1,816** | **11,025** | |

S3 fits by (kind, arm): (1,1) 600, (1,2) 600, (2,1) 600, (2,2) 600, (3,1)
600, (3,2) 600; every S3 arm has exactly 3 start rows (1,200 arms). 3,594
have `rc` 0 and `valid` 1; the other 6 are the six starts of warp unit
(1, 4, 2, 142, 2), each `rc` 2 (in the frozen `CAP_RCS` (2, 11), CMLMT max
iterations), `valid` 0, 501 iterations. `fits`, `fitq`, `fitstarts` each hold
10,920 rows with no duplicate (slot, hyp, r, kind, arm, start) key and the
identical key set. The S3 job set equals the planned set (4 designs x r
101..150 x 3 kinds) exactly. Every S3 job: `done` True; `timed_out`,
`budget_killed`, `mem_killed`, `gauss_error` all False; outer timeout 900 s;
peak working set max 46 MB (cap 6 GB); free memory at job start min 5.90 GB
(`moracle-s4-r105`), above the frozen 1 GB gate, no wait (the 3.12 GB
`min_free_gb_at_start` in `summary_S3.json` is cumulative, from S1 job
`moracle-s2-r36`). Clipped units 0. Units with capped starts 1 (the CAPPED
unit). Max valid-start gap (operational, `summary_S3.json`, cumulative)
unchanged at 1.0044, the S2 oracle unit (1, 2, 2, 55, 3); no S3 unit
exceeds it.

## Unit statuses and failure budget

| family | S3 COMPLETE | S3 LR_VIOLATION | S3 CAPPED | S3 INVALID / TIMEOUT / REPLAY_MISMATCH / NOT_RUN / SKIPPED | S3 planned | cumulative non-COMPLETE (S1 + S2 + S3) |
|---|---:|---:|---:|---:|---:|---:|
| outer | 200 | 0 | 0 | 0 | 200 | 4 (3 + 1 + 0) |
| warp | 198 | 1 | 1 | 0 | 200 | 4 (0 + 2 + 2) |
| oracle | 199 | 1 | 0 | 0 | 200 | 2 (1 + 0 + 1) |

Frozen budget (`PROTOCOL.md` stop rules; `analyze_b3.py` `MAX_BAD_STAGE` 4,
`MAX_BAD_TOTAL` 16; LR violations and CAPPED units count): a stop at more
than 4 non-COMPLETE units of one family in one stage, or at the 17th of one
family overall. S3: outer 0 of 4 allowed, warp 2 of 4, oracle 1 of 4.
Overall to date: outer 4, warp 4, oracle 2 of 16. **Within budget; no
stop.** These match `summary_S3.json` `counts` (outer 596 + 4 LR_VIOLATION;
warp 596 + 3 LR_VIOLATION + 1 CAPPED; oracle 598 + 2 LR_VIOLATION) and
`counts_by_stage`.

### The three S3 non-COMPLETE units (recorded, not repaired, rerun or excluded)

**Two LR_VIOLATION units.** The frozen B2 rule (`analyze_b2.lr_from`,
imported unchanged): with d = best-valid `LL_H1` (unrestricted, arm 2) -
best-valid `LL_H0` (gamma-null, arm 1), `d < -tol` is `LR_VIOLATION`, with
`tol = 1e-6 x tobs = 2e-4` total-LL units (tobs 200; LR scale 4e-4). Each
unit below had 3/3 valid starts per arm, `rc` 0 everywhere, no capped start.

| unit (cell, slot, hyp, r, kind) | job | `LL_H0` starts 1/2/3 | `LL_H1` starts 1/2/3 | d | 2d | \|d\| / tol |
|---|---|---|---|---:|---:|---:|
| (1, 3, 2, 150, 2) warp | `mwarp-s3-r150` | 1490.7956513475 (all three) | 1490.7925777812 (all three) | -3.0736e-03 | -6.1471e-03 | 15.4 |
| (1, 1, 2, 141, 3) oracle | `moracle-s1-r141` | 1486.4725064341 / 1486.4725064341 / **1486.5783004203** | 1486.4725064342 (all three) | -1.0579e-01 | -2.1159e-01 | 529 |

Both exceed the tolerance (by 15x and about 530x), so the classification is
unambiguous under the frozen rule.

**One CAPPED unit.** Warp unit (1, 4, 2, 142, 2), job `mwarp-s4-r142`
(wall 179.91 s, under the 900 s outer timeout): all 3 starts of both arms
ended `rc` 2 (iteration cap) with `valid` 0, so the null arm has no valid
start and the frozen B2 rule (`analyze_b3.unit_status`: no valid start and a
capped start -> `CAPPED`) classifies it `CAPPED`, `capped_starts` 6. This is
the first CAPPED unit in v3.1.

These are the expected frozen classifications: `LR_VIOLATION` and `CAPPED`
are statuses in the frozen B2 taxonomy, counted in the failure budget (as for
the S1 and S2 units). The other two family members of each unit are
COMPLETE: `mout-s3-r150` and `moracle-s3-r150`; `mout-s1-r141` and
`mwarp-s1-r141`; `mout-s4-r142` and `moracle-s4-r142` (the warp units ran
from their outer unit's saved theta_hat; `init`/`nullq` records exist for
all 200 S3 outer units). The numbers above were recomputed by this audit
from `fits.csv` and agree with the analyzer's statuses; d is the violation
amount only, not an LR level, and no COMPLETE unit's LR was formed. How these
units enter the S4 pools and estimands is fixed by the frozen analysis and is
not evaluated here.

## Floor, CRN, seeds and design

| check | result |
|---|---|
| floor | none in S3 by protocol (r <= 10 only); `floor.csv` still the 40 S1 rows, 0 material, max abs(dLR) 3.38e-8 (unchanged) |
| CRN | every S3 `moracle` `sims` row carries its unit's `mwarp` boot seeds: **200/200** (cumulative `crn_pairs` 600) |
| seeds | all 1,800 `sims` rows (600 S3) equal the frozen seed rule from `seeds.csv` (kind 1 outer streams, kinds 2/3 boot streams), 0 mismatches, 0 missing; 1,800 unique dataset tags, no duplicate dataset checksum |
| design | 1,801 rows (S0 1 + S1-S3 600 each); still exactly 4 distinct design checksums (one per slot), tobs 200 |
| INV-E-lite (S0) | unchanged: 240/240 rows, 10/10 `sim_match` |
| replay | 1,800 simulated, 0 replayed (replay is S4-only by protocol) |

## Row counts and "empirical_rows"

`verify_b3_freeze.py` now prints `empirical_rows=41882` = 28,282 (through
S2, see `RESULTS_S2.md`) + 13,600 S3 rows:

| file | through S2 | S3 rows | now |
|---|---:|---:|---:|
| `jobs.csv` | 1,216 | 600 | 1,816 |
| `fits.csv`, `fitq.csv`, `fitstarts.csv` | 7,320 each | 3,600 each | 10,920 each |
| `sims.csv` | 1,200 | 600 | 1,800 |
| `design.csv` | 1,201 | 600 | 1,801 |
| `init.csv`, `nullq.csv` | 400 each | 200 each | 600 each |
| `outer.csv`, `warp.csv`, `oracle.csv` (analyzer) | 400 each | 200 each | 600 each |
| `floor.csv` (analyzer) | 40 | 0 | 40 |
| `preflight.csv` (not counted) | 102 | 34 | 136 |

Other S3 outputs: `results/run_log.txt` +1,205 lines (3,652 now),
`summary_S3.json` (new), `gen/*.e` +600 job scripts (r 101..150),
`results/logs/` +608 (600 job + 8 preflight; 1,848 now), `results/work/`
+1,200 `.fmt` (a1 200, nq 200, p1 200, y 600; 3,630 files now), 15 S3
supervisor session files.

## What S3 establishes and what it does not

Establishes: the v3.1 supervised, console-less launch path ran a third full
600-job / 3,600-fit study stage on this host to `stage_done` without a host
kill, restart, stop, memory event or skipped job; the frozen operational
checks (statuses, failure budget, CRN, seeds, design) hold for r = 101..150
in all four designs and cumulatively for r = 1..150; the stage's evidence is
complete and pinned.

Does not establish: any LR distribution, p value, `warpSizeEstimate`,
`oracleWarpSizeEstimate`, `nuisanceEffect`, NC range check, decision-rule
verdict, boundary stratification, calibration, size, coverage or speed
result. Those are formed once, at the S4 final analysis, only if S4
completes with no stop and every dataset replays exactly. S1-S3 are three
quarters of the sample and are never analyzed inferentially on their own.
The job walls above are operational budget records, not a speed or
performance comparison.

Limitations of this audit: it is read-only and operational. It did not run
`test_b3v3_host.py` (it starts TEST-mode supervisor and canary processes;
its pass is the in-session preflight row), `analyze_b3.py` (writes summaries
and unit tables) or any `run_b3.ps1` invocation in this directory (including
`-DryRun`); the CAPPED unit's iteration-cap cause is reported as recorded,
not diagnosed; and the evidence hashes pin working-tree bytes as written
(see below), not a fresh checkout.

## Budget and cumulative cost (restated per HI-1.3)

| quantity | value |
|---|---|
| v3.1 fits | 11,025 of 14,625 (S0 105 + S1 3,720 + S2 3,600 + S3 3,600); **3,600 remaining** = exactly the S4 plan |
| v3.1 accumulated wall | 297.66 of 795 min (S0 2.46 + S1 95.98 + S2 93.55 + S3 105.66); **497.34 min remaining** |
| S3 session | 105.66 of 240 min (cap not reached) |
| failure budget remaining | per stage: 4 per family in S4 (S3's unused slack does not carry over); overall (stop at the 17th): outer 12, warp 12, oracle 14 more non-COMPLETE units tolerated |

Before v3: 978 recorded fits + 6 interrupted starts, 38.97 min. v3: 0 fits,
0 measurement min. v3.1: 11,025 fits, 297.66 min. **B3 project to date:
12,003 recorded fits + 6 interrupted starts, about 336.63 min.**

## Evidence committed

Committed unchanged: the S3-appended top-level tables and logs (`design`,
`fits`, `fitq`, `fitstarts`, `init`, `jobs`, `nullq`, `preflight`, `sims`,
`run_log.txt`, `run_state.json`), the rewritten analyzer unit tables
(`outer.csv`, `warp.csv`, `oracle.csv`), `summary_S3.json`, `gen/*.e` (600
S3 job scripts) and all 15 S3 supervisor session files (`heartbeat.log`
force-added past the repository-wide `*.log` ignore, as for S0-S2).
`results/logs/*.log` (1,848: 1,240 through S2 + 608 S3) and `results/work/`
(3,630 `.fmt`) stay untracked. All 7,388 non-README files under `results/`
(4,964 pinned at S2 + 2,424 new in S3), the ignored ones included, are
pinned by raw-byte SHA-256 in `S3_EVIDENCE.sha256` (SHA-256 of that
manifest: `8d3e5487181106bb1b0a9b5ce9a85f688fb4ba723f2a76393eebaa0bb7c8a172`;
same format and sort order as `S2_EVIDENCE.sha256`). The audit hashed every
`results/` file before any check (7,389 incl. README); the manifest equals
that as-found snapshot, `sha256sum -c S3_EVIDENCE.sha256` passes 7,388/7,388,
and a re-hash after all verifiers was identical. As for S0-S2, the hashes
are of the working-tree bytes as the run wrote them; a fresh checkout under
`* text=auto` may differ in CR bytes.

Prior evidence re-checked against its manifests and committed bytes:

- `S2_EVIDENCE.sha256` (4,964 files; unchanged at HEAD): 4,950
  byte-identical (the same 4,950 lines appear verbatim in
  `S3_EVIDENCE.sha256`); 10 S3-appended files (`design`, `fitq`, `fits`,
  `fitstarts`, `init`, `jobs`, `nullq`, `preflight`, `sims`, `run_log.txt`)
  still begin with exactly the pinned S2 bytes (raw-byte prefix match at a
  line boundary; the pinned bytes are the HEAD blobs, which hash to the S2
  pins); `outer.csv`, `warp.csv`, `oracle.csv` are rewritten by the analyzer
  in sorted unit order (frozen `analyze_b3.py` line 815), and their 401
  pinned S2 lines appear byte-identical, in order, as a subsequence of the
  601 current lines, with the 200 inserted rows all r 101..150;
  `run_state.json` is the driver's state file, rewritten in place by design,
  and its committed version still hashes to the S2 pin.
- `S1_EVIDENCE.sha256` (2,540 files; checked against the blobs of `2b76d93`):
  2,526 byte-identical; the same 10 appended files keep the exact S1 prefix;
  the three analyzer tables keep their 201 pinned lines as an in-order
  subsequence; `run_state.json` S1 version at `2b76d93` hashes to its pin.
- `S0_EVIDENCE.sha256` (112 files; against `0db630e`): 101 byte-identical,
  the same 10 appended files keep the exact S0 prefix, `run_state.json` S0
  version at `0db630e` hashes to its pin.
- `git diff --numstat HEAD -- results/`: 0 deleted lines in every file
  except `run_state.json` (3 updated fields: `session_head`, `elapsed_min`,
  `stages_done`, plus the appended S3 session record); the S0-S2 supervisor
  sessions and every other committed byte are unchanged. `FREEZE.sha256`,
  `PROTOCOL.md`, `AUTHORIZATION.txt`, every file listed in `FREEZE.sha256`
  and all prior manifests have no diff against HEAD.

## Audit commands (read-only; no GAUSS launch)

| command (from this directory unless noted) | result |
|---|---|
| `python -I -B verify_b3_freeze.py` | `B3V31_FREEZE_OK aea512920e83... files=35 same_as_v3=30 derived=7 new=4 seeds=800 v3_evidence=68 ... v3_lock=driver_error authorization=S3 measurement=started empirical_rows=41882` |
| `python -I -B test_analyze_b3.py` | ALL 94 CHECKS PASSED |
| `python -I -B test_b3.py` | ALL 30 CHECKS PASSED |
| `python -I -B test_b3v31_wrapper_path.py` | ALL 43 CHECKS PASSED (stand-in driver, throwaway dirs) |
| `powershell -File test_run_b3_guards.ps1` | ALL 31 CHECKS PASSED (temp dirs) |
| `powershell -File scripts\verify_sslib_pin.ps1 -Strict` (repo root) | PASS (`a32885be...`, 10 files, 2.1.2) |
| v1 / v2 / v3 `verify_b3_freeze.py` | `B3_FREEZE_OK b0ed260a...`, `B3V2_FREEZE_OK 865a5ff2...`, `B3V3_FREEZE_OK 8dec086b...` |
| `schtasks /query /tn GAUSS-B3V31-S3-20261029-1120 /v` | as in the table above |
| independent scratch Python audit (CSV/JSON reads only) | jobs/fits/keys/statuses/violations/capped/CRN/seeds/design/rows as reported above |
| prefix/subsequence check of `S0`/`S1`/`S2_EVIDENCE.sha256` | as reported above |
| `sha256sum -c S3_EVIDENCE.sha256` | 7,388/7,388 OK |
| SHA-256 of every `results/` file before and after the verifiers | identical (7,389 files incl. README) |

## Next owner decision gate

Whether to authorize **v3.1 S4** (a committed `AUTHORIZE B3V31 S4` line,
then a new one-shot task `GAUSS-B3V31-S4-<date>-<hhmm>` registered from the
owner's own shell with `--stage S4` and no mode argument, per HI-1.8;
r = 151..200, 600 jobs / 3,600 fits, then the frozen replay of every
simulated dataset (4 replay jobs, 0 fits) and the single final analysis;
240-min session, 60 s canary). Nothing here authorizes it.
