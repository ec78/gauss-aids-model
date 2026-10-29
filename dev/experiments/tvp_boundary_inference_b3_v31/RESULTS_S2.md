# TVP-AIDS Phase B3, protocol v3.1: Stage S2 results (operational checkpoint)

_Measured 2026-10-29 (local; 13:00-14:43 UTC) under the frozen v3.1 protocol
(`PROTOCOL.md` = v1 + Amendment A1, HI-1, HF-1; freeze hash
`aea512920e831c197a9d374391d632dc36a608d9c2a7e1116c540871f2554f82`,
authorization commit `22b5749` = measurement HEAD). Run by the owner's
one-shot scheduled task `GAUSS-B3V31-S2-20261029-0800`, supervisor session
`20261029T130001Z-S2-b1c8ea5a`. Audited read-only by Orca task
`task_8ceaae83a7ca`. Private dev-only checkpoint evidence. Per `PROTOCOL.md`
("Stages S1-S4"), checkpoints use operational quantities only: no LR level of
any COMPLETE unit, p value, S_W, S_O, Delta, size, coverage, calibration,
identification, boundary, convergence-speed or performance quantity is
computed, inspected or claimed._

## Verdict

**v3.1 S2 COMPLETED with no stop; the frozen S2 checkpoint gate passes.**
The HI-1.6 host gate passed all 11 items with a 61.01 s identical-path
canary (>= 60 s). The supervisor classified the driver exit `stage_done`
(not locking). All 34 S2 preflight checks passed. Exactly the 600 planned S2
jobs ran once (all `done`, none timed out, budget-, memory- or
GAUSS-error-killed, skipped, duplicated or rerun) and all 3,600 planned S2
fits were recorded (`rc` 0, `valid` 1). The analyzer printed `B3_CONTINUE`
after every job and the stage-completeness check, then `B3_FINAL stage=S2
fits=7425`. S2 unit statuses: outer 199 COMPLETE + 1 LR_VIOLATION, warp 198
COMPLETE + 2 LR_VIOLATION, oracle 200 COMPLETE; every family is within the
frozen failure budgets. CRN 200/200 (S2), 400/400 cumulative. S2 has no
floor checks by design (r <= 10 only; the 40 S1 checks are unchanged). No
`STOP.txt`, `skipped.csv` or `LOCKED.json`, no restart, no session cap.

This licenses only asking the owner for an explicit, separate **v3.1 S3
authorization**. S3-S4 and cell K remain unrun and refused.
`AUTHORIZATION.txt` is still exactly `AUTHORIZE B3V31 S2`.

## Scheduler and supervisor isolation

| item | evidence |
|---|---|
| scheduled task | `\GAUSS-B3V31-S2-20261029-0800`: One Time Only, 2026-10-29 08:00, Last Run 08:00:00, Last Result 0, Next Run N/A, Status Ready, Start In = this directory, action `pythonw.exe -I -B b3v3_supervisor.py run-stage --stage S2` (read by `schtasks /query /v`; not changed) |
| supervisor | `pythonw.exe` PID 10660, stage mode, production config (canary **60 s**, heartbeat 30/90 s, RAM 4.0 GiB / 10 s / 300 s, flags `0x08000200`, `enforce_isolation` true, probe real, no `wrapper_extra`), `resume_of` null, `continue` false, started 13:00:01.427Z |
| ancestry | `pythonw.exe` (10660) `< svchost.exe` (2424) `< services.exe` (1488) `< wininit.exe` (1364); no agent image |
| console / job | `console_hwnd` 0, not visible; own job, 1 member, limit flags `0x0`, `job_agent_owned` false, 0 foreign non-agent members |
| host-file hashes in `start.json` | equal `FREEZE.sha256` (and S1's) for `b3v3_canary.ps1` (`8f080b24...`), `b3v3_host.py` (`d55ded0a...`), `b3v3_launch_driver.ps1` (`acd3ec49...`), `b3v3_supervisor.py` (`777047a6...`) |
| canary and driver children | both `powershell.exe -NoProfile -NonInteractive -ExecutionPolicy Bypass -File b3v3_launch_driver.ps1 -Stage S2` (canary adds `-Canary -Seconds 60`; driver has no `-Resume`/`-Continue`, start records `resume` false, `continue` false), flags `0x08000200`, parent 10660, `console_hwnd` 0, in job (4 members, as at S0/S1), `job_agent_owned` false, 0 foreign non-agent members, no agents in job |
| heartbeat | 208 beats 13:00:01.476Z-14:43:13.217Z, max gap 30.09 s (stale limit 90 s), 0 power events (canary and driver) |

## Host gate (HI-1.6), `gate.json` passed = true

| # | item | evidence |
|---|---|---|
| 1 | `ram_floor` | 31 samples over 300 s, min 5.732 GiB (floor 4.0) |
| 2 | `ac_power` | ACLineStatus=1, battery 100% |
| 3 | `sleep_disabled` | AC standby idle 0, hibernate idle 0 |
| 4 | `no_pending_reboot` | indicators [] |
| 5 | `no_update_install` | procs [] |
| 6 | `no_resource_exhaustion` | 0 events in prior 3,600 s |
| 7 | `supervisor_fresh` | heartbeat age 1.1 s |
| 8 | `no_console` | `console_hwnd` 0, not visible |
| 9 | `no_agent_ancestry` | chain above, agents [] |
| 10 | `no_agent_job` | in job, flags 0x0, 1 member, not agent-owned, 0 foreign non-agent |
| 11 | `canary` | `canary_ok`, rc 0, marker true, **61.01 s** (>= 60, identical launch path) |

Canary: PID 27584, 13:05:01.690Z-13:06:02.703Z, stdout `CANARY_OK
seconds=60.2 steps=2`, `canary_exit.json` code 0 `returned`, stderr empty,
max heartbeat gap 30.02 s. Gate window: supervisor start 13:00:01.427Z to
`gate.json` 13:06:02.798Z (about 6.0 min: 300 s RAM window, then the 60 s
canary).

## Driver and exit classification

| item | value |
|---|---|
| driver child | PID 19640, 13:06:02.802Z-14:43:13.100Z, **5,830.30 s** (97.17 min) |
| `driver_exit.json` | code 0, `returned`; equals rc 0 (`0x00000000`) |
| `exit.json` | class **`stage_done`**, launched true, **locking false**, `jobs_at_exit` 1,216 rows, SHA-256 `c7d43c8a...e3ed4b` = raw SHA-256 of `results/jobs.csv` now |
| driver stderr | empty |
| preflight | 08:06:05-08:09:39 local (3 min 34 s), 34/34 PASS (HEAD `22b57493`) |
| measurement | 08:09:39-09:43:13 local; `session_min` **93.5503**; S2 job walls sum 5,295.11 s |
| `run_state.json` | `stages_done` [S0, S1, S2], `s0_passed` true, `restarts` 0, `stopped` false, three sessions (S0 `stage_done` at `9d17fbc`, S1 at `22a6300`, S2 at `22b5749`, each 0 restarts), `elapsed_min` 191.9990 |
| lock / stop | no `results/supervisor/*/LOCKED.json`, no `results/STOP.txt`, no `skipped.csv`; exactly one S2 supervisor session directory (plus the committed S0 and S1 ones) |
| one-shot / no rerun | task Next Run N/A; one S2 session, 0 restarts, 1,216 unique job ids (no duplicate), no `-Resume`/`-Continue`; 0 S2 `run_log` lines mention restart/resume/stop/error/lock; no `tgauss`/`gauss`/`pythonw` process running at audit time |

## Preflight (34 S2 rows, all PASS)

The same 34 checks as S0/S1 (host-layer items, the 11 gate items, freeze
hashes, reused Q0/Phase C files, `verify_b3_freeze.py`, seeds regenerated
identical, protected paths, strict sslib pin, analyzer/design/host/guard
fixtures, Stage 6 30/30, P5 12/12). Logs `results/logs/preflight_S2_*.log`
(8 files). `preflight.csv` now 102 rows (34 per stage S0/S1/S2).

## Jobs and fits

| family | job type | S2 jobs | S2 fits | walls (s) |
|---|---|---:|---:|---|
| outer | `mout-sD-rR` (D 1..4, R 51..100) | 200 | 1,200 (6 each; no floor arm, r > 10) | sum 1,778.84, max 13.75 |
| warp | `mwarp-sD-rR` | 200 | 1,200 (6 each) | sum 1,767.75, max 13.13 |
| oracle | `moracle-sD-rR` (study mode) | 200 | 1,200 (6 each) | sum 1,748.52, max 12.03 |
| **S2 total** | | **600** | **3,600** | 5,295.11 |
| S1 (committed, unchanged) | `mout`/`mwarp`/`moracle`, r 1..50 | 600 | 3,720 | 5,563.61 |
| S0 (committed, unchanged) | `inve`, `geq-*` | 16 | 105 (in `geq/`) | 143.46 |
| **v3.1 to date** | | **1,216** | **7,425** | |

S2 fits by (kind, arm): (1,1) 600, (1,2) 600, (2,1) 600, (2,2) 600, (3,1)
600, (3,2) 600. All 3,600 have `rc` 0 and `valid` 1; every S2 arm has
exactly 3 start rows (1,200 arms). `fits`, `fitq`, `fitstarts` each hold
7,320 rows with no duplicate (slot, hyp, r, kind, arm, start) key and the
identical key set. The S2 job set equals the planned set (4 designs x r
51..100 x 3 kinds) exactly. Every S2 job: `done` True; `timed_out`,
`budget_killed`, `mem_killed`, `gauss_error` all False; outer timeout 900 s;
peak working set max 46 MB (cap 6 GB); free memory at job start min 6.10 GB
(`mout-s4-r54`), above the frozen 1 GB gate, no wait. Capped starts 0,
clipped units 0. Max valid-start gap (operational, `summary_S2.json`,
cumulative) 1.0044, at the null arm of oracle unit (1, 2, 2, 55, 3), which
is COMPLETE; the frozen cell-E rules carry no stop on this gap (S1 max was
0.737).

## Unit statuses and failure budget

| family | S2 COMPLETE | S2 LR_VIOLATION | S2 INVALID / CAPPED / TIMEOUT / REPLAY_MISMATCH / NOT_RUN / SKIPPED | S2 planned | cumulative non-COMPLETE (S1 + S2) |
|---|---:|---:|---:|---:|---:|
| outer | 199 | 1 | 0 | 200 | 4 (3 + 1) |
| warp | 198 | 2 | 0 | 200 | 2 (0 + 2) |
| oracle | 200 | 0 | 0 | 200 | 1 (1 + 0) |

Frozen budget (`PROTOCOL.md` stop rules; `analyze_b3.py` `MAX_BAD_STAGE` 4,
`MAX_BAD_TOTAL` 16; LR violations count): a stop at more than 4
non-COMPLETE units of one family in one stage, or at the 17th of one family
overall. S2: outer 1 of 4 allowed, warp 2 of 4, oracle 0 of 4. Overall to
date: outer 4, warp 2, oracle 1 of 16. **Within budget; no stop.** These
match `summary_S2.json` `counts` and `counts_by_stage`.

### The three S2 LR_VIOLATION units (recorded, not repaired, rerun or excluded)

The frozen B2 rule (`analyze_b2.lr_from`, imported unchanged): with
d = best-valid `LL_H1` (unrestricted, arm 2) - best-valid `LL_H0`
(gamma-null, arm 1), `d < -tol` is `LR_VIOLATION`, with
`tol = 1e-6 x tobs = 2e-4` total-LL units (tobs 200; LR scale 4e-4). Each
unit below had 3/3 valid starts per arm, `rc` 0 everywhere, no capped start.

| unit (cell, slot, hyp, r, kind) | job | `LL_H0` starts 1/2/3 | `LL_H1` starts 1/2/3 | d | 2d | \|d\| / tol |
|---|---|---|---|---:|---:|---:|
| (1, 2, 2, 79, 1) outer | `mout-s2-r79` | 1487.4750240259 / **1487.6277312995** / 1487.6277312995 | 1487.4882645310 (all three) | -1.3947e-01 | -2.7893e-01 | 697 |
| (1, 1, 2, 72, 2) warp | `mwarp-s1-r72` | 1500.9234811927 (all three) | 1500.7800542417 (all three) | -1.4343e-01 | -2.8685e-01 | 717 |
| (1, 4, 2, 66, 2) warp | `mwarp-s4-r66` | 1491.0002319302 / **1491.0282758923** / 1491.0002319303 | 1491.0269281921 (all three) | -1.3477e-03 | -2.6954e-03 | 6.7 |

All three exceed the tolerance (by 6.7x to about 700x), so the classification
is unambiguous under the frozen rule, and it is the expected frozen
classification: `LR_VIOLATION` is a status in the frozen B2 taxonomy, counted
in the failure budget (as for the four S1 units). The other two family
members of each unit are COMPLETE: `mwarp-s2-r79` and `moracle-s2-r79`;
`mout-s1-r72` and `moracle-s1-r72`; `mout-s4-r66` and `moracle-s4-r66` (the
two warp units ran from their outer unit's saved theta_hat; `init`/`nullq`
records exist for all 200 S2 outer units). The numbers above were recomputed
by this audit from `fits.csv` and agree with the analyzer's statuses; d is
the violation amount only, not an LR level, and no COMPLETE unit's LR was
formed. How these units enter the S4 pools and estimands is fixed by the
frozen analysis and is not evaluated here.

## Floor, CRN, seeds and design

| check | result |
|---|---|
| floor | none in S2 by protocol (r <= 10 only); `floor.csv` still the 40 S1 rows, 0 material, max abs(dLR) 3.38e-8 (unchanged) |
| CRN | every S2 `moracle` `sims` row carries its unit's `mwarp` boot seeds: **200/200** (cumulative `crn_pairs` 400) |
| seeds | all 1,200 `sims` rows (600 S2) equal the frozen seed rule from `seeds.csv` (kind 1 outer streams, kinds 2/3 boot streams), 0 mismatches, 0 missing; 1,200 unique dataset tags, no duplicate dataset checksum |
| design | 1,201 rows (S0 1 + S1 600 + S2 600); still exactly 4 distinct design checksums (one per slot), tobs 200 |
| INV-E-lite (S0) | unchanged: 240/240 rows, 10/10 `sim_match` |
| replay | 1,200 simulated, 0 replayed (replay is S4-only by protocol) |

## Row counts and "empirical_rows"

`verify_b3_freeze.py` now prints `empirical_rows=28282` = 14,682 (through
S1, see `RESULTS_S1.md`) + 13,600 S2 rows:

| file | through S1 | S2 rows | now |
|---|---:|---:|---:|
| `jobs.csv` | 616 | 600 | 1,216 |
| `fits.csv`, `fitq.csv`, `fitstarts.csv` | 3,720 each | 3,600 each | 7,320 each |
| `sims.csv` | 600 | 600 | 1,200 |
| `design.csv` | 601 | 600 | 1,201 |
| `init.csv`, `nullq.csv` | 200 each | 200 each | 400 each |
| `outer.csv`, `warp.csv`, `oracle.csv` (analyzer) | 200 each | 200 each | 400 each |
| `floor.csv` (analyzer) | 40 | 0 | 40 |
| `preflight.csv` (not counted) | 68 | 34 | 102 |

Other S2 outputs: `results/run_log.txt` +1,205 lines (2,447 now),
`summary_S2.json` (new), `gen/*.e` +600 job scripts (r 51..100),
`results/logs/` +608 (600 job + 8 preflight; 1,240 now), `results/work/`
+1,200 `.fmt` (a1 200, nq 200, p1 200, y 600; 2,430 files now), 15 S2
supervisor session files.

## What S2 establishes and what it does not

Establishes: the v3.1 supervised, console-less launch path ran a second full
600-job / 3,600-fit study stage on this host to `stage_done` without a host
kill, restart, stop, memory event or skipped job; the frozen operational
checks (statuses, failure budget, CRN, seeds, design) hold for r = 51..100
in all four designs and cumulatively for r = 1..100; the stage's evidence is
complete and pinned.

Does not establish: any LR distribution, p value, `warpSizeEstimate`,
`oracleWarpSizeEstimate`, `nuisanceEffect`, NC range check, decision-rule
verdict, boundary stratification, calibration, size, coverage or speed
result. Those are formed once, at the S4 final analysis, only if S3-S4
complete with no stop and every dataset replays exactly. S1 + S2 are half
of the sample and are never analyzed inferentially on their own.

## Budget and cumulative cost (restated per HI-1.3)

| quantity | value |
|---|---|
| v3.1 fits | 7,425 of 14,625 (S0 105 + S1 3,720 + S2 3,600); **7,200 remaining** = exactly the S3-S4 plan (2 x 3,600) |
| v3.1 accumulated wall | 192.00 of 795 min (S0 2.46 + S1 95.98 + S2 93.55); **603.00 min remaining** |
| S2 session | 93.55 of 240 min (cap not reached) |
| failure budget remaining | per stage: 4 per family in each of S3, S4 (S2's unused slack does not carry over); overall (stop at the 17th): outer 12, warp 14, oracle 15 more non-COMPLETE units tolerated |

Before v3: 978 recorded fits + 6 interrupted starts, 38.97 min. v3: 0 fits,
0 measurement min. v3.1: 7,425 fits, 192.00 min. **B3 project to date:
8,403 recorded fits + 6 interrupted starts, about 230.97 min.**

## Evidence committed

Committed unchanged: the S2-appended top-level tables and logs (`design`,
`fits`, `fitq`, `fitstarts`, `init`, `jobs`, `nullq`, `preflight`, `sims`,
`run_log.txt`, `run_state.json`), the rewritten analyzer unit tables
(`outer.csv`, `warp.csv`, `oracle.csv`), `summary_S2.json`, `gen/*.e` (600
S2 job scripts) and all 15 S2 supervisor session files (`heartbeat.log`
force-added past the repository-wide `*.log` ignore, as for S0/S1).
`results/logs/*.log` (1,240: 632 through S1 + 608 S2) and `results/work/`
(2,430 `.fmt`) stay untracked. All 4,964 non-README files under `results/`
(2,540 pinned at S1 + 2,424 new in S2), the ignored ones included, are
pinned by raw-byte SHA-256 in `S2_EVIDENCE.sha256` (SHA-256 of that
manifest: `88e6e278971571ab9ade396d42d62bee1dd647cf412b571e698dea449769d7fe`).
The audit hashed every `results/` file before any check (4,965 incl.
README); the manifest equals that as-found snapshot, and a re-hash after all
verifiers was identical. As for S0/S1, the hashes are of the working-tree
bytes as the run wrote them; a fresh checkout under `* text=auto` may differ
in CR bytes.

Prior evidence re-checked against its manifests and committed bytes:

- `S1_EVIDENCE.sha256` (2,540 files; manifest SHA-256 `18e27f93...`
  unchanged at HEAD): 2,526 byte-identical; 10 S2-appended files (`design`,
  `fitq`, `fits`, `fitstarts`, `init`, `jobs`, `nullq`, `preflight`, `sims`,
  `run_log.txt`) still begin with exactly the pinned S1 bytes (raw-byte
  prefix hash match at a line boundary); `outer.csv`, `warp.csv`,
  `oracle.csv` are rewritten by the analyzer in sorted unit order (frozen
  `analyze_b3.py` line 815), and their 201 pinned S1 lines (header + 200
  rows) appear byte-identical, in order, as a subsequence of the 401 current
  lines, with the 200 inserted rows all r 51..100; the committed HEAD blobs
  of these three files hash to the S1 pins; `run_state.json` is the driver's
  state file, rewritten in place by design, and its committed version still
  hashes to the S1 pin (CRLF restored).
- `S0_EVIDENCE.sha256` (112 files; `21df5cdb...` unchanged): 101
  byte-identical, the same 10 appended files keep the exact S0 prefix,
  `run_state.json` S0 version at `0db630e` unchanged.
- `git diff --numstat HEAD -- results/`: 0 deleted lines in every file
  except `run_state.json` (3 updated fields: `session_head`, `elapsed_min`,
  `stages_done`); the S0 and S1 supervisor sessions and every other
  committed byte are unchanged. `FREEZE.sha256`, `PROTOCOL.md`,
  `AUTHORIZATION.txt` and both prior manifests have no diff against HEAD.

## Audit commands (read-only; no GAUSS launch)

| command (from this directory unless noted) | result |
|---|---|
| `python -I -B verify_b3_freeze.py` | `B3V31_FREEZE_OK aea512920e83... files=35 same_as_v3=30 derived=7 new=4 seeds=800 v3_evidence=68 ... v3_lock=driver_error authorization=S2 measurement=started empirical_rows=28282` |
| `python -I -B test_analyze_b3.py` | ALL 94 CHECKS PASSED |
| `python -I -B test_b3.py` | ALL 30 CHECKS PASSED |
| `python -I -B test_b3v31_wrapper_path.py` | ALL 43 CHECKS PASSED (stand-in driver, throwaway dirs) |
| `powershell -File test_run_b3_guards.ps1` | ALL 31 CHECKS PASSED (temp dirs) |
| `powershell -File scripts\verify_sslib_pin.ps1 -Strict` (repo root) | PASS (`a32885be...`, 10 files, 2.1.2) |
| v1 / v2 / v3 `verify_b3_freeze.py` | `B3_FREEZE_OK b0ed260a...`, `B3V2_FREEZE_OK 865a5ff2...`, `B3V3_FREEZE_OK 8dec086b...` |
| `schtasks /query /tn GAUSS-B3V31-S2-20261029-0800 /v` | as in the table above |
| independent scratch Python audit (CSV/JSON reads only) | jobs/fits/keys/statuses/violations/CRN/seeds/design/rows as reported above |
| prefix/subsequence check of `S0_EVIDENCE.sha256`, `S1_EVIDENCE.sha256` | as reported above |
| SHA-256 of every `results/` file before and after the verifiers | identical (4,965 files incl. README) |

Not run: `test_b3v3_host.py` (it starts TEST-mode supervisor and canary
processes; its pass is the in-session preflight row), `analyze_b3.py`
(writes summaries and unit tables), any `run_b3.ps1` invocation in this
directory (including `-DryRun`), any scheduler action, and anything that
launches GAUSS.

## Next owner decision gate

Whether to authorize **v3.1 S3** (a committed `AUTHORIZE B3V31 S3` line,
then a new one-shot task `GAUSS-B3V31-S3-<date>-<hhmm>` registered from the
owner's own shell with `--stage S3` and no mode argument, per HI-1.8;
r = 101..150, 600 jobs / 3,600 fits, 240-min session, 60 s canary). Nothing
here authorizes it.
