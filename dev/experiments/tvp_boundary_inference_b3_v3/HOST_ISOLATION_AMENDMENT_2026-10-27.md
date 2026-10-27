# TVP-AIDS Phase B3, protocol v3: Host-Isolation Amendment HI-1 (2026-10-27)

_Drafted and frozen 2026-10-27, Orca task `task_910a7379604b`. Private and
dev-only. **Zero-measurement:** frozen before any v3 job. No GAUSS study
job, optimized study fit, simulation, replay, empirical S0-S4 stage or cell
K ran, and no LR level, p value, S_W, S_O, Delta, size, calibration,
identification, inference, convergence-speed or performance quantity was
computed, inspected or claimed. **Nothing is authorized:**
`AUTHORIZATION.txt` holds no `AUTHORIZE` line, so the supervisor and the
driver refuse S0-S4, and K is not a stage._

The label is **HI-1** ("Host-Isolation Amendment 1"). It is deliberately not
"A2": `PROTOCOL.md` already uses A2 for the A2 holdout analysis cell (O8).

## HI-1.0 Basis and authority

- Supersedes protocol v2 **operationally only**. v2 freeze
  `865a5ff246da5892c8f5fe50ff901f938077420a8dea3c8bd546392c2561983f`; v2 S1
  STOP evidence commit `33d28c1`; host diagnostic commit `2d77148`
  (`../tvp_boundary_inference_b3_v2/HOST_DIAGNOSTIC.md`: interruption 1 =
  Claude Code's background-shell memory reaper; interruption 2 unattributed,
  leading hypothesis a console-control/close event on the visible WMI
  console).
- Owner authority for this task: draft, implement the operational harness
  needed to validate it, freeze, and commit locally. Not authorized:
  configuring Task Scheduler or any system state, running v3 S0-S4/K, any
  empirical B3 study fit, push, merge, tag or publication.
- The frozen owner defaults (task brief, 2026-10-27) are HI-1.3 to HI-1.6.

## HI-1.1 Namespace and protected evidence

- New namespace `dev/experiments/tvp_boundary_inference_b3_v3/`, token
  `AUTHORIZE B3V3 <stage>`, markers `B3V3_*`, fresh `results/` (only its
  README at freeze), freeze `FREEZE.sha256` and `verify_b3_freeze.py`.
- Protected evidence: every git-tracked file of v2 (`V2_EVIDENCE.sha256`,
  including the freeze, S0/S1 results, `STOP.txt`, run state, host-kill
  evidence, `RESULTS_S0.md`, `RESULTS_S1.md`, `HOST_DIAGNOSTIC.md`) and of v1
  (`V1_EVIDENCE.sha256`, byte-identical to v2's copy). The v3 verifier
  requires v2's own verifier to print `B3V2_FREEZE_OK 865a5ff2...` (which
  re-verifies v1 `b0ed260a...` and B2 `0e892a0a...`) and both tracks to stay
  recorded as stopped.
- The driver's protected-path base is `2d77148`: since then only this
  directory and `PROJECT_STATUS.md` may change.

## HI-1.2 Statistical design: carried over byte-identical

These files are byte-identical to v2 (raw bytes and CR-normalized text,
verifier-enforced): `PROTOCOL.md`, `DECISION.md`, `budget.json`,
`budget.md`, `b3_budget.py`, `b3_diag.py`, `test_b3.py`, `seeds.csv`
(`8cabbabd...`), `b3_seeds.py`, `b3_lib.src`, `b3_includes.inc`,
`b3_cell.inc`, `b3_head.inc`, the five `b3_*.template.e` templates,
`analyze_b3.py`, `test_analyze_b3.py`, `V1_EVIDENCE.sha256`, `.gitignore`
and `diag/*` (5 files). Seeds, design, cells, units, CRN linkage, templates,
CMLMT caps, analyzer, statuses, S0 gates, thresholds, failure budgets (17th
per family, or more than 4 of 200 per family and stage), the final analysis,
the fit ceiling (14,625) and wall ceiling (795 min), the 240-min session cap,
per-job timeouts and the job memory gate are unchanged. There is no
statistical or inferential change of any kind.

Two operational files are derived from v2 by an exact, listed substitution
set (`verify_b3_freeze.py` `DRIVER_SUBS` / `GUARD_SUBS`; each source snippet
must occur exactly once in v2, and nothing else may differ):

- `run_b3.ps1`: header note; token, `B3V3_*` markers, "B3 v3" wording;
  protected base `2d77148` and the v3 allowed prefix; the v3 frozen-file
  list; the host-layer launch check (HI-1.4) before any directory is
  created; the host-gate items written to `preflight.csv`;
  `test_b3v3_host.py` added to the preflight fixtures; the restart rule
  (HI-1.5) in the `-Resume` branch. The plan builder, job runner, extraction,
  analyzer calls, ceilings and stop paths are the v2 text.
- `test_run_b3_guards.ps1`: tokens, markers and wording only (31 checks).

Reading rule: wherever the carried-over `PROTOCOL.md` says `AUTHORIZE B3V2
<stage>`, base `8b5774a`, `B3V2_FREEZE_OK`, "the v2 results namespace",
"-Resume after a documented host kill" or gives `Running` commands, read
`AUTHORIZE B3V3 <stage>`, base `2d77148`, `B3V3_FREEZE_OK`, this
directory's `results/`, HI-1.5, and HI-1.8.

## HI-1.3 Data disposition and cost accounting

1. **No pooling.** The v2 S1 rows (104 jobs, 654 recorded fits) and the six
   unrecorded interrupted optimizer starts of `moracle-s1-r35` are
   reproducibility evidence only. They are never read by the v3 driver or
   analyzer and never pooled into v3 inference, calibration or any v3
   quantity. (v3 regenerates the same datasets from the same seeds; a later,
   separately authorized, non-inferential bitwise comparison against v2 is
   the only permitted use.) The same holds for v1's rows.
2. **Fresh ceilings.** v3 runs the complete frozen design from its first job
   with its own plan and ceilings counted from zero in v3: 14,625 optimized
   fit starts (S0 16 jobs / 105, S1 600 / 3,720, S2-S4 600 / 3,600 each),
   795 min accumulated wall, 240-min sessions.
3. **Historical cost is always reported, never hidden.** v1: 219 recorded
   fits and 5.93 min (sunk, A1.4). v2: 759 recorded fits (105 S0 + 654 S1)
   plus 6 unrecorded interrupted starts, 33.04 min accumulated wall. Before
   v3: **978 recorded fits + 6 interrupted starts, 38.97 min**. A completed
   v3 would add up to 14,625 fits and 795 min, i.e. at most 15,603 recorded
   fits + 6 interrupted starts across the B3 project. Every v3 results
   document must restate these cumulative figures.

## HI-1.4 Execution architecture (frozen)

- **Launch vehicle.** `pythonw.exe b3v3_supervisor.py run-stage --stage
  S<k> [--resume | --continue]`, started by a one-shot Task Scheduler task
  the owner registers (template `b3v3_task_template.xml`, inert). No agent
  launches, signals or kills it; agents only read `results/supervisor/`.
  `CLAUDE_CODE_DISABLE_BG_SHELL_PRESSURE_REAP` is not relied on.
- **Supervisor records** in `results/supervisor/<session>/`, each written
  with flush + fsync (write-then-rename): `start.json` (PID, creation time,
  ancestry, session id, console window, job membership/flags/ownership,
  frozen config, SHA-256 of the four host-layer files); `heartbeat.json`
  and `heartbeat.log` every 30 s; `gate.json`; `<kind>_launch.json` (child
  PID, creation time, argv, flags); `exit.json` (class, exit code decimal,
  unsigned and hex, heartbeat gap, power events, wrapper records, jobs.csv
  fingerprint, preserved evidence); `LOCKED.json` one level up on any lock.
- **One launch path** for the canary and the driver:
  `powershell.exe -NoProfile -NonInteractive -File b3v3_launch_driver.ps1`
  with `CREATE_NO_WINDOW | CREATE_NEW_PROCESS_GROUP` (`0x08000200`): a
  windowless console no one can see or close, its own process group, stdin
  null, output to files. The wrapper writes `<kind>_start.json` (console
  window and job ownership as seen by a child) before anything runs and
  `<kind>_exit.json` on every exit path it controls.
- **Driver launch check.** `run_b3.ps1` calls `b3v3_host.py verify-launch`
  before creating anything and refuses (`B3V3_REFUSED host layer`, exit 4)
  unless: the supervisor session dir is under `results/supervisor/`; its
  start record is stage mode with the production config for this stage and
  matching resume flag; the driver's parent is that live supervisor
  (`pythonw`/`python`, same creation time); the wrapper start record shows
  no console and no agent-owned job; the heartbeat is at most 90 s old; the
  gate record passed all 11 items, is at most 1,800 s old, and its canary
  lasted the stage's length; the driver has no agent ancestor, no console
  and no agent-owned job; and the ledger allows the session.
- **Exit classes** (deterministic, `classify_exit`): wrapper record present
  and equal to the exit code: 0 `stage_done`, 2 `driver_stop`, 4
  `driver_refused`, 5 `session_cap`, any other or a throw `driver_error`;
  record present but different code `unknown`; no record and exit code 1
  (TerminateProcess) `external_terminated`, or `second_interruption` once
  the stage has restarted; no record and `0xC000013A` `console_control`;
  no record and other `0xC*` `process_crash`; no record otherwise
  `unknown`; no wrapper start record `telemetry_missing`; heartbeat gap
  > 90 s or any sleep/resume/shutdown/unexpected-shutdown event (or a
  failed event query) `telemetry_gap`; a console window `console_exposure`;
  an agent-owned job `agent_job`; supervisor fault or a dead supervisor's
  session `unattributed`.

## HI-1.5 Restart rule and locks (frozen)

- At most **one restart per stage** (stricter than v2's per session), only
  with `--resume` after the stage's last launched session was classified
  `external_terminated`, its evidence preserved (job temp output, run
  log/state, jobs.csv, wrapper records, SHA-256 each) and unchanged, and
  `jobs.csv` byte-identical to its fingerprint at exit (no recorded job is
  removed, so none can be rerun; the driver's frozen no-rerun refusal
  applies as in v2).
- Every other non-clean class **stops and locks the track** (`LOCKED.json`;
  every later supervisor session and driver launch is refused): unknown or
  unattributed exits, telemetry gaps or missing telemetry, console exposure
  or control, agent ancestry or an agent-owned job, a crash, a driver error,
  a failed canary, tampered evidence, and any second interruption.
- Not locks: `stage_done`, `session_cap` (continue with `--continue`),
  `driver_refused`, `driver_stop` (the driver itself has stopped the track),
  and a host-gate refusal before any launch (`gate_refused`, exit 3).

## HI-1.6 Host gate (frozen; every session, before any launch)

All recorded in `gate.json` and, through the driver, in `preflight.csv`:

1. `ram_floor`: available physical memory >= 4.0 GiB (2^30 bytes) in every
   10-s sample over 300 s.
2. `ac_power`: `ACLineStatus = 1`.
3. `sleep_disabled`: active scheme AC standby and hibernate idle = 0
   (read with `powercfg /q`; unreadable fails).
4. `no_pending_reboot`: no CBS RebootPending, WindowsUpdate RebootRequired
   or PendingFileRenameOperations.
5. `no_update_install`: no `TiWorker.exe`.
6. `no_resource_exhaustion`: no Resource-Exhaustion-Detector event in the
   prior hour (Operational channel and System log; query failure fails).
7. `supervisor_fresh`: heartbeat at most 90 s old.
8. `no_console`: the supervisor has no console window.
9. `no_agent_ancestry`: no `claude`, `codex`, `orca`, `node`, `code`,
   `cursor` or `chatgpt` image in the supervisor's ancestry.
10. `no_agent_job`: the supervisor's job is not agent-owned. A job is
    agent-owned when it holds an agent and every member outside the
    supervisor's own tree is an agent or an agent's descendant (Claude Code's
    private tool job is detected this way). Co-membership in the interactive
    session's shared job (WINWORD, OneDrive, ... next to agents) is recorded
    as evidence, not ownership. The canary and driver are re-checked from
    inside their own job.
11. `canary`: the non-GAUSS lifetime canary through the identical launch
    path, `canary_ok` with its marker: **600 s at S0**, 60 s at S1-S4.

Owner commitments (not automated): heavy desktop applications are closed by
the owner, never by automation; AC power and sleep/hibernate off for the run
window. A failed gate refuses the session (no lock); the owner fixes the
host and re-registers the one-shot task.

## HI-1.7 Stages

- **v3 S0** is the operational gate: the HI-1.6 gate with the full 600-s
  identical-path canary, then the existing preflights unchanged (freeze,
  `verify_b3_freeze.py`, reused files, seeds, protected paths, clean tree,
  other-GAUSS gate, strict SSLib pin `a32885be` / 2.1.2, analyzer fixtures,
  design checks, driver guards, host-layer tests, Stage 6 30/30 and P5
  12/12, now under the console-less supervised path), then the frozen v2 S0
  gate jobs exactly as in `PROTOCOL.md` (16 jobs, 105 fits: G-EQ on B2 seeds
  and INV-E-lite; non-inferential gates). S1 needs a passed v3 S0; S2-S4 the
  previous stage; K is not a stage.
- Each stage needs its own committed `AUTHORIZE B3V3 S<k>` line and its own
  owner-registered one-shot task per session.

## HI-1.8 Running (owner only; nothing here was run)

1. Commit `AUTHORIZE B3V3 S<k>`; close heavy applications; AC power; sleep
   and hibernate off.
2. Fill `b3v3_task_template.xml`, register it as a one-shot task from the
   owner's own shell, and let it run once.
3. Agents read `results/supervisor/*/heartbeat.json`, `gate.json`,
   `exit.json` and the driver's `run_log.txt` only.

## HI-1.9 Scope and non-claims

Private and dev-only. No `src`/API/docs/examples/tests/package/version
change. No public inference, calibration, identification, convergence-speed
or performance claim. The B2 REDESIGN verdict is final.
