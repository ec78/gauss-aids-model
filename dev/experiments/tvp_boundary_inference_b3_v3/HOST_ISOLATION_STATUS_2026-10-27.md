# TVP-AIDS Phase B3, protocol v3: Host-Isolation Amendment HI-1 status (frozen, zero-measurement)

_Recorded 2026-10-27, Orca task `task_910a7379604b`, following diagnostic task
`task_d56097d36891`. Private and dev-only. Amendment and re-freeze only: no
GAUSS study job, optimized study fit, simulation, replay, empirical S0-S4
stage or cell K ran, and no LR level, p value, S_W, S_O, Delta, size,
calibration, inference, convergence-speed or performance quantity was
computed, inspected or claimed. No scheduled task, power setting, Windows
setting, installed package or Orca state was created or changed, and no user
process was touched._

The authoritative text is `HOST_ISOLATION_AMENDMENT_2026-10-27.md` (frozen).
The label is HI-1, not "A2" (PROTOCOL.md already uses A2 for an analysis
cell).

## Freeze

| item | value |
|---|---|
| v3 freeze hash (SHA-256 of `FREEZE.sha256`, CR removed) | `8dec086b9be221fa8f2401a3a691649e4373256eafbc50451bcd627b457784c1` |
| `python -I -B verify_b3_freeze.py` | `B3V3_FREEZE_OK 8dec086b... files=32 same_as_v2=27 derived=2 new=9 seeds=800 v2_evidence=194 v1_evidence=98 v2_freeze=865a5ff246da v1_freeze=b0ed260a28bd b2_freeze=0e892a0ac9ad authorized=none measurement=zero empirical_rows=0` |
| v2 freeze (unchanged) | `865a5ff2...`; v2's verifier prints `B3V2_FREEZE_OK` at it before and after |
| v1 freeze (unchanged) | `b0ed260a...`; v1's verifier prints `B3_FREEZE_OK` at it before and after |
| v2 evidence | `V2_EVIDENCE.sha256`: all 194 git-tracked v2 files (freeze, S0/S1 results, `STOP.txt`, run state, host-kill evidence, `HOST_DIAGNOSTIC.md`) |
| authorization | `AUTHORIZATION.txt` holds no `AUTHORIZE` line |
| results namespace | `results/` holds only `README.md`; no study table exists |

## What changed and what did not

- **Byte-identical to v2 (27 files):** `PROTOCOL.md`, `DECISION.md`,
  budget files, `b3_budget.py`, `b3_diag.py`, `test_b3.py`, `seeds.csv`,
  `b3_seeds.py`, `b3_lib.src`, three `.inc` files, five templates,
  `analyze_b3.py`, `test_analyze_b3.py`, `V1_EVIDENCE.sha256`, `.gitignore`,
  `diag/*` (5). Raw bytes and normalized text, verifier-enforced.
- **Derived (2 files):** `run_b3.ps1` (16 listed substitutions) and
  `test_run_b3_guards.ps1` (13 listed substitutions) equal v2 after exactly
  the `DRIVER_SUBS` / `GUARD_SUBS` lists in the verifier; tokens, markers,
  protected base `2d77148`, the frozen list, the host-layer launch check,
  host-gate preflight rows, the host test in the preflight, and the
  one-restart-per-stage rule. No plan, job, extraction, analyzer, threshold
  or ceiling line differs.
- **New (9 frozen files):** the amendment, `V2_EVIDENCE.sha256`,
  `b3v3_host.py` (read-only host facts, gate, exit classification, ledger,
  `verify-launch`), `b3v3_supervisor.py` (console-less supervisor),
  `b3v3_launch_driver.ps1` (the single launch path with flushed start/exit
  records), `b3v3_canary.ps1` (non-GAUSS lifetime canary using the driver's
  two child-process patterns), `test_b3v3_host.py`,
  `b3v3_task_template.xml` (inert), `verify_b3_freeze.py`.

## Validation (all at the frozen state)

| check | result |
|---|---|
| `verify_b3_freeze.py` (v3) | `B3V3_FREEZE_OK 8dec086b...` (above) |
| verifier negative controls (temporary edits, reverted, freeze hash restored) | FAIL on: a same-as-v2 file edited (manifest), the same edit re-frozen ("not byte-identical to its v2 original"), an extra driver line re-frozen ("differs from v2 beyond the listed operational substitutions"), a `results/jobs.csv` ("not the fresh v3 namespace"), a v2 token in `AUTHORIZATION.txt` |
| `test_b3v3_host.py` (from a session-job shell) | ALL 70 CHECKS PASSED, 60 s; all owned children exited; temp dirs removed |
| `test_b3v3_host.py` (from inside Claude Code's private tool job) | ALL 51 CHECKS PASSED: the identical-path canary is correctly classified `agent_job` and locks its scratch ledger, so the lifecycle checks collapse to that refusal |
| `test_run_b3_guards.ps1` (zero authorization) | ALL 31 CHECKS PASSED |
| `test_analyze_b3.py` / `test_b3.py` | ALL 94 / ALL 30 CHECKS PASSED (unchanged files) |
| `scripts/verify_sslib_pin.ps1 -Strict` | PASS (`a32885be`, 10 files, version 2.1.2) |
| Stage 6 `quaidstvpfit_test.e` / P5 `quaidstvp_loglik_xcheck_test.e`, launched `CREATE_NO_WINDOW \| CREATE_NEW_PROCESS_GROUP` through `cmd /c tgauss -b -x ...` (the driver's job pattern, `GAUSS26_CFG` override) | ALL 30 / ALL 12 CHECKS PASSED: `tgauss` runs correctly without a console |
| v2 / v1 verifiers before and after | `B3V2_FREEZE_OK 865a5ff2...` / `B3_FREEZE_OK b0ed260a...` |
| `git diff --check`; protected diff since `2d77148` | clean; only this directory and `PROJECT_STATUS.md` |

`test_b3v3_host.py` coverage, with owned throwaway non-GAUSS processes only
(PowerShell wrapper in `-SelfTest`/`-Canary` mode, python sleeps and probes)
and synthetic host facts so outcomes do not depend on this host:

- **Console-less creation:** a `0x08000200` child has `GetConsoleWindow() =
  NULL`; launch records hold PID, creation time and flags; the wrapper
  record shows no console, a non-agent-owned job and the supervisor as
  parent.
- **Normal exit and driver codes:** gate passed and recorded, canary
  `canary_ok`, driver `stage_done` rc 0 / `0x00000000`; exit 2
  `driver_stop`, 5 `session_cap` (no lock), 3 `driver_error` (lock);
  heartbeats flushed during the session.
- **Classified external termination:** `taskkill /F` of the owned child's
  recorded PID: no wrapper exit record, rc 1 / `0x00000001`,
  `external_terminated`, evidence copied and hashed, jobs.csv fingerprint
  kept; a fresh session is then refused; `--resume` runs once (driver gets
  `-Resume`), a second `--resume` is refused, and a later kill in that stage
  is `second_interruption` (lock); a resumed session killed again also locks.
- **No-rerun protection:** a recorded job removed from `jobs.csv`, or an
  edited evidence file, refuses `--resume` and locks (`evidence_tampered`);
  under the v3 driver, `-Resume` with all 16 S0 jobs recorded plans 0 jobs.
- **Unknown/missing telemetry:** hard exit 3 without a record `unknown`;
  hard exit `0xC000013A` `console_control` (3221225786 / hex recorded); a
  session with a start record and no exit record (dead supervisor)
  `unattributed`; all lock.
- **Stale heartbeat:** a heartbeat gap above the threshold, or a power event,
  is `telemetry_gap` (lock); `verify-launch` refuses a 120-s-old heartbeat.
- **Refusals:** RAM 3.9 GiB `gate_refused` with no canary/driver launched;
  battery `gate_refused`; supervisor under `claude.exe` `agent_ancestry`
  (lock, no gate); console window `console_exposure` (lock); 23-case
  classification table; 11-item gate table (RAM 3.99 GiB in one sample, 290
  s window, battery, sleep/hibernate, unreadable settings, pending reboot,
  update, Resource-Exhaustion, query failure, stale heartbeat, short or
  marker-less canary).
- **Locked stages:** S0-S4 refused by the real supervisor with nothing
  written; K rejected; stage mode refuses synthetic facts or a non-production
  config; test mode refuses the real namespace; the wrapper refuses without
  a supervisor; an authorized scratch-copy driver refuses an unsupervised or
  spoofed launch (`B3V3_REFUSED host layer`) before creating anything.

## Historical cost (always reported; never pooled)

| track | recorded optimized fits | unrecorded starts | accumulated wall |
|---|---|---|---|
| v1 (stopped S1) | 219 | 0 | 5.93 min |
| v2 (S0 105 + S1 654; stopped S1) | 759 | 6 (`moracle-s1-r35`) | 33.04 min |
| **before v3** | **978** | **6** | **38.97 min** |
| v3 (this task) | 0 | 0 | 0 |

The v3 plan starts from zero with the full frozen design: 14,625 fits (S0
105, S1 3,720, S2-S4 3,600 each), 795 min, 240-min sessions. A completed v3
would bring the B3 project to at most 15,603 recorded fits plus 6
interrupted starts. v1/v2 rows are reproducibility evidence only.

## Limitations

- Job ownership is decided by membership: an agent-owned job is one whose
  every member outside the supervisor's tree is an agent or an agent's
  descendant. On this host every interactive process, including
  `taskhostw.exe`, sits in one shared session job next to the agents; that
  is recorded as co-membership, not ownership. Whether a Task Scheduler
  launch lands there or in its own job is first observed at v3 S0; the gate
  fails closed either way it cannot decide.
- The exit classes rest on the wrapper's own records plus the exit code:
  `external_terminated` means "terminated without running any wrapper code,
  code 1". It does not identify who terminated the process.
- The driver logs no console-control handler line: the child has no visible
  console, and a control exit is still classified from `0xC000013A`.
- The sleep/hibernate check reads the active scheme's AC idle timeouts in
  English `powercfg` output; a localized or unreadable output fails closed.
- Refusals before a session directory exists (authorization, ledger) are
  visible only as the supervisor's exit code (4) in Task Scheduler history
  when it runs under `pythonw.exe`.
- The 600-s canary and the full gate were not run here (v3 S0 is not
  authorized). They were exercised only with shortened test-mode settings
  and synthetic host facts, and those records can never license a driver
  launch.

## Owner approval and S0 authorization (2026-10-28)

_Recorded 2026-10-28, Orca task `task_e923de3007cd`. Authorization only:
S0, the canary, the host gate, preflights, GAUSS jobs, replays, sweeps,
optimized fits and analysis were not run; no scheduled task was registered,
started, edited or deleted; no Windows or power setting was changed._

- The owner approved Host-Isolation Amendment HI-1 and the v3 freeze
  `8dec086b9be221fa8f2401a3a691649e4373256eafbc50451bcd627b457784c1`,
  including the HI-1.3 ruling and HI-1.7's S0 definition, as drafted
  below. No frozen file changed; the freeze hash is unchanged.
- `AUTHORIZATION.txt` is exactly `AUTHORIZE B3V3 S0`. S1-S4 are not
  authorized and K is not a stage.
- `python -I -B verify_b3_freeze.py`: `B3V3_FREEZE_OK 8dec086b... files=32
  same_as_v2=27 derived=2 new=9 seeds=800 v2_evidence=194 v1_evidence=98
  v2_freeze=865a5ff246da v1_freeze=b0ed260a28bd b2_freeze=0e892a0ac9ad
  authorized=S0 measurement=zero empirical_rows=0`. `results/` still holds
  only `README.md`; v2 and v1 verifiers still print `B3V2_FREEZE_OK
  865a5ff2...` / `B3_FREEZE_OK b0ed260a...`.
- Focused guards, nothing launched: `test_run_b3_guards.ps1` (dry run and
  plan-only, temporary directories outside the repository; the driver exits
  before its host layer) passes with the authorized-S0 branch active
  (authorized S0 dry run plans 16 jobs / 105 fits; S1-S4 refused for lack
  of their token; K refused). The real supervisor refuses S1-S4 against the
  real namespace before writing anything, and rejects K. S0 was not
  exercised through the supervisor, since that would start a live session.

Next step (owner only, not run by any agent): close heavy applications,
keep AC power on, set sleep/hibernate to never for the run window, fill
`b3v3_task_template.xml` for `--stage S0`, register it from the owner's own
shell as one one-shot Task Scheduler task, and let it run once.

## Exact next owner decision (as drafted 2026-10-27; approved 2026-10-28)

Approve HI-1 and v3 freeze `8dec086b...`, including the HI-1.3 ruling
(no pooling, fresh 14,625-fit / 795-min plan, cumulative cost always
reported) and HI-1.7's S0 definition (gate + 600-s canary + existing
preflights + the frozen 16-job / 105-fit S0 gate jobs). Then authorize **v3
S0 only** by committing `AUTHORIZE B3V3 S0`, and personally: close heavy
applications, keep AC power on, set sleep/hibernate to never for the run
window, and register one one-shot Task Scheduler task from
`b3v3_task_template.xml` (`--stage S0`). Agents must not register or start
it. The alternative is to decline, which leaves B3 stopped with the B2
REDESIGN verdict final.
