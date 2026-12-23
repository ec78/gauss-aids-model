# TVP-AIDS Phase B3 v2: host diagnostic for the two S1 interruptions

_Diagnosed 2026-10-27, Orca task `task_d56097d36891`, after task
`task_2e1bf34edfba` recorded the S1 STOP (commit `33d28c1`). Private and
dev-only. Diagnosis only: no GAUSS job, fit, stage, replay or inferential
analysis ran, and the B3 v2 track stays locked (`stopped = true`). **Amendment
A2 is not drafted, authorized or created by this document.** All clock times
are local (CDT, UTC-5) unless marked Z._

Evidence labels used below:

- **[OBS]** positively observed in a log, file or probe output
- **[SUP]** supported inference: follows from several observations
- **[HYP]** plausible hypothesis that the evidence does not confirm
- **[UNK]** unknown

## 1. Summary

| | interruption 1 (07:06:28) | interruption 2 (07:17:22) |
|---|---|---|
| cause | **Confirmed:** Claude Code's background-shell memory-pressure reaper | **Not determined** |
| killed | Claude background shell, then driver, then `tgauss` (`moracle-s1-r35`) | `cmd.exe`, then resumed driver, then `python test_analyze_b3.py` (preflight) |
| study work lost | 1 unrecorded job (6 optimizer starts) | none; no job had started |
| signature | abrupt tree termination, no `^C`, no PowerShell engine stop | abrupt tree termination, `^C` written last, no engine stop, no `DRIVER_EXIT` line |

Interruption 1 has one confirmed cause. The low-RAM condition was the reaper's
trigger, not an OS-level out-of-memory event. For interruption 2, the bounded
probes and logs exclude the Claude reaper, OS memory exhaustion, GAUSS/TSMT,
WMI job-object teardown and a self-exit of the frozen driver. They also
exclude the coordinator's own Ctrl+C, which was sent 42 s earlier to a
different console. The remaining candidates are external console-control or
termination events (Section 4), and none is confirmed. One process-launch
fact matters for any future design: the WMI-launched resume very probably had
a **visible console window on the owner's interactive desktop** [SUP].

## 2. Timeline and process lineage

### Interruption 1

| time | event | label |
|---|---|---|
| 06:35:53.8 | Claude Code (S1 worker session `96248214`) Bash/PowerShell tool runs `& powershell -NoProfile -ExecutionPolicy Bypass -File .\run_b3.ps1 -Stage S1 *> ...\s1_driver.out` with `run_in_background: true` (task `bwzd98bkn`) | [OBS] transcript |
| 06:35:54.565 | Claude shell-launcher PowerShell engine start (`$__claudeCodeScript = $env:CLAUDE_CODE_SHELL_LAUNCHER_SCRIPT`, HostId `75c7dd62`) | [OBS] Windows PowerShell log 400 |
| 06:35:54.910 | driver PowerShell engine start (`run_b3.ps1 -Stage S1`, HostId `e1236f2a`) | [OBS] log 400 |
| 06:35:56-06:39:02 | preflight PASS; measurement start 06:39:02 | [OBS] `preflight.csv`, `run_log.txt` |
| 06:39-07:06:19 | 104 S1 jobs recorded; free memory at job start 1.81-2.76 GB; peak 46 MB per job | [OBS] `jobs.csv` |
| 07:06:11 | Claude worker re-arms its monitor; turn ends and the session is idle | [OBS] transcript |
| 07:06:22 | `tgauss` starts `moracle-s1-r35` | [OBS] job stderr header |
| 07:06:28 | last write to the job's stdout (5 FIT rows, 6 FITSTART rows, no `B2_JOB_DONE`) | [OBS] file mtime, `hostkill_S1/` |
| 07:06:30.7 | task `bwzd98bkn` output ends `[killed]` | [OBS] `tasks/bwzd98bkn.output` mtime |
| 07:06:30.3 | harness notice: "stopped because the system is running low on memory ... while the session was idle"; it names the opt-out env var `CLAUDE_CODE_DISABLE_BG_SHELL_PRESSURE_REAP=1` | [OBS] transcript `queue-operation` |
| 07:06:39 | free physical memory 2.49 of 15.35 GB; top users WINWORD, Code, ChatGPT, etc. | [OBS] transcript |

Lineage: `claude.exe` (Claude Code 2.1.311) runs the tool shell, then the
driver `powershell.exe`, then `tgauss.exe`. Neither the shell nor the driver
logged a PowerShell 403 (engine stopped) event, so the tree was terminated
abruptly, not shut down gracefully [OBS]. `s1_driver.out` ends at
`mwarp-s1-r35` with no `^C` and no exit line [OBS].

### Interruption 2

| time | event | label |
|---|---|---|
| 07:16:24 | owner says "Continue" to the coordinator (Codex, PID 29468) | [OBS] coordinator log |
| 07:16:40.8 | coordinator writes `\u0003` (Ctrl+C) to **its own** monitor PTY session 8022 to end its polling loop. That loop's PowerShell started 06:40:28, PID 4008, HostId `9b4e0b72`, and has no 403. | [OBS] coordinator log, PowerShell log |
| 07:16:43.5 | Claude worker calls `Invoke-CimMethod Win32_Process.Create` with `cmd.exe /c powershell.exe ... run_b3.ps1 -Stage S1 -Resume > s1_resume_driver.out 2>&1 & echo DRIVER_EXIT %ERRORLEVEL% >> ...` | [OBS] transcript |
| 07:16:44 | Create returns 0, PID 25120 (`cmd.exe`), parent `WmiPrvSE.exe` | [OBS] transcript; parent [SUP] from probe |
| 07:16:45.691 | resumed driver PowerShell engine start (HostId `972ff539`) | [OBS] log 400 |
| 07:16:47 | `RESUME ... (session restart 1)`; `preflight start` | [OBS] `run_log.txt` |
| 07:16:47-07:16:52 | freeze hashes, reused files, `verify_b3_freeze.py`, seeds, protected paths: PASS. `verify_sslib_pin.ps1 -Strict` child PowerShell 07:16:51.724-07:16:52.188 exits gracefully (403) | [OBS] `preflight.csv`, log 400/403 |
| ~07:16:52 | `python -I -B test_analyze_b3.py` starts. It took 80-87 s in the S0 and S1 preflights, so at 07:17:22 it was about 30 s into the run | [SUP] `preflight.csv` timings |
| 07:16:51.7 / 07:16:53 | Claude worker's monitor (`bdxiktdn8`) started; Claude turn ends 07:17:04; the Claude session stays idle until 07:21:53 | [OBS] transcript |
| 07:17:07.0 | coordinator starts a new polling PowerShell (session 82681, HostId `720d8ce7`). It reads only `jobs.csv` and `run_state.json` and logs `07:17:07 ... restarts=1 stopped=False`. Its next poll was 07:18:02. | [OBS] coordinator log |
| **07:17:22.53** | last write to `s1_resume_driver.out`: the bytes `^C`, with **no trailing newline**, follow LF-terminated log lines; no `DRIVER_EXIT` line | [OBS] mtime, `od -c` |
| 07:17:22 → 07:21:53 | no Application or System event; no Claude harness notice; no coordinator action at 07:17:22 | [OBS] |
| 07:21:53 | Claude monitor reports `DRIVER PROCESS GONE without exit line` | [OBS] |
| 07:21:56 | `tcollect.exe` (GAUSS GUI helper) crashes in `Qt5Core.dll` (0xc0000005) | [OBS] Application 1000; 4.5 min later, unrelated |
| 07:22:33 | coordinator sends `\u0003` to its session 82681 (that loop's PowerShell has no 403) | [OBS] |
| 07:24:08 | frozen guard records the STOP (exit 2); `jobs.csv` 120, `fitstarts.csv` 654, unchanged | [OBS] |

Lineage [SUP]: Claude PowerShell tool, then WMI (`Win32_Process.Create`),
then `WmiPrvSE.exe`, then `cmd.exe` 25120 (with its own `conhost.exe`), then
the driver `powershell.exe`, then `python.exe`. The driver logged no 403 and
`cmd.exe` never ran its trailing `echo`, so `cmd.exe`, the driver and its
child all ended together and abruptly [OBS/SUP].

## 3. Bounded probes (non-GAUSS, outside the repository, own processes only)

All probes ran 11:49-11:54 from the scratchpad. They used a stand-in
`probe_driver.ps1` that copies the driver's `Invoke-Native` pattern around a
90 s `python -c "time.sleep(90)"`. Each was launched with the **identical**
`Win32_Process.Create` + `cmd /c ... > out 2>&1 & echo DRIVER_EXIT ...` form.
Each probe tree was cleaned with `taskkill /F` on its own PIDs. No user
process was touched.

| probe | observation |
|---|---|
| lineage | parent `WmiPrvSE.exe` (transient instance); tree `cmd`, then `conhost` + `powershell`, then `python`; session 1 (interactive) |
| console window | `GetConsoleWindow()` non-null and **`IsWindowVisible = 1`**: a visible classic `conhost` window on the desktop. Default-terminal delegation is "let Windows decide" (all-zero GUIDs); no Windows Terminal process was running |
| job object, WMI child | in a session-wide job, `LimitFlags=0x1800` (breakaway OK, silent breakaway), **no KILL_ON_JOB_CLOSE**, no memory limit. Same job as WINWORD, `gauss`, Code, ChatGPT, codex and claude |
| job object, Claude-tool child | in Claude Code's own small job (`LimitFlags=0x800`, no kill-on-close; PID list = the claude process and its tool children); the WMI child is **not** in it |
| A: `CTRL_C_EVENT` to the probe console | python and PowerShell exit gracefully (403 logged), `cmd` continues and writes `DRIVER_EXIT 0`, no `^C` |
| B: `CTRL_BREAK_EVENT` | PowerShell enters its debugger prompt; tree stays alive |
| C: Ctrl+C then `taskkill /F` 0.3 s later | same as A (graceful within 0.3 s) |
| D: `taskkill /T` (no `/F`) | refused ("only forcefully"); tree alive |
| E: `taskkill /T /F` (TerminateProcess tree) | no 403, no `DRIVER_EXIT`, **no `^C`** |
| F: kill only `conhost` | tree survives |
| G: cross-process `WM_CLOSE` / `SC_CLOSE` to the console window | ignored; tree alive. **A real window close (`CTRL_CLOSE_EVENT`) was not reproduced.** |

No probe reproduced the full interruption-2 signature (`^C` + no 403 + no
`DRIVER_EXIT`). The forced tree kill (E) reproduces two of the three
features. A plain Ctrl+C (A, C) contradicts the signature: it shuts down
gracefully and `cmd` survives.

## 4. Assessment by candidate

| candidate | int. 1 | int. 2 | evidence | confidence |
|---|---|---|---|---|
| **Claude Code memory reaper** (ownership) | **cause** | **excluded** | 1: explicit harness notice, killed status, no engine stop. 2: the driver was outside Claude's process tree and job (probe), there was no notice, and the Claude monitor task `bdxiktdn8`, which *was* Claude-owned, survived until 07:21:53 | high / high |
| **Low RAM** | trigger only | not implicated directly | free physical memory was 2.49-2.58 GB at 07:06-07:16 (16%) and 1.77 GB at diagnosis. No Resource-Exhaustion-Detector event; commit headroom about 24.7 GB at diagnosis. Windows does not OOM-kill processes, and an allocation failure would not print `^C` | high (no OS OOM); low RAM caused int. 1 only through Claude's heuristic |
| **Console/control event** | excluded (no `^C`, reaper notice) | **plausible, unconfirmed** | the `^C` token is a console-control signature. A plain `CTRL_C_EVENT` gives a graceful exit (contradicted). A `CTRL_CLOSE_EVENT`, for example from closing the visible window, would end every attached process after its handlers run, with no engine stop and no `DRIVER_EXIT`. It is consistent but untested (probe G could not trigger it) | [HYP], low-moderate |
| **External forced kill** of the tree | n/a | plausible for 2 of 3 features | probe E matches everything except the `^C` token, whose writer is unexplained | [HYP], low |
| **Coordinator Ctrl+C** (`\u0003` at 07:16:40, 07:22:33) | n/a | **excluded** | both were sent to the coordinator's own PTY sessions. The first came 4 s *before* the driver existed and 42 s before its death, and nothing was sent at 07:17:22 | high |
| **WMI detachment** | n/a | mechanism excluded; side effect implicated as risk | the WMI job has no kill-on-close, so WmiPrvSE teardown cannot kill the child that way. But WMI launch gave the driver a **visible, user-closable console** in the interactive session and no supervising parent to record an exit code | high (no job teardown); exposure [SUP] |
| **GAUSS / TSMT** | collateral only | excluded | 1: `tgauss` was a victim of the tree kill (46 MB peak, 0 GAUSS errors in 104 jobs). 2: no `tgauss` had started (the GAUSS gates come after the python fixtures). The `tcollect.exe` crash came 4.5 min later and is in the GUI helper | high |
| **Frozen driver** | excluded | excluded (moderate-high) | every driver stop path writes `STOP.txt`/`run_log.txt` or prints an error, and `cmd` would then still append `DRIVER_EXIT`. `test_analyze_b3.py` has no signal, kill or subprocess code and passed 94/94 three times that morning. The driver's only `taskkill` targets a timed-out or memory-capped `tgauss` job, and none existed | moderate-high |
| **OS power/sleep, update, crash** | not implicated | not implicated | no System event at 07:06-07:17. Kernel-Power 105 (power source change) at 07:25:45/07:26:05 shows the host is a laptop with AC/battery transitions, after both events | high (for these windows) |

**Unknowns for interruption 2** [UNK]: what wrote the `^C` bytes; whether a
person or a program closed or signalled the visible console window; the
process exit codes, which no supervisor recorded; whether any desktop
automation (for example the GAUSS GUI, SupportAssist or Orca) enumerated or
closed windows at 07:17:22. Security process-termination auditing (4689) is
not enabled, so no exit status exists. One cheap disambiguator remains:
**ask the owner whether a console window appeared at about 07:16:44 and
whether they closed it or pressed Ctrl+C in it.** A yes would move
interruption 2 from unknown to "operator console close".

## 5. Recommended execution architecture for any future track

Goal: no agent owns the driver, no console exists to signal or close, and
every exit is recorded positively.

1. **Supervised, console-less launch outside every agent tree.** Start a
   small supervisor (for example `pythonw.exe`, no console). It launches the
   driver with `CREATE_NO_WINDOW | CREATE_NEW_PROCESS_GROUP`, or
   `DETACHED_PROCESS`, and waits on it. It writes a start record (PIDs,
   parent chain, job flags, session, free RAM) and an exit record: the exit
   code in hex, with `0xC000013A` meaning a Ctrl+C/close exit and other
   codes meaning TerminateProcess. It flushes a heartbeat file every 30 s.
   The launch vehicle for the supervisor should be one the owner chooses:
   (a) a one-shot **Task Scheduler** task, which gives its own exit code in
   the TaskScheduler/Operational log and survives agent restarts, but is a
   system-configuration change that needs owner approval; or (b) the owner
   starting it once from their own shell. Claude/Codex sessions only
   **read** the heartbeat, state and log files.
2. **Driver-side exit telemetry (new namespace only; v2 stays frozen).** Add
   a `finally`/`PowerShell.Exiting` hook and a console-control handler log
   line, plus an always-written `EXIT <reason>` record, so that a future
   interruption names its own class.
3. **Validate the no-console path before measurement.** `tgauss -b`,
   python and the nested PowerShell gates must run correctly without a
   console. Prove this with the existing non-study fixtures (Stage 6, P5,
   guards), not with study jobs.
4. **Agent hygiene.** No agent launches the driver from its own tool shell.
   No `\u0003` or kill is sent to any session that could share a console
   with it. Monitors are read-only. `CLAUDE_CODE_DISABLE_BG_SHELL_PRESSURE_REAP`
   is then irrelevant and should not be relied on.

### Pre-run host gate (each session, recorded in `preflight.csv`)

- Available physical RAM >= an owner-set floor (suggest >= 4 GB, about 25%,
  held for 5 min). Heavy desktop applications closed by the owner, and no
  Resource-Exhaustion events in the prior hour.
- On AC power, with sleep and hibernate disabled for the run window. No
  pending reboot or Windows Update installation.
- Driver ancestry check: no `claude`, `codex` or Orca process in its parent
  chain; not in Claude Code's job. `GetConsoleWindow()` is null (no console).
- Supervisor alive and heartbeat fresh before the first job.
- A **lifetime canary**: a non-GAUSS sleep process launched by the identical
  path survives at least 10 min with the agents active, and its exit is
  recorded with the expected code.
- The existing gates are unchanged: freeze, strict SSLib pin, other-GAUSS
  gate, fixtures, clean tree.

## 6. Minimum contents of a potential dated Amendment A2 / new namespace

**Not authorized and not created.** If the owner approves drafting, the
amendment would need at least:

1. A dated header and status: zero-measurement, frozen before any job. It
   supersedes v2 only operationally and cites the v2 freeze `865a5ff2...`,
   the STOP commit `33d28c1` and this diagnostic.
2. **A new namespace**, for example `dev/experiments/tvp_boundary_inference_b3_v3/`,
   with a new authorization token (`AUTHORIZE B3V3 S<k>`), a new freeze hash
   and verifier. `tvp_boundary_inference_b3_v2/` (including all results and
   STOP evidence) and v1 are pinned as protected evidence. Naming caution:
   PROTOCOL.md already uses "A2" for the A2 holdout analysis (O8), so the
   amendment needs an unambiguous name.
3. **An explicit list of what is carried over byte-identical**: the
   harness, analyzer, seeds, thresholds, failure budgets and fit/wall
   ceilings, with no statistical or inferential change. It also lists what
   changes: only the launcher/supervisor, exit telemetry and host gate, each
   with its own guard tests.
4. **Disposition of the v2 S1 rows** (104 jobs, 654 fits): either not pooled
   and used only as a bitwise reproducibility check of the re-run, or pooled
   under a stated rule. The choice must be fixed before any new measurement.
   It also states how the v2 budget and ceilings carry over (759 recorded fits
   + 6 interrupted starts).
5. **A host-interruption rule keyed to recorded exit class**, for example a
   supervisor-recorded external kill versus an unknown. It states the restart
   allowance per session and in total, and that any unattributed exit stops
   the track.
6. The pre-run host gate (Section 5) as frozen preflight items, and the
   canary as a stage-0 operational gate.
7. A scope statement: private and dev-only; no `src`/API/docs/package/version
   change; strict SSLib pin `a32885be` / 2.1.2; B2 REDESIGN verdict final.

## 7. Recommendation

**GO for *drafting* A2 (zero-measurement, new namespace). NO-GO for any
measurement** until A2 is frozen, the owner authorizes a stage, and the host
gate and canary pass. Reasoning: interruption 1 has a confirmed, avoidable
cause. Interruption 2's cause is unknown, but the recommended architecture
removes both mechanisms still in play (console-control delivery and an
agent-owned process tree). It also turns any recurrence into a recorded exit
class instead of another unknown.

**Exact owner decisions required before drafting starts:**

1. Approve (or decline) drafting a dated amendment in a **new namespace**
   (`..._b3_v3/`), or retire B3.
2. Choose the supervisor launch vehicle: a Task Scheduler one-shot task
   (system change) or an owner-started supervisor.
3. Choose the v2 S1 data disposition: reproducibility check only
   (recommended) or pooled.
4. Set the RAM floor and the host-quieting commitment (applications closed,
   AC power, sleep off), and the restart rule.
5. Optionally, say whether a console window was seen or closed at about
   07:16:44-07:17:22. This is the only remaining way to attribute
   interruption 2.

## Evidence consulted

- `RESULTS_S1.md`, `results/run_state.json`, `results/STOP.txt`,
  `results/run_log.txt`, `results/preflight.csv`, `results/logs/preflight_*`,
  `results/hostkill_S1/*` (including byte-level `od -c` of
  `resume_driver.interrupted.stdout.txt`), `run_b3.ps1` (`Invoke-Native`,
  preflight, stop and `taskkill` paths), and `test_analyze_b3.py` /
  `test_b3.py` (searched for signal, kill and subprocess calls).
- S1 worker transcript `~/.claude/projects/...b0/96248214-....jsonl`
  (11:35Z-12:27Z) and its prior session scratch `s1_driver.out`,
  `s1_resume_driver.out` and `tasks/*.output` (read-only).
- Coordinator transcript `~/.codex/sessions/2026/10/12/rollout-...0af0.jsonl`
  (12:05Z-12:25Z) (read-only).
- `Get-WinEvent`: System and Application (06:30-07:30); Windows PowerShell
  400/403 (06:35-07:30); PowerShell/Operational, WMI-Activity/Operational,
  Resource-Exhaustion-Detector/Operational, Security and
  Diagnostics-Performance were queried, with nothing relevant found.
- `Win32_Process`/`Get-Process`, `Win32_OperatingSystem` (memory and boot),
  `HKCU:\Console\%%Startup`, Orca `codex-hook.cmd`, `claude --version`.
- The probes in Section 3 (scripts and outputs in the session scratchpad, not
  committed).

**Limitations:** this is a post-hoc diagnosis with no exit codes, no
process-termination auditing and no contemporaneous ETW. The window-close
path could not be reproduced cross-process. Memory telemetry is per-job
snapshots, not continuous. Active diagnostic work took about 45 min.

**Integrity at diagnosis (before and after):** `verify_b3_freeze.py` gives
`B3V2_FREEZE_OK 865a5ff2...`; `verify_sslib_pin.ps1 -Strict` PASSes at
`a32885be` / 2.1.2; `run_state.json` shows `stopped=true`, `restarts=1`,
`stages_done=[S0]`. All tracked B3 v1/v2 files hash the same before and after.
