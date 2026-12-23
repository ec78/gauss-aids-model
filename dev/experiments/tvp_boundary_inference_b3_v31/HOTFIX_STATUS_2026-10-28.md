# TVP-AIDS Phase B3, protocol v3.1: Operational Hotfix HF-1 status (frozen, zero-measurement, not authorized)

_Recorded 2026-10-28, Orca task `task_4416a5d6234a`. Private and dev-only.
Operational re-freeze only: no GAUSS process, study job, optimized fit,
simulation, replay, canary, host gate, RAM gate, supervisor stage session or
empirical S0-S4 stage or cell K ran, and no LR level, p value, size,
calibration, inference, convergence-speed or performance quantity was
computed, inspected or claimed. No scheduled task, power or Windows setting,
installed package or remote was created, changed or contacted._

The authoritative text is `OPERATIONAL_HOTFIX_HF1_2026-10-28.md` (frozen).

## Freeze

| item | value |
|---|---|
| v3.1 freeze hash (SHA-256 of `FREEZE.sha256`, CR removed) | `aea512920e831c197a9d374391d632dc36a608d9c2a7e1116c540871f2554f82` |
| `python -I -B verify_b3_freeze.py` | `B3V31_FREEZE_OK aea51292... files=35 same_as_v3=30 derived=7 new=4 seeds=800 v3_evidence=68 v3_freeze=8dec086b9be2 v2_freeze=865a5ff246da v1_freeze=b0ed260a28bd b2_freeze=0e892a0ac9ad v3_lock=driver_error authorization=none measurement=zero empirical_rows=0` |
| v3 freeze (unchanged, still locked) | `8dec086b...`; v3's verifier prints `B3V3_FREEZE_OK 8dec086b... authorized=S0 measurement=started empirical_rows=0` before and after |
| v2 / v1 freezes (unchanged) | `865a5ff2...` (`B3V2_FREEZE_OK`), `b0ed260a...` (`B3_FREEZE_OK`), before and after |
| v3 evidence | `V3_EVIDENCE.sha256`: 68 files = 42 git-tracked v3 files + 26 files of `results/supervisor/` (sessions `20261028T123001Z-S0-c3851911`, `20261028T180000Z-S0-8ecf4048`, `LOCKED.json`); raw bytes of all 26 supervisor files identical before and after this task |
| authorization | `AUTHORIZATION.txt` holds no `AUTHORIZE` line |
| results namespace | `results/` holds only `README.md`; no study table exists |

## Commands and results (this task)

| command (from the directory shown) | result |
|---|---|
| `python -I -B verify_b3_freeze.py` (v3.1) | `B3V31_FREEZE_OK aea51292...` (line above) |
| `python -I -B test_b3v31_wrapper_path.py` (v3.1) | `ALL 43 CHECKS PASSED` (S0, S1 -Resume, S2 -Continue, S3, S4 -Resume bind exactly; v3 wrapper negative control fails with the locked session's exact text; v1/v2/v3 tokens refused; no GAUSS process; real results unchanged) |
| same test in a scratch copy with the v3 wrapper substituted (mutation check, deleted afterwards) | `15 CHECKS FAILED` (every fixed-wrapper binding case fails with `Stage` = `-Stage`) |
| `python -I -B test_b3v3_host.py` (v3.1; TEST-mode supervisor sessions in temp dirs, FakeProbe facts, ~2 s fixture canary sleeps, never stage mode, never GAUSS, never a real results/ write) | `ALL 70 CHECKS PASSED` |
| `powershell -File test_run_b3_guards.ps1` (v3.1; -DryRun/-PlanOnly in temp dirs) | `ALL 31 CHECKS PASSED` (S0-S4 refused without authorization; no v1/v2/v3 token authorizes v3.1) |
| `python -I -B test_analyze_b3.py` (v3.1) | `ALL 94 CHECKS PASSED` |
| `python -I -B test_b3.py` (v3.1) | `ALL 30 CHECKS PASSED` |
| `powershell -File scripts\verify_sslib_pin.ps1 -Strict` (repo root) | `PASS` (pinned commit `a32885be...`, 10 files, sslib 2.1.2) |
| `python -I -B verify_b3_freeze.py` in `..\tvp_boundary_inference_b3`, `_v2`, `_v3` | `B3_FREEZE_OK b0ed260a...`, `B3V2_FREEZE_OK 865a5ff2...`, `B3V3_FREEZE_OK 8dec086b...` |

The original v3 `test_b3v3_host.py` was not rerun: v3's inheritance is
proven by its own freeze verifier and by the byte-identity / listed-
substitution checks in the v3.1 verifier, and it would only exercise the
locked namespace.

## Notes

- Inherited label text in `test_b3v3_host.py` still reads "real v3
  directory" for checks that run against the v3.1 directory itself (only the
  token and scratch path were substituted, to keep the derivation minimal).
- The `B3V3_*` environment variables and supervisor/wrapper log markers are
  kept from v3 on purpose (HI-1 unchanged); the v3.1-specific markers are
  the token `AUTHORIZE B3V31` and `B3V31_FREEZE_OK`.
- Next step is the owner's only: decide whether to authorize v3.1 S0 with a
  committed `AUTHORIZE B3V31 S0` line and register a one-shot task from
  `b3v3_task_template.xml` (v3.1 path). Nothing here authorizes it.

## Authorization (2026-10-28, Orca task `task_07620d69dd05`)

The owner authorized **v3.1 S0 only**. `AUTHORIZATION.txt` (outside the
freeze manifest) is exactly `AUTHORIZE B3V31 S0`; S1-S4 are refused and K is
not a stage. Pre-run commit: S0, the RAM gate, the canary, the host gate and
every GAUSS job are unrun; no scheduled task was registered, started, edited
or deleted; `results/` holds only `README.md`.

| command | result |
|---|---|
| `python -I -B verify_b3_freeze.py` | `B3V31_FREEZE_OK aea512920e83... v3_lock=driver_error authorization=S0 measurement=zero empirical_rows=0` |
| `powershell -File test_run_b3_guards.ps1` | `ALL 40 CHECKS PASSED` (authorized-S0 branch by `-DryRun` only; S1-S4 refused; no v1/v2/v3 token authorizes v3.1) |
| `python -I -B test_b3v31_wrapper_path.py` / `test_b3v3_host.py` / `test_analyze_b3.py` / `test_b3.py` | 43/43, 70/70 (TEST mode, temp dirs), 94/94, 30/30 |
| v1 / v2 / v3 verifiers; v3 `results/` SHA-256 before/after | `b0ed260a...`, `865a5ff2...`, `8dec086b...` unchanged; 27 v3 result files byte-identical |
| `scriptserify_sslib_pin.ps1 -Strict` | `PASS` (`a32885be...`, 2.1.2) |

Next step, owner only (HI-1.8): register one one-shot task under a new name
`GAUSS-B3V31-S0-<yyyymmdd>-<hhmm>` from `b3v3_task_template.xml` with this
directory as the working directory and `--stage S0`, from the owner's own
shell. The v3 tasks are not reused.

## S1 authorization (2026-10-28, Orca task `task_267bcba59a70`)

After the v3.1 S0 PASS (`RESULTS_S0.md`, pinned by `S0_EVIDENCE.sha256`), the
owner authorized **v3.1 S1 only**. `AUTHORIZATION.txt` (outside the freeze
manifest) is exactly `AUTHORIZE B3V31 S1`; S0 is no longer authorized (it is
complete and is never replanned), S2-S4 are refused and K is not a stage.
Pre-run commit: S1, its RAM gate, canary and host gate and every GAUSS job
are unrun; no scheduled task was registered, started, edited or deleted;
`results/` is byte-identical to the S0 PASS commit `0db630e`.

| command | result |
|---|---|
| `python -I -B verify_b3_freeze.py` | `B3V31_FREEZE_OK aea512920e83... v3_lock=driver_error authorization=S1 measurement=started empirical_rows=682` |
| `sha256sum -c S0_EVIDENCE.sha256` | all 112 files OK; `results/` (+ freeze/evidence manifests) SHA-256 identical before and after |
| `run_b3.ps1 -Stage S0 -DryRun` (real `results/`) | exit 4, `B3V3_REFUSED stage S0 requires the line 'AUTHORIZE B3V31 S0'` (S0 not replanned; `run_state.json` also records `stages_done=[S0]`, `s0_passed=true`) |
| `run_b3.ps1 -Stage S1 -DryRun` (real `results/`) | exit 0, `600 GAUSS jobs to run, 3720 optimized fit starts; plan total 14625 (ceiling 14625; ... S1 600/3720 ...); already recorded 0`, 600 plan lines; nothing written |
| `run_b3.ps1 -Stage S2/S3/S4 -DryRun` | exit 4, each `B3V3_REFUSED stage S<k> requires the line 'AUTHORIZE B3V31 S<k>'` |
| `powershell -File test_run_b3_guards.ps1` | `ALL 31 CHECKS PASSED` (authorized S1 still needs its prerequisite in an empty temp results dir; S0, S2-S4 refused) |
| `python -I -B test_b3v31_wrapper_path.py` / `test_analyze_b3.py` / `test_b3.py` | 43/43, 94/94, 30/30 |

Next step, owner only (HI-1.8): register one one-shot task under the new name
`GAUSS-B3V31-S1-<yyyymmdd>-<hhmm>` from `b3v3_task_template.xml` with this
directory as the working directory, `--stage S1` and no mode argument, from
the owner's own shell. The S0 task is not reused.

## S2 authorization (2026-10-29, Orca task `task_97ad87bb561f`)

After the v3.1 S1 operational checkpoint (`RESULTS_S1.md`, pinned by
`S1_EVIDENCE.sha256`), the owner authorized **v3.1 S2 only**.
`AUTHORIZATION.txt` (outside the freeze manifest) is exactly
`AUTHORIZE B3V31 S2`; S0 and S1 are complete (`run_state.json`
`stages_done` [S0, S1], `restarts` 0, `stopped` false) and are never
replanned, S3-S4 are refused and K is not a stage. Pre-run commit: S2, its
RAM gate, canary and host gate and every GAUSS job are unrun; no scheduled
task was registered, started, edited or deleted; every `results/` file
(2,541 incl. README) is SHA-256 identical before and after these checks.

| command | result |
|---|---|
| `python -I -B verify_b3_freeze.py` | `B3V31_FREEZE_OK aea512920e83... v3_lock=driver_error authorization=S2 measurement=started empirical_rows=14682` (rows unchanged from the S1 checkpoint) |
| `sha256sum -c S1_EVIDENCE.sha256` | all 2,540 files OK |
| `S0_EVIDENCE.sha256` re-check | 112/112: 101 byte-identical; the 10 S1-appended files still begin with the exact pinned S0 bytes; `run_state.json` S0 version at `0db630e` matches |
| `run_b3.ps1 -Stage S0/S1 -DryRun` (real `results/`) | exit 4, `B3V3_REFUSED stage S<k> requires the line 'AUTHORIZE B3V31 S<k>'` (neither replanned; guard "completed stage not rerun" also passes) |
| `run_b3.ps1 -Stage S2 -DryRun` (real `results/`) | exit 0, `600 GAUSS jobs to run, 3600 optimized fit starts; plan total 14625 (ceiling 14625; ... S2 600/3600 ...); already recorded 0`; 600 plan lines (200 each mout/mwarp/moracle, r 51..100); nothing written |
| `run_b3.ps1 -Stage S3/S4 -DryRun` | exit 4, each `B3V3_REFUSED stage S<k> requires the line 'AUTHORIZE B3V31 S<k>'` |
| `powershell -File test_run_b3_guards.ps1` | `ALL 31 CHECKS PASSED` |
| `python -I -B test_b3v31_wrapper_path.py` / `test_analyze_b3.py` / `test_b3.py` | 43/43, 94/94, 30/30 |

Frozen isolation unchanged (`b3v3_host.py`, `b3v3_task_template.xml` pinned
by `FREEZE.sha256`): RAM gate 4.0 GiB held 300 s, canary 60 s at S2, 240-min
session cap, one-shot time trigger, `IgnoreNew`, no restart-on-failure,
`AllowStartOnDemand` and `StartWhenAvailable` false, no wake timer.

Next step, owner only (HI-1.8): register the one-shot task
`GAUSS-B3V31-S2-20261029-0800` (time trigger 2026-10-29 08:00 local) from
the comment-stripped `b3v3_task_template.xml` with this directory as the
working directory, `--stage S2` and no mode argument, from the owner's own
shell, before 08:00 (late start is disabled). The S1 task is not reused.

## S3 authorization (2026-10-29, Orca task `task_958c2bb09d3e`)

After the v3.1 S2 operational checkpoint (`RESULTS_S2.md`, pinned by
`S2_EVIDENCE.sha256`), the owner authorized **v3.1 S3 only**.
`AUTHORIZATION.txt` (outside the freeze manifest) is exactly
`AUTHORIZE B3V31 S3`; S0, S1 and S2 are complete (`run_state.json`
`stages_done` [S0, S1, S2]) and are never replanned, S4 is refused and K is
not a stage. Pre-run commit: S3, its RAM gate, canary and host gate and every
GAUSS job are unrun; no scheduled task was registered, started, edited or
deleted; every `results/` file (4,965 incl. README) and `FREEZE.sha256`,
`PROTOCOL.md` and all three stage manifests are SHA-256 identical before and
after these checks; no `tgauss`/`gauss`/`pythonw` process was running.

| command | result |
|---|---|
| `python -I -B verify_b3_freeze.py` | `B3V31_FREEZE_OK aea512920e83... v3_lock=driver_error authorization=S3 measurement=started empirical_rows=28282` (rows unchanged from the S2 checkpoint) |
| `sha256sum -c S2_EVIDENCE.sha256` | all 4,964 files OK |
| `S1_EVIDENCE.sha256` re-check | 2,526 byte-identical; 10 S2-appended files keep the exact S1 prefix at a line boundary; `outer`/`warp`/`oracle.csv` (analyzer sorted rewrite) and `run_state.json` as accounted in `RESULTS_S2.md`; `git diff HEAD -- results/` empty |
| `S0_EVIDENCE.sha256` re-check | 101 byte-identical; 10 appended files keep the exact S0 prefix; `run_state.json` S0 version at `0db630e` |
| `run_b3.ps1 -Stage S0/S1/S2 -DryRun` (real `results/`) | exit 4, `B3V3_REFUSED stage S<k> requires the line 'AUTHORIZE B3V31 S<k>'` (none replanned) |
| `run_b3.ps1 -Stage S3 -DryRun` (real `results/`) | exit 0, `600 GAUSS jobs to run, 3600 optimized fit starts; plan total 14625 (ceiling 14625; ... S3 600/3600 ...); already recorded 0`; 600 plan lines (200 each mout/mwarp/moracle, r 101..150, 50 distinct r); nothing written |
| `run_b3.ps1 -Stage S4 -DryRun` | exit 4, `B3V3_REFUSED stage S4 requires the line 'AUTHORIZE B3V31 S4'` |
| `run_b3.ps1 -Stage K -DryRun` | exit 1, rejected by `ValidateSet` (S0..S4 only) |
| `powershell -File test_run_b3_guards.ps1` | `ALL 31 CHECKS PASSED` |
| `python -I -B test_b3v31_wrapper_path.py` / `test_analyze_b3.py` / `test_b3.py` | 43/43, 94/94, 30/30 |

Frozen isolation unchanged (`b3v3_host.py`, `b3v3_task_template.xml` pinned
by `FREEZE.sha256`): RAM gate 4.0 GiB held 300 s, canary 60 s, 240-min
session cap, one-shot time trigger, `IgnoreNew`, no restart-on-failure,
`AllowStartOnDemand` and `StartWhenAvailable` false, no wake timer.

### Owner-run one-shot plan for S3 (HI-1.8; not registered or run by any agent)

Constraints: one session, `--stage S3` with **no** `--resume`/`--continue`
(no resume, continue, replay or rerun); one start time chosen and supplied
by the owner (none is chosen here); the time must be in the future at
registration because late start is disabled; AC power, sleep and hibernate
off, heavy applications closed; the S0-S2 tasks are not reused, and nothing
starts the task on demand. Run from the owner's own (non-elevated)
PowerShell, in this directory, after this commit:

```powershell
$start = Read-Host 'S3 start, local yyyy-MM-ddTHH:mm:00'   # owner supplies; no default
$t  = [datetime]::ParseExact($start, 'yyyy-MM-ddTHH:mm:ss', $null)
if ($t -le (Get-Date).AddMinutes(5)) { throw 'start must be > 5 min in the future' }
if ((Get-Content -Raw AUTHORIZATION.txt).Trim() -ne 'AUTHORIZE B3V31 S3') { throw 'not authorized' }
if (git status --porcelain -- .) { throw 'study directory not clean' }
$name = 'GAUSS-B3V31-S3-' + $t.ToString('yyyyMMdd-HHmm')
$xml  = (Get-Content -Raw b3v3_task_template.xml) -replace '(?s)<!--.*?-->', ''
$xml  = $xml.Replace('{{STAGE}}','S3').Replace(' {{MODE_ARGS}}','').
        Replace('{{PYTHONW}}',(Get-Command pythonw.exe).Source).
        Replace('{{V3DIR}}',(Get-Location).Path).
        Replace('{{START_BOUNDARY}}',$t.ToString('yyyy-MM-ddTHH:mm:ss')).
        Replace('{{USER}}',"$env:USERDOMAIN\$env:USERNAME")
if ($xml -match '\{\{') { throw 'unfilled placeholder' }
Register-ScheduledTask -TaskName $name -Xml $xml      # registers only; never Start-ScheduledTask
schtasks /query /tn $name /v /fo list                 # check: One Time Only, $start, args end '--stage S3'
```

Agents afterwards read only `results/supervisor/*/heartbeat.json`,
`gate.json`, `exit.json` and the driver's `run_log.txt`.

## S4 authorization (2026-10-29, Orca task `task_72dce6daf43f`)

After the v3.1 S3 operational checkpoint (`RESULTS_S3.md`, pinned by
`S3_EVIDENCE.sha256`, committed in `54ca6a8`), the owner explicitly
authorized **v3.1 S4 only**, as the next stage. `AUTHORIZATION.txt` (outside
the freeze manifest) is exactly `AUTHORIZE B3V31 S4`; S0-S3 are complete
(`run_state.json` `stages_done` [S0, S1, S2, S3]) and are never replanned,
and K is not a stage. Per the frozen `PROTOCOL.md` ("Stages S1-S4"), S4 is
r = 151..200 (600 jobs / 3,600 fits), then the replay of every simulated
dataset (4 replay jobs, 0 fits) and the single final analysis; nothing in
that plan, the freeze or the stop rules changes here.

**S4 is authorized but NOT launched.** Pre-run commit: S4, its RAM gate,
canary and host gate, every GAUSS job, the replay and the final analysis are
unrun; no scheduled task was registered, started, edited or deleted; no
`run_b3.ps1` invocation (not even `-DryRun`) was made for this commit. No
start time has been supplied by the owner, so none is chosen here. Checks at
this commit (read-only):

| command | result |
|---|---|
| `python -I -B verify_b3_freeze.py` | `B3V31_FREEZE_OK aea512920e83... authorization=S4 measurement=started empirical_rows=41882` (rows unchanged from the S3 checkpoint) |
| `sha256sum -c S3_EVIDENCE.sha256` | all 7,388 files OK |
| SHA-256 of every `results/` file | identical to the S3 as-found snapshot (7,389 incl. README) |
| `git diff 08ec300 HEAD` on every `FREEZE.sha256` path, `FREEZE.sha256` and the S0-S2 manifests | empty; the only freeze-adjacent byte change is `AUTHORIZATION.txt` (S3 -> S4) |

Frozen isolation unchanged (`b3v3_host.py`, `b3v3_task_template.xml` pinned
by `FREEZE.sha256`): RAM gate 4.0 GiB held 300 s, canary 60 s, 240-min
session cap, one-shot time trigger, `IgnoreNew`, no restart-on-failure,
`AllowStartOnDemand` and `StartWhenAvailable` false, no wake timer.

### Owner-controlled launch boundary for S4 (HI-1.8; not registered or run by any agent)

The S4 one-shot task is registered **only by the owner**, from the owner's
own (non-elevated) PowerShell, **at a future start time the owner supplies**.
No agent registers, edits, deletes or starts it, and no agent picks the time.
Constraints: one session, `--stage S4` with **no** `--resume`/`--continue`
(no resume, continue, replay or rerun outside the frozen S4 plan); the time
must be in the future at registration because late start is disabled; AC
power, sleep and hibernate off, heavy applications closed; the S0-S3 tasks
are not reused, and nothing starts the task on demand. Run in this directory,
after this commit:

```powershell
$start = Read-Host 'S4 start, local yyyy-MM-ddTHH:mm:00'   # owner supplies; no default
$t  = [datetime]::ParseExact($start, 'yyyy-MM-ddTHH:mm:ss', $null)
if ($t -le (Get-Date).AddMinutes(5)) { throw 'start must be > 5 min in the future' }
if ((Get-Content -Raw AUTHORIZATION.txt).Trim() -ne 'AUTHORIZE B3V31 S4') { throw 'not authorized' }
if (git status --porcelain -- .) { throw 'study directory not clean' }
$name = 'GAUSS-B3V31-S4-' + $t.ToString('yyyyMMdd-HHmm')
$xml  = (Get-Content -Raw b3v3_task_template.xml) -replace '(?s)<!--.*?-->', ''
$xml  = $xml.Replace('{{STAGE}}','S4').Replace(' {{MODE_ARGS}}','').
        Replace('{{PYTHONW}}',(Get-Command pythonw.exe).Source).
        Replace('{{V3DIR}}',(Get-Location).Path).
        Replace('{{START_BOUNDARY}}',$t.ToString('yyyy-MM-ddTHH:mm:ss')).
        Replace('{{USER}}',"$env:USERDOMAIN\$env:USERNAME")
if ($xml -match '\{\{') { throw 'unfilled placeholder' }
Register-ScheduledTask -TaskName $name -Xml $xml      # registers only; never Start-ScheduledTask
schtasks /query /tn $name /v /fo list                 # check: One Time Only, $start, args end '--stage S4'
```

Agents afterwards read only `results/supervisor/*/heartbeat.json`,
`gate.json`, `exit.json` and the driver's `run_log.txt`.
