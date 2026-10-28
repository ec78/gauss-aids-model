# TVP-AIDS Phase B3, protocol v3.1: Operational Hotfix HF-1 (2026-10-28)

_Frozen with the v3.1 freeze. Private and dev-only. Orca task
`task_4416a5d6234a`. This document changes no statistical quantity: the
statistical design is `PROTOCOL.md` (Amendment A1), byte-identical to v3 and
v2, and the host-isolation layer is `HOST_ISOLATION_AMENDMENT_2026-10-27.md`
(HI-1), byte-identical to v3. HF-1 supersedes only the operational driver
launch path._

## 1. Why v3 is locked

The owner authorized v3 S0 only (`AUTHORIZE B3V3 S0`, commit `0613c3f`).
Two v3 supervisor sessions ran under that authorization:

| session | outcome |
|---|---|
| `20261028T123001Z-S0-c3851911` | canary OK (600.9 s); host gate refused on `no_pending_reboot`; `gate_refused`, not launched, not locking, 0 job rows |
| `20261028T180000Z-S0-8ecf4048` | canary OK (600.9 s); host gate passed; driver launched and threw before `run_b3.ps1` ran: `Cannot validate argument on parameter 'Stage'. The argument "-Stage" does not belong to the set "S0,S1,S2,S3,S4"`; class `driver_error` (locking), 0 job rows; `LOCKED.json` written |

Root cause (a wrapper defect, not a host or statistical event):
`b3v3_launch_driver.ps1` built `$a = @("-Stage", $Stage)` (plus `"-Resume"` /
`"-Continue"`) and invoked `& run_b3.ps1 @a`. Splatting an array into a
script invoked in-process binds its elements positionally, so `run_b3.ps1`
received the literal string `-Stage` as its `Stage` value and failed its
`ValidateSet`. The supervisor's own argument list was correct (the wrapper's
`driver_start.json` records `stage=S0`). The defect was not caught because
every v3 fixture reached the wrapper only through `-SelfTest` / `-Canary`;
the driver branch first executed in the authorized session. (The guard tests
call `run_b3.ps1` through `powershell.exe -File`, where an array splat
becomes separate command-line arguments and binds by name, so they could not
see it either.)

Under HI-1 a `driver_error` locks the track, and v3 stays locked: its lock,
freeze (`8dec086b...`), authorization and both session records are kept
byte-for-byte and are not cleared, rerun or reused.

## 2. What v3.1 is

A fresh namespace, `dev/experiments/tvp_boundary_inference_b3_v31/`, with its
own frozen files, verifier, authorization file and `results/`:

- **Byte-identical to v3 (30 files):** `PROTOCOL.md`, the HI-1 amendment,
  `DECISION.md`, budget files, `b3_budget.py`, `b3_diag.py`, `test_b3.py`,
  `seeds.csv`, `b3_seeds.py`, the GAUSS harness (`b3_lib.src`, three `.inc`
  files, five templates), `analyze_b3.py`, `test_analyze_b3.py`,
  `b3v3_canary.ps1`, `V1_EVIDENCE.sha256`, `V2_EVIDENCE.sha256`,
  `.gitignore`, `diag/*` (5).
- **Derived from v3 by listed substitutions only (7 files)**, each
  `(v3 text, v3.1 text, exact occurrence count)` in `verify_b3_freeze.py`:
  - `b3v3_launch_driver.ps1` (`WRAPPER_SUBS`): **the fix.** The driver
    branch builds a hashtable, `$a = @{ Stage = $Stage }`, adding
    `Resume = $true` / `Continue = $true` when given, so `& run_b3.ps1 @a`
    binds every parameter by name. Plus a synopsis note.
  - `b3v3_supervisor.py` (`SUPERVISOR_SUBS`): `driver_args()` now holds the
    driver's wrapper argument list (same values as v3) so the regression
    drives the exact production list; docstring and token mention.
  - `b3v3_host.py` (`HOST_SUBS`): `AUTH_TOKEN = "AUTHORIZE B3V31"`.
  - `run_b3.ps1` (`DRIVER_SUBS`): token `AUTHORIZE B3V31 <stage>`, marker
    `B3V31_FREEZE_OK`, protected-path base `0613c3f`, allowed prefixes (this
    directory, `dev/experiments/tvp_boundary_inference_b3_v3/results/supervisor/`
    and `PROJECT_STATUS.md`), the v3.1 frozen-file list, and a synopsis note.
    The plan, jobs, budget, thresholds, analyzer calls and every other line
    are v3's.
  - `test_run_b3_guards.ps1`, `test_b3v3_host.py`, `b3v3_task_template.xml`:
    the token, namespace path and labels only.
- **New (4 frozen files):** this document, `V3_EVIDENCE.sha256`,
  `verify_b3_freeze.py` (v3.1) and `test_b3v31_wrapper_path.py`.

Unchanged from v3 by construction: every HI-1 constant (RAM floor 4.0 GiB for
300 s, heartbeat 30 s / stale 90 s, canary 600 s at S0 and 60 s otherwise,
gate age 1800 s, one restart per stage), the exit classes and lock rules,
the console-less launch flags, the `B3V3_*` supervisor/wrapper environment
variables and log markers, the job plan (S0 16 jobs / 105 fits; plan total
14,625), and the statistical design.

## 3. Evidence pins

`V3_EVIDENCE.sha256` pins (normalized SHA-256, CR removed) every git-tracked
v3 file plus every file of `results/supervisor/` in v3: both S0 sessions and
`LOCKED.json`. The v3 supervisor evidence is committed unchanged with the
v3.1 freeze (owner/coordinator decision, following the v2 evidence-commit
precedent `33d28c1`) so that a clean tree is possible and the v3.1 driver's
protected-path check can allow exactly that pinned path. The v3.1 verifier
also requires: v3 `FREEZE.sha256` at `8dec086b...`; v3's own verifier
printing `B3V3_FREEZE_OK` at it with `v2_freeze=865a5ff246da`,
`v1_freeze=b0ed260a28bd`, `b2_freeze=0e892a0ac9ad`, `authorized=S0
measurement=started empirical_rows=0`; `LOCKED.json` recording the
`20261028T180000Z-S0-8ecf4048` `driver_error`; that session's records showing
the Stage-binding defect and `jobs_at_exit` 0 rows; and v3 `results/` holding
only `README.md` and `supervisor/` (no run state, no study table).

## 4. Production-path regression

`test_b3v31_wrapper_path.py` drives `driver_args()` -> `launch_child(kind=
"driver")` -> `powershell.exe -File b3v3_launch_driver.ps1` (driver branch)
-> `run_b3.ps1` for S0, S1 -Resume, S2 -Continue, S3 and S4 -Resume, in
throwaway directories outside the repository holding a byte-copy of the
wrapper under test and a stand-in `run_b3.ps1` whose `param()` block is the
real one verbatim and whose body only records what bound. It requires exact
`Stage`/`Resume`/`Continue` binding, no positional leftovers, and that the
stand-in (not the real driver) ran. The frozen v3 wrapper through the same
path must fail with the exact text recorded in the locked v3 session. No
GAUSS process, real driver, canary, supervisor session, host gate, fit or
study runs.

## 5. Authorization and measurement

v3.1 is frozen with **no authorization** (`AUTHORIZATION.txt` holds no
`AUTHORIZE` line), **zero measurement** (`results/` holds only `README.md`)
and **0 empirical rows**. No v1, v2 or v3 token authorizes v3.1
(`AUTHORIZE B3`, `AUTHORIZE B3V2`, `AUTHORIZE B3V3` are refused by the driver
and the supervisor). Any v3.1 stage needs a new, explicit owner line
`AUTHORIZE B3V31 <stage>` in a committed `AUTHORIZATION.txt`; S0 would start
the plan at its first job in the fresh `results/`, with its own canary and
host gate. Nothing from v1, v2 or v3 (sessions, gates, canaries, jobs, rows,
fits, clocks, restarts) is copied, pooled or credited. No public inference,
calibration or speed claim follows from v3.1.
