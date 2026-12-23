# TVP-AIDS Phase B3 (B3-W/O): Stage S1 results (STOPPED, operational only)

_Measured 2026-10-26 under the frozen protocol (`PROTOCOL.md`, freeze hash
`b0ed260a28bd9c431161ab428859359f0eafc06e58eb6492df61616d0b2cbf26`, freeze
commit `04a51fc`), authorization commit `04ada3a` (measurement HEAD), Orca
task `task_4135c6d56424`. Private dev-only operational evidence. No LR
level, p value, S_W, S_O, Delta, quantile law, A2 result or calibration
verdict was computed or inspected. No p-value, size, coverage, calibration,
identification or speed claim is made or implied._

## Verdict

**S1 STOPPED. The B3 track is locked.** The stop has two causes:

1. **A frozen-driver defect.** `run_b3.ps1` skips every study `moracle`
   job, so the oracle (CRN negative-control) family is never run.
2. **A coordinator stop.** The Orca coordinator saw that the oracle family
   was not being run. The terminal interrupt did not reach the detached
   driver, so the coordinator deliberately terminated the exact
   `run_b3.ps1 -Stage S1` process and its B3 `tgauss` child. That happened
   during `mwarp-s1-r8`. This was **not a host kill**, so the protocol's
   one `-Resume` per session was **not used**. No resume, patch or rerun
   was attempted.

`results/STOP.txt` and `run_state.json` (`stopped = true`, S1 session
`end_reason = "stop"`) were written by hand after the coordinator stop. They
mirror `Stop-Study` exactly: the stop reason went to the run log and to
`STOP.txt`, and the partial operational analysis (`analyze_b3.py --mode
final --stage S1 --stop-reason ...`) was run once. The driver now refuses
every stage with `B3_REFUSED the B3 track stopped`. S2, S3, S4 and cell K
remain locked and unrun. **The B2 REDESIGN verdict remains final.**

## The defect (diagnosis)

`run_b3.ps1` line 145 builds the oracle job's input dependencies like this:

```powershell
$needO = if ($geq) { @("nq_...", "a1_...") } else { @() }
```

In PowerShell, an `if`/`else` statement used as an expression emits its
branch's output **through the pipeline**. An empty array therefore yields
`$null`, not `@()`. That `$null` reaches `New-Job`'s `[string[]]$needs`
parameter, and the job object's `needs` stays `$null`. The main loop then
evaluates `@($j.needs | Where-Object { -not (Test-Path (Join-Path $workDir
"$_.fmt")) })`. Piping `$null` sends one `$null` item through the
pipeline, so the loop tests `work\.fmt`. That file does not exist, so
`$missing.Count` is 1. Every study oracle job is then logged as
`moracle-s1-rR not run: input  was not saved by its source job` (note the
empty input name) and skipped. No job row or generated script is written
for it. I reproduced this in an isolated PowerShell snippet outside the
repository: `$null -eq $j.needs` is True, the missing count is 1 with an
empty name, and a literal `@()` argument gives a count of 0. `mout` passes
a literal `@()` argument and `mwarp` passes a non-empty list, so both are
unaffected.

**Why S0 missed it.** In S0 every oracle job was a G-EQ job (`$geq = $true`),
so its `needs` list was the non-empty `nq_`/`a1_` pair and the defect never
triggered. The driver guard fixtures use `-DryRun`, which exits before the
main loop. The pre-freeze GAUSS smoke ran the templates outside the driver's
main loop. No S0 gate exercised a study-mode oracle job.

**A second, related gap.** The frozen analyzer (`--mode check`) counted the
skipped oracle units as `NOT_RUN`. Its failure budget counts only non-COMPLETE
statuses other than `NOT_RUN`, so it kept returning `B3_CONTINUE`
(`counts_by_stage.S1.oracle = 0`). The coordinator judged the oracle-family
threshold breached: 8 planned study oracle jobs were skipped, against the
"more than 4 of 200 in one family within one stage" rule. The frozen code
did not detect this.

**Why this cannot be fixed under the current authority.** The driver is a
frozen file (`FREEZE.sha256`). A fix changes the freeze hash. Under
PROTOCOL.md it needs a dated amendment section, a re-freeze and a fresh,
explicit owner approval before any further B3 measurement. The amendment
should also decide whether the analyzer must treat a skipped-but-planned job
as a failure. Because the track is locked, the amendment must also decide
how the 15 recorded S1 jobs and the stopped `run_state.json` are handled.
No such change was made here.

## Preflight (S1 session, `results/preflight.csv`)

| gate | result |
|---|---|
| frozen hashes (driver, 23 files), `verify_b3_freeze.py` (manifest, 800 seeds, 6 copies, B2 freeze `0e892a0a...`) | pass |
| reused Q0 `q0_data.inc`/`q0_design.inc`, Phase C `conv_lib.src` | pass |
| `seeds.csv` equal to a fresh `b3_seeds.py --write` | pass |
| protected paths since `ff56cac` (only the B3 directory or `PROJECT_STATUS.md`), clean tree, HEAD `04ada3a` | pass |
| `verify_sslib_pin.ps1 -Strict` | pass (`a32885be`, 10 files, version 2.1.2) |
| `test_analyze_b3.py` / `test_b3.py` / `test_run_b3_guards.ps1` | 71/71, 30/30, 5/5 (only S1 is authorized: S0, S2, S3 and S4 are refused, and an authorized S1 still needs its prerequisite) |
| Stage 6 `quaidstvpfit_test.e` / P5 `quaidstvp_loglik_xcheck_test.e` | 30/30, 12/12 |
| S0 prerequisite (`s0_passed = true`, S0 in `stages_done`) | pass |

Before the run, the authorization commit `04ada3a` changed only
`AUTHORIZATION.txt`, to exactly `AUTHORIZE B3 S1`. With that file,
`run_b3.ps1 -DryRun` refused S0, S2, S3 and S4 (exit 4) on the real results
and planned S1 as 600 jobs and 3,720 fits. After the stop,
`verify_b3_freeze.py` still prints `B3_FREEZE_OK b0ed260a...` and the
strict pin check still passes. The driver refuses S1 (track stopped) and
S2-S4 (no authorization).

## Operational accounting (`results/summary_S1.json`, `jobs.csv`, `run_log.txt`)

| item | value |
|---|---|
| measurement window | 20:03:43 to about 20:06:50 local; recorded session 3.03 of 240 min |
| accumulated wall | 5.93 of 795 min (S0 2.90 + S1 3.03, as of the last recorded job boundary; the seconds of the truncated `mwarp-s1-r8` are not in the clock) |
| S1 jobs recorded | 15: `mout-s1-r1..r8` (8) and `mwarp-s1-r1..r7` (7), all slot 1 (design 1001); every one `done = True`, no GAUSS error, no timeout, no budget kill, no memory kill |
| S1 jobs skipped by the defect | `moracle-s1-r1..r7` (7 `not run` lines in `run_log.txt`); r8 was not reached. No `moracle` study script was generated. |
| truncated, unrecorded | `mwarp-s1-r8`: started 20:06:45 and terminated by the coordinator stop. It has no `jobs.csv` row, no extracted rows and no log. Its partial stdout/stderr remain locally in the gitignored `results/_job_24e8d296...{out,err}`. It was not rerun. |
| study fits | 114 attempted and completed (8 x 9 `mout` with floor arm + 7 x 6 `mwarp`). Cumulative with S0 G-EQ: 219 of the 14,625 ceiling. The S1 plan was at most 3,720. |
| statuses | outer 8 COMPLETE / 192 NOT_RUN; warp 7 COMPLETE / 193 NOT_RUN; oracle 0 COMPLETE / 200 NOT_RUN; no INVALID, CAPPED, TIMEOUT, LR_VIOLATION or REPLAY_MISMATCH |
| failure budget (frozen analyzer) | 0 non-COMPLETE (excluding NOT_RUN) per family in S1 and 0 overall; see the gap above for the skipped oracle jobs |
| floor (reoptimized arm, r <= 10) | 8 of 40 checked, 0 material, max `\|dLR\|` 1.2e-8 (threshold 4e-4) |
| capped starts / clipped | 0 units with capped starts; 0 clipped |
| max valid-start LL gap | 7.1e-3 (operational; best-valid rule applied by the frozen B2 code) |
| CRN seed check | 0 oracle/warp pairs available (no oracle job ran). All 15 `sims` rows carry exactly their frozen `seeds.csv` seeds (outer streams for kind 1, boot streams for kind 2): 0 mismatches. |
| INV-E-lite carry-over | 240/240 rows pass. 8/8 study `mout` datasets equal their INV-E-lite datasets (sums). |
| replay | 15 simulated, 0 replayed (replay is S4-only) |
| memory | peak working set 46 MB (cap 6,144 MB); min free at S1 job start 1.76 GB (gate 1 GB); no wait-gate stop |
| no-rerun | no job id in `jobs.csv` was planned or run twice; restarts 0; no `-Resume` or `-Continue` |

Before the run, the coordinator held the start while host free memory was
1.38 GB. The run started after a recheck showed 2.14 GB free (2.18 GB
measured at launch).

## Files

The committed evidence is `results/STOP.txt`, `run_state.json`,
`run_log.txt`, `jobs.csv`, `preflight.csv`, `summary_S1.json`, `outer.csv`,
`warp.csv`, `oracle.csv` and `floor.csv` (operational columns only; no LR
column). The extracted rows are in `fits.csv`, `fitstarts.csv`, `fitq.csv`,
`sims.csv`, `init.csv`, `nullq.csv` and `design.csv`. The generated job
scripts in `gen/` are also committed. Three things stay local and are not
committed: the per-job and preflight logs in `logs/` (the repository-wide
`*.log` ignore rule, as in S0), `results/work/` (binary datasets) and
`_job_*` (both gitignored).

## Next step (owner decision; not taken here)

Under the current freeze B3 cannot continue. Continuing would need a dated
PROTOCOL.md amendment that fixes `run_b3.ps1` line 145 (and decides the
analyzer's treatment of skipped planned jobs and the disposition of this
stopped S1 attempt), a re-freeze with a new freeze hash, re-run preflight
gates, and a fresh explicit owner authorization.
