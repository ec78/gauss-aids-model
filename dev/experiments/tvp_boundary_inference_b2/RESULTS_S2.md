# TVP-AIDS Phase B2: Stage S2 status (INTERRUPTED, incomplete)

_Recorded 2026-10-23 under the frozen protocol (`PROTOCOL.md`, freeze hash
`0e892a0ac9adcb662542f2a235282a184127383d7d4c3974beb3e9f640b29cfe`, freeze
commit `c634f2c`, S0 evidence `657a339`, S1 evidence `75cac5b`, owner S2
authorization commit `809deb9` = measurement HEAD, Orca task
`task_fa0acbb6fa93`). Private dev-only operational evidence. **S2 did not
complete, and no frozen stop rule fired.** The S2 final analysis did not run.
Under the frozen rule, `size.csv`, `law.csv` and `summary_S2.json` are written
only after a completed or stopped S2, so none exists. No LR level, p value,
size, rejection rate, quantile, coverage, identification or speed figure was
computed, used or is reported here._

## Verdict

**S2 INTERRUPTED by a harness kill.** At 2026-10-23 21:47:52, Claude Code's
background-shell memory-pressure reaper killed the driver process. It ran
under a background shell of this Claude Code session. This is not a GAUSS
memory-cap kill (the frozen cap is 6 GB; the peak working set was 46 MB). It is
not a frozen memory-gate stop, a timeout, a ceiling or a scientific stop rule.
There is no `results/STOP.txt`. `run_state.json` has no stopped stage, and S2
is not in `stages_done`. The S2 `sessions` entry exists, and `restarts = 0`.

The protocol allows exactly one documented restart (`run_b2.ps1 -Stage S2
-Resume`) after a host-memory kill; a second kill stops the E track. This
restart was **not used**. It was put to the coordinator (Orca question
`msg_186728e7602b`, plus escalation `msg_4cab3775673f`), and no ruling arrived
in about 95 minutes of waiting. It remains available for a later explicitly
approved session. That session reruns the preflight, then runs the remaining
jobs from the first job id not in `jobs.csv`.

## Launch and host memory (including a message race)

- **Before launch:** `verify_b2_freeze.py` gave `B2_FREEZE_OK 0e892a0a...
  files=26 seeds=802`. `verify_sslib_pin.ps1 -Strict` passed (pin `a32885be`).
  The tree was clean at `75cac5b`.
- **Authorization:** the authorization commit `809deb9` replaced
  `AUTHORIZATION.txt` with exactly `AUTHORIZE B2 S2`.
- **Dry runs:** K returned `B2_REFUSED` (exit 4), and so did S1, which is no
  longer authorized. The S2 dry run showed 900 jobs and 4,500 fit starts, which
  equals the remaining E fit ceiling, with no overlap with the S0/S1 job ids.
- **Host check:** sampled immediately before launch. No `tgauss`/`gauss`
  process was running, and free memory was 1.86-1.90 GB over 15 s.
- **Message race:** a coordinator orchestration check right before launch
  returned 0 messages. A coordinator hold ("do not launch while free memory
  < 2.0 GB; require >= 2.0 GB for one minute") arrived **after** the launch,
  so the run started at 1.86-1.90 GB. This is above the frozen 1 GB in-driver
  gate but below that additional prelaunch condition. The coordinator then
  ruled: continue this single authoritative run under the frozen 1 GB rule,
  with no stop, restart or rerun, and report the race. This file reports it.
- **During the run:** free memory at every S2 job start was >= 1.73 GB, and
  the peak GAUSS working set was <= 46 MB. There were no memory waits.
- **After the kill:** 2.03 GB was free, and no GAUSS process remained (no
  orphan).

## Preflight (S2 session, `results/preflight.csv`, `results/gates.csv`)

`preflight PASS` was logged at 20:57:05 at HEAD `809deb9`, covering:

- frozen hashes (26 files) and `verify_b2_freeze.py`
- reused Q0, Phase C and B1 files equal their freezes
- `seeds.csv` regenerated identical
- protected paths unchanged since `16acfa0`, and the tree was clean
- no other GAUSS process
- strict pin
- analyzer and budget fixtures and guards
- Stage 6 30/30 and P5 12/12
- `b2_gates.e` G1-G8

## What ran (`results/jobs.csv`, stage S2)

| design slot | gout r 26..100 | mout r 26..100 | mwarp r 26..100 |
|---|---|---|---|
| 1 (1001) | 75/75 | 75/75 | 75/75 |
| 2 (1002) | 27/75 (r 26..52) | 27/75 (r 26..52) | 26/75 (r 26..51) |
| 3 (1003) | 0/75 | 0/75 | 0/75 |
| 4 (1004) | 0/75 | 0/75 | 0/75 |

- **Recorded jobs:** 305 of 900 planned S2 jobs, every one `done=True`. No job
  had a GAUSS error, timeout, budget kill or memory kill.
- **Interrupted job:** `mwarp-s2-r52` was running when the driver was killed.
  Its generated script is `results/gen/mwarp-s2-r52.e`. It printed 3 of its 6
  fit starts to the driver's temporary capture, which is preserved verbatim
  (gzip `-n`, so `git diff --check` stays clean on raw GAUSS whitespace) as
  `results/logs/interrupted_mwarp-s2-r52.partial.{out,err}.gz`. The original
  SHA-256 values are `dcc26e27...977f7` (out) and `7ba27dee...1d332` (err). It has **no**
  `jobs.csv` row and contributed no row to any results CSV.
- **Not reached:** 594 jobs (`mout-s2-r53`/`gout-s2-r53` onward for slot 2,
  and all of slots 3 and 4) plus the 4 S2 replay jobs.
- **Fits:** E fit starts went from 1,890 to 3,414 (1,524 in S2). All 3,414 fit
  rows have `retcode 0`.
- **Analyzer:** `analyze_b2.py --stage S2 --mode check` after the kill
  returned `B2_CONTINUE fits={1: 3414, 2: 0}` (exit 0), so no check-mode stop
  rule fires on the rows that exist.

S2 job walls (s): `gout` mean 7.75, max 10.53; `mout` mean 10.00, max 13.43;
`mwarp` mean 10.14, max 13.68. These are below the S1 means on a quieter host.

## Reuse and integrity of S0/S1 rows (no rerun, no replacement)

- **Driver-extracted tables:** every table at `75cac5b` is a byte-identical
  prefix of its current version: `jobs`, `fits`, `fitstarts`, `fitq`, `sims`,
  `replay`, `evals`, `init`, `nullq`, `draws`, `inve`, `invsim`, `invdraw`,
  `design`, `gates` and `preflight`. This was checked with `cmp -n`.
- **Analyzer tables:** `outer`, `warp`, `crn`, `floor`, `inv`,
  `summary_S0/S1.json` and `checkpoint_S1.json` are byte-identical to
  `75cac5b`.
- **No rerun:** `jobs.csv` has no duplicate job id (632 rows = 327 S0/S1 + 305
  S2), so no S0/S1 job was rerun.

## Replay

305 new S2 datasets were simulated (`sims.csv` went from 320 to 625 rows).
None has been replayed yet, because the per-design S2 replay jobs run after
all S2 replicate jobs. This is **not** a replay-mismatch or unreplayed-dataset
stop: the rule is evaluated at the end of the stage (`--replay-done`), which
was not reached. The 320 S0/S1 datasets remain replayed exactly.

## Ceilings and clock

| ceiling | used | limit | remaining |
|---|---|---|---|
| E fits | 3,414 (270 S0 + 1,620 S1 + 1,524 S2) | 6,390 | 2,976 (the unrun 596 S2 jobs incl. the interrupted one need exactly 2,976) |
| E wall (accumulated, `run_state.json`) | 133.25 min (82.61 before S2 + 50.64 S2) | 360 min | 226.7 min |

At the S2 means, the unrun remainder plus preflight and replays is about 105
min, inside the remaining wall. This is an estimate, not a claim.

## Stop rules evaluated on the rows that exist

- **Fit/wall ceilings:** not reached. **Memory rules:** gate never waited; no
  cap breach. **Timeouts:** none. **Seed/design consistency:** analyzer check
  passed. **Reruns:** none.
- **Failure budget (statuses only, via the analyzer check):** no stop. The S2
  `outer.csv`/`warp.csv`/`floor.csv` with LR columns are produced only by the
  S2 final analysis, which did not run. So per-row S2 statuses are not
  tabulated here, beyond the analyzer's `B2_CONTINUE`.

## Cell K

Not authorized and not run. `AUTHORIZATION.txt` holds only `AUTHORIZE B2 S2`,
the K dry run is `B2_REFUSED`, there is no `k-*` row in `jobs.csv`, and
`k_elapsed_min = 0`.

## Limitations and non-claims

1. S2 is incomplete. Nothing here is a calibration, size, p-value, coverage,
   identification or speed result, and no `warpSizeEstimate` or
   `nullLawQuantile` exists.
2. The run started below the coordinator's additional 2 GB prelaunch condition
   (message race, above). The frozen 1 GB rule was met at every job.
3. A resumed session would use the protocol's single restart. A second host
   kill would stop the E track under the frozen rule. The kill came from Claude
   Code's idle-session memory reaper. Rerunning it under the same harness
   without freeing memory, or without starting Claude Code with
   `CLAUDE_CODE_DISABLE_BG_SHELL_PRESSURE_REAP=1`, risks that second kill.
4. Everything in `PROTOCOL.md` "Non-claims" and `RESULTS_S1.md` limitations
   applies.

Full SHA-256 of the interrupted-job captures (before gzip):
`dcc26e271a5a8240a82c45722eea596dfdafef1775e717c9c06d27e860e977f7` (`.out`) and
`7ba27dee2a0bc0422c4795b7200480522fc21c8fe6edca8a46c7240df781d332` (`.err`).

## Verify

```powershell
cd dev\experiments\tvp_boundary_inference_b2
python -I verify_b2_freeze.py
python -I analyze_b2.py --results results --plan B --seeds seeds.csv --stage S2 --mode check
```
