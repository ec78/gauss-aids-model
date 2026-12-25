# TVP speed stage T2: results (published as is)

Protocol: [`dev/TVP_SPEED_PROTOCOL.md`](../../TVP_SPEED_PROTOCOL.md) FROZEN v0.2
(freeze manifest digest `066fabf5d4b92d579e48bca1e9860ef5108fe297a3b5b25a00b9b4c62b479aeb`).
Harness approved at `5f5488f436c82271b5a30a0980749c9fb3306988`
(`reviews/INDEPENDENT_HARNESS_REVIEW_T2.md`). Pre-run manifest
`PRERUN_MANIFEST.json`, digest
`09b9d53087037c6bc492eeb23065b3063bdd14a31df27827973adaedadc39e87`,
committed at `079f843`. The study ran from `079f843` (every P0 confirmed
HEAD = the run commit) on 2026-12-25. Generated analysis:
[`results/analysis.md`](results/analysis.md). Final manifest:
`results/FINAL_MANIFEST.json`.

## Outcome per n1 (protocol section 8)

| n1 | outcome | basis |
|---|---|---|
| 2 | **GAIN BELOW THRESHOLD** | All 72 cells passed E1-E4. Geometric mean of per-cell `r` = **1.6434** (>= 1.50), but **4 cells have `r < 1.00`** (min 0.7319), so the no-cell-below-1.00 floor fails. |
| 3 | **NOT EQUIVALENT** | Gate stop: **E2 failed** in `N3-n13-t200-s7003-Horacle-q1` (section 7). 7 of 36 N3 cells ran; ANCHOR3 was not reached. |
| 4 | **INCOMPLETE (no claim)** | The study halted before the N4 decision; N4 and ANCHOR4 never ran (harness choice 6, README). |

**BFGS does not ship.** The ship rule (section 8) requires every `n1`
that ran to be MATERIAL GAIN; none is. Under the fail rule, `src/` is
unchanged, the "no speed claim" caveat for `quaidsTVPFit()` stays, and the
1.50 / 1.00 threshold is not reinterpreted. The owner decided on
2026-12-25 to publish as is, with no rerun and no setting changed
([`results/OWNER_DECISION_GATE_STOP.md`](results/OWNER_DECISION_GATE_STOP.md),
committed before the analysis step).

## The gate stop (n1 = 3)

`N3-n13-t200-s7003-Horacle-q1`: `n1 = 3`, tobs 200, oracle H, seed 7003
(no reserve used), shipped start; halted 2026-12-25T18:28:37, run index 1.

| arm | rc | iterations | objective calls | LL(Qfit) | max abs gradient |
|---|---|---|---|---|---|
| SHIP | 0 | 22 | 1901 | 2153.6752276455409 | 0.00377 |
| BFGS | 0 | 32 | 994 | 2153.6581917147546 | 0.00896 |

- `LL_BFGS - LL_SHIP = -0.017036`, against `tol = 1e-6 * 200 = 2.0e-4`
  (about 85 x tol): **E2 fails**.
- BFGS stopped at rc 0 on a lower point. `analyze_t2.py` also classifies
  it as CONV-LOCAL against the group best, so E1 (category) fails too.
- E3 passed: the three repetitions of each arm are identical.
- E4 passed: both LLs are above LL(true Q) = 2150.0038970763.
- Reported only: Q-agree 0.0478 (relative) and B-agree 1.29e-3. Both
  fail their reporting thresholds.

## n1 = 2: speed (reported per section 8)

`r = median(SHIP CMLMT-call s) / median(BFGS CMLMT-call s)`, using the
redo of each load-outlier cell. The table by configuration is in
`results/analysis.md`.

- The geometric mean of `r` over 72 cells is 1.6434.
- Over the 70 non-outlier cells it is 1.6306.
- The geometric mean of the evaluation ratio is 1.6489.
- The whole-chain geometric mean is 1.6389.

Cells below 1.00:

| cell | `r` | evaluation ratio | iterations SHIP / BFGS | reference probe (s) |
|---|---|---|---|---|
| N2-n12-t500-s7002-Horacle-q1 | 0.7319 | 0.7240 | 8 / 34 | 0.070 |
| N2-n12-t200-s7002-Horacle-q0.1 | 0.8290 | 0.8161 | 8 / 29 | 0.072 |
| N2-n12-t200-s7004-Hstatic-q1 | 0.9065 | 1.0974 | 7 / 19 | 0.073 |
| N2-n12-t200-s7006-Horacle-q0.1 | 0.9623 | 0.9582 | 18 / 38 | 0.074 |

None of these four is a load outlier (baseline 0.0710 s, threshold
0.1065 s), and none overlapped the unrelated load described below. In
three of the four, the evaluation ratio is below 1 as well. So BFGS's
slowdown there is in the number of objective evaluations, not timing
noise (F15).

Also reported:
- All six N2 `s7005` t200 cells hit the 500-iteration cap in both arms
  (CAPPED, rc 2; same category, E1 passes).
- Q-agree and B-agree hold in 72 of 72 N2 cells.
- The 7 N3 cells that ran have a geometric mean `r` of 2.3434. That
  figure is reported only: `n1 = 3` is NOT EQUIVALENT.

## Run record

**Calibration:** 2026-12-25 08:32-08:39 (6.8 min), seeds 7901-7910,
run from `6481fb8`.
- P0 passed. All 10 cells were rc 0/0 and CONV-GLOBAL in both arms,
  with E1-E4 passing.
- No load outliers and no load waits.
- Reference-probe baseline: median 0.0710 s over 10 jobs.
- `results/analysis.md` confirms that every study job used this
  baseline (`load.csv` note `baseline: calibration`).

**Study wall-clock:**
- From the first P0 at 08:40:49 to the halt at 18:28:37.
- The driver ran for 52.1 of the 300 budget minutes (section 7).
- The rest was two pauses for unrelated load (below). Time between
  invocations is not counted.
- P0 passed at each of the three starts and before N3.
- The interim look after N2 (integrity, budget and projection only)
  reported 72/72 cells gated and passing, 2 redos, 0 environmental
  stops, 46.9 min used and a worst-case projection of 184.7 min for
  N3 + ANCHOR3.

**Seeds:** every study seed was admissible. No reserve (7101-7120) was
used.

**Load outliers and redos (section 5 item 4):** two, both in N2, both
redone once as whole new jobs. Both redos had identical endpoints and
were not themselves outliers, so 0 cells are flagged.

| cell | first-attempt probe | `r` first attempt (reported only) | `r` used (redo) |
|---|---|---|---|
| N2-n12-t200-s7001-Horacle-q0.1 | 0.157 s | 1.8492 | 1.8947 |
| N2-n12-t200-s7006-Hstatic-q0.1 | 0.120 s | 2.4154 | 2.4629 |

**Driver starts and pauses:** no environmental stop (section 7) and no
integrity stop occurred.

1. **08:40:49, first launch.** It ran inside a background task capped
   at 2 hours. It was stopped during its first P0, before any job, any
   seed map or any study data. It was relaunched as a detached process
   at 08:41:15 (P0 restarted).
2. **08:42:44, build overlap.** An unrelated pip editable build
   (`sample-reservoir-simulator`: cmake, MSBuild and a `cl.exe`
   compile, about 4.5 cores measured over 5 s) started during N2. It
   overlapped these jobs:
   - `N2-n12-t200-s7001-Horacle-q10`, 08:42:39-08:43:02, `r` 3.1084;
   - `N2-n12-t200-s7001-Horacle-q0.1`, first attempt 08:43:02-08:43:22
     (the 0.157 s load outlier above) and its redo 08:43:22-08:43:42
     (not an outlier), `r` used 1.8947;
   - `N2-n12-t200-s7002-Horacle-q1`, 08:43:42-08:44:02, `r` 1.5661.

   The harness's pre-job `Win32_Processor.LoadPercentage` readings for
   these jobs in `load.csv` were 7.4-15.2% (16.8% at most over the whole
   run), so its 50% load gate did not trip. The external watcher, whose record
   is not in the repository, saw total CPU at about 6-29% over the same
   period. The driver was stopped at
   08:44:09 between jobs: no tgauss process, `job_in_progress` null,
   state and log idle.
3. **13:34:11, resume.** The machine was quiet again, and an unrelated
   simulator profiling run had ended. The driver resumed at the next
   unstarted job with the same command (P0 passed).
4. **14:07:22, second pause.** An external watcher stopped the driver
   between jobs because an unrelated python process (PID 3812) had used
   one core for 30 s. It had exited before it could be identified. It
   overlapped at most `N2-n12-t500-s7001-Horacle-q10` (14:06:47-14:07:21,
   probe 0.083 s, not an outlier, `r` 2.2089). Six parallel simulator
   runs started at 14:07:26, after the stop.
5. **18:12:26, second resume.** The driver resumed after the owner
   confirmed the machine quiet (P0 passed). N2 finished, then N3 ran
   until the gate stop at 18:28:37.

The pauses are not a protocol mechanism. Each one was a driver stop
between jobs, which the harness resumes at the next unstarted job (no
job was in progress and none was rerun). Every finished job's timing
stands as recorded.

## Harness defect: calibration record location (follow-up)

`run_t2.ps1` `Get-CalRecordDir` (line 893) tests `if ($ResultsDir)`.
PowerShell variable names are case-insensitive, so this reads the internal
`$resultsDir` (set at line 141 to `results\calibration_run` in calibration
mode) and always takes the test-run branch. The calibration record was
therefore written to `results/calibration_run/calibration_record/`
instead of `calibration/`.

Study mode is unaffected. `Get-CalRecordDir` is used only in calibration,
and study mode reads the baseline from `calibration/REFERENCE_BASELINE.json`
(line 124). Following the coordinator's decision, the five record files
were copied byte for byte into `calibration/` before the pre-run
manifest. The originals are kept, and no harness file was changed
(commit `6a9efd3`). SHA-256 of the raw bytes was checked before and after
the copy:

| file | SHA-256 (source = copy) |
|---|---|
| REFERENCE_BASELINE.json | `11A5229D89374BD671DAAA1950D8EE4E1543F1484D3581B4841B3895F48D0FEE` |
| calibration_gates.csv | `AE9C2FE2169B672E23B10A291B28356A7D5862B2B7521F56CE4374DA7D587DF9` |
| calibration_load.csv | `1BB7E67277214FD5F79A624D09E6747A6A44D4DF04CD6CEE88CA13A8B17013B7` |
| calibration_runs.csv | `C379DBDA82E0B52F2CC30469602B70D70C216DA3D022EC30C2D2CE68EDFD68FD` |
| calibration_run_log.txt | `286B5F0E8CD707E7BC298B25F7E8A8FE7D196911FB7DDDE24BFDBA23ADCF22B3` |

Follow-up, after this study: fix line 893 so that it tests the
`-ResultsDir` parameter itself (for example, capture it under a distinct
name before line 141). Add a selftest that runs `-Calibration` without
`-ResultsDir`. This is a harness change and needs its own review.

## Files

`results/`: `runs.csv`, `cells.csv`, `gates.csv`, `load.csv`,
`analysis.md`, `run_log.txt`, `run_state.json`, `interim_look.txt`,
`STOP.txt`, `OWNER_DECISION_GATE_STOP.md`, `gen/*.e`, the calibration
working directory `calibration_run/` (not its per-job logs), and
`FINAL_MANIFEST.json` with `.sha256` (written by `results/make_final_manifest.py`).
Per-job logs (`results/logs/`, `results/calibration_run/logs/`) are
gitignored and kept locally (section 10).

`make_freeze_manifest.py --prerun-verify` exits 1 after publication by
construction: section 9's pre-run coverage is every tracked file under
`dev/experiments/tvp_speed_t2/` outside `results/`, and section 8 puts
`RESULTS.md` (and the later results review under `reviews/`) in that
directory, so they show as "covered but not listed". Every file the
pre-run manifest lists still hashes correctly, and the final manifest
pins the post-run state.

The final manifest hashes this file. It verifies
(`results/make_final_manifest.py --verify`, digest
`bc50e68238c0aac44ab0087b477cf287cb6c435c344e8a79b30ee3984135587f`) at
`fb80e50`, the merged run head. This file was edited after the merge
(this paragraph, the one above and the CPU wording under "Driver starts
and pauses", from the results review nits N1 and N3), so on later
commits `--verify` reports `RESULTS.md` as changed; check it out at
`fb80e50` to verify.
