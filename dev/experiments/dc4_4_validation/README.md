# D-C4.4: scenario engine validation run

Stage D-C4.4 of `dev/SCENARIO_ENGINE_DESIGN.md` (section 11). Owner
decision O10 (2026-12-26) moved it to before the 0.7.0 release step. This
record covers the full scenario suite with its 15 guard scripts, the
references R1 (Python) and R2 (R `survey`), the recovery check K5, and
timing on `H = 10,000`.

Run on 2026-12-27 from branch `ec78/dc4-4-validation`, based on `master`
at `b303a05`. It ran against the source tree only: every test
`#include`s `../src/*.src`. Nothing was installed and no shared package
was touched. No file under `src/` or `tests/` was changed.

Here, "full suite" (design section 11) means the scenario test files of
design 8.1 and the guard scripts of 8.2. Two things are left to
`scripts/run_release_gate.ps1` at the 0.7.0 release step:
`tests/package_public_api.e`, an installed-package gate, and the full
`tests/run_source_tests.ps1`.

## Thresholds: what the design fixes and what it does not

- **Suite, R1, R2 and the guards.** These checks have fixed tolerances in
  the design (section 7). R1 uses `1e-8` relative on point values and
  `1e-6` on SEs. R2 is the same; the guards each expect a specific
  message. They are applied as written, and the result is pass/fail.
- **K5 recovery.** The design (7.1) says the tolerance is "fixed in
  D-C4.3 from the fixture's own parameter SEs". D-C4.3 fixed it at
  **4 seParam**, in the header of `tests/quaids_scenario_recovery_test.e`.
  It is applied exactly, and the result is pass/fail.
- **Timing.** The design sets **no threshold**; it only says "timing on
  `H = 10,000`". The timing below is therefore descriptive. It is not a
  gate, and it supports no performance claim in any public document. No
  threshold was set after seeing the numbers.

## Results

### Suite (6 test files, 15 guards): 21 of 21 jobs pass

| File | Result |
| --- | --- |
| `quaids_scenario_test.e` (K1-K3, I1, I5, I8, R1 household values, T5, T9) | ALL 60 CHECKS PASSED |
| `quaids_incidence_test.e` (R1 groups and SEs, R2, I2, I3, K4, singleton PSU) | ALL 44 CHECKS PASSED |
| `quaids_scenario_approx_test.e` (I4) | ALL 24 CHECKS PASSED |
| `quaids_scenario_workflow_test.e` | ALL 17 CHECKS PASSED |
| `quaids_scenario_recovery_test.e` (K5) | ALL 6 CHECKS PASSED |
| `quaids_scenario_replicate_test.e` (I6, I7, bootstrap) | ALL 20 CHECKS PASSED |
| 15 guard scripts (`scenario_*` x 10, `incidence_*` x 4, `quantile_bad_k`) | 15 of 15 print the expected message |

Each guard's expected message is read from `tests/run_source_tests.ps1`
at run time, not copied. Per-job detail is in `logs/suite_summary.csv`
and in each `logs/<name>.log`.

**Recorded as is: the LA-AIDS check in I7.** The I7 line for LA-AIDS is a
tripwire. It passes because the weighted LA-AIDS fit does **not** equal
the fit on duplicated rows, since `quaidsFit()`'s Stone index uses
unweighted mean shares. This is the known limitation in
`PROJECT_STATUS.md`: replicate-weight LA-AIDS refits are not true
delete-PSU refits. It also affects the LA-AIDS replication timed in T6
below. Nothing new was found here.

### K5 recovery: pass (threshold 4 seParam)

The statistic is the maximum of |estimated − true| / seParam over the 10
weighted deciles and the All row. Seeds are 501 (LA-AIDS) and 502
(QUAIDS); both fits converged.

| Model | Scenario | mean CV | CV loss ratio | All-row mean CV, est / true |
| --- | --- | --- | --- | --- |
| LA-AIDS | S2 | 2.31 | 2.31 | 45.868 / 45.851 |
| LA-AIDS | S3 | 2.32 | 2.32 | 67.906 / 68.014 |
| QUAIDS | S2 | 1.58 | 1.58 | 50.711 / 50.656 |
| QUAIDS | S3 | 1.03 | 1.03 | 83.792 / 83.859 |

### R1 (independent Python reference): pass

- `python -I scenario_reference.py --self-test` prints ALL 34 CHECKS PASSED
  (`logs/r1_selftest.log`).
- Rerunning the reference on the fixture (`logs/r1_reference.log`, about
  6 s) gives three output files whose git blob ids match the committed
  `tests/fixtures/scenario/scenario_reference_*` files exactly
  (`reference_rerun_hashes.txt`). The rerun outputs were then deleted and
  not committed.
- The GAUSS-side comparison passes on all of these:
  - household CV, EV, CV1 and CV2 for AIDS and QUAIDS, scenarios S1-S5,
    at `1e-8` relative;
  - all 2970 group statistics at `1e-8`;
  - all 1100 `se_design` values at `1e-6`.

### R2 (R `survey`): pass

- `generate_r_survey_reference.R` was rerun in a temporary copy of the
  fixture directory, so the committed file was never overwritten
  (`logs/r2_survey.log`, 5500 rows, about 28 s). Its output equals the
  committed `r_survey_reference.csv` blob after CRLF-to-LF normalisation;
  R writes CRLF on Windows (`reference_rerun_hashes.txt`).
- The GAUSS-side comparison passes on all of these:
  - the main design (strata, PSU, FPC counts) at `1e-8` on points and
    `1e-6` on SEs;
  - the design without FPC;
  - a singleton-PSU stratum with `certainty` (R `lonely.psu =
    "certainty"`) and with `centered` (R `"adjust"`);
  - the JKn replicate variance with `b` fixed against `svrepdesign`
    (`mse = TRUE`).

### Timing on H = 10,000 (descriptive, no threshold)

**Sample.** The 2,000-household fixture is stacked five times:

- PSU codes are offset per copy, giving 250 PSUs in 4 strata;
- FPC counts are multiplied by 5 and weights divided by 5;
- log expenditure of copies 2-5 gets a jitter of 0.01·N(0,1), so all
  10,000 `lnx` values are distinct (seed 4401).

For T3-T6, shares are generated from the true parameters with the rule
of `quaidsScenarioFixture()`. The seeds are 4402 for LA-AIDS and 4403
for QUAIDS. Both fits converged with no invalid
households. Script: `timing_h10000.e`.

**Method.**

- Wall clock comes from `hsec` (10 ms resolution).
- Each block gets one untimed warm-up, then 11 repetitions (T6: 5).
- In T1-T4, each repetition is 10 back-to-back calls and reports their
  mean.

The table gives seconds per call: the median, with the interquartile
range and the min-max range.

| Block | LA-AIDS | QUAIDS |
| --- | --- | --- |
| T1 `quaidsHouseholdWelfareFit` (true b, S2; exact CV/EV, CV1, CV2) | 0.050 (0.049-0.053; 0.047-0.058) | 0.060 (0.059-0.063; 0.059-0.066) |
| T2 `quaidsWelfareIncidence` (10 deciles, strata/PSU/FPC `seDesign`) | 0.015 (0.015-0.016; 0.014-0.018) | 0.015 (0.014-0.016; 0.014-0.017) |
| T3 `quaidsFit` (IV, survey weights) | 0.002 (0.002-0.003; 0.002-0.003) | 0.009 (0.009-0.009; 0.009-0.010) |
| T4 `quaidsWelfareIncidenceFit` (welfare + `seParam` + `seDesign`, S2) | 0.123 (0.121-0.126; 0.119-0.129) | 0.140 (0.138-0.143; 0.135-0.159) |
| T5 `quaidsScenarioWorkflowFit` end to end (S3) | 0.199 (0.189-0.204; 0.183-0.208) | 0.217 (0.210-0.222; 0.200-0.231) |
| T6 `quaidsScenarioReplicateFit`, JKn refit over all 250 PSUs (S2) | 1.12 (1.12-1.13; 1.10-1.14) | not run |

Raw per-repetition lines are in `logs/timing_raw.log`, and the summary
in `timing_summary.csv` (quartiles use linear interpolation, type 7). The
whole timing job took 63 s.

T6 was run for LA-AIDS only, because each QUAIDS replicate is an
iterated fit. The LA-AIDS replicate refits carry the Stone-index
limitation described above.

**Load check** (`logs/timing_load.txt`):

| | Before | After |
| --- | --- | --- |
| Time | 14:23:38 | 14:24:52 |
| CPU load (5 samples, 1 s apart) | 6, 11, 1, 12, 1 % | 6, 6, 4, 5, 8 % |
| Free memory | 3720 of 15720 MB | 3845 of 15720 MB |

- The run waited until no GAUSS, compiler (cl, MSBuild), R or Python
  process was running for 3 consecutive minutes. The only exception
  allowed was the owner's idle reservoir-simulator server
  (`rsim serve`, two python processes), which ran before and after.
- An active owner simulator run (`spe9.py`) and MSBuild nodes seen
  earlier had finished before the timing started.
- The wrapper's version capture wrote a blank line in this run (the
  first line of `tgauss -v` is empty; fixed in `run_timing.ps1` after the
  run). The version is in the job banner in
  `logs/timing_raw.stderr.log`: GAUSS 26.1.4 (Aug 17 2026, 5565) 64-bit.
  After the review, that banner text was written into the `GAUSS:` line
  of `logs/timing_load.txt`, marked as filled in afterwards.

## Environment

- Windows 11 Home 10.0.26300
- AMD Ryzen 5 5625U, 6 cores / 12 logical, 15.7 GB RAM
- GAUSS 26.1.4 (`C:\gauss26\tgauss.exe`)
- Python 3.12.0 with numpy 2.5.1 and scipy 1.18.0
- R 4.5.0 with `survey` 4.5

## Commands (repository root)

```powershell
# Suite: 6 test files + 15 guards -> logs/
powershell -ExecutionPolicy Bypass -File dev\experiments\dc4_4_validation\run_suite.ps1

# R1 self-test and rerun (rerun output to a scratch directory, then compare blobs)
cd tests\fixtures\scenario; python -I scenario_reference.py --self-test; cd ..\..\..
python -I tests\fixtures\scenario\scenario_reference.py --fixture-dir tests\fixtures\scenario --out <scratch>
git hash-object --no-filters <scratch>\scenario_reference_households.csv   # vs git rev-parse HEAD:tests/fixtures/scenario/...

# R2 rerun, from a temporary copy of the tree holding tests\fixtures\scenario\*.csv and the .R script
Rscript tests/fixtures/scenario/generate_r_survey_reference.R

# Timing (refuses to start on a busy machine unless -Force)
powershell -ExecutionPolicy Bypass -File dev\experiments\dc4_4_validation\run_timing.ps1
```

## Files

- `run_suite.ps1`, `run_timing.ps1`, `timing_h10000.e`: the drivers.
- `logs/`: the raw logs for every job.
  - Per test or guard: `<name>.log` (stdout) and `<name>.stderr.log`.
  - `suite_summary.csv` and `suite_console.txt`.
  - `r1_selftest.log`, `r1_reference.log`, `r2_survey.log`.
  - `timing_raw.log`, `timing_raw.stderr.log`, `timing_load.txt`.
- `reference_rerun_hashes.txt`: the R1/R2 rerun comparison. Its columns
  are git blob ids: the rerun files are hashed with
  `git hash-object --no-filters`, and the R2 rerun is hashed both raw and
  after CRLF-to-LF.
- `timing_summary.csv`: the timing summary.

## Independent review

The independent review is in `REVIEW_PR43.md` (verdict MERGE AFTER
FIXES).

| Finding | Response |
| --- | --- |
| B1 | Fixed: every `logs/*.log` is committed (force-added past `.gitignore`'s `*.log`, as `pr202_stability_d5` did). The blank `GAUSS:` line in `logs/timing_load.txt` is filled from the job banner. |
| N1 | Fixed: the suite scope is stated above. |
| N2 | Fixed (docs only, no `src/` change): a caveat in `docs/command-reference/quaidsReplicateWeightFit.md` and in the replicate-weight section of `docs/METHODOLOGY_NOTES.md`, worded as in `PROJECT_STATUS.md`. No size figure is quoted, because the 4.4e-5 in the I7 log measures weighted vs duplicated rows, not a delete-PSU replicate. |
| N3 | Fixed: timing seeds added. |
| N4 | Fixed: renamed to `reference_rerun_hashes.txt`; its comment line is explained above. |
| N5 | Fixed: blank line before the CHANGELOG heading. |
