# Independent harness review: TVP speed stage T2 (protocol section 9 step 3)

- **Reviewed:** draft PR #35, branch `ec78/tvp-speed-t2-harness`, head
  `4f5def4e35e05641ed5af18ee293c958e06a8e85` (one commit on master
  `7eb63a9`).
- **Against:** `dev/TVP_SPEED_PROTOCOL.md` FROZEN v0.2 and
  `dev/TVP_SPEED_DESIGN.md` (freeze merge `3631dd6`; freeze manifest
  `dev/experiments/tvp_speed_t2/FREEZE_MANIFEST.json`, sidecar digest
  `066fabf5d4b92d579e48bca1e9860ef5108fe297a3b5b25a00b9b4c62b479aeb`).
- **Reviewer:** an independent Claude session (Orca worker, task
  `task_e102c86d0f4e`). It had no authoring role in T1 or T2. It read the
  code only: nothing was pushed, commented or committed.
- **Date:** 2026-12-24.

## Verdict: CHANGES REQUESTED

The harness matches the frozen protocol closely, and most of it is
correct. It has one **blocking** gap: a started job that is interrupted
(driver killed, crash, reboot) is silently rerun, and the rerun's timing
enters `r`. That breaks section 7's integrity rule and gives result-
dependent freedom over timing. Two further items must be fixed before
calibration. Because any harness change after an approved commit needs a
new approved commit (S2; `--prerun-write` refuses otherwise), all the
fixes below should go into one revision, which then gets a short
re-check. This record therefore has **no** approved-commit line.

## What was checked and reproduced

| check | result |
|---|---|
| Changed files: `git diff --name-only 7eb63a9 4f5def4` | Only new files under `dev/experiments/tvp_speed_t2/` (README, harness, `selftest/`, tests), plus `CHANGELOG.md` and `PROJECT_STATUS.md`. No `src/` file and no freeze-covered file changed. `src/quaidsscenario.src` differs from `3631dd6`, but that is master's PR #24, it is not in this PR, and it is not freeze-covered. |
| `python -B make_freeze_manifest.py --verify` at `4f5def4` | `MANIFEST OK`, exit 0; sidecar `066fabf5...479aeb` |
| `python -B -I test_analyze_t2.py` | `Ran 26 tests ... OK` |
| `selftest\test_run_t2.ps1` (fake tgauss, no GAUSS) | `ALL 60 CHECKS PASSED`, exit 0. The tree was still clean afterwards (`git status --porcelain --untracked-files=all --ignored` empty). |
| `run_t2.ps1 -DryRun` | N2 72, N3 36, ANCHOR3 3, N4 12, ANCHOR4 3 cells. Worst-case N2+N3+ANCHOR3 is 265.1 min. N4 rule: 94.7 min (job 473.4 s), ANCHOR4 28.1 min (largest job 636.6 s). The Phase C `n1 = 4` anchor walls in `summary.csv` (212.2, 195.59, 153.35) equal the frozen constants. |
| `t2_equiv.e` on non-study seed 1001 | **Not run.** Available RAM on this machine was 30-145 MB, committed memory was about 55-61 GB with heavy paging, and an unrelated process held 20-29 GB, all while the covariance study was running. A GAUSS job would have put that study at risk, so the run was deferred to the re-check. The coordinator was told. |
| Calibration seeds 7901-7910 and study seeds | Never run. No GAUSS process was started by this review. |

## Protocol conformance (confirmed correct)

- **Arms (section 2).** `_t2Ctl` is `_quaidsTVPMLEFit()` (src
  `quaidstvpmle.src` l.203-213) line for line, without the input guards.
  Arm 1 sets `ctl.algorithm = 1` and `ctl.switch = 0` immediately after
  `ctl.maxTime`. The only other change is the counting updateproc
  `_s0CountQUpdate`, which calls `_quaidsTVPQUpdate` unchanged. `_t2Chain`
  matches `quaidsTVPFit()`'s chain (`quaidstvpfit.src` l.216-250) and
  `conv_chain.inc`. `t2_equiv.e` compares `Qfit`, `bFinal` and
  `mleRetcode` with public `quaidsTVPFit()`, and iterations,
  `final_params` and retcode with a direct `_quaidsTVPMLEFit()` call. It
  does this with exact equality, on the Stage 6 fixture (n1 2, tobs 120,
  seed 7, the state0, Q and H of `quaidstvpfit_test.e`) and on
  calibration cell 7901.
- **Fixtures, starts, caps and grid (section 3).** `QSCALE` 0.01;
  `_convState0`, `_convTrueQ`, `_convTrueH` and `_convStaticH` reused;
  qmult 1, 10 and 0.1 of `0.1*mean(diag(H))`; DGP caps 500 iterations
  and 600 minutes. The anchor is `quaidsExampleData(500, 204)`, the first
  n1+1 goods renormalised, with homogSse static H, identical to Phase C's
  `conv_fit.template.e` mode 2. Anchor caps are 2000 and 500. Seeds,
  configurations and cell counts match the table.
- **Admissibility.** The rule is every share in (0,1). The reserves
  7101-7120 are used per (n1, tobs) in order, skipping inadmissible ones,
  and exhausted reserves cause a gate stop. The job rechecks
  admissibility.
- **Stage order and N4 (section 3, R2, S4).** The order is N2, N3,
  ANCHOR3, then the decision, then N4 and ANCHOR4 only if included.
  ANCHOR4 runs if and only if N4 runs. The decision rule:
  - one `Get-FreeGB` reading, required to be at least 4 GB;
  - `1.5 x 52.6 x 2 x 3 x 12` and `1.5 x 561.14 x 2` against the
    remaining budget;
  - every job at most half its timeout.

  The decision is logged to `load.csv` (event `n4_decision`), to
  `run_log.txt` and to the state, is never re-evaluated, and survives
  `-IntegrityRerun`.
- **Timing (section 5).** Each job runs the reference probe (50
  `_s0Eval` calls on the Stage 6 fixture), then one untimed warm-up
  evaluation per arm. The fit order is `0|1|1|0|0|1` with reps
  `1|1|2|2|3|3` (SHIP BFGS | BFGS SHIP | SHIP BFGS); anchors run SHIP
  then BFGS. Each fit records rc, iterations, updateproc count, CMLMT
  seconds, MLE seconds, whole-chain seconds, Fct, `_convLL` at Qfit, max
  |gradient| and sum(Qfit). Repetition 1's Qfit and vec(bFinal) are
  printed one element per line at 17 significant digits.
- **Harness choice 1, the timed quantity.** The harness uses
  `60 x ElapsedTime`, which is acceptable. In the installed (hashed)
  `cmlmt.src`, `t0 = hsec` is set at l.775, after argument checking. The
  only objective evaluations before that point are the `gradcheck`
  branch, which is off by default. `elapsedTime` is set at l.1544, after
  the final gradient and Hessian. Only the covariance algebra (matrix
  operations, no objective calls) and the argument checks fall outside
  it. The arm-constant part this leaves out is negligible, so it does
  not bias `r` towards either arm. It is CMLMT-call wall time from
  `hsec` at 0.01 s resolution, as section 5 requires.
- **Load controls.** The driver checks for any `tgauss.exe`, and for a
  `gauss.exe` using more than 0.3 s CPU in 3 s. It takes a 5 x 1 s mean
  of `LoadPercentage` (condition above 50%) and free memory (condition
  below 1 GB). It waits 60 s at a time up to 600 s, then makes an
  environmental stop (exit 3). Waits are excluded from the budget. It
  runs one GAUSS process at a time under `tests/gauss26_cfg_override`.
- **Outliers.** The baseline is the calibration median from
  `calibration/REFERENCE_BASELINE.json`, or else the minimum of the
  stage's first three jobs. An outlier is a reference time above 1.5x
  the baseline. It is redone once as a whole job, the endpoints must be
  identical (else an integrity stop), and the redo's timing is used. A
  redo that is itself an outlier is flagged.
- **Gates (section 6).** The group key is (stage, n1, tobs, seed_used,
  H). Best-found LL is the maximum over the six repetition-1 fits, and
  for anchors at least Phase C's recorded LLs (constants match). The
  categories are identical to Phase C `analyze_conv.ps1` l.42-55.
  - E1: rc and category equal.
  - E2: `|dLL| <= 1e-6*tobs`, two-sided.
  - E3: exact Qfit, bFinal, rc and iterations within each arm.
  - E4: no BFGS fit with rc 0 below LL(true) - tol, except where SHIP is
    CONV-FAILC3, where E1 governs.
  - EA: all three BFGS anchor fits rc 0 and CONV-GLOBAL.
  - Q-agree (1e-3) and B-agree (1e-5) are reported only.
- **Stops (section 7).**
  - Timeouts: 900, 1800, 1800, 5400 and 2700 s.
  - Gate stops: P0, E1-E4, EA, timeout and exhausted reserves.
  - Integrity stops: GAUSS error or no `T2_DONE`.
  - Budget: 300 min from the first P0, with a projected per-job check
    (choice 2 is S0's worst case).
  - At most one `-IntegrityRerun`; the second integrity failure stops
    the study.
  - Interim look after N2, with no timing in it.
- **`analyze_t2.py` (sections 5 and 8).**
  - Ratios: `r = median(SHIP cmlmt_s) / median(BFGS cmlmt_s)`, taken
    from the highest run index per stage and the highest attempt per
    cell.
  - Outcome: MATERIAL GAIN when the geometric mean of the DGP-cell `r`
    is at least 1.50 and the minimum is at least 1.00, otherwise GAIN
    BELOW THRESHOLD.
  - NOT EQUIVALENT on any failed cell gate or EA.
  - INCOMPLETE when expected cells (72, 36 + 3, 12 + 3) or EA are
    missing.
  - EXCLUDED only from a logged N4 decision.
  - While an environmental stop is pending it reads only the state file
    (exit 4), unless route (a) (a logged failed resume at least 14 days
    on) or route (b) applies.
  - Every gate is recomputed independently and compared with
    `gates.csv` (exit 5 on mismatch).
  - The evaluation ratio, whole-chain ratio, anchor ratios and
    non-outlier geometric mean are reported.
- **Pre-run path (frozen `make_freeze_manifest.py`).** It fails closed.
  - `--prerun-write` requires `verify_freeze` and no stray
    untracked or ignored file under the T2 directory outside `results/`.
  - It requires exactly one `^Approved commit:\s*<40 lowercase hex>$`
    line in `reviews/INDEPENDENT_HARNESS_REVIEW_T2.md`, naming an
    existing commit that is an ancestor of HEAD.
  - It requires no change under the T2 directory between that commit and
    HEAD except `calibration/` and the record.
  - Every covered file must be tracked and unmodified, and the manifest
    is written once.
  - `--prerun-verify` re-runs `--verify`, the sidecar, the
    freeze-digest match, the exact covered list and hashes, and the stray
    check. A missing manifest is a failure.
  - The driver's clean-tree rule uses the protocol's exact `git status`
    command with `results/` allowed. HEAD must descend from the last
    commit that touched `PRERUN_MANIFEST.json` and equal the run commit
    recorded at the first P0.
  - All harness Python runs with `-B -I`. `*.log` is ignored by the root
    `.gitignore`, so per-job logs (under `results/`) stay local.

## Findings

### Blocking

**B1. An interrupted started job is rerun silently, and the rerun's
timing enters `r`.** (`run_t2.ps1` `Invoke-Cell` l.711-720,
`Invoke-OutlierCheck` l.634-640; README "Interrupted jobs".)

If the driver finds `job_in_progress` at start-up, it reruns that job
as attempt + 1 (kind `resume`). It only checks the endpoints against the
partial log. The rerun's `cmlmt_s` then becomes the cell's timing,
because `analyze_t2.py` takes the highest attempt.

In this harness an environmental stop can only happen *before* a job:
`Wait-Load` runs before `job_in_progress` is set. So this path is never
the section 7 environmental-stop resume. It is reached only when a
started job dies: the driver is killed, it crashes, or the machine
reboots. Section 7 treats a crash as an integrity event: "the affected
stage is rerun in full", and it counts toward the two-failure limit.

It is also result-dependent freedom. The per-job log receives tgauss
stdout live, and `T2_RUN_A` lines carry each fit's `cmlmt_s` as the job
runs. Someone watching that log can kill a job whose SHIP or BFGS timing
looks unfavourable and rerun the driver to draw new timing. Nothing
counts or flags this.

**Fix:** at start-up, if `job_in_progress` is set (this includes an
interrupted redo), call `Stop-Study ... "integrity"` with the job id and
attempt. Recovery is then only through `-IntegrityRerun <stage> -Reason`,
which reruns the stage in full and counts toward the limit. Add the
matching self-test (the existing `kill_driver` scenario should now end in
an integrity stop). Update the README. An interruption *between* jobs
(no job in progress) can keep resuming as now: it cannot re-draw a
timing. If the owner wants external interruptions such as power loss
treated as resumable, that is a protocol question, not a harness choice.

### Before calibration

**C1. Calibration does not enforce the approved harness.**
(`run_t2.ps1` l.42 says "Requires the approved harness commit"; nothing
implements it.)

Calibration P0 checks only `--verify`, the clean tree and a stable HEAD.
`make_freeze_manifest.py` exempts `calibration/` from its
changed-since-approved check. So a `REFERENCE_BASELINE.json` made by an
unreviewed harness would pass `--prerun-write`, even though section 9
step 4 requires calibration "on the reviewed harness".

**Fix:** in `-Calibration` study use (no `-ResultsDir`), refuse unless
all of these hold:
- `reviews/INDEPENDENT_HARNESS_REVIEW_T2.md` is committed with exactly
  one `Approved commit` line;
- that commit is an ancestor of HEAD;
- `git diff --name-only <approved> HEAD -- dev/experiments/tvp_speed_t2`
  lists nothing except that record (and nothing under `calibration/`).

Record the approved SHA in `REFERENCE_BASELINE.json` next to
`harness_head`.

**C2. `analyze_t2.py` runs, and prints ratios, at any point mid-study.**

Only a pending environmental stop makes it refuse. Run during the study
(for example after N2, while the driver is idle or between invocations),
it writes every `r` and the geometric means to `analysis.md`. That
defeats section 7's "the driver prints no speed ratio until the analysis
step". It also silently removes route (b) (S3: nobody may have read
timing since N2 began).

**Fix:** in study mode, refuse (non-zero exit, nothing read but the
state) unless the state is finished or halted. Finished means every
stage in the order is done, or N4 is EXCLUDED and ANCHOR3 is done.
Halted means `stopped`. A route (a) or (b) declaration should also
allow it. Smoke mode and `--results` test runs can stay unrestricted.

### Nits

1. **Budget accounting.** `Wait-Load` subtracts the whole load *check*
   (about 8 s per job: a 3 s gauss.exe window plus the 5 s CPU mean)
   from the budget, not only the waits. Over about 130 jobs this leaves
   roughly 15-20 minutes uncounted. Section 7 excludes "time spent
   waiting under item 2". Count the checks, or state the reading in the
   README.
2. **N4 decision after a crash.** If the driver dies after ANCHOR3's
   last job but before `stages_done` is saved, the next invocation runs
   the whole ANCHOR3 P0 (three GAUSS jobs and load waits, possibly an
   environmental stop) before closing gates, EA and the decision. The
   README says the decision is the "first action". Either skip P0 when
   no ANCHOR3 job remains, or correct the README.
3. **First-attempt timing of redone cells.** Section 5 item 4 says it is
   "reported only". It exists in `runs.csv`, but `analysis.md` and
   `cells.csv` do not report it. Add a column with the first attempt's
   `r` for redone cells.
4. **"Load-outlier cells are flagged" (section 8).** `flagged` is set
   only when the redo is also an outlier (the section 5 reading).
   `outlier_first` and `redone` are in `cells.csv`, which is enough, but
   say which reading `flagged` uses.
5. **Route (b).** `analyze_t2.py` accepts `OWNER_NO_RESUME.md` by
   existence and date only. Also require it to be tracked and committed
   (`git log -- results/OWNER_NO_RESUME.md` non-empty), as section 7
   requires.
6. **Gate stop on P0 at a later stage.** Such a stop is reported as
   INCOMPLETE for that `n1`. Section 8 could also read it as NOT
   EQUIVALENT ("any gate of that n1 fails"). Neither ships, but state
   the choice in the README list (next to choice 6).
7. **`r` of `None`.** If a BFGS median `cmlmt_s` were 0, `r` is `None`
   and `gmean` would raise. That is practically impossible at these
   sizes, but fail with a clear message instead.
8. **`Test-EndpointsMatch` on a partial log.** It drops the last parsed
   part even when that part is complete (for example, when the cut falls
   inside the `T2_DQ_REL` line or a Qfit block). This is only lenient,
   and it becomes moot with B1's fix.
9. **Wall times in `run_log.txt`.** It prints each job's total wall
   time (`wall X s`). That is not a ratio, but it is timing in the file
   the interim look is based on. Consider dropping it from `run_log.txt`
   (it is in the job log trailer and `runs.csv`).
10. **Renamed entries in `Test-CleanTree`.** It takes `Substring(3)` of
    a porcelain line, so for a renamed entry (`R  a -> b`) it tests
    `a -> b` against the prefix. A staged rename out of `results/` would
    pass. Very unlikely; use `--porcelain -z` or check both paths.

## What the re-check needs

- B1, C1 and C2 fixed, with self-test or unit-test coverage.
- The nits fixed or answered in the README.
- `--verify` MANIFEST OK at the new head.
- The 26 or more unit tests and the self-test passing.
- `t2_equiv.e` run once on seed 1001 (a copy with `equivCalSeed = 1001`)
  when the machine has memory to spare.

The re-check record will then carry the approved-commit line.

---

# Re-check 1: head `0422db202ffebf43af73737fe2b050a7b6345833`

- **Reviewed:** PR #35 at `0422db2`, one commit on `4f5def4` ("T2 harness
  revision for the independent harness review (B1, C1, C2, nits 1-10)").
- **Reviewer, date:** the same independent session (task
  `task_d62d560605cc`), read-only, 2026-12-24.

## Verdict: CHANGES REQUESTED (small)

B1, C1 and C2 and nits 1-10 are addressed, and each has a test that fails
on `4f5def4`. But the B1 fix makes an integrity stop something anyone can
cause by killing the driver, and two existing behaviours then combine
into new result-dependent freedom (R1 below). R2 is a fail-open in the
C2 guard. Both are a few lines each. This record still has **no**
approved-commit line.

## What was checked and reproduced

| check | result |
|---|---|
| Scope: `git diff --stat 4f5def4 0422db2` | Changes only README, `analyze_t2.py`, `run_t2.ps1`, the selftest files, `test_analyze_t2.py`, `CHANGELOG.md` and `PROJECT_STATUS.md`. No `src/`, no freeze-covered file, no GAUSS file (`t2_*.e`, `.inc`, `t2_lib.src` unchanged). |
| `make_freeze_manifest.py --verify` at `0422db2` | `MANIFEST OK` |
| `test_analyze_t2.py` at `0422db2` | `Ran 33 tests ... OK` |
| `selftest\test_run_t2.ps1` at `0422db2` | `ALL 72 CHECKS PASSED`, and the tree was clean afterwards |
| The new tests against the **old** `run_t2.ps1` and `analyze_t2.py` (`4f5def4` versions checked out over `0422db2` in a scratch worktree) | Unit tests: 4 FAIL and 3 ERROR, all of them new tests (C2 refusals x3, route (b) committed x2, first-attempt `r`, zero median). Self-test: `16 CHECKS FAILED`, all of them new checks (nit 9; B1 s5 x6, s5b x3, s5c; nit 2 s7; C1 s12 and s12b; nit 10 s13; nit 1 s14). Every new check fails on the old code. |
| `-z` clean-tree parsing on real `git` output (scratch repo, Windows PowerShell 5.1) | It yields a rename with both paths (`R  b c.txt` then `a.txt`, unquoted with a space), `??` and `!!` entries. The parser handles all of them, so s13's synthetic input matches what real `git` produces. |
| `t2_equiv.e` on seed 1001 | PASS (see the end of this section) |

## Closure of the first review's findings

- **B1: closed.** `Assert-NoInterruptedJob` runs at start-up, after the
  `-IntegrityRerun` handling and the stopped check, and also in
  `Invoke-Cell`. It turns any `job_in_progress`, including an interrupted
  redo, into an `integrity` stop with a `load.csv` row
  `interrupted_job`. No row of the interrupted attempt enters
  `runs.csv`. `Test-EndpointsMatch` now compares only two finished
  attempts, in order, and with the same count.
  - Recovery is only `-IntegrityRerun`, which raises the run index, reruns
    the stage in full and counts one failure.
  - A second interruption gives `integrity-limit`, as the s5b test shows.
    This matches section 7.
  - An interruption between jobs still resumes, which cannot re-draw a
    timing. See R1 for what the new stop enables.
- **C1: closed.** `Get-ApprovedHarness` runs in every calibration
  invocation, before P0 or any job. It requires:
  - the review record tracked and unmodified, with exactly one
    `Approved commit` line;
  - that commit existing and an ancestor of HEAD;
  - no change under the T2 directory since it, except the record and
    `calibration/`.

  The SHA goes into the state and `REFERENCE_BASELINE.json`. It throws
  otherwise, and the s12b test confirms the refusal comes before any
  job.
- **C2: closed for normal use.** In study mode, while running, the
  script reads only the state, writes a refusal and exits 6. That
  includes after N2, and when N4 was included but has not run. But see
  R1 (halted counts as finished even when the stop is recoverable) and
  R2 (`--smoke` bypass).
- **Nits 1-10: closed.**
  1. The budget counts the checks and excludes only waits (s14).
  2. A stage with no GAUSS job left is closed without P0
     (`Test-StageNeedsGauss`, s7).
  3. `r_first_attempt` is reported.
  4. The `flagged` reading is documented.
  5. Route (b) needs a committed `OWNER_NO_RESUME.md`.
  6. The P0-stop reading is documented.
  7. A zero median exits 7.
  8. Moot after B1.
  9. No wall times in `run_log.txt`.
  10. The clean-tree check reads `-z` output.

## Findings

### Blocking

**R1. An integrity stop can now be caused at will, and the analysis runs
on it before the operator chooses which stage(s) to rerun.**

1. Killing the driver during any job now gives an `integrity` stop
   (B1's fix).
2. `analyze_t2.py` `study_state()` returns `halted`, and so allows the
   full analysis, for *any* `stopped` state. That includes
   `stop_kind == "integrity"`, which is not terminal: the protocol
   requires the integrity rerun.
3. `-IntegrityRerun <stage>` (`run_t2.ps1` l.942-953) accepts any stage
   in `STAGE_ORDER`. It reruns that stage and everything after it under
   a new run index, and the analysis uses each stage's highest run index.

**Scenario:** during N3, kill the driver, then run the driver once
(integrity stop), then run `analyze_t2.py`. That prints N2's per-cell
`r`, the geometric mean and the outcome. Then choose
`-IntegrityRerun N2` (all 72 N2 timings re-drawn) if N2 looks
unfavourable, or `-IntegrityRerun N3` if not.

That is one result-informed re-draw of a whole stage's timing. Section 7
says "the affected stage is rerun in full", not a stage the operator
chooses. Before B1 this path needed a real GAUSS error. Now it needs
only a keystroke. It also defeats the purpose of C2 and of route (b)'s
S3 condition.

**Fix (both parts):**
- (a) In `analyze_t2.py`, treat `stop_kind == "integrity"` as `running`
  (refuse, exit 6). Only `gate`, `budget` and `integrity-limit` are
  terminal. Add a unit test.
- (b) Record the affected stage in the state when stopping. For a
  `job_in_progress` stop, use the job's stage. For the other integrity
  stops, use the stage being run. `-IntegrityRerun` must name exactly
  that stage (or take no stage argument and use it). Add a self-test
  case in which a different stage is refused.

### Before the study (same revision)

**R2. `--smoke` bypasses the C2 guard on a study results directory.**
`analyse()` applies the running-study refusal only
`if not smoke and ...`. So `python -B -I analyze_t2.py --smoke` against
`results/` (state `mode == "study"`) reads `runs.csv` and writes every
`r` to `analysis.md`. `test_smoke_is_unrestricted` asserts exactly this
on a `mode: study` state.

**Fix:** decide the restriction from the state's `mode` and ignore the
flag. Refuse `--smoke` when the state says `study`, or apply the guard
whenever `state.mode == "study"`. Change the test so that `--smoke` on a
study state is refused.

### Nits

1. **Comment and code disagree in `Get-ApprovedHarness`.** The comment
   says "except the record itself (not even calibration\)", but the code
   (and the README, and `make_freeze_manifest.py`'s rule) allow
   `calibration/*`. Fix the comment.
2. **A stale baseline survives a re-calibration.** If
   `calibration/REFERENCE_BASELINE.json` already exists (for example
   from a calibration on an earlier approved commit),
   `Invoke-CalibrationRun` logs "not overwritten" and keeps the old
   baseline, after running all ten jobs. In study-directory calibration,
   refuse at start-up if the file exists, or check that its
   `approved_commit` equals the current one.
3. **An interrupted calibration job leaves no recovery.** It now gives an
   integrity stop, and `-IntegrityRerun` cannot name `CAL`. Recovery is
   deleting `results/calibration_run`, which is fine for non-evidence
   calibration, but say so in the README.

## t2_equiv on seed 1001

**Reproduced: PASS.** `t2_equiv.e` at `0422db2` was run as a copy with only
`equivCalSeed = 7901;` replaced by `equivCalSeed = 1001;`. It ran from the
T2 directory under `tests/gauss26_cfg_override`, as one tgauss process at
BelowNormal priority, and took 19 s. Memory had recovered to 2.6 GB
available by then. Results:

- **Fixture (seed 7):** the differences in `QFIT`, `BFINAL` and
  `DIRECT_QFIT` are all exactly 0; RC is 0/0/0; ITERS is 10/10.
- **Calibration-cell stand-in (seed 1001, t200 oracle, qscale 0.01):**
  all three differences are exactly 0; RC is 0/0/0; ITERS is 20/20.
- `T2_EQ_PASS 1`, `T2_EQ_DONE`.
- **Independent check:** `T2_EQ_CAL_LL = 1.5047988480357571e+03` equals
  Phase C's recorded `llfit` for `A-n12-t200-s1001-Horacle-q1-r1`
  (`tvp_conv_study/results/summary.csv`) to all printed digits.
- **BFGS on the fixture (reported only):** rc 0 in 30 iterations; 534
  (SHIP) against 575 (BFGS) objective calls; dLL 1.0e-11; max |dQ|
  1.6e-10.

The timings are not evidence. No calibration seed (7901-7910) or study
seed was run.

## What the next re-check needs

- R1 (a) and (b) and R2, with tests that fail on `0422db2`.
- The nits fixed or answered.
- `--verify` MANIFEST OK.
- The full unit suite and the self-test.
- `t2_equiv.e` need not be rerun unless the GAUSS files change.

---

# Re-check 2: head `5f5488f436c82271b5a30a0980749c9fb3306988`

- **Reviewed:** PR #35 at `5f5488f`, one commit on `0422db2` ("T2 harness
  revision for re-check 1 of the harness review (R1, R2, nits)").
- **Reviewer, date:** the same independent session (task
  `task_ad5fa016c0f7`), read-only, 2026-12-24.

## Verdict: APPROVE

R1, R2 and the three nits of re-check 1 are closed, and each has a test
that fails on `0422db2`. No stage's timing can be re-drawn after its
ratios have been seen. No finding is open. The commit approved below is
`5f5488f`.

## What was checked and reproduced

| check | result |
|---|---|
| Scope: `git diff --name-only 0422db2 5f5488f` | Changes only `CHANGELOG.md`, `PROJECT_STATUS.md`, and in the T2 directory the README, `analyze_t2.py`, `run_t2.ps1`, `selftest/test_run_t2.ps1` and `test_analyze_t2.py`. No `src/`, no freeze-covered file, no GAUSS file (`t2_*.e`, `.inc`, `t2_lib.src` unchanged since `4f5def4`, so the re-check 1 `t2_equiv.e` PASS on seed 1001 still covers this commit's GAUSS code). |
| `make_freeze_manifest.py --verify` at `5f5488f` | `MANIFEST OK`; sidecar `066fabf5...79aeb` |
| `test_analyze_t2.py` at `5f5488f` | `Ran 37 tests ... OK` |
| `selftest\test_run_t2.ps1` at `5f5488f` | `ALL 79 CHECKS PASSED`, and the tree was clean afterwards |
| The new tests against the `0422db2` `run_t2.ps1` and `analyze_t2.py` (scratch worktree) | Unit tests: `FAILED (failures=3)`, exactly the new `test_integrity_stop_refuses`, `test_smoke_flag_on_study_state_refused` and `test_smoke_flag_on_finished_study_refused`. Self-test: `7 CHECKS FAILED`, exactly the new s5d x3 (R1), s12c (nit 2) and s12d x3 (nit 3). Nit 1 is a comment fix, so it has no test. |
| GAUSS | None run (no GAUSS file changed). No calibration seed or study seed was run. |

## Closure

- **R1: closed.**
  - **Analysis refuses on an integrity stop.** `analyze_t2.py`
    `study_state()` treats `stop_kind == "integrity"` as `running`. It
    exits 6 and reads only `run_state.json`. Only `gate`, `budget` and
    `integrity-limit` (all terminal) count as halted, which is what
    allows the analysis.
  - **The affected stage is recorded.** `Stop-Study` records
    `integrity_stage` from the reason's `[<stage>]` prefix. All six
    integrity-stop call sites begin with it:
    - the admissibility screen, `[$stg]`;
    - an interrupted job, the job's own stage;
    - a GAUSS error, a wrong fit count, an in-job inadmissible dataset,
      and a redo endpoint mismatch, all `[$job.stage]`.
  - **`-IntegrityRerun` must name that stage.** It refuses with no
    change to the state if no stage was recorded or if the stage differs
    (s5d: `N2` after an N3 stop is refused with run index 1 and no
    failure counted; `N3` is then accepted and N2 gets no run-index-2
    rows).
  - **The scenario is closed.** Combined with B1 (an interrupted job
    gives an integrity stop) and the gate and budget stops being final,
    the re-check 1 scenario (kill, analyse, pick the stage to re-draw)
    can no longer happen.
  - **Accepted residual.** Killing the driver can still force *one*
    full rerun of the stage currently running. That is section 7's own
    integrity rule, capped at one by `integrity-limit`, logged in
    `load.csv` (`interrupted_job`), the state and `STOP_integrity_*.txt`.
    The only timing it could be informed by is raw per-fit seconds in
    the live job log or `runs.csv`, which section 7's interim-look rule
    and S3 already forbid reading. No harness can enforce that.
- **R2: closed.** The restriction now follows the state's `mode` (a
  `study` state, or one with no mode, is restricted). `--smoke` on such a
  state is refused (exit 6, nothing read), whether the study is running
  or finished. Smoke-mode states are unrestricted.
- **Nit 1: closed.** The `Get-ApprovedHarness` comment now matches the
  code and `make_freeze_manifest.py` (the record and `calibration/` are
  exempt).
- **Nit 2: closed.** `Assert-NoStaleBaseline` refuses calibration
  before any job if `REFERENCE_BASELINE.json` exists (s12c). A baseline
  that appears during the run is also refused rather than kept.
  Recalibrating requires `git rm` of the old record and a commit, so the
  replacement is visible in history.
- **Nit 3: closed.**
  - **How it works.** `-Calibration -IntegrityRerun CAL -Reason`, again
    only after an integrity stop whose recorded stage is `CAL`, moves
    `STOP.txt` to `STOP_integrity_<n>.txt`, raises the run index, keeps
    the earlier rows in `runs.csv`, and records `calibration_restarts`.
    It then reruns all ten jobs (s12d). The baseline uses the new run's
    first attempts only, because `cells` is overwritten per job id and
    `jobs_done` is keyed by run index.
  - **Approval and stale-baseline checks.** `Assert-NoStaleBaseline` and
    `Get-ApprovedHarness` run again after the restart.
  - **No study freedom.** It has no failure limit. That matches section
    9 step 4: calibration is never study evidence, it runs before any
    study seed exists, and it may set the reference-probe baseline. A
    restart can only re-draw the Stage 6 fixture probe median. That
    median sets the load-outlier baseline, but no study result can
    inform it, and every restart is recorded in the committed
    calibration record (`calibration_runs.csv` and `calibration_run_log.txt`
    copies). So it gives no result-dependent freedom over the study.

## Notes for the next steps (not findings)

- **Order.** This record (with the line below) is committed. Then
  `-Calibration` on the approved commit or a descendant that changes
  nothing under the T2 directory except this record. Then commit
  `calibration/`, run `--prerun-write`, commit, and run
  `--prerun-verify`. Any other change under the T2 directory needs a
  new approved commit.
- **Seeds.** `t2_equiv.e` itself uses calibration seed 7901 as P0
  requires. Only the seed-1001 copy was run in this review.

Approved commit: 5f5488f436c82271b5a30a0980749c9fb3306988
