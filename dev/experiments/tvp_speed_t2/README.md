# TVP speed stage T2: harness

Implements the frozen protocol [`dev/TVP_SPEED_PROTOCOL.md`](../../TVP_SPEED_PROTOCOL.md)
(FROZEN v0.2; freeze manifest `FREEZE_MANIFEST.json`, digest `066fabf5...479aeb`).
Dev-only code: nothing here is package source or is loaded by `src/`.

**Status: harness written, not yet independently reviewed, not calibrated.**
No calibration seed (7901-7910) and no study seed (7001-7008, the reserves
7101-7120, the revision blocks) has been simulated, fitted or read. During
development, GAUSS ran only on the Stage 6 fixture (seed 7) and Phase C
seed 1001, and all driver control flow was tested with a fake `tgauss`
(`selftest/`).

## Files

| file | role |
|---|---|
| `t2_lib.src` | `_t2Ctl`/`_t2MLEFit`: one private copy of `_quaidsTVPMLEFit()` with the arm switch (arm 0 SHIP, arm 1 BFGS: `ctl.algorithm = 1`, `ctl.switch = 0` right after `ctl.maxTime`); `_t2Chain` (quaidsTVPFit's chain with timers and the counting updateproc); `_t2Data` (DGP and P6 anchor datasets); `_t2WarmUp`; `_t2RefProbe` (reference probe) |
| `t2_includes.inc` | source chain; reuses `../tvp_conv_study/conv_lib.src` and `../tvp_speed_study/s0_lib.src` (`_s0Zarr`, `_s0Eval`, `_s0CountQUpdate`), both freeze-covered |
| `t2_job.inc` | the body of one job (reference probe, dataset, warm-up, timed fits, endpoint summary) |
| `t2_fit.template.e` | DGP cell job: six timed fits, SHIP BFGS \| BFGS SHIP \| SHIP BFGS |
| `t2_anchor.template.e` | anchor cell job: one fit per arm, SHIP then BFGS |
| `t2_screen.template.e` | share-admissibility screen (Phase C rule) |
| `t2_equiv.e` | P0 equivalence: arm SHIP == `quaidsTVPFit()` (Qfit, bFinal, mleRetcode) and == a direct `_quaidsTVPMLEFit()` (iterations, final_params, retcode), exactly, on the Stage 6 fixture and the calibration cell (seed 7901) |
| `run_t2.ps1` | driver (stage order, P0, load controls, outlier redo, environmental stop/resume, gates, budget, N4 decision); `-DryRun`, `-Smoke`, `-Calibration`, `-IntegrityRerun` |
| `analyze_t2.py` | analysis: recomputes every gate from `runs.csv`, cross-checks the driver's `gates.csv`, computes `r` and the outcome per `n1`; writes `cells.csv` and `analysis.md` |
| `test_analyze_t2.py` | unit tests of `analyze_t2.py` on synthetic results (37 tests) |
| `selftest/` | `fake_tgauss.py`/`.cmd` (synthetic stand-in for tgauss) and `test_run_t2.ps1` (79 control-flow checks of the driver, calibration mode included) |

## Running

```powershell
# from this directory
powershell -ExecutionPolicy Bypass -File run_t2.ps1 -DryRun          # plan and projections, runs nothing
python -B -I test_analyze_t2.py                                       # analysis unit tests
powershell -ExecutionPolicy Bypass -File selftest\test_run_t2.ps1     # driver control flow, no GAUSS (~2 min)
powershell -ExecutionPolicy Bypass -File run_t2.ps1 -Smoke -SmokeStages N2 -ResultsDir $env:TEMP\t2smoke   # real GAUSS, non-study seeds

# protocol section 9 step 4, after the harness review (Approved commit), on a quiet machine:
powershell -ExecutionPolicy Bypass -File run_t2.ps1 -Calibration      # seeds 7901-7910 -> calibration\
# step 5: commit calibration\, then python -B -I make_freeze_manifest.py --prerun-write, commit, --prerun-verify
# the study, from a fresh clean worktree at the pre-run-manifest commit:
powershell -ExecutionPolicy Bypass -File run_t2.ps1                   # rerun the same command to resume
python -B -I analyze_t2.py
```

Driver exit codes: 0 finished (or nothing left), 2 halted (gate, integrity or
budget stop; `results/STOP.txt`), 3 environmental stop (resumption is
mandatory: rerun the same command once the condition clears).

## How the frozen rules are implemented

- **Stage order (section 3):** N2, N3, ANCHOR3; the N4 decision is taken
  inside the ANCHOR3 stage step immediately after its EA gate, with no
  pause. If the driver dies between ANCHOR3's last job and the decision,
  the next invocation closes ANCHOR3 (gates, EA) without rerunning a job
  and takes the decision as its first action. The decision reads free
  memory once (`Get-FreeGB`), logs the reading, both projections (94.7 and
  28.1 min), the remaining budget and the per-job checks (473.4 s vs
  900 s; 636.6 s vs 1350 s) to `load.csv` (event `n4_decision`) and
  `run_log.txt`, stores it in `run_state.json`, and never re-evaluates it
  (also not after `-IntegrityRerun`, S4). The three Phase C `n1 = 4` anchor
  walls are frozen constants checked against `tvp_conv_study/results/summary.csv`
  at start-up.
- **Admissibility:** one screen job per (stage, `n1`, tobs) simulates (no
  fitting) the study seeds and the 20 reserves, as Phase C did; an
  inadmissible study seed takes the next unused admissible reserve in
  order; exhausted reserves halt. The fit job rechecks admissibility.
- **Per job (section 5):** reference probe first (50 plain evaluations on
  the Stage 6 fixture through `_s0Eval`), then the dataset, one untimed
  warm-up evaluation per arm, then the timed fits. Each fit records rc,
  iterations, objective calls (updateproc count, including ssFitTVP's
  final filter pass), CMLMT seconds, MLE-call and whole-chain seconds,
  Fct, LL(Qfit) by `_convLL`, max |gradient| and sum(Qfit).
  Repetition 1's Qfit and vec(bFinal) go to the job log, one element per
  line with 17 significant digits (equal text = equal doubles).
- **Load controls:** before every GAUSS job (P0 tests, screens and fits):
  other `tgauss.exe`/busy `gauss.exe`, 5 x 1 s mean of
  `Win32_Processor.LoadPercentage`, free memory. A condition is waited out
  in 60 s steps; still present after 600 s it is an environmental stop
  (exit 3, `env_stop` in the state, `load.csv` event `env_stop`). Every
  later invocation is a resume attempt; a failed attempt is appended to
  `env_stop.attempts` (this is the evidence for route (a), 14 days).
- **Load outliers:** baseline from `calibration/REFERENCE_BASELINE.json`
  (median over the calibration jobs) if present, else the minimum of the
  stage's first three jobs (evaluated once the third finishes). An outlier
  (> 1.5 x baseline) is redone once as a whole new job (attempt + 1, kind
  `redo`); its endpoints must equal the first attempt's (else an integrity
  stop); the redo's timing is used; a redo that is itself an outlier
  flags the cell. `flagged` uses section 5's reading (the redo is also an
  outlier); `outlier_first` and `redone` are in `cells.csv` as well, and
  `analysis.md` reports the first attempt's `r` of every redone cell
  (`r_first_attempt`, reported only, section 5 item 4).
- **Interrupted jobs (review B1):** the state records the job in
  progress and its log, which receives tgauss's stdout directly. A job
  that was started and did not finish (driver killed, crash, reboot, also
  during a redo) is never rerun silently: the next invocation makes it an
  integrity stop (section 7; `load.csv` event `interrupted_job`), and the
  only way on is `-IntegrityRerun <stage> -Reason <text>`, which reruns
  the whole stage under a new run index (at most once). `<stage>` must be
  the affected stage the stop recorded (`integrity_stage` in the state:
  the interrupted job's stage, or the stage being run); any other stage
  is refused, so nobody can choose which stage's timing to re-draw
  (re-check R1). No timing of the
  interrupted attempt is recorded.
- **Gates (section 6):** E2, E3, E4 (where SHIP is not CONV-FAILC3) and
  the rc half of E1 halt at the job; the category half of E1 waits for the
  dataset group (its three starts, run consecutively), whose best-found LL
  is the maximum over the six repetition-1 fits (anchors: also Phase C's
  recorded best). EA after each anchor stage. `analyze_t2.py` recomputes
  all of it from `runs.csv` and exits 5 on any disagreement with the
  driver's `gates.csv`.
- **Stops (section 7):** gate stops (P0, E1-E4, EA, outer timeout,
  exhausted reserves) and integrity stops (GAUSS error or no `T2_DONE`,
  wrong number of fits, endpoint mismatch on a redo, a started job that
  did not finish) write
  `results/STOP.txt` and exit 2. `-IntegrityRerun <stage> -Reason <text>`
  (only after an integrity stop, at most once: the second integrity
  failure stops the study) keeps the failed outputs, raises the run index
  and reruns that stage in full; `analyze_t2.py` uses each stage's highest
  run index. The harness fix itself re-issues the pre-run manifest
  (section 9), which P0 checks.
- **Budget:** 300 minutes from the first P0 (Stage N2's preflight),
  counting all driver time except waiting under section 7 item 2 (from
  the first load reading that shows a condition until it clears; the
  load check itself, about 8 s per job, is counted, review nit 1); time between
  invocations (an environmental stop, or after a crash) is not counted.
  Before every job: used + projected > 300 min is a budget stop.
- **P0 clean tree (S1):** `git status --porcelain --untracked-files=all
  --ignored` must list nothing outside `dev/experiments/tvp_speed_t2/results/`.
  HEAD must be the pre-run-manifest commit or a descendant, and equal to
  the commit recorded at the first preflight. The check reads `-z` output,
  so both paths of a rename or copy are tested (review nit 10). All harness Python runs as
  `python -B -I`, so no `__pycache__` appears.
- **Interim look:** after N2 the driver writes `results/interim_look.txt`
  (cells, gates, redos, environmental stops, budget used and the
  worst-case projection of N3 + ANCHOR3). The driver never prints a
  timing ratio or a job's wall time in `run_log.txt` (review nit 9);
  `runs.csv` holds the raw seconds for `analyze_t2.py`.
- **No ratio before the analysis step (review C2, route b):** in study
  mode `analyze_t2.py` computes nothing while the study is still running
  (exit 6, `analysis.md` says so): it runs only once the study is
  finished (N2, N3, ANCHOR3 and the N4 decision done, and N4 and ANCHOR4
  done if included), halted for good (a gate, budget or integrity-limit
  stop), or under an environmental stop with route (a) or (b). An
  integrity stop is not terminal (its stage rerun is pending), so it is
  refused like a running study (re-check R1). The restriction follows the
  state's `mode`: `--smoke` on a study-mode state is refused (exit 6,
  re-check R2); smoke-mode results are not restricted.
- **Calibration needs an approved harness (review C1, S2):** `-Calibration`
  refuses unless `reviews/INDEPENDENT_HARNESS_REVIEW_T2.md` is committed
  and unmodified, has exactly one `Approved commit: <40-hex SHA>` line,
  that commit is an ancestor of HEAD, and nothing under this directory
  other than `calibration/` and the record changed since. The approved
  commit goes into `run_state.json` and `REFERENCE_BASELINE.json`.
  An existing `REFERENCE_BASELINE.json` is refused at start-up, before any
  job (never kept or overwritten silently): to recalibrate, `git rm` the
  old record and commit first (re-check nit 2). An interrupted or failed
  calibration job is an integrity stop with affected stage `CAL`;
  `-Calibration -IntegrityRerun CAL -Reason <text>` restarts the
  calibration from its first job under a new run index, keeping the
  failed outputs (`calibration_restarts` in the state). Calibration is
  never study evidence (section 9 step 4), so the study's one-rerun limit
  does not apply; deleting `results/calibration_run` and starting again
  is equivalent (re-check nit 3).
- **Outcomes (section 8):** per `n1`; EXCLUDED only from a logged N4
  decision; NOT EQUIVALENT on any failed gate; INCOMPLETE if any expected
  cell (72 / 36 + 3 / 12 + 3) or EA is missing; else MATERIAL GAIN if the
  geometric mean of the DGP cells' `r` is at least 1.50 and no cell is
  below 1.00, otherwise GAIN BELOW THRESHOLD. While an environmental stop
  is unresumed, `analyze_t2.py` reads only `run_state.json` and exits 4,
  unless route (a) (a logged failed resume attempt at least 14 days after
  the stop began) or route (b) (`results/OWNER_NO_RESUME.md` with
  `Decision date: YYYY-MM-DD`, tracked and committed unmodified, review
  nit 5) applies. A zero or missing median CMLMT time stops the analysis
  with a clear message (exit 7) instead of a `None` ratio (review nit 7).

## Choices the protocol leaves to the harness (for the harness review)

1. **The timed quantity.** "CMLMT-call wall seconds (`hsec`, 0.01 s)" is
   taken as `60 x cmlmtResults.ElapsedTime`: CMLMT's own timer, `(hsec -
   t0)/6000` minutes, with `t0` set after cmlmt()'s argument checks and
   before the first iteration, and read after the final Hessian. A
   harness-side `hsec` around `cmlmt()` itself would need a copy of
   sslib's `_ssFitTVPImpl`, which section 2's "one private copy of
   `_quaidsTVPMLEFit()`" does not provide. `hsec` around the whole
   `ssFitTVP()` call (`mle_s`, adding the final filter pass, the delta
   covariance, summary statistics, residual diagnostics and `ssPrint`) and
   the whole chain (`chain_s`) are recorded too.
2. **Budget projection (S0's worst-case rule, BFGS rate = SHIP's).** A
   job's projection is (number of fits) x 1.5 x the largest Phase C wall
   time for that (`n1`, tobs, H rule, start), over Phase C's seeds (the
   T2 seeds are fresh, so no same-seed value exists). Anchor jobs use
   Phase C's anchor wall for that start.
3. **E3** is the job's exact comparison of every repetition's Qfit,
   bFinal, rc and iterations with repetition 1's; `analyze_t2.py` adds a
   check that the per-fit endpoint fields in `runs.csv` agree. Anchor
   cells have one repetition per arm, so E3 is n/a there.
4. **Anchor cells** also get E1 and E2 (section 8 says that every cell of
   the `n1` passes E1-E4); E4 is n/a there (no true Q). EA is evaluated per
   anchor stage.
5. **P0 at resume.** P0 runs at the start of every stage step that still
   has a GAUSS job to run, so a resume in the middle of a stage reruns P0
   before the next job. A stage whose jobs are all finished (a crash
   after ANCHOR3's last job) is closed without P0, so the N4 decision
   really is the first action (review nit 2).
6. **`n1 = 4` when the study halts before the N4 decision** is reported
   INCOMPLETE (no claim), with the reason. Likewise a P0 gate stop at a
   later stage is reported INCOMPLETE for that stage's `n1` (no cell of it
   failed a gate; section 8's NOT EQUIVALENT is kept for failed cell
   gates). Neither reading ships anything (review nit 6).
7. **Calibration cells** (`-Calibration`): one job per seed, 7901 n1=2 t200
   oracle 1x (the `t2_equiv.e` cell), 7902 static, 7903 t500, 7904 10x,
   7905 0.1x, 7906-7909 the `n1 = 3` analogues, 7910 n1=2 t500 10x. Gates
   are computed and logged there but do not stop calibration. The
   baseline goes to `calibration/REFERENCE_BASELINE.json` (median of the
   ten first-attempt reference probes).
