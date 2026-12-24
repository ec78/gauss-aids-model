# TVP-AIDS speed stage T2: frozen protocol for the CMLMT BFGS candidate

Status: **DRAFT v0.1, not frozen; owner-approved content.**
- 2026-12-23: the owner approved section 11 items P1-P6 as drafted
  (binding; see section 11).
- The independent pre-freeze review of v0 (`ad591e3`) returned "freeze
  after fixes". Its findings F1-F15 were applied on 2026-12-23 as
  pre-freeze edits (section 12), and the owner accepted all of its
  recommendations.

This draft becomes binding only on its freeze commit, the merge of the PR
that adds the freeze manifest (section 9). From then on, any change to
sections 2-8 is a new protocol version, recorded in this Status line,
with a new freeze manifest.

Design: [`TVP_SPEED_DESIGN.md`](TVP_SPEED_DESIGN.md) (T1 profile, probes
and choice). Endpoint gates are inherited from Phase C
(`experiments/tvp_conv_study/PROTOCOL.md`) and Phase S0
(`experiments/tvp_speed_study/PROTOCOL.md`).

No T2 seed (section 4) was simulated, fitted or read to write this
document. No `src/` change is part of T1.

**Naming.**
- The two arms are **SHIP** (the shipped configuration) and **BFGS** (the
  candidate, which is the design's *Candidate A*).
- The design's "Candidate B" and "A+B" are parked and are not arms here.
- Stages are named by `n1`: **N2**, **N3**, **N4**, **ANCHOR3**,
  **ANCHOR4**.

## 1. What this protocol fixes

It fixes:
- the two arms and their exact CMLMT settings;
- the fixtures, seeds, starts and caps;
- the stage order;
- the timing method and machine-load controls;
- the prespecified material-gain threshold;
- the endpoint-equivalence gates;
- the stop and resume rules, the outcome categories, the pass and fail
  rules, and the freeze manifest.

The T2 harness may choose its internal code structure. It may not change
any constant, rule or name here.

**Claim T2 may support if it passes:** "On the prespecified Phase C DGP
grid and the P6 anchor, on this machine, `quaidsTVPFit()` with CMLMT BFGS
reaches the same endpoint category and log-likelihood (within
`1e-6 * nobs`) as the 0.6.x Newton-switch configuration. On the DGP grid
it is at least 1.5x faster (per-`n1` geometric mean of per-cell median
speed ratios, with no cell slower)." Anchor speed is reported, not
claimed (P4).

**Not claimed:**
- speed on other machines, data or `n1`;
- speed on the anchor;
- any Q inference;
- that BFGS finds the same Q vector (Q is weakly identified near the
  boundary; Q agreement is reported, not gated);
- anything about `n1 >= 5`.

## 2. Arms

Both arms run the same objective (`ssFitTVP()` via `_quaidsTVPMLEFit()`
semantics), on the same data and start. Both run under the pinned sslib
v2.1.2 (`sslib.pin.json`, `verify_sslib_pin.ps1 -Strict`) and the hashed
CMLMT installation (section 9).

| arm | definition |
|---|---|
| **SHIP** | `_quaidsTVPMLEFit()` exactly as at the freeze commit, with `ssControlCreate()` defaults. That means `ctl.algorithm = .` and `ctl.switch = .`, which CMLMT resolves to `(3~1)\|(.0001~.0001)\|(10~10)\|(.0001~.0001)`: a Newton start that switches between Newton and BFGS. The numerical gradient is CMLMT's default, `gradMethod = .`, which `cmlmtgrad` treats as **central** differences. |
| **BFGS** | Identical, except `ssCtl.ctl.algorithm = 1` and `ssCtl.ctl.switch = 0`, set immediately after `ssCtl.ctl.maxTime = maxTime;`. Nothing else differs: same line search (STEPBT), trust radius (sslib-scaled), `dirTol`, `covParType`, gradient method (central, the default), transform and initialisation. |

The harness builds both arms from one private copy of
`_quaidsTVPMLEFit()` with one switch argument (S0's `_s0MLEFit`
pattern). An equivalence job, `t2_equiv.e`, must show that arm SHIP
reproduces the shipped path exactly on the Stage 6 fixture (tobs 120,
seed 7) and on one calibration cell (section 4):
- `quaidsTVPFit()`'s `Qfit`, `bFinal` and `mleRetcode`;
- the **iteration count**, compared against a direct
  `_quaidsTVPMLEFit()` call's `sOut.mleResults.NumIterations` (as
  `quaidstvpfit_test.e` does for the retcode), because `quaidsTVPOut`
  does not expose iterations.

## 3. Fixtures, grid and stage order

**DGP:** `tests/quaidsfixtures.src: _quaidsTVPRawSyntheticDGP`, unchanged,
with Phase C's frozen `conv_lib.src` definitions:
- `_convState0(n1)`;
- true Q `_convTrueQ(n1, 0.01)`;
- true H `2.5e-5 * eye(n1)`;
- static H `_convStaticH`.

**Starts:** shipped rule `q0 = 0.1 * mean(diag(H)) * ones`, then 10x and
0.1x of it. **Caps:** `maxIters = 500`, `maxTime = 600` minutes.
**Admissibility:** Phase C's rule (every share of the n goods in (0,1)).
An inadmissible study seed is replaced by the next unused reserve seed for
that (`n1`, tobs), in order.

| stage | `n1` (k) | data | tobs and H | starts | cells |
|---|---|---|---|---|---|
| N2 | 2 (7) | seeds 7001-7008 | t200 oracle, t200 static, t500 oracle | 3 | 72 |
| N3 | 3 (12) | seeds 7001-7006 | t200 oracle, t200 static | 3 | 36 |
| ANCHOR3 | 3 (12) | P6 anchor: `quaidsExampleData(500, 204)`, first 4 goods, example-14 static H via `quaidsFit()` (Phase C mode 2) | t500 static | 3 | 3 |
| N4 (conditional) | 4 (18) | seeds 7001-7004 | t200 oracle | 3 | 12 |
| ANCHOR4 (conditional, with N4) | 4 (18) | P6 anchor, first 5 goods (as ANCHOR3) | t500 static | 3 | 3 |

Anchor caps are Phase C's: 2000 iterations at `n1 = 3`, 500 at `n1 = 4`,
and `maxTime = 600`.

**Stage order (fixed):**
1. N2, then N3, then ANCHOR3.
2. Then the N4 decision.
3. Then, only if N4 is included, N4 followed by ANCHOR4.

ANCHOR4 runs **if and only if** N4 runs.

**N4 inclusion (S0's rule, corrected, F1).** After ANCHOR3, N4 and
ANCHOR4 run only if all of the following hold:
- free physical memory is at least 4 GB;
- the projected time of N4 plus ANCHOR4 fits the remaining budget. N4's
  projection is `1.5 x (Phase C n1 = 4 median wall per fit, 52.6 s) x 2
  arms x 3 repetitions x 12 cells`, about 95 minutes. ANCHOR4's is
  `1.5 x (sum of Phase C's three n1 = 4 anchor wall times, 561 s) x 2
  arms`, about 28 minutes;
- every projected job is at most half its outer timeout (S0's per-job
  check). That is 473 s against 1800 s for an N4 job, and the largest
  ANCHOR4 job is 636 s against 2700 s.

Otherwise N4 and ANCHOR4 are recorded as **excluded**, which is not a
failure, and no claim covers `n1 = 4`. The 3 in S0's `3 x 1.5 x` was the
repetition count. It is not applied twice here.

## 4. Seeds

| set | seeds | status | role |
|---|---|---|---|
| **T2 study** | **7001-7008** (`n1=2`), **7001-7006** (`n1=3`), **7001-7004** (`n1=4`) | fresh for any TVP/QUAIDS DGP | binding grid |
| T2 reserve | 7101-7120, per (`n1`, tobs), in order | fresh | admissibility replacements only |
| T2 calibration | 7901-7910 | fresh; **not yet run**; pre-freeze only | harness smoke, budget calibration, reference-probe baseline (section 5); never study evidence |
| Revision block | 7201-7208 | reserved, never run | replaces the study block only after a protocol revision (section 7) |
| Revision reserve | 7301-7320 | reserved, never run | admissibility replacements for the revision block |
| **Already in use, not used by T2** | 7 (Stage 6 fixture); 204 (example 14 / P6 anchor, used here only as the fixed anchor); 1001-1008 (Phase C study; S0 pilot 1001; T1 probes 1001); 1101-1110 (Phase C/S0 reserve); B2 `70,000,000 + ...` and B3 `80,000,000 + ...` blocks and 20261103 (boundary inference); 1-200, 501-503, 601-602, 1001-1030, 2001-2170, 2201-2370, 3001-3050, 6001-6400 (PR-202/symmetry studies, other DGP); 4242 (convergence-anderson, `quaidstvp_elas_test.e`); **7001-7004** as `rndns` seeds for index round-trip matrices in `dev/prototypes/aids_direct_lm/quaidsdirectsym_test.e` (not a TVP/QUAIDS DGP, so there is no statistical overlap with T2) | – | – |

**Range check (T1, extended by the pre-freeze review).** No file under
`dev/`, `tests/`, `src/`, `examples/` or `scripts/` uses a seed in
7001-7999, 7101-7120, 7201-7208, 7301-7320 or 7901-7910 for any TVP or
QUAIDS DGP. The check covered master and the open PRs at review time.
The only other use is the `quaidsdirectsym_test.e` use listed above. The
T1 probes used only seed 1001 and the anchor.

**Cross-reference correction.**
`dev/DC2_ENDOGENEITY_SIZE_POWER_PROTOCOL.md` §7.1 lists this PR's range as
"7001-7999 (7901-7910 used)". The parenthesis is inaccurate: 7901-7910
are reserved for T2 calibration and **have not been run**. That
protocol is frozen, so it is not edited here. Its range reservation is
correct, and the note is corrected by this statement.

## 5. Measurements and timing

**Per cell, one job.** The job runs one untimed warm-up objective
evaluation per arm. Then come six timed fits on identical data and start,
in the fixed order **SHIP BFGS | BFGS SHIP | SHIP BFGS** (three
repetitions per arm). For each fit the job records:
- `rc` and CMLMT iterations;
- objective calls (counting updateproc);
- **CMLMT-call wall seconds** (`hsec`, 0.01 s resolution), the timed
  quantity;
- whole-chain seconds (`_quaidsTVPMLEFit` plus the smoother);
- `Fct`, and LL at Qfit (an independent `conv_lib.src: _convLL`
  re-evaluation);
- max |gradient| and `sum(Qfit)`.

Repetition 1's full `Qfit` and `bFinal` go to the job log.

**Anchor cells:** one repetition per arm (SHIP then BFGS), because SHIP
takes about 8-12 minutes per fit at `n1 = 3`.

**Per-cell speed ratio:**
`r = median(SHIP seconds) / median(BFGS seconds)`. Above 1 means BFGS is
faster. The load-independent **evaluation ratio** (SHIP objective calls
divided by BFGS objective calls) is reported next to it.

**Machine-load control:**
1. **One GAUSS process at a time**, under `tests/gauss26_cfg_override`.
   Before every job, the driver checks for any other `tgauss.exe`, and
   for an interactive `gauss.exe` that used more than 0.3 s of CPU in a
   3 s window (S0's rule; the owner's idle IDE is allowed).
2. **CPU load and memory.** Before every job, the driver records free
   physical memory and the 5-second mean of
   `Win32_Processor.LoadPercentage`. A **load condition** is any of:
   - another GAUSS computation (item 1);
   - load above 50%;
   - free memory below 1 GB (F3: paging distorts wall time on this
     machine).

   While a load condition holds, the driver waits in 60 s steps for up
   to 10 minutes. If it still holds, that is an **environmental stop**
   (section 7).
3. **Reference probe and baseline.** Each job first times 50 plain
   objective evaluations on the fixed Stage 6 fixture (tobs 120, seed 7,
   shipped start).
   - **Baseline:** the median reference-probe time over the calibration
     jobs (seeds 7901-7910), run on the harness exactly as frozen. It is
     recorded in `calibration/` and covered by the freeze manifest. If no
     calibration baseline exists, the baseline is the minimum over the
     stage's first three jobs.
   - **Load outlier:** a job whose reference time is more than 1.5x the
     baseline.
4. **Load-outlier redo (F3).** An outlier cell is redone once, as a whole
   new job.
   - The redo's endpoints must be byte-identical to the first attempt's
     (an integrity check).
   - **The redo's timing enters `r`.** If the redo is itself an outlier,
     its timing still enters `r`, and the cell is flagged.
   - The first attempt's timing is reported only, and never enters `r`.
5. The interleaved SHIP BFGS | BFGS SHIP | SHIP BFGS order means slow
   drift hits both arms alike.

## 6. Gates

`tol = 1e-6 * nobs` (Phase C; 2e-4 at t200, 5e-4 at t500). Categories
follow Phase C's `analyze_conv.ps1` rules. A dataset group is (stage,
`n1`, tobs, seed, H rule). Its **best-found LL** is the maximum LL(Qfit)
over all six repetition-1 fits of the group (two arms x three starts).
Anchor groups use the larger of that and Phase C's recorded best-found
LL (`n1 = 3`: -6841.8654840494210; `n1 = 4`: -5093.0797856105437).

| gate | definition | binding |
|---|---|---|
| **P0 preflight** | Freeze manifest verifies, including the CMLMT source hashes and the cfg override (section 9). HEAD equals the freeze-or-later run commit, and the tree is clean except `results/`. `verify_sslib_pin.ps1 -Strict` passes. `quaidstvpfit_test.e` reports ALL 30 and `quaidstvp_loglik_xcheck_test.e` ALL 12 CHECKS PASSED. `t2_equiv.e` passes (section 2). | yes |
| **E1 status** | Per cell: `rc_SHIP == rc_BFGS`, and the category of BFGS equals the category of SHIP. A cell where SHIP is itself not CONV-GLOBAL is reported. It passes E1 only if BFGS has the same category and the same rc. | yes |
| **E2 log-likelihood** | Per cell: `abs(LL_BFGS - LL_SHIP) <= tol`. | yes |
| **E3 determinism** | Within each arm of a cell, all repetitions give byte-identical `Qfit`, `bFinal`, rc and iterations. | yes |
| **E4 truth** | On DGP cells where SHIP is **not** CONV-FAILC3: no BFGS fit with rc 0 has `LL_BFGS < LL(true Q) - tol` (CONV-FAILC3). Where SHIP is itself CONV-FAILC3, E1 governs (same category passes), and the cell is reported (F12). | yes |
| **EA anchor** | Per anchor stage (ANCHOR3; ANCHOR4 if it runs): all three BFGS fits have rc 0 and are CONV-GLOBAL against the anchor best-found LL. | yes |
| Q-agree | `max abs(Q_BFGS - Q_SHIP) / max abs(Q_SHIP) <= 1e-3` | reported |
| B-agree | `max abs(bFinal_BFGS - bFinal_SHIP) <= 1e-5` | reported |

## 7. Stop, resume and integrity rules

**Gate and integrity stops.** Each of these halts the whole study; no
later job runs:
- any P0 failure (at every stage preflight);
- any GAUSS error (no `T2_DONE`, or a GAUSS error code);
- any outer timeout: 900 s per job at `n1 = 2`, 1800 s at `n1 = 3` and
  `n1 = 4`, 5400 s per ANCHOR3 job, 2700 s per ANCHOR4 job;
- any E1-E4 or EA failure;
- exhausted reserves.

A gate stop goes to the owner, via the Orca coordinator, before anything
else is done. Settings are never changed and rerun.

**Budget stop.** The study stops if the next job is projected past the
hard budget of **300 minutes** from Stage N2's preflight. The projection
is S0's worst-case rule, with BFGS's rate taken as SHIP's. Time spent
waiting under item 2 of section 5 and time stopped under an environmental
stop do not count toward the budget.

**Environmental stop and resume (F11).** A load condition that persists
for 10 minutes (section 5, item 2) is an environmental stop. It is not a
gate stop and not an integrity failure, and it does not count toward the
two-integrity-failure limit. The study resumes at the **next unstarted
job** once the condition clears:
- no study data are read in between;
- the interrupted job, if it had started, is rerun whole;
- its endpoints must be byte-identical to any output the interrupted
  attempt wrote;
- all attempts are logged with reasons.

**Integrity reruns only.** A crash or harness error is fixed in the
harness, and the affected stage is rerun in full. The failed run's
outputs are kept, with a written reason. After two integrity failures the
study stops and the protocol needs a revision.

**Revision.** Any change to sections 2-6 means a new version and a new
freeze. The study block is then replaced by the revision block 7201-7208,
with reserve 7301-7320, and the original block is never rerun.

**Interim look:** one, after Stage N2, for integrity, budget and the
budget projection only. The driver prints no speed ratio until the
analysis step.

## 8. Material-gain threshold, outcome categories and decision rule (prespecified)

Each `n1` gets exactly one outcome:
- `n1 = 2`: Stage N2;
- `n1 = 3`: N3 plus ANCHOR3;
- `n1 = 4`: N4 plus ANCHOR4, if included.

| outcome | condition |
|---|---|
| **MATERIAL GAIN** | Every cell of that `n1` passes E1-E4, EA passes for that `n1` (where it has an anchor stage), the **geometric mean of the per-cell DGP speed ratios `r` is at least 1.50**, and **no DGP cell has `r < 1.00`**. |
| **GAIN BELOW THRESHOLD** | All of those gates pass, but the geometric mean is under 1.50, or some DGP cell has `r < 1.00`. |
| **NOT EQUIVALENT** | Any gate of that `n1` fails. The study has then stopped (section 7). |
| **INCOMPLETE (no claim)** | A budget stop, environmental stop that was not resumed, timeout or exhausted reserves left any cell or anchor fit of that `n1` unrun or ungated (F2). |
| **EXCLUDED** | `n1 = 4` only, under the N4 inclusion rule (section 3). |

`r` uses the CMLMT-call seconds that the section 5 rules assign (the redo
for load outliers). Load-outlier cells are flagged.

Also reported, not gated:
- the per-cell ratio distribution;
- the evaluation ratio;
- the whole-`quaidsTVPFit()` ratio;
- the anchor ratios;
- the ratio restricted to non-outlier cells.

**F15 (informational).** The no-cell-below-1.00 floor is strict across 72
noisy cells. A single cell under 1.00 still yields GAIN BELOW THRESHOLD,
and the evaluation ratio is reported so readers can judge whether it is
noise. The floor is the owner's decision (Q4) and stands.

**Ship rule (T2 to `src/`).** BFGS ships only if:
- every `n1` that ran (`n1 = 2` and `n1 = 3` always; `n1 = 4` if
  included) is MATERIAL GAIN, and none is NOT EQUIVALENT or INCOMPLETE;
- an independent review (a separate session with no authoring role in
  T1/T2) finds no unresolved blocking issue.

It then lands as the two-line change of design section 4, with:
- a version bump;
- a CHANGELOG "Changed" entry that names all three affected public
  procedures: `quaidsTVPFit()`, `quaidsTVPMultiStartDiagnostics()` (its
  per-start retcodes, LL comparisons and status labels) and
  `quaidsTVPDiagnostics()` (through `tvOut`);
- a statement that values (`Qfit` within `tol`, `bFinal`, `mleRetcode`
  path, `ssPrint` console output) change within tolerance, not bit for
  bit, and that pre-T2 endpoints are reproducible only from the 0.6.1
  tag (F14);
- the TVP test suite, including `quaidsTVPMultiStartDiagnostics` and
  `quaidsTVPDiagnostics` tests, then the examples smoke run and the
  release gate.

The Supported (scoped) tier text gains the claim of section 1 only, for
the `n1` values that are MATERIAL GAIN.

**Fail rule.** Otherwise the result is published as is in
`dev/experiments/tvp_speed_t2/RESULTS.md`. `src/` is unchanged, the "no
speed claim" caveat stays, and the threshold is not reinterpreted.

## 9. Freeze manifest plan

`dev/experiments/tvp_speed_t2/FREEZE_MANIFEST.json` is written by
`make_freeze_manifest.py --write` and checked by `--verify` (exit 0 and
`MANIFEST OK` only if every hash matches). It follows the PR-202 D2
convention:
- repository-relative paths;
- SHA-256 of each file's bytes with CRLF normalized to LF;
- no timestamp;
- GAUSS, sslib and package versions and git HEAD recorded;
- the manifest's own digest in the sidecar `FREEZE_MANIFEST.sha256`.

It covers:
- **Documents:** this protocol and `TVP_SPEED_DESIGN.md`.
- **The T2 harness:** `t2_lib.src`, `t2_includes.inc`,
  `t2_fit.template.e`, `t2_anchor.template.e`, `t2_equiv.e`,
  `run_t2.ps1`, `analyze_t2.py` and its unit tests.
- **The calibration record:** `calibration/`, including the
  reference-probe baseline (section 5).
- **Reused study definitions:**
  - Phase C: `tvp_conv_study/conv_lib.src`, `conv_chain.inc`,
    `results/summary.csv` and `FREEZE.sha256`;
  - S0: `tvp_speed_study/s0_lib.src`, whose `_s0Zarr`, `_s0Ctl` and
    `_s0Eval` helpers the harness may reuse (F4).
- **Every `src/` file in the include chain that defines arm SHIP or the
  fixtures (F4):**
  - `src/quaids.sdf`, `quaidsutil.src`, `quaidsiv.src`,
    `quaidselas.src`, `quaidsslutzky.src`, `quaids.src`. The anchor H
    comes from `quaidsFit()`'s `homogSse`.
  - `src/quaidstvp.src`, `quaidstvpkalman.src`, `quaidstvpmle.src`,
    `quaidstvpsmooth.src`, `quaidstvpelas.src`, `quaidstvpfit.src`.
  - `tests/quaidsfixtures.src` and `examples/example_data.src`.
- **Environment (F4):**
  - `tests/gauss26_cfg_override/gauss.cfg`;
  - `sslib.pin.json`;
  - **SHA-256 of the installed CMLMT sources**
    `C:\gauss26\pkgs\cmlmt\src\cmlmt.src` and `cmlmtutil.src`, recorded
    as absolute-path entries. Arm SHIP *is* CMLMT's defaults, and the
    installed `cmlmt/package.json` version (`0.0.0`) pins nothing. P0
    verifies these hashes before every stage; a mismatch is a P0 failure.
- **The manifest script itself.**

The pre-freeze calibration (seeds 7901-7910 only) is recorded in
`calibration/` with the harness. Calibration may set the outer timeouts
(within section 7's values), the reference-probe baseline and the budget
projections. It may not set the threshold or any gate. The freeze commit
precedes every study-seed simulation.

## 10. Outputs

In `dev/experiments/tvp_speed_t2/results/`:
- `runs.csv` (one row per timed fit, with attempt number);
- `cells.csv` (one row per cell, with every gate, `r` and the outlier
  flag);
- `load.csv` (per job: memory, CPU load, reference probe, waits and
  environmental stops);
- `analysis.md`, generated by `analyze_t2.py`;
- `run_log.txt`, `run_state.json` and `gen/*.e`.

Per-job logs are gitignored and kept locally (Phase C/S0 convention).
`RESULTS.md` states the outcome per `n1`, plainly, including a failure
or INCOMPLETE.

## 11. Owner approval items (before the freeze)

**Decision (owner, 2026-12-23, binding):** P1-P6 are approved as drafted.
The alternatives listed below are rejected:
- P1: BFGS (`algorithm = 1`, `switch = 0`), quaids-only, no repin;
- P2: the threshold is on CMLMT-call seconds, not on the evaluation-count
  ratio;
- P3: the fresh-seed grid, with `n1 = 4` conditional on memory;
- P4: EA is binding for endpoints at Phase C's caps, and reported for
  speed;
- P5: two-sided equivalence;
- P6: the 300-minute budget and the section 5 load controls.

Together with design decisions Q2-Q3 (A+B parked; algorithm internal),
these are the final settings for the freeze. A change after the
independent review is a protocol edit before the freeze, recorded in
section 12.

- **P1.** The candidate (design Q1): BFGS (`algorithm = 1`,
  `switch = 0`), quaids-only, no repin.
- **P2.** The threshold: per-`n1` geometric mean of `r` at least 1.50 and
  no cell below 1.00, on CMLMT-call seconds. Alternative: evaluation-count
  ratio (load-free, but not what users wait for).
- **P3.** The grid: Phase C's design on fresh seeds 7001-7008/7001-7006/
  7001-7004, with `n1 = 4` conditional on memory (design Q5).
- **P4.** EA (the anchor) is binding for endpoints, and reported for
  speed (design Q6).
- **P5.** E1/E2 two-sided equivalence (BFGS may not be "better" by more
  than `tol` either), so that "unchanged endpoints" means unchanged.
  Alternative: one-sided (BFGS no worse), with improvements reported.
- **P6.** The 300-minute budget and the load controls of section 5.

## 12. Pre-freeze review edits (v0 to v0.1, 2026-12-23)

The review is at `INDEPENDENT_PREFREEZE_REVIEW_T1.md` (reviewer
workspace), of PR #28 at `ad591e3`. Its verdict was "freeze after fixes",
and the owner accepted every recommendation.

**Owner decisions and threshold.** No owner decision (Q1-Q6, P1-P6) and
no part of the material-gain threshold changed.

**Gates and controls that the findings required changing:**
- **E4** now applies only where SHIP is not CONV-FAILC3 (F12). This makes
  it consistent with E1.
- **EA** is evaluated per anchor stage. ANCHOR4 runs only with N4 (F2).
- The **section 5 load controls** (owner item P6):
  - gain the free-memory condition;
  - gain a calibration baseline;
  - state which timing enters `r` (F3).

The 300-minute budget itself is unchanged. Time in load waits and
environmental stops is excluded from it, which is the resume rule of F11.

| finding | edit |
|---|---|
| F1 (blocking) | N4 projection without the double-counted repetitions, about 95 minutes; S0's per-job half-timeout check carried over; ANCHOR4 projection added (section 3). |
| F2 (blocking) | Fixed stage order N2, N3, ANCHOR3, N4 decision, N4 + ANCHOR4. ANCHOR4 runs if and only if N4 runs. EA per anchor stage. New **INCOMPLETE** and **EXCLUDED** outcomes (sections 3, 6, 8). ANCHOR4 timeout 2700 s. |
| F3 (blocking) | The redo's timing enters `r`; the first attempt is reported only. Calibration-median baseline, with the first-three-jobs minimum as fallback. Free memory below 1 GB is a load condition (section 5). |
| F4 (blocking) | Manifest adds `s0_lib.src`, every `src/` file in the include chain (including `quaids.src` and its dependencies), the cfg override, the calibration record, and SHA-256 of the installed `cmlmt.src`/`cmlmtutil.src`, which P0 verifies (sections 6, 9). |
| F5 | Arms renamed SHIP/BFGS; stages renamed N2/N3/N4/ANCHOR3/ANCHOR4. |
| F6 | The claim separates endpoint equivalence (grid and anchor) from the 1.5x speed claim (DGP grid only) (section 1). |
| F7 | Arm definitions state the central-difference gradient default (section 2). Design corrected (design section 6). |
| F8, F9 | Design corrections (design section 6); evidence logs added to `experiments/tvp_speed_t1/`. |
| F10 | `t2_equiv.e` compares iterations via a direct `_quaidsTVPMLEFit()` call (section 2). Design table corrections. |
| F11 | Environmental stop and resume rule (section 7). |
| F12 | E4 made consistent with E1 (section 6). |
| F13 | Seed inventory: 7001-7004 `rndns` use listed; DC2 cross-reference corrected here; revision reserve 7301-7320 added (section 4). |
| F14 | Ship rule names all three affected public procedures, their tests and the within-tolerance value change (section 8). |
| F15 | Informational note added (section 8); no change. |
