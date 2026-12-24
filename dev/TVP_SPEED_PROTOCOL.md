# TVP-AIDS speed stage T2: frozen protocol for the CMLMT BFGS candidate

Status: **DRAFT v0, not frozen; owner-approved content.** The owner
approved section 11 items P1-P6 as drafted on 2026-12-23 (binding; see
section 11). The independent pre-freeze review comes next. This draft becomes binding only on its
freeze commit, the merge of the PR that adds the freeze manifest (section
9), after owner approval of section 11. From then on, any change to
sections 2-8 is a new protocol version, recorded in this Status line,
with a new freeze manifest.

Design: [`TVP_SPEED_DESIGN.md`](TVP_SPEED_DESIGN.md) (T1 profile, probes
and choice). Endpoint gates are inherited from Phase C
(`experiments/tvp_conv_study/PROTOCOL.md`) and Phase S0
(`experiments/tvp_speed_study/PROTOCOL.md`).

No T2 seed (section 4) was simulated, fitted or read to write this
document. No `src/` change is part of T1.

## 1. What this protocol fixes

It fixes:
- the two arms and their exact CMLMT settings;
- the fixtures, seeds, starts and caps;
- the timing method and machine-load controls;
- the prespecified material-gain threshold;
- the endpoint-equivalence gates;
- the stop rules, the pass and fail rules, and the freeze manifest.

The T2 harness may choose its internal code structure. It may not change
any constant, rule or name here.

**Claim T2 may support if it passes:** "On the prespecified Phase C DGP
grid and the P6 anchor, on this machine, `quaidsTVPFit()` with CMLMT BFGS
reaches the same endpoint category and log-likelihood (within
`1e-6 * nobs`) as the 0.6.x Newton-switch configuration, at least 1.5x
faster (per-`n1` geometric mean of per-cell median speed ratios)."

**Not claimed:** speed on other machines, data or `n1`; any Q
inference; that BFGS finds the same Q vector (Q is weakly identified
near the boundary; Q agreement is reported, not gated); anything about
`n1 >= 5`.

## 2. Arms

Both arms run the same objective (`ssFitTVP()` via `_quaidsTVPMLEFit()`
semantics), on the same data and start, under the pinned sslib v2.1.2
(`sslib.pin.json`, `verify_sslib_pin.ps1 -Strict`).

| arm | definition |
|---|---|
| **S (shipped)** | `_quaidsTVPMLEFit()` exactly as at the freeze commit: `ssControlCreate()` defaults, so `ctl.algorithm = .` and `ctl.switch = .` (CMLMT resolves this to a Newton start with a switch to BFGS); numerical gradient. |
| **B (candidate)** | Identical, except `ssCtl.ctl.algorithm = 1` and `ssCtl.ctl.switch = 0`, set immediately after `ssCtl.ctl.maxTime = maxTime;`. Nothing else differs: same line search (STEPBT), trust radius (sslib-scaled), `dirTol`, `covParType`, gradient method, transform and initialisation. |

The harness builds both arms from one private copy of
`_quaidsTVPMLEFit()` with one switch argument (S0's `_s0MLEFit`
pattern). An equivalence job (`t2_equiv.e`) must show that arm S
reproduces `quaidsTVPFit()`'s `Qfit`, `bFinal`, `mleRetcode` and iteration
count exactly on the Stage 6 fixture (tobs 120, seed 7) and on one
calibration cell (section 4).

## 3. Fixtures and grid

**DGP:** `tests/quaidsfixtures.src: _quaidsTVPRawSyntheticDGP`, unchanged,
with Phase C's frozen `conv_lib.src` definitions: `_convState0(n1)`, true
Q `_convTrueQ(n1, 0.01)`, true H `2.5e-5 * eye(n1)`, and static H
`_convStaticH`. **Starts:** shipped rule
`q0 = 0.1 * mean(diag(H)) * ones`, then 10x and 0.1x of it. **Caps:**
`maxIters = 500`, `maxTime = 600` minutes. **Admissibility:** Phase C's
rule (every share of the n goods in (0,1)); an inadmissible study seed is
replaced by the next unused reserve seed for that (`n1`, tobs), in order.

| stage | `n1` (k) | data seeds | tobs and H | starts | DGP cells |
|---|---|---|---|---|---|
| A | 2 (7) | 7001-7008 | t200 oracle, t200 static, t500 oracle | 3 | 72 |
| B | 3 (12) | 7001-7006 | t200 oracle, t200 static | 3 | 36 |
| C (conditional) | 4 (18) | 7001-7004 | t200 oracle | 3 | 12 |
| ANCHOR | 3 and 4 | P6 anchor: `quaidsExampleData(500, 204)`, first `n1+1` goods, example-14 static H (Phase C mode 2) | t500 static | 3 | 6 |

Anchor caps are Phase C's: `n1 = 3` 2000 iterations, `n1 = 4` 500,
`maxTime = 600`.

**Stage C inclusion (S0's rule, unchanged):** C runs only if, after
Stage B, free physical memory is at least 4 GB, and the projected C time
(3 x 1.5 x the Phase C `n1 = 4` median wall per fit x 2 arms x 3
repetitions x 12 cells) fits the remaining budget. Otherwise C is recorded
as **excluded**, which is not a failure, and no claim covers `n1 = 4`.

## 4. Seeds

| set | seeds | status | role |
|---|---|---|---|
| **T2 study** | **7001-7008** (`n1=2`), **7001-7006** (`n1=3`), **7001-7004** (`n1=4`) | fresh; never simulated by any study | binding grid |
| T2 reserve | 7101-7120, per (`n1`, tobs), in order | fresh | admissibility replacements only |
| T2 calibration | 7901-7910 | fresh; **pre-freeze only** | harness smoke and budget calibration; never study evidence |
| Revision block | 7201-7208 | reserved, never run | replaces the study block only after a protocol revision (section 7) |
| **Already in use, not used by T2** | 7 (Stage 6 fixture); 204 (example 14 / P6 anchor, used here only as the fixed anchor); 1001-1008 (Phase C study; S0 pilot 1001; T1 probes 1001); 1101-1110 (Phase C/S0 reserve); B2 `70,000,000 + ...` and B3 `80,000,000 + ...` blocks and 20261103 (boundary inference); 1-200, 501-503, 601-602, 1001-1030, 2001-2170, 2201-2370, 3001-3050, 6001-6400 (PR-202/symmetry studies, other DGP); 4242 (convergence-anderson, `quaidstvp_elas_test.e`) | – | – |

**Range check (done for T1):** no file under `dev/`, `tests/`, `src/` or
`examples/` uses a seed in 7001-7999 for any TVP or QUAIDS DGP. The T1
probes used only seed 1001 and the anchor.

## 5. Measurements and timing

**Per cell, one job.** The job runs one untimed warm-up objective
evaluation per arm. Then come six timed fits on identical data and start,
in the fixed order **S B | B S | S B** (three repetitions per arm). For
each fit the job records:
- `rc` and CMLMT iterations;
- objective calls (counting updateproc);
- **CMLMT-call wall seconds** (`hsec`, 0.01 s resolution), the timed
  quantity;
- whole-chain seconds (`_quaidsTVPMLEFit` plus the smoother);
- `Fct`, and LL at Qfit (an independent `conv_lib.src: _convLL`
  re-evaluation);
- max |gradient| and `sum(Qfit)`.

Repetition 1's full `Qfit` and `bFinal` go to the job log. **Anchor
cells:** one repetition per arm (S then B), because the S arm takes about
8-12 minutes per fit.

**Per-cell speed ratio:** `r = median(S seconds) / median(B seconds)`.
Above 1 means B is faster. The load-independent **evaluation ratio**
(S objective calls / B objective calls) is reported next to it.

**Machine-load control:**
1. Strictly one GAUSS process at a time, under
   `tests/gauss26_cfg_override`. Before every job, the driver stops if
   any `tgauss.exe` is running, or if an interactive `gauss.exe` used more
   than 0.3 s of CPU in a 3 s window (S0's rule; the owner's idle IDE is
   allowed).
2. Before every job, the driver records free physical memory and the
   5-second mean of `Win32_Processor.LoadPercentage`. If the load is above
   50%, it waits in 60 s steps for up to 10 minutes. If the load is still
   above 50%, that is a stop (section 7).
3. **Reference probe:** each job first times 50 plain objective
   evaluations on the fixed Stage 6 fixture (tobs 120, seed 7, shipped
   start). The stage's first value is its baseline. A cell whose
   reference time is more than 1.5x its stage baseline is a **load
   outlier**. Its timing is redone once, as a whole new job, and the
   first attempt is kept and reported. The redo's endpoints must be
   byte-identical to the first attempt's (an integrity check). If it is
   still an outlier, the cell is timed as is and flagged.
4. The interleaved S B | B S | S B order means slow drift hits both arms
   alike.

## 6. Gates

`tol = 1e-6 * nobs` (Phase C; 2e-4 at t200, 5e-4 at t500). Categories
follow Phase C's `analyze_conv.ps1` rules. A dataset group is (stage,
`n1`, tobs, seed, H rule). Its **best-found LL** is the maximum LL(Qfit)
over all six repetition-1 fits of the group (two arms x three starts).
Anchor groups use the larger of that and Phase C's recorded best-found
LL (`n1 = 3`: -6841.8654840494210; `n1 = 4`: -5093.0797856105437).

| gate | definition | binding |
|---|---|---|
| **P0 preflight** | Freeze manifest verifies; HEAD equals the freeze-or-later run commit and the tree is clean except `results/`; `verify_sslib_pin.ps1 -Strict` passes; `quaidstvpfit_test.e` ALL 30 and `quaidstvp_loglik_xcheck_test.e` ALL 12 CHECKS PASSED; `t2_equiv.e` passes (section 2). | yes |
| **E1 status** | Per cell: `rc_S == rc_B`, and the category of B equals the category of S. A cell where S is itself not CONV-GLOBAL is reported. It passes E1 only if B has the same category and the same rc. | yes |
| **E2 log-likelihood** | Per cell: `abs(LL_B - LL_S) <= tol`. | yes |
| **E3 determinism** | Within each arm of a cell, all repetitions give byte-identical `Qfit`, `bFinal`, rc and iterations. | yes |
| **E4 truth** | No B fit with rc 0 has `LL_B < LL(true Q) - tol` (CONV-FAILC3), on DGP cells. | yes |
| **EA anchor** | All six anchor B fits: rc 0 and CONV-GLOBAL against the anchor best-found LL. | yes |
| Q-agree | `max abs(Q_B - Q_S) / max abs(Q_S) <= 1e-3` | reported |
| B-agree | `max abs(bFinal_B - bFinal_S) <= 1e-5` | reported |

## 7. Stop rules

Each of the following halts the whole study; no later stage runs:
- any P0 failure (at every stage preflight);
- any GAUSS error (no `T2_DONE`, or a GAUSS error code);
- any outer timeout (900 s per job at `n1 = 2`, 1800 s at `n1 = 3`,
  3600 s at `n1 = 4`, 5400 s per anchor job);
- any E1-E4 or EA failure;
- exhausted reserves;
- another GAUSS computation running, or load above 50% for 10 minutes;
- a job projected past the hard budget of **300 minutes** from Stage A's
  preflight. The projection is S0's worst-case rule, with B's rate taken
  as S's.

Settings are never changed and rerun. A stop on a gate failure goes to
the owner, via the Orca coordinator, before anything else is done.

**Integrity reruns only:** a crash or harness error is fixed in the
harness, and the affected stage is rerun in full, keeping the failed
run's outputs and a written reason. After two integrity failures the study
stops and the protocol needs a revision. **Revision** (any change to
sections 2-6) means a new version and a new freeze, with the study block
replaced by the revision block 7201-7208 and never rerun.

**Interim look:** one, after Stage A, for integrity, budget and
the Stage C projection only. The driver prints no speed ratio until the
analysis step.

## 8. Material-gain threshold and decision rule (prespecified)

Per `n1` that ran (A: `n1 = 2`; B: `n1 = 3`; C: `n1 = 4` if included):
- **MATERIAL GAIN** if every cell of that `n1` passes E1-E4 (and EA for
  `n1 = 3/4`), the **geometric mean of the per-cell speed ratios `r` is
  at least 1.50**, and **no cell has `r < 1.00`**;
- **GAIN BELOW THRESHOLD** if the gates pass, but the geometric mean is
  under 1.50, or some cell has `r < 1.00`;
- **NOT EQUIVALENT** if any gate fails (the study has then stopped,
  section 7).

The geometric mean and minimum are computed on the CMLMT-call seconds,
with load-outlier cells as timed (section 5) and flagged. Also reported,
not gated: the per-cell ratio distribution, the evaluation ratio, the
whole-`quaidsTVPFit()` ratio, the anchor ratios, and the ratio
restricted to non-outlier cells.

**Ship rule (T2 to `src/`).** Candidate B ships only if every `n1` that
ran is MATERIAL GAIN, and an independent review (a separate session with
no authoring role in T1/T2) finds no unresolved blocking issue. It then
lands as the two-line change of design section 4, with a version bump, a
CHANGELOG "Changed" entry, the TVP test suite, examples smoke and the
release gate. The Supported (scoped) tier text gains the claim of
section 1 only.

**Fail rule.** Otherwise the result is published as is in
`dev/experiments/tvp_speed_t2/RESULTS.md`, `src/` is unchanged, the "no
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
- this protocol and `TVP_SPEED_DESIGN.md`;
- the T2 harness: `t2_lib.src`, `t2_includes.inc`, `t2_fit.template.e`,
  `t2_anchor.template.e`, `t2_equiv.e`, `run_t2.ps1`, `analyze_t2.py`
  and its unit tests;
- the Phase C definitions it reuses (`tvp_conv_study/conv_lib.src`,
  `conv_chain.inc`, `results/summary.csv`, `FREEZE.sha256`);
- the shipped files whose behaviour defines arm S (`src/quaids.sdf`,
  `src/quaidstvp.src`, `src/quaidstvpkalman.src`, `src/quaidstvpmle.src`,
  `src/quaidstvpsmooth.src`, `src/quaidstvpfit.src`), plus
  `tests/quaidsfixtures.src`, `examples/example_data.src` and
  `sslib.pin.json`;
- the manifest script itself.

The pre-freeze calibration (seeds 7901-7910 only) is recorded in
`calibration/` with the harness. Calibration may set the budget and the
outer timeouts. It may not set the threshold or any gate. The freeze
commit precedes every study-seed simulation.

## 10. Outputs

In `dev/experiments/tvp_speed_t2/results/`:
- `runs.csv` (one row per timed fit), `cells.csv` (one row per cell with
  every gate and `r`), `load.csv` (per-job memory, CPU load and reference
  probe);
- `analysis.md`, generated by `analyze_t2.py`;
- `run_log.txt`, `run_state.json` and `gen/*.e`.

Per-job logs are gitignored and kept locally (Phase C/S0 convention).
`RESULTS.md` states the outcome per `n1`, plainly, including a failure.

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
independent review is a protocol edit before the freeze, recorded here.


- **P1.** The candidate (design Q1): BFGS (`algorithm = 1`,
  `switch = 0`), quaids-only, no repin.
- **P2.** The threshold: per-`n1` geometric mean of `r` at least 1.50 and
  no cell below 1.00, on CMLMT-call seconds. Alternative: evaluation-count
  ratio (load-free, but not what users wait for).
- **P3.** The grid: Phase C's design on fresh seeds 7001-7008/7001-7006/
  7001-7004, with `n1 = 4` conditional on memory (design Q5).
- **P4.** EA (the anchor) is binding for endpoints, and reported for
  speed (design Q6).
- **P5.** E1/E2 two-sided equivalence (B may not be "better" by more than
  `tol` either), so that "unchanged endpoints" means unchanged.
  Alternative: one-sided (B no worse), with improvements reported.
- **P6.** The 300-minute budget and the load controls of section 5.
