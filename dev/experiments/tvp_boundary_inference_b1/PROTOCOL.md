# TVP-AIDS Phase B1: bounded conditional-bootstrap feasibility pilot

**Status: FROZEN v1 (2026-10-23, Orca task `task_d5e36d358494`).** Freeze
hash and file hashes: `FREEZE.sha256` (see "Freeze"). The harness, seed
table and this protocol are committed locally before any study-cell
measurement. Any later change needs a documented amendment section here
and a new freeze hash.

This implements Phase B1 exactly as specified by
`../tvp_boundary_inference_b0/DECISION.md` (B0). It is private, dev-only
research. It changes no shipped source, public API, documentation,
example, package metadata, version, tag, SSLib install or earlier study
evidence (Q0, D0, P6, Phase C, D5, B0).

## Claims and non-claims

B1 is an implementation and cost pilot. It may show that the prespecified
conditional parametric-bootstrap profile-LR procedure runs reproducibly,
that its failure accounting is complete, and what it costs. It does
**not** produce, and its numbers must not be read as:

- a p-value, significance decision, confidence interval, test size,
  power, coverage or identification statement. The Monte Carlo tail
  fraction is labelled `pilotTailFraction`; with `B = 7` its steps are
  0.125 and it carries no inferential meaning;
- evidence that a boundary bootstrap is valid here. Covariance-component
  bootstrap behavior at a boundary requires separate validation (B0
  reference 4);
- unconditional evidence. Simulation conditions on one constrained-null
  period-1 smoothed state while refitting with the exact-diffuse
  likelihood (an improper diffuse prior cannot be sampled). This mismatch
  is deliberate and applies to every number;
- a speed claim. Timings are this machine's measured cost of this cell
  only;
- a statement about exact `Q = 0`. "Zero" means the recorded numerical
  floor `1e-12 * q_scale`, `q_scale = 0.1 * mean(diag(H))`.

## Evidence reviewed before design (no study-cell measurement)

- B0 `DECISION.md` (method, cell, B, fit ceiling, budget, gates, stop
  rules).
- Q0 (`../tvp_q_identification`): the reduced-parameter fit
  `_q0MLEFitReduced` is bit-identical to the shipped fit with nothing
  fixed; at `n1=2` seed 1001 one fitted element is boundary, three
  starts agree within 5e-12 LL, each fit takes about 2 s (20 iterations),
  and the gamma-group floor profile costs about 12 LL. Q0's study data
  for this seed were already generated and fitted by Q0 and Phase C; B1
  re-creates them through Q0's own frozen `q0_data.inc`/`q0_design.inc`.
- Phase C / D3 / D5: endpoint tolerance `tol = 1e-6 * nobs`.

## Pre-freeze development (non-study data only)

Before the freeze, only the Stage 6 fixture (n1=2, tobs 120, seed 7) and
a driver smoke run on the reserve dataset seed 1101 (n1=2, tobs 200,
oracle H; Q0/Phase C reserve) with smoke-only bootstrap seeds
(`seeds_smoke.csv`, one replicate per hypothesis) were run, with results
outside the repository. The study dataset (seed 1001) and the study seed
table were not fitted or simulated by B1 before the freeze. Smoke
observations are recorded under "Smoke" below; they are not study
evidence.

## Frozen design

### Cell and constants

| item | value |
|---|---|
| data | Phase C DGP, `n1=2`, `tobs=200`, data seed **1001** (Q0 stage A, first by position), Phase C true-Q scale 0.01 |
| H | oracle `2.5e-5 * eye(2)`, fixed (released-estimator scope) |
| Z | built once from the observed data (`q0_design.inc`) and held fixed in every replicate |
| `q_scale` | `0.1 * mean(diag(H))` = 2.5e-6 |
| floor | `1e-12 * q_scale`; sensitivity floor `1e-10 * q_scale` |
| groups | Q0 layout `[alpha (2) | gamma (3) | beta (2)]`; gamma = elements 3-5 |
| starts | free elements at `{0.1, 1, 10} * q_scale` (in that order); fixed elements at the floor |
| caps per start | CMLMT `maxIters = 500` (Q0 stage A), `maxTime = 2` minutes (Q0 equivalence gate) |
| `tol` | `1e-6 * tobs = 2e-4` total-LL units |
| floor tolerance | `|LR(1e-10) - LR(1e-12)| <= 2 * tol = 4e-4` |
| B | 7 per hypothesis (`seeds.csv`) |
| ceilings | 69 optimized fits; 45 minutes measurement wall clock |

### Hypotheses and statistic

`H0(all)`: every diagonal Q element at the floor (global). `H0(G_gamma)`:
the three gamma elements at the floor, alpha and beta free (gamma group).
`H1`: every element free and positive. `LR = max(0, 2 * (LL_H1 - LL_H0))`
with the same exact-diffuse filter likelihood, fixed H, positive-variance
transform, CMLMT settings and caps throughout. The global null has no free
element and is a likelihood evaluation, not an optimized fit.

### Arm endpoint and validity

A start is **valid** iff CMLMT `retcode == 0`, the total LL (re-evaluated
independently at the rebuilt full Q by `_convLL`) is finite, Q has
`k_states = 7` rows with no missing/NaN/Inf, every free element is
strictly positive, and every fixed element is returned exactly. GAUSS's
`_b1FitValid` and the analyzer each apply this rule; any disagreement is
an invalid start (replicate) or a stop (observed). The arm endpoint is
the valid start with the greatest LL (ties: earliest start). All start
rows are retained. The valid-start LL gap is a stop for the observed arms
(`> tol`: operationally unresolved) and a diagnostic only for replicate
arms.

### Observed job (`b1_obs.template.e`)

1. Global null LL at the 1e-12 and 1e-10 floors (evaluations).
2. Gamma-null constrained arm (3 starts).
3. Unrestricted arm (3 starts), shared by both hypotheses.
4. Gamma floor sensitivity: LL at the best gamma-null Q with the gamma
   elements set to the 1e-10 floor and the alpha/beta nuisance held at
   their fitted values (an evaluation; reoptimizing it would add fits
   beyond B0's 69-fit ceiling). The global floor check is exact (no
   nuisance).
5. The frozen smoother call `_b1SmoothState1` at each hypothesis's null
   Q (global: all-floor Q; gamma: best valid null Q): production
   exact-diffuse filter plus `_quaidsTVPSmoothFit`; its period-1 smoothed
   state `a1` is the fixed simulation initial state.

Observed fit count: 6.

### Simulator (`_b1Simulate`)

`a_1 = a1`; for `t = 2..T`, `a_t = a_{t-1} + sqrt(q0) .* z^s_{t-1}`;
`y_t = Z_t a_t + chol(H)' z^o_t` for `t = 1..T`, where `q0` is the
hypothesis's full null Q (fitted alpha/beta for gamma; floors throughout
for global). State draws `z^s` ((T-1) x 7) and observation draws `z^o`
(T x 2) come from two separate `rndCreateState("mrg32k3a", seed)`
streams, each consumed by one `rndn` call, with the state seed and
observation seed taken from `seeds.csv`. The global `rndseed` state is
neither read nor advanced. Simulated `y` is fitted directly (Z is not
recomputed from simulated shares).

### Replicate job (`b1_rep.template.e`)

Simulate, save `y` (for replay), then: global replicates evaluate the
all-floor null LL and fit the unrestricted arm (3 fits); gamma replicates
fit the gamma-null arm and the unrestricted arm (6 fits). Replicate fit
count: 7 x 3 + 7 x 6 = 63. Total plan: **69 optimized fits**, no retries,
no replacement replicates. The driver refuses to start a job that could
pass 69 fit starts.

### LR sign and clipping

`d = LL_H1 - LL_H0`. `d >= 0`: LR = 2d. `-tol <= d < 0`: LR clipped to 0,
counted, raw value retained. `d < -tol`: violation (null LL exceeds
alternative LL by more than tol): **stop**, observed or replicate.

### Replicate status

`TIMEOUT` (outer job timeout), `INVALID` (GAUSS error, incomplete job,
memory kill, non-finite null evaluation, an arm without a complete set of
3 start rows, a validity-flag disagreement, or an arm with no valid start
and no capped start), `CAPPED` (an arm with no valid start and at least
one start at `retcode` 2 or 11), `LR_VIOLATION`, otherwise `COMPLETE`. A
replicate with some capped starts but a valid endpoint in each arm is
`COMPLETE`; its capped-start count is reported. Failed replicates stay in
the denominator of every count and are never replaced.

### Replay

After the replicate jobs, `b1_replay.template.e` regenerates every
simulated dataset from its seed pair and compares it with the dataset the
replicate job fitted; any nonzero difference is a stop.

### Descriptive output

`pilotTailFraction = (1 + #{COMPLETE b: LR_b >= LR_obs}) / (n_COMPLETE + 1)`
per hypothesis, always reported with all status counts. Measured cost:
observed-job wall time, per-replicate wall time (mean and max) and per-fit
seconds. **B = 199 projection:** observed wall + 199 x mean (and max)
replicate wall per hypothesis, and `6 + 199 x 9 = 1797` optimized fits.

## Premeasurement gates (`run_b1.ps1` preflight)

1. `FREEZE.sha256` matches every frozen file; Q0's `q0_data.inc` and
   `q0_design.inc` and Phase C's `conv_lib.src` match their own studies'
   freezes; `git diff 50c9b63 HEAD` is empty over the frozen Q0, D0, P6,
   Phase C, D5 and B0 evidence directories and over `src`, `docs`,
   `examples`, `tests`, `scripts`, `package.json` and `sslib.pin.json`;
   HEAD equals the HEAD recorded at the first preflight and the tree is
   clean outside `results/`.
2. `scripts/verify_sslib_pin.ps1 -Strict` (SSLib v2.1.2).
3. Analyzer fixtures `test_analyze_b1.py`: success, invalid fit, capped
   fit, partial cap, timeout, clipped LR, LR violation, floor-sensitivity
   stop, observed start gap / no valid start / best-start disagreement,
   replay mismatch and missing replay, fit ceiling, validity-flag
   mismatch, incomplete observed job.
4. TVP Stage 6 `quaidstvpfit_test.e` ALL 30 and P5
   `quaidstvp_loglik_xcheck_test.e` ALL 12 CHECKS PASSED.
5. `b1_gates.e` (Stage 6 fixture, not the study cell): G1 unrestricted
   reduced fit and arm wrapper bit-identical to `quaidsTVPFit()` (Qfit
   difference 0, same retcode); G2 gamma group fixed at the floor
   returned exactly and CMLMT `Fct` equal to the independently evaluated
   LL exactly; G3 smoother call deterministic, LL equal to `_convLL`
   exactly, period-T smoothed state equal to the filtered state exactly;
   G4 zero-innovation fixture reproduces the constant state path and
   `y_t = Z_t a1` exactly; G5 seed replay byte-identical in memory and
   through save/load, observation seed leaves the state path unchanged,
   state seed leaves the observation draws unchanged, global RNG state
   untouched; G6 all-floor LL finite at both floors.

## Limits and stop rules

Strictly sequential, one GAUSS process at a time, under
`tests/gauss26_cfg_override`. Before every job: no other GAUSS
computation and at least 1 GB free physical memory (wait up to 10
minutes, else stop). During a job: working set capped at 6 GB (kill and
stop). Outer job timeouts: observed 900 s, replicate 900 s, replay 600 s,
each shortened to the remaining 45-minute budget; a budget kill is a
stop. The 45-minute clock starts after preflight and covers the observed,
replicate and replay jobs.

Stop B1 and report partial evidence (driver writes `STOP.txt` and runs the
final analysis on what exists) if any occurs: any preflight failure;
observed job GAUSS error, timeout or incomplete; observed global-null
evaluation not finite; either observed optimized arm with no valid start,
fewer than 3 start rows, a validity disagreement or a valid-start gap
`> tol`; GAUSS/analyzer best-start disagreement; an observed or replicate
LR violation; floor sensitivity `> 4e-4` for either hypothesis; more than
1 of 7 replicates for either hypothesis INVALID, CAPPED or TIMEOUT; any
replay mismatch or unreplayed simulated replicate; more than 69 fit
starts; the 45-minute budget; memory cap or memory wait; a second
host-memory kill after one documented restart (`-Resume`, recorded in
`run_log.txt`, budget clock unchanged).

## Acceptance

B1 succeeds as a **feasibility result only** if every gate passes, no stop
rule fires, at least 6 of 7 replicates are COMPLETE for each hypothesis,
every simulated replicate replays exactly, and failure accounting is
complete. Success authorizes a B2 calibration/size protocol decision. It
does not authorize a shipped inference routine.

## Outputs (`results/`)

Committed: `fits.csv`, `fitstarts.csv`, `fitq.csv`, `evals.csv`,
`floor.csv`, `init.csv`, `nullq.csv`, `sims.csv`, `replay.csv`,
`config.csv`, `gates.csv`, `jobs.csv`, `replicates.csv`, `summary.json`,
`run_log.txt`, `run_state.json`, `STOP.txt` (if any), `gen/*.e`.
Gitignored, kept locally: `logs/*.log`, `work/*.fmt`.

## Freeze

`run_b1.ps1 -Freeze` writes `FREEZE.sha256`: SHA-256 of each frozen file's
text with CR removed -- this file, `seeds.csv`, `b1_lib.src`,
`b1_includes.inc`, `b1_cell.inc`, `b1_gates.e`, `b1_obs.template.e`,
`b1_rep.template.e`, `b1_replay.template.e`, `run_b1.ps1`,
`analyze_b1.py`, `test_analyze_b1.py`. The freeze hash is the SHA-256 of
`FREEZE.sha256` computed the same way.

```powershell
powershell -ExecutionPolicy Bypass -File .\run_b1.ps1 -DryRun
powershell -ExecutionPolicy Bypass -File .\run_b1.ps1
```

## Smoke (pre-freeze, reserve data seed 1101, not study evidence)

One driver smoke run (`-Smoke`, results in the session scratchpad,
outside the repository) after two driver-only fixes (PowerShell 5.1
native-stderr handling around Python/git/pin calls; no GAUSS or analyzer
logic changed):

- preflight passed in 14 s (pin strict, fixtures 13/13, Stage 6 30/30,
  P5 12/12, gates G1-G6);
- observed job 9.3 s; every observed start valid; valid-start gaps
  3.3e-11 (gamma null) and 1.1e-12 (unrestricted); floor sensitivity
  |dLR| about 1.1e-6 (global) and 1.0e-6 (gamma), against 4e-4;
- one global and one gamma replicate COMPLETE (7.3 s and 10.4 s wall,
  15 optimized fits in all, mean 1.4 s and max 2.9 s per fit); both
  replayed exactly;
- a fitted free gamma-null element can sit below the floor (2.0e-21 <
  2.5e-18) and is still valid (strictly positive). This is reported, not
  corrected;
- the harness's own B = 199 projection from these two jobs was about 59
  minutes. That is a smoke figure, not B1 evidence.

No study setting was chosen or changed in response to smoke values.
