# TVP-AIDS Phase B2: frozen calibration/size protocol (plan B)

**Status: FROZEN v1 (2026-10-23, Orca task `task_10659cf7524f`).** Derived
from `DESIGN.md` (design commit `16acfa0`) after the owner approved decisions
D1-D10 **exactly as recommended there**. Freeze: `FREEZE.sha256` lists the
SHA-256 (UTF-8 text, CR removed) of every frozen file; the freeze hash is the
SHA-256 of `FREEZE.sha256` computed the same way. Both are checked by
`run_b2.ps1` (PowerShell) and independently by `python -I
verify_b2_freeze.py`. The protocol, harness and seed table are committed
locally before any study measurement. Any later change needs a dated
amendment section here and a new freeze hash.

Private, dev-only research. Nothing here changes shipped source, public API,
documentation, examples, tests, package metadata, version, tags, the SSLib
install or earlier evidence (B0, B1, Q0, D0, P6, Phase C, D5).

**What this task authorizes and runs: stage S0 only.** S1, S2 and cell K are
implemented and frozen but **hard-locked**: `run_b2.ps1` refuses each unless
a committed `AUTHORIZATION.txt` holds the line `AUTHORIZE B2 S1` (or `S2`,
`K`). That file does not exist at freeze time. Each later stage needs a
separate, explicit owner authorization.

## Owner decisions (approved 2026-10-23, as recommended)

| decision | approved value |
|---|---|
| D1 plan size | **plan B**: D = 4 E designs, R = 100 outer replicates per (design, hypothesis), S1 = 25, KR = 1 |
| D2 gamma-null nuisance truth | Phase C truth: alpha `1e-7`, beta `1e-6`, gamma exactly 0 (cell E) |
| D3 null variances in the DGP | exactly zero where the null says zero; the statistic uses the `1e-12 * q_scale` floor |
| D4 initial-state treatments | I1 production (B1 smoothed-state rule) + I2 smoothed-posterior draw in the INV-E/INV-F gates; stop and redesign on failure |
| D5 global-null warp draws | skipped (F2 + INV gates) |
| D6 advance criterion | pooled gamma Clopper-Pearson 95% upper bound at alpha 0.05 in [0.05, 0.10], plus `DESIGN.md` section 13 |
| D7 cell K and caps | P6 anchor (`quaidsExampleData(500, 204)`, first 4 goods), 2000 iterations / 15 min per start, KR = 1 |
| D8 batching | **M = 1** (one replicate, or one K arm, per GAUSS process). No batching path is implemented; no batching gate runs |
| D9 budgets | E 360 min, K 300 min; separate sessions allowed |
| D10 failure policy | LR violations counted inside the failure budget; 1-of-25 S1 and 2% overall thresholds (`DESIGN.md` section 10) |

### Accounting clarification (coordinator ruling, 2026-10-23, before freeze)

`DESIGN.md` places INV-F (90 fits) in S0, but its I1 reference members (slot 1,
`r = 1..10`: the global outer replicates and the gamma outer replicates with
their I1 warp draws) are S1 grid jobs in the fit formula. Ruling: **S0 runs
exactly those 50 slot-1 `r = 1..10` reference jobs** (10 each of `gout`,
`mout`, `mwarp`, `gcrn`, `mcrn`) with the frozen S1 job templates and seeds,
solely to evaluate INV-F. Their 180 grid fits plus the 90 I2 fits (270) and
their wall time count inside the frozen E ceilings (6,390 fits, 360 min).
Their rows are immutable and reusable: a later S1 **reuses** them and the
driver refuses to rerun any job id already in `jobs.csv`, so the plan total
stays exactly 6,390. During S0 no LR level, p value, rejection rate or other
inferential quantity is computed for any decision or written to an output
table; S0 uses only statuses, `|LR_I2 - LR_I1|` (INV-F) and `|dLL|` (INV-E).

## Frozen constants

| item | cell E (calibration) | cell K (cost/failure only) |
|---|---|---|
| Z / data rule | Phase C DGP through Q0's frozen `q0_data.inc`/`q0_design.inc` (mode 1, `n1 = 2`, tobs 200, oracle H, true-Q scale 0.01) | Q0 ANCHOR rule: mode 2, `quaidsExampleData(500, 204)`, `n1 = 3`, 12 states, static H |
| design seeds (slot) | 1001, 1002, 1003, 1004 (slots 1-4, by position) | 204 (slot 1) |
| H | oracle `2.5e-5 * eye(2)`, fixed | static H from the homogeneous LA-AIDS fit, fixed |
| `q_scale`, floor, alt floor | `0.1 * mean(diag(H))`; `1e-12 * q_scale`; `1e-10 * q_scale` | same rules |
| tol / LR tolerance | `2e-4` / `4e-4` | `5e-4` / `1e-3` |
| starts | free elements `{0.1, 1, 10} * q_scale` in that order; fixed elements at the floor | same |
| caps per start | CMLMT `maxIters 500`, `maxTime 2` min | `maxIters 2000`, `maxTime 15` min |
| outer job timeout | 900 s (replay 600 s) | 3,300 s per arm job |
| fit ceiling (driver refuses beyond) | **6,390** | **18** |
| wall ceiling (accumulated over sessions) | **360 min** | **300 min** |
| N0 (global null DGP) | Q exactly 0; initial state `_convState0(2)` | Q exactly 0; initial state = K observed all-floor period-1 smoothed state |
| Ngamma (gamma null DGP) | alpha `1e-7`, gamma 0, beta `1e-6`; initial state as N0 | alpha/beta from the K observed gamma-null fit, gamma 0; initial state as N0 |
| INV-E / INV-F size | slot 1, NINV = 10 datasets per hypothesis / NCRN = 10 pairs per hypothesis | n/a |

Group layout `[alpha (n1) | gamma (n1(n1+1)/2) | beta (n1)]`. Memory and
process rules as B1: one GAUSS process at a time under
`tests/gauss26_cfg_override`, >= 1 GB free before each job (wait <= 10 min),
6 GB working-set cap, one documented restart (`-Resume`) after a host-memory
kill.

## Hypotheses, statistic, endpoints, statuses

Unchanged from B1 (`DESIGN.md` section 6): `LR = max(0, 2 * (LL_H1 - LL_H0))`
with the exact-diffuse filter, fixed H, positive-variance transform, the
three-start best-valid rule and B1's validity rule (GAUSS `_b2FitValid` and
the analyzer each apply it; disagreement makes the replicate INVALID).
`d = LL_H1 - LL_H0`: `d >= 0` -> `2d`; `-tol <= d < 0` -> 0, counted, raw
kept; `d < -tol` -> `LR_VIOLATION`. The global null is an evaluation.

Replicate statuses (outer, warp and INV-F I2 rows separately): `COMPLETE`,
`INVALID` (GAUSS error, incomplete job, memory kill, non-finite null
evaluation, an arm without 3 start rows, a validity-flag mismatch, an arm with
no valid and no capped start, an unavailable I2 draw, or a warp/I2 job whose
saved input the outer job did not produce), `CAPPED` (an arm with no valid
start and at least one start at rc 2 or 11), `TIMEOUT`, `LR_VIOLATION`,
`REPLAY_MISMATCH` (its regenerated dataset differs), `NOT_RUN` (planned, not
reached). Every planned replicate is a row; nothing is retried or replaced.

## Jobs and RNG (as `DESIGN.md` sections 7-9)

Seeds: `seed = 70,000,000 + cell*1,000,000 + slot*100,000 + hyp*10,000 +
stream*1,000 + r` (streams 1 outer_state, 2 outer_obs, 3 boot_state, 4
boot_obs, 5 init_draw), one `rndCreateState("mrg32k3a", seed)` per stream, one
fixed-shape `rndn` call, global `rndseed` never read or advanced. Frozen table:
`seeds.csv` (802 rows: E slots 1-4 x 2 hypotheses x r 1..100, K slot 1 x 2 x
r 1), generated by `python -I b2_budget.py --plan B --write-seeds seeds.csv`;
`seeds.csv` SHA-256 `23e4c9331a44abd8fd4501f97ee41d0f3773386c3fea2f2715d3186f4e77da01`.
Pre-freeze smoke table `seeds_smoke.csv` (reserve design 1101, slot 9, E r 1..3,
K r 1, same rule); `seeds_smoke.csv` SHA-256 `11d3fd47ea0f467c83f77a3576a12188e358f95bc8021944c468b016087e9014`.
Every analyzer pass checks every simulated dataset and draw against the rule.

| job (template) | content | fits |
|---|---|---|
| `inve-s1` (`b2_inve`) | INV-E, 0 fits | 0 |
| `gout-sD-rR` (`b2_gout`) | N0 outer y (outer streams), all-floor LL at 1e-12 and 1e-10, unrestricted arm; for slot 1 `r <= 10` also the frozen smoother at the all-floor Q, saving (a1, P1) | 3 |
| `mout-sD-rR` (`b2_mout`) | Ngamma outer y, gamma-null arm, unrestricted arm, for `r <= 25` the reoptimized floor arm (gamma at 1e-10); frozen smoother at the best null Q, saving theta_hat, a1 (I1), P1 | 6 (+3) |
| `mwarp-sD-rR` (`b2_mwarp`) | warp y* from (theta_hat, I1 a1) with the boot streams, both arms; not run if `mout` saved no theta_hat | 6 |
| `gcrn-s1-rR`, `mcrn-s1-rR` (`b2_crn`) | INV-F I2 members (`r <= 10`), see below | 3, 6 |
| `replay-<stage>-cC-sD` (`b2_replay`) | regenerate every dataset of the stage and design from its seeds and saved inputs; compare | 0 |
| K: `k-obs`, `k-obs-h2-a1`, `k-obs-h0-a2`, `k-obs-h2-a3`, `k-sim-h{1,2}-r1`, `k-rep-h1-r1-a2`, `k-rep-h2-r1-a{1,2}`, replay | observed evaluation + smoother (aStar), observed gamma-null / unrestricted / reoptimized-floor arms, null datasets, replicate arms, one arm per job | 18 |

## Stage S0 (this task)

S0 = preflight gates + measurement + S0 gate evaluation, in one session.

**Preflight (every session, before measurement):**

1. `FREEZE.sha256` matches every frozen file; `verify_b2_freeze.py` passes
   (manifest set, hashes, `seeds.csv` equal to the seed rule row by row,
   seed hashes above); `seeds.csv` byte-equal to a fresh `b2_budget.py --plan
   B --write-seeds`.
2. Reused files equal their own studies' freezes: Q0 `q0_data.inc`,
   `q0_design.inc`; Phase C `conv_lib.src`; B1 `b1_lib.src` (read by gate G7).
3. Protected paths: every path changed since the design commit `16acfa0`
   (committed or not) lies under this directory or is `PROJECT_STATUS.md`;
   working tree clean outside `results/`.
4. `scripts/verify_sslib_pin.ps1 -Strict`.
5. `test_analyze_b2.py`, `test_b2_budget.py`, `test_run_b2_guards.ps1`: ALL
   CHECKS PASSED.
6. Stage 6 `quaidstvpfit_test.e` ALL 30 and P5
   `quaidstvp_loglik_xcheck_test.e` ALL 12 CHECKS PASSED.
7. `b2_gates.e` (Stage 6 fixture only): B1 gates G1-G6 re-run on the copied
   harness, G7 copy fidelity (B1's `b1_lib.src` vs `b2_lib.src`: arm endpoint,
   smoother, simulator bit-identical), G8 I2-draw and shift helpers.

**Measurement (E clock starts here):** `inve-s1`; then for `r = 1..10`:
`gout`, `mout`, `mwarp`, `gcrn`, `mcrn` (analyzer check after every job);
then `replay-S0-c1-s1`.

**S0 gate (analyzer `--mode gate`):** every S0 replicate run (no NOT_RUN),
every dataset replayed exactly, no stop rule fired (fit/wall ceilings,
failure budget applied to the S1 rows that exist, floor checks, seed/design
consistency, no rerun), INV-E and INV-F pass.

- **INV-E** (0 fits). For slot 1 and `r = 1..10` per hypothesis: regenerate
  the outer y exactly as the outer job does (the analyzer checks the sums
  equal the outer job's); run the frozen smoother at the floor version of the
  hypothesis's true null (global: all elements at the 1e-12 floor; gamma:
  Ngamma truth with gamma at the 1e-12 floor) giving (a1, P1); draw the I2
  state d (init_draw stream); evaluate the exact-diffuse LL at three fixed Q
  (all-floor; Ngamma truth with gamma at the floor; interior Phase C truth
  `_convTrueQ(2, 0.01)`) for y and y + X c with c in {d - a1, aStar - a1,
  0.1 e_j (j = 1..7)}: 2 x 10 x 3 x 9 = 540 comparisons. **Pass iff every
  `|dLL| <= 1e-7`** (finite), all 540 rows present, all 20 draws available.
- **INV-F** (90 I2 fits + the 50 reference jobs). For slot 1, `r = 1..10`.
  Global: the I2 member regenerates the N0 outer y with the same outer
  streams and initial state d, a draw from N(a1, P1) of the frozen smoother at
  the all-floor Q on the I1 outer y (init_draw stream); I1 member = the global
  outer replicate (initial state aStar). Gamma: the I2 member regenerates the
  warp y* with the same boot streams and initial state d from N(a1, P1) of the
  frozen smoother at theta_hat on the outer y; I1 member = the warp draw
  (initial state a1). **Pass iff every pair has the same status and, when both
  are COMPLETE, `|LR_I2 - LR_I1| <= 4e-4`.** A pair with the same non-COMPLETE
  status passes INV-F and counts in the S1 failure budget.

**S0 stop:** any preflight failure, INV-E or INV-F failure, replay mismatch
or unreplayed dataset, ceiling, memory cap/wait, second host kill, seed or
design inconsistency, attempted rerun, or a failure-budget/floor stop rule on
the S0 rows. A stop writes `results/STOP.txt`, runs the partial analysis and
locks the E track (`run_b2.ps1` then refuses every E stage). INV-E/INV-F
failure means F1's premise fails in this implementation: B2 stops for owner
redesign (`DESIGN.md` section 8). Thresholds are never relaxed and failed
scientific outcomes are never retried; an ordinary implementation defect may
be fixed only with a dated amendment, a new freeze and a documented
deterministic rerun into a fresh results directory, keeping the failed run.

**What a passed S0 licenses:** only asking the owner for an explicit S1
authorization. It is not a calibration, size, p-value, coverage,
identification or speed result.

## Stages S1, S2, K (frozen, locked; not run in this task)

`DESIGN.md` section 10 as approved: S1 runs `r = 1..25` for every design and
hypothesis (reusing the S0 slot-1 jobs), replay per design, then the
**checkpoint**: S2 is re-projected from the measured S0+S1 job walls (mean
wall per job type -- the S1 `mout` mean includes its floor arm, so this
overstates S2 -- plus replay seconds per dataset and the session's measured
driver overhead per job); if the mean-based projection exceeds the remaining
E wall budget, stop (owner decides; R is never reduced); the max-based figure
is recorded. S2 runs `r = 26..100` and replays. K runs as its own session
after a passed S1 checkpoint (one arm per job). Stop rules: any replay
mismatch or unreplayed dataset; the fit or wall ceiling; memory; for any
(design, hypothesis) more than 1 of the 25 S1 outer, or more than 1 of the 25
S1 warp, replicates non-COMPLETE; per hypothesis a 9th non-COMPLETE outer or a
9th non-COMPLETE warp replicate over S1 + S2 (counted separately); more than 2
of the 100 gamma floor checks material (a reoptimized arm with no valid start
is not evaluable and counts as material) or any global floor check material
(`|dLR| > 4e-4`); K: an observed arm with no valid start, a valid-start gap
`> 5e-4` (gamma-null and unrestricted arms), a material K floor check
(`> 1e-3`) or a non-COMPLETE K replicate (stops K only). LR violations are
counted, not stopped on. The size/law tables (`size.csv`, `law.csv`, labels
`warpSizeEstimate`, `nullLawQuantile`) are produced only by the S2 final
analysis; section 13 of `DESIGN.md` is applied mechanically after S2 and K.

## Implementation rulings fixed at freeze

1. **I2 square root.** Pre-freeze finding on the Stage 6 fixture: the frozen
   smoother's `P_{1|T}` (`_quaidsTVPSmoothFit` page 1) is numerically rank
   `n1` = 2 (two eigenvalues ~1e-5; five at +-1e-21), so `chol` fails. The I2
   draw uses the symmetric PSD square root, `d = a1 + V (sqrt(max(ev, 0)) .*
   z)`, which is an exact draw from N(a1, P1) for PSD P1; every draw records
   (min ev, max ev, #ev > 1e-12 max ev). Consequence: the I2 perturbation
   lies in a low-rank subspace. INV-E's unit shifts and `aStar - a1` cover all
   directions, so F1 is still tested in every direction. Whether SSLib's
   diffuse-period smoother covariance is complete is not investigated here
   (no SSLib or `src/` change) and is reported as a limitation.
2. INV-E evaluates three fixed Q for both hypotheses (above); the "true
   null" Q has its zero elements at the 1e-12 floor (the statistic's floor).
3. A warp or I2 job whose input the outer job did not save is not run; the
   analyzer records it INVALID ("saved no ... input"), never NOT_RUN.
4. Wall clock: per track, accumulated over sessions from each session's
   measurement start (after preflight) to its end, job walls plus driver time;
   every job's outer timeout is `min(frozen timeout, remaining)`.
5. The failure budgets count outer and warp replicates separately; INV-F I2
   rows are gate rows and are not counted.

## Outputs (`results/`)

Driver-extracted: `fits.csv`, `fitstarts.csv`, `fitq.csv`, `evals.csv`,
`sims.csv`, `init.csv`, `nullq.csv`, `draws.csv`, `invsim.csv`,
`invdraw.csv`, `inve.csv`, `replay.csv`, `design.csv`, `gates.csv`,
`jobs.csv`, `run_log.txt`, `run_state.json`, `STOP.txt` (if any), `gen/*.e`,
`logs/*.log`. Analyzer: `outer.csv`, `warp.csv`, `crn.csv`, `floor.csv`,
`inv.csv`, `summary_<stage>.json`, `checkpoint_S1.json` (S1), `size.csv` and
`law.csv` (S2 only), `k_reps.csv` (K). Before S2 the replicate and floor
tables carry statuses, gaps, caps, iterations, walls and `|dLR|` only, no LR
levels. Kept locally, gitignored: `results/work/` (binary datasets).

## Non-claims

B2 makes **no** public p-value, size, power, coverage, identification or
speed claim. Everything is conditional on fixed Z and fixed oracle/static H,
`n1 = 2`, tobs 200, four Phase C designs (plus one cost-only anchor), the
near-zero floor statistic, the warp-speed approximation, and this machine's
timings. Nothing is said about estimated H, Z rebuilt from simulated shares,
`n1 >= 3` calibration, alpha/beta group tests or multiple testing. S0
evidence is gate evidence only.

## Pre-freeze development (non-study data only)

Before the freeze only the Stage 6 fixture (`b2_gates.e`, P1 rank finding)
and driver smoke runs on the reserve design 1101 (slot 9, `seeds_smoke.csv`,
results outside the repository) were run. No study design seed (1001-1004,
204) was simulated or fitted by B2 before the freeze. Smoke observations:
section "Smoke" below. No setting was chosen in response to a smoke value.

## Smoke (pre-freeze, reserve design 1101, slot 9, not study evidence)

Plan "smoke" (R 3, S1 2, NCRN 2, NINV 2, KR 1; K job templates run on the
reserve E design), results in the session scratchpad outside the repository,
2026-10-23:

- `b2_gates.e` on the Stage 6 fixture: G1-G7 passed first time; G8 found
  that `chol` fails on the smoother's rank-2 `P_{1|T}` (implementation
  ruling 1), fixed with the PSD square root before any smoke job; then
  G1-G8 PASS.
- Smoke 1: S0 passed (INV-E 108 comparisons, max `|dLL|` 2.3e-12; INV-F 4/4,
  max `|dLR|` 9.1e-12; 10/10 exact replays; 54 smoke fits). Its S1 session
  then stopped at preflight with "frozen file run_b2.ps1 changed" (a driver
  edit after the provisional freeze: the committed `preflight.csv` record),
  which correctly locked that smoke E track (negative control of the hash
  gate and the stop lock).
- Smoke 2 (fresh directory, re-frozen): S0 and S1 with checkpoint passed
  (S1 reused all S0 jobs, 0 reruns). Claude Code's host-memory-pressure
  reaper then killed the driver at the start of smoke S2 (a harness
  interruption, not a GAUSS memory-cap kill or a gate failure; no orphan
  process; 2.0 GB free afterwards). With coordinator approval for one rerun,
  smoke 3 copied that state and continued S2 with `-Resume` (the documented
  one-restart path), then K: S2 passed (69 = smoke ceiling 69 fits, 13/13
  exact replays, `size.csv`/`law.csv` written); K passed (18/18 fits, observed
  valid-start gaps <= 3.3e-11, both K replicates COMPLETE, 15/15 exact
  replays). Preflight passed in every session (pin strict, fixtures 21/21,
  budget 15/15, guards 14/14, Stage 6 30/30, P5 12/12, gates G1-G8).
- Smoke walls (this machine): `gout` 5-12 s, `mout` 12-15 s, `mwarp` 9-17 s,
  I2 jobs 5-11 s, INV-E 2 s (smoke size), K arm jobs 5-11 s on reserve data.

No setting was chosen or changed in response to a smoke value.

## Running

```powershell
python -I verify_b2_freeze.py
powershell -ExecutionPolicy Bypass -File .\run_b2.ps1 -Stage S0 -DryRun
powershell -ExecutionPolicy Bypass -File .\run_b2.ps1 -Stage S0
```
