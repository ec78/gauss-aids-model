# TVP-AIDS Phase B1: results (feasibility pilot)

_Measured 2026-10-23 under the frozen protocol (`PROTOCOL.md`, freeze hash
`a0450e8e93583111f89300339bd81898f93e8d33a0526922441f84aea4afdca8`,
protocol commit `481ead8`, measurement HEAD `92a32f7`). Private dev-only
evidence. No p-value, size, coverage, identification or speed claim is
made or implied._

## Verdict

**B1 feasibility pilot: succeeded.** Every premeasurement gate passed, no
stop rule fired, 7 of 7 replicates were COMPLETE for each hypothesis, all 14
simulated datasets replayed byte-identically, every one of the 69 planned
optimized fits was attempted and completed with `retcode 0` and a valid
endpoint, and the run took 3.1 of its 45 minutes. Under B0 this authorizes a
**B2 calibration/size protocol decision**, not a shipped inference routine.

## Gates (preflight, 14 s)

| gate | result |
|---|---|
| frozen hashes, reused Q0/Phase C files, evidence unchanged since `50c9b63`, clean HEAD | pass |
| `verify_sslib_pin.ps1 -Strict` (SSLib v2.1.2) | pass |
| analyzer fixtures (`test_analyze_b1.py`) | ALL 13 CHECKS PASSED |
| Stage 6 `quaidstvpfit_test.e` / P5 `quaidstvp_loglik_xcheck_test.e` | 30/30, 12/12 |
| G1 unrestricted reduced fit and arm wrapper vs `quaidsTVPFit()` | Qfit difference 0, same retcode |
| G2 gamma fixed at floor | fixed elements exact, `Fct - LL = 0` |
| G3 smoother call | deterministic; LL equals `_convLL`; smoothed = filtered at T |
| G4 zero-innovation fixture | state and `y` differences 0 |
| G5 seed replay / stream separation / global RNG | all exact |
| G6 floor evaluations finite | pass |

Values: `results/gates.csv`.

## Observed cell (`n1=2`, tobs 200, seed 1001, oracle H)

| arm | starts valid | best start | best LL | valid-start gap |
|---|---|---|---|---|
| global null (evaluation, floor 1e-12 x q_scale) | n/a | n/a | 1489.8128854023 | n/a |
| gamma null (alpha, beta free) | 3/3 | 10x | 1492.7878105156 | 4.8e-12 |
| unrestricted | 3/3 | 0.1x | 1504.7988480358 | 5.0e-12 |

The unrestricted LL equals Q0's frozen `llhat` for this endpoint
(`1.5047988480357574e+03`) to the printed digit: an independent check that
B1 re-created Q0's data and fit exactly.

| hypothesis | observed LR | LR at 1e-10 floor | floor |dLR| (tol 4e-4) |
|---|---|---|---|
| global | 29.9719 | 29.9719 | 1.9e-7 |
| gamma | 24.0221 | 24.0221 | 9.7e-8 |

Neither observed LR was clipped. The gamma floor check holds the alpha/beta
nuisance at the fitted null values (protocol: evaluation, not a refit).

## Replicates (B = 7 per hypothesis)

| hypothesis | COMPLETE | INVALID / CAPPED / TIMEOUT / violation | clipped | replicate LR range | #LR_b >= LR_obs | pilotTailFraction |
|---|---|---|---|---|---|---|
| global | 7 | 0 / 0 / 0 / 0 | 0 | 0.26 - 9.40 | 0 | 0.125 |
| gamma | 7 | 0 / 0 / 0 / 0 | 0 | 0.31 - 2.62 | 0 | 0.125 |

`pilotTailFraction = 0.125` is the smallest value `B = 7` can produce. It is
a mechanical output, not a p-value: with seven conditional replicates it
says only that the observed LRs (which reflect the DGP's genuinely nonzero
true Q) lie above every simulated value here. Per-replicate rows:
`results/replicates.csv`; per-fit rows (rc, iterations, Fct, LL, validity,
free count, smallest free Q, fixed-element difference, seconds):
`results/fits.csv` and `results/fitq.csv`.

All 69 fits: `retcode 0`, 7-28 iterations, no capped start, every arm's
valid-start LL gap <= 2.0e-11. Fitted Q vectors regularly contain free
elements below the floor (unrestricted observed alpha_1 4.2e-22 to 9.2e-21;
1-5 elements below 1e-3 x q_scale per unrestricted replicate fit). They are
valid under the frozen rule (strictly positive) and are reported, not
altered.

## Measured cost and B = 199 projection

| item | measured |
|---|---|
| observed job | 10.5 s (6 fits) |
| global replicate job (3 fits + 1 evaluation) | mean 7.6 s, max 8.7 s |
| gamma replicate job (6 fits) | mean 9.7 s, max 11.0 s |
| per optimized fit | mean 1.56 s, max 3.21 s |
| replay job (14 datasets) | 1.3 s |
| measurement wall clock | 3.1 min of 45 |
| peak tgauss working set | 46 MB |

**B = 199 projection (this cell, this machine, one process):** about
**58 minutes** from mean replicate times (66 minutes from the maxima), and
`6 + 199 x 9 = 1797` optimized fits, for the two hypotheses together. Each
replicate pays a full GAUSS process start and source compilation; batching
replicates inside one process would lower this, but that is a harness
change for a later frozen protocol, not something B1 measured.

## Limitations (all apply to every number above)

1. **Conditional, not unconditional.** Simulation starts at one
   constrained-null period-1 smoothed state while refitting uses the exact
   diffuse likelihood. No size or calibration statement follows.
2. **One easy cell.** `n1=2`, tobs 200, one dataset seed, oracle H,
   fast-converging fits (no caps, no start disagreements). Boundary-heavy
   cells (Q0's P6 anchor: 726-1050 iterations per fit) could be one to two
   orders of magnitude more expensive and could fail the start-gap or
   failure-count rules; B1 does not test that.
3. **Data generated with nonzero Q.** The observed LRs are far from either
   null by construction (Q0 recorded the same group losses). B1 exercises
   the machinery under that design; it does not examine behavior when the
   null is true for the observed data.
4. **B = 7.** Tail fractions move in steps of 0.125; no tail probability is
   estimated.
5. **Fixed Z and H.** Z is built once from the observed shares (Stone
   index) and reused, and H is oracle and fixed, matching the released
   estimator's scope; simulated `y` are not share-constrained.
6. **Gamma floor check holds the nuisance fixed.** It bounds sensitivity of
   the evaluated null, not of a reoptimized null at the alternate floor.
7. **Near-zero, not zero.** "Null" means `1e-12 x q_scale`; both floors
   agree here to < 2e-7 LR.
8. **Bootstrap validity at a boundary is not established** (B0 reference 4).

## Is B2 justified?

**Yes, as a design decision only.** B1 met every acceptance condition, its
machinery is deterministic and replayable, and its measured cost
(about an hour for `B = 199` at this cell) is practical. What B1 cannot
answer is exactly what B2 is for: static-null (true `Q` at the floor)
simulations across several design seeds, a comparison of at least two
prespecified initial-state treatments, floor sensitivity with a reoptimized
nuisance, a Monte Carlo size target, and a cost check on at least one
boundary-heavy cell before committing to the full grid. A B2 protocol
should also decide, before measurement, whether to batch replicates per
GAUSS process (a harness-only change that would need its own equivalence
gate). Performance changes to the optimizer remain a separate track.

## Reproduction

```powershell
cd dev\experiments\tvp_boundary_inference_b1
powershell -ExecutionPolicy Bypass -File .\run_b1.ps1 -DryRun
powershell -ExecutionPolicy Bypass -File .\run_b1.ps1          # into a fresh results\
python -I analyze_b1.py --results results --mode final
```

Logs (`results/logs`) and binary replay files (`results/work`) are
gitignored and kept locally.
