# TVP-AIDS Phase B2: calibration/size protocol design and owner decision gate

**Status: APPROVED v1 (owner approval of D1-D10 exactly as recommended in
section 12, recorded 2026-10-23, Orca task `task_10659cf7524f`); frozen
protocol in `PROTOCOL.md`.** Drafted as v0 in task `task_e6d82ff1c6b7`
(commit `16acfa0`). The design text below is unchanged except this status
block and the accounting note in section 10. This is a private, dev-only
design document. It changes no shipped source, API, public documentation,
example, package metadata, version, SSLib install or earlier evidence (B0,
B1, Q0, D0, P6, Phase C, D5). No GAUSS fit, simulation, calibration or sweep
was run to write it. Every cost figure below is derived arithmetically from
committed B1 and Q0 rows by `b2_budget.py` (`budget.md`, `budget.json`).

**Approval record.** D1 plan B (D 4, R 100, S1 25, KR 1); D2 Phase C nuisance
truth; D3 exact-zero null variances, statistic on the 1e-12 floor; D4 I1
production + I2 in the INV gates, stop and redesign on failure; D5 no
global-null warp draws; D6 pooled gamma CP upper bound at 0.05 in
[0.05, 0.10] plus section 13; D7 P6 anchor, 2000 iterations / 15 min, KR 1;
D8 M = 1 (no batching path or gate); D9 E 360 min, K 300 min, separate
sessions; D10 LR violations inside the failure budget, 1-of-25 S1 and 2%
overall thresholds. Approval authorizes freezing the protocol and running
**S0 only**; S1, S2 and K each need a later explicit authorization.

## 1. Feasibility, calibration and inferential validation

| stage | question | evidence that answers it | status |
|---|---|---|---|
| **feasibility** (B1) | Does the conditional bootstrap profile-LR procedure run deterministically, replay exactly, account for every failure, and at what cost? | gates, replay, status counts, timings on one cell | **done**: 69/69 fits valid, 14/14 replays exact, 3.1 of 45 min |
| **calibration** (B2, this design) | When the null is *true by construction*, does the prespecified procedure reject at about its nominal rate on designs that resemble the released estimator's scope, and does it stay operationally reliable on a boundary-heavy design? | known-truth null DGPs over several design seeds, Monte Carlo size with stated resolution, initial-state invariance, reoptimized floor checks, failure rates, cost | design only |
| **inferential validation** (B3/B4 and later) | Is a public, opt-in inference result defensible: more groups, multiplicity semantics, estimated H, data-dependent Z, `n1 >= 3`, power, documentation? | B2 pass plus separately frozen studies | not started; B2 cannot supply it |

A B2 pass makes calibration claims only inside the private study, only
conditional on fixed Z and fixed H, only for the cells measured, and only at
the stated Monte Carlo resolution. It authorizes the next design decision
(B3), never a public p-value, size, coverage, identification or speed claim.

## 2. What B1 leaves open (inputs to this design)

From `../tvp_boundary_inference_b1/RESULTS.md` (limitations 1-8):

1. simulation conditioned on one constrained-null smoothed state (initial-state
   treatment);
2. one easy cell, no boundary-heavy cost or failure evidence;
3. observed data generated with nonzero Q, so nothing was learned with a true
   null;
4. `B = 7`, no tail-probability resolution;
5. fixed Z and H (kept as scope here, see non-claims);
6. gamma floor check held the nuisance fixed (not reoptimized);
7. near-zero floor, not exact zero;
8. bootstrap validity at a boundary not established.

B2 addresses 1, 2, 3, 4, 6, 7 and the calibration side of 8. Item 5 stays a
non-claim.

## 3. Two structural facts the design uses (to be verified, not assumed)

**F1. Initial-state invariance of the exact-diffuse LR.** In the TVP-AIDS
state space every state is a random walk (`T = I`, `c = 0`, `d = 0`) with
exact diffuse initialization of all states
(`src/quaidstvpkalman.src`, `_quaidsTVPKalmanFit`, `init_diffTVP`). The
simulator gives `y_t = Z_t a_1 + Z_t * sum_{s<t} eta_s + eps_t`, so changing
the simulation initial state from `a_1` to `a_1 + c` changes every dataset
by `X c` (X = the stacked `Z_t`, fixed). The exact diffuse log-likelihood is,
up to a constant not involving y, the restricted (marginal) likelihood of y
after integrating `a_1` with a flat prior [5, 6]; it depends on y only through
GLS residuals, which are invariant to `y -> y + X c` when Z is fixed and X has
full column rank. Hence, in exact arithmetic, both arms' maximized LL and the
LR are **identical for every initial state**, under any null and Q. If this
holds numerically, B1's conditional-smoothed-state limitation is vacuous for
the LR law (all initial-state treatments give the same law); if it fails, the
premise is wrong somewhere and B2 must stop and be redesigned. B2 therefore
tests it directly (gates INV-E, INV-F) instead of spending a second full
replicate grid on a second treatment.

**F2. Global-null pivotality.** Under `H0(all)` with H fixed and Z fixed, Q is
fully specified (floor) and, by F1, the initial state does not matter, so the
LR law has **no unknown parameter**: the parametric bootstrap draws come from
the exact null law, and the bootstrap test is a Monte Carlo test whose size is
exact by construction when `alpha * (B + 1)` is an integer [7], conditional on
(Z, H) and on the optimizer returning the same endpoints. Under `H0(gamma)` the
law depends on the alpha/beta Q nuisance, which the bootstrap replaces by its
estimate. **Calibration risk therefore lives in the gamma null** (and in
optimizer failure, plus the excluded Z/H estimation). B2 measures size for the
gamma null and measures the null law, failure rates and the F1 premise for the
global null.

## 4. Cells and constants

| item | cell E (easy, calibration) | cell K (boundary-heavy, cost/failure only) |
|---|---|---|
| data rule for Z | Phase C DGP via Q0's frozen `q0_data.inc`/`q0_design.inc` | P6 anchor: `quaidsExampleData(500, 204)`, first 4 goods (Q0 ANCHOR rule) |
| design seeds (by position, not outcome) | 1001, 1002, 1003, 1004 (Phase C `n1=2` study seeds, all admissible) | 204 |
| `n1`, `k_states`, tobs | 2, 7, 200 | 3, 12, 500 |
| H (fixed) | oracle `2.5e-5 * eye(2)` | anchor static H (example-14 rule), held fixed |
| `q_scale`, floor, alternate floor | `0.1*mean(diag(H))`; `1e-12*q_scale`; `1e-10*q_scale` | same rules on the anchor H |
| `tol` (total LL) / floor tolerance (LR) | `1e-6*200 = 2e-4` / `4e-4` | `1e-6*500 = 5e-4` / `1e-3` |
| starts | free elements at `{0.1, 1, 10}*q_scale`, in that order; fixed at the floor | same |
| caps per start | CMLMT `maxIters 500`, `maxTime 2 min` (B1) | `maxIters 2000` (Q0 ANCHOR), `maxTime 15 min` (**owner decision D7**; B1's 2 min would cap every Q0 anchor fit, which took 490-643 s) |
| role | calibration estimands (section 7) | cost, cap, start-gap and failure evidence; no calibration estimand |

Group layout is Q0's `[alpha (n1) | gamma (n1(n1+1)/2) | beta (n1)]`.

## 5. Null data-generating designs (truth known by construction)

Variances in the DGP are **exactly zero** where the null says zero (owner
decision D3). The statistic still uses the `1e-12*q_scale` floor; the
reoptimized floor check (section 8) bounds that difference.

| DGP | Q in the DGP | initial state `a*` | used for |
|---|---|---|---|
| **N0 (true static / global null)** | all elements 0 | `_convState0(2)` (Phase C truth) for E; anchor all-floor smoothed state for K | outer datasets for `H0(all)` |
| **Ngamma (gamma null)** | gamma elements 0; alpha `qs*1e-5 = 1e-7`, beta `qs*1e-4 = 1e-6` (Phase C `_convTrueQ(2, 0.01)` with gamma zeroed) for E; for K, alpha/beta from the K observed gamma-null fit (no known truth exists there) | as N0 | outer datasets for `H0(gamma)` |

By F1, `a*` affects no LR value; it is fixed only so datasets are fully
specified. The Ngamma nuisance is a known truth (owner decision D2). A second
nuisance level with alpha at zero (the Andrews [4] boundary-nuisance case) is
in plan C only.

## 6. Hypotheses, statistic and endpoints (unchanged from B1)

`H0(all)`, `H0(gamma)`, `H1`; `LR = max(0, 2*(LL_H1 - LL_H0))`; same
exact-diffuse filter, fixed H, positive-variance transform, CMLMT settings and
three-start **best-valid** rule: a start is valid iff `retcode == 0`, LL
(re-evaluated by `_convLL`) finite, Q has `k_states` finite rows, every free
element strictly positive and every fixed element returned exactly; the arm
endpoint is the valid start with greatest LL (ties: earliest start); all start
rows retained; the valid-start gap is a diagnostic in replicate arms and is
reported as a distribution. `d = LL_H1 - LL_H0`: `d >= 0` -> `LR = 2d`;
`-tol <= d < 0` -> clipped to 0, counted, raw kept; `d < -tol` ->
`LR_VIOLATION` (a failure status, counted in the failure budget, section 10).
The global null is an evaluation, not an optimized fit.

## 7. Calibration estimands and Monte Carlo design

For design `d` and replicate `r = 1..R`:

- **Global null (E):** generate `y_{d,r}` from N0; LR^{all}_{d,r}. Report the
  null law per design: quantiles 0.50/0.90/0.95/0.99 with binomial
  order-statistic 95% intervals, mass at zero (clipped or `d < 2e-12`), and
  per-design differences (descriptive). No warp draws (F2; owner decision D5).
- **Gamma null (E), warp-speed size [8]:** generate `y_{d,r}` from Ngamma; fit
  both arms -> `LR_{d,r}` and the null endpoint `theta_hat_{d,r}`. Then
  generate one bootstrap dataset `y*_{d,r}` from (`theta_hat_{d,r}`, gamma at
  the floor, initial state from treatment I1) with the bootstrap streams; fit
  both arms -> `LR*_{d,r}`. With `n*_d` the number of COMPLETE warp draws in
  design d:

  ```text
  p_{d,r} = (1 + #{s COMPLETE: LR*_{d,s} >= LR_{d,r}}) / (n*_d + 1)
  reject_{d,r}(alpha) = 1{p_{d,r} <= alpha},  alpha in {0.05, 0.10}
  size_d(alpha) = mean_r reject_{d,r}(alpha) over COMPLETE outer r
  size_pool(alpha) = mean_d size_d(alpha)       (equal weight; equal R)
  ```

  Reported with Clopper-Pearson 95% intervals and failure bounds: a
  non-COMPLETE outer replicate counted as reject (upper bound) and as
  non-reject (lower bound). Also reported: the two-sample comparison of
  `{LR_{d,r}}` (true law at the true nuisance) with `{LR*_{d,r}}` (bootstrap
  law at estimated nuisance) as quantile differences and the KS distance,
  descriptive only.
- **Warp-speed caveat:** warp-speed estimates the size of the bootstrap test
  as `B -> infinity` under regularity conditions [8]; its rejections share one
  bootstrap pool, so binomial intervals are approximate. A full double loop is
  outside B2 (it would be about `R*B*6` fits; see section 13, plan C note).

**Resolution (from `budget.md`).** Pooled R per hypothesis = `D*R`.

| plan | pooled R | CP 95% interval at the nominal count, alpha 0.05 | P(pass) if true size is 0.01 / 0.025 / 0.05 / 0.075 / 0.10 |
|---|---|---|---|
| A | 100 | [0.016, 0.113] | 0.631 / 0.814 / 0.430 / 0.122 / 0.024 |
| **B** | **400** | **[0.031, 0.076]** | **0.001 / 0.302 / 0.950 / 0.398 / 0.023** |
| C | 800 | [0.036, 0.068] | 0.000 / 0.050 / 0.983 / 0.686 / 0.023 |

"Pass" is the proposed criterion (D6): the pooled CP 95% upper bound at alpha
0.05 lies in `[alpha, 2*alpha] = [0.05, 0.10]`. At R = 400 it passes a
correctly sized test 95% of the time and a test of size 0.10 2.3% of the time.
Plan A cannot discriminate (it passes size 0.01 more often than size 0.05),
so it is feasibility-scale only.

## 8. Initial-state treatments, invariance gates and floor checks

**Treatments.** I1: the B1 rule, initial state = constrained-null period-1
smoothed state at the fitted null (`_b1SmoothState1`). I2 (documented proper
approximation): a draw from `N(a_{1|T}, P_{1|T})` of the same smoother
(`_quaidsTVPSmoothFit` returns `p_TS`), consuming the `init_draw` stream. I1
is the production treatment for warp draws; I2 appears only in the gates.

- **INV-E (evaluation, 0 fits, stage S0):** for design slot 1 and 10 outer
  datasets per hypothesis, evaluate LL at fixed Q (the floor null, the true
  null and one fixed interior Q) for `y` and `y + X c`, with `c` in {I2 minus
  I1 draw, `a* - a_{1|T}`, `0.1` times each unit vector}. Pass iff every
  `|dLL| <= 1e-7`.
- **INV-F (fit-level common random numbers, 90 fits, stage S0):** for
  `r = 1..10` in design slot 1: the global outer dataset re-generated with
  `a*` replaced by an I2 draw (3 fits), and the gamma warp dataset regenerated
  under I2 with the same state/observation streams (6 fits). Pass iff every
  `|LR_I2 - LR_I1| <= 4e-4` and both members have the same status.
- INV-E or INV-F failure **stops B2** before S1: F1's premise is wrong in this
  implementation and I1 versus I2 becomes a real, unbudgeted comparison
  (owner redesign).

**Floor checks (nuisance reoptimized).** Global: `LR` at the `1e-10` floor by
evaluation for every global outer dataset (exact; no nuisance). Gamma: for
outer datasets `r = 1..S1` (25) in every design, refit the gamma-null arm
with the gamma elements fixed at `1e-10*q_scale` (3 starts, best valid;
`3*25*4 = 300` fits) and compare `LR(1e-10)` with `LR(1e-12)`. K: the same
reoptimized check on the K observed data (3 fits). A material change is
`|dLR| > 4e-4` (E) or `> 1e-3` (K).

## 9. Seeds and RNG streams

```text
seed = 70,000,000 + cell*1,000,000 + slot*100,000 + hyp*10,000 + stream*1,000 + r
cell 1 = E, 2 = K;  slot 1..4 = E design seeds 1001..1004 by position, 1 = K;
hyp 1 = global, 2 = gamma;  r = 1..999;
stream 1 outer_state, 2 outer_obs, 3 boot_state, 4 boot_obs, 5 init_draw
```

Each stream is its own `rndCreateState("mrg32k3a", seed)` state, consumed by
exactly one `rndn` call of fixed shape (state `(T-1) x k_states`, observation
`T x n1`, initial draw `k_states x 1`), so a stream's draws never depend on
another stream, on R, on batching or on job order; global `rndseed` is neither
read nor advanced (B1 gate G5 pattern). Draws are consumed even when multiplied
by zero (N0 state stream), keeping the layout uniform. Seeds are unique and
decodable by construction, below `2^31 - 1`, and disjoint from every earlier
study seed (all < 100,000; tested in `test_b2_budget.py`). INV-F reuses the
`r = 1..10` streams (common random numbers) plus stream 5. The frozen table is
written by `python -I b2_budget.py --plan <P> --write-seeds seeds.csv` at
freeze time and hashed with the protocol.

## 10. Accounting, staging, caps and stop rules

**Status per replicate** (outer and warp separately): `COMPLETE`, `INVALID`,
`CAPPED`, `TIMEOUT`, `LR_VIOLATION`, `REPLAY_MISMATCH`, `NOT_RUN` (planned but
not reached after a stop), with B1's definitions. Every planned replicate is a
row; nothing is retried or replaced; every count reports its denominator.

**Staging (operational decisions only; no stage decision may use an LR, p
value or rejection rate):**

- **S0 gates:** freeze/hash and clean-tree check (protected paths unchanged),
  strict SSLib pin, Stage 6 30/30 and P5 12/12, B1 gates G1-G6 re-run on the
  copied harness, analyzer fixtures (B1's set plus REPLAY_MISMATCH, NOT_RUN,
  failure-budget, floor-reopt and invariance paths), INV-E, INV-F, and the
  batching gate if `M > 1`.
- **S1:** `r = 1..25` for every (design, hypothesis), including the gamma
  floor reoptimization; replay; checkpoint: re-project S2 from measured S1
  job walls; if the projection exceeds the remaining E ceiling, stop (owner
  decides; R is never reduced silently).
- **S2:** `r = 26..R`; replay.
- **K:** run as its own session after E's S1 checkpoint (it shares no stop
  state with E): observed job (global evaluation, gamma-null arm, unrestricted
  arm, reoptimized floor arm), then `KR` replicates per hypothesis. One arm
  (3 starts) per GAUSS job.

**Accounting note (coordinator clarification at freeze, D1-D10 unchanged).**
INV-F's I1 reference members are S1 grid jobs (slot 1, `r = 1..10`: global
outer, gamma outer, gamma warp). S0 runs exactly those 50 jobs (with the 20
I2 jobs) solely to evaluate INV-F; their 270 fits and wall time count inside
the 6,390-fit / 360-minute E ceilings; S1 reuses them and never reruns them;
no LR level, p value or rejection rate is computed from them during S0.
See `PROTOCOL.md`.

**Caps and ceilings (plan B).** E: per start 500 iterations / 2 min; job
outer timeout 900 s; fit ceiling **6,390** (driver refuses beyond); wall
ceiling **360 min** (= 1.25 x driver-inclusive max projection, rounded up to
15 min). K: per start 2000 iterations / 15 min; arm-job timeout 55 min; fit
ceiling **18**; wall ceiling **300 min** (18 starts at the 15-min cap plus
30 min). Memory: one GAUSS process at a time under
`tests/gauss26_cfg_override`, >= 1 GB free before each job (wait <= 10 min),
6 GB working-set cap, one documented restart after a host-memory kill.

**Stop rules (stop, write `STOP.txt`, analyze what exists):** any S0 gate
fails; INV-E/INV-F fail; any replay mismatch or unreplayed dataset; the fit or
wall ceiling; a memory cap/wait or a second host kill; for any (design,
hypothesis), more than 1 of the 25 S1 outer or more than 1 of the 25 S1 warp
replicates non-COMPLETE; across S1+S2 for a hypothesis, a 9th non-COMPLETE
outer or warp replicate (> 2% of 400, after which the size estimate is
declared not interpretable); more than 2 of the 100 E gamma floor checks
material, or any global floor check material; K: the K observed arms with no
valid start or a valid-start gap `> tol`, or a material K floor check (stops
K only). LR violations are counted inside the failure budget rather than
stopping on the first one (unlike B1), because at thousands of null fits one
missed unrestricted maximum is itself the quantity being measured; each is
listed individually.

**Batching gate (only if `M > 1`).** Run `N_EQ = 5` G-type and 5 Gamma-type
replicates both unbatched and inside one batched process; require every
`fits.csv`/`fitq.csv`/`sims.csv` value except seconds to be bitwise identical
(rc, iterations, Fct, LL, every Q element, simulated-data sums). Failure is
not a stop: the run falls back to `M = 1` and re-projects against the
`M = 1` ceiling.

## 11. Cost projections (reconciled to B1)

`b2_budget.py` first recomputes B1's own B = 199 projection from
`jobs.csv` and asserts equality with B1's `summary.json`: **exact** (57.6479
/ 65.5132 min, 1797 fits; max difference 0). B2 unit costs map each B2 job to
a B1 job type: G job = B1 global replicate (mean 7.589 s, max 8.66 s);
Gamma job = B1 gamma replicate (9.740 / 11.04 s); one floor-refit start =
B1 replicate gamma-null start (0.826 / 1.162 s); setup = B1 observed job minus
its fit seconds (1.585 s); replay 1.29 s / 14 datasets; driver overhead
3.370 s per job (187 s measured elapsed minus 133.08 s job walls, over 16
jobs; B1's own projection omitted this term); K start = Q0 anchor fit jobs
(mean 549.5 s, max 643.3 s).

Fit formula (3 starts per arm, no retries): E =
`3*D*R*(1+WG) + 6*L*D*R (outer) + 6*L*D*R (warp) + 3*L*D*S1 + 9*NCRN (+ 9*N_EQ if M>1)`;
K = `6 + 3 + 9*KR`.

| plan | E fits | K fits | E hours mean / max (job walls + driver) | K hours mean / max | K at cap | total mean / max |
|---|---|---|---|---|---|---|
| A minimal (D2, R50, KR1) | 1,740 | 18 | 1.15 / 1.27 | 2.75 / 3.22 | 4.50 | 3.9 / 4.5 |
| **B recommended (D4, R100, KR1)** | **6,390** | **18** | **4.31 / 4.75** (3.16-3.60 + 1.15) | **2.75 / 3.22** | **4.50** | **7.1 / 8.0** |
| B10 = B with M = 10 (gated) | 6,435 | 18 | 2.83 / 3.27 | 2.75 / 3.22 | 4.50 | 5.6 / 6.5 |
| C extended (R200, L2, global warp, KR2) | 24,690 | 27 | 16.86 / 18.55 | 4.12 / 4.82 | 6.75 | 21.0 / 23.4 |

Projection caveats: E costs come from one design seed (1001) and may differ
for 1002-1004 (hence the max-based ceiling and the S1 re-projection); K costs
assume every K start costs one Q0 anchor unrestricted fit and null-data fits
are unmeasured there, so K's binding limit is the cap-based ceiling, not the
projection. These are this machine's costs only, not a speed claim.

## 12. Decision matrix and owner decision gate

| option | what it buys | cost (mean h) | main risk | verdict |
|---|---|---|---|---|
| A minimal | mechanics at scale, failure rates, invariance, floor reopt | 3.9 | size not resolvable (R_pool 100) | insufficient for calibration |
| **B recommended** | the above + gamma size resolved to about [0.03, 0.08] at nominal 0.05; 4 designs; boundary-heavy cost probe | **7.1** | one nuisance level; warp-speed approximation | **recommended** |
| B10 | B with about 1.5 h less driver/process overhead | 5.6 | new harness path; needs the bitwise gate | acceptable if owner wants the time |
| C extended | tighter size, boundary-nuisance level, global warp check, 2 K replicates | 21.0 | cost; mostly confirms F2 | defer; revisit after B |
| full double loop (not costed in the tool) | direct bootstrap-test size | about `R*B*6` fits, e.g. 20 x 99 x 6 = 11,880 fits at one design | cost dominated | out of B2 scope |

**Decisions requiring owner approval (recommendation first):**

- **D1 plan size:** B (D = 4, R = 100, S1 = 25, KR = 1). Alternatives A, B10, C.
- **D2 gamma-null nuisance truth:** Phase C truth (alpha 1e-7, beta 1e-6,
  gamma 0). Alternative: fitted nuisance from each design's observed data
  (less clean; not a known truth). Boundary-nuisance level deferred to C.
- **D3 null variances in the DGP:** exactly zero (true static), statistic on
  the 1e-12 floor. Alternative: DGP at the floor (B1 practice).
- **D4 initial-state treatments:** I1 production + I2 smoothed-posterior draw
  in the INV-E/INV-F gates, with stop-and-redesign on failure. Alternative:
  a full second replicate grid under I2 (about +50% E fits) without relying
  on F1.
- **D5 global-null warp draws:** skip (F2 + INV gates). Alternative: include
  (+1,200 fits, about +1.1 h).
- **D6 advance criterion:** pooled gamma CP 95% upper bound at alpha 0.05 in
  [0.05, 0.10], plus the conditions in section 13.
- **D7 K cell and caps:** P6 anchor, 2000 iterations / 15 min per start,
  KR = 1. Alternative: an `n1=3`, tobs 200 static-null design (cheaper,
  unmeasured boundary cost).
- **D8 batching:** M = 1 (B1 harness unchanged). Alternative: M = 10 behind
  the bitwise gate.
- **D9 budgets:** E 360 min, K 300 min, separate sessions allowed.
- **D10 failure policy:** LR violations inside the failure budget; 1-of-25
  S1 and 2% overall thresholds as in section 10.

Until each of D1-D10 is approved (or replaced) in writing, B2 is not
authorized.

## 13. Advance, redesign or stop (evaluated only after the frozen run)

- **ADVANCE to a B3 design decision** iff: all gates pass; INV-E/INV-F pass;
  no stop rule fired; non-COMPLETE <= 2% per hypothesis (outer and warp);
  floor checks within D6/section 8 limits; the pooled gamma criterion (D6)
  passes at alpha 0.05, no design's `size_d(0.05)` point estimate exceeds 0.10,
  and the failure-bound interval does not change the verdict; K completes all
  18 fits validly within caps with valid-start gaps <= tol. ADVANCE authorizes
  only designing B3 (alpha/beta groups, multiplicity), not an API.
- **REDESIGN** if: INV fails (F1 premise); floor sensitivity is material
  (the statistic depends on the floor); the gamma criterion fails with a valid
  run (for example over-rejection: consider a nuisance-robust Monte Carlo test
  [7] or double bootstrap in a new design); or K completes but caps or start
  gaps make a `B = 199` run at K impractical.
- **STOP the boundary-inference track** (owner decision) if failure rates make
  the size estimate not interpretable at E, or K cannot complete within caps,
  that is, the procedure is not operationally reliable even before
  calibration.

## 14. Outputs and strict non-claims

Committed per run: `fits.csv`, `fitstarts.csv`, `fitq.csv`, `evals.csv`,
`floor.csv` (including reoptimized rows), `init.csv`, `inv.csv`, `sims.csv`,
`replay.csv`, `outer.csv` and `warp.csv` (one row per planned replicate:
cell, design, hyp, r, seeds, status, detail, raw LR, LR, clipped, null and
alt start gaps, capped starts, iterations, wall), `size.csv` (design, alpha,
n, rejections, CP interval, failure bounds), `law.csv` (quantiles with
intervals, zero mass), `config.csv`, `gates.csv`, `jobs.csv`,
`summary.json`, `run_log.txt`, `STOP.txt` if any.

Labels: `warpSizeEstimate`, `nullLawQuantile`; never `pValue`, `size of the
test` or `coverage`. Every table states: conditional on fixed Z and fixed
oracle/static H; `n1 = 2`, tobs 200, four Phase C designs (and one
cost-only anchor); near-zero floor statistic; warp-speed approximation; this
machine's timings. B2 makes **no** public p-value, size, power, coverage,
identification or speed claim, and says nothing about estimated H, Z rebuilt
from simulated shares, `n1 >= 3` calibration, alpha/beta group tests or
multiple testing.

## 15. Execution-ready B2 task specification (after the gate closes)

1. Create `dev/experiments/tvp_boundary_inference_b2/` harness files by
   copying B1's (`b2_lib.src`, templates, `run_b2.ps1`, `analyze_b2.py`,
   `test_analyze_b2.py`), never editing B1/Q0/Phase C files. Add N0/Ngamma
   simulation with exact-zero variances, I2 draw from `p_TS`, the INV gates,
   the reoptimized floor arm, warp jobs, K arm jobs, and the section 10
   statuses and stop rules exactly as approved.
2. Write `PROTOCOL.md` from this draft with the owner's D1-D10 answers,
   generate `seeds.csv` with `b2_budget.py --plan <P> --write-seeds`, add
   `FREEZE.sha256` (B1 freeze method), commit before any study measurement.
   Pre-freeze development may use only the Stage 6 fixture and reserve seed
   1101 with smoke-only seeds (slot 9), outside the repository.
3. Run S0, S1, checkpoint, S2, then K, under the ceilings in section 10;
   commit results and a `RESULTS.md` that applies section 13 mechanically and
   reports every count with its denominator.
4. No `src/`, docs, examples, package, version, SSLib or `C:\gauss26`
   change; no push, merge, tag or release.

## References

1-4: as in `../tvp_boundary_inference_b0/DECISION.md` (Self and Liang 1987;
Andrews 2001; Crainiceanu and Ruppert 2004; Andrews 2000).

5. de Jong, P. (1991), "The Diffuse Kalman Filter," *Annals of Statistics*
   19, 1073-1083.
6. Francke, M. K., Koopman, S. J. and de Vos, A. F. (2010), "Likelihood
   Functions for State Space Models with Diffuse Initial Conditions,"
   *Journal of Time Series Analysis* 31, 407-414.
7. Dufour, J.-M. (2006), "Monte Carlo Tests with Nuisance Parameters: A
   General Approach to Finite-Sample Inference and Nonstandard Asymptotics,"
   *Journal of Econometrics* 133, 443-477.
8. Giacomini, R., Politis, D. N. and White, H. (2013), "A Warp-Speed Method
   for Conducting Monte Carlo Experiments Involving Bootstrap Estimators,"
   *Econometric Theory* 29, 567-589.

## Reproducing the design arithmetic

```powershell
cd dev\experiments\tvp_boundary_inference_b2
python -I test_b2_budget.py                                    # ALL 15 CHECKS PASSED
python -I b2_budget.py --json budget.json --markdown budget.md # regenerates both files
```
