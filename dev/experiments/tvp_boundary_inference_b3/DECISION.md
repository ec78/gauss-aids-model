# TVP-AIDS Phase B3: calibration-redesign decision gate (design only)

**Status: DRAFT v0 for owner decision (2026-10-26, Orca task
`task_16d1400ffc19`).** Private, dev-only. This is a design document.

What did **not** happen:
- no GAUSS run, optimized fit, sweep or fitted-model (TVP state-space)
  simulation;
- no empirical B3 experiment and no cell K;
- no change to shipped source, public API, documentation, examples, tests,
  package metadata, version or changelog;
- no change to any B0, B1 or B2 file;
- no push, merge, tag or publication.

What **did** happen, in Python only, as deterministic design analysis with
fixed seeds:
- a paired resampling of committed B2 S2 replicate units (`b3_diag.py`,
  section 3.2);
- stylized rank-level operating-characteristic and negative-control-range
  calculations (`b3_budget.py`, section 6).

These calculations size and explain the design. They are **not**
calibration evidence. Every number below comes from the committed B2
evidence (freeze hash `0e892a0a...`, S2 evidence commit `09ac4c3`),
read-only, through `b3_diag.py` (`diag/`) and `b3_budget.py` (`budget.md`,
`budget.json`).

**The frozen B2 verdict stands: REDESIGN.** Nothing here re-scores S2.
Every S2-derived quantity in this document is labeled *S2-diagnostic*. It
explains the result and sizes the next experiment. It is not a p-value,
test size, coverage or calibration claim, and no B3 threshold was tuned to
S2. The thresholds in section 6 are set from the operating characteristics
of a rank-level model that uses no S2 LR value.

## 1. Decision

Recommend **one** next experiment, **B3-W/O**. It is a variant of option A:
keep the warp-speed approximation and validate it at finite sample with a
**negative control that uses the oracle nuisance and common random numbers
(CRN)**.

For each fresh outer gamma-null dataset, B3-W/O runs the B2 warp draw at the
estimated nuisance theta_hat (W). It also runs a second draw at the **true**
nuisance (O) from the same bootstrap random streams. The O pool is
exchangeable with the outer statistics by construction, so its warp-size
estimate has a known, distribution-free law. The paired contrast W minus O
therefore separates Monte Carlo noise from approximation bias caused by
estimating the nuisance. S2 could not make that separation (section 3).

- **Design:** the 4 B2 cell-E designs, R = 200 fresh units per design (800
  in total).
- **Ceilings:** 14,625 fits and 795 min of wall time.
- **Staging:** four staged sessions of at most 240 min each, plus an S0
  gate.
- **Cell K:** stays **deferred and locked** (section 8).
- **Options B and C:** not recommended now. Each is kept as a prespecified
  escalation path (section 5).

## 2. What S2 established (read-only facts)

From `../tvp_boundary_inference_b2/RESULTS_S2.md` and `results/`:

- The pooled gamma warp-size estimate at alpha 0.05 is 10/398 = 0.0251. Its
  Clopper-Pearson (CP) 95% interval is [0.0121, 0.0457].
- The upper bound of that interval is below the D6 band [0.05, 0.10]. The
  failure-bound upper value is 0.0518, so the failure bounds change the
  verdict. Result: REDESIGN.
- Per-design estimates at alpha 0.05: 0.020, 0.030, 0.0204, 0.030. At alpha
  0.10 the pooled estimate is 26/398 = 0.0653.
- Operational results:
  - non-COMPLETE units: 2/400 gamma outer (LR_VIOLATION) and 1/400 gamma
    warp (TIMEOUT);
  - INV-E and INV-F pass;
  - 0 material floor checks;
  - 1,220 of 1,220 datasets replay exactly;
  - no stop rule fired.

## 3. Causal diagnostic evidence (S2-diagnostic)

`b3_diag.py` first reproduces B2's own outputs exactly from `outer.csv` and
`warp.csv`. All 55 D1 checks match `size.csv` and `law.csv`: the rejection
counts, n, the law quantiles and KS. So every diagnostic below sees the same
numbers as the frozen analyzer.

### 3.1 Ruled out as primary causes

| candidate cause | evidence | verdict |
|---|---|---|
| initial state (I1 smoothed state) | INV-E 540/540 rows, max \|dLL\| 7.7e-12; INV-F 20/20, max \|dLR\| 1.0e-11 (F1 holds numerically) | ruled out: the LR does not depend on the initial state |
| numerical floor | 399 global and 100 gamma reoptimized checks, 0 material, max \|dLR\| 5.0e-7 (tolerance 4e-4) | ruled out |
| failures / budget | 3 non-COMPLETE in total. Even if both failed gamma-outer units had rejected, the estimate would be 12/400 = 0.030 | ruled out as the source of the *low point estimate*. Failures do move the CP verdict (failure-bound upper value 0.0518) |
| optimizer / numerics | Start gaps above tol: outer 8 null-arm + 9 alt-arm of 400; warp 5 null-arm + 9 alt-arm of 399 (symmetric). 0 capped, 0 clipped. Dropping every unit with any gap above tol (376 units remain) gives a size of 0.0107 at alpha 0.05, which is *lower*, not higher | ruled out as the cause of conservativeness. Gap units are not inflating LR* |

### 3.2 Not separable with S2: Monte Carlo noise versus approximation bias

**Monte Carlo uncertainty was understated by D6.** The B2 CP interval
treats the 398 rejections as independent Bernoulli draws. Each design's
critical value comes from a shared pool of about 100 warp draws, and that
pool's quantile error adds variance of about the same size
(`diag/d3_uncertainty.csv`, alpha 0.05):

| uncertainty model | sd of pooled estimate | z for 0.0251 vs 0.05 | interval |
|---|---:|---:|---|
| binomial only (what D6 used) | 0.0109 | -2.28 | CP [0.0121, 0.0457] |
| binomial + pool quantile (analytic) | 0.0154 | -1.62 (one-sided p about 0.053) | n/a |
| paired-unit bootstrap (4,000 resamples, seed 20261026) | 0.0128 | n/a | [0.0076, 0.0578]; 7.5% of resamples >= 0.05 |

The S2 shortfall is therefore borderline once pool variability is included.
It is not decisive evidence of a real conservative bias. D6 itself was
specified with an interval too narrow for warp-speed. B2's `DESIGN.md`
section 7 flagged this ("binomial intervals are approximate"), but D6 did
not budget for it. This is a design lesson for B3. It is **not** grounds to
re-score S2.

**The bootstrap upper tail looks heavier, but the difference is not
significant** (`diag/d2_law.csv`):

| design | q95 warp minus outer | q99 warp minus outer | KS (p) | combined-q95 exceedance outer / warp (Fisher p) |
|---|---:|---:|---|---|
| 1 | +1.93 | +1.24 | 0.18 (0.07) | 0.03 / 0.07 (0.33) |
| 2 | +1.19 | +3.96 | 0.09 (0.79) | 0.04 / 0.06 (0.75) |
| 3 | -0.22 | -0.16 | 0.09 (0.76) | 0.041 / 0.05 (1.00) |
| 4 | +0.71 | +1.23 | 0.14 (0.28) | 0.04 / 0.051 (0.75) |
| pool | +1.19 | +2.37 | 0.063 (0.39) | 0.035 / 0.063 (0.10) |

The direction (warp tail above outer tail in 3 of 4 designs) matches a
parametric bootstrap that overstates the tail. None of these comparisons is
individually significant.

**The nuisance mechanism is plausible but not supported in its simple
form** (`diag/d4_nuisance.csv`):

- theta_hat is roughly mean-unbiased for every alpha/beta element (mean
  ratio to truth 0.99-1.11). It is right-skewed (median ratio 0.72-0.87),
  and 7-12% of values per element sit numerically on the boundary
  (< 1e-9 x q_scale). 32% of theta_hat vectors have at least one element on
  the boundary.
- Re-estimation inside the warp world (theta** from y* generated at
  theta_hat) puts 16-22% of values per element on the boundary, and 60% of
  vectors have at least one. So the bootstrap world is more boundary-heavy
  than the truth world, the compounding that Andrews (2000) describes.
- But warp draws whose theta_hat had a boundary element exceed the outer
  q95 at the same rate as the others: 0.085 (n 129) versus 0.085 (n 270),
  Fisher p 1.00. The Spearman correlation of LR* with summed
  log(theta_hat/truth) is 0.11. "theta_hat on the boundary gives a heavier
  LR* tail" is therefore not what drives the S2 tail difference, if one
  exists.

### 3.3 Conclusion and limitations

Initial-state, floor, failure-accounting and optimizer explanations are ruled
out as primary causes. S2 cannot tell (i) Monte Carlo noise that D6
understated from (ii) a modest conservative approximation bias in the
estimated-nuisance bootstrap. The two are confounded, because each design
has a single pool of about 100 draws generated at estimated nuisance values,
and no draw at a known nuisance exists to compare against.

Limitations of this diagnosis:

1. It is post hoc, uses one dataset and computes many comparisons, with no
   multiplicity control. It is descriptive only.
2. The paired-unit bootstrap of a quantile-based rank statistic is itself
   approximate at about 100 units per design.
3. The boundary screen threshold (1e-9 x q_scale) is a diagnostic choice.
4. Everything is conditional on fixed Z, oracle H, `n1 = 2`, tobs 200 and
   the four Phase C designs.

## 4. What the next experiment must resolve

The project question is whether the estimated-nuisance warp procedure is
(a) about nominal, (b) conservative because of nuisance estimation, or
(c) anti-conservative. Answering that needs an estimator with a correctly
quantified Monte Carlo error. It also needs a control whose true value is
known, so that harness or exchangeability defects cannot pass as
calibration findings.

## 5. Candidate paths compared

Costs come from `budget.md`: B2 S1/S2 job walls on this machine, a mean
two-arm (6-fit) job of 12.83 s plus 1.31 s driver overhead. They are not a
speed claim.

| path | what it buys | validity basis | cost | implementation risk | verdict |
|---|---|---|---|---|---|
| **A: retain warp + prespecified finite-sample validation (B3-W/O)** | Resolves nominal / conservative / anti at a stated OC. Attributes any bias to nuisance estimation via the oracle CRN control. Feeds a held-out recalibration (A2) if conservative | Warp-speed (Giacomini, Politis and White 2013) plus a distribution-free negative control. Paired-unit bootstrap intervals that include pool variance | 14,625 fits, 561.6 min mean, ceiling 795 min (R = 200); 11,025 fits / 630 min at R = 150 | Low. B2 harness reused byte-for-byte, plus one template (`moracle` = `mwarp` with qn = truth and a1 = a*) behind a bitwise equivalence gate | **recommended** |
| A2: recalibration (alpha' from a training split, validated on a holdout) | A finite-sample-corrected level if A shows conservativeness | Empirical, design-specific. Transfer to other designs is unproven | 0 extra fits as a secondary analysis inside B3-W/O. A confirmatory run would be its own freeze | Medium: overfitting the four designs | exploratory inside B3; confirmatory only after a CONSERVATIVE verdict |
| **B: nuisance-robust Monte Carlo test (Dufour 2006 MMC) with constrained re-estimation** | Finite-sample level-alpha p-value: sup over a nuisance set of Monte Carlo p-values (conditional on Z and H, with grid coverage and a two-stage Bonferroni set) | Strong in theory | Per p-value: G x B x 6 fits, e.g. 9 x 19 x 6 = 1,026. Size study R = 25 at one design: 25,800 fits / 16.9 h. R = 100: 103,200 fits / 67.6 h | High: a confidence set for 4 boundary variances, grid design, a non-smooth sup, new code | **not now.** It fixes the opposite problem (it can only be more conservative). Escalation if B3 says ANTI |
| **C: small double-bootstrap validation** | Direct size of the finite-B bootstrap test, with no warp approximation | Exact Monte Carlo for the finite-B test | One design: R 50 x B 39: 12,000 fits / 7.9 h (CP half-width about 0.06 at 0.05, so it cannot separate 0.025 from 0.05). R 100 x B 99: 60,000 fits / 39.3 h | Low code risk, cost dominated | **not now.** Escalation if B3 passes the NC gate but the W/O contrast is implausible, or before any public claim |

Option A wins on information per fit. It is the only bounded option that can
tell noise from bias at the S2-observed effect size, and it changes the
least frozen machinery. B is reserved for a demonstrated over-rejection, and
C for direct confirmation of a warp-based conclusion at one design.

## 6. Recommended experiment: B3-W/O (to be frozen as `PROTOCOL.md` after owner approval)

### 6.1 Units, DGP and harness

- **Cell E only.** Phase C designs 1001-1004 (slots 1-4) via Q0's frozen
  `q0_data.inc`/`q0_design.inc`. `n1 = 2`, tobs 200, oracle `H = 2.5e-5*I`,
  q_scale 2.5e-6, floor `1e-12*q_scale`. Ngamma truth: alpha `1e-7`, gamma
  exactly 0, beta `1e-6`. Hypothesis: gamma null only. No global-null arm:
  F2 and B2 already cover it.
- **Unit r** (r = 1..200 per design, iid within design) has three jobs, each
  fitting both arms with 3 starts (6 fits), using B2's best-valid rule,
  statuses and LR clipping/violation rules unchanged:
  1. `mout`: outer y_r from Ngamma, giving LR_r and theta_hat_r (r <= 10
     also runs the reoptimized `1e-10` floor arm, +3 fits);
  2. `mwarp`: y*_r from (theta_hat_r, I1 smoothed a1) with boot streams 3
     and 4, giving LR*_r (B2 template, unchanged);
  3. `moracle`: y°_r from (**true** Ngamma Q, a*) with the **same** boot
     streams 3 and 4 as `mwarp`, giving LR°_r. By F1 the initial state is
     irrelevant, so LR°_r has exactly the outer law and is CRN-coupled to
     LR*_r.
- **Harness:** a byte-copy of the frozen B2 harness (`b2_lib.src`,
  `b2_cell.inc`, templates, `run_b2.ps1`, `analyze_b2.py`) renamed `b3_*`,
  plus `b3_moracle.template.e`. M = 1 (one replicate per GAUSS process). No
  batching and no performance change: the inference and performance tracks
  stay separate. Caps: 500 iterations / 2 min per start; 900 s outer job
  timeout; one GAUSS process at a time under `tests/gauss26_cfg_override`;
  at least 1 GB free before each job; 6 GB working-set cap.
- **Seeds:** `80,000,000 + cell*1,000,000 + slot*100,000 + hyp*10,000 +
  stream*1,000 + r` with cell 1, hyp 2, streams 1 outer_state, 2 outer_obs,
  3 boot_state, 4 boot_obs, and r <= 200. The range is
  81,121,001..81,424,200. All are unique, below 2^31 - 1, and disjoint from
  every B2 seed and every earlier study (`test_b3.py`). `moracle` reuses
  streams 3 and 4 of its unit by design (the CRN). The table is generated at
  freeze time and hashed. Analysis resampling seed: **20261103**.

### 6.2 Estimands (alpha 0.05 primary; 0.10 secondary)

With n_d^W and n_d^O the COMPLETE pool sizes in design d:

```text
p^W_{d,r} = (1 + #{s COMPLETE: LR*_{d,s} >= LR_{d,r}}) / (n_d^W + 1)    (B2 rule)
p^O_{d,r} = (1 + #{s COMPLETE: LR°_{d,s} >= LR_{d,r}}) / (n_d^O + 1)
S_W(alpha) = sum_d #{r: p^W_{d,r} <= alpha} / sum_d n_d      (pooled ratio over COMPLETE outer)
S_O(alpha) = same with p^O;      Delta(alpha) = S_W(alpha) - S_O(alpha)
```

Labels: `warpSizeEstimate`, `oracleWarpSizeEstimate`, `nuisanceEffect`. Never
`pValue`, `size of the test` or `coverage`.

Under exchangeability, S_O is distribution-free with mean
`floor(alpha(n+1))/(n+1)`. Its central 99% range at R = 200 is
**[0.0250, 0.0813]** (4,000 rank-level simulations, `budget.md`). That range
is the negative-control gate.

**Intervals:** a paired-unit percentile bootstrap. Resample units r with
replacement within design, keeping (LR_r, LR*_r, LR°_r, statuses) together.
Recompute pools, p-values, S_W, S_O and Delta. Use 4,000 resamples, seed
20261103, and two-sided 95% intervals.

### 6.3 Hypotheses and decision rule (prespecified; evaluated once, after S4)

- **H-NC (harness):** S_O(0.05) lies in [0.0250, 0.0813].
- **H-V (validity):** S_W(0.05) <= 0.05, meaning the procedure does not
  over-reject.
- **H-C (attribution):** Delta(0.05) < 0, meaning the estimated nuisance
  makes the warp procedure conservative.

| verdict | condition (95% intervals for S_W and Delta) | consequence |
|---|---|---|
| NC_FAIL | S_O outside [0.0250, 0.0813] | harness or exchangeability defect: no calibration verdict; redesign |
| ANTI | S_W lower bound > 0.05, **or** S_W upper bound > 0.10 | no recalibration; owner decides on an MMC (B) or double-bootstrap (C) design gate, or STOP |
| CONSERVATIVE | S_W upper bound < 0.05 **and** Delta upper bound < 0 | conservative-attributed: A2 recalibration design gate (using the B3 holdout as evidence), or owner accepts a conservative procedure |
| NOMINAL | S_W interval contains 0.05 and S_W upper bound <= 0.10 | ADVANCE to a B4 design gate (alpha/beta groups, multiplicity, K re-costing) |
| INCONCLUSIVE | anything else (e.g. S_W upper < 0.05 but Delta interval contains 0) | owner decision; R is never extended automatically |

**Operating characteristics** (`budget.md`; rank-level model; the true S_W
is set by a monotone p-scale distortion; rho is the W/O coupling, which is
unknown before the run). Normal-theory intervals at the simulated sd stand
in for the bootstrap.

| R | rho | true S_W | P NOMINAL | P CONSERVATIVE | P ANTI | P INCONCL. | P NC_FAIL |
|---:|---:|---:|---:|---:|---:|---:|---:|
| 200 | 0.5 | 0.025 | 0.088 | **0.742** | 0.000 | 0.163 | 0.007 |
| 200 | 0.5 | 0.035 | 0.587 | 0.191 | 0.000 | 0.219 | 0.003 |
| 200 | 0.5 | 0.050 | **0.936** | 0.006 | 0.041 | 0.012 | 0.005 |
| 200 | 0.5 | 0.075 | 0.460 | 0.000 | 0.531 | 0.000 | 0.009 |
| 200 | 0.5 | 0.100 | 0.023 | 0.000 | **0.969** | 0.000 | 0.008 |
| 200 | 0.0 / 0.9 | 0.025 | 0.083 / 0.087 | 0.607 / 0.868 | 0 / 0 | 0.304 / 0.038 | 0.006 / 0.007 |
| 150 | 0.5 | 0.025 | 0.090 | 0.602 | 0.000 | 0.301 | 0.007 |
| 150 | 0.5 | 0.050 | 0.950 | 0.000 | 0.018 | 0.023 | 0.009 |

R = 200 is recommended over R = 150 because the S2-like alternative (0.025)
is the case B3 exists to resolve. Its CONSERVATIVE probability is 0.74
versus 0.60 at the middle coupling, for about 2.3 h more mean wall.

Known limitations of the OC:

- Moderate over-rejection (true 0.075) is flagged ANTI only about 50% of
  the time.
- The 2 x alpha upper bound mirrors B2's D6 band and cannot be tightened
  at this cost.

*Draft-rule note:* a first draft that set ANTI at an upper bound > 0.075
classified a correctly sized test as ANTI about 30% of the time in this
model. It was replaced before freezing. No S2 number was used in that
revision.

**Secondary (exploratory, never verdict-setting):**

- alpha 0.10;
- per-design S_W, S_O and Delta;
- quantile and KS comparisons of outer, W and O;
- the section 3.2 boundary stratification repeated on fresh data;
- A2 holdout. Odd r is the training set and even r the validation set, with
  pools built within each split. alpha' is the largest value in
  {0.05, 0.06, ..., 0.10} with training S_W(alpha') <= 0.05. Report the
  validation S_W(alpha') and its interval.

### 6.4 Fits, wall and exact ceiling arithmetic (`b3_budget.py`)

Unit costs (B2 cell E, timeouts excluded):

| job | mean | p95 |
|---|---:|---:|
| `mout` without floor arm | 11.93 s | 20.83 s |
| `mout` with floor arm | 17.89 s | 23.09 s |
| `mwarp` (also the `moracle` cost proxy) | 12.83 s | 21.28 s |

Driver overhead is 1.310 s per job (1,226 inter-job gaps shorter than
600 s). The INV-E-lite evaluation job takes 4.19 s.

```text
units        = 4 designs x 200                                   = 800
jobs         = 3 x 800 + (3 x 5 G-EQ + 1 INV-E-lite)             = 2,416
fit ceiling  = 800 x 18 + 4 x 10 x 3 (floor) + 5 x (9 + 6 + 6)   = 14,400 + 120 + 105 = 14,625
wall mean    = [800 x (11.93 + 2 x 12.83) + 40 x 5.96
               + 5 x (17.89 + 2 x 12.83) + 4.19 + 2,416 x 1.310] / 60 = 561.6 min
wall p95     = same with p95 costs                               = 905.0 min
wall ceiling = 15 x ceil((1.25 x 561.6 + 2 x 2,719.55 s / 60) / 15) = 15 x ceil(792.7 / 15) = 795 min
```

The `2 x 2,719.55 s` term allows two timeouts at B2's worst observed
timeout-kill return (`mwarp-s4-r61`). If walls ran at p95 throughout (905
min), the ceiling would bind. It then acts as a stop rule (owner decides),
and R is never reduced silently.

### 6.5 Staging (each stage is its own session of at most 240 min; separate authorization lines)

| stage | content | fits | mean wall |
|---|---|---:|---:|
| S0 | gates (6.6), G-EQ 5 units, INV-E-lite | 105 | about 4 min |
| S1 | r = 1..50 per design (200 units) + floor arm r <= 10 | 3,720 | about 142 min |
| S2 | r = 51..100 | 3,600 | about 138 min |
| S3 | r = 101..150 | 3,600 | about 138 min |
| S4 | r = 151..200, then replay and the single final analysis | 3,600 | about 138 min |

Stages and checkpoints use **only operational quantities**: statuses, fit
counts, walls, memory and replay. No LR level, p-value, S_W, S_O or Delta
is computed before the final analysis. A session that reaches 240 min ends
at the next job boundary and resumes at the first unrecorded job. Each
session gets at most one documented restart after a host kill. A second
host kill is a stop.

### 6.6 Gates, invariance, failure and stop rules

- **S0 gates:**
  - freeze hash and clean-tree check (B0/B1/B2 paths unchanged);
  - strict SSLib pin;
  - Stage 6 30/30 and P5 12/12;
  - analyzer fixtures (B2's set plus the oracle, CRN, NC and bootstrap
    paths);
  - **G-EQ:** rerun B2 slot-1 r = 1..5 `mout` and `mwarp` with the B2
    seeds, and require bitwise equality of every committed `fits`/`fitq`/
    `sims` value except seconds. Run `moracle` in "theta_hat mode" (qn =
    theta_hat, a1 = I1) and require it to equal the `mwarp` rows bitwise.
  - **INV-E-lite:** 10 fresh slot-1 outer datasets, LL at three fixed Q for
    y and y + Xc, with every |dLL| <= 1e-7 (0 fits).
- **CRN invariance:** every `moracle` `sims` row must carry the boot seeds
  of its unit's `mwarp` row, checked by the analyzer.
- **Replay:** all 2,400 simulated datasets are regenerated after S4 and
  compared bitwise. Any mismatch is a stop.
- **Floor:** reoptimized floor arm on r <= 10 per design (40). More than 2
  material results (|dLR| > 4e-4) is a stop.
- **Failure budget:** B2 status taxonomy, counted per family (outer, warp,
  oracle). Stop at the 17th non-COMPLETE unit in a family (more than 2% of
  800) or at more than 4 of 200 in a family within one stage. LR violations
  count inside the budget.
- **Ceilings:** 14,625 fits (the driver refuses beyond) and 795 min of
  accumulated wall.
- **Stops:** any stop writes `STOP.txt`, analyzes what exists and gives no
  verdict. An NC_FAIL verdict is a defect finding, not a calibration
  result.

## 7. Owner decisions required before any implementation

| id | decision | recommendation | alternatives |
|---|---|---|---|
| O1 | next experiment | **B3-W/O (option A with oracle CRN control)** | C small double bootstrap; B MMC design; stop the track |
| O2 | size | **D = 4, R = 200** (800 units) | R = 150 (11,025 fits, 630 min, 3 sessions); R = 100 (7,425 / 450 min; not recommended) |
| O3 | estimands and intervals | S_W, S_O, Delta at 0.05 (0.10 secondary); paired-unit bootstrap, 4,000 resamples, seed 20261103 | analytic binomial + pool variance |
| O4 | decision rule | section 6.3 table, including the NC range [0.0250, 0.0813] and the 2 x alpha upper bound | a stricter upper bound (needs a larger R) |
| O5 | budgets | 14,625 fits; 795 min accumulated wall; 4 sessions of at most 240 min | another session cap |
| O6 | staging and authorization | S0..S4, each with an `AUTHORIZE B3 S<k>` line; operational checkpoints only | authorize S1..S4 together, still in separate sessions |
| O7 | failure and stop policy | section 6.6 (2% per family, 4-of-200 per stage, one restart per session) | B2's exact thresholds rescaled |
| O8 | A2 holdout | exploratory secondary analysis only | omit |
| O9 | cell K | **remain deferred and locked** (section 8) | design a cheaper K proxy now |
| O10 | B2 record | B2 REDESIGN stays final; S2 data stays diagnostic only and never enters B3's confirmatory pool | none |

Until O1 to O10 are answered in writing, nothing in B3 is authorized beyond
this document.

## 8. Cell K disposition: DEFERRED (explicit)

K stays **unrun and locked**. B3 requests no K authorization.

- K was always a cost/failure-only probe for a `B = 199` run at the P6
  anchor. It has no calibration estimand.
- Its cost evidence answers a question that matters only once a
  calibration procedure is selected, and running it now cannot change the
  B3 decision.
- Its per-start cost is still large: 490-643 s Q0 anchor fits, a 15-min
  cap, and a 300-min ceiling.

**Re-entry condition:** a B3 verdict of NOMINAL, or CONSERVATIVE followed by
an adopted A2 procedure. At that point K is re-costed for the selected
procedure (W only, or W plus a calibrated level) and frozen in its own
design gate. An ANTI or INCONCLUSIVE verdict keeps K deferred.

## 9. Non-claims and track separation

- This document makes no public p-value, size, coverage, identification,
  calibration or speed claim. It establishes no supported Q-inference API.
- All statements are conditional on fixed Z, oracle H, `n1 = 2`, tobs 200,
  the four Phase C designs and this machine's timings.
- Performance work (batching, `ind`-aware objectives, score changes) stays a
  separate track. B3 keeps M = 1 and B2's optimizer settings unchanged, so
  calibration evidence is never confounded with a speed change.

## 10. Files and reproduction

| file | role |
|---|---|
| `DECISION.md` | this decision gate |
| `b3_diag.py` | S2-diagnostic tables (`diag/d1_reproduction.csv`, `d2_law.csv`, `d3_uncertainty.csv`, `d4_nuisance.csv`, `diag_summary.json`) |
| `b3_budget.py` | costs, ceilings, seed rule, NC range, OC (`budget.md`, `budget.json`) |
| `test_b3.py` | 30 self-checks: helpers vs known values and brute force, CP vs the frozen `b2_budget.py`, seed disjointness, decision-rule cases, byte reproduction of `diag/` and `budget.*`, `verify_b2_freeze.py`, B0/B1/B2 unchanged vs HEAD |

```powershell
cd dev\experiments\tvp_boundary_inference_b3
python -I -B test_b3.py            # ALL 30 CHECKS PASSED
python -I b3_diag.py --check       # B3_DIAG_OK reproduced
python -I b3_budget.py --check     # B3_BUDGET_OK reproduced (about 45 s)
```

All scripts use the standard library only and fixed seeds. They read only
committed B2 files and write only inside this directory.

## References

Andrews, D. W. K. (2000), "Inconsistency of the Bootstrap when a Parameter
Is on the Boundary of the Parameter Space," *Econometrica* 68, 399-405.
Dufour, J.-M. (2006), *Journal of Econometrics* 133, 443-477. Giacomini, R.,
Politis, D. N. and White, H. (2013), *Econometric Theory* 29, 567-589.
Further references: as in `../tvp_boundary_inference_b2/DESIGN.md`.
