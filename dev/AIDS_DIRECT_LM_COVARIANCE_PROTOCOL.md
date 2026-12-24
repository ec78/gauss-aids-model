# A1: protocol for the covariance study of the private AIDS direct-LM symmetric estimator

Status: **DRAFT v1, owner-decided (2026-12-23). Not frozen.** Roadmap
stage A1 (`dev/ROADMAP.md`, workstream A). The owner accepted all ten
recommendations of §15 (Q1-Q10) on 2026-12-23, including the 72 h run
cap; they are binding and recorded in §15's Decision column. Freezing
still needs, in this order: an independent pre-freeze review of this document by an agent that did
not write it, then the freeze manifest of §14. PR #21 (DGP catalogue, stage E1;
designs D21 and D22 meet §6.4; P1, §12) is merged (`55dd33e`). After the freeze, any
change to §2-§11 is a new protocol version, recorded in this Status line,
with a new freeze manifest and the revision seed blocks (§8.2, §10.3).

**Designs checked against master `55dd33e`, the squash merge of PR #21
(head `3b2d4c3`).** The
catalogue now has **D21 HET-AIDS** and **D22 CLUSTER-AIDS**, built to §6.4
and mapped to it requirement by requirement in `dev/DGP_CATALOGUE.md`
§4.5; D22's cluster ids come from `_quaidsDGPClusters(spec)`. The PR's
review revision also changed D16 (margin 1e-4 → 1e-3) and D17 (rescaled,
guaranteed share floor 0.0043) and re-pinned D16-D18. D01, D06, D10, D11
and D15, the other catalogue designs this protocol uses, are bit-identical
to the initial catalogue. Fingerprint recheck on the merged commit
(2026-12-23): `tests/quaidsdgp.src`, `tests/quaids_dgp_test.e` and
`dev/DGP_CATALOGUE.md` have the same git blobs at `55dd33e` as at
`3b2d4c3`, and `quaids_dgp_test.e` run on the merged tree reports ALL 372
CHECKS PASSED, including the pinned truth and seed-1 data fingerprints of
all 24 designs.

Estimator: the private symmetric point-estimate MVP `_quaidsSymMvpFit()`
(`dev/prototypes/aids_direct_lm/quaidsdirectmvp.src`;
`dev/AIDS_DIRECT_LM_DESIGN.md` §14). Owner decision D4 (design §12): a
sandwich covariance is primary and a full-procedure bootstrap is the check,
both prespecified before any inference is added. The symmetry protocol
(`dev/prototypes/aids_direct_lm/SYMMETRY_PROTOCOL.md`, verdict PROCEED) and
its freeze manifest, re-issued in stage A0
(`symmetry/SYM_FREEZE_MANIFEST.json`, SHA-256 `6e4d9b4c…2b2eb`), fix the
point estimator. This protocol changes none of them.

No study seed was generated, run or scored to write this document. The
only GAUSS run was the timing probe of §11.1, on seeds outside every A1
block.

## 1. What this protocol fixes

The estimand and the exact claim (§2), the sandwich estimator (§3), the
comparators (§4), the bootstrap (§5), the designs (§6), the targets (§7),
the seed blocks (§8), the gates and the pass/fail rule (§9), the run order
and stop rules (§10), the runtime budget (§11), the prerequisite stages
(§12), the outputs and analysis (§13) and the freeze manifest (§14). The
prerequisite implementations (P2, P3) may choose their internal code
structure. They may not change a formula, constant, design, seed rule or
gate here.

## 2. The claim

### 2.1 What a PASS allows

If and only if §9's pass rule holds, the following sentence may be written,
and nothing wider:

> For the private AIDS direct-LM symmetric estimator (`_quaidsSymMvpFit`:
> iterated AIDS, homogeneity and symmetry imposed in the objective,
> unweighted, no user start, point-estimate MVP scope), nominal 95%
> Wald intervals built from the two-step-corrected sandwich covariance of
> §3 had empirical coverage inside the prespecified band (§9) for the
> structural parameters and for the price and expenditure elasticities at
> the population reference point, on each of the eight binding synthetic
> designs of §6 (N = 5 goods; T = 100, 250 and 3000; strong and moderate
> instruments; interior and near-boundary curvature; heteroskedastic and
> clustered errors, the latter with the cluster form of §3.5), counting a
> missing result as a miss.

### 2.2 What it never allows

Code, documentation, `RESULTS.md` and the A5 memo must not imply any of:

1. **QUAIDS.** AIDS only (`aCtl.linear = 1`). QUAIDS waits for A4 (D5).
2. **Public inference.** The MVP stays private (D2). A PASS is evidence for
   A5 and D-C1. It is not a shipped standard error, test or interval.
3. **Other configurations.** Weighted fits, `homogenous = 0`, a user
   `b0`, and the shipped `quaidsFit()` are out of scope.
4. **Other data.** Designs outside §6. That includes N ≠ 5 (D04, N = 10,
   is excluded for cost, §11), weak instruments (D11 is a published
   stress design, not part of the claim), shares near zero (D17, the same),
   misspecified models and all real data.
5. **Tests.** No claim about Wald, LR, symmetry or overidentification tests
   or their size. Interval coverage of single targets only, not joint
   regions.
6. **Correctness of the point estimate.** Coverage counts every returned
   estimate as is, right or wrong; a PASS says nothing new about how often
   the estimate is wrong (that is E2 and the symmetry study).
7. **The bootstrap as the method of record.** It is a check (D4). Its
   coverage is reported, never gated; whether a bootstrap should replace
   the sandwich is an A5 question.
8. **Speed.** Timings are budget inputs only.

### 2.3 What a FAIL means

A failed gate is published as is (roadmap §2.0). The sandwich then has no
coverage claim, and A5 must say so. The scope is not narrowed after the
fact: dropping a failed design to rescue a PASS needs a new protocol
version with the revision seeds.

## 3. The sandwich estimator (primary, "SW")

### 3.1 The estimator being covered

`mOut = _quaidsSymMvpFit(w, intcpt, prices, totexp, instr, aCtl)` with
`aCtl = quaidsControlCreate()`, `aCtl.linear = 1`, `aCtl.homogenous = 1`,
every other field at its default, unweighted. When `mOut.ok == 1` the
estimate is S (`mOut.bRaw`, `mOut.bFull`). Notation, from the MVP and the
code it calls:

- `n` goods, `n1 = n - 1` estimated equations (good `n` dropped,
  adding-up), `nIntFull` intercept columns (`intcptFull`: constant and
  `d`), `ng = nIntFull + n1 + 2` regressors per equation
  (intercepts | `n1` relative log prices | real expenditure | `u`).
- `θ` (kS x 1): S's free parameters. `vec(bRaw) = Tθ` with
  `T = design(idx)`, `idx = _quaidsDirectSymIndex(ng, n1)` (the CLAUDE.md
  symmetric selection idiom); `kS = (ng - n1)·n1 + n1(n1+1)/2`
  (26 for N = 5, `nIntFull = 2`).
- First stage (`src/quaidsiv.src` `_quaidsIVFirstStage`, called through
  `quaidsFit()` with `maxiter = 1`): `x_t = totexp_t`,
  `z_t' = [intcpt_t, prices_t with columns 1..n1 relative to good n, instr_t]`
  (`kz` columns), `π̂ = (Z'Z)⁻¹Z'x`, `û_t = x_t − z_t'π̂`. The
  implementation must take `Z` from exactly this construction; P2's test
  checks `x − Zπ̂ == mOut.u` bitwise.
- Residuals `e_t(θ, π) = w_t[1:n1] − f_t(θ, π)`, with `f_t` the
  `_quaidsDirectResid` fitted value: the translog price index uses the same
  `θ` (iterated AIDS, `alpha0 = 0`), and `u_t(π) = x_t − z_t'π` enters
  linearly with coefficient row `ρ` (the u row of `bRaw`, `n1 x 1` as
  a column).
- `Σ̂ = (1/T) Σ_t ê_t ê_t'` at `(θ̂, π̂)`; the objective is
  `−ln det Σ̂` (`critExact`).

### 3.2 Moments

The estimator is the stacked, exactly identified M-estimator with moments

```
g_t(θ, π) = J_t(θ, π)' Σ̂⁻¹ e_t(θ, π)        (kS x 1; second stage, FOC of −ln det Σ)
h_t(π)    = z_t (x_t − z_t'π)                (kz x 1; first stage, OLS normal equations)
```

where `J_t = ∂f_t/∂θ'` (`n1 x kS`). Treating `Σ̂` as fixed is
asymptotically harmless: the derivative of `g_t` with respect to `Σ` has
mean zero when `E[e_t | regressors] = 0`, so it does not enter the
influence function.

### 3.3 Bread and the two-step term

```
A   = (1/T) Σ_t J_t' Σ̂⁻¹ J_t                  (kS x kS)  Gauss-Newton bread
C   = (1/T) Σ_t J_t' Σ̂⁻¹ ρ̂ z_t'               (kS x kz)  ∂ḡ/∂π' (since ∂e_t/∂π' = ρ̂ z_t')
Q   = (1/T) Z'Z                               (kz x kz)
```

`π` enters `e_t` only through `u_t` (the price index and real expenditure
do not depend on `π`), so `C` is exact up to the term
`(∂J_t'/∂π) Σ̂⁻¹ e_t`, which has mean zero and is dropped. `A` is the
Gauss-Newton (outer-product-of-derivatives) form; the term
`Σ_t (∂J_t'/∂θ) Σ̂⁻¹ e_t` of the exact Hessian is dropped for the same
reason (decision Q9).

### 3.4 Influence function and covariance (HC form)

A first-order expansion of the stacked moments gives

```
θ̂ − θ ≈ (1/T) Σ_t ψ_t,      ψ_t = A⁻¹ ( ĝ_t + C Q⁻¹ ĥ_t )
```

(all terms at `(θ̂, π̂)`), and

```
V_SW = c_HC · (1/T²) Σ_t ψ_t ψ_t',     c_HC = T / (T − ng)
```

`c_HC` follows the 0.6.1 per-equation HC1 convention (`ng` regressors per
equation). This is the Murphy-Topel two-step correction in its general
(sandwich) form, and it equals the stacked-GMM sandwich exactly, because
the stacked system is exactly identified and block triangular. The
classical Murphy-Topel shortcut that uses the information equality is not
used: it is invalid under heteroskedasticity. The term `C Q⁻¹ ĥ_t` is the
generated-regressor correction; with `ρ̂ = 0` it vanishes and `V_SW`
equals the naive sandwich of §4 exactly (a P2 test).

### 3.5 Cluster form (design D22 only)

With clusters `g = 1..G` (§6.2),

```
V_SW,CR = c_CR · (1/T²) Σ_g (Σ_{t∈g} ψ_t)(Σ_{t∈g} ψ_t)',   c_CR = G/(G−1) · (T−1)/(T−ng)
```

On D22 the cluster form is the binding one. The HC form is also reported
there (expected to undercover; descriptive).

### 3.6 Restrictions

All three restrictions are imposed by reparameterization, so no
constrained-sandwich step is needed:

- **adding-up**: equation `n` is dropped; its coefficients are recovered
  linearly;
- **homogeneity**: the price block uses `n1` relative log prices, so the
  `n`-th price coefficient is `−Σ` of the others;
- **symmetry**: `vec(bRaw) = Tθ` with the `idx` map (S's in-objective
  symmetry, decision D3).

Every reported parameter is a fixed linear map of `θ`:
`vec(bFull) = M T θ + m0` (`M`, `m0` from `_quaidsDirectFull`: the
n-th column by adding-up, the n-th gamma row by homogeneity; `m0` carries
the adding-up constant 1 of the first intercept). Hence
`V_full = M T V_SW T' M'`, which is singular by construction. Standard
errors are the square roots of its diagonal. Nothing is projected after
estimation.

### 3.7 Numerical details (frozen)

- `J_t`: the residual Jacobian of `_quaidsDirectSymJacobian` (forward
  differences, `h = 1e-6`, in S's scaled parameter `θ ./ scaleSym`) at the
  selected endpoint, mapped back with `diag(1 ./ scaleSym)`. The covariance
  is computed in the scaled parameter and transformed with
  `diag(scaleSym)` on both sides. P2 checks the Jacobian against central
  differences (relative difference ≤ 1e-5 on each entry with
  `|entry| > 1e-8`).
- `A`, `Q`: inverted with `invpd` under `trap 1`; failure, or any
  non-finite entry of `V_SW`, or a negative diagonal, sets
  `swAvailable = 0`. No pseudo-inverse, ridge or fallback.
- Elasticity standard errors: delta method with the analytic gradient of
  §7.2. P2 checks it against central differences (step
  `1e-6·max(1, |θ_j|)`, agreement ≤ 1e-6 relative).

## 4. Comparators (descriptive, never gated)

| ID | Covariance | Why |
| --- | --- | --- |
| **NV** naive sandwich | `c_HC (1/T²) Σ_t (A⁻¹ĝ_t)(A⁻¹ĝ_t)'` (cluster form on D22) | Shows the size of the two-step correction: `u` treated as known. |
| **IG** inverse information | `(1/T) A⁻¹` | The textbook ML covariance; ignores both the first stage and heteroskedasticity. |
| **H1** 0.6.1 robust HC1 form | the shipped `quaidsRobustFit()` formula (0.6.1, `src/quaidsrobust.src`): per-equation OLS bread `X'X` with `X = [intcptFull, relative prices, lx(θ̂), û]` at the MVP endpoint, HC1 meat with `k = ng` (CR1 on D22), symmetry not imposed; mapped to `θ` as `P V P'`, where `P` is the matrix of the unweighted projection `_quaidsDirectSymProj` | Decision Q3. It conditions on the estimated price index and on `û`, so it is not a valid covariance for this estimator; it is reported to quantify what the shipped robust SE would miss if applied to MVP output. |

`quaidsRobustFit()` takes a `quaidsOut`, which the MVP does not produce.
H1 is therefore a reimplementation of the same formula inside the A1 code,
checked in P2 against `quaidsRobustFit()` on a shipped fit (identical
`X`, residuals and `b`) to 1e-10.

## 5. Full-procedure bootstrap (the check)

### 5.1 What is resampled

One bootstrap replicate redraws the sample and reruns **the whole S
procedure** on it: the first stage (so `π̂*` and `û*` are re-estimated),
the Stone fit, the 16 starts from the replicate's own Stone fit (internal
seed 20261009, unchanged), LM, and the §5 selection of the design document.
It calls `_quaidsDirectSymFit()`, the S procedure that `_quaidsSymMvpFit()`
calls unchanged, so the replicate is the MVP's S estimate without the H
by-product (half the cost). Nothing in the procedure is held fixed at the
original sample's values.

- **iid designs and D21:** pairs bootstrap, `T` rows of
  `[w, intcpt, prices, totexp, instr]` drawn with replacement.
- **D22:** cluster bootstrap, `G` clusters drawn with replacement, every
  row of a drawn cluster kept, cluster ids relabelled. Cluster ids are
  `_quaidsDGPClusters(spec)` (contiguous blocks of 30, `ceil(t/30)`).
- Indices: `ceil(rndu(T, 1, state) * T)` (clusters: `G`) from the
  replicate's own state (§8). The global `rndseed` stream is never read or
  advanced.

### 5.2 Two bootstrap arms

**WB, warp-speed bootstrap, every design.** For Monte Carlo replication
`r`, one bootstrap sample is drawn from that replication's data and
`θ̂*_r` is computed (Giacomini, Politis and White 2013). Over the
replications of a design that returned a result in both fits, let
`q_α` be the α-quantile of `θ̂*_r − θ̂_r` (per target). Intervals:

- basic: `[θ̂_r − q_.975, θ̂_r − q_.025]`;
- percentile: `[θ̂_r + q_.025, θ̂_r + q_.975]`.

WB costs one extra fit per replication. It measures the coverage of
bootstrap intervals; it gives no per-replication bootstrap standard error.

**PB, per-replication bootstrap, a subset (§6.3).** For each selected
replication, `B = 199` bootstrap replicates; per target the bootstrap SE
(standard deviation over the eligible replicates), the percentile interval
(ranks 5 and 195 of 199) and `SE_boot / SE_SW`. PB checks WB and gives
the SE ratio.

### 5.3 Non-converged replicates

A replicate with `ok == 0` (no eligible start) is recorded with its
status and **excluded** from the bootstrap distribution; it is never
replaced, redrawn or refitted.

- WB: the failure count per design is reported. If more than 5% of a
  design's bootstrap fits fail, WB for that design is labelled
  **UNRELIABLE** and its coverage is shown but not interpreted.
- PB: a replication with more than 10 of 199 failed replicates gives no PB
  interval (counted as a miss in PB coverage, and listed).
- An `ok == 1` replicate that is a wrong basin is kept: the bootstrap
  checks the full procedure, wrong answers included.

### 5.4 How the check is read

Reported per binding design: WB basic and percentile coverage with the
same summaries as §9 (labelled with whether they would fall inside the §9
bands), and on the PB designs the median of `SE_boot / SE_SW` over
targets and replications. The check **agrees** on a design when WB basic
falls inside the §9 bands and the median SE ratio (where PB ran) is in
[0.8, 1.25]. Agreement or disagreement is published next to the gate
result and never changes it.

## 6. Designs

### 6.1 Source

All designs come from the E1 catalogue (`dev/DGP_CATALOGUE.md`,
`tests/quaidsdgp.src`, PR #21) at its merge commit `55dd33e`, called as
`_quaidsDGPDraw(id, seed)` or, for the one protocol-defined variant,
`_quaidsDGPGenerate(spec, seed)` with the named change. Truth is fixed
per design (spec field 19, paramSeed 20261223); Monte Carlo is over the
data seed, conditional on that truth. The fit is always
`quaidsFit`-style input: `w`, `intcpt = d`, `prices` (absolute log
prices), `totexp`, `instr = z`. On D22 the cluster covariance (§3.5) and the
cluster bootstrap (§5.1) use `clusterId =
_quaidsDGPClusters(_quaidsDGPSpec(22))`; the point estimate never sees it. The catalogue's original 20
designs had no heteroskedastic or clustered design; under P1 (§12; decision
Q1) PR #21 added D21 HET-AIDS and D22 CLUSTER-AIDS (head `3b2d4c3`,
catalogue §4.5). The spec now has 27 fields; fields 21-27 (heteroskedasticity,
clusters, number of instruments, `rhoMult`, cluster-level prices) are at
their neutral values (`hetA` 1, `hetB` 0, `nClust` 0, `icc` 0, `nInstr` 1,
`rhoMult` 1, `iccP` 0) in every design used here except D21 (fields 21-22)
and D22 (fields 23, 24, 27).

### 6.2 Design table

| k | Design | Axis | T | Role | R |
| ---: | --- | --- | ---: | --- | ---: |
| 1 | D01 BASE-AIDS | baseline | 3000 | **binding** | 1000 |
| 2 | D06 SMALL-T100-AIDS | sample size | 100 | **binding** | 1000 |
| 3 | A1-T250: D01 spec with field 2 (T) = 250 | sample size | 250 | **binding** | 1000 |
| 4 | D10 IV-MODERATE (`mu2` = 100) | instrument strength | 3000 | **binding** | 1000 |
| 5 | D15 CURV-INTERIOR-AIDS | curvature | 3000 | **binding** | 1000 |
| 6 | D16 CURV-BOUNDARY-AIDS (margin 0.001) | curvature (near boundary) | 3000 | **binding** | 1000 |
| 7 | D21 HET-AIDS (`h = 0.25 + 1.5 q(z)`) | heteroskedastic errors | 3000 | **binding** | 1000 |
| 8 | D22 CLUSTER-AIDS, G = 100 clusters of 30, icc 0.3 | clustered errors | 3000 | **binding** (cluster form) | 1000 |
| 9 | D11 IV-WEAK (`mu2` = 10) | instrument strength | 3000 | stress, descriptive | 1000 |
| 10 | D17 SHARE-BOUNDARY (share floor 0.0043) | share near zero | 3000 | descriptive | 500 |

A1-T250 has `mu2 = 250·0.3²/0.1² = 2250` and D01's truth exactly (only the
sample size differs). D06, D10, D11, D21, D22 and A1-T250 share D01's
truth, so the sample-size, instrument and error-structure axes are read
against the same parameters. D21's average error variance is 19% above
D01's (`E[h²] = 1.1875`) and its median first-stage F is 22784 (D01:
26871). D16's truth is 0.001 inside the curvature boundary (largest
reference-point Slutsky eigenvalue −0.001; curvature-consistent at every
sample-mean point the catalogue tested at T = 3000). The MVP does not
impose curvature, so its inference problem is regular: D16 tests that a
near-singular Slutsky block in the truth does not break the intervals, not
boundary inference.

**Not used, with reasons.** D02, D05, D07, D18 (fit as QUAIDS), D20:
QUAIDS, out of scope. D03 (N = 3): not needed for the claim's N = 5 scope;
owner may add it (cheap). D04 (N = 10): 170 s per MVP fit in the probe
(§11.1), about 47 h for R = 1000; excluded (decision Q6). D08, D09
(price variation): no inference question beyond D01 that the claim needs;
E4/D-C1. D12: near unidentified, nothing to measure. D13, D14: D-C2's
endogeneity-test designs. D18, D19: misspecified; coverage of a
pseudo-true value is a different estimand. D23 (L = 3, weak to
moderate) and D24 (curvature violated), added in the #21 review revision:
D23 is a weak-instrument stress design like D11, and D24 is for curvature-
constrained estimation; neither is needed for the claim.

### 6.3 PB subset

| k | Design | Replications with PB | B |
| ---: | --- | --- | ---: |
| 2 | D06 (T = 100) | r = 1..100 | 199 |
| 3 | A1-T250 | r = 1..100 | 199 |
| 1 | D01 (T = 3000) | r = 1..25 | 199 (SE ratio only; 25 is too few for PB coverage) |

### 6.4 Required properties of D21 and D22 (for P1; met at #21 head `3b2d4c3`)

The E1 author chose the construction. The designs must satisfy, and the
E1 test must check, the list below. At `3b2d4c3` every item is met and
tested (catalogue §4.5): D21 uses `a = 0.25`, `b = 1.5`
(`max h / min h = 7`, `E[h²] = 1.1875`); D22 has population intra-cluster
correlation 0.3 for `v` and every noise component, 90% of every log-price
component's variance between clusters, and `z`, `d` at observation level.

- **both:** D01's truth exactly (same spec fields 3, 9-13, 15-20), N = 5,
  T = 3000; shares strictly in (0, 1) on seeds 1-2000; rows sum to 1 within
  1e-12; the existing RNG isolation and drift-guard rules;
- **D21 HET-AIDS:** the share noise `eps_t` and the first-stage error
  `v_t` are both multiplied by `h_t = a + b·q_t`, where
  `q_t = (z_t + √3)/(2√3)` ∈ [0, 1] (z is a centred uniform with sd 1).
  So the variance moves with the instrument, the first-stage regressor,
  and through `v` with real expenditure. Required: `max h / min h ≥ 4`
  and `E[h²] ∈ [0.8, 1.25]` (so the average noise level stays at D01's).
  Recommended: `a = 0.25`, `b = 1.5`;
- **D22 CLUSTER-AIDS:** `G = 100` contiguous clusters of `m = 30`
  observations, cluster id `ceil(t/30)` (a fixed rule, so the generator
  keeps its six outputs; returned by `_quaidsDGPClusters(spec)`). Within a cluster: the price components are
  cluster-level (at least 80% of the log-price variance between clusters);
  the share-noise and first-stage errors each have intra-cluster
  correlation 0.3 ± 0.05 (a cluster component plus an observation
  component, rescaled so the total sd equals D01's); `z` and `d` stay
  observation-level.

## 7. Targets

### 7.1 Structural family (S)

Every distinct entry of `bFull` (all `n` goods, relative-price layout of
`_quaidsDirectFull`, the layout of `trueParams`): `alpha` and the
`d` row (`2n`), the upper triangle of the full symmetric gamma
(`n(n+1)/2`), `beta` (`n`) and `rho`, the u row (`n`). For N = 5:
10 + 15 + 5 + 5 = **35 targets**. Truth: `trueParams` from the
generator. P3 first confirms the layout: on a noiseless `rho = 0` variant
of D01 (spec field 9 = 0, field 8 = 0) `bFull` equals `trueParams` within
1e-8.

### 7.2 Elasticity family (E)

At the **population reference point** `P0`: all log prices 0, `d = 0`,
`u = 0`, `ln x = mu` (spec field 20; `mu = 1`), where `a(p) = 0` and
`b(p) = 1` for any parameter value, so `P0` is the same for every
replication and the truth. With `w_i(θ) = α_i + β_i·mu` (the model share
at `P0`; good `n` by adding-up):

```
expenditure     η_i    = 1 + β_i / w_i
uncompensated   ε_ij   = −δ_ij + (γ_ij − β_i α_j) / w_i
compensated     ε^c_ij = ε_ij + η_i w_j
```

These are the exact AIDS elasticities with the translog index evaluated at
`P0` (`Σ_k γ_jk ln p_k = 0` there). For N = 5: 5 + 25 + 25 =
**55 targets**. True values: the same formulas at the truth (where
`w_i = 1/N`; D17: its reference shares). P3 checks the true values against
the catalogue's reference elasticities (`dev/DGP_CATALOGUE.md` §6, from
`_quaidsElas()`): income and compensated own-price elasticities within 0.001 of
the printed 3-decimal values for every design used (checked by hand for
D01 good 1: 0.8635 and -0.7443). SEs: delta method from
`V_full` with the analytic gradient.
Elasticities at the sample mean are not used: their target would move
with every sample.

### 7.3 Intervals

For every target `τ` and covariance method `m`:
`τ̂ ± 1.959964·SE_m(τ̂)`. A replication **covers** `τ` when the interval
contains the true value. A replication where the estimator returned no
result (`ok == 0`) or the sandwich is unavailable (`swAvailable == 0`)
**counts as a miss for every target** (decision Q4). Conditional
coverage (over available replications only) is reported next to it.

## 8. Seeds

### 8.1 Seed blocks used elsewhere (inventory, 2026-12-23)

Searched: every file under `dev/`, `tests/`, `examples/`, the open PRs #21
and #24, `PROJECT_STATUS.md` and `dev/ROADMAP.md`.

| Range | Used by | Generator |
| --- | --- | --- |
| 1-30 | convergence-anderson pilot dev; PR-202 D1 dev | `_quaidsSyntheticDGP` |
| 1-200 | Anderson 200-seed sweep (`anderson_sweep_output.txt`) | same |
| 31-200 | E2 held-out confirmation; PR-202 H1 | same |
| 1-25 | D-C2.3 scan for the exogenous-mode tests (7 and 14 kept) | fixtures |
| 501-503, 601 (noise 6011), 602 | direct-LM prototype fixtures | fixtures |
| 1001-1030, 2001-2170, 2201-2370, 3001-3050 | symmetry study: dev, confirmation, revision reserve, reserved small-sample panel | `_quaidsSyntheticDGP` |
| 1001-1008, 1101-1110, 7, 204 | TVP Phase C, Q0, speed, reliability and B1/B2 design seeds; reserve; Stage 6 fixture; anchor | TVP DGPs |
| 6001-6200, 6201-6400 | PR-202 H2; PR-202 revision block | `_quaidsSyntheticDGP` |
| 1-2000 (data and curvature scans), 1-200 (first-stage F, correlations), 1, 2 (test; pseudo-true fits at T = 200000) | E1 catalogue validity scan (all 24 designs at #21 head `3b2d4c3`), calibration script `dev/dgp_catalogue_calibrate.e` and test | `quaidsdgp.src` |
| 70,000,000-72,999,999 | TVP B2 stream seeds (`seeds.csv`, `seeds_smoke.csv`) | `mrg32k3a` |
| 81,121,001-81,424,200 | TVP B3 (v1-v3.1) stream seeds | `mrg32k3a` |
| 20261009 | direct-LM internal start stream (fixed, not a data seed) | `rndKMn` |
| 20261103 | TVP B3 analysis resampling | |
| 20261223 | E1 paramSeed; D-C4 scenario generator (PR #24) | |
| 7, 10-15, 21, 23, 31, 43, 204, 777, 909, 4242, 12345 | individual test fixtures under `tests/` | various |

### 8.2 A1 blocks (fresh)

`k` = design index of §6.2, `r` = replication. All values are below
2^31 − 1 and disjoint from every range above; a search of the repository
(excluding numeric CSV output) found no use of 90,000,000-96,999,999.

| Block | Seed rule | r | Use |
| --- | --- | --- | --- |
| Dev data | 90,000,000 + 10,000·k + r | 1..50 | A2-dev: integrity, timing; no gate |
| Dev bootstrap | 90,500,000 + 10,000·k + r | 1..50 | A2-dev WB draws; PB with r ≤ 5 on k = 2 |
| **Confirmatory data** | 91,000,000 + 10,000·k + r | 1..R_k | data seed passed to the generator |
| **Confirmatory WB** | 92,000,000 + 10,000·k + r | 1..R_k | state of replication r's one WB resample |
| **Confirmatory PB** | 93,000,000 + 10,000·k + r | PB subset | one state, threaded through the 199 resamples in order |
| Revision | 94,000,000 / 95,000,000 / 96,000,000 + 10,000·k + r | 1..R_k | replaces the confirmatory blocks only after a protocol revision (§10.3) |

The timing probe used catalogue seed 5 on D01, D06 and D04 (inside E1's
validity-scan range, never an A1 block).

### 8.3 Seed guard

`a1_seeds.py --write seeds.csv` writes the frozen table (one row per
`(block, k, r)`); `--check` verifies it against the rule. The harness
refuses, before generating any data, a seed not in the requested block's
rows (the `confirm_analyze.py --mode` pattern). Dev and confirmatory runs
are separate invocations with separate output directories.

## 9. Gates and the pass/fail rule

Computed for **SW only**, per binding design `k ∈ {1..8}` and per family
`f ∈ {S, E}`, with R = 1000 and misses counted as in §7.3. Monte Carlo
error: at true coverage 0.95 one target's coverage has standard error
`sqrt(0.95·0.05/1000) = 0.0069`; every reported coverage has a Wilson 95%
interval (half-width about 0.0135 at 0.95).

| Gate | Definition | Rationale |
| --- | --- | --- |
| **C1 average** | mean coverage over the family's targets ∈ **[0.930, 0.970]** | ±2.9 MC SE even if all targets were perfectly correlated |
| **C2 worst target** | every target's coverage ∈ **[0.900, 0.990]** | 0.90 is 7.2 MC SE below nominal, 0.99 is 5.8 above, so MC noise alone essentially never fails it across 90 targets; it catches a target that is off by about 5 points |
| **C3 availability** | replications with `ok == 0` or `swAvailable == 0` ≤ **2%** (20 of 1000) | above that the coverage is about whether the method returns anything |

Families are gated separately; a design passes when C1, C2 and C3 pass
for both families. On D22 the gates use the cluster form.

**Pass rule.** A1's claim (§2.1) holds only if every binding design passes,
the integrity requirements of §10 held for the whole run, and the A2
independent review has no unresolved blocking finding.

**Fail rule.** Any binding design failing any gate → verdict **FAIL**,
published as is in `RESULTS.md` with every design's numbers. No gate is
reinterpreted, no design is dropped after the fact, and no rerun is made
for any reason except integrity (§10.2).

**Reported, never gated:** coverage of NV, IG, H1, WB (basic and
percentile) and PB; the HC form on D22; the stress and descriptive
designs (k = 9, 10); conditional coverage; per-target bias, Monte Carlo
SD of the estimate, mean and median SE per method, `SE/SD` ratios, median
interval width, and one-sided miss rates (lower vs upper tail); the
two-step correction size (`median SE_SW / SE_NV`); wrong-basin replications
(`pfErr > 1`) and their coverage; MVP status and selection diagnostics.

## 10. Run order and stop rules (stage A2)

### 10.1 Before any confirmatory output

1. **Freeze verification.** `python -I dev/experiments/a1_covariance/make_freeze_manifest.py --verify`
   prints `MANIFEST OK`.
2. **Symmetry manifest.** `sym_reissue_manifest.py verify` passes, and
   `quaidsdirectmvp_test.e` reports ALL CHECKS PASSED on the run commit:
   the point estimator is the studied one.
3. **Pre-run manifest.** `dev/experiments/a2_covariance/PRERUN_MANIFEST.json`
   records SHA-256 of the P2 and P3 code, `seeds.csv`, the analysis script
   and its unit tests, the A1 manifest digest, git HEAD and versions. It is
   committed before step 5. Nothing it lists changes afterwards.
4. **Dev run (A2-dev).** The dev blocks only: every design, r = 1..50,
   WB, and PB on k = 2 for r ≤ 5. Checks integrity, determinism and
   timing. It prints no coverage statistic to the operator until A2-dev
   is closed. It may lead to implementation or harness fixes only, never
   to a change of a formula, constant, design or gate. Its coverage
   numbers are published in A2 as development data, labelled as such.
5. **Seed guard** active (§8.3).

### 10.2 Confirmatory execution (once)

Designs in order k = 1..10, replications in ascending `r`, PB after the
design's main loop. One tgauss job per (design, block of 50 replications),
appending to per-design CSVs, so the run is resumable after a crash: a
block is rerun from its first replication, never from the middle, and the
rerun must reproduce any rows already written bit for bit.

- **Interim look:** one, after the first 50 replications of k = 1, for
  integrity and runtime only; it prints no coverage.
- **Determinism (integrity gate I1):** after the run, r = 1, 500, 1000 of
  k = 1, and r = 1 of every other design, rerun in a fresh process,
  reproduce every recorded field bit for bit, and the caller's `rndseed`
  state is unchanged by each call.
- **Integrity failure** (crash not explained by a resumable block, harness
  error, seed-guard trip, I1 difference, a manifest mismatch) → fix the
  cause, keep the failed outputs with a written reason, and rerun **all**
  replications of the affected design. After two integrity failures A2
  stops and the protocol needs a revision.

### 10.3 Revision

Any change to §2-§9 is a new protocol version with a new freeze manifest.
The confirmatory blocks are then retired and the revision blocks
(94-96,000,000) used; results of the retired run are published next to
the revised run. No efficacy peeking, no rerun for any reason other than
integrity, no gate loosened after any confirmatory output exists.

### 10.4 Machine rules

Long GAUSS studies run one at a time on this machine (roadmap §2.0). A2
starts only when no other long GAUSS study is running, never touches
`C:\gauss26\pkgs` (everything is `#include`d from the repository) and runs
one tgauss process at a time.

## 11. Runtime

### 11.1 Timing probe (2026-12-23)

One tgauss job, run from a scratch directory outside the repository with
`quaidsdgp.src` taken from PR #21's head (`4403090`): one
`_quaidsSymMvpFit()` call (H and S, each with its own first stage and 16
starts) per design, catalogue seed 5:

| Design | T | ok | Seconds per MVP fit |
| --- | ---: | :-: | ---: |
| D01 | 3000 | 1 | 8.24 |
| D06 | 100 | 1 | 0.76 |
| D04 (N = 10) | 3000 | 1 | 170.4 |

The machine was heavily shared at the time (CPU load about 91%, another
tgauss process running, 1.7 of 16 GB free), so these are pessimistic. One
fit per design; the variance is unknown. A1-T250 was not timed (estimated
2.5 s by interpolation). D21 and D22 did not exist yet at `4403090` (assumed
equal to D01; they have D01's size and truth).

### 11.2 Budget

Per replication: one MVP fit (point estimate and H) + one S fit for WB
(about half an MVP fit) + the covariances (one Jacobian; negligible
against 32 LM solves). From the probe, about 12.3 s at T = 3000, 1.1 s at
T = 100 and about 3.8 s at T = 250.

| Part | Fits | Estimate (loaded machine) |
| --- | --- | ---: |
| k = 1, 4-9 (T = 3000) | 7 x 1000 x 12.3 s | 23.9 h |
| k = 10 (D17) | 500 x 12.3 s | 1.7 h |
| k = 2 (D06), k = 3 (A1-T250) | 1000 x 1.1 s; 1000 x 3.8 s | 1.4 h |
| PB: D06, A1-T250, D01 | 100 x 199 x 0.38 s; 100 x 199 x 1.25 s; 25 x 199 x 4.1 s | 14.7 h |
| A2-dev | about 5% of the main loops plus PB r ≤ 5 on D06 | 1.5 h |
| **Total** | | **about 43 h** |

**Runtime cap: 72 h wall for the confirmatory run.** If the interim
projection exceeds it, A2 stops for feasibility. The owner may then reduce
the design list or PB, which is a protocol revision (§10.3). Per-fit wall
times are recorded; any fit over 900 s is listed. Timing is never a
decision input or a speed claim.

## 12. Prerequisite stages (before the A2 run)

| Stage | Content | Gate |
| --- | --- | --- |
| **P1** catalogue extension (E1) | Add D21 HET-AIDS and D22 CLUSTER-AIDS to `tests/quaidsdgp.src` and `dev/DGP_CATALOGUE.md` on PR #21 before it merges, satisfying §6.4; extend `quaids_dgp_test.e` (properties of §6.4, fingerprints pinned for the new designs). **Done at #21 head `3b2d4c3`** (catalogue §4.5), together with the #21 review revision, which re-pinned D16, D17 and D18 (D16 margin 1e-3, D17 rescaled, D18 `piz` 0.35) and added D23-D24; the fingerprints of D01-D15, D19 and D20 are unchanged, so D01, D06, D10, D11 and D15 are bit-identical, and D16 and D17 are used here in their revised form. **Merged** as `55dd33e`; fingerprints rechecked there (Status line). | E1 review; owner approval. Done. |
| **P2** covariance implementation | New private file `dev/prototypes/aids_direct_lm/quaidsdirectcov.src` (never `src/`, never an edit to a frozen file): `_quaidsSymMvpCov(mOut, w, intcpt, prices, totexp, instr, aCtl, clusterId)` returning a private struct with `V_SW` (HC and CR), `NV`, `IG`, `H1`, `swAvailable`, `V_full`, the elasticities at `P0` with their gradient, and SEs per method. Tests (CLAUDE.md: two independent checks): **(1)** a Python (numpy) replica of §3-§4, written by a different agent from this protocol's equations (not from the GAUSS code), on Blanciforti86 and one D01 draw (catalogue seed 5): every `V` within 1e-6 relative; **(2)** internal identities: the influence-function `V_SW` equals the stacked-GMM sandwich built from brute-force central differences of the stacked moments `[g; h]` in `(θ, π)` (1e-5 relative); `V_SW == NV` exactly when `ρ̂` is set to 0; cluster form with one observation per cluster equals the HC form up to `c_CR/c_HC`; `H1` equals `quaidsRobustFit()` on a shipped fit (1e-10); Jacobian and elasticity-gradient checks of §3.7; `û` bitwise equal to `mOut.u`. Guard scripts for a non-ok `mOut` and a bad `clusterId`. | Review; owner approval. |
| **P3** harness and analysis | `dev/experiments/a2_covariance/`: GAUSS harness (per design and block; resumable; records every field of §13.1), `a1_seeds.py` (seed table and `--check`), `a2_analyze.py` (gates exactly as §9) with unit tests on synthetic coverage tables (including the boundary values 0.930, 0.970, 0.900, 0.990 and 2%), `make_freeze_manifest.py` (in `dev/experiments/a1_covariance/`), the run script with per-job timeouts. | Review; then the freeze. |

P2 and P3 are written after this protocol is approved and may be written
before or after the freeze, but no confirmatory seed may run before the
freeze and the pre-run manifest (§10.1).

## 13. Outputs and analysis

### 13.1 Per replication (`out/k<k>_reps.csv`)

Design, `r`, seeds, MVP `ok`/`status`/`selStart`/`nEligible`/`crit`/
`marginOtherBasin`/`nearTie`, H fields `hOk`/`hCrit`, `pfErr` of S, wall
times (MVP, S-WB, covariance), `swAvailable`, and per target: estimate,
truth, SE for SW (HC and, on D22, CR), NV, IG and H1, the WB replicate
value, and the WB fit status. Values are written `%.17g`.

PB: `out/k<k>_pb.csv` with every replicate's status and target values.

### 13.2 Analysis (`a2_analyze.py`, run once over all outputs)

- the gate table of §9 per binding design and family, with Wilson intervals;
- the descriptive tables of §9 (every method, every design, per target and
  per family summaries; tails; widths; SE/SD ratios);
- WB quantiles per design and the check verdict of §5.4;
- availability, no-result and wrong-basin counts;
- runtime summary.

Outputs: `dev/experiments/a2_covariance/RESULTS.md`, `results.json`,
`tables.md`, and the CSVs. The independent A2 review
(`INDEPENDENT_REVIEW.md`) checks at least: both manifests verify at start
and end and the freeze precedes every confirmatory output; §10 was
followed (dev first, seed guard, one interim look, integrity-only reruns);
P2 matches §3-§4 formula by formula; the gates are computed as §9 defines,
with misses counted per §7.3; no overclaim beyond §2.

## 14. Freeze manifest plan

`dev/experiments/a1_covariance/FREEZE_MANIFEST.json` and the sidecar
`FREEZE_MANIFEST.sha256`, written by `make_freeze_manifest.py --write` and
checked by `--verify`, with the PR-202 D2 / symmetry conventions:
repository-relative paths, SHA-256 of each file's committed blob (CRLF
normalized to LF for text files), no timestamp, versions and git HEAD
recorded. It covers:

- this protocol and `dev/AIDS_DIRECT_LM_DESIGN.md`;
- the estimator: `quaidsdirect.src`, `quaidsdirectsym.src`,
  `quaidsdirectmvp.src`, `quaidsdirectmvp_test.e`, and
  `symmetry/SYM_FREEZE_MANIFEST.json` (the re-issued A0 manifest, by
  digest);
- the designs: `tests/quaidsdgp.src`, `tests/quaids_dgp_test.e` and
  `dev/DGP_CATALOGUE.md` at #21's merge commit `55dd33e` (with D21 and D22, the
  revised D16 and D17, and `dev/dgp_catalogue_calibrate.e`);
- the shipped files the estimator `#include`s: `src/quaids.sdf`,
  `src/quaidsutil.src`, `src/quaidsiv.src`, `src/quaidselas.src`,
  `src/quaidsslutzky.src`, `src/quaids.src`, and `src/quaidsrobust.src`
  (the H1 reference);
- the Blanciforti86 CSV (P2's cross-check data);
- `seeds.csv` and `a1_seeds.py` (seed rule), and the manifest script.

P2/P3 code, the analysis script and its tests are covered by the A2
pre-run manifest (§10.1), not this one, so they can be written after the
freeze. If a later shipped change touches a hashed `src/` file before A2
runs, the F4 rule applies (a documented additions-only re-issue after an
independent check, as in A0), or A2 waits.

## 15. Owner questions and decisions

All ten recommendations were accepted by the owner on 2026-12-23. The
Decision column is binding; the Recommendation column is kept as the
rationale.

| ID | Question | Options | Recommendation | Decision (binding) |
| --- | --- | --- | --- | --- |
| **Q1** | Heteroskedastic and clustered designs: the catalogue had none. | (a) Add D21/D22 to PR #21 before it merges (P1). (b) Merge #21 as is and add them in a later E1 revision. (c) Drop them from A1. | **(a).** #21 is still open, and one merge gives the freeze a single catalogue commit. (c) leaves the claim without the robustness it is meant to have. | **Decided (a)**, 2026-12-23: D21/D22 requirements go to PR #21 before it merges. |
| **Q2** | Bootstrap design. | (a) WB on every design plus PB (B = 199) on D06, A1-T250 (100 reps) and D01 (25 reps). (b) PB on every design (about 200x the cost of WB: weeks). (c) WB only. | **(a).** WB gives bootstrap coverage at one fit per replication; PB on the cheap small-T designs checks WB and gives the SE ratio. | **Decided (a)**, 2026-12-23. |
| **Q3** | Report the 0.6.1 robust HC1 form? | (a) Descriptive comparator H1 (§4). (b) Not at all. (c) Gate it too. | **(a).** It is not valid for this estimator (it conditions on the price index and on `û`), so gating it would test a known-wrong method; reporting it shows how far off a shipped robust SE would be on MVP output. | **Decided (a)**, 2026-12-23: H1 descriptive only. |
| **Q4** | How a missing result counts. | (a) As a miss for every target (§7.3), with a 2% availability gate. (b) Conditional coverage only. | **(a).** A user gets no interval in that case; conditional coverage is reported next to it. | **Decided (a)**, 2026-12-23. |
| **Q5** | Replications and bands. | R = 1000; C1 mean in [0.930, 0.970]; C2 every target in [0.900, 0.990]; C3 ≤ 2% missing. Alternatives: R = 2000 with C1 [0.935, 0.965] (about 2x runtime). | **As drafted.** The bands are wide enough that MC error alone essentially never fails them, and tight enough to catch a 3-point average or a 5-point single-target miss. | **Decided as drafted**, 2026-12-23: R = 1000, C1-C3 bands of §9. |
| **Q6** | D04 (N = 10). | (a) Exclude (claim limited to N = 5). (b) Descriptive, R = 100 (about +7 h). (c) Binding, R = 1000 (about +47 h). | **(a)** now; N = 10 waits for D-C1 with an analytic Jacobian. | **Decided (a)**, 2026-12-23: D04 excluded; claim limited to N = 5. |
| **Q7** | Runtime cap. | 72 h wall, resumable blocks, one study at a time. | **As drafted.** | **Decided as drafted**, 2026-12-23: 72 h wall cap. |
| **Q8** | Cluster count on D22. | (a) G = 100 only. (b) Also a G = 30 variant (fewer clusters, where CR1 is known to undercover; +4 h). | **(a)** for the binding claim; add (b) as descriptive if the owner wants the small-G picture before D-C1. | **Decided (a)**, 2026-12-23: G = 100 only. |
| **Q9** | Bread. | (a) Gauss-Newton `A` (§3.3). (b) Exact Hessian by finite differences of the gradient. | **(a).** They agree under correct specification, `A` reuses the frozen Jacobian code and is PD by construction; the exact Hessian adds second-difference noise. | **Decided (a)**, 2026-12-23: Gauss-Newton bread. |
| **Q10** | Elasticity evaluation point. | (a) Population reference point `P0` (§7.2). (b) Sample means per replication. | **(a).** The target is then fixed across replications; (b) would mix estimation and evaluation-point noise into "coverage". | **Decided (a)**, 2026-12-23: population reference point P0. |
