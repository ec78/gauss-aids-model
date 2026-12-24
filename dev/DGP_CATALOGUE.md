# DGP catalogue for demand-system evidence (roadmap stage E1)

Status: **E1 deliverable, revised after independent review** (2026-12-23;
review: findings 1-11 addressed, see section 9). Roadmap:
[`dev/ROADMAP.md`](ROADMAP.md), workstream E. This document and its
generator make **no evidence claim** about any estimator. They define the
data-generating designs that later protocols (A1, D-C1, D-C2, E4) may cite.
"Expected difficulty" below is a prior expectation used to pick designs, not
a measured result. Every other number in this document is a property of the
generated data or of the true parameters, reproduced by the committed
calibration script.

Files:
- Generator: [`tests/quaidsdgp.src`](../tests/quaidsdgp.src) (test-only,
  private procs; not in `src/`, not in any freeze manifest).
- Test: [`tests/quaids_dgp_test.e`](../tests/quaids_dgp_test.e), run by
  `tests/run_source_tests.ps1`, plus the guards
  `tests/guard_error_cases/dgp_invalid_data.e`, `dgp_unknown_id.e` and
  `dgp_bad_spec.e`.
- Calibration: [`dev/dgp_catalogue_calibrate.e`](dgp_catalogue_calibrate.e)
  regenerates every table in sections 4-8 (about 2 minutes; run from
  `dev/`).

## 1. Why a catalogue

Nearly all estimator evidence so far uses one DGP,
`_quaidsSyntheticDGP()` in `tests/quaidsfixtures.src` (N = 5, T = 3000).
Its alphas are `round(10*N(0,1))/10` draws (values such as -1.3 or 0.8),
completed to sum to one, its log prices are about 1 +/- 1, and it adds share
noise with standard deviation 2. Its "shares" are therefore not confined to
(0, 1). It has one strong instrument, and its truth changes with the seed.
It stays as is: frozen protocols and the direct-LM freeze manifests hash
`tests/quaidsfixtures.src`, so the catalogue is a new file and that file is
untouched.

The catalogue varies one thing at a time around a baseline (D01), so a
result on a design can be read against the baseline:

| Axis | Designs |
| --- | --- |
| Number of goods | D03 (N = 3), D01 (5), D05 (8), D04 (10) |
| Sample size | D06 (T = 100), D07 (250), D01 (3000) |
| Price variation | D08 (low), D01, D09 (high) |
| Instrument strength, one instrument | D01 (strong), D10 (moderate), D11 (weak), D12 (very weak) |
| Number of instruments | D23 (L = 3, weak to moderate); all others L = 1 |
| Endogeneity of expenditure | D13 (none), D14 (small), D01 (baseline); correlations in section 4.2 |
| Error structure | D21 (heteroskedastic in the instrument), D22 (clustered: errors with intra-cluster correlation 0.3, cluster-level prices); all others homoskedastic and independent |
| Curvature | D15, D20 (constructed curvature-consistent, margin 0.02), D16 (constructed near the boundary, margin 0.001), D24 (constructed to violate curvature, +0.02). The random-gamma designs happen to be curvature-consistent at the reference point too (D01: largest eigenvalue -0.032) |
| Share boundary | D17 (one good with reference share 0.03, guaranteed >= 0.0043) |
| Misspecification | D18 (strong QUAIDS truth fitted by AIDS), D19 (omitted demographics); pseudo-true values in section 5 |
| Model | AIDS truth: D01, D03, D04, D06, D08-D17, D19, D21-D24; QUAIDS truth: D02, D05, D07, D18, D20 |

### 1.1 Scope limits

Every design draws independent, equal-weight observations with no zero
shares. All designs except D21 have homoskedastic share noise and first-stage
error, all except D22 are unclustered, and all except D23 have one excluded
instrument. The share noise is equicorrelated across goods (covariance
proportional to `I - J/N`) and uniform, not normal. Not covered: sampling
weights, survey strata, zero shares or censoring (see
`_quaidsZeroSyntheticDGP()` in `tests/quaidsfixtures.src`), panel structure,
time-varying parameters, and combinations of features (for example a
clustered weak-instrument design). A protocol needing one of these builds it
from a catalogue spec by editing fields (section 2) and names the edit, or
asks for a catalogue addition.

## 2. How to use it

```gauss
#include quaidsdgp.src                     /* from tests/ */
{ w, intcpt, prices, totexp, instr, trueParams } = _quaidsDGPDraw(id, seed);
qOut = quaidsFit(w, intcpt, prices, totexp, instr, aCtl);
diffm = qOut.bS - trueParams;              /* same row layout */
clusterId = _quaidsDGPClusters(_quaidsDGPSpec(id));   /* D22 */
```

- **Layout.** Outputs and `trueParams` follow `_quaidsSyntheticDGP()`: rows
  `alpha | alpha_d | gamma (N rows) | beta | [lambda] | rho`, each 1 x N,
  matching `quaidsFit()`'s `qOut.bS`. `intcpt` is the demographic shifter
  `d`; `prices` are absolute log prices; `instr` is T x L. The test confirms
  the layout: on near-noiseless, `rho = 0` variants of eleven designs,
  `quaidsFit()` returns `bS` equal to `trueParams` within 1e-5. (D23 is
  checked for shape only: on near-noiseless overidentified data
  `quaidsFit()`'s overidentification statistic inverts a singular matrix.)
  With `rho != 0`, recovery is not exact even without share noise: the share
  equations load on the true first-stage error `v`, the estimator on its
  in-sample residual.
- **Specs.** `_quaidsDGPSpec(id)` returns the 27-field spec (field list in
  the file header). A protocol may copy a spec, change fields and pass it to
  `_quaidsDGPGenerate(spec, seed)`; it must name the change.
  `_quaidsDGPCheckSpec()` rejects a malformed spec with a clear message, and
  `_quaidsDGPShareBounds(spec)` gives guaranteed share bounds for any edit.
- **Invalid draws.** For every catalogue design the guaranteed lower share
  bound is positive and the upper bound below one (section 4.1, tested), so
  `_quaidsDGPGenerate()` cannot stop for any seed. For an edited spec whose
  bound is not positive, a long Monte Carlo should call
  `_quaidsDGPGenerateRaw()` and record `_quaidsDGPValidate()`'s `ok = 0` as
  an invalid draw instead of letting `_quaidsDGPGenerate()` stop the job.
- **Truth is fixed per design.** It is drawn from spec field 19
  (`paramSeed`, 20261223 for every catalogue design); the data come from
  `seed`. Monte Carlo over `seed` is therefore conditional on one truth. A
  protocol that wants its result to generalise over truths (A1 coverage, in
  particular) should add at least one replicate with a different field 19
  and say so.
- **Seeds.** The catalogue allocates no seeds. Each protocol fixes its own
  fresh seed blocks (roadmap 2.0).
- **Common random numbers.** For the same `seed`, designs with the same N
  and the same optional features share their underlying uniforms (for
  example D01 and D13 have identical `z`, `totexp` and `prices`). This is
  useful for paired comparisons, but results on different designs with the
  same seed are **not independent**; a protocol must not treat them as such.
- **Local alternatives.** Spec field 26 (`rhoMult`) scales the rounded
  `rho` row exactly, so `spec[26] = c` gives `c` times D01's `rho` in the
  same direction (tested for c = 0.1). Editing field 8 (`rhoScale`) instead
  re-rounds `rho` to 4 decimals, which distorts small `rho` values; use
  field 26 for power curves.
- **Determinism and isolation.** Both streams use GAUSS's state-threaded
  `{ x, state } = rndn/rndu(r, c, state)`; the global `rndseed` stream is
  never read or advanced. The same `(spec, seed)` gives bit-identical output
  on the same GAUSS build (tested on GAUSS 26.1.4). Draws for the optional
  features come after the base draws, so switching a feature on leaves every
  design without it unchanged (tested: clustering with `icc = iccP = 0` and L = 1
  reproduce D01 exactly).
- **Drift guard.** The test pins a fingerprint of every design's truth and
  seed-1 data. Any change that alters a design fails the test. A deliberate
  change must re-pin and add a row to section 9, and a protocol that cites a
  design should hash `tests/quaidsdgp.src` in its freeze manifest.
- **D-C2.** D-C2.3 put its noiseless exogenous fixture in
  `tests/quaidsfixtures.src` as planned in
  `dev/EXOGENOUS_EXPENDITURE_MODE_DESIGN.md` section 7 (additions only,
  manifests re-issued). Later D-C2 work (the D-C2.4 size/power study) should
  draw its designs from this catalogue (D13, D14 with `rhoMult`, D10-D12,
  D21-D23) rather than add further generators to the hashed file.

## 3. Model and construction

Model (the one `quaidsFit()` estimates, `alpha0 = 0`):

```
ln p_j = c + e_j                                common + idiosyncratic log price
totexp = mu + piz*sum_l z_l + dlt*d + v         first stage, Var(z_l) = 1
lx     = totexp - a(p),  a(p) = sum_j (alpha_j + d*alpha_d,j) ln p_j + .5 ln p' G ln p
w      = alpha + d*alpha_d + G ln p + beta*lx + lambda*lx^2/b(p) + eps + rho*v
b(p)   = exp(beta' ln p)
eps    = sig*h*(U - rowmean(U)),   v = sv*h*V
h      = hetA + hetB*q,  q = (z_1 + sqrt(3))/(2*sqrt(3)) in [0,1]   (h = 1: off)
```

The last share is set to one minus the others, so rows sum to one within
1e-12 (tested). All data-side draws (`c`, `e`, `z`, `d`, `V`, `U`) are
centred uniforms with unit standard deviation before scaling. In a clustered
design, `V` and every `U` component are `sqrt(1 - icc)*idiosyncratic +
sqrt(icc)*cluster` mixtures of such uniforms, so each keeps unit variance and
has intra-cluster correlation `icc`; the price components `c` and `e` are the
same mixtures with `iccP` (the between-cluster share of their variance); `z`
and `d` stay observation-level. Clusters are contiguous blocks
(`_quaidsDGPClusters`). Bounded draws make strictly positive shares
attainable without truncation or rejection, which would change the
conditional mean, and they make a guaranteed share bound computable
(`_quaidsDGPShareBounds`, interval arithmetic over every term).

Truth:

- **Reference point:** `ln p = 0`, `d = 0`, `lx = mu = 1`, so `a(p) = 0`
  and `b(p) = 1`. Reference shares `w*` are equal (`1/N`) except in D17.
- `beta`, `lambda`, `alpha_d`, `rho`: scale x N(0,1) draws for all N
  goods, demeaned, rounded to 4 decimals, last good completed (then `rho`
  times `rhoMult`). Demeaning, instead of completing an N-1 draw, stops the
  last good from absorbing the whole sum-zero residual.
- `alpha = w* - beta*mu - lambda*mu^2`, so the reference-point shares are
  exactly `w*` (tested).
- `G` (gamma), random designs: scale x symmetric N(0,1), double-centred,
  rounded, completed. Adding-up, homogeneity and symmetry hold exactly
  (tested).
- `G`, curvature designs (D15, D16, D20, D24): the leading (N-1) block is
  `-(A A' + margin*I) - K0` (D24: `-(A A' - margin*I) - K0`), where `K0` is
  the non-gamma part of the matrix `quaidsSlutzky()` evaluates, at the
  reference point, and `A = scale * lowmat(N(0,1))`. D16 and D24 zero `A`'s
  last column, so `A A'` is singular and the largest eigenvalue of the
  reference-point Slutsky block is exactly `-margin` (D16) or `+margin`
  (D24). The test recomputes it with an evaluation written independently of
  the generator's `K0`. These eigenvalues are of the leading (N-1) x (N-1)
  block; the nonzero eigenvalues of the full N x N matrix (which
  `quaidsSlutzky()` prints) differ in value, though negative
  semidefiniteness is equivalent.
- **Curvature at the sample mean.** `quaidsCurvatureFit()` evaluates
  curvature at the sample means of prices, log expenditure and the
  intercept columns, not at the reference point. The sample-mean point
  differs from the reference point by sampling noise, so the margin must
  exceed that noise for the truth to be curvature-consistent where the
  constrained estimator imposes it. Section 4.3 gives the largest eigenvalue
  of the true parameters evaluated at each sample's mean point. D16's margin
  (0.001) keeps the truth feasible at T = 3000 in every one of 2000 seeds
  (largest value -7.1e-4). At T = 100 it is positive in 11.3% of seeds, so a
  small-sample edit of D16 mixes feasible and slightly infeasible truths. A
  protocol using D16 at small T must evaluate curvature at the fixed
  reference point or report this rate. (The first version of D16 had margin
  1e-4, which made the truth infeasible at the sample mean in 10% of seeds
  even at T = 3000; that is why it was changed.)
- **Instrument strength** is set by the concentration parameter
  `mu2 = T*L*piz^2/sv^2`; the expected first-stage F is about
  `1 + mu2/L`. Weak designs fix `mu2`, so `piz` shrinks with `T`
  (weak-instrument asymptotics). Because `piz` is small there, `lx` varies
  mostly through `v` (sd 0.1 against 0.32 in D01).

## 4. Designs

Baseline values (D01): N = 5, T = 3000, AIDS truth, `psd` 0.10,
`pcommon` 0.05, `piz` 0.3, `sv` 0.10 (`mu2` = 27000), one instrument,
`rho` scale 0.10, `sig` 0.010, gamma scale 0.03, beta scale 0.03, lambda
scale 0.02 (QUAIDS designs), `alpha_d` scale 0.02, `dlt` 0, `mu` 1, no
heteroskedasticity, no clusters. Each row lists only what differs from D01.

### 4.1 Validity, instrument strength and reference curvature

Columns: concentration parameter `mu2`; guaranteed share bounds over all
seeds (`_quaidsDGPShareBounds`: smallest lower bound and largest upper
bound across goods); observed minimum and maximum share over seeds 1-2000
(all 24 x 2000 draws valid); median first-stage F over seeds 1-200 (joint F
for D23); largest eigenvalue of the reference-point Slutsky block.

| ID | Changes from D01 | `mu2` | Guaranteed bounds | Observed min / max | Median F | Ref. max eig |
| --- | --- | --- | --- | --- | --- | --- |
| D01 BASE-AIDS | none | 27000.0 | 0.0561 / 0.3439 | 0.0867 / 0.3150 | 26871.2 | -0.03222 |
| D02 BASE-QUAIDS | QUAIDS truth | 27000.0 | 0.0487 / 0.3669 | 0.0928 / 0.3097 | 26871.2 | -0.03234 |
| D03 N3-AIDS | N = 3, `sig` 0.015 | 27000.0 | 0.2517 / 0.4149 | 0.2718 / 0.3966 | 26997.0 | -0.11648 |
| D04 N10-AIDS | N = 10, `sig` 0.004, gamma/beta scale 0.01, `rho` 0.03, `alpha_d` 0.006 | 27000.0 | 0.0353 / 0.1647 | 0.0612 / 0.1382 | 26967.1 | -0.00952 |
| D05 N8-QUAIDS | N = 8, QUAIDS, `sig` 0.005, gamma/beta 0.012, lambda 0.008, `rho` 0.04, `alpha_d` 0.008 | 27000.0 | 0.0437 / 0.2062 | 0.0731 / 0.1747 | 26786.3 | -0.01458 |
| D06 SMALL-T100-AIDS | T = 100 | 900.0 | 0.0561 / 0.3439 | 0.0894 / 0.3111 | 844.4 | -0.03222 |
| D07 SMALL-T250-QUAIDS | T = 250, QUAIDS | 2250.0 | 0.0487 / 0.3669 | 0.0956 / 0.3075 | 2191.6 | -0.03234 |
| D08 PRICE-LOW | `psd` 0.02, `pcommon` 0.01 | 27000.0 | 0.0722 / 0.3278 | 0.0922 / 0.3096 | 26871.2 | -0.03222 |
| D09 PRICE-HIGH | `psd` 0.30, `pcommon` 0.20 | 27000.0 | 0.0124 / 0.3876 | 0.0638 / 0.3378 | 26871.2 | -0.03222 |
| D10 IV-MODERATE | `mu2` = 100 | 100.0 | 0.0694 / 0.3306 | 0.0973 / 0.3057 | 103.1 | -0.03222 |
| D11 IV-WEAK | `mu2` = 10 | 10.0 | 0.0700 / 0.3300 | 0.0972 / 0.3062 | 11.1 | -0.03222 |
| D12 IV-VERYWEAK | `mu2` = 2 | 2.0 | 0.0702 / 0.3298 | 0.0971 / 0.3063 | 2.5 | -0.03222 |
| D13 EXOG-NULL | `rho` = 0 | 27000.0 | 0.0611 / 0.3389 | 0.0851 / 0.3194 | 26871.2 | -0.03222 |
| D14 EXOG-LOCAL | `rho` scale 0.02 (re-rounded; for power curves use `rhoMult`, section 2) | 27000.0 | 0.0601 / 0.3399 | 0.0857 / 0.3184 | 26871.2 | -0.03222 |
| D15 CURV-INTERIOR-AIDS | curvature-consistent, margin 0.02, A scale 0.10, `psd` 0.05 | 27000.0 | 0.0486 / 0.3514 | 0.0792 / 0.3195 | 26871.2 | -0.02265 |
| D16 CURV-BOUNDARY-AIDS | near boundary, margin 0.001, A scale 0.10, `psd` 0.05 | 27000.0 | 0.0453 / 0.3547 | 0.0768 / 0.3214 | 26871.2 | -0.00100 |
| D17 SHARE-BOUNDARY | `w*_1` = 0.03, `psd` 0.05, `sig` 0.0015, gamma/beta 0.01, `rho` 0.015, `alpha_d` 0.003 | 27000.0 | 0.0043 / 0.2674 | 0.0099 / 0.2578 | 26871.2 | -0.02046 |
| D18 MISSPEC-QUAIDS-STRONG | QUAIDS, lambda scale 0.05, `piz` 0.35 | 36750.0 | 0.0137 / 0.4101 | 0.0927 / 0.3177 | 36606.9 | -0.03240 |
| D19 MISSPEC-OMITTED-DEMO | `alpha_d` scale 0.03, `dlt` 0.25 | 27000.0 | 0.0077 / 0.3923 | 0.0626 / 0.3392 | 26871.2 | -0.03222 |
| D20 CURV-INTERIOR-QUAIDS | D15 with QUAIDS truth | 27000.0 | 0.0412 / 0.3711 | 0.0858 / 0.3161 | 26871.2 | -0.02265 |
| D21 HET-AIDS | eps and v both x h = 0.25 + 1.5 q(z): max/min h 7, E[h^2] 1.1875 | 27000.0 | 0.0280 / 0.3720 | 0.0721 / 0.3137 | 22783.6 | -0.03222 |
| D22 CLUSTER-AIDS | 100 contiguous clusters of 30; `icc` 0.3 for v and every noise component; `iccP` 0.9 for every log-price component | 27000.0 | 0.0363 / 0.3637 | 0.0842 / 0.3163 | 27226.0 | -0.03222 |
| D23 IV-L3 | L = 3 instruments, total `mu2` = 30 (10 per instrument) | 30.0 | 0.0695 / 0.3305 | 0.0971 / 0.3064 | 10.5 | -0.03222 |
| D24 CURV-VIOLATED-AIDS | curvature violated, +0.02, A scale 0.10, `psd` 0.05 | 27000.0 | 0.0416 / 0.3584 | 0.0740 / 0.3244 | 26871.2 | 0.02000 |

**Shared truth.** D06, D08-D12 and D21-D23 have D01's truth exactly; D13
and D14 differ from D01 only in the `rho` row; D07 has D02's truth; D19
differs from D01 only in `alpha_d` (all tested). So sample size,
price variation, instrument strength, endogeneity, heteroskedasticity and
clustering effects are read against the same parameters.

### 4.2 Endogeneity strength

Correlation between the endogenous part of each share equation's error and
the whole error, `Corr(rho_i*v, rho_i*v + eps_i) = |rho_i| sv / sqrt(rho_i^2
sv^2 + sig^2 (1 - 1/N))`, from the true `rho` and the unconditional
variances. These are unchanged in D21 (both parts of the error are
scaled by the same `h`, so the per-observation correlation is unchanged)
and in D22 (the cluster mixtures keep unit variance). Goods in order 1..N.

| Designs | Correlation per good |
| --- | --- |
| D01, D02, D06, D07, D08, D09, D10, D11, D12, D15, D16, D17, D18, D19, D20, D21, D22, D23, D24 | 0.31 / 0.62 / 0.89 / 0.77 / 0.35 |
| D03 | 0.21 / 0.34 / 0.50 |
| D04 | 0.47 / 0.25 / 0.62 / 0.49 / 0.58 / 0.57 / 0.30 / 0.65 / 0.75 / 0.52 |
| D05 | 0.86 / 0.79 / 0.61 / 0.88 / 0.45 / 0.57 / 0.56 / 0.75 |
| D13 | 0.00 / 0.00 / 0.00 / 0.00 / 0.00 |
| D14 | 0.06 / 0.16 / 0.36 / 0.23 / 0.07 |

So the baseline is strongly endogenous in some equations (good 3: 0.89),
D14 is a small alternative (0.06-0.36), and D13 is the exogenous null. In
D19, `Corr(d, totexp) = dlt / sqrt(L*piz^2 + dlt^2 + sv^2) = 0.62`.

### 4.3 Curvature at the sample-mean point

Largest eigenvalue of the leading (N-1) Slutsky block for the **true**
parameters, evaluated at each sample's mean point (the point
`quaidsCurvatureFit()` uses), over seeds 1-2000; "T = 100" is the design
with only `T` changed.

| Design | T | Min / median / max | Share positive |
| --- | --- | --- | --- |
| D15-CURV-INTERIOR-AIDS | 3000 | -2.34e-02 / -2.26e-02 / -2.14e-02 | 0.0% |
| D15-CURV-INTERIOR-AIDS | 100 | -2.35e-02 / -2.24e-02 / -1.62e-02 | 0.0% |
| D16-CURV-BOUNDARY-AIDS | 3000 | -1.25e-03 / -9.88e-04 / -7.05e-04 | 0.0% |
| D16-CURV-BOUNDARY-AIDS | 100 | -1.90e-03 / -7.25e-04 / 3.23e-03 | 11.3% |
| D20-CURV-INTERIOR-QUAIDS | 3000 | -2.34e-02 / -2.26e-02 / -2.14e-02 | 0.0% |
| D20-CURV-INTERIOR-QUAIDS | 100 | -2.35e-02 / -2.25e-02 / -1.60e-02 | 0.0% |
| D24-CURV-VIOLATED-AIDS | 3000 | 1.98e-02 / 2.00e-02 / 2.03e-02 | 100.0% |
| D24-CURV-VIOLATED-AIDS | 100 | 1.91e-02 / 2.03e-02 / 2.44e-02 | 100.0% |
### 4.4 Intended use and expected difficulty

Uses: **A1** = covariance study (direct-LM sandwich, two-step correction,
bootstrap); **D-C1** = validation of the full-information estimator;
**E4** = descriptive re-measurement of the shipped estimators; **D-C2** =
exogenous-expenditure mode, endogeneity-test size and power, weak-IV
reporting.

What the scope limits (section 1.1) mean for those uses:
- **A1.** Under the homoskedastic, independent errors of D01-D20 and D23-D24
  the sandwich and the classical covariance agree asymptotically, so those
  designs test coverage and the generated-regressor (`u`) correction but
  cannot show what the sandwich adds. That needs D21 (heteroskedastic) and,
  for a cluster-robust covariance, D22. The catalogue has no design that
  combines heteroskedasticity or clustering with small T or weak
  instruments.
- **D-C2.** The homoskedastic, single-instrument designs support the
  classical endogeneity test and the classical partial F only. The robust
  (HC) partial F and robust endogeneity test need D21; the cluster (CR1)
  versions need D22; the Stock-Yogo lookup for L > 1 needs D23. Size of the
  endogeneity test: D13 (and D13 edited with D21/D22 features); power: D01,
  D14, or D01 with `rhoMult` (section 2).
- **Not supported by any design:** sampling weights, survey designs, zero
  shares (section 1.1).

| ID | Intended use | Expected difficulty (prior, untested) |
| --- | --- | --- |
| D01 | A1 (classical errors only), D-C1, E4, D-C2 (strong alternative, classical tests) | Low. Strong instrument, small noise, every parameter well identified; the reference design. |
| D02 | A1 (QUAIDS, if A4 admits it; classical errors), D-C1, E4 | Moderate to high. `lx` is centred at 1 with sd 0.32, so `lx` and `lx^2` are highly collinear and lambda is weakly separated from beta (as in typical real data). |
| D03 | D-C1, E4 | Low. Few parameters. |
| D04 | A1 (classical errors), D-C1, E4 | Moderate. 45 free symmetric gamma parameters, shares near 0.1, more room for ill-conditioning. |
| D05 | D-C1, E4 | High. Many parameters plus QUAIDS collinearity. |
| D06 | A1 (small-sample coverage, classical errors), E4 | High variance; asymptotic SEs and two-step corrections may undercover. Covers the small-sample panel (U7) the symmetry protocol did not run. |
| D07 | A1 (QUAIDS, classical errors), E4 | High: small sample and QUAIDS together. |
| D08 | E4, D-C1 | Gamma weakly identified (little relative-price variation); beta unaffected. Expect wide gamma SEs and unstable elasticities. |
| D09 | E4, D-C1 | Gamma well identified; the translog index matters more, so the Stone-index approximation (LA-AIDS) is expected to drift further from the truth. Its guaranteed lower share bound (0.012) is the smallest among the non-boundary designs. |
| D10 | A1 (classical), D-C2 (weak-IV reporting, L = 1) | Moderate. IV estimates noisier; F well above the F = 10 rule of thumb but far below D01. |
| D11 | D-C2 (weak-IV reporting, L = 1), A1 (stress) | High. Beta and the u-row poorly identified; control-function estimates pulled toward OLS; Wald inference unreliable. |
| D12 | D-C2 (weak-IV reporting, L = 1), stress only | Near unidentified through the instrument; any point claim is expected to fail. |
| D13 | D-C2 (classical endogeneity-test size; exogenous and IV modes both consistent), E4 | Low. Under the null the u-row is zero. |
| D14 | D-C2 (classical local power) | Low for estimation; the test question is power at small correlations (0.06-0.36, section 4.2). |
| D15 | D-C1, E4, curvature (`quaidsCurvatureFit()`) checks | Low to moderate. Truth constructed curvature-consistent with margin 0.02, feasible at every sample-mean point tested; constrained and unconstrained fits should agree as T grows. Gamma is about 4x larger than in D01. |
| D16 | Curvature boundary behaviour, B workstream diagnostics, E4 | High for inference. Truth 0.001 inside the boundary; unconstrained estimates are expected to violate curvature in a large share of samples; boundary inference is nonstandard. Feasible at the sample mean at T = 3000 (section 4.3), not reliably at small T. |
| D17 | E4, D-C1 (share-boundary behaviour) | Moderate. Good 1's shares are guaranteed >= 0.0043 (observed minimum 0.0099); its elasticities divide by a small share and are expected to be noisy. Not a censoring design (no zeros; see `_quaidsZeroSyntheticDGP()`). |
| D18 | E4 and D-C1 misspecification checks; power of `quaidsQuadraticTest()` | Fitted by AIDS (`aCtl.linear = 1`) the model is misspecified: section 5 gives the pseudo-true target, which differs from the structural beta by up to 0.054. Fitted by QUAIDS it is a strong-lambda QUAIDS design. |
| D19 | E4, D-C1 misspecification checks, D-C2 (mode comparison); later D-C3 (demographics) | Fit with `intcpt = 0` to omit `d`. In IV mode the control function absorbs the omitted `d` (it enters log expenditure linearly), so the pseudo-true beta stays within 0.001 of the truth and the bias goes to the u row; in exogenous mode beta is biased (section 5). Fit with `d` it is a well-specified design. |
| D20 | D-C1 (QUAIDS), curvature checks | Moderate to high: QUAIDS collinearity as in D02, with curvature-consistent truth. |
| D21 | A1 (sandwich vs classical; the A1 protocol's binding heteroskedastic design), D-C2 (HC partial F, robust endogeneity test), E4 | Moderate. Point estimation as D01; error variance moves with the instrument and, through `v`, with real expenditure; classical SEs expected to be wrong in size, robust ones not. |
| D22 | A1 (cluster-robust covariance; the A1 protocol's binding clustered design), D-C2 (CR1 partial F, cluster endogeneity test), E4 | Moderate. 100 clusters of 30 (id `ceil(t/30)`, from `_quaidsDGPClusters(spec)`); intra-cluster correlation 0.3 in `v` and the share noise, 90% of the log-price variance between clusters, so price effects rest on about 100 effective price points; classical and HC SEs expected to understate uncertainty. |
| D23 | D-C2 (weak-IV reporting with L = 3, Stock-Yogo lookup), A1 (stress) | High for beta and the u row (expected F about 11); overidentified. |
| D24 | Curvature-constrained estimation under a false restriction (`quaidsCurvatureFit()`), B workstream diagnostics | Truth violates curvature (+0.02) at the reference point and at every sample-mean point tested; the constrained estimator is misspecified and should not recover the truth. |

### 4.5 D21 and D22 against the A1 covariance protocol

D21 and D22 were built to the requirements in section 6.4 of the draft
direct-LM covariance protocol (`dev/AIDS_DIRECT_LM_COVARIANCE_PROTOCOL.md`,
PR #27), which names them D21 HETERO-AIDS and D22 CLUSTER-AIDS. Each
requirement and how it is met (checked by `tests/quaids_dgp_test.e`;
numbers from calibration section G):

| Requirement | D21 / D22 |
| --- | --- |
| D01's truth exactly (spec fields 3, 9-13, 15-20), N = 5, T = 3000 | Both (tested: fields and `trueParams` equal D01's) |
| Shares strictly in (0,1) on seeds 1-2000; rows sum to 1 within 1e-12 | Both, for every seed: guaranteed bounds 0.0280-0.3720 (D21) and 0.0363-0.3637 (D22) |
| RNG isolation and drift guard | Both (tested; fingerprints pinned) |
| D21: `eps_t` and `v_t` both multiplied by `h_t = a + b*q_t`, `q_t = (z_t + sqrt(3))/(2*sqrt(3))` | `a = 0.25`, `b = 1.5` (the recommended values); tested exactly: D21's `v` and `eps` equal D01's (same seed) times `h(z)` |
| D21: `max h / min h >= 4`, `E[h^2]` in [0.8, 1.25] | 7.0 and 1.1875 |
| D22: G = 100 contiguous clusters of 30, id `ceil(t/30)` | Yes (tested) |
| D22: at least 80% of the log-price variance between clusters | Population 0.90 for every price component; estimated 0.898-0.899 (seeds 1-200) |
| D22: intra-cluster correlation of share noise and first-stage error 0.3 +/- 0.05, total sd as D01's | Population 0.3 exactly, unit-variance mixtures; estimated 0.297-0.300 (seeds 1-200); tested within 0.3 +/- 0.05 and sd within 5% of D01's |
| D22: `z` and `d` observation-level | Yes; estimated intra-cluster correlation -0.001 and 0.000 |

Note that E[h^2] = 1.1875 makes D21's average error variance 19% above
D01's (within the protocol's band), and that in D21 the median first-stage
F (22784) is below D01's because `v`'s variance moves with the instrument.

## 5. Pseudo-true values for the misspecified fits

A misspecified fit converges to a pseudo-true value, not to `trueParams`, so
bias on D18 and D19 must be measured against the pseudo-true value
(otherwise it mixes the projection with finite-sample bias). Values below
are the large-sample targets of iterated AIDS (`aCtl.linear = 1`,
`homogenous = 1`, `maxiter` 200, `err` 1e-8), each the average of two fits at
T = 200000 (`dev/dgp_catalogue_calibrate.e` section F; every fit converged
in 4-5 iterations). The largest seed-to-seed difference is a Monte Carlo
error indicator. Rows follow the fit's own `qOut.bS` layout. They are also
returned by `_quaidsDGPPseudoTrue(id, exog)`, and the test checks their
layout and the pattern described here. These are fixture facts about the
target, not estimator evidence.

- **D18 fitted by AIDS.** Beta moves by up to 0.054 from the structural
  beta (good 2: 0.0242 against -0.0294); gamma and `alpha_d` move little.
- **D19 fitted without `d`, IV mode.** The first-stage residual becomes
  `v + dlt*d` (minus its projection), so the u row absorbs the omitted term.
  Its pseudo-true value is `(rho*sv^2 + alpha_d*dlt)/(sv^2 + dlt^2)`
  (good 1: (0.0288*0.01 + 0.0625*0.25)/0.0725 = 0.2195, against 0.2190
  estimated), and beta stays within 0.001 of the truth. This is the result
  of `d` entering log expenditure linearly; it is not a general robustness
  property.
- **D19 fitted without `d`, exogenous mode.** No control function: beta is
  biased by both the omitted `d` and the endogeneity of `v` (good 1:
  0.0682 against -0.0273).

#### D18-MISSPEC-QUAIDS-STRONG, fitted by iterated AIDS (IV mode); max seed difference 7.8e-04

| row | good 1 | good 2 | good 3 | good 4 | good 5 |
| --- | --- | --- | --- | --- | --- |
| alpha | 0.1930 | 0.1795 | 0.1866 | 0.2529 | 0.1880 |
| alpha_d | 0.0417 | -0.0132 | 0.0059 | -0.0165 | -0.0179 |
| gamma_1. | 0.0111 | 0.0220 | -0.0113 | 0.0019 | -0.0237 |
| gamma_2. | 0.0220 | -0.0041 | 0.0114 | -0.0036 | -0.0257 |
| gamma_3. | -0.0113 | 0.0114 | 0.0052 | -0.0140 | 0.0087 |
| gamma_4. | 0.0019 | -0.0036 | -0.0140 | -0.0045 | 0.0201 |
| gamma_5. | -0.0237 | -0.0257 | 0.0087 | 0.0201 | 0.0206 |
| beta | 0.0095 | 0.0242 | 0.0111 | -0.0554 | 0.0107 |
| u | 0.0291 | 0.0702 | -0.1736 | 0.1078 | -0.0335 |

#### D19-MISSPEC-OMITTED-DEMO, fitted without d (IV mode); max seed difference 2.4e-03

| row | good 1 | good 2 | good 3 | good 4 | good 5 |
| --- | --- | --- | --- | --- | --- |
| alpha | 0.2268 | 0.2295 | 0.1543 | 0.2192 | 0.1701 |
| gamma_1. | 0.0116 | 0.0214 | -0.0104 | 0.0011 | -0.0237 |
| gamma_2. | 0.0214 | -0.0045 | 0.0124 | -0.0043 | -0.0249 |
| gamma_3. | -0.0104 | 0.0124 | 0.0041 | -0.0141 | 0.0079 |
| gamma_4. | 0.0011 | -0.0043 | -0.0141 | -0.0029 | 0.0203 |
| gamma_5. | -0.0237 | -0.0249 | 0.0079 | 0.0203 | 0.0204 |
| beta | -0.0267 | -0.0295 | 0.0457 | -0.0192 | 0.0298 |
| u | 0.2190 | -0.0586 | 0.0069 | -0.0705 | -0.0968 |

#### D19-MISSPEC-OMITTED-DEMO, fitted without d (exogenous mode); max seed difference 1.2e-03

| row | good 1 | good 2 | good 3 | good 4 | good 5 |
| --- | --- | --- | --- | --- | --- |
| alpha | 0.1319 | 0.2549 | 0.1513 | 0.2497 | 0.2121 |
| gamma_1. | 0.0079 | 0.0259 | -0.0149 | 0.0049 | -0.0238 |
| gamma_2. | 0.0259 | -0.0066 | 0.0137 | -0.0065 | -0.0265 |
| gamma_3. | -0.0149 | 0.0137 | 0.0039 | -0.0126 | 0.0099 |
| gamma_4. | 0.0049 | -0.0065 | -0.0126 | -0.0050 | 0.0191 |
| gamma_5. | -0.0238 | -0.0265 | 0.0099 | 0.0191 | 0.0212 |
| beta | 0.0682 | -0.0549 | 0.0487 | -0.0498 | -0.0122 |

## 6. True elasticities at the reference point

Income elasticities and compensated own-price elasticities of the true
parameters at the reference point (`ln p = 0`, `d = 0`, `lx = mu`), from
`src/quaidselas.src`'s `_quaidsElas()` (calibration section E). Goods in
order 1..N. Elsewhere in the sample the true elasticities vary with prices
and expenditure; a protocol comparing estimated elasticities should evaluate
the truth at the same point as the estimate.

| Designs | Income | Compensated own-price |
| --- | --- | --- |
| D01, D06, D08, D09, D10, D11, D12, D13, D14, D19, D21, D22, D23 | 0.863 / 0.853 / 1.228 / 0.905 / 1.150 | -0.744 / -0.818 / -0.767 / -0.814 / -0.695 |
| D02, D07 | 0.938 / 0.960 / 1.159 / 0.832 / 1.111 | -0.746 / -0.820 / -0.770 / -0.812 / -0.696 |
| D03 | 1.010 / 0.936 / 1.054 | -0.707 / -0.732 / -0.699 |
| D04 | 0.879 / 0.941 / 0.817 / 0.896 / 0.990 / 1.258 / 1.074 / 0.945 / 0.985 / 1.215 | -0.947 / -0.842 / -0.843 / -0.872 / -0.947 / -0.900 / -0.913 / -1.057 / -0.999 / -0.964 |
| D05 | 1.114 / 0.841 / 1.132 / 0.850 / 1.225 / 0.823 / 0.862 / 1.153 | -0.876 / -0.817 / -0.921 / -0.764 / -0.969 / -0.740 / -1.004 / -0.941 |
| D15 | 0.863 / 0.853 / 1.228 / 0.905 / 1.150 | -0.163 / -0.446 / -0.169 / -0.251 / -0.793 |
| D16 | 0.863 / 0.853 / 1.228 / 0.905 / 1.150 | -0.068 / -0.351 / -0.074 / -0.121 / -0.377 |
| D17 | 0.697 / 0.960 / 1.063 / 0.974 / 1.041 | -0.851 / -0.763 / -0.750 / -0.761 / -0.729 |
| D18 | 1.047 / 1.121 / 1.055 / 0.723 / 1.053 | -0.746 / -0.818 / -0.772 / -0.807 / -0.696 |
| D20 | 0.938 / 0.960 / 1.159 / 0.832 / 1.111 | -0.163 / -0.446 / -0.169 / -0.251 / -0.793 |
| D24 | 0.863 / 0.853 / 1.228 / 0.905 / 1.150 | 0.037 / -0.246 / 0.031 / -0.016 / 0.043 |

D24's positive compensated own-price elasticities for goods 1, 3 and 5 are
the curvature violation showing up.

## 7. True parameters

Full `trueParams` for each distinct truth, rounded to 4 decimals. Exact
values: the `trueParams` output of `_quaidsDGPDraw(id, seed)` for any seed.
Random-design gamma, beta, lambda, `alpha_d` and `rho` are exact at 4
decimals. Alpha is exact at 4 decimals only where `w*` is (not D03, whose
`w* = 1/3` gives alpha = 0.330033 / 0.354533 / 0.315433). Gamma
and alpha in the curvature designs (D15, D16, D20, D24) are not rounded in
the generator. Rows are `alpha | alpha_d | gamma | beta | [lambda] | rho`.
D06, D08-D12 and D21-D23 equal D01; D07 equals D02.

#### D01-BASE-AIDS

| row | good 1 | good 2 | good 3 | good 4 | good 5 |
| --- | --- | --- | --- | --- | --- |
| alpha | 0.2273 | 0.2294 | 0.1543 | 0.2190 | 0.1700 |
| alpha_d | 0.0417 | -0.0132 | 0.0059 | -0.0165 | -0.0179 |
| gamma_1. | 0.0104 | 0.0217 | -0.0106 | 0.0016 | -0.0231 |
| gamma_2. | 0.0217 | -0.0044 | 0.0123 | -0.0044 | -0.0252 |
| gamma_3. | -0.0106 | 0.0123 | 0.0045 | -0.0142 | 0.0080 |
| gamma_4. | 0.0016 | -0.0044 | -0.0142 | -0.0031 | 0.0201 |
| gamma_5. | -0.0231 | -0.0252 | 0.0080 | 0.0201 | 0.0202 |
| beta | -0.0273 | -0.0294 | 0.0457 | -0.0190 | 0.0300 |
| rho (u) | 0.0288 | 0.0705 | -0.1733 | 0.1074 | -0.0334 |

#### D02-BASE-QUAIDS

| row | good 1 | good 2 | good 3 | good 4 | good 5 |
| --- | --- | --- | --- | --- | --- |
| alpha | 0.2199 | 0.2187 | 0.1612 | 0.2263 | 0.1739 |
| alpha_d | 0.0417 | -0.0132 | 0.0059 | -0.0165 | -0.0179 |
| gamma_1. | 0.0104 | 0.0217 | -0.0106 | 0.0016 | -0.0231 |
| gamma_2. | 0.0217 | -0.0044 | 0.0123 | -0.0044 | -0.0252 |
| gamma_3. | -0.0106 | 0.0123 | 0.0045 | -0.0142 | 0.0080 |
| gamma_4. | 0.0016 | -0.0044 | -0.0142 | -0.0031 | 0.0201 |
| gamma_5. | -0.0231 | -0.0252 | 0.0080 | 0.0201 | 0.0202 |
| beta | -0.0273 | -0.0294 | 0.0457 | -0.0190 | 0.0300 |
| lambda | 0.0074 | 0.0107 | -0.0069 | -0.0073 | -0.0039 |
| rho (u) | 0.0288 | 0.0705 | -0.1733 | 0.1074 | -0.0334 |

#### D03-N3-AIDS

| row | good 1 | good 2 | good 3 |
| --- | --- | --- | --- |
| alpha | 0.3300 | 0.3545 | 0.3154 |
| alpha_d | -0.0002 | 0.0065 | -0.0063 |
| gamma_1. | -0.0133 | 0.0122 | 0.0011 |
| gamma_2. | 0.0122 | -0.0223 | 0.0101 |
| gamma_3. | 0.0011 | 0.0101 | -0.0112 |
| beta | 0.0033 | -0.0212 | 0.0179 |
| rho (u) | 0.0267 | 0.0440 | -0.0707 |

#### D04-N10-AIDS

| row | good 1 | good 2 | good 3 | good 4 | good 5 | good 6 | good 7 | good 8 | good 9 | good 10 |
| --- | --- | --- | --- | --- | --- | --- | --- | --- | --- | --- |
| alpha | 0.1121 | 0.1059 | 0.1183 | 0.1104 | 0.1010 | 0.0742 | 0.0926 | 0.1055 | 0.1015 | 0.0785 |
| alpha_d | -0.0006 | 0.0039 | -0.0007 | 0.0001 | -0.0097 | 0.0058 | 0.0002 | 0.0036 | 0.0021 | -0.0047 |
| gamma_1. | -0.0048 | -0.0083 | -0.0123 | 0.0076 | 0.0011 | 0.0215 | 0.0083 | -0.0018 | 0.0017 | -0.0130 |
| gamma_2. | -0.0083 | 0.0058 | -0.0064 | 0.0105 | 0.0064 | -0.0054 | -0.0221 | 0.0044 | -0.0043 | 0.0194 |
| gamma_3. | -0.0123 | -0.0064 | 0.0054 | 0.0055 | -0.0142 | 0.0038 | 0.0159 | 0.0073 | -0.0003 | -0.0047 |
| gamma_4. | 0.0076 | 0.0105 | 0.0055 | 0.0027 | 0.0113 | 0.0024 | -0.0100 | -0.0118 | -0.0085 | -0.0097 |
| gamma_5. | 0.0011 | 0.0064 | -0.0142 | 0.0113 | -0.0047 | -0.0129 | 0.0054 | 0.0107 | 0.0083 | -0.0114 |
| gamma_6. | 0.0215 | -0.0054 | 0.0038 | 0.0024 | -0.0129 | -0.0007 | -0.0038 | -0.0129 | 0.0011 | 0.0069 |
| gamma_7. | 0.0083 | -0.0221 | 0.0159 | -0.0100 | 0.0054 | -0.0038 | -0.0014 | 0.0063 | -0.0014 | 0.0028 |
| gamma_8. | -0.0018 | 0.0044 | 0.0073 | -0.0118 | 0.0107 | -0.0129 | 0.0063 | -0.0157 | 0.0051 | 0.0084 |
| gamma_9. | 0.0017 | -0.0043 | -0.0003 | -0.0085 | 0.0083 | 0.0011 | -0.0014 | 0.0051 | -0.0099 | 0.0082 |
| gamma_10. | -0.0130 | 0.0194 | -0.0047 | -0.0097 | -0.0114 | 0.0069 | 0.0028 | 0.0084 | 0.0082 | -0.0069 |
| beta | -0.0121 | -0.0059 | -0.0183 | -0.0104 | -0.0010 | 0.0258 | 0.0074 | -0.0055 | -0.0015 | 0.0215 |
| rho (u) | 0.0200 | -0.0096 | -0.0296 | -0.0213 | 0.0269 | -0.0265 | -0.0119 | 0.0321 | 0.0431 | -0.0232 |

#### D05-N8-QUAIDS

| row | good 1 | good 2 | good 3 | good 4 | good 5 | good 6 | good 7 | good 8 |
| --- | --- | --- | --- | --- | --- | --- | --- | --- |
| alpha | 0.1158 | 0.1368 | 0.1199 | 0.1383 | 0.1032 | 0.1353 | 0.1359 | 0.1148 |
| alpha_d | 0.0024 | -0.0033 | -0.0032 | -0.0077 | 0.0073 | 0.0037 | -0.0020 | 0.0028 |
| gamma_1. | -0.0002 | 0.0046 | 0.0002 | -0.0071 | -0.0024 | 0.0066 | -0.0126 | 0.0109 |
| gamma_2. | 0.0046 | 0.0070 | -0.0059 | -0.0061 | -0.0011 | 0.0131 | -0.0024 | -0.0092 |
| gamma_3. | 0.0002 | -0.0059 | -0.0059 | -0.0096 | -0.0017 | -0.0189 | 0.0285 | 0.0133 |
| gamma_4. | -0.0071 | -0.0061 | -0.0096 | 0.0137 | 0.0184 | 0.0080 | -0.0118 | -0.0055 |
| gamma_5. | -0.0024 | -0.0011 | -0.0017 | 0.0184 | -0.0123 | -0.0066 | -0.0031 | 0.0088 |
| gamma_6. | 0.0066 | 0.0131 | -0.0189 | 0.0080 | -0.0066 | 0.0166 | 0.0044 | -0.0232 |
| gamma_7. | -0.0126 | -0.0024 | 0.0285 | -0.0118 | -0.0031 | 0.0044 | -0.0163 | 0.0133 |
| gamma_8. | 0.0109 | -0.0092 | 0.0133 | -0.0055 | 0.0088 | -0.0232 | 0.0133 | -0.0084 |
| beta | 0.0042 | -0.0037 | -0.0063 | -0.0079 | 0.0155 | 0.0015 | -0.0046 | 0.0013 |
| lambda | 0.0050 | -0.0081 | 0.0114 | -0.0054 | 0.0063 | -0.0118 | -0.0063 | 0.0089 |
| rho (u) | -0.0772 | 0.0605 | -0.0363 | 0.0884 | -0.0235 | -0.0328 | -0.0314 | 0.0523 |

#### D13-EXOG-NULL

| row | good 1 | good 2 | good 3 | good 4 | good 5 |
| --- | --- | --- | --- | --- | --- |
| alpha | 0.2273 | 0.2294 | 0.1543 | 0.2190 | 0.1700 |
| alpha_d | 0.0417 | -0.0132 | 0.0059 | -0.0165 | -0.0179 |
| gamma_1. | 0.0104 | 0.0217 | -0.0106 | 0.0016 | -0.0231 |
| gamma_2. | 0.0217 | -0.0044 | 0.0123 | -0.0044 | -0.0252 |
| gamma_3. | -0.0106 | 0.0123 | 0.0045 | -0.0142 | 0.0080 |
| gamma_4. | 0.0016 | -0.0044 | -0.0142 | -0.0031 | 0.0201 |
| gamma_5. | -0.0231 | -0.0252 | 0.0080 | 0.0201 | 0.0202 |
| beta | -0.0273 | -0.0294 | 0.0457 | -0.0190 | 0.0300 |
| rho (u) | 0.0000 | 0.0000 | 0.0000 | 0.0000 | 0.0000 |

#### D14-EXOG-LOCAL

| row | good 1 | good 2 | good 3 | good 4 | good 5 |
| --- | --- | --- | --- | --- | --- |
| alpha | 0.2273 | 0.2294 | 0.1543 | 0.2190 | 0.1700 |
| alpha_d | 0.0417 | -0.0132 | 0.0059 | -0.0165 | -0.0179 |
| gamma_1. | 0.0104 | 0.0217 | -0.0106 | 0.0016 | -0.0231 |
| gamma_2. | 0.0217 | -0.0044 | 0.0123 | -0.0044 | -0.0252 |
| gamma_3. | -0.0106 | 0.0123 | 0.0045 | -0.0142 | 0.0080 |
| gamma_4. | 0.0016 | -0.0044 | -0.0142 | -0.0031 | 0.0201 |
| gamma_5. | -0.0231 | -0.0252 | 0.0080 | 0.0201 | 0.0202 |
| beta | -0.0273 | -0.0294 | 0.0457 | -0.0190 | 0.0300 |
| rho (u) | 0.0058 | 0.0141 | -0.0347 | 0.0215 | -0.0067 |

#### D15-CURV-INTERIOR-AIDS

| row | good 1 | good 2 | good 3 | good 4 | good 5 |
| --- | --- | --- | --- | --- | --- |
| alpha | 0.2273 | 0.2294 | 0.1543 | 0.2190 | 0.1700 |
| alpha_d | 0.0417 | -0.0132 | 0.0059 | -0.0165 | -0.0179 |
| gamma_1. | 0.1266 | -0.0388 | -0.0442 | -0.0265 | -0.0171 |
| gamma_2. | -0.0388 | 0.0699 | -0.0153 | -0.0652 | 0.0494 |
| gamma_3. | -0.0442 | -0.0153 | 0.1242 | -0.0248 | -0.0399 |
| gamma_4. | -0.0265 | -0.0652 | -0.0248 | 0.1094 | 0.0071 |
| gamma_5. | -0.0171 | 0.0494 | -0.0399 | 0.0071 | 0.0005 |
| beta | -0.0273 | -0.0294 | 0.0457 | -0.0190 | 0.0300 |
| rho (u) | 0.0288 | 0.0705 | -0.1733 | 0.1074 | -0.0334 |

#### D16-CURV-BOUNDARY-AIDS

| row | good 1 | good 2 | good 3 | good 4 | good 5 |
| --- | --- | --- | --- | --- | --- |
| alpha | 0.2273 | 0.2294 | 0.1543 | 0.2190 | 0.1700 |
| alpha_d | 0.0417 | -0.0132 | 0.0059 | -0.0165 | -0.0179 |
| gamma_1. | 0.1456 | -0.0388 | -0.0442 | -0.0265 | -0.0361 |
| gamma_2. | -0.0388 | 0.0889 | -0.0153 | -0.0652 | 0.0304 |
| gamma_3. | -0.0442 | -0.0153 | 0.1432 | -0.0248 | -0.0589 |
| gamma_4. | -0.0265 | -0.0652 | -0.0248 | 0.1355 | -0.0191 |
| gamma_5. | -0.0361 | 0.0304 | -0.0589 | -0.0191 | 0.0836 |
| beta | -0.0273 | -0.0294 | 0.0457 | -0.0190 | 0.0300 |
| rho (u) | 0.0288 | 0.0705 | -0.1733 | 0.1074 | -0.0334 |

#### D17-SHARE-BOUNDARY

| row | good 1 | good 2 | good 3 | good 4 | good 5 |
| --- | --- | --- | --- | --- | --- |
| alpha | 0.0391 | 0.2523 | 0.2273 | 0.2488 | 0.2325 |
| alpha_d | 0.0063 | -0.0020 | 0.0009 | -0.0025 | -0.0027 |
| gamma_1. | 0.0035 | 0.0072 | -0.0035 | 0.0005 | -0.0077 |
| gamma_2. | 0.0072 | -0.0015 | 0.0041 | -0.0015 | -0.0083 |
| gamma_3. | -0.0035 | 0.0041 | 0.0015 | -0.0047 | 0.0026 |
| gamma_4. | 0.0005 | -0.0015 | -0.0047 | -0.0010 | 0.0067 |
| gamma_5. | -0.0077 | -0.0083 | 0.0026 | 0.0067 | 0.0067 |
| beta | -0.0091 | -0.0098 | 0.0152 | -0.0063 | 0.0100 |
| rho (u) | 0.0043 | 0.0106 | -0.0260 | 0.0161 | -0.0050 |

#### D18-MISSPEC-QUAIDS-STRONG

| row | good 1 | good 2 | good 3 | good 4 | good 5 |
| --- | --- | --- | --- | --- | --- |
| alpha | 0.2089 | 0.2026 | 0.1716 | 0.2372 | 0.1797 |
| alpha_d | 0.0417 | -0.0132 | 0.0059 | -0.0165 | -0.0179 |
| gamma_1. | 0.0104 | 0.0217 | -0.0106 | 0.0016 | -0.0231 |
| gamma_2. | 0.0217 | -0.0044 | 0.0123 | -0.0044 | -0.0252 |
| gamma_3. | -0.0106 | 0.0123 | 0.0045 | -0.0142 | 0.0080 |
| gamma_4. | 0.0016 | -0.0044 | -0.0142 | -0.0031 | 0.0201 |
| gamma_5. | -0.0231 | -0.0252 | 0.0080 | 0.0201 | 0.0202 |
| beta | -0.0273 | -0.0294 | 0.0457 | -0.0190 | 0.0300 |
| lambda | 0.0184 | 0.0268 | -0.0173 | -0.0182 | -0.0097 |
| rho (u) | 0.0288 | 0.0705 | -0.1733 | 0.1074 | -0.0334 |

#### D19-MISSPEC-OMITTED-DEMO

| row | good 1 | good 2 | good 3 | good 4 | good 5 |
| --- | --- | --- | --- | --- | --- |
| alpha | 0.2273 | 0.2294 | 0.1543 | 0.2190 | 0.1700 |
| alpha_d | 0.0625 | -0.0198 | 0.0089 | -0.0248 | -0.0268 |
| gamma_1. | 0.0104 | 0.0217 | -0.0106 | 0.0016 | -0.0231 |
| gamma_2. | 0.0217 | -0.0044 | 0.0123 | -0.0044 | -0.0252 |
| gamma_3. | -0.0106 | 0.0123 | 0.0045 | -0.0142 | 0.0080 |
| gamma_4. | 0.0016 | -0.0044 | -0.0142 | -0.0031 | 0.0201 |
| gamma_5. | -0.0231 | -0.0252 | 0.0080 | 0.0201 | 0.0202 |
| beta | -0.0273 | -0.0294 | 0.0457 | -0.0190 | 0.0300 |
| rho (u) | 0.0288 | 0.0705 | -0.1733 | 0.1074 | -0.0334 |

#### D20-CURV-INTERIOR-QUAIDS

| row | good 1 | good 2 | good 3 | good 4 | good 5 |
| --- | --- | --- | --- | --- | --- |
| alpha | 0.2199 | 0.2187 | 0.1612 | 0.2263 | 0.1739 |
| alpha_d | 0.0417 | -0.0132 | 0.0059 | -0.0165 | -0.0179 |
| gamma_1. | 0.1269 | -0.0384 | -0.0447 | -0.0264 | -0.0173 |
| gamma_2. | -0.0384 | 0.0703 | -0.0158 | -0.0651 | 0.0490 |
| gamma_3. | -0.0447 | -0.0158 | 0.1247 | -0.0247 | -0.0395 |
| gamma_4. | -0.0264 | -0.0651 | -0.0247 | 0.1090 | 0.0071 |
| gamma_5. | -0.0173 | 0.0490 | -0.0395 | 0.0071 | 0.0007 |
| beta | -0.0273 | -0.0294 | 0.0457 | -0.0190 | 0.0300 |
| lambda | 0.0074 | 0.0107 | -0.0069 | -0.0073 | -0.0039 |
| rho (u) | 0.0288 | 0.0705 | -0.1733 | 0.1074 | -0.0334 |

#### D24-CURV-VIOLATED-AIDS

| row | good 1 | good 2 | good 3 | good 4 | good 5 |
| --- | --- | --- | --- | --- | --- |
| alpha | 0.2273 | 0.2294 | 0.1543 | 0.2190 | 0.1700 |
| alpha_d | 0.0417 | -0.0132 | 0.0059 | -0.0165 | -0.0179 |
| gamma_1. | 0.1666 | -0.0388 | -0.0442 | -0.0265 | -0.0571 |
| gamma_2. | -0.0388 | 0.1099 | -0.0153 | -0.0652 | 0.0094 |
| gamma_3. | -0.0442 | -0.0153 | 0.1642 | -0.0248 | -0.0799 |
| gamma_4. | -0.0265 | -0.0652 | -0.0248 | 0.1565 | -0.0401 |
| gamma_5. | -0.0571 | 0.0094 | -0.0799 | -0.0401 | 0.1676 |
| beta | -0.0273 | -0.0294 | 0.0457 | -0.0190 | 0.0300 |
| rho (u) | 0.0288 | 0.0705 | -0.1733 | 0.1074 | -0.0334 |

## 8. Backlog (not in this catalogue)

- Designs combining features: heteroskedastic or clustered errors with
  small T or weak instruments; clustered L = 3 instruments.
- Sampling weights and survey designs; zero shares.
- A second-truth replicate (different `paramSeed`) of the key A1 designs.
- A curvature-violating QUAIDS design (D24 is AIDS).
- Elasticity tables at points other than the reference point.

## 9. Catalogue changes

| Date | Change | Fingerprints re-pinned |
| --- | --- | --- |
| 2026-12-23 | Initial catalogue, D01-D20 (stage E1). | Initial pin |
| 2026-12-23 | Review revision (independent review of PR #21, findings 1-11). D16 margin 1e-4 -> 1e-3 so the truth is curvature-consistent at the sample-mean point at T = 3000 (finding 1). D17 rescaled (`psd` 0.05, `sig` 0.0015, `rho` 0.015, `alpha_d` 0.003) and D18 `piz` 0.45 -> 0.35, so every design has a positive guaranteed share bound (finding 6). New designs D21 (heteroskedastic), D22 (clustered), D23 (L = 3), D24 (curvature violated) (findings 3, 5); D21 and D22 built to the A1 covariance protocol's section 6.4 requirements (section 4.5). Spec grows to 27 fields (heteroskedasticity, clusters, instruments, `rhoMult`, cluster-level prices, finding 4) and is validated (finding 11). New: guaranteed share bounds, pseudo-true tables, independent curvature check, calibration script, endogeneity correlations, reference elasticities (findings 2, 7, 8). Documentation fixes (findings 9, 10, 11). D01-D15, D19 and D20 are bit-identical to the initial catalogue. | D16, D17, D18 re-pinned; D21-D24 added; the other 17 pins unchanged |
