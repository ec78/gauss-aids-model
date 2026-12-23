# DGP catalogue for demand-system evidence (roadmap stage E1)

Status: **E1 deliverable, for review** (2026-12-23). Roadmap:
[`dev/ROADMAP.md`](ROADMAP.md), workstream E. This document and its
generator make **no evidence claim** about any estimator. They define the
data-generating designs that later protocols (A1, D-C1, D-C2, E4) may cite.
"Expected difficulty" below is a prior expectation used to pick designs, not
a measured result.

Generator: [`tests/quaidsdgp.src`](../tests/quaidsdgp.src) (test-only,
private procs). Test: [`tests/quaids_dgp_test.e`](../tests/quaids_dgp_test.e),
run by `tests/run_source_tests.ps1`, plus the guards
`tests/guard_error_cases/dgp_invalid_data.e` and `dgp_unknown_id.e`.

## 1. Why a catalogue

Nearly all estimator evidence so far uses one DGP,
`_quaidsSyntheticDGP()` in `tests/quaidsfixtures.src` (N = 5, T = 3000).
That DGP adds share noise with standard deviation 2 to shares near 0.2, so
its "shares" are not confined to (0, 1); it has one strong instrument and
truth that changes with the seed. It stays as is: frozen protocols and the
direct-LM freeze manifests hash `tests/quaidsfixtures.src`, so the
catalogue is a new file and that file is untouched.

The catalogue varies one thing at a time around a baseline, so a result on
a design can be read against the baseline:

| Axis | Designs |
| --- | --- |
| Number of goods | D03 (N = 3), D01 (5), D05 (8), D04 (10) |
| Sample size | D06 (T = 100), D07 (250), D01 (3000) |
| Price variation | D08 (low), D01, D09 (high) |
| Instrument strength | D01 (strong), D10 (moderate), D11 (weak), D12 (very weak) |
| Endogeneity of expenditure | D13 (none), D14 (small), D01 (baseline) |
| Curvature | D15, D20 (interior), D16 (near boundary) |
| Share boundary | D17 (one good with reference share 0.03) |
| Misspecification | D18 (strong QUAIDS truth fitted by AIDS), D19 (omitted demographics) |
| Model | AIDS truth: D01, D03, D04, D06, D08-D17, D19; QUAIDS truth: D02, D05, D07, D18, D20 |

## 2. How to use it

```gauss
#include quaidsdgp.src                     /* from tests/ */
{ w, intcpt, prices, totexp, instr, trueParams } = _quaidsDGPDraw(id, seed);
qOut = quaidsFit(w, intcpt, prices, totexp, instr, aCtl);
diffm = qOut.bS - trueParams;              /* same row layout */
```

- Outputs and `trueParams` layout are those of `_quaidsSyntheticDGP()`:
  rows `alpha | alpha_d | gamma (N rows) | beta | [lambda] | rho`, each
  1 x N, matching `quaidsFit()`'s `qOut.bS`. `intcpt` is the demographic
  shifter `d`; `prices` are absolute log prices; `instr` is one excluded
  instrument. The test confirms the layout: on near-noiseless, `rho = 0`
  variants of eight designs, `quaidsFit()` returns `bS` equal to
  `trueParams` within 1e-5.
- With `rho != 0` recovery is not exact even without share noise: the
  share equations load on the true first-stage error `v`, the estimator on
  its in-sample residual, and the difference is spanned partly by the other
  regressors.
- `_quaidsDGPSpec(id)` returns the 20-field spec (field list in the file
  header); a protocol may copy a spec and change fields, and must then
  name the change. `_quaidsDGPGenerate(spec, seed)` is the checked entry
  point. It stops with an error rather than return invalid data.
- **Truth is fixed per design.** It is drawn from spec field 19
  (`paramSeed`, 20261223 for every catalogue design); the data come from
  `seed`. Monte Carlo over `seed` is therefore conditional on one truth. A
  protocol that wants random truth varies field 19 and says so.
- **Seeds.** The catalogue allocates no seeds. Each protocol fixes its own
  fresh seed blocks (roadmap 2.0).
- **Determinism and isolation.** Both streams use GAUSS's state-threaded
  `{ x, state } = rndn/rndu(r, c, state)`; the global `rndseed` stream is
  never read or advanced. Same `(spec, seed)` gives bit-identical output on
  the same GAUSS build (tested on GAUSS 26.1.4).
- **Drift guard.** The test pins a fingerprint of every design's truth and
  seed-1 data. Any change to the generator that changes a design fails the
  test. A deliberate change must re-pin, add a row to section 6, and a
  protocol that cites a design should hash `tests/quaidsdgp.src` in its
  freeze manifest.

## 3. Model and construction

Model (the one `quaidsFit()` estimates, `alpha0 = 0`):

```
ln p_j = c + e_j                         common + idiosyncratic log price
totexp = mu + piz*z + dlt*d + v          first stage, Var(z) = 1
lx     = totexp - a(p),   a(p) = sum_j (alpha_j + d*alpha_d,j) ln p_j + .5 ln p' G ln p
w      = alpha + d*alpha_d + G ln p + beta*lx + lambda*lx^2/b(p) + eps + rho*v
b(p)   = exp(beta' ln p),   eps = sig*(U - rowmean(U))
```

The last share is set to one minus the others, so rows sum to one within
1e-12 (tested). All data-side draws (`c`, `e`, `z`, `d`, `v`, `U`) are
centred uniforms with the stated standard deviation. Bounded draws make
strictly positive shares attainable without truncation or rejection, which
would change the conditional mean.

Truth:

- **Reference point:** `ln p = 0`, `d = 0`, `lx = mu = 1`, so `a(p) = 0`
  and `b(p) = 1`. Reference shares `w*` are equal (`1/N`) except in D17.
- `beta`, `lambda`, `alpha_d`, `rho`: scale x N(0,1) draws for all N
  goods, demeaned, rounded to 4 decimals, last good completed. Demeaning
  (instead of completing an N-1 draw) stops the last good from absorbing
  the whole sum-zero residual.
- `alpha = w* - beta*mu - lambda*mu^2`, so the reference-point shares are
  exactly `w*` (tested).
- `G` (gamma), random designs: scale x symmetric N(0,1), double-centred,
  rounded, completed. Adding-up, homogeneity and symmetry hold exactly
  (tested).
- `G`, curvature designs (D15, D16, D20): the leading (N-1) block is
  `-(A A' + margin*I) - K0`, where `K0` is the non-gamma part of the
  matrix `quaidsSlutzky()` evaluates, at the reference point, and
  `A = scale * lowmat(N(0,1))`. The reference-point Slutsky block is then
  exactly `-(A A' + margin*I)`. D16 zeroes `A`'s last column, so its
  largest eigenvalue is exactly `-margin = -1e-4` (tested to 1e-10). The
  property holds at the population reference point, not at each sample's
  mean.
- **Instrument strength** is set by the concentration parameter
  `mu2 = T*piz^2/sv^2` (expected first-stage F about `1 + mu2`). Weak
  designs fix `mu2`, so `piz` shrinks with `T` (weak-instrument
  asymptotics). Because `piz` is small there, `lx` varies mostly through
  `v` (sd 0.1 against 0.32 in D01).

## 4. Designs

Baseline values (D01): N = 5, T = 3000, AIDS truth, `psd` 0.10,
`pcommon` 0.05, `piz` 0.3, `sv` 0.10 (`mu2` = 27000), `rho` scale 0.10,
`sig` 0.010, gamma scale 0.03, beta scale 0.03, lambda scale 0.02 (QUAIDS
designs), `alpha_d` scale 0.02, `dlt` 0, `mu` 1. Each row lists only what
differs from D01.

Validity columns: minimum and maximum share over seeds 1-2000 (all 20 x
2000 draws valid); median first-stage F over seeds 1-200; largest
eigenvalue of the reference-point Slutsky block (`_quaidsDGPRefSlutzky`).

| ID | Changes from D01 | Min / max share | Median F | Slutsky max eig |
| --- | --- | --- | --- | --- |
| D01 BASE-AIDS | none | 0.087 / 0.315 | 26871 | -0.032 |
| D02 BASE-QUAIDS | QUAIDS truth | 0.093 / 0.310 | 26871 | -0.032 |
| D03 N3-AIDS | N = 3, `sig` 0.015 | 0.272 / 0.397 | 26997 | -0.117 |
| D04 N10-AIDS | N = 10, `sig` 0.004, gamma/beta scale 0.01, `rho` 0.03, `alpha_d` 0.006 | 0.061 / 0.138 | 26967 | -0.010 |
| D05 N8-QUAIDS | N = 8, QUAIDS, `sig` 0.005, gamma/beta 0.012, lambda 0.008, `rho` 0.04, `alpha_d` 0.008 | 0.073 / 0.175 | 26786 | -0.015 |
| D06 SMALL-T100-AIDS | T = 100 (`mu2` = 900) | 0.089 / 0.311 | 844 | -0.032 |
| D07 SMALL-T250-QUAIDS | T = 250, QUAIDS (`mu2` = 2250) | 0.096 / 0.308 | 2192 | -0.032 |
| D08 PRICE-LOW | `psd` 0.02, `pcommon` 0.01 | 0.092 / 0.310 | 26871 | -0.032 |
| D09 PRICE-HIGH | `psd` 0.30, `pcommon` 0.20 | 0.064 / 0.338 | 26871 | -0.032 |
| D10 IV-MODERATE | `mu2` = 100 | 0.097 / 0.306 | 103 | -0.032 |
| D11 IV-WEAK | `mu2` = 10 | 0.097 / 0.306 | 11.1 | -0.032 |
| D12 IV-VERYWEAK | `mu2` = 2 | 0.097 / 0.306 | 2.5 | -0.032 |
| D13 EXOG-NULL | `rho` = 0 | 0.085 / 0.319 | 26871 | -0.032 |
| D14 EXOG-LOCAL | `rho` scale 0.02 | 0.086 / 0.318 | 26871 | -0.032 |
| D15 CURV-INTERIOR-AIDS | curvature-consistent, margin 0.02, A scale 0.10, `psd` 0.05 | 0.079 / 0.320 | 26871 | -0.023 |
| D16 CURV-BOUNDARY-AIDS | near boundary, margin 1e-4, A scale 0.10, `psd` 0.05 | 0.077 / 0.321 | 26871 | -0.0001 |
| D17 SHARE-BOUNDARY | `w*_1` = 0.03, `sig` 0.002, gamma/beta 0.01, `rho` 0.02, `alpha_d` 0.004 | 0.0045 / 0.262 | 26871 | -0.020 |
| D18 MISSPEC-QUAIDS-STRONG | QUAIDS, lambda scale 0.05, `piz` 0.45 | 0.084 / 0.325 | 60510 | -0.032 |
| D19 MISSPEC-OMITTED-DEMO | `alpha_d` scale 0.03, `dlt` 0.25 | 0.063 / 0.339 | 26871 | -0.032 |
| D20 CURV-INTERIOR-QUAIDS | D15 with QUAIDS truth | 0.086 / 0.316 | 26871 | -0.023 |

**Shared truth.** D06 and D08-D12 have D01's truth exactly; D13 and D14
differ from D01 only in the `rho` row; D07 has D02's truth (all tested).
So T, price variation, instrument strength and endogeneity effects are
read against the same parameters.

### Intended use and expected difficulty

Uses: **A1** = covariance study (direct-LM sandwich and bootstrap
coverage); **D-C1** = validation of the full-information estimator;
**E4** = descriptive re-measurement of the shipped estimators; **D-C2** =
exogenous-expenditure mode, endogeneity-test size and power, weak-IV
reporting.

| ID | Intended use | Expected difficulty (prior, untested) |
| --- | --- | --- |
| D01 | A1, D-C1, E4, D-C2 (strong alternative) | Low. Strong instrument, small noise, every parameter well identified; the reference design. |
| D02 | A1 (QUAIDS, if A4 admits it), D-C1, E4 | Moderate to high. `lx` is centred at 1 with sd 0.32, so `lx` and `lx^2` are highly collinear and lambda is weakly separated from beta (as in typical real data). |
| D03 | D-C1, E4 | Low. Few parameters. |
| D04 | A1, D-C1, E4 | Moderate. 45 free symmetric gamma parameters, shares near 0.1, more room for ill-conditioning. |
| D05 | D-C1, E4 | High. Many parameters plus QUAIDS collinearity. |
| D06 | A1 (small-sample coverage), E4 | High variance; asymptotic SEs and two-step corrections may undercover. Covers the small-sample panel (U7) the symmetry protocol did not run. |
| D07 | A1 (QUAIDS), E4 | High: small sample and QUAIDS together. |
| D08 | E4, D-C1 | Gamma weakly identified (little relative-price variation); beta unaffected. Expect wide gamma SEs and unstable elasticities. |
| D09 | E4, D-C1 | Gamma well identified; the translog index matters more, so the Stone-index approximation (LA-AIDS) is expected to drift further from the truth. |
| D10 | A1, D-C2 (weak-IV reporting) | Moderate. IV estimates noisier; F well above the F = 10 rule of thumb but far below D01. |
| D11 | D-C2 (weak-IV reporting), A1 (stress) | High. Beta and the u-row poorly identified; control-function estimates pulled toward OLS; Wald inference unreliable. |
| D12 | D-C2 (weak-IV reporting), stress only | Near unidentified through the instrument; any point claim is expected to fail. |
| D13 | D-C2 (endogeneity-test size; exogenous and IV modes both consistent), E4 | Low. Under the null the u-row is zero. |
| D14 | D-C2 (local power) | Low for estimation; the test question is power at a small `rho`. |
| D15 | D-C1, E4, curvature (`quaidsCurvatureFit()`) checks | Low to moderate. Truth is curvature-consistent with margin; constrained and unconstrained fits should agree as T grows. |
| D16 | Curvature boundary behaviour, B workstream diagnostics, E4 | High for inference. Unconstrained estimates are expected to violate curvature in a large share of samples; boundary inference is nonstandard. |
| D17 | E4, D-C1 (share-boundary behaviour) | Moderate. Good 1's shares come within 0.005 of zero; its elasticities divide by a small share and are expected to be noisy. Not a censoring design (no zeros; see `_quaidsZeroSyntheticDGP()`). |
| D18 | E4 and D-C1 misspecification checks; power of `quaidsQuadraticTest()` | Fitted by AIDS (`aCtl.linear = 1`) the model is misspecified: beta and elasticities are expected to be biased and the quadratic test to reject. Fitted by QUAIDS it is a strong-lambda QUAIDS design. |
| D19 | E4, D-C1 misspecification checks; later D-C3 (demographics) | Fit with `intcpt = 0` to omit `d`. `d` shifts alpha and is correlated with `totexp` (`dlt` = 0.25), so omission is expected to bias beta. Omitting `d` also removes it from the first stage, so the first-stage residual absorbs `dlt*d`; how much the control function soaks up is part of what the design measures. Fit with `d` it is a well-specified design. |
| D20 | D-C1 (QUAIDS), curvature checks | Moderate to high: QUAIDS collinearity as in D02, with curvature-consistent truth. |

## 5. True parameters

Spec values are in `_quaidsDGPSpec()` and section 4. Full `trueParams` for
each distinct truth below, rounded to 4 decimals (random-design values are
exact at 4 decimals; curvature-design gamma and alpha are not rounded in
the generator). Exact values: the `trueParams` output of
`_quaidsDGPDraw(id, seed)` for any seed. Rows are `alpha | alpha_d |
gamma | beta | [lambda] | rho`. D06 and D08-D12 equal D01; D07 equals D02.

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
| gamma_1. | 0.1465 | -0.0388 | -0.0442 | -0.0265 | -0.0370 |
| gamma_2. | -0.0388 | 0.0898 | -0.0153 | -0.0652 | 0.0295 |
| gamma_3. | -0.0442 | -0.0153 | 0.1441 | -0.0248 | -0.0598 |
| gamma_4. | -0.0265 | -0.0652 | -0.0248 | 0.1364 | -0.0200 |
| gamma_5. | -0.0370 | 0.0295 | -0.0598 | -0.0200 | 0.0872 |
| beta | -0.0273 | -0.0294 | 0.0457 | -0.0190 | 0.0300 |
| rho (u) | 0.0288 | 0.0705 | -0.1733 | 0.1074 | -0.0334 |

#### D17-SHARE-BOUNDARY

| row | good 1 | good 2 | good 3 | good 4 | good 5 |
| --- | --- | --- | --- | --- | --- |
| alpha | 0.0391 | 0.2523 | 0.2273 | 0.2488 | 0.2325 |
| alpha_d | 0.0083 | -0.0026 | 0.0012 | -0.0033 | -0.0036 |
| gamma_1. | 0.0035 | 0.0072 | -0.0035 | 0.0005 | -0.0077 |
| gamma_2. | 0.0072 | -0.0015 | 0.0041 | -0.0015 | -0.0083 |
| gamma_3. | -0.0035 | 0.0041 | 0.0015 | -0.0047 | 0.0026 |
| gamma_4. | 0.0005 | -0.0015 | -0.0047 | -0.0010 | 0.0067 |
| gamma_5. | -0.0077 | -0.0083 | 0.0026 | 0.0067 | 0.0067 |
| beta | -0.0091 | -0.0098 | 0.0152 | -0.0063 | 0.0100 |
| rho (u) | 0.0058 | 0.0141 | -0.0347 | 0.0215 | -0.0067 |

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
## 6. Catalogue changes

| Date | Change | Fingerprints re-pinned |
| --- | --- | --- |
| 2026-12-23 | Initial catalogue, D01-D20 (stage E1). | Initial pin |
