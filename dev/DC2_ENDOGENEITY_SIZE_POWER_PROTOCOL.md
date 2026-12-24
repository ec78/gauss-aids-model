# D-C2.2: frozen protocol for the size and power study of the expenditure-endogeneity test

Status: **v1 FROZEN (2026-12-23), pending the owner's approval of the
freeze merge.** Owner decisions §14 Q1-Q10 taken 2026-12-23 (all as
recommended; binding). The DGP catalogue (PR #21, roadmap E1) is merged
as `55dd33e`, and the designs cited here are confirmed unchanged on it
(§13.1). The independent pre-freeze review (§12) returned "freeze after
fixes" (findings 1-18, applied in §15); its confirmation round returned
"freeze", and its items N1-N4 are applied (§15). Freeze manifest:
`dev/experiments/dc2_size_power_d2/FREEZE_MANIFEST.json` and its sidecar
digest `FREEZE_MANIFEST.sha256` (§13.2). The protocol is binding from the
freeze commit, which is the merge of PR #26 after owner approval. After
that, any change to §2-§11 is a new protocol version, recorded in this
Status line, with a new freeze manifest.

Design: `dev/EXOGENOUS_EXPENDITURE_MODE_DESIGN.md` (D-C2.1; section 7.3,
owner decisions Q1-Q8 of section 12). Implementation: D-C2.3, merged on
`master` (PR #22, `src/quaidsendog.src`; record
`dev/experiments/dc2_exogenous/README.md`). DGPs: `dev/DGP_CATALOGUE.md`
and `tests/quaidsdgp.src` (roadmap E1, PR #21, merged to `master` as `55dd33e`). Run stage: D-C2.4.

No study seed (§7) was run, read or scored to write this document. The
only GAUSS run was the timing probe of §10.1, on catalogue seeds 1-2
(outside every study block). No `src/` change is part of D-C2.2.

## 1. What this protocol fixes

It fixes, before any study run: the hypotheses and the exact claim that
may be made (§2); the test variants in scope (§3); the DGPs, models and
sample sizes (§4-§5); the replications and their Monte Carlo error (§6);
the seed blocks (§7); the size band, the pass/fail rule and the stop rules
(§8-§9); how non-converged fits and integrity failures are counted (§9);
the runtime budget (§10); outputs, analysis and review (§11-§12); and the
freeze manifest (§13). D-C2.4 may choose the harness's code structure. It
may not change any constant, rule, design or name here.

## 2. Hypotheses and the claim

### 2.1 Hypotheses

Every DGP is the catalogue model (`dev/DGP_CATALOGUE.md` §3): share
equations load on the first-stage error `v` through `rho*v`. Under H1,
`rho = rhoMult * r1`, where `r1` is the design's rounded `rho` row at
D01's `rhoScale = 0.1` (spec field 8) and `rhoMult` is spec field 26,
which scales that rounded row exactly (catalogue §2, "Local
alternatives"). Editing field 8 instead would re-round `rho` to 4
decimals and distort the direction at small values, so the power grid
does not edit field 8.

- **H0 (size):** field 8 `rhoScale = 0` (exactly D13's `rho` row).
  Log total expenditure is exogenous; the true `u`-row coefficients are
  zero in every equation.
- **H1 (power):** `rhoScale = 0.1` and `rhoMult > 0`, on the grid of §4.3.

The test is the system control-function Durbin-Wu-Hausman Wald of design
§3.2: `W = r' inv(L'VL) r`, `r` the `u`-row entries of equations 1..n-1
of `bestB`, referred to `chi2(n-1)`; here `n = 5`, `df = 4`. Nominal level
5% (binding); 1% and 10% reported.

### 2.2 The exact claim that may be made

If §8's pass rule holds for model `m`, the documentation (D-C2.5) and the
results file may say **only**:

> Under the D-C2.2 protocol (catalogue DGP with N = 5 goods, one excluded
> instrument, homoskedastic i.i.d. errors, no weights or clusters,
> homogeneity and symmetry imposed, default `err`, `maxiter = 100` for the
> iterated models, T = 250, 1000 and 3000, first-stage concentration
> parameter at least 100; for LA-AIDS: LA-AIDS fitted to AIDS-generated
> data), the classical expenditure-endogeneity test for `<model>`, both as
> `quaidsExogeneityTest()` on an IV fit (the same number
> `quaidsWorkflowFit()` reports in IV mode) and as the exogenous-mode
> `endogTestStat`, had an empirical rejection rate at the nominal 5% level
> whose 95% Clopper-Pearson interval overlaps [3%, 7%] in every cell,
> conditional on the test being available; the test was unavailable in at
> most `<x>`% of replications per cell. Power under the stated
> alternatives is reported in `<results file>` and is descriptive.

The claim is about the overlap rule only. D-C2.5 and `RESULTS.md` may
**not** paraphrase it as "size between 3% and 7%" or "empirical size
within [3%, 7%]" (the design document's §7.4 template wording): under the
overlap rule a cell whose true size is 8% passes with probability about
0.62 at R = 2000 (§8.1).

It may **not** say: that the size is correct outside the envelope (other
N, L > 1, heteroskedastic, clustered or weighted data, other designs,
other `homogenous` settings); anything about the robust (HC1/CR1) test
(§3.2); that the test has "good" power or any power claim beyond the
tabulated numbers; that size is controlled under weak instruments (the
D11/D12 cells are descriptive, §4.2); that the estimator itself is
reliable (iterated AIDS and QUAIDS stay **Experimental**, design §1); or
that the result validates `quaidsFit()` estimates. The claim is made per
model, for both statistics together, or not at all: no claim may be made
for V1 alone or V2 alone (§8.3).

A failure is published as is (§8.3).

## 3. Test variants in scope

### 3.1 Variants

| ID | Statistic | Source | Role |
| --- | --- | --- | --- |
| **V1 W-GR** | Classical Wald with `V = qOut.bestV` (includes the generated-regressor term) on an IV-mode fit | `quaidsExogeneityTest(qOut)` (shipped) | **binding** (size gate) |
| **V2 W-EX** | The exogenous-mode report: `qE.endogTestStat` / `endogTestPval` from the auxiliary IV fit that `quaidsFit()` runs in exogenous mode, started at the H0 point (design §3.3) | `quaidsFit()` with `quaidsSetExpenditureMode(aCtl, "exogenous")` (shipped) | **binding** (size gate); this is what users see by default |
| **V3 W-H0** | Classical Wald on the same `bestB` `u` row as V1, with the H0 covariance of §3.3 (the `bestV` computation with the generated-regressor term `O` set to 0) | harness-computed (§3.3, §11.2); not shipped | **reported, not gated** (owner Q2) |
| V4 robust | HC1 / CR1 Wald | withheld in the shipped code | **out of scope for v1** (§3.2) |

Why V3 is here: the D-C2.3 independent review (README §5 item 2) found
that `bestV`'s generated-regressor term, zero at `rho = 0`
asymptotically, costs power under H1 (Blanciforti86: W = 24.9 with
`bestV`, 98.4 with the plain covariance). The textbook control-function
test (Wooldridge 2010, §6.2.1) uses the H0 covariance. Choosing it as the
default would be an owner design decision. This study reports both so
that decision can be made on evidence. It does not change the shipped
default.

V1 and V2 are the same statistic for LA-AIDS (no iteration): their
equality is an integrity check (§9.2). For iterated AIDS and QUAIDS they
can differ when the IV fit from a cold start and the auxiliary fit from
the H0 start stop at different points; both are gated because both are
reported to users.

### 3.2 The robust variant (V4): not in v1

The robust (HC1/CR1) endogeneity Wald is withheld in the shipped code:
`quaidsRobustFit()`'s covariance was T times too large up to 0.6.0. 0.6.1
fixes the covariance, but re-enabling the Wald on it is a separate,
pending step (`dev/experiments/dc2_exogenous/README.md` §5 item 1). The
D-C2.3 README already says D-C2.4 should not study the withheld
statistic. To bring V4 into scope, in order:

1. **Re-enable** (a small code stage, "D-C2.3b"): compute the robust Wald
   from `quaidsRobustFit()`'s 0.6.1 covariance, remove the "withheld"
   reason, keep the IV path bit-identical (G0).
2. **Validate externally**: per-equation HC1 against R
   `sandwich::vcovHC(type = "HC1")` and CR1 against `vcovCL`, and the
   system Wald against a numpy rebuild, on Blanciforti86 and
   `weakiv_synth_L3.csv`; independent review.
3. **Use a heteroskedastic and a clustered design.** A robust test has
   no advantage under homoskedastic i.i.d. errors, so a robust size study
   on those designs alone would say little. PR #21 head `3b2d4c3` adds
   **D21-HET-AIDS** and **D22-CLUSTER-AIDS** (`_quaidsDGPClusters(spec)`
   returns cluster ids; 100 clusters of 30, intra-cluster correlation 0.3;
   D01 truth, N = 5, T = 3000; catalogue §4.5). They were built to the A1
   covariance protocol's requirements. Once PR #21 merges they meet this
   step, and v2 checks whether they also suit V4 (for example their `T`
   and instrument-strength edits).
4. **Protocol v2** of this document adds V4 with its own fresh seed block
   (§7, block R) and is frozen before any V4 run.

**Decided (owner Q1, option a, 2026-12-23):** freeze and run v1 now for V1-V3,
and add V4 by a v2 revision after steps 1-3. Option b (wait and run
everything together) delays the classical evidence D-C2.5 needs for no
gain. Option c (study V4 now with a harness-computed robust covariance)
would produce evidence about a statistic users cannot get, and is not
recommended.

### 3.3 V3: exact definition

All line numbers refer to `src/quaids.src` at `55dd33e`; the freeze
manifest (§13.2) fixes the file, so they hold for the run. `Ji` and `gg`
are not in `qOut`, so the harness rebuilds `J`, `S`, `gg`, `D`, `zzi` and
`O` exactly as `quaidsFit()` leaves them. That is not a function of
`qOut.bestB` alone: the variance block uses `gg`, `gw`, `lx`, `b_p` and
`endog` from the **last pass of the iteration loop** (built from the
previous iterate), and `J`'s `_beta`/`lambda` from the final `b`. The
harness therefore replays the IV first stage (`_quaidsIVFirstStage`, for
`m1`/`zzi`), the iteration loop and the variance block from the same
start (lines ~240-492 at `55dd33e`).
V3 uses definition (b) of the pre-freeze review (finding 1): **only the
covariance changes; the point estimate is V1's `bestB`.** Steps:

1. **Homogeneity stage, H0 covariance** (lines 440-492): `Sgma0 =
   S[1:n-1,1:n-1] .*. gg` (line 485 with `O = 0`); `v0 = Ji' Sgma0 Ji`
   (lines 487-488); adding-up extension `v0 = (v0|ii*v0)~(v0*ii'|ii*v0*ii')`
   with `ii = -ones(1,n-1) .*. eye(ng)` (lines 491-492).
2. **Symmetry minimum distance, covariance only** (lines 643-703): with
   the same selection matrix `X` as lines 645-657, `v0_s = X inv(X'
   inv(v0[1:n1*ng,1:n1*ng]) X) X'`, then the adding-up extension of lines
   702-703. `b_s` is **not** recomputed.
3. **Recovery to absolute prices** (lines 762-796, the `homogenous = 1`
   branch): `v0_s = Xr v0_s Xr'` with the same recovery matrix `Xr` as
   line 793.
4. **Wald:** `_quaidsUWald(qOut.bestB, v0_s, n)` (line 1323), so `r`, `L`,
   the symmetrisation, `invpd` and `df = n-1` are exactly V1's.

V3 is unavailable (`NOT-PD`) if either `invpd` in step 2 or the `u`-block
inversion in step 4 fails, and (`NO-SYM`) whenever V1 is `NO-SYM` (§9.1).
Why (b): V1 and V3 then differ only in the covariance, which is the choice
the D-C2.3 review left to the owner (switching the test's covariance, not
the estimator). Definition (c), redoing the minimum-distance point
estimate with `inv(v0)`, would test a different estimator from the one
users get, and is not studied. Definition (a), the homogeneity-stage
covariance with `bestB`'s `u` row, mixes two estimators and is not used.

**Positive control (§11.3):** the same harness code **with** `O` reproduces
`qOut.homogV` and `qOut.bestV` to 1e-10 (max absolute difference) for each
of the three models on non-noiseless catalogue draws (D13 and D02/rho0,
T = 250, seeds 1-5). V3 is then that code with `O` set to zero, and
nothing else changed.

## 4. DGPs

### 4.1 Base designs (catalogue, by name)

All DGPs are catalogue designs or named one-field edits of them, generated
by `_quaidsDGPGenerate(spec, seed)` (`tests/quaidsdgp.src`). Truth is fixed
per design (`paramSeed` field 19 = 20261223, unchanged); data vary with
`seed`. The spec has 27 fields at PR #21 head `3b2d4c3`. Fields
edited here: 2 (`T`), 6 (`piz`), 8 (`rhoScale`, set to 0 in size cells
only) and 26 (`rhoMult`, power cells only). Nothing else is edited. In
particular, fields 21-27 keep their D01 defaults: no heteroskedasticity
(21-22), no clusters (23-24, 27), one instrument (25), and `rhoMult = 1`
outside the power cells.

| Truth | Base spec | Used for |
| --- | --- | --- |
| AIDS | **D01-BASE-AIDS** (`_quaidsDGPSpec(1)`) | LA-AIDS and iterated AIDS cells |
| QUAIDS | **D02-BASE-QUAIDS** (`_quaidsDGPSpec(2)`) | QUAIDS cells |

With the edits below, the AIDS cells coincide with catalogue designs:
`rhoScale = 0` is **D13-EXOG-NULL**; `rhoMult = 1` is **D01**;
`rhoMult = 0.2` is "D14 with `rhoMult`", the form the catalogue
recommends for power curves (§2 and §4.4 there). It differs from
**D14-EXOG-LOCAL**'s re-rounded `rho` row by at most 4e-5 per element
(D14 itself is not run); `mu2 = 100 / 10 / 2` at
`T = 3000` are **D10-IV-MODERATE / D11-IV-WEAK / D12-IV-VERYWEAK**;
`T = 100` with the strong instrument is **D06-SMALL-T100-AIDS**. QUAIDS
cells are D02 edits (D02 with `rhoScale = 0` is not a named catalogue
design; this protocol names it **D02/rho0**). D07-SMALL-T250-QUAIDS has
D02's truth at T = 250 and is the QUAIDS strong-IV `T = 250` H1 cell at
`rhoMult = 1`.

**Independence.** The catalogue draws the underlying uniforms from `seed`
alone, so two designs given the same seed share data draws (catalogue
§2). Here every cell has its own seeds (§7.2), so cells are independent.

### 4.2 Instrument strength

| Level | Spec field 6 (`piz`) | Concentration `mu2 = T*piz^2/sv^2` | Catalogue name | Role |
| --- | --- | --- | --- | --- |
| S strong | 0.3 (D01 value, fixed) | 9T (2250 / 9000 / 27000) | D01 / D13 | gated |
| M moderate | `sqrt(100/T)*sv` | 100 | D10 | gated |
| W weak, Stock-Yogo boundary | `sqrt(10/T)*sv` | 10 | D11 | descriptive |
| V very weak | `sqrt(2/T)*sv` | 2 | D12 | descriptive |

`sv = 0.1` (field 7). For M, W and V, `piz` is recomputed from the edited
`T` (weak-instrument asymptotics, as the catalogue does). Level W sits at
the weak-IV boundary: expected first-stage F about `1 + mu2 = 11`, below
the Stock-Yogo 10% maximal-size value 16.38 for L = 1 that
`quaidsPreflight()` uses. In the linear model the regression-based DWH
test keeps its size under weak instruments when the H0 covariance is used
(Staiger and Stock 1997; Doko Tchatoka and Dufour 2014), so V3 is
expected to stay near nominal at W and V. V1/V2 add the generated-
regressor term, which grows when the first stage is imprecise, so they
may be conservative there. This is a prior expectation, not a claim; W
and V are descriptive (owner Q4).

### 4.3 Endogeneity (spec fields 8 and 26)

- **Size:** field 8 `rhoScale = 0` (`rhoMult` stays 1; it multiplies
  zero).
- **Power grid:** field 8 `rhoScale = 0.1` (D01), field 26
  `rhoMult` = 0.025, 0.05, 0.1, **0.2 (D14 with `rhoMult`)**,
  **1 (D01)**. These are the effective scales 0.0025, 0.005, 0.01, 0.02
  and 0.1 along D01's exact `rho` direction.

The grid spans power from near nominal to near one across the three
sample sizes. It was set from a noncentrality argument (`ncp` proportional
to `T*(0.1*rhoMult)^2`), scaled by the order of magnitude of the statistic at
the baseline `rho` on the two probe seeds of §10.1. Those seeds are
outside every study block, so the calibration did not use study data.

### 4.4 Models and estimator settings

Every fit: `aCtl = quaidsControlCreate()`, then `homogenous = 1` (default;
`bestB` symmetry-constrained), `relax = 1` (default), `err = 1e-4`
(default), unweighted, `intcpt = d` (the design's demographic shifter),
`instr` = the design's single instrument (L = 1).

| Model | `linear` | `maxiter` | Truth |
| --- | --- | --- | --- |
| LA-AIDS | 1 | 1 | AIDS (D01 edits) |
| Iterated AIDS | 1 | 100 | AIDS (D01 edits) |
| QUAIDS | 0 | 100 | QUAIDS (D02 edits) |

`maxiter = 100` follows the PR-202 D2 protocol settings (default is 50).
LA-AIDS on AIDS truth fits a Stone index (built from sample mean shares)
in place of the translog `a(p)`. The index error is quadratic in log
prices, so the first stage's linear price terms do not partial it out. It
is not expected to distort the test under H0 because the first-stage
error `v` is drawn independently of prices, `z` and `d`, so the
control-function residual is (asymptotically) uncorrelated with the index
error. Any LA-AIDS size distortion is nonetheless reported as found, not
attributed after the fact.

Per replication the harness runs: (1) the IV fit and V1 (plus V3 from the
same fit); (2) the exogenous-mode fit on the same data, which yields V2;
(3) `_quaidsAuxIVFit()` called again with the exogenous fit's output and
the same inputs, to read the auxiliary fit's `symValid`, `converged`,
`iterations` and `finalErr`, which the exogenous `qOut` does not return
(its statistic must equal `endogTestStat` exactly, G-ID); (4)
`quaidsWeakIVFit()` (descriptive weak-IV record, §11.1).

### 4.5 Sample sizes

T = 250, 1000, 3000 (gated). T = 100 (**D06**) with the strong instrument,
size only, descriptive: 8 regressors per equation and a 4 x 4 error
covariance from 100 observations is outside the asymptotic regime the
Wald relies on.

## 5. Cells

Model index `m` (1 LA-AIDS, 2 iterated AIDS, 3 QUAIDS), sample-size index
`t` (1: 250, 2: 1000, 3: 3000), instrument index `i` (1 S, 2 M, 3 W, 4 V),
`rhoMult` index `k` (1..5 in §4.3 order).

| Block | Cells | Cell number `c` | Count | Role |
| --- | --- | --- | --- | --- |
| Size | m x t x i, `rhoScale = 0` | `100 + 12(m-1) + 4(t-1) + i` (101-136) | 36 | i = 1, 2 gated (18 cells); i = 3, 4 descriptive |
| Small T | m, T = 100, S, `rhoScale = 0` | `140 + m` (141-143) | 3 | descriptive |
| Power | m x t x i x k | `200 + 60(m-1) + 20(t-1) + 5(i-1) + k` (201-380) | 180 | descriptive |

## 6. Replications and Monte Carlo error

- **Size cells:** R = 2000 each. At a true size of 5%, the Monte Carlo
  standard error is 0.49 percentage points and the 95% Clopper-Pearson
  half-width about 1.0 point; at 7% it is 0.57 points.
- **Power cells:** R = 1000 each. Monte Carlo standard error at most 1.6
  points (at 50% power).
- Total: 39 x 2000 + 180 x 1000 = 258,000 replications, each with two
  share-system fits, one auxiliary IV fit inside the exogenous fit, its
  harness rerun (§4.4), and a first-stage regression.

## 7. Seed blocks

### 7.1 Seeds already in use (search of `dev/`, `tests/`, `examples/`, 2026-12-23)

| Range | Used by |
| --- | --- |
| 1-30 | dev seeds, convergence-anderson E0/E1, PR-202 D1 |
| 31-200 | held-out H1: convergence-anderson E2, PR-202 D5 |
| 1-25 | D-C2.3 recovery scan (`_quaidsExogSyntheticDGP`); seeds 7, 11, 12, 14 in tests |
| 1-2000 | E1 catalogue validity scan (data drawn for every design; median F over 1-200); seed 1 pinned in `quaids_dgp_test.e` |
| 204, 501-503, 601-602 | fixtures |
| 1001-1030, 2001-2170, 2201-2370, 3001-3050 (reserved) | direct-LM symmetry study (`SYMMETRY_PROTOCOL.md`) |
| 1001-1008, 1101-1110 | TVP convergence, speed, Q-identification and reliability studies; TVP B2/B3 design seeds 1001-1004 |
| 6001-6200, 6201-6400 (reserved) | PR-202 D5 H2 and its revision block; 6201-6400 earmarked for roadmap B2 |
| 51001-51007, 52001-52007, 53001-53007, 54001-54007 | convergence-anderson start/benchmark seeds |
| 55, 77, 88, 777, 999, 4242, 12345, 123456, 424242, 515151, 100000, 300000, 500000, 700000, 900000, 900001 | single test and experiment seeds (777: `convergence-anderson/phase1b_smoke.e`) |
| 4321 | open PR #24 (scenario engine) |
| 20261009, 20261026, 20261027, 20261103, 20261221-20261223 | internal fixed seeds (direct-LM starts, catalogue `paramSeed`, test `rndseed`) |
| 70,000,000-79,999,999 (formula `70e6 + cell*1e6 + slot*1e5 + hyp*1e4 + stream*1e3 + r`) | TVP boundary inference B2 |
| 80,000,000-89,999,999 (same formula, `80e6 + ...`) | TVP boundary inference B3, B3 v2, v3, v3.1 |
| 90,000,000-96,999,999 | open PRs #27 and #29 (A1 covariance protocol) blocks |
| 7001-7999 (7901-7910 used) | open PR #28 (TVP speed-up T1) |

The search covered every number following "seed", "seeds" or `rndseed`
in Markdown, GAUSS and Python files, plus every seed formula found in a
protocol. The pre-freeze review repeated it on `55dd33e` and open PRs
#24, #25 and #27, and found the entries the first search missed (777,
12345, 4321, PR #27's 90M-96M), now listed. No seed in use, here or in an
open PR, lies in 31M-34M, 41M-44M or 51M-54M.

### 7.2 Blocks for this study

`seed = B + 10,000*c + r`, with cell number `c` from §5 and replication
`r = 1..R`.

| Block | `B` | Seeds | Status |
| --- | --- | --- | --- |
| **P (primary)** | 30,000,000 | 31,010,001-33,801,000 (within 31,000,000-33,999,999) | binding run, once |
| Determinism | subset of P | `r = 1` and `r = R` of cells 101, 136, 143, 201, 380 | G-DET rerun |
| **X (revision)** | 40,000,000 | 41,010,001-43,801,000 | reserved, never run; replaces P only after a protocol revision (§9.3) |
| **R (robust v2)** | 50,000,000 | 51,010,001-53,801,000 | reserved for V4 (§3.2), never run under v1 |

Each cell has its own seeds, so cells are independent. Seeds 51,010,001
and up do not meet the five-digit 51001-54007 values. Before the freeze,
the freeze PR repeats the §7.1 search on the then-current `master`
(including whatever A1 has reserved) and records the result in the
manifest notes (§13).

## 8. Size band, gates and the pass/fail rule

### 8.1 The band

A cell's empirical size is the rejection rate at the nominal 5% level
among available replications (§9.1). **A gated cell passes if its exact
95% Clopper-Pearson interval overlaps [3%, 7%]** (design §7.2's example
rule).

Justification: the statistic is an asymptotic chi-square Wald with no
degrees-of-freedom correction, on a nonlinear system for iterated AIDS
and QUAIDS, so exact 5% is not expected in finite samples. [3%, 7%] is
plus or minus 40% of nominal: tighter than Bradley's (1978) "liberal"
criterion [2.5%, 7.5%], looser than his "stringent" [4.5%, 5.5%], which
needs more replications than the question deserves. Requiring overlap
(rather than containment) of the CP interval means a cell fails only on
clear evidence: with R = 2000, a point estimate of at least 8.2% (164/2000) or at most
2.25% (45/2000). Under a true 5% size the probability that any of the 36 gated
cell-variant pairs fails is about 4e-8. A cell is also labelled **clean**
if its whole CP interval lies inside the band; this is reported, not
gated.

Operating characteristics (R = 2000 available replications; exact
binomial, computed by the pre-freeze review):

| True size | P(one cell fails) |
| --- | --- |
| 2.0% | 0.81 |
| 2.5% | 0.26 |
| 5.0% | about 0 |
| 7.0% | 0.022 |
| 7.5% | 0.127 |
| 8.0% | 0.38 |

The rule is conjunctive (every gated cell of both variants must pass), so
no multiplicity correction is needed. The cost: a test whose size sits at
the 7% edge in every cell fails G-SIZE for a model with probability about
0.12-0.23. This is known before the run and is not a reason to revisit
the band (Q3 is decided).

**Conventions.** A replication rejects at level `a` iff its p-value is
`< a` (as `quaidsWorkflowFit()`'s `endogTestReject05`), for `a` = 0.01,
0.05, 0.10. The CP interval and the primary rate use the **available**
count as `n`; the sensitivity bounds of §9.1 use `R`.

### 8.2 Gates

| Gate | Definition | Binding |
| --- | --- | --- |
| **G-SIZE** | For each model, V1 and V2: every gated size cell (i = S, M; T = 250, 1000, 3000; 6 cells per model per variant) is **assessable** for that variant (§9.1) and passes §8.1. | yes, per model |
| **G-AVAIL** | Per (cell, variant), for V1 and V2: the unavailable rate (§9.1) in every gated size cell is at most 5%. A (cell, variant) above it is "not assessable", which fails G-SIZE for that model. Reported, not gated, for V3. | yes, via G-SIZE |
| **G-ID** | Every replication: V1 equals a hand Wald from `bestB`/`bestV` to 1e-10; the harness rerun of `_quaidsAuxIVFit()` (§4.4) gives a statistic bit-identical to `endogTestStat` whenever either is available. LA-AIDS: V1 and V2 agree to 1e-8 (relative). | yes (integrity, §9.2) |
| **G-DET** | After all cells complete, the determinism seeds (§7.2) are rerun in a fresh process. Their rows must be bit-identical in every column except the timing columns `secIV`, `secEX` and `secAux`. A difference is an integrity failure (§9.2); only the cells whose determinism rows differ are rerun (§9.3). | yes (integrity) |
| **G-COMPAT** | The run commit is a branch from the freeze commit whose only additions are files under `dev/experiments/dc2_size_power_d4/`: `git diff --exit-code <freeze commit> <run commit> -- . ':(exclude)dev/experiments/dc2_size_power_d4/'` is empty, and `tests/run_source_tests.ps1` passes on the run commit. Checked before the run (§11.3) and again at the end. Any difference in a file the freeze manifest lists is a protocol revision (§9.3), never a waiver. Later `master` merges (for example PR #24) do not matter because the run does not happen on `master`. | yes (integrity) |

Reported, not gated: V3 size (with the same band and labels); size at 1%
and 10%; W and V cells and T = 100; the p-value distribution against
uniform (Kolmogorov-Smirnov distance, descriptive); power for every
power cell with CP intervals and curves against `rhoMult`; V1 against V3
power as a **paired** comparison on the same replications (both reject,
only V1, only V3, neither; per cell), with no interpretation of a power
difference in any (model, T, instrument level) where either variant's
size cell is outside the band (so over-rejection is not read as power); the V1-V2 difference distribution for iterated AIDS and QUAIDS;
unavailable rates and reasons; mean classical partial F against
`1 + mu2` per instrument level (design §7.2, descriptive); runtime.

### 8.3 Pass and fail

Pass and fail are **per model only**, never per variant.

- **Pass (model `m`):** G-SIZE holds for `m` for **both** V1 and V2, G-ID,
  G-DET and G-COMPAT hold, and the independent review (§12) has no
  unresolved blocking finding. Then §2.2's claim may be made for `m`.
- **Fail (model `m`):** any V1 or V2 failure (or "not assessable") in any
  gated cell fails model `m` as a whole. No claim may be made for the
  other variant alone. The result is published as is in `RESULTS.md`,
  which lists every failing (variant, cell) pair with its rate, CP
  interval and unavailable rate. D-C2.5 may ship the test for `m` only
  with the statement that its size was not established under this
  protocol, naming those pairs. The gate is not reinterpreted, the band
  not widened, and no cell is rerun.
- A failure of G-ID, G-DET or G-COMPAT is a defect, handled by §9.

## 9. Counting rules and stop rules

### 9.1 Non-converged fits and unavailable tests

Availability is defined **per replication and variant**. The test is
**available** iff:

- V1: the IV fit has `converged = 1`, `symValid = 1`, and the `u` block of
  `bestV` is positive definite (the statistic is not missing);
- V3: V1's conditions, and both inversions of §3.3 succeed;
- V2: `endogTestValid = 1` (the auxiliary fit converged and its `u` block
  is positive definite) and the auxiliary fit has `symValid = 1` (read
  from the harness rerun, §4.4). This is what `quaidsFit()` and
  `quaidsWorkflowFit()` report to users: they show `endogTestStat`
  whenever the auxiliary fit converged, whatever the exogenous fit did.
  The one exception: `NO-SYM` replications (auxiliary `symValid = 0`),
  which users **do** see, are excluded from V2 and counted in
  `reasonV2`. The exogenous fit's own `converged` is recorded (`convEX`)
  and reported, but is not an availability condition.

**`symValid = 0`.** When the symmetry step's `invpd` fails, `quaidsFit()`
silently returns the homogeneity-only estimate as `bestB`/`bestV`
(`quaids.src` lines 682-689). A Wald on it tests a different estimator
from the one §2.2 claims, so such a replication is **unavailable** with
reason `NO-SYM`, for V1/V3 (IV fit) and for V2 (auxiliary fit)
separately.

Otherwise it is **unavailable**, with one reason per variant
(`reasonV1`, `reasonV2`, `reasonV3`), chosen by the fixed precedence
`TRAPPED` > `NC-IV` / `NC-AUX` > `NO-SYM` > `NOT-PD`. `TRAPPED` means a
GAUSS error caught by `trap 1` around the fit (IV fit for V1/V3;
exogenous fit or auxiliary rerun for V2); the harness pre-checks known
untrappable triggers per CLAUDE.md. A p-value from a non-converged fit is
never used.

- **Primary size and power:** rejection rate among available
  replications (conditional on availability, design §3.3, risk R8).
- **Sensitivity bounds, reported for every cell:** unconditional rates
  with unavailable replications counted as non-rejections (lower) and as
  rejections (upper).
- **Assessable:** a gated size cell is assessable for a variant iff that
  variant's unavailable rate is at most 5% (G-AVAIL). The selection that conditioning introduces is
  stated next to every rate.
- Fits run to completion regardless; there is no replacement draw for an
  unavailable replication (that would change the design).

### 9.2 Integrity failures

An integrity failure is: a GAUSS abort (untrappable error), a harness
error, a DGP validity stop from `_quaidsDGPGenerate`, a seed-guard trip,
a G-ID violation, or a G-DET difference. It is not a test result.

### 9.3 Stop rules

- **Prerequisite fails** (§11.3) → stop before any study seed; fix the
  implementation or harness, never a constant.
- **Integrity failure during the run** → stop, diagnose, fix, and rerun
  **every replication of the affected cell** from `r = 1` with the same
  seeds, keeping the failed outputs and a written reason. After **two**
  integrity failures the run stops and the protocol needs a revision.
  The fix may touch only files under `dev/experiments/dc2_size_power_d4/`
  (harness, library, analysis), with a new pre-run manifest. If the defect
  is in `src/`, `tests/quaidsdgp.src` or any other file the freeze
  manifest lists, fixing it breaks the freeze: that is a **revision**
  (block X), not a fix.
- **During diagnosis** no rejection indicator, p-value summary or rate
  from any cell is tabulated or looked at. The per-cell CSVs contain
  `pV1`/`pV2`/`pV3`, so this is enforced as procedure: the diagnosis note
  in `run_log.txt` records which files and columns were opened.
- **External interruption** (process kill, reboot, shared-machine memory
  kill). Each cell file is written to a temporary name and renamed when
  the cell completes (atomic). An incomplete cell is moved to
  `out/aborted/` and rerun from `r = 1` with the same seeds. The
  interruption is logged and does **not** count as an integrity failure
  unless the diagnosis implicates the harness or the code.
- **Execution order:** ascending cell number: 101-136, 141-143, then
  201-380. Replications within a cell run in ascending `r`.
- **Revision** (any change to §2-§9) → new protocol version and freeze
  manifest; block P is then replaced by block X and never rerun; earlier
  P outputs are published next to the revised run.
- **Interim look:** one, after cell 101 completes, for integrity and
  runtime only. The analysis script's interim mode prints no rejection
  rate.
- **Runtime cap:** 6 h wall for the whole run (§10), measured from the
  start of cell 101, excluding time stopped for an external interruption.
  Projection (§10.2) is from logged times only. If the projection exceeds
  the cap at the interim look, or at any later cell boundary before cell
  201 starts, power R drops from 1000 to 500, once, recorded in
  `run_log.txt`. The reduced cells use `r = 1..500` of the same seeds;
  size R never drops. If the projection with power R = 500 still exceeds
  the cap, stop for a revision. If 6 h pass during the run, the current
  cell is finished and the run pauses. **Continuing is the default**: the
  owner decides only *when* the remaining cells run, not *whether*
  (recorded in `run_log.txt`). If they are never run, every unfinished
  gated cell is "not assessable" (so the affected model fails G-SIZE), and
  unfinished power cells are reported as not run. Runtime is not an
  efficacy signal, so continuing with the same seeds is not a
  revision. No R change beyond the one above is allowed.
- **No efficacy peeking**, no rerun for any reason other than integrity,
  and no gate loosened after any study output exists.

## 10. Runtime budget

### 10.1 Timing probe (done for D-C2.2)

A single `tgauss` process on this machine (GAUSS 26.1.4; other workers were
active), `master` `72908cb` source plus `tests/quaidsdgp.src` from PR #21
head `4403090` (the probed designs are bit-identical at `3b2d4c3`), seeds 1-2 only (catalogue scan range, not a study seed),
each model at D13/D02-rho0 T = 3000, D11 T = 3000 and D06 T = 100. Wall
time per replication (IV fit and V1; exogenous fit with its auxiliary fit):

| Model | T = 3000 | T = 100 |
| --- | --- | --- |
| LA-AIDS | 0.008 s | 0.003 s |
| Iterated AIDS | 0.016 s | 0.003 s |
| QUAIDS | 0.023 s (one 0.17 s outlier) | 0.004 s |

The whole probe (60 replications, compile included) took 1.6 s. All
probe fits converged in at most 5 iterations; the catalogue DGPs are far
easier than `_quaidsSyntheticDGP` (share noise sd 0.01 against 2). The
probe statistics are not evidence about size or power (two seeds, outside
the study) and are not reported.

### 10.2 Projection

**Prediction.** Per-replication time `p(m, T)` = the §10.1 T = 3000 time
of model `m` (0.008 / 0.016 / 0.023 s) times `T/3000`, with a floor of
0.003 s, times 2.5 for the harness (V3, the auxiliary rerun, the weak-IV
record and CSV writing). Instrument level and `rhoMult` do not change it.
Predicted cell time is `R_c * p`. The formula gives about 25 min for the
size cells (101-143), about 60 min for the power cells and **about
1.4 h** in total (cell 101: 15 s), against the **6 h cap**. The
in-run projection uses the ratio of elapsed to predicted time, so the
x2.5 multiplier cancels there. (§14 Q5's figure of about 1.5 h is
consistent with this; the decision, 2000 / 1000, is unchanged.)

**Projection during the run** (§9.3): projected total = elapsed time +
(predicted time of the remaining cells) x (elapsed time / predicted time
of the completed cells). It is written to `run_log.txt` at every cell
boundary. Load stays light: one `tgauss`
process at a time, no parallel jobs, below-normal process priority, and
the run is postponed if another study is running on the shared machine.
Timing is never a decision input or a speed claim; replications over 60 s
are listed.

## 11. Outputs, harness and analysis

### 11.1 Directory and files (D-C2.4)

`dev/experiments/dc2_size_power_d4/`:

- `dc2_harness.e`, `dc2_lib.src`: the run. In study mode it refuses any
  seed outside the requested cell's P range before generating data (seed
  guard). A separate **smoke mode** accepts only seeds 1-5, writes only to
  `out_smoke/`, and its files are refused by `dc2_analyze.py`.
- `out/cells/c<NNN>.csv`: one row per replication: `cell, seed, r, model,
  T, ivLevel, mu2, rhoScale, rhoMult, convIV, iterIV, finalErrIV,
  symValidIV, statV1, pV1, availV1, reasonV1, statV3, pV3, availV3,
  reasonV3, convEX, iterEX, symValidEX, endogTestValid, convAux, iterAux,
  finalErrAux, symValidAux, statV2, pV2, availV2, reasonV2, ivPartialF,
  ivRobustF, ivPartialRsq, secIV, secEX, secAux`, doubles at `%.17g`.
  The `sec*` columns are wall-clock times and are excluded from G-DET.
- `out/run_log.txt`, `out/interim.txt`, `out/determinism/`.
- `dc2_analyze.py` and `test_dc2_analyze.py`; outputs `out/summary.json`
  and `out/tables.md`.
- `RESULTS.md` (results as is) and `INDEPENDENT_REVIEW.md`.

### 11.2 Harness rules

- V3 follows §3.3 exactly. The harness code that builds `J`, `S`, `gg`,
  `D`, `zzi` and `O` is a copy of `quaidsFit()`'s first stage, iteration
  loop and variance block (lines ~240-492 at `55dd33e`; §3.3), replayed
  from the same start. It is hashed in the pre-run manifest.
- Before the run (§11.3), two checks: (1) the **positive control** of
  §3.3 (with `O`, the harness reproduces `qOut.homogV` and `qOut.bestV` to
  1e-10 for LA-AIDS, iterated AIDS and QUAIDS on D13 / D02-rho0, T = 250,
  seeds 1-5); (2) with `homogenous = 0`, LA-AIDS, on Blanciforti86 (the
  configuration of `python_exogenous_reference_check.py` and block C2 of
  `quaids_exogenous_published_test.e`), V3 reproduces the independent numpy
  value 98.379 to 1e-8 relative. Check 2 has no minimum-distance step and
  no iterated `J` terms, so it does not replace check 1.
- No `src/` change. The harness `#include`s `src/` like the tests do.

### 11.3 Run prerequisites (each must pass before any study output exists)

0. G-COMPAT (§8.2) holds for the run commit.
1. Freeze verification: `python -I dev/experiments/dc2_size_power_d2/make_freeze_manifest.py --verify`
   prints `MANIFEST OK`.
2. Pre-run manifest `dev/experiments/dc2_size_power_d4/PRERUN_MANIFEST.json`:
   SHA-256 of the harness, library, analysis script and its unit tests,
   the D-C2.2 manifest's digest, git HEAD and versions; committed before
   step 5.
3. `tests/run_source_tests.ps1` passes, including `quaids_dgp_test.e`
   (catalogue fingerprints) and the D-C2.3 tests.
4. The two V3 checks of §11.2 pass; `test_dc2_analyze.py` passes on synthetic
   CSVs with known rates (including CP edge cases 0/R and R/R).
5. Smoke run of the harness in smoke mode (§11.1) on catalogue seeds 1-5
   (not study seeds), every cell type, to check the columns, the seed
   guard (a study-mode call with seed 1 must be refused) and that
   `dc2_analyze.py` refuses the smoke output.

### 11.4 Analysis (run once, over all outputs)

`python -I dc2_analyze.py --mode final`: per cell and variant, rejection
rates at 1/5/10% with exact CP 95% intervals (`scipy.stats.beta`),
unavailable rate by reason, sensitivity bounds, band label (pass / fail /
not assessable; clean), G-SIZE per model; G-ID and G-DET from the run
log; power tables and curves; descriptive extras of §8.2, using the
conventions of §8.1. `--mode interim` prints counts, runtime and
integrity only. The script refuses a seed outside block P and any file
from `out_smoke/`.

## 12. Independent review

Per roadmap §2.0: a **separate agent session with no authoring role** in
D-C2.2 or D-C2.4 reviews this protocol before the freeze and the results
after the run, recording `INDEPENDENT_REVIEW.md` with at least: both
manifests verify and the freeze commit precedes every study output; the
run followed §9 (prerequisites first, one interim look without efficacy
numbers, reruns only for integrity, outputs kept); the harness matches
§3-§5 (designs, edits, settings, variants, the §3.3 V3 definition); every gate is
computed as defined and failures are reported as failures; no overclaim
beyond §2.2. Blocking findings are resolved or the claim withdrawn before
D-C2.5 uses it.

## 13. Freeze manifest

### 13.1 Freeze prerequisites

1. **Done.** PR #21 (DGP catalogue, E1) merged to `master` as `55dd33e`
   (squash of head `3b2d4c3`). Before the merge it was still being
   revised: if the merged `_quaidsDGPSpec()` changes D01, D02, D06 or
   D10-D14 (or the generator's construction), §4 is re-checked and this
   draft is updated before the freeze. The fingerprints in
   `tests/quaids_dgp_test.e` are the reference.

   **Check at PR #21 head `3b2d4c3` (2026-12-23).** The pinned
   fingerprints (truth plus seed-1 data) of D01, D02, D06 and D10-D14 are
   bit-identical to the initial catalogue (`4403090`), and their
   `_quaidsDGPSpec()` branches are unchanged. The review revision re-pinned
   only D16-D18 and added D21-D24, none of which this protocol uses. The
   spec grew from 20 to 27 fields; the new fields default to D01's
   behaviour (no heteroskedasticity or clusters, L = 1, `rhoMult = 1`),
   and the catalogue tests that switching them off reproduces D01 exactly.
   This draft was updated to that layout: the power grid now uses
   `rhoMult` (field 26) instead of re-rounded `rhoScale` values (§2.1,
   §4.1, §4.3), with the same effective scales, and §3.2 step 3 cites
   D21/D22.

   **Check on the merged commit `55dd33e` (2026-12-23).** `tests/quaidsdgp.src`,
   `tests/quaids_dgp_test.e` and `dev/DGP_CATALOGUE.md` are byte-identical
   to `3b2d4c3`. The pin rows and `_quaidsDGPSpec()` branches of D01, D02,
   D06 and D10-D14 are byte-identical to `4403090`. `tests/quaids_dgp_test.e`
   run on the rebased branch (GAUSS 26.1.4) prints `ALL 372 CHECKS PASSED`,
   including the fingerprint checks of all nine designs. No further change
   to this protocol was needed.
2. Owner decisions on §14 (taken 2026-12-23).
3. Independent pre-freeze review (§12) with no open blocking finding.
   **Done** 2026-12-23: "freeze after fixes", fixes applied in §15; the
   confirmation round returned "freeze", and N1-N4 are applied (§15).
4. §7.1's seed search repeated on the then-current `master`. **Done
   2026-12-23** on `master` `55dd33e` and open PRs #24, #25, #27, #28 and
   #29: no seed in 31M-34M, 41M-44M or 51M-54M occurs in `dev/`,
   `tests/`, `examples/`, `src/` or `scripts/`. PR #28 adds TVP seeds
   7001-7999, and PRs #27/#29 the A1 blocks 90M-96.99M, both now listed in
   §7.1 and both disjoint from P, X and R.

### 13.2 Contents

`dev/experiments/dc2_size_power_d2/FREEZE_MANIFEST.json`, written by
`make_freeze_manifest.py --write`, checked by `--verify` (exit 0 and
`MANIFEST OK` only if every hash matches). Hash rule as in
`pr202_stability_d2/FREEZE_MANIFEST.json`,
`symmetry/SYM_FREEZE_MANIFEST.json` and
`convergence-anderson/FREEZE_MANIFEST.json`: repository-relative paths,
SHA-256 of each file's bytes with CRLF normalized to LF (the hashed
content equals the git blob content in an `autocrlf` checkout; the digest
is not a git blob id, which is SHA-1 over a header plus the content), no timestamp, GAUSS/Python/R versions and
git HEAD recorded, and the manifest's own digest in the sidecar
`FREEZE_MANIFEST.sha256`. It covers:

- this protocol, the design document and `dev/DGP_CATALOGUE.md`;
- the DGP generator and its test: `tests/quaidsdgp.src`,
  `tests/quaids_dgp_test.e`;
- **every file under `src/`** (this includes `quaidselas.src` and
  `quaidsslutzky.src`, which the harness must `#include` to compile
  `quaids.src`, and matches G-COMPAT's scope);
- `tests/quaidsfixtures.src` and the D-C2.3 tests the run relies on:
  `tests/quaids_endogeneity_test.e`, `tests/quaids_exogenous_test.e`,
  `tests/quaids_weakiv_test.e`, `tests/quaids_exogenous_published_test.e`
  (which pins 24.903 / 98.379);
- the V3 reference: `tests/fixtures/published/python_exogenous_reference_check.py`,
  its output file, and its inputs `tests/fixtures/published/blanciforti86_food32.csv`
  and `tests/fixtures/published/weakiv_synth_L3.csv`;
- the manifest script itself.

"git HEAD" in the manifest is the commit the manifest was written on. The
freeze commit is the merge of the freeze PR; if approval needs edits, the
manifest is regenerated and the digest changes.

## 14. Owner questions (decided 2026-12-23)

The owner accepted every recommendation below on 2026-12-23. The
"Decision" column is binding for D-C2.2 and D-C2.4; where the body of
this document offers alternatives, the decision wins.

| ID | Question | Options | Recommendation | Decision (owner, 2026-12-23) |
| --- | --- | --- | --- | --- |
| Q1 | Robust (HC1/CR1) variant | (a) v1 classical only; re-enable, validate externally, add heteroskedastic/clustered catalogue designs, then protocol v2 with block R; (b) wait and freeze one protocol for all; (c) study now with a harness-computed covariance | **(a)** (§3.2) | **(a)** |
| Q2 | V3 (H0 covariance, plain DWH) | reported with the band, not gated; gated like V1/V2; omitted | **Reported, not gated.** Gate it in a later protocol only if the owner wants it as the default. | **Reported, not gated** |
| Q3 | Size band and rule | CP 95% interval overlaps [3%, 7%]; point estimate in [3%, 7%]; Bradley liberal [2.5%, 7.5%] | **CP overlap of [3%, 7%]** (design's example), with "clean" reported | **CP 95% interval overlaps [3%, 7%]** |
| Q4 | Weak-IV cells (D11 at the Stock-Yogo boundary, D12) | descriptive; gated | **Descriptive.** The claim then names `mu2 >= 100`. | **Descriptive**; claim names `mu2 >= 100` |
| Q5 | Replications | size 2000 / power 1000; 5000 / 1000; 1000 / 500 | **2000 / 1000** (about 1.5 h projected) | **2000 / 1000** |
| Q6 | Sample sizes | 250, 1000, 3000 gated, 100 descriptive; add 100 to the gate | **250 / 1000 / 3000 gated, 100 descriptive** | **250 / 1000 / 3000 gated, 100 descriptive** |
| Q7 | V2 (exogenous-mode report) | binding with V1; descriptive | **Binding**: it is the number users see by default | **Binding** |
| Q8 | Availability threshold | 5% per gated cell; 10%; none (conditional only) | **5%** | **5%** |
| Q9 | Maintained restrictions | `homogenous = 1` only; also `homogenous = 0` cells | **`homogenous = 1` only** (the default and what `bestB` reports) | **`homogenous = 1` only** |
| Q10 | Freeze timing | after PR #21 merges (designs confirmed unchanged); now, hashing the PR #21 head | **After PR #21 merges** | **Freeze after PR #21 merges** with the cited designs unchanged |

## 15. Pre-freeze review: author responses

Review: `INDEPENDENT_PREFREEZE_REVIEW_DC22.md` (separate session, PR #26
head `ba4a720`, verdict "freeze after fixes"; kept outside this
repository, like the D-C2.3 review). Every fix stays inside the §14
decisions. None changes a decision, the substance of the §2.2 claim, a
design, a seed block or the size band.

| # | Severity | Response |
| --- | --- | --- |
| 1 | Required | **Fixed.** V3 is defined exactly (§3.3) as review option (b): `bestB` unchanged, covariance rebuilt with `O = 0` through the homogeneity, symmetry-MD and recovery steps, with `quaids.src` line ranges. The noiseless check is replaced by a positive control (reproduce `homogV`/`bestV` with `O` to 1e-10, three models). The 98.379 check is kept and labelled LA-AIDS, `homogenous = 0`. (b) is chosen because V3 must differ from V1 only in the covariance, which is the owner's later choice. V3 stays reported, not gated (Q2). |
| 2 | Required | **Fixed.** G-DET excludes `secIV`, `secEX` and `secAux`, runs after all cells in a fresh process, and reruns only the cells whose rows differ (§8.2). |
| 3 | Required | **Fixed.** The run commit is a branch from the freeze commit that only adds `dev/experiments/dc2_size_power_d4/`. G-COMPAT is a pre-run check (§11.3 step 0) and a final one, and any manifest-file difference is a revision (§8.2). |
| 4 | Required | **Fixed.** G-AVAIL is per (cell, variant) for V1 and V2, reported for V3. There is one reason column per variant with fixed precedence, and the convergence and `symValid` diagnostic columns are added (§8.2, §9.1, §11.1). |
| 5 | Required | **Fixed.** Pass and fail are per model only. Any V1 or V2 failure fails the model, with no per-variant claim. The claim names both statistics. `RESULTS.md` lists the failing (variant, cell) pairs (§2.2, §8.3). |
| 6 | Required | **Fixed.** `symValid = 0` makes the variant unavailable with reason `NO-SYM`. The auxiliary fit's `symValid` comes from a harness rerun of `_quaidsAuxIVFit()`, whose statistic must match `endogTestStat` bit for bit (G-ID) (§4.4, §9.1). |
| 7 | Required | **Fixed.** Atomic cell files; an incomplete cell is discarded and rerun from `r = 1`, and an external interruption is not an integrity failure. Cells run in ascending order. A projection formula is fixed (§10.2). The R = 500 reduction happens once, before cell 201, keeping `r = 1..500`. Reaching 6 h mid-run finishes the current cell and stops; continuing needs owner approval (§9.3). |
| 8 | Recommended | **Fixed.** A defect in a manifest file means a revision (block X). No rejection quantity is tabulated during diagnosis, and the files opened are logged (§9.3). |
| 9 | Recommended | **Fixed.** The manifest hashes all of `src/`, plus `tests/quaidsfixtures.src`, `quaids_exogenous_published_test.e` and the reference inputs (§13.2). |
| 10 | Recommended | **Fixed** (option 1). V2 availability is `endogTestValid = 1` plus the auxiliary `symValid`, matching what users see; `convEX` is descriptive (§9.1). |
| 11 | Recommended | **Fixed.** The claim adds default `err`, `maxiter = 100` and "LA-AIDS fitted to AIDS-generated data", and forbids the "size between 3% and 7%" paraphrase (§2.2). These are wording changes inside the existing envelope (§4.4). |
| 12 | Recommended | **Fixed.** The reasoning is reworded: the index error is quadratic in log prices and is harmless because `v` is independent of prices, not because it is partialled out (§4.4). |
| 13 | Recommended | **Fixed.** Reject iff `p < a`; the CP interval uses the available count; the bounds use `R` (§8.1). |
| 14 | Recommended | **Fixed.** A separate smoke mode: seeds 1-5, `out_smoke/`, refused by the analysis script (§11.1, §11.3). |
| 15 | Recommended | **Fixed.** V1 against V3 power is reported as paired, and not interpreted where either size cell is outside the band (§8.2). |
| 16 | Nit | **Fixed.** 777, 12345, 4321 (PR #24) and PR #27's 90M-96M are added to §7.1. The search is repeated at the freeze (§13.1 item 4). |
| 17 | Nit | **Fixed.** The hash wording is corrected (§13.2). |
| 18 | Nit | **Fixed.** The operating-characteristics table is added to §8.1; the rule is unchanged (Q3). |

Confirmation round (PR #26 head `1b0d754`): verdict **freeze**; findings
1-18 closed or acceptably answered. New items, applied in the freeze
commit:

| # | Response |
| --- | --- |
| N1 | **Fixed.** Continuing after the 6 h cap is the default; the owner decides only when, not whether. Unfinished gated cells are "not assessable" and unfinished power cells are reported as not run (§9.3). |
| N2 | **Fixed.** The V3 harness replays the IV first stage, the iteration loop and the variance block (lines ~240-492), because the variance block uses last-pass quantities that cannot be rebuilt from `bestB` (§3.3, §11.2). |
| N3 | **Fixed.** The headline is now what the formula gives: about 1.4 h (25 min size, 60 min power) (§10.2). |
| N4 | **Fixed.** §9.1 states that V2 `NO-SYM` replications are shown to users but excluded and counted in `reasonV2`. |

## References

- Bradley, J. V. (1978). Robustness? *British Journal of Mathematical and
  Statistical Psychology* 31(2).
- Doko Tchatoka, F. and Dufour, J.-M. (2014). Identification-robust
  inference for endogeneity parameters in linear structural models.
  *Econometrics Journal* 17(1).
- Staiger, D. and Stock, J. H. (1997). Instrumental variables regression
  with weak instruments. *Econometrica* 65(3).
- Stock, J. H. and Yogo, M. (2005), as in the design document.
- Wooldridge, J. M. (2010). *Econometric Analysis of Cross Section and
  Panel Data*, 2nd ed., section 6.2.1.
