# D-C2.2: frozen protocol for the size and power study of the expenditure-endogeneity test

Status: **DRAFT v1, not frozen** (2026-12-23). Owner decisions §14 Q1-Q10
taken 2026-12-23 (all as recommended; binding). The DGP catalogue
(PR #21, roadmap E1) is merged as `55dd33e`, and the designs cited here
are confirmed unchanged on it (§13.1). The remaining freeze prerequisite
is the independent pre-freeze review (§12).
The protocol becomes binding at the freeze commit (the merge of the freeze
PR, §13). After that, any change to §2-§11 is a new protocol version,
recorded in this Status line, with a new freeze manifest.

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
> homogeneity and symmetry imposed, T = 250, 1000 and 3000, first-stage
> concentration parameter at least 100), the classical expenditure-
> endogeneity test for `<model>` had an empirical rejection rate at the
> nominal 5% level whose 95% Clopper-Pearson interval overlaps [3%, 7%] in
> every cell, conditional on the test being available; the test was
> unavailable in at most `<x>`% of replications per cell. Power under the
> stated alternatives is reported in `<results file>` and is descriptive.

It may **not** say: that the size is correct outside the envelope (other
N, L > 1, heteroskedastic, clustered or weighted data, other designs,
other `homogenous` settings); anything about the robust (HC1/CR1) test
(§3.2); that the test has "good" power or any power claim beyond the
tabulated numbers; that size is controlled under weak instruments (the
D11/D12 cells are descriptive, §4.2); that the estimator itself is
reliable (iterated AIDS and QUAIDS stay **Experimental**, design §1); or
that the result validates `quaidsFit()` estimates.

A failure is published as is (§8.3).

## 3. Test variants in scope

### 3.1 Variants

| ID | Statistic | Source | Role |
| --- | --- | --- | --- |
| **V1 W-GR** | Classical Wald with `V = qOut.bestV` (includes the generated-regressor term) on an IV-mode fit | `quaidsExogeneityTest(qOut)` (shipped) | **binding** (size gate) |
| **V2 W-EX** | The exogenous-mode report: `qE.endogTestStat` / `endogTestPval` from the auxiliary IV fit that `quaidsFit()` runs in exogenous mode, started at the H0 point (design §3.3) | `quaidsFit()` with `quaidsSetExpenditureMode(aCtl, "exogenous")` (shipped) | **binding** (size gate); this is what users see by default |
| **V3 W-H0** | Classical Wald with the H0 covariance `Ji' (S[1:n-1,1:n-1] .*. gg) Ji` (the `bestV` formula with the generated-regressor term `O` set to 0) | harness-computed (§11.2); not shipped | **reported, not gated** (owner Q2) |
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
LA-AIDS on AIDS truth fits the Stone index to a translog `a(p)`. That
approximation error is a function of prices, which the first stage
partials out, so it is not expected to create spurious correlation with
`u`; any LA-AIDS size distortion is nonetheless reported as found, not
attributed after the fact.

Per replication the harness runs: (1) the IV fit and V1 (plus V3 from the
same fit); (2) the exogenous-mode fit on the same data, which yields V2;
(3) `quaidsWeakIVFit()` (descriptive weak-IV record, §11.1).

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
  share-system fits plus one auxiliary IV fit (inside the exogenous fit)
  and a first-stage regression.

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
| 55, 77, 88, 999, 4242, 123456, 424242, 515151, 100000, 300000, 500000, 700000, 900000, 900001 | single test and experiment seeds |
| 20261009, 20261026, 20261027, 20261103, 20261221-20261223 | internal fixed seeds (direct-LM starts, catalogue `paramSeed`, test `rndseed`) |
| 70,000,000-79,999,999 (formula `70e6 + cell*1e6 + slot*1e5 + hyp*1e4 + stream*1e3 + r`) | TVP boundary inference B2 |
| 80,000,000-89,999,999 (same formula, `80e6 + ...`) | TVP boundary inference B3, B3 v2, v3, v3.1 |

The search covered every number following "seed", "seeds" or `rndseed`
in Markdown, GAUSS and Python files, plus every seed formula found in a
protocol. The search found no seed between 6,401 and
69,999,999 other than the isolated values listed above.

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
cell-variant pairs fails is negligible. A cell is also labelled **clean**
if its whole CP interval lies inside the band; this is reported, not
gated.

### 8.2 Gates

| Gate | Definition | Binding |
| --- | --- | --- |
| **G-SIZE** | For each model, V1 and V2: every gated size cell (i = S, M; T = 250, 1000, 3000; 6 cells per model per variant) is **assessable** (§9.1) and passes §8.1. | yes, per model |
| **G-AVAIL** | Per model: the unavailable rate (§9.1) in every gated size cell is at most 5%. A cell above it is "not assessable", which fails G-SIZE for that model. | yes, via G-SIZE |
| **G-ID** | LA-AIDS: V1 and V2 statistics agree to 1e-8 (relative) in every replication; every replication of every model: V1 equals a hand Wald from `bestB`/`bestV` to 1e-10. | yes (integrity, §9.2) |
| **G-DET** | The determinism seeds rerun in a fresh process give bit-identical per-replication rows. | yes (integrity) |
| **G-COMPAT** | `git diff --exit-code <freeze commit> -- src/ tests/quaidsdgp.src` is empty at the run commit; `tests/run_source_tests.ps1` passes on it. | yes (integrity) |

Reported, not gated: V3 size (with the same band and labels); size at 1%
and 10%; W and V cells and T = 100; the p-value distribution against
uniform (Kolmogorov-Smirnov distance, descriptive); power for every
power cell with CP intervals and curves against `rhoMult`; V1 against V3
power; the V1-V2 difference distribution for iterated AIDS and QUAIDS;
unavailable rates and reasons; mean classical partial F against
`1 + mu2` per instrument level (design §7.2, descriptive); runtime.

### 8.3 Pass and fail

- **Pass (model `m`):** G-SIZE holds for `m`, G-ID, G-DET and G-COMPAT
  hold, and the independent review (§12) has no unresolved blocking
  finding. Then §2.2's claim may be made for `m`.
- **Fail (model `m`):** published as is in `RESULTS.md`. D-C2.5 may ship
  the test for `m` only with the statement that its size was not
  established under this protocol (and in which cells it failed). The gate
  is not reinterpreted, the band not widened, and no cell is rerun.
- A failure of G-ID, G-DET or G-COMPAT is a defect, handled by §9.

## 9. Counting rules and stop rules

### 9.1 Non-converged fits and unavailable tests

Per replication and variant, the test is **available** iff:

- V1, V3: the IV fit has `converged = 1` and the `u` block of the
  covariance is positive definite (the statistic is not missing);
- V2: the exogenous fit has `converged = 1` and `endogTestValid = 1`
  (the auxiliary fit converged and its `u` block is positive definite).

Otherwise it is **unavailable**, recorded with its reason: `NC-IV`,
`NC-EXOG`, `NC-AUX`, `NOT-PD`, or `TRAPPED` (a GAUSS error caught by
`trap 1` inside the fit; the harness pre-checks known untrappable
triggers per CLAUDE.md). A p-value from a non-converged fit is never
used.

- **Primary size and power:** rejection rate among available
  replications (conditional on availability, design §3.3, risk R8).
- **Sensitivity bounds, reported for every cell:** unconditional rates
  with unavailable replications counted as non-rejections (lower) and as
  rejections (upper).
- **Assessable:** a gated size cell is assessable iff its unavailable rate
  is at most 5% (G-AVAIL). The selection that conditioning introduces is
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
- **Revision** (any change to §2-§9) → new protocol version and freeze
  manifest; block P is then replaced by block X and never rerun; earlier
  P outputs are published next to the revised run.
- **Interim look:** one, after cell 101 completes, for integrity and
  runtime only. The analysis script's interim mode prints no rejection
  rate.
- **Runtime cap:** 6 h wall for the whole run (§10). If the interim
  projection exceeds it, power R drops from 1000 to 500 (pre-specified,
  recorded); size R never drops. If it still exceeds the cap, stop for a
  revision.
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

Taking T = 1000 at one third and T = 250 at one tenth of the T = 3000
time (floor 0.003 s), doubling for the harness (V3, weak-IV record, CSV
writing): size cells about 25 min, power cells about 60 min, total
**about 1.5 h**, against the **6 h cap**. Load stays light: one `tgauss`
process at a time, no parallel jobs, below-normal process priority, and
the run is postponed if another study is running on the shared machine.
Timing is never a decision input or a speed claim; replications over 60 s
are listed.

## 11. Outputs, harness and analysis

### 11.1 Directory and files (D-C2.4)

`dev/experiments/dc2_size_power_d4/`:

- `dc2_harness.e`, `dc2_lib.src`: the run; refuses any seed outside the
  requested cell's P range before generating data (seed guard).
- `out/cells/c<NNN>.csv`: one row per replication: `cell, seed, r, model,
  T, ivLevel, mu2, rhoScale, rhoMult, convIV, iterIV, statV1, pV1, availV1,
  statV3, pV3, availV3, convEX, iterEX, endogTestValid, statV2, pV2,
  availV2, reason, ivPartialF, ivRobustF, ivPartialRsq, secIV, secEX`,
  doubles at `%.17g`.
- `out/run_log.txt`, `out/interim.txt`, `out/determinism/`.
- `dc2_analyze.py` and `test_dc2_analyze.py`; outputs `out/summary.json`
  and `out/tables.md`.
- `RESULTS.md` (results as is) and `INDEPENDENT_REVIEW.md`.

### 11.2 Harness rules

- V3 is computed from the IV fit's own outputs, with the same `J`, `S` and
  `gg` as `quaidsFit()` and `O = 0`. Before the run (§11.3) it is checked
  against the independent numpy rebuild in
  `tests/fixtures/published/python_exogenous_reference_check.py`
  (Blanciforti86: 98.4) to 1e-8 relative, and against V1 on a `rho = 0`,
  noiseless fit where the two must coincide.
- No `src/` change. The harness `#include`s `src/` like the tests do.

### 11.3 Run prerequisites (each must pass before any study output exists)

1. Freeze verification: `python -I dev/experiments/dc2_size_power_d2/make_freeze_manifest.py --verify`
   prints `MANIFEST OK`.
2. Pre-run manifest `dev/experiments/dc2_size_power_d4/PRERUN_MANIFEST.json`:
   SHA-256 of the harness, library, analysis script and its unit tests,
   the D-C2.2 manifest's digest, git HEAD and versions; committed before
   step 5.
3. `tests/run_source_tests.ps1` passes, including `quaids_dgp_test.e`
   (catalogue fingerprints) and the D-C2.3 tests.
4. The V3 checks of §11.2 pass; `test_dc2_analyze.py` passes on synthetic
   CSVs with known rates (including CP edge cases 0/R and R/R).
5. Smoke run of the harness on catalogue seeds 1-5 (not a study seed),
   every cell type, to check columns and the seed guard.

### 11.4 Analysis (run once, over all outputs)

`python -I dc2_analyze.py --mode final`: per cell and variant, rejection
rates at 1/5/10% with exact CP 95% intervals (`scipy.stats.beta`),
unavailable rate by reason, sensitivity bounds, band label (pass / fail /
not assessable; clean), G-SIZE per model; G-ID and G-DET from the run
log; power tables and curves; descriptive extras of §8.2. `--mode interim`
prints counts, runtime and integrity only. The script refuses a seed
outside block P.

## 12. Independent review

Per roadmap §2.0: a **separate agent session with no authoring role** in
D-C2.2 or D-C2.4 reviews this protocol before the freeze and the results
after the run, recording `INDEPENDENT_REVIEW.md` with at least: both
manifests verify and the freeze commit precedes every study output; the
run followed §9 (prerequisites first, one interim look without efficacy
numbers, reruns only for integrity, outputs kept); the harness matches
§3-§5 (designs, edits, settings, variants, V3 formula); every gate is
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
4. §7.1's seed search repeated on the then-current `master`.

### 13.2 Contents

`dev/experiments/dc2_size_power_d2/FREEZE_MANIFEST.json`, written by
`make_freeze_manifest.py --write`, checked by `--verify` (exit 0 and
`MANIFEST OK` only if every hash matches). Hash rule as in
`pr202_stability_d2/FREEZE_MANIFEST.json`,
`symmetry/SYM_FREEZE_MANIFEST.json` and
`convergence-anderson/FREEZE_MANIFEST.json`: repository-relative paths,
SHA-256 of each file's bytes with CRLF normalized to LF (equal to the git
blob in an `autocrlf` checkout), no timestamp, GAUSS/Python/R versions and
git HEAD recorded, and the manifest's own digest in the sidecar
`FREEZE_MANIFEST.sha256`. It covers:

- this protocol, the design document and `dev/DGP_CATALOGUE.md`;
- the DGP generator and its test: `tests/quaidsdgp.src`,
  `tests/quaids_dgp_test.e`;
- the shipped files whose behaviour is tested: `src/quaids.sdf`,
  `src/quaidsutil.src`, `src/quaidsiv.src`, `src/quaids.src`,
  `src/quaidsrobust.src`, `src/quaidsendog.src`, and the D-C2.3 tests
  `tests/quaids_endogeneity_test.e`, `tests/quaids_exogenous_test.e`,
  `tests/quaids_weakiv_test.e`;
- the V3 reference: `tests/fixtures/published/python_exogenous_reference_check.py`
  and its output file;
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
