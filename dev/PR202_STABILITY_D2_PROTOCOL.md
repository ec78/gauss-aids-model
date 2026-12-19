# PR-202 stage D2: frozen protocol for the solution-stability diagnostic

Status: **D2 v1 FROZEN. Owner-approved 2026-12-18; §13 items A1-A7
approved as drafted.** Binding from the freeze commit (the merge of this
document). Any change to §2-§10 is a new protocol version, recorded in this
Status line, with a new freeze manifest.

Design: `dev/PR202_STABILITY_DIAGNOSTIC_DESIGN.md` (D0; owner decisions in
§12.0 and §12.0a). Calibration evidence: `dev/experiments/pr202_stability_d1/`
(`RESULTS.md`, `out/`, `MANIFEST.json`; merged in `1c8e493`). Freeze
manifest: `dev/experiments/pr202_stability_d2/FREEZE_MANIFEST.json` and its
sidecar digest `FREEZE_MANIFEST.sha256` (§11).

No held-out seed was run, read or scored to write this document. No `src/`
change is part of D2.

## 1. What this protocol fixes

It fixes the semantics D3 must implement and D5 must test: procedure and
struct names, the check list, the status vocabulary, the multi-start arms,
the criterion probe, every tolerance, the labels, the gates G1-G6, the
held-out seed sets, the stop rules, the pass/fail rule and the D5
independent review. D3 may choose internal code structure. It may not
change any constant, rule or name here.

## 2. Frozen API semantics

### 2.1 Procedures

```gauss
proc (struct quaidsStabilityDiagOut) = quaidsStabilityDiagnostics(struct quaidsOut qOut);
proc (struct quaidsStabilityMultiStartOut) = quaidsStabilityMultiStart(w, intcpt, prices, totexp, instr, struct quaidsControl aCtl, weight=0);
```

Both live in a new `src/quaidsstability.src`, loaded after `quaids.src`
and `quaidsshares.src` and before `quaidsworkflow.src` (design §3.3). Both
signatures stay on one line each (CLAUDE.md `build_lcg.ps1` rule). No new
`quaidsControl` field; `quaidsControlCreate()` defaults stay
byte-identical. No new hard dependency (no `optmt`, `sslib` or `pubtable`):
the private probe solver is a reviewed copy inside `quaidsstability.src`
under underscore names, never an `#include` from `dev/`.

Neither procedure changes, refits into, or returns a `quaidsOut`. Neither
returns candidate coefficients. The probe result is a **reference criterion
only, never an estimate**.

### 2.2 Status vocabulary (shared by both structs)

| code | label | tier | condition |
|---:|---|---|---|
| 0 | `NO-CAUTION` (cheap) / `START-STABLE-OBSERVED` (multi) | both | tier success |
| 1 | `NOT-CONVERGED` | both | caller `converged == 0` or `iterations == maxiter` (C1) |
| 2 | `INVALID-RESULT` | both | C2 coefficient/symmetry failure (§3) |
| 3 | `INVALID-CRITERION` | both | cheap: `homogCrit` missing or nonfinite; multi: `critUser` missing or nonfinite |
| 4 | `DOMINATED` | multi | `critBest - critUser > critTol` (§4.5) |
| 5 | `MULTIPLE-SOLUTIONS` | multi | `nClusters >= 2` and not dominated |
| 6 | `CAUTION` | both | soft signals only (cheap: §3 C3b/C4; multi: some arm invalid while every valid arm is in one cluster) |
| 7 | `NOT-ITERATED` | both | `maxiter == 1` (LA-AIDS); not applicable, never an error |
| 8 | `PROBE-FAILED` | multi | the criterion probe returned no eligible endpoint (§4.4) |

Precedence (first match wins): 7, 1, 2, 3, 4, 5, 8, 6, 0. Independent 0/1
fields keep coexisting facts visible under a higher-precedence status.

Code 4 is multi-start only: the cheap tier's data-taking C5 is dropped
(§3). Code 8 is new relative to design §4 (owner approval item A3).

### 2.3 Outputs

```gauss
struct quaidsStabilityDiagOut {
    matrix status;          string statusLabel;
    matrix applicable;      matrix outsideEvidence;
    matrix converged;       matrix atIterCap;
    matrix resultValid;     matrix critValid;
    matrix historyCaution;  matrix tailRatio;        // C3b
    matrix iterFracCaution; matrix iterFrac;         // C4
};

struct quaidsStabilityMultiStartOut {
    matrix status;          string statusLabel;
    matrix applicable;      matrix outsideEvidence;  matrix startStable;
    matrix nArms;           matrix nConverged;       matrix nValid;
    matrix nClusters;       matrix dominated;
    matrix armConverged;    matrix armValid;         matrix armIterations;   // 8 x 1
    matrix armCrit;         matrix armCluster;                               // 8 x 1
    matrix armCoefDist;     matrix armShareDist;                             // 8 x 1, vs arm 1
    matrix critUser;        matrix critBest;         matrix critGap;
    matrix bestSource;      // 1..8 = restart arm, 9 = probe
    matrix probeRun;        matrix probeValid;       matrix probeNEligible;
    matrix probeCrit;       matrix probeGap;
    matrix coefTol;         matrix shareTol;         matrix critTol;   matrix minValid;
};
```

Matrix and string fields only. `startStable` is always 0 or 1, never
missing. Fields that a tier could not compute are missing (`.`), never 0.

### 2.4 `outsideEvidence` (owner Q5: run and flag, never reject)

- Multi-start: 1 when `aCtl.homogenous != 1`, or `weight` is not the
  scalar 0, or `aCtl.b0` is not the scalar 0; otherwise 0.
- Cheap tier: 1 when `qOut.homogenous != 1` or `qOut.weighted == 1`;
  otherwise 0. A user `b0` is not recorded in `quaidsOut`, so the cheap
  tier cannot see it; the documentation must say so.
- `outsideEvidence = 0` is **not** a claim that the data are inside the
  evidence envelope. Every dataset outside the synthetic family of §6
  (N = 5, T = 3000) is outside it, including all real data.

## 3. Cheap tier (struct-only; owner decision 5, design Q6)

Reads only `quaidsOut` fields: `linear`, `maxiter`, `converged`,
`iterations`, `iterHistory`, `homogCrit`, `homogB`, `bestB`, `symValid`,
`homogenous`, `weighted`. No data, no refit.

| ID | Check | Status | Kept because |
|---|---|---|---|
| C1 | `converged == 0` or `iterations == maxiter` | 1 | regression check for G3 (D1: never fires on converged fits) |
| C2 | nonfinite `homogB` or `bestB`, or `homogenous == 1` and `symValid == 0` → `resultValid = 0`, status 2; nonfinite or missing `homogCrit` → `critValid = 0`, status 3 | 2 / 3 | integrity |
| C3b | **QUAIDS only** (`linear == 0`): `tailRatio > 0.9`, where `tailRatio` is the geometric mean of `e_k/e_{k-1}` over the last `m = min(10, K-1)` steps of `iterHistory[.,2]` (`K` rows). Missing when `K < 3`, `cols != 2`, or any ratio is ≤ 0; missing never flags | 6 | D1: QUAIDS 1/6 wrong, 0/6 correct |
| C4 | **QUAIDS only**: `iterFrac = iterations/maxiter > 0.8` | 6 | D1: QUAIDS 3/6 wrong, 0/6 correct |

`tailRatio` and `iterFrac` are computed and reported for AIDS as well, but
for AIDS they never set `historyCaution`, `iterFracCaution` or the status:
D1 found no AIDS separation (0/3 wrong, 0/13 correct), and the design §4.1
rule drops a soft check that does not separate (owner approval item A5).

**Dropped:** C3a (any tail increase; D1 false alarm 7/13 correct AIDS
fits: noise) and C5 (Stone reference dominance; never fired on dev, the
Stone criterion is below the fit's at every converged seed). The cheap
tier therefore never reports `DOMINATED`.

Cheap success (`NO-CAUTION`) means only that no visible sign of failure
was found. It is labelled "stability not established by multi-start" and is
never evidence of correctness. D1 shows the cheap tier detects none of the
structurally wrong AIDS fits.

## 4. Multi-start tier

### 4.1 Applicability and first stage

- `aCtl.maxiter == 1` → status 7, `applicable = 0`, `startStable = 0`,
  nothing else run.
- Arm 1 is `quaidsFit(w, intcpt, prices, totexp, instr, aCtl)` (with
  `weight`), the caller's own configuration refitted.
- The Stone reference is `quaidsFit()` with `maxiter = 1` and otherwise
  the caller's `aCtl`. Its `homogB` (`bStone`), `intcptFull` and `u` are the
  first stage for every start and every criterion evaluation. D3 must
  check that arm 1's `u` and `intcptFull` equal the Stone fit's bitwise
  (D1 found them identical on all 60 dev fits); a difference is an
  `INVALID-CRITERION` integrity failure, not a silent fallback.
- When arm 1 is not converged (C1), status 1 is returned after arm 1;
  restarts and the probe are not run (`probeRun = 0`).

### 4.2 Common exact criterion

`critExact(b) = -f`, where `{f, feas, res} = _directObjCoreHomotopy(
_directObjPack(b, n1) ./ scaleVec, w, intcptFull, prices, totexp, u, aCtl,
ng, n1, scaleVec, 1)` with `scaleVec = _directObjScale(bStone, n1)`
(`dev/experiments/convergence-anderson/direct_objective.src`, frozen), i.e.
`-ln det(Sigma[1:n1,1:n1])` at the reduced raw `b` in `homogB` layout.
Missing when `b` is missing or nonfinite, or `feas == 0`, or `f` is
missing. `critUser = critExact(arm 1 homogB)`. This is `d1_lib.src`
`_d1Crit`. The comparison is on the homogeneity-restricted reduced
coefficients (`homogB`) on both sides, exactly as calibrated in D1.

### 4.3 Restart arms (K = 8, "R8")

All arms use the caller's `aCtl`, data and `weight`, except as listed:

| arm | start |
|---:|---|
| 1 | caller's `aCtl` as given |
| 2 | Stone start, `relax = .75` |
| 3 | `b0` = start recipe 2 (relative noise .3) |
| 4 | recipe 5 (standardized noise .3) |
| 5 | recipe 9 (price block, standardized .3) |
| 6 | recipe 11 (gamma sign flip) |
| 7 | recipe 13 (beta sign flip) |
| 8 | recipe 14 (core block standardized .3) |

Recipes are `d1_lib.src` `_d1Start` (for AIDS draw-for-draw
`quaidsdirect.src` `_quaidsDirectStart`; the QUAIDS `coreLast` includes
the lambda row), generated in recipe order 1..16 by `_d1AllStarts` from
`bStone` with the fixed internal state **20261009** through `rndKMn()`. The
caller's global RNG state is never read or changed. These are D1's R8 arms
1, 2, 3, 6, 10, 12, 14, 15. D1 found R8 and R17 identical, so R8 is kept.
Restarts stay in the tier for clustering (`MULTIPLE-SOLUTIONS`) and
arm-failure `CAUTION`; D1 shows they cannot detect a wrong fit on their own
(0/9).

**Valid arm:** `converged == 1`, finite `homogB` and `bestB`,
`symValid == 1` when `homogenous == 1`, and finite `critExact`. Invalid
arms are counted and never compared or passed to `maxc`/`minc`.

### 4.4 Criterion probe (required; owner decisions 3 and 4)

Run only when arm 1 is converged and valid (status not 1, 2 or 3).

- **AIDS** (`linear == 1`): the frozen prototype procedure
  `_quaidsDirectFit` (`dev/prototypes/aids_direct_lm/quaidsdirect.src`,
  the E2 `L16` method: cold LM from 16 starts `_quaidsDirectAllStarts`,
  internal seed 20261009, its own eligibility and `_quaidsDirectSelect`
  selection). `probeValid = dOut.ok`; `probeCrit = dOut.homogCrit`;
  `probeNEligible` = its eligible-start count.
- **QUAIDS** (`linear == 0`): **L16 only, no C16 continuation.** For each
  of the 16 `_d1AllStarts(bStone, nIntFull, n1, 1)` starts, cold LM
  `_directLMHomotopyDiag(theta0, ..., maxIter = 500, gradTol = 1e-3,
  h = 1e-6, verbose = 0, homotopy = 1, faultMode = 0, 0, 0)` with
  `theta0 = _directObjPack(start, n1) ./ scaleVec`. Endpoint eligible when
  `retcode == 0`, the unpacked endpoint is finite and its `critExact` is
  finite. `probeCrit` = the largest eligible `critExact`, ties to the lowest
  start. `probeValid = (probeNEligible >= 1)`.
- `probeGap = probeCrit - critUser`.
- `probeValid == 0` → status 8 `PROBE-FAILED` (unless a higher-precedence
  status applies) and `startStable = 0` (owner approval item A3). The E2
  QUAIDS no-result seeds (43, 112, 125, 134, 151, 160, 167, 182, 187, 190;
  all held out) are the expected stress cases. D1: QUAIDS L16 had 11-16 of
  16 eligible starts on every dev seed, so this branch never fired there.

The frozen probe is defined only for the evidence configuration
(`homogenous = 1`, unweighted). With `aCtl.homogenous != 1` or a nonzero
`weight` the probe is not run (`probeRun = 0`, `probeValid = 0`), so the
status is 8 and `startStable = 0`: stability is never reported as
established where the required candidate source was not run. A user `b0`
does not stop the probe (its starts come from the Stone fit); it only sets
`outsideEvidence = 1`.

The probe endpoint is used only through `probeCrit`. It is never returned,
never used to build a `quaidsOut`, and never substituted for the caller's
fit.

### 4.5 Comparison rule and tolerances (frozen)

| constant | value | rule |
|---|---|---|
| `critTol` | **0.12** | §5 |
| `coefTol` | 0.05 | design §4.2 (E2 basin threshold) |
| `shareTol` | 1e-3 | design §4.2 |
| `minValid` | 2 (including arm 1) | design §4.2 |

- `critBest` = the largest of the valid arms' `critExact` and `probeCrit`
  (when `probeValid`). Ties go to the lowest source index, arms 1..8 before
  the probe (9). `bestSource` records it. `critGap = critBest - critUser`.
- **Dominated** iff `critGap > critTol` (strict; `critGap == critTol` is not
  dominated). `dominated` is 1 whenever this holds, whatever the status.
- **Distinct:** two valid arms are distinct when the max absolute
  difference over the structural rows `1..ng-1` (u row excluded) of
  `homogB[., 1:n1]` exceeds `coefTol`, **or** their sample-average fitted
  shares of goods `1..n1` (`meanc(w[., 1:n1] - res[., 1:n1])`, from the
  criterion evaluation) differ by more than `shareTol` in any good. This is
  D1's calibrated proxy for "shares at the sample-mean point" (owner
  approval item A7). Clusters are single-linkage components of
  "not distinct". `armCluster` numbers clusters by their lowest arm; arm 1
  is always in cluster 1; invalid arms are missing.
- **Economic identities** (adding-up, homogeneity, symmetry when imposed)
  are integrity checks only (status 2 for arm 1; an arm failing them is
  invalid).
- `startStable = (status not in {1, 2, 3, 7}) and (dominated == 0) and
  (nClusters == 1) and (nValid >= minValid) and (probeValid == 1)`.
  Equivalently `startStable = 1` exactly when the status is 0 or 6.

## 5. critTol: rule and choice (dev data only)

**Rule** (the one proposed in the D2 instruction, before the value was
computed): `critTol` is the geometric midpoint of the D1 dev separating
window `(L, U)`, rounded to two significant figures, where

- `L` = the largest probe gap among dev converged fits that are correct
  under **both** labels (§6), both models; and
- `U` = the smallest probe gap among dev converged fits that are wrong
  under **either** label and whose gap exceeds `L`.

A geometric (not arithmetic) midpoint is used because gaps range over three
orders of magnitude (0.001 to 9.4) and a midpoint should leave the same
*multiplicative* margin to each side.

**Values** (from `dev/experiments/pr202_stability_d1/out/seeds_m*.csv`,
column `probeCritL - critUser`; L16 for both models):

- `L = 0.0343534` (QUAIDS seed 7, bsErr 0.897, pfErr 0.116).
- `U = 0.4205662` (QUAIDS seed 8, bsErr 1.208, pfErr 0.738).
- `sqrt(L*U) = 0.12020` → **critTol = 0.12**, a margin of 3.5× on each
  side.

`U` deliberately includes QUAIDS seed 8, which is wrong only under the
bucket label. Under the structural label alone, `U` would be 2.228 (AIDS
seed 15) and the rule would give 0.28. The lower value is chosen because it
favours detection (G1) over false alarms; the 0.28 alternative is not
used, and is stated only as the sensitivity of the rule to that choice.

**Dev classification at 0.12** (the expected D3 equivalence result, §8.2):

| model | structurally wrong, detected | u-row-only, detected | clean correct, flagged |
|---|---|---|---|
| AIDS | 2/2 (15, 18) | 0/1 (22, gap 0.0090) | 0/13 (max gap 0.0091) |
| QUAIDS | 4/4 (3, 5, 10, 23) | 1/2 (8 yes, gap 0.42; 22 no, gap 0.0133) | 0/6 (max gap 0.0344) |

Every value in `(L, U)` gives this same table; nothing else on dev data
distinguishes them.

**Stated limitation.** `L` rests on 19 clean-correct fits (13 AIDS, 6
QUAIDS). The QUAIDS correct-fit gaps (0.0047 to 0.0344) are much wider
than AIDS (0.0011 to 0.0091), and the held-out QUAIDS correct set is far
larger than six. A held-out correct QUAIDS fit with a gap above 0.12 is a
false alarm; G2 measures that risk, and it is not reduced by retuning.

## 6. Labels (owner decision 1)

Computed by the D5 harness from the truth, never by the diagnostic, with
the frozen `d1_lib.src` `_d1Labels` definitions:

- `bsErr` = `max |qOut.bS - trueParams|` over all rows including u (the
  sweep bucket, threshold 1.0).
- `pfErr` = E0 projection-free structural error: `max |full - trueParams|`
  over all rows except the last (u) row, with
  `full = _quaidsDirectFull(qOut.homogB[., 1:n1], nIntFull)` (threshold
  1.0).

Populations, among caller fits (arm 1):

| population | definition | used by |
|---|---|---|
| **NC** | `converged == 0` | G3 |
| **SW** structurally wrong | `converged == 1` and `pfErr > 1` (any `bsErr`) | **G1** |
| **UO** u-row-only wrong | `converged == 1`, `pfErr <= 1`, `bsErr > 1` | known limitation, reported separately, never dropped, not in G1 or G2 |
| **CC** clean correct | `converged == 1`, `bsErr <= 1`, `pfErr <= 1` | **G2** denominator |
| **LM** label missing | `converged == 1` and either label missing | integrity anomaly, listed |

The bucket-label result (`startStable = 0` among `bsErr > 1` and among
`bsErr <= 1`) is reported alongside, for every set, and never gated.

Dev: SW = AIDS {15, 18}, QUAIDS {3, 5, 10, 23}; UO = AIDS {22}, QUAIDS
{8, 22}. UO is not a G1 exemption invented here: it is the owner's
decision 1, and the UO detection rate is published next to G1.

## 7. Seed sets

DGP for every synthetic fit: `_quaidsSyntheticDGP(3000, seed, q, 1)`
(`tests/quaidsfixtures.src`), N = 5 goods; caller `aCtl =
quaidsControlCreate()` with `linear = 1-q`, `maxiter = 100`,
`err = 1e-4`, `homogenous = 1`, `relax = 1`, `b0 = 0`, unweighted; q = 0
(AIDS) and q = 1 (QUAIDS).

| set | seeds | status | role |
|---|---|---|---|
| Dev | 1-30 | used in D1 | calibration (done); D3 equivalence check (§8.2) |
| **H1** | **31-200** (170 per model) | held out, design-assigned (§7.1) | **binding**: G1, G2, G3; the "documented wrong-fixed-point cases" |
| **H2** | **6001-6200** (200 per model) | fresh, never used by any study | **binding** replication: G1, G2, G3 (owner approval item A2) |
| Determinism | 31, 115, 200, 6001, 6100, 6200 (both models) | subset of H1/H2 | G4 rerun |
| Revision block | 6201-6400 | reserved, never run | replaces H2 only after a protocol revision (§9) |
| Not used | 3001-3050 (reserved by SYMMETRY_PROTOCOL, T = 300), 1001-1030, 2001-2170, 2201-2370 (symmetry study), 501-503, 601-602, 204 (fixtures) | – | – |

**H1 exposure, stated plainly.** The H1 fixed-point buckets are published
(`anderson_sweep_output.txt`, the seed list of record: AIDS 35 bucket-wrong,
QUAIDS 37), and E2 ran direct LM on H1 and published that its endpoints were
correct on 170/170 AIDS and 160/170 QUAIDS seeds
(`convergence-anderson/E2_RESULTS.md`, `e2_out/`). No PR-202 diagnostic,
`critGap` or fixed-point `pfErr` has ever been computed on H1, and the
D2 author did not open any H1 output. The probe's held-out success on H1 is
therefore partly known in advance; H2 exists to give a confirmation on
seeds that no method has touched. H2's labels are unknown to everyone.

**H2 range check** (done for D2): no file under `dev/`, `tests/`, `src/` or
`examples/` uses seeds 6001-6400 with this DGP.

## 8. Run order (D3 → D5)

### 8.1 Before D5 (D3/D4 gates, already in the design)

D3 implements §2-§4 exactly, with the design §8 tests and guards; D4 does
the docs and integration (owner Q4: additive fields only). Neither may run
an H1 or H2 seed.

### 8.2 D5 prerequisites (each must pass before any held-out diagnostic output exists)

1. **Freeze verification.** `python -I dev/experiments/pr202_stability_d2/make_freeze_manifest.py --verify`
   prints `MANIFEST OK`.
2. **Pre-run manifest.** A `dev/experiments/pr202_stability_d5/PRERUN_MANIFEST.json`
   records SHA-256 of the D3 implementation (`src/quaidsstability.src`,
   `src/quaids.sdf`), the D5 harness, the D5 analysis script and its
   unit tests, plus the D2 manifest's digest, git HEAD and versions. It is
   committed before step 4. Nothing it lists changes afterwards.
3. **A1 integrity, held-out part.** The 340 H1 BASE fits reproduce the
   seed list of record (converged flag, iteration count, bucket) exactly,
   before any diagnostic runs (design §7.1). Any difference stops D5 for
   diagnosis; labels are not re-derived.
4. **Equivalence check (E).** On dev seeds 1-30, both models, the shipped
   `quaidsStabilityMultiStart()` reproduces D1: `critUser` within 1e-10 of
   `seeds_m*.csv`; R8 arms' `converged`/`iterations` identical to
   `arms_m*.csv` arms 1, 2, 3, 6, 10, 12, 14, 15 and their `critExact`
   within 1e-10; `probeCrit` within 1e-8 of `probeCritL`; and the dev
   classification table of §5 exactly. A failure is fixed in the
   implementation; no constant changes.
5. **Seed guard.** The harness refuses, before reading any data, any seed
   outside the requested set (the `confirm_analyze.py --mode` pattern).

### 8.3 D5 execution (once)

Ascending seed order, AIDS then QUAIDS, H1 then H2. Per seed the harness
records: labels (§6), caller fields, every multi-start and cheap-tier
output field, the per-component wall time. Then the determinism reruns
(G4), then G6 (real data), then the analysis, once, over all outputs.

- **Interim look:** one, after the first 20 seeds of H1 AIDS, for
  integrity and runtime only. It prints no detection or false-alarm
  statistic.
- **Runtime cap:** 8 h wall for all of D5 on this machine. If the interim
  projection exceeds it, stop for feasibility (§9). D1 medians suggest
  about 3 s (AIDS) and 5 s (QUAIDS) per converged seed, so about 1 h
  total. Seeds over 900 s are listed. Timing is never a decision input or
  a speed claim.

## 9. Stop rules

- **A1 or E fails** → stop before any held-out diagnostic; diagnose; fix
  only implementation or harness, never constants.
- **Integrity failure during execution** (crash, harness error, seed
  guard trip, determinism difference) → fix and rerun **all** seeds of the
  affected set, keeping the failed run's outputs and a written reason.
  After two integrity failures D5 stops and the protocol needs a revision.
- **Revision** (any change to §2-§7) → new protocol version and new freeze
  manifest. H2 is then replaced by the revision block 6201-6400 and never
  rerun. H1 cannot be replaced (it is the documented set); results from any
  earlier H1 run are published next to the revised run.
- **No efficacy peeking**, no rerun for any reason other than integrity,
  and no gate is loosened after any held-out output exists.

## 10. Gates and the pass/fail rule

All rates below come with exact Clopper-Pearson 95% intervals.

| gate | definition | binding |
|---|---|---|
| **G1 detection** | In each of H1 and H2, each model: **zero** SW seeds with `startStable = 1`. Reported: SW detected/total; which signal detected each (dominance by probe, dominance by arm, clustering, `PROBE-FAILED`); UO detected/total (known limitation); bucket-label detection. | yes |
| **G2 false alarm** | Per model, over H1 ∪ H2 CC seeds: `startStable = 0` rate **≤ 10%** (point estimate). Per-set rates and the CP upper bound are reported, not gated. | yes |
| **G3 non-convergence** | Every NC seed in H1 and H2: status 1 in both tiers and `startStable = 0`. | yes |
| **G4 determinism** | The determinism seeds rerun in a fresh process give bit-identical output structs (both tiers), and the caller's RNG state after each call equals its state before (checked by drawing the next `rndKMn` value from a fixed state round each call). | yes |
| **G5 compatibility** | `git diff --exit-code <D2 freeze commit> -- src/quaids.src src/quaidsutil.src` is empty; `quaidsControlCreate()` defaults unchanged; `tests\run_source_tests.ps1` full suite passes on the D5 commit. | yes |
| **G6 real data** | Blanciforti86 (`tests/fixtures/published/blanciforti86_food32.csv`, n = 4, T = 32, as `tests/quaids_published_validation_test.e`), AIDS and QUAIDS iterated: both tiers' status, every field and the wall time recorded. Truth-free, outside the envelope. | no |

Separately reported, not gated: cheap-tier status distribution per
population; the full `probeGap` distribution for CC, UO and SW; how many CC
seeds have `probeGap` in (0.0344, 0.12] (inside the margin); probe failures
per population; cost.

**Pass rule.** PR-202's multi-start tier may support a production
claim only if A1 and E pass, G1-G5 all pass, and the D5 independent review
(§12) has no unresolved blocking finding. G6 never blocks.

**Fail rule.** If G1 or G2 fails, the result is published as is in
`dev/experiments/pr202_stability_d5/RESULTS.md`, iterated AIDS/QUAIDS stay
Experimental, and the diagnostic may ship only with that stated. The gate
is not reinterpreted. If G3, G4 or G5 fails, it is a defect: fix it and
rerun under §9.

## 11. Freeze manifest

`dev/experiments/pr202_stability_d2/FREEZE_MANIFEST.json`, written by
`make_freeze_manifest.py --write` and checked by `--verify` (exit 0 and
`MANIFEST OK` only if every hash matches). Convention as
`symmetry/SYM_FREEZE_MANIFEST.json` and `convergence-anderson/FREEZE_MANIFEST.json`:
repository-relative paths, SHA-256 of each file's bytes with CRLF
normalized to LF (equal to the git blob in an `autocrlf` checkout), no
timestamp, versions and git HEAD recorded, and the manifest's own digest in
the sidecar `FREEZE_MANIFEST.sha256`. It covers:

- this protocol and the design document;
- the D1 evidence that fixes `critTol` and the dev classification
  (`RESULTS.md`, `README.md`, `MANIFEST.json`, `out/seeds_m*.csv`,
  `out/arms_m*.csv`, `out/probe_m*.csv`, `out/columns.txt`,
  `out/d1_summary.json`, `out/d1_tables.md`);
- the frozen definitions this protocol cites (`d1_lib.src`, `d1_core.inc`,
  `d1_includes.inc`, `d1_analyze.py`; `direct_objective.src`,
  `pilot_lib.src`, `anderson_sweep_output.txt`; `quaidsdirect.src` and
  `symmetry/SYM_FREEZE_MANIFEST.json`);
- the shipped files whose behaviour is fixed (`src/quaids.sdf`,
  `src/quaidsutil.src`, `src/quaidsiv.src`, `src/quaidselas.src`,
  `src/quaidsslutzky.src`, `src/quaids.src`) and `tests/quaidsfixtures.src`;
- the G6 dataset;
- the manifest script itself.

"git HEAD" in the manifest is the commit the manifest was written on. The
freeze commit is the merge of this PR after owner approval; if approval
needs edits, the manifest is regenerated and the digest changes.

## 12. D5 independent review (owner Q8)

A **separate agent session with no authoring role** in D2-D5 (it wrote no
protocol, implementation, harness or analysis) reviews D5 before any
production-readiness claim. It records
`dev/experiments/pr202_stability_d5/INDEPENDENT_REVIEW.md` with, at least:

1. The D2 manifest and the D5 pre-run manifest verify at the start and the
   end of the review; the freeze commit precedes every held-out output.
2. The run followed §8-§9: A1 and E passed first; seed guards held; one
   interim look with no efficacy statistic; reruns only for integrity,
   with outputs kept.
3. The implementation matches §2-§4 (constants, arms, starts, probe
   configuration, precedence, strict tolerance edge, invalid arms never
   compared, no probe estimate returned).
4. Labels follow §6, and UO cases are reported, not dropped or relabelled.
5. Every gate is computed as defined in §10; G1 and G2 are reported with
   their CP intervals; failures are reported as failures.
6. No overclaim: documentation and `RESULTS.md` claim nothing beyond
   design §2.3 (no uniqueness, global optimality, correctness or validity
   outside the envelope; `outsideEvidence = 0` is not envelope membership).
7. G5: `quaidsFit()` and defaults unchanged; full suite and release gate
   evidence present.

Blocking findings must be resolved (or the claim withdrawn) before
release. The review and the author's responses stay in the repository.

## 13. Owner approval items (before the freeze)

The owner's decisions 1-5 (design §12.0a) are applied as given. These
choices are D2's own and need approval:

- **A1. critTol = 0.12** by the geometric-midpoint rule of §5, with
  `U` taken at QUAIDS seed 8 (0.42), not the structural-only 2.23 (which
  would give 0.28).
- **A2. H2 = seeds 6001-6200 as a binding fresh replication set** for G1,
  G2 and G3, in addition to the design-assigned H1 = 31-200; revision
  block 6201-6400. Alternative: H2 descriptive only.
- **A3. `PROBE-FAILED` (code 8) gives `startStable = 0`.** A probe failure
  on an SW seed then counts as detected (shown separately in G1), and on a
  CC seed as a false alarm. Alternative: `CAUTION` with `startStable = 1`,
  which would let a wrong fit pass when the probe fails. The same rule
  makes `homogenous = 0` and weighted calls always `PROBE-FAILED` (§4.4).
- **A4. Label populations.** G2's denominator is CC (correct under both
  labels); UO seeds are in neither G1 nor G2. Alternative: G2 over all
  structurally correct fits (CC ∪ UO).
- **A5. C3b and C4 QUAIDS-only** soft `CAUTION`; computed but inert for
  AIDS.
- **A6. G2 per model over H1 ∪ H2**, rather than per set.
- **A7. Share-distance proxy**: sample-average fitted shares (as
  calibrated in D1), not shares at the sample-mean point.
