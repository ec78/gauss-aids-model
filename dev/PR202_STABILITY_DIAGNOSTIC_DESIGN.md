# PR-202 design: solution-stability diagnostic for iterated AIDS/QUAIDS

Status: **D0 design, owner-approved for D1 (2026-12-18); decisions in §12.0.
D1 complete; owner decisions from D1 in §12.0a; D2 protocol frozen
(owner-approved 2026-12-18): `dev/PR202_STABILITY_D2_PROTOCOL.md`. No `src/` code.**
Roadmap item: `dev/PUBLIC_RELEASE_ROADMAP.md`, PR-202 and the
Production-Readiness Exit Criteria ("PR-202 is complete and detects the
known wrong-fixed-point cases").
Pattern: the shipped 0.5.0 TVP diagnostics
(`dev/TVP_DIAGNOSTIC_PUBLIC_API_DESIGN.md`). That design has a cheap default
tier, an opt-in fixed multi-start tier, a stability flag kept apart from the
optimizer's own success flag, and an explicit list of non-claims.

Nothing in this document changes `quaidsFit()`, `quaidsControlCreate()` or
any shipped output. Every threshold below marked *provisional* is a D1
calibration target. It becomes binding only in the D2 frozen protocol,
which is written before any held-out result is examined.

## 1. Problem and evidence base

`qOut.converged == 1` means the successive-substitution iteration met
`aCtl.err` within `aCtl.maxiter`. It does not mean the fixed point is the
intended one. The committed evidence:

| Source (committed) | What it shows |
|---|---|
| `tests/quaids_convergence_sweep.e`, Milestone 12 in `dev/GOLD_STANDARD_TODO.md` | 200 seeds, `tobs=3000`, `err=1e-4`, `maxiter=100`, `homogenous=1`. AIDS: 39% never converged, **19% converged-but-wrong**, 42% correct. QUAIDS: 54.5% / **21.5%** / 24%. |
| `dev/experiments/convergence-anderson/anderson_sweep_output.txt` (commit `7e98720`), `BASE` column | The per-seed buckets of that same baseline. It reproduces the published counts exactly (AIDS 78/38/84, QUAIDS 109/43/48), so it is the **seed list of record** (§7.1). |
| `anderson_full_multistart_benchmark_output.txt` (16 structured starts, safeguarded Anderson, max-`homogCrit` selection) | **Start agreement is not correctness.** 44 of 77 wrong AIDS selections and 28 of 122 wrong QUAIDS selections had exactly **one** distinct converged solution. In contrast, 58/77 AIDS and 117/122 QUAIDS wrong selections had a lower criterion than the truth: they were *criterion-dominated*. |
| `E2_RESULTS.md`, `dev/AIDS_DIRECT_LM_DESIGN.md` | Direct LM maximising the exact criterion `critExact = -ln det(Sigma)` from 16 starts was correct on 170/170 held-out AIDS seeds and 160/170 QUAIDS seeds (10 visible no-results), with **0 returned-wrong**. The fixed point is generally **not** a stationary point of that criterion. Direct LM is a private prototype, not shipped. |

Design consequence: a multi-start tier that only restarts the shipped
fixed-point iteration and counts distinct endpoints will, on this evidence,
miss a large share of the documented wrong cases. The comparison rule must
also include **criterion dominance**: some candidate reaches a materially
higher exact criterion than the caller's fit. How strong a candidate
generator is needed is the central D1 question (§7.2) and owner question
**Q1**.

## 2. Scope and claims

### 2.1 In scope

- `quaidsFit()` iterated paths only: iterated AIDS (`linear=1`,
  `maxiter>1`) and QUAIDS (`linear=0`, `maxiter>1`).
- Evidence-backed configuration: `homogenous=1`, unweighted, default
  `b0`, `alpha0` as supplied. Other configurations (homogenous=0, sampling
  weights, user `b0`) are owner question **Q5**.
- Workflow integration for `quaidsWorkflowFit()`,
  `quaidsWorkflowScenarioFit()` and `quaidsSurveyWorkflowFit()` (§6).

### 2.2 Out of scope

- LA-AIDS (`maxiter=1`). There is no iteration, so stability is not
  applicable; the diagnostic reports `NOT-ITERATED` (§4) and does not fail.
- `quaidsZeroFit()`, `quaidsCurvatureFit()`, TVP-AIDS (already covered by
  0.5.0's own diagnostics), and per-replicate diagnosis inside
  bootstrap/replicate procedures. These keep inheriting the base model's
  tier.
- Any change to `quaidsFit()`'s algorithm, defaults or output, or a new
  estimator that *returns* estimates. The diagnostic may report that a
  better-criterion candidate exists; it never substitutes that candidate
  for the caller's fit.
- Custom start grids, parallel fitting, automatic retry, inference on
  candidates.

### 2.3 What the diagnostic claims, and what it does not

It answers two questions:

1. **Cheap:** given one completed fit, are there visible signs it should
   not be trusted? (Not converged, hit the iteration cap, invalid numbers,
   an iteration history that oscillated rather than settled, the
   symmetry block degraded, or a cheap reference point with a better
   criterion.)
2. **Multi-start:** across a fixed, documented set of starts, did every
   valid candidate agree with the caller's fit (one cluster), and did none
   reach a materially higher exact criterion?

It does **not** claim: global optimality, uniqueness, recovery of the true
parameters, correctness of standard errors, or validity outside the
evidence envelope (one synthetic DGP family, N=5, T=3000, plus whatever
D5 adds). A `startStable=1` result is "no instability observed on this
grid", in exactly the sense of 0.5.0's `START-STABLE-OBSERVED`.

## 3. Public procedures (names provisional, Q7)

Names follow 0.5.0's `quaidsTVPDiagnostics` / `quaidsTVPMultiStartDiagnostics`
pair and reuse `quaidsControl` unchanged (no new control fields, so
`quaidsControlCreate()` defaults stay byte-identical).

### 3.1 Cheap tier

```gauss
proc (struct quaidsStabilityDiagOut) = quaidsStabilityDiagnostics(
    struct quaidsOut qOut);
```

Struct-only, no refit, no data. It reads only fields `quaidsFit()`
already returns: `model`, `linear`, `maxiter`, `converged`, `iterations`,
`finalErr`, `iterHistory`, `homogCrit`, `homogB`, `bestB`, `symValid`,
`homogenous`.

A data-taking variant adds one Stone (`maxiter=1`) fit and an exact
criterion re-evaluation, which enables the cheap **reference-dominance**
check (§4.1, item C5). Whether the cheap tier takes data is owner
question **Q6**. It is decided by D1 evidence on whether C5 detects
anything the struct-only checks miss.

### 3.2 Opt-in multi-start tier

```gauss
proc (struct quaidsStabilityMultiStartOut) = quaidsStabilityMultiStart(
    w, intcpt, prices, totexp, instr, struct quaidsControl aCtl, weight=0);
```

Self-contained: arm 1 *is* the caller's configuration, refitted, so every
comparison is on identical data and settings. Arms 2..K are fixed
documented starts passed through the existing public `aCtl.b0` seam.
`quaidsFit()` itself is not modified. Only `maxiter`, `err`, `relax`,
`linear`, `homogenous` and `alpha0` from `aCtl` are used.

The grid, tolerances and the comparison rule are fixed contract, not
arguments, until separate evidence supports a wider surface (the 0.5.0
precedent). No printer procedures are added initially (Q7).

### 3.3 Placement

New sibling file `src/quaidsstability.src`, added to `package.json`'s
`src` array after `quaids.src` and `quaidsshares.src` (which it calls) and
before `quaidsworkflow.src`/`quaidssurvey.src` (which will call it).
Structs go in `src/quaids.sdf`. No new hard dependency: no
`optmt`, `sslib` or `pubtable`. If Q1 selects the criterion probe, its
private solver lives in the same file under underscore names (a reviewed
copy of the prototype's AIDS path, as in `dev/AIDS_DIRECT_LM_DESIGN.md`
§4), not `#include`d from `dev/`.

## 4. Checks and status vocabulary

One shared numeric vocabulary for both structs, so generic status handling
cannot reinterpret a code (0.5.0 rule):

| code | label | tier | meaning |
|---:|---|---|---|
| 0 | `NO-CAUTION` / `START-STABLE-OBSERVED` | cheap / multi | tier-specific success |
| 1 | `NOT-CONVERGED` | both | caller's fit `converged==0` |
| 2 | `INVALID-RESULT` | both | nonfinite coefficients, or homogeneity requested and `symValid==0` |
| 3 | `INVALID-CRITERION` | both | criterion missing, nonfinite or not re-evaluable |
| 4 | `DOMINATED` | both | a valid candidate's exact criterion exceeds the caller's by more than `critTol` |
| 5 | `MULTIPLE-SOLUTIONS` | multi | two or more distinct converged clusters, none dominating |
| 6 | `CAUTION` | both | soft signals only (§4.1 C3/C4; multi: some arms failed to converge but all valid arms agree) |
| 7 | `NOT-ITERATED` | both | LA-AIDS; not applicable |

Precedence: `NOT-ITERATED`, `NOT-CONVERGED`, `INVALID-RESULT`,
`INVALID-CRITERION`, `DOMINATED`, `MULTIPLE-SOLUTIONS`, `CAUTION`, success.
Independent 0/1 fields preserve coexisting facts (for example, `dominated=1`
stays visible under a top-level `INVALID-RESULT`).

### 4.1 Cheap tier checks

| ID | Check | Source | Status |
|---|---|---|---|
| C1 | `converged`, `iterations == maxiter` | qOut | 1 |
| C2 | finite `bestB`/`homogB`; `symValid` when `homogenous=1`; finite `homogCrit` | qOut | 2 / 3 |
| C3 | Iteration-history shape: the tail of `iterHistory` (last *m* steps) is monotone, not oscillating or plateaued near `err` | qOut | 6 |
| C4 | Iterations used above a fraction of `maxiter` (provisional 0.8) | qOut | 6 |
| C5 | *(data variant only, Q6)* exact criterion at the Stone start exceeds the fit's exact criterion by more than `critTol` | 1 Stone fit + 2 criterion evaluations | 4 |

C3/C4 are soft. They are reported only if D1 shows they separate wrong
from correct fits better than chance on dev seeds. Otherwise they are
dropped before D2 rather than shipped as noise.

### 4.2 Multi-start tier

**Starts (provisional, frozen at D2):** K = 8 arms.

1. The caller's `aCtl` as given (default Stone start, or the caller's `b0`).
2. Stone start with `relax=.75` (the documented evidence-backed damping).
3. Arms 3..8: a fixed subset of the 16 benchmark recipe family
   (`anderson_full_multistart_benchmark.e`: relative, standardized,
   gamma-sign-flip and beta-sign-flip perturbations of the Stone `homogB`).
   Noise comes from `rndKMn()` with a fixed internal seed and an explicit
   state, never the caller's global stream (direct-LM Q4 precedent).

If Q1 includes the **criterion probe**, it is an extra candidate source.
The probe runs cold LM on the exact criterion from the same starts and
contributes its best valid endpoint as a *reference criterion only*. It is
never returned as an estimate, and no `quaidsOut` is built from it.

**Budget:** each fixed-point arm uses the caller's `maxiter`, so the worst
case is about K × one fit. The probe's cost (E2 medians: AIDS 4.2 s and
QUAIDS 79.5 s per 16 starts, descriptive only) is reported in D1 and
shown in the docs as a cost, not a speed claim. Sequential only.

**Validity per arm:** the arm converged, has finite coefficients, has
`symValid==1` when homogeneity is requested, and its exact criterion is
finite. Invalid arms are counted, never compared, and never passed to
`maxc`/`minc` (0.5.0 rule).

**Common criterion:** every candidate, including the caller's fit, is
re-evaluated by one private exact-criterion evaluator at its `homogB`.
Reported `homogCrit` is computed from the previous iterate, so it is not
comparable across non-fixed-point candidates (SUMMARY.md, Phase 1 check 2).

**Comparison rule (tolerances provisional, D1-calibrated, D2-frozen):**

- *Distinct:* two valid candidates are in different clusters when the
  max |Δ| over structural rows of `homogB` (excluding the nuisance u row,
  as the E2 basin rule does) exceeds `coefTol` (provisional 0.05, the E2
  basin threshold), **or** fitted shares at the sample-mean point differ by
  more than `shareTol` (provisional 1e-3).
- *Dominated:* `critBest - critUser > critTol` (provisional, chosen
  in D1 from the dev-seed distribution of gaps at correctly converged
  fits, because a correct fixed point is not an exact criterion optimum).
  Inclusive tolerance.
- *Economic identities:* adding-up, homogeneity and (when imposed)
  symmetry are checked on each candidate as an integrity check (status 2 on
  failure), not as a stability signal.
- `startStable = (caller converged) and (caller valid) and (no
  DOMINATED) and (nClusters == 1) and (nValid >= minValid)`.
  `minValid` is provisional at 2 including the caller. `startStable` is
  always 0/1 and never missing.

## 5. Outputs

```gauss
struct quaidsStabilityDiagOut {
    matrix status;          string statusLabel;
    matrix applicable;      // 0 for LA-AIDS
    matrix converged;       matrix atIterCap;
    matrix resultValid;     matrix critValid;
    matrix historyCaution;  matrix iterFracCaution;
    matrix referenceChecked; matrix dominated;   // C5; missing if not run
    matrix critUser;        matrix critReference; matrix critGap;
};

struct quaidsStabilityMultiStartOut {
    matrix status;          string statusLabel;
    matrix applicable;      matrix startStable;
    matrix nArms;           matrix nConverged;   matrix nValid;
    matrix nClusters;       matrix dominated;
    matrix armConverged;    matrix armValid;     matrix armIterations;  // K x 1
    matrix armCrit;         matrix armCluster;                          // K x 1
    matrix armCoefDist;     matrix armShareDist;                        // K x 1, vs caller
    matrix critUser;        matrix critBest;     matrix critGap;
    matrix bestArm;
    matrix probeRun;        matrix probeCrit;    // Q1; missing if not run
    matrix coefTol;         matrix shareTol;     matrix critTol;
};
```

Only matrix/string fields. Candidate coefficient matrices are **not**
returned (Q7): returning them invites use as estimates without valid
covariance. Arm order is fixed and documented. Exact ties choose the
lowest arm index.

## 6. Workflow gating

PR-202 requires that workflow helpers not present post-estimation output as
routine when stability has not been established. The proposal is additive
(**Q4**):

- Workflow helpers always run the cheap tier for iterated models (it is
  struct-only and costs nothing) and echo `stabilityStatus`,
  `stabilityLabel` and `stabilityEstablished` into `quaidsWorkflowOut`.
  `stabilityEstablished` is 1 only for `NO-CAUTION`. Cheap success alone
  is labelled "not established by multi-start".
- `postValid` keeps its current meaning (converged), so existing callers
  see no behavior change. Printers and `examples/` label post-estimation
  blocks "STABILITY NOT ESTABLISHED" unless a multi-start result with
  `startStable=1` is supplied.
- The alternatives for Q4 are: make `postValid` require stability (a
  deliberate behavior change, documented as such); or add an opt-in
  workflow keyword that runs the multi-start tier.

## 7. Evidence protocol (to be frozen at D2, before held-out results)

### 7.1 Seeds of record

From the `BASE` column of `anderson_sweep_output.txt`, which reproduces
the Milestone 12 sweep exactly. Settings: `_quaidsSyntheticDGP(3000,
seed, q, 1)`, `err=1e-4`, `maxiter=100`, `homogenous=1`, `relax=1`.

- **AIDS converged-but-wrong (38):** 15 18 22 32 41 48 49 61 70 74 75 83 86
  88 89 90 91 97 100 102 103 112 114 118 128 132 133 142 143 145 146 151
  158 160 168 173 176 179.
- **QUAIDS converged-but-wrong (43):** 3 5 8 10 22 23 32 36 44 48 54 58 60
  61 68 69 75 90 91 100 101 108 111 113 114 117 118 122 128 130 132 137
  141 147 150 157 159 162 168 184 190 193 200.
- **Correct (false-alarm denominator):** AIDS 84, QUAIDS 48.
  **Never converged:** AIDS 78, QUAIDS 109.
- **Pinned special cases:** QUAIDS seed 2 (converges correctly only at
  `relax=.75`), QUAIDS seed 43 (the former G0121 crash, now
  `converged=0`/`symValid=0`), and the E2 QUAIDS no-result seeds 43, 112,
  125, 134, 151, 160, 167, 182, 187 and 190 (hard cases for any probe).

**Split** (E2 precedent): seeds 1-30 are development and calibration (D1).
They contain wrong cases AIDS 15, 18, 22 and QUAIDS 3, 5, 8, 10, 22, 23.
Seeds 31-200 are held out for confirmation (D5): 35 AIDS and 37 QUAIDS wrong
cases. No held-out result is inspected before the D2 freeze.

**Integrity first (A1):** current `master` must reproduce every `BASE`
bucket and iteration count for all 400 fits before anything else runs. Any
difference stops the study for diagnosis; labels are not silently
re-derived.

### 7.2 D1 questions (dev seeds only)

1. Per-signal detection and false-alarm rates: C1-C5, fixed-point restart
   clustering, restart dominance, and criterion-probe dominance.
2. The distribution of `critGap` at correctly converged fits, which sets
   `critTol`.
3. Whether fixed-point restarts alone flag the wrong cases where every
   restart agrees (the benchmark's distinct=1 pattern), or whether
   dominance from a stronger candidate source is required.
4. Cost per seed for each configuration.

### 7.3 Labels

Primary label: the sweep's own bucket, `max|bS - truth| > 1.0`, all rows
including u. This is what "previously documented wrong-fixed-point cases"
refers to. Secondary, reported for every seed: E0's projection-free
structural error excluding u. The 30-seed pilot found that some `bS`
failures are right-basin answers that fail only on the u row. Seeds where
the two labels disagree are reported separately and never silently
dropped (**Q3**).

### 7.4 Gates (proposed, owner sets at D2: Q2, Q9)

| Gate | Proposal |
|---|---|
| G1 detection | Every held-out documented wrong case gets `startStable=0` (multi-start tier). This is the literal production criterion "no known undetected wrong-solution cases". The cheap-tier rate is reported but not gated. |
| G2 false alarm | Among held-out correctly converged fits, the `startStable=0` rate is at most a predeclared ceiling (owner-set; report the CP upper bound). |
| G3 non-convergence | 100% of never-converged fits report `NOT-CONVERGED` (by construction; a regression check). |
| G4 determinism | Two runs are bit-identical, and the caller's RNG state is unchanged. |
| G5 compatibility | `quaidsFit()` output is byte-identical before and after (the file is untouched), and the full suite passes. |
| G6 real data | Blanciforti86, descriptive and truth-free: status and cost recorded, not gated. |

If G1 fails, the honest outcome is recorded as a result: PR-202 then cannot
support a production claim, and iterated AIDS/QUAIDS stay Experimental. The
gate is not loosened after the fact.

### 7.5 Sweep artifact

Per PR-202's work item, D5 re-runs the 200-seed sweep (with the new
status columns) and commits its report, plus a manifest with source
commit, GAUSS version and SHA-256, as a versioned release artifact
(`dev/experiments/pr202_stability_d5/`). The release gate's
captured-not-gated sweep step gains the stability summary.

## 8. Tests (D3)

- **Non-convergence:** a dev seed with `converged=0` gives `NOT-CONVERGED`
  in both tiers.
- **Unique stable:** `seed=204` (the existing synthetic-validation
  fixture), if D1 confirms it is correct and single-cluster, gives
  `startStable=1`.
- **Multiple distinct converged solutions:** a dev seed where D1 observes
  two or more clusters gives `MULTIPLE-SOLUTIONS` or `DOMINATED`.
- **Dominated:** a dev wrong seed (for example AIDS 15 or 18) gives
  `DOMINATED`.
- Pure classifier tests cover every precedence branch, inclusive and strict
  tolerance edges, ties to the lowest arm, and invalid/NaN candidates never
  reaching summary operations.
- LA-AIDS gives `NOT-ITERATED` without error. RNG isolation is tested.
- Guard scripts in `tests/guard_error_cases/` for non-conformable data and
  an invalid `aCtl` (and for each Q5 rejection, if rejection is chosen).
- Installed-package test: both procedures through `library quaids;`.

## 9. Staging

| Stage | Content | Gate to advance |
|---|---|---|
| **D0** | This design; owner answers the blocking questions | Owner approval |
| **D1** | Private study under `dev/experiments/pr202_stability_d1/`, dev seeds 1-30 only; A1 integrity check first; no `src/` change | `RESULTS.md` answers §7.2 |
| **D2** | `dev/PR202_STABILITY_D2_PROTOCOL.md`: frozen API semantics, starts, tolerances, labels, gates; freeze manifest with hashes | Owner approval of the freeze |
| **D3** | `src/quaidsstability.src`, structs, `package.json` src array, tests and guards per §8. `quaidsFit()` untouched | Full source suite green |
| **D4** | Workflow integration (Q4), docs (command reference, USAGE_GUIDE, FEATURE_SUPPORT_MATRIX "what each flag proves", README tier note), `docs/public-api.json`, version **0.6.0**, CHANGELOG, CITATION, installed-API test | Manifest/API/docs checks and release verification pass |
| **D5** | Held-out confirmation on seeds 31-200 under the frozen protocol; sweep artifact (§7.5); full release gate; **independent review on record** (no overclaim, protocol followed, no regression) before any production-readiness claim | All D2 gates and the review |

## 10. Acceptance criteria (PR-202 as a whole)

1. The multi-start tier flags every documented held-out wrong-fixed-point
   case (G1), or the failure is published as a result and the tier claim
   stays Experimental.
2. The false-alarm rate is within the predeclared ceiling (G2).
3. Tests cover non-convergence, a unique stable solution and multiple
   distinct converged solutions (§8).
4. The documentation states exactly what `converged`, `startStable` and
   each status code prove and do not prove. No text implies uniqueness,
   correctness or validity outside the evidence envelope.
5. Workflow helpers do not present post-estimation output as routine
   without established stability (Q4 resolution).
6. The 200-seed sweep is re-run and preserved as a versioned artifact.
7. `quaidsFit()` output and defaults are unchanged, and no new hard
   dependency is added.
8. An independent review is recorded in-repo before release. This closes
   the gap 0.5.0's D5 left open until after the release.

## 11. Risks

- **Agreement on a wrong answer.** Restarts of the same map can all fall
  into one wrong basin (the benchmark's distinct=1 pattern). Mitigation:
  dominance from a stronger candidate source (Q1). Residual risk is
  measured, not assumed.
- **Criterion gap at correct answers.** Fixed points are not exact
  optima, so `critTol` set too tight gives false alarms and set too loose
  misses wrong cases. Mitigation: D1 calibration on dev seeds only.
- **Label noise.** u-row-only failures in the "wrong" bucket (§7.3).
- **Cost.** QUAIDS arms each run up to `maxiter`, and a probe is
  materially slower. The multi-start tier stays opt-in, and the example
  smoke tests run only the cheap tier.
- **Single DGP family.** A pass establishes detection on this family only.
  The separate production criterion (multiple DGPs and applied data) is
  not satisfied by PR-202 alone.
- **Engine errors.** `trap` does not catch every failure (CLAUDE.md). Known
  triggers (non-PD blocks, degenerate inversions) are pre-checked, and
  status 3 covers returned invalid values, not arbitrary aborts.
- **Promoting prototype code.** If Q1 includes the probe, a private copy of
  the direct-LM solver ships inside `src/`. This needs the T1-style
  exact-equivalence test against the frozen prototype and the same
  "reference criterion only, never an estimate" boundary.
- **Overclaim through workflow wording.** Mitigated by §2.3 text being
  normative for every doc page, and by the independent review.

## 12. Owner questions

### 12.0 Owner decisions (recorded 2026-12-18, D1 approval)

The owner approved D1 and answered the questions below. These answers
are binding for D1 onward; the numeric tolerances are still set at the
D2 freeze.

| Q | Decision |
|---|---|
| Q1 | Measure **both** candidate generators in D1: (a) fixed-point restarts only, and (b) restarts plus a private direct-LM criterion probe used as a **reference criterion only**, never returned as an estimate. The final choice is made at D2. |
| Q2 | G1 = **zero** undetected documented wrong cases. A failure is published as a result (§7.4), not tuned away. |
| Q3 | Primary label = the sweep bucket, `max|bS - truth| > 1.0` **including the u row**. E0's structural error (excluding u) is reported per seed; seeds where the labels disagree are reported separately. |
| Q4 | Workflow integration: **additive fields and labels only, no behavior change** (`postValid` keeps its meaning). |
| Q5 | Unvalidated configurations (`homogenous=0`, weights, user `b0`) **run** and are flagged `outsideEvidence=1`; they are not rejected. |
| Q6 | Cheap-tier inputs (struct-only vs data-taking C5): **decided from D1 evidence** at D2. |
| Q7 | Naming is non-blocking. |
| Q8 | The D5 independent review is done by a **separate agent session with no authoring role**. |
| Q9 | G2 false-alarm ceiling = **10%** of correctly converged fits; the Clopper-Pearson upper bound is reported alongside. |

D1 scope note: A1 (§7.1) was run on the 60 dev-seed fits only, because
the owner's D1 instruction excludes held-out seeds. The 340 held-out
A1 fits are to run at the start of D5, before any held-out diagnostic
output exists. D1 results: `dev/experiments/pr202_stability_d1/RESULTS.md`.

### 12.0a Owner decisions from D1 (recorded 2026-12-18, D2 approval)

After `dev/experiments/pr202_stability_d1/RESULTS.md`, the owner approved
D2 and decided the following. Where these differ from §4, §7.3, §7.4 or
§12.0, these take precedence. The frozen detail is in
`dev/PR202_STABILITY_D2_PROTOCOL.md`.

| # | Decision |
|---|---|
| 1 | **G1 label.** G1 detection is gated on E0's projection-free structural error **excluding the u row** (`pfErr > 1`), not on the sweep `bS` bucket. u-row-only wrong cases (`bsErr > 1`, `pfErr <= 1`; dev AIDS 22 and QUAIDS 22) are reported separately as a documented known limitation, never silently dropped, and the `bS`-bucket result is reported alongside. G1 = **zero** undetected structurally wrong held-out cases; a failure is published as a result. This revises the Q3 answer for gating purposes only. |
| 2 | **G2.** False-alarm ceiling stays **10%** of correctly converged fits, with the Clopper-Pearson upper bound reported (Q9 unchanged). |
| 3 | **Candidate generator (Q1).** The direct-LM **criterion probe is required** in the multi-start tier, as a reference criterion only, never returned as an estimate. Fixed-point restarts are kept for clustering (`MULTIPLE-SOLUTIONS`) and arm-failure caution. |
| 4 | **QUAIDS probe** uses **L16 only**, no C16 continuation. |
| 5 | **Cheap tier (Q6)** is **struct-only**: C5 dropped (never fired on dev) and C3a dropped as noise. |
| 6 | **D2 freeze (2026-12-18).** The owner approved `dev/PR202_STABILITY_D2_PROTOCOL.md` v1 and its §13 items A1-A7 exactly as drafted (critTol = 0.12; H2 = 6001-6200 binding; `PROBE-FAILED` gives `startStable = 0`; G2 denominator = clean-correct; C3b/C4 QUAIDS-only; G2 per model over H1 ∪ H2; sample-average share proxy). Freeze manifest: `dev/experiments/pr202_stability_d2/FREEZE_MANIFEST.json`. |

**Blocking D1**

- **Q1. Candidate generator for dominance.** (a) Fixed-point restarts only,
  with no prototype code shipped; or (b) restarts plus a private
  direct-LM criterion probe (reference criterion only, never returned as
  an estimate). *Recommendation:* approve D1 to measure both on dev seeds.
  The final choice is made at D2. Evidence so far suggests (a) alone will
  miss cases.

**Blocking D2 (protocol freeze)**

- **Q2. G1 strictness.** Zero undetected documented wrong cases (the literal
  production criterion), or a rate bound such as a CP lower limit?
  *Recommendation:* zero, with failure published as a result.
- **Q3. Primary label.** The sweep bucket (includes the u row), or E0's
  structural error excluding u? *Recommendation:* the sweep bucket as
  primary, with E0 reported per seed.
- **Q9. False-alarm ceiling** for G2 (for example 10% or 20% of
  correctly converged fits).

**Blocking D3 (implementation)**

- **Q5. Unvalidated configurations** (`homogenous=0`, weights, user `b0`):
  run them with an `outsideEvidence=1` flag, or reject them with a guard?
  *Recommendation:* run them and flag them.
- **Q6. Cheap-tier inputs.** Struct-only, or a data-taking variant with
  the Stone reference-dominance check C5? *Recommendation:* decide from D1.

**Blocking D4 (public integration)**

- **Q4. Workflow gating.** Additive fields and printed labels (recommended,
  no behavior change); `postValid` requires stability (behavior change);
  or an opt-in workflow keyword that runs the multi-start tier.

**Non-blocking**

- **Q7.** Procedure and struct names; no printers and no candidate
  coefficients in 0.6.0.
- **Q8.** Who performs the D5 independent review (a separate agent session
  with no authoring role, or a human reviewer).
