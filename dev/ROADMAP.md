# Strategic Roadmap: GAUSS QUAIDS Library

Status: **adopted as the working plan** (owner, 2026-12-25); owner
decisions of 2026-12-23 and 2026-12-25 recorded in section 4.1; status
refreshed 2026-12-31. Baseline: QUAIDS 0.7.0, tag `v0.7.0` (on commit
`9ab6b83`, the merge of PR #47), released 2026-12-31 (O12). This document plans work; it
makes no claim about shipped behaviour. Shipped behaviour is in `README.md`
and `docs/FEATURE_SUPPORT_MATRIX.md`; current work state is in
`PROJECT_STATUS.md`; the engineering history is in
`dev/GOLD_STANDARD_TODO.md`.

Inputs:
- [Modelling expansions research report](research/MODELLING_EXPANSIONS_RESEARCH.md)
  (2026-12-23), which ranks candidate expansions C1-C12.
- [AIDS direct-LM design](AIDS_DIRECT_LM_DESIGN.md), sections 12 and 14.
- [TVP diagnostic public API design](TVP_DIAGNOSTIC_PUBLIC_API_DESIGN.md),
  section 1 (diagnostics excluded from 0.5.0).
- [TVP promotion roadmap](TVP_PROMOTION_ROADMAP.md) and
  [PR-202 D5 results](experiments/pr202_stability_d5/RESULTS.md).

Related plans this document supersedes for sequencing only (their content
and history stay authoritative): the "Post-20 Development Roadmap" in
`dev/GOLD_STANDARD_TODO.md` and `dev/PUBLIC_RELEASE_ROADMAP.md` (mostly
complete).

## 1. Goal and support tiers

**Goal.** A demand-system library whose default estimator can be trusted
without a caveat on every fit: each shipped model has a stated tier, the
tier is backed by prespecified evidence, and QUAIDS has at least one
independent external reference. Breadth (new model families,
demographics, censoring) comes after the default estimator is reliable.

### 1.1 Tier definitions

| Tier | Meaning | Evidence required to enter it |
| --- | --- | --- |
| **Experimental** | Usable with documented caveats; users must check convergence and diagnostics on every fit. No reliability or coverage claim. | Synthetic recovery test plus a documented failure profile. |
| **Supported (scoped)** | Reliable inside a stated scope (configurations, data shapes, checks the caller must make). Outside it the feature is Experimental. | A frozen protocol with pass/fail gates on held-out data for that scope, an independent review, and an owner-approved release gate. |
| **Stable** | Production-ready (definition below) for the model's general documented use. | Everything for Supported, across several DGPs and at least one real dataset, plus a cross-implementation check. |

**Production-ready** means all of the following hold for the model's
default configuration:
1. **Point estimates.** On every DGP in the evidence catalogue (workstream
   E), the default estimator returns a correct answer (within the
   prespecified structural tolerance) on at least a prespecified share of
   held-out seeds, returns an explicit no-result rather than a wrong answer
   otherwise, and its wrong-answer rate is below a prespecified ceiling.
2. **Inference.** Reported standard errors have empirical coverage within a
   prespecified band of nominal on held-out seeds (including the
   generated-regressor `u` from the control function).
3. **Cross-implementation.** Matches at least one independent reference on
   real data within a documented tolerance: R `micEconAids` or other open
   software, or a published table. There is no Stata licence (O5), so for
   QUAIDS this means a published table plus an independently written
   open-source replica (see "Validation without Stata" in workstream D).
4. **Trust signal.** Either the estimator itself makes failure visible
   (no-result instead of wrong), or a diagnostic with a passed held-out
   false-alarm and detection gate exists.
5. **Release hygiene.** Covered by the release gate, the installed-API
   test, command-reference pages and an example.

### 1.2 Current tier per model (0.7.0)

Unchanged from 0.6.0: neither 0.6.1 nor 0.7.0 changed a model tier. 0.7.0
(release date 2026-12-30, not yet published) adds the
exogenous-expenditure mode as Experimental and the scenario engine, whose
results inherit the fitted model's tier. The A2 covariance PASS
(workstream A) and the D-C2.4 size/power pass (workstream D) are dev-only
evidence and move no tier.

| Model | Current tier | Main gap to production-ready |
| --- | --- | --- |
| LA-AIDS (Stone index, `aCtl.maxiter = 1`) | **Stable** | Linear-approximation bias is inherent and documented; no convergence failure mode. Only gap: evidence on more than one real dataset (E). |
| Iterated AIDS (translog index) | **Experimental** | 58% combined failure in the 200-seed sweep (criterion 1); no shipped covariance for a better estimator yet (2; A2 is dev-only evidence for the private direct-LM MVP); PR-202 diagnostic passed G2 for AIDS but does not detect `u`-row-only wrong fits (4). Cross-implementation exists (R `micEconAids`, Blanciforti86). |
| QUAIDS (shipped default) | **Experimental** (highest risk) | 76% combined failure (1); 10 no-result seeds under direct LM (1); no coverage evidence (2); no cross-implementation reference at all (3); PR-202 failed G2 for QUAIDS (4). |
| TVP-AIDS (`quaidsTVPFit`, `sslib`) | **Supported (scoped)** | Scoped to diagonal fixed `H`, finite caps, `mleRetcode == 0`. No standard errors, no IV treatment of expenditure, no speed claim, boundary/flat-ridge geometry in `Q`. |

Target by the end of the sequence in section 3: iterated AIDS reaches
Supported (scoped) through the full-information estimator (D-C1) in an
opt-in mode; QUAIDS gets its first external reference (a published table
plus an independent open-source replica, since there is no Stata licence)
and a decision on whether it can follow.

## 2. Workstreams

### 2.0 How every workstream runs

- **One stage = one tracked item = one worker** in its own workspace and
  branch. A stage ends with a PR; nothing merges without **owner
  approval**. Workers never merge their own PRs.
- **Gate between stages**, in this order:
  1. **Frozen protocol** for any stage that makes an evidence claim:
     hypotheses, seeds (fresh, never reused across a confirmatory claim),
     thresholds and stop rules fixed and hashed (freeze manifest) before
     any confirmatory run. Exploratory stages say so and claim nothing.
  2. **Independent review** by a separate agent that did not author the
     stage (reviews the protocol before the run and the results after);
     findings and author responses are committed next to the results.
  3. **Owner approval** to start the next stage.
- A failed gate is published as is (the PR-202 precedent). A revised
  protocol is a new protocol with new seeds, not an edit.
- Long GAUSS studies run one at a time on this machine (memory: the TVP
  Phase C driver was killed once for low memory) and never touch the
  shared installed packages except through the release scripts.
- Effort: **S** = 1-2 stages, **M** = 3-5 stages, **L** = 6+ stages
  including at least one frozen confirmatory study.

### A. Convergence correctness (direct LM)

**Goal.** Turn the private direct Levenberg-Marquardt estimator into
evidence sufficient to productize it as D-C1: a validated covariance, a
measured comparison with shipped `quaidsFit()`, and an account of the 10
QUAIDS no-result seeds.

**Status.** Private, in `dev/prototypes/aids_direct_lm/` (on master via
#8). E2 confirmation passed (AIDS L16 170/170; QUAIDS L16+C16 160/170 with
10 no-result seeds: 43, 112, 125, 134, 151, 160, 167, 182, 187, 190).
Symmetry study verdict PROCEED. Private symmetric point-estimate MVP
`_quaidsSymMvpFit()` approved and built 2026-12-18; its covariance is the
A2 subject below (dev-only). Owner
decisions D1-D6 in `AIDS_DIRECT_LM_DESIGN.md` section 12 fix the order:
covariance (D4), then comparison (D6), then QUAIDS no-result seeds (D5).
A0 done (PR #18). A1 **frozen** (2026-12-23, owner approval, PR #31):
[covariance protocol](AIDS_DIRECT_LM_COVARIANCE_PROTOCOL.md) v2.3; freeze
manifest `experiments/a1_covariance/FREEZE_MANIFEST.json` (24 files, digest
`095789d5853d68c2f64b87a74c46317102dbbe0cf2ae0a79b3918c201c30b61b`). Owner
accepted Q1-Q10 on 2026-12-23 (including the 72 h run cap). P1 done (#21,
`55dd33e`); P2 done (two-step sandwich code, PR #30); P3 done (harness and
analysis, PR #29). **A2 done, verdict PASS** (PR #36,
[`experiments/a2_covariance/RESULTS.md`](experiments/a2_covariance/RESULTS.md)):
all eight binding designs pass C1-C3 in both target families, and the
independent review found no blocking finding. The claim is only the
protocol section 2.1 wording for the private `_quaidsSymMvpFit`
(iterated AIDS, symmetric, unweighted); it is dev-only and changes no
shipped behaviour or tier. **A3 done** (exploratory, no claim;
[`experiments/a3_comparison/RESULTS.md`](experiments/a3_comparison/RESULTS.md),
independent review and responses in `REVIEW_A3.md`): on 20 E1 designs
both estimators returned results everywhere; the MVP and shipped
`quaidsFit()` are different estimators in both the homogeneity-only and
the symmetric model, with differences of about 1e-5 and 1e-3 to 1e-2.
Next: A4, then A5.

| Stage | Content | Gate to next |
| --- | --- | --- |
| A0 | Re-issue the symmetry freeze manifest accepting the additions-only changes to `src/quaids.sdf` and `tests/quaidsfixtures.src` (decision O1, 2026-12-23); record it in design section 14. Not part of the roadmap PR. | Independent check that the diffs are additions only and the frozen procedure is unchanged; owner approval. |
| A1 | Covariance protocol (D4): sandwich primary with the two-step (generated `u`) correction, full-procedure bootstrap as the check; coverage targets, DGPs from E1, fresh seed blocks. | Frozen protocol, independent review, owner approval. |
| A2 | Run the covariance study (dev, then confirmatory). | Results plus independent review; owner approval. |
| A3 | Descriptive comparison of the MVP with shipped `quaidsFit()` (D6). Point estimates only, no claim. **Done** (exploratory): [RESULTS](experiments/a3_comparison/RESULTS.md). | Review (done, `REVIEW_A3.md`); owner approval. |
| A4 | QUAIDS no-result seeds (D5): separate exploratory protocol on the 10 seeds (start design, continuation, scaling, identification). | Review; owner decision whether QUAIDS can enter D-C1 or stays AIDS-only. |
| A5 | Go/no-go memo for D-C1 productization: scope (AIDS only or AIDS + QUAIDS), covariance method, default status (O7). | Owner approval opens D-C1. |

**Dependencies.** A1 needs E1 (DGP catalogue) for more than one DGP. A3
can run in parallel with A1-A2 (different question, no shared seeds). A4
is ordered last by D5 but is independent of A1-A3 technically; running it
earlier needs an owner change to D5.
**Effort.** L.

### B. Diagnostics after PR-202

**Goal.** Decide what, if anything, follows the closed PR-202 work and the
TVP diagnostics, without reopening published results.

**Status.** PR-202 **closed as is** (owner, 2026-12-23): QUAIDS G2 failed
(13/95 = 13.7%), AIDS passed (2/159), `u`-row-only wrong fits never
detected (0/57), no protocol revision planned. Seeds 6201-6400 untouched.
TVP diagnostics shipped in 0.5.0 with a deliberately narrow scope; the
exclusions in `TVP_DIAGNOSTIC_PUBLIC_API_DESIGN.md` section 1 (custom start
grids, Hessian/rank/profile diagnostics, score thresholds, fixed-point
residuals, automatic retry, parallel fitting) are deferred until after the
new estimator (D-C1) exists; whether to take any up stays open (O4).

Recommendation: **no new standalone diagnostic work now.** The cheapest
route to a QUAIDS trust signal is a better estimator (A then D-C1), whose
no-result-instead-of-wrong behaviour may make a separate detector
unnecessary. Options, if the owner wants them:

| Stage | Content | Gate |
| --- | --- | --- |
| B1 | Exploratory: is any truth-free signal able to see `u`-row-only wrong fits (for example a first-stage or control-function consistency check)? Dev seeds only. | Review; owner decides whether a confirmatory protocol follows. |
| B2 | A new PR-202-style protocol for the D-C1 estimator's own stability flag, using fresh seeds (6201-6400 or later). | Frozen protocol, review, owner approval. |
| B3 | Any excluded TVP diagnostic, one per item, each with its own design and protocol. | Per O4. |

**Dependencies.** B2 needs D-C1 to exist. B3 depends on C (TVP) decisions.
**Effort.** S-M per option; zero if parked.

### C. TVP-AIDS

**Goal.** Close the documented gaps of a Supported (scoped) feature:
speed, `Q` inference at the boundary, expenditure endogeneity and
uncertainty.

**Status.** Supported (scoped) since 0.4.0; diagnostics since 0.5.0.
Phase C convergence correctness: 120/120 CONV-GLOBAL. Phase S0 speed:
analytic gradient correct but not faster (no speed claim). **T0 done**
(PR #19): the boundary-aware `Q` inference branch
`ec78/tvp-boundary-inference-b0` (B0-B3; B2 failed calibration, B3 v3.1
`NOMINAL` on its frozen designs only) is merged as dev-only evidence with
no public claim (O2). **T1 done** (PR #28):
[TVP speed design](TVP_SPEED_DESIGN.md) chose CMLMT BFGS (quaids-only, no
repin); [protocol](TVP_SPEED_PROTOCOL.md) frozen v0.2 on 2026-12-24.
**T2 done** (PR #35, follow-up #38), published as is
([`experiments/tvp_speed_t2/RESULTS.md`](experiments/tvp_speed_t2/RESULTS.md)):
**BFGS does not ship.** `n1 = 2` GAIN BELOW THRESHOLD (geometric mean of
`r` 1.6434, but 4 cells below 1.00); `n1 = 3` NOT EQUIVALENT (E2 gate
stop); `n1 = 4` INCOMPLETE. The library is unchanged and there is no TVP
speed claim. **Speed-up parked** (owner decision O9, 2026-12-25): any
retry would be a new design and a new protocol with fresh seeds, and none
is planned. T3 and T4 not started.

| Stage | Content | Gate |
| --- | --- | --- |
| T0 | Merge `ec78/tvp-boundary-inference-b0` into `master` as dev-only evidence (O2): rebase or merge onto current `master`, confirm no `src/`, public API or docs claim changes, state "dev-only, no public inference claim" in its README and `PROJECT_STATUS.md`. Not part of the roadmap PR. | Independent review of the merge diff; owner approval. |
| T1 | Speed design (O3): choose one candidate (`ind`-aware sslib objective upstream, smoother-based `Q` score, or a CMLMT algorithm change) with a short feasibility probe; then a frozen speed protocol with a prespecified material-gain threshold and the Phase C endpoint-equivalence gates. | Frozen protocol, independent review, owner approval. |
| T2 | Run the speed study; ship only with the prespecified gain and unchanged endpoints. An upstream sslib change goes through a deliberate repin (F2) and the TVP gate. **Done: BFGS does not ship; parked (O9).** | Review; owner approval. |
| T3 | Control-function IV in the measurement equation (research C5 part 1). | Protocol, review, owner approval. |
| T4 | Uncertainty: smoothed-state variances for time-varying elasticities. `Q` standard errors stay out of scope: the T0 evidence is dev-only and supports no public claim; any public `Q` inference needs its own new design and protocol. | Protocol, review, owner approval; public API bump. |

**Dependencies.** T3 reuses `quaidsiv.src` and benefits from D-C2's
exogenous/IV tests. A future speed design, if the owner ever reopens O9,
would need its own protocol and fresh seeds, and an upstream variant
would need coordination with the `gauss-state-space` session and a new
sslib pin (F).
**Effort.** T0-T2 spent (T0 S, speed M, no material gain); speed zero
while parked; T3-T4 M.

### D. Modelling expansions

**Goal.** Add the expansions applied users compare against (Stata
`quaids`/`demandsys`, R `micEconAids`), starting with the estimator.
Source and full rationale: the
[research report](research/MODELLING_EXPANSIONS_RESEARCH.md).

**Status.** Research report complete (2026-12-23); owner decisions O5
(no Stata) and O6 (exogenous mode) taken.
- **D-C2.** D-C2.1 design done (PR #17,
  [exogenous-expenditure mode design](EXOGENOUS_EXPENDITURE_MODE_DESIGN.md)).
  D-C2.2 protocol frozen
  ([size/power protocol](DC2_ENDOGENEITY_SIZE_POWER_PROTOCOL.md), PR #26;
  additions-only freeze-manifest re-issue PR #32, blob-pin fix PR #33).
  D-C2.3 implementation merged (PR #22; public API in 0.7.0). **D-C2.4 done, all three models pass** (PR #34,
  follow-up #37,
  [`experiments/dc2_size_power_d4/RESULTS.md`](experiments/dc2_size_power_d4/RESULTS.md)):
  all 36 gated (cell, variant) pairs pass the overlap rule, 26 clean; the
  10 pass-not-clean pairs (cells 101, 113, 114, 125, 129, each for V1 and
  V2) are compatible with a size somewhat above 7%. T = 100 (ungated, outside
  the claim envelope) over-rejects (8.0-8.95%). Only the protocol section
  2.2 template sentence may be claimed. **D-C2.5** public integration
  merged (PR #41, 2026-12-26): docs, `docs/public-api.json`, command-reference
  pages, example 15 and installed-API gate blocks, all Experimental; no
  `src/` change; the 0.7.0 version bump and release scripts are one
  separate release step after D-C4.5 and D-C2.5 merge (owner decision
  O12). Deferred: the `pubtable` adapter (left for after 0.7.0, O11), the
  per-feature test extensions (a follow-up stage before the 0.7.0 release,
  O13) and the robust endogeneity Wald (pending follow-up).
  **Stage O13** (per-feature test extensions) merged (PR #42): seven
  new `tests/quaids_exog_*_test.e` files for workflow, survey, robust,
  bootstrap, replicate, schema and print format, wired into
  `tests/run_source_tests.ps1`. No `src/` change and no test
  contradicted the public docs. The only docs change is a wording fix on
  `_exogInner` with `instr = 0` (review N4). The O13 pre-release item is
  cleared. **Release step O12 done (2026-12-28):** version 0.7.0 on the
  local branch `ec78/release-0.7.0`; merged as PR #47 and released
  2026-12-31 (O12).
- **D-C4.** D-C4.1 design done (PR #20,
  [scenario engine design](SCENARIO_ENGINE_DESIGN.md)). D-C4.3
  implementation merged (PR #24, `src/quaidsscenario.src`, installed by
  `package.json` but not yet public API). Check R1 (independent Python
  reference) was opened as PR #25 and closed unmerged as superseded: its
  files were replayed into PR #24 and merged there
  (`tests/fixtures/scenario/scenario_reference.py` and outputs), so R1 is
  done and does not block the next stage. D-C4.5 (public slice for 0.7.0:
  household CV/EV, scenarios, incidence with `seParam`/`seDesign` including
  strata/FPC, workflow entry point) merged as PR #40. Compare, replication and
  the `pubtable` adapter stay out of 0.7.0 (Q1 option (a) for compare and
  replication; the adapter is left for after 0.7.0, owner decision O11).
  D-C4.4 (validation run) is deferred to before the 0.7.0 release step and
  is not a prerequisite for merging D-C4.5 (O10); no release is cut until
  D-C4.4 is done and approved. **2026-12-27:** the D-C4.4 run is done and in
  review: the suite passed 21 of 21 (6 test files, 15 guards); K5 passed
  (threshold 4 seParam); R1 and R2 reran identical to the committed
  references; timing on `H = 10,000` is descriptive only, with no threshold
  and no claim
  ([`experiments/dc4_4_validation/README.md`](experiments/dc4_4_validation/README.md)).
  Independently reviewed (`REVIEW_PR43.md`) and merged as PR #43; the O10
  pre-release item is cleared.

Effort per item is in the ranking table; each item's stages and gates
follow the template below.

**Ranking.** `Cn` are the research report's candidate numbers; outside this section they are written `D-Cn` so they do not clash with the TVP stages `T0-T4`. The order follows the report's section 6 except that C4 (scenario engine) is listed above C3, because it has no dependency on C1 and can ship in 0.7.0.

| Rank | Item | Effort / risk | Why here | Depends on |
| --- | --- | --- | --- | --- |
| 1 | **C2** Exogenous-expenditure mode, expenditure-endogeneity test, weak-IV reporting | S / L | Quick; needed for like-for-like C1 validation against R `micEconAids` and published tables; standard applied test. Decided (O6): offered alongside the mandatory-IV default, with a printed warning and the endogeneity test reported by default. Public API change (version bump). | none |
| 2 | **C1** Full-information NLSUR/ML (productize direct LM) | L / M | **Critical path.** Productizes workstream A; fixes the reliability problem; gives QUAIDS its first external reference, though a weaker one without Stata (see "Validation without Stata"). Opt-in first; default only per O7. | A5, C2, E |
| 3 | **C4** Distributional scenario engine (household CV/EV, aggregation, incidence) | S-M / L | Highest applied payoff per effort; reuses exact welfare and survey code; parallel with C1. Bundle strata/FPC here. | none (better after C3) |
| 4 | **C3** Demographic scaling and equivalence scales (Ray/Poi) | M / L-M | Stata parity on the main household-survey feature; natural inside C1's objective. | C1 |
| 5 | **C6-A** Correct Shonkwiler-Yen inference, adding-up variant, `glm()` crash pre-check | M / M | Hardens a shipped Experimental feature. | C1 helps |
| 6 | **C5** TVP IV and uncertainty | M / M | Run as workstream C stages T3-T4. | none |
| 7 | **C7** EASI (approximate first, exact after C1) | L / M | Modern standard; clean public replication target (openICPSR 113307). Approximate EASI could move earlier if differentiation outweighs reliability. | C1 for exact |
| 8 | **C8** Differential family (Rotterdam, CBS, NBR, Barten) | M / L | Low risk, self-contained, good contributor task. | none |
| 9 | **C9** Separability / multi-stage budgeting tests | M / M | Missing standard theory test; bootstrap critical values. | C1 for LR |
| 10 | **C11** System structural-break tests | M / M | Bridges trend screen and TVP. | C1 helps |
| 11 | **C10** Bayesian estimation with regularity constraints | L / M-H | Solves boundary curvature SE; costly; re-check GAUSS 27 first (O8). | C1, C7 |
| 12 | **C12** Panel systems; **C6-B** ML censored system | L / M-H | Only with a concrete user dataset. | C1 |

**Stages per item** follow one template: D-x.1 design (API, validation
plan, two independent checks per CLAUDE.md); D-x.2 frozen validation
protocol where a reliability or coverage claim is made; D-x.3
implementation as a new sibling `.src` (never editing `quaidsFit()`
unless unavoidable); D-x.4 validation run and review; D-x.5 public
integration (docs, `docs/public-api.json`, command-reference page,
example, `pubtable` adapter, version bump). Gate between each as in 2.0.

**Validation without Stata** (decision O5, 2026-12-23: no Stata
licence). Reference numbers must come from published tables, R
`micEconAids`, or other open software (R `systemfit`, Python `linearmodels`/
`statsmodels`/`scipy`). Consequences per item:
- **C1, AIDS:** unaffected. `micEconAids` (ILLE, and SUR/3SLS once C2
  allows exogenous expenditure) on Blanciforti86 stays the external check.
- **C1, QUAIDS: validation weakens.** No maintained open QUAIDS
  implementation was found. The external check becomes (a) published
  QUAIDS output in Poi (2002), Stata Journal 2(4), and Poi (2008), 8(4),
  reproduced on the same data (`food.dta`, committed in E2), and (b) an
  independently written open-source replica (Python `scipy` NLSUR,
  written by a separate agent from the paper's equations, not from this
  code). (b) is a second implementation, not third-party software, so the
  QUAIDS claim must say "agrees with a published table and an independent
  replica", never "matches Stata". If (a) is unobtainable, QUAIDS can
  reach at most Supported (scoped) on synthetic and replica evidence.
- **C3 demographic scaling: weakens** the same way; use [R] `demandsys`'s
  published demographic-scaling output on `food_consumption.dta` (E2), plus the `rho = 0`
  exact-reduction check and an independent replica.
- **C6 censoring:** `quaidsce` is unavailable; use published two-step
  applications with data plus a synthetic latent DGP.
- **C7 EASI:** unaffected in substance: Lewbel-Pendakur (2009) code and
  data on openICPSR 113307 and the JAE 2021 replication give published
  numbers; Araar's Stata `easi` is dropped as a check.
- **C8 differential family:** unaffected (`systemfit`/`linearmodels` SUR).

**Excluded because GAUSS 26 or an installed package already provides it**
(call it, don't rebuild it): optimizers (`minimize`, `sqpSolveMT`,
`optmt`, `cmlmt`), numerical derivatives (`gradmt`, `hessmt`), probit
(`glm`), random draws (`rndMVn`, `truncnorm`, `wishartinv`), state space
(`sslib`), single-equation break dating (`tsmt` `sbreak`, `chow`,
`cusum`), single-equation IV-GMM first-stage statistics (`gmmFitIV`),
quantile and nonparametric Engel curves (`quantileFit`, `kerneldensity`,
`loess`; an example at most), panel data management (`pdBalance` etc.),
unit-root pre-tests (`tspdlib`). No GAUSS 27 release information was found
publicly as of 2026-12-23 (O8). Also not ranked: generalized AIDS/QUAIDS
and the other `demandsys` forms (cheap extra objectives once C1 exists),
unit values (specialized, high risk).

### E. Production evidence

**Goal.** Supply the evidence production-ready needs: more than one DGP,
small samples, real data, and cross-implementation references.

**Status.** Nearly all estimator evidence uses one synthetic DGP (N = 5,
T = 3000); the E1 catalogue (`dev/DGP_CATALOGUE.md`, 24 designs,
generators in `tests/quaidsdgp.src`) is merged (PR #21) and used by A1-A2
and D-C2.4. E2 done pending merge (branch `ec78/e2-data-sourcing`; owner
decisions in [`SOURCING.md`](experiments/e2_data_sourcing/SOURCING.md)
section 7: `food.dta` committed with attribution in
`tests/fixtures/published/poi_food/`, QUAIDS reference Poi 2002/2008,
ENIGH as the real-data holdout, EASI data deferred to C7,
`food_consumption.dta` noted for C3). E3 partly done: the reference numbers are
ready for review (branch `ec78/e3-open-references`: `micEconAids` AIDS
references, transcribed Poi 2002/2008 and [R] nlsur tables, and an
independent Python QUAIDS replica that reproduces them, under
`tests/fixtures/published/`; max abs differences 5.5e-8 for coefficients,
5e-8 for Gauss-Newton SEs, 3.5e-7 for Poi 2002 Hessian SEs). Still to do
in E3: the ENIGH fetch and derived committed subset
([`SOURCING.md`](experiments/e2_data_sourcing/SOURCING.md) section 7,
decision 3). The GAUSS-side comparison is a separate follow-up. E4 not
started. Real data: Blanciforti86 (R and Python references, LA-AIDS and
iterated AIDS only). The small-sample panel (U7) and real-data holdout (U8)
of the symmetry protocol were not run. QUAIDS reference: E3 (above).

| Stage | Content | Gate |
| --- | --- | --- |
| E1 | DGP catalogue: vary N goods, T, price variation, instrument strength, curvature/near-boundary cases, misspecification; generators in the new file `tests/quaidsdgp.src` (not `tests/quaidsfixtures.src`, which freeze manifests hash). Drafted 2026-12-23 and revised after independent review: [`DGP_CATALOGUE.md`](DGP_CATALOGUE.md), designs D01-D24. | Review; owner approval. |
| E2 | Real-data sourcing with licence check: Poi example data (`food.dta`), Lewbel-Pendakur 2009 (openICPSR 113307), one household survey. Decided 2026-12-31 ([`SOURCING.md`](experiments/e2_data_sourcing/SOURCING.md)): `food.dta` committed; ENIGH as the real-data holdout; EASI data deferred to C7. | Owner approval of each dataset. |
| E3 | Reference numbers from open sources only (O5: no Stata): R `micEconAids` (AIDS), published tables (Poi 2002/2008 for QUAIDS; Lewbel-Pendakur 2009 for EASI, with C7), and an independently written Python replica for QUAIDS. Scripts under `tests/fixtures/published/`. | Review; the replica's author must be a different agent from the D-C1 implementer. |
| E4 | Re-measure the shipped estimators on E1 (descriptive) to refresh the 200-seed sweep's single-DGP figures. | Review; owner approval before any doc change. |

**Dependencies.** Feeds A1, D-C1, D-C3 and any tier change. E3 depends on
D-C2 (exogenous mode for like-for-like numbers) and, for QUAIDS, on the
Poi `food.dta` committed in E2.
**Effort.** M.

### F. Release and maintenance

**Goal.** Keep releases reproducible and the shared machine state safe.

**Status.** Release gate `scripts/run_release_gate.ps1`; self-hosted CI on
push to `master` only (runs `run_source_tests.ps1 -SkipBootstrap
-SkipTVPKalman` and examples smoke `-SkipCurvature`); sslib pinned to
v2.1.2 (`sslib.pin.json`), enforced with `-Strict` before TVP tests (#3);
docs checks `verify_docs_consistency.ps1`, `verify_docs_quality.ps1`,
`verify_public_api.ps1`, `verify_package_manifest.ps1`. The branch
`ec78/tvp-boundary-inference-b0` still exists on the remote after its T0
merge (PR #19); it is kept, not deleted.

Ongoing items (each an S stage when taken up):
- **F1 CI coverage.** Re-evaluate `-SkipTVPKalman` in CI now that the pin
  is strict; add a scheduled (not PR-triggered) bootstrap/curvature run.
  Keep the push-only trigger (public repo, self-hosted runner).
- **F2 sslib pin.** Repin only deliberately via `scripts/sync_sslib.ps1`,
  coordinated with the `gauss-state-space` session; any upstream change
  for TVP stage T1/T2 (speed) is a repin stage with the TVP gate rerun.
- **F3 Docs checks.** Extend `verify_docs_quality.ps1` link checking to
  `dev/ROADMAP.md` and `PROJECT_STATUS.md` if dev links rot; keep
  FEATURE_SUPPORT_MATRIX and README tier tables in sync with section 1.2.
- **F4 Freeze-manifest hygiene.** A documented rule for when shipped files
  covered by a study's freeze manifest may change, generalizing the O1
  decision (re-issue for additions-only changes, after an independent
  additions-only check).
- **F5 GAUSS version watch.** Re-run the release gate on each GAUSS 26.x
  update and on GAUSS 27 when available (O8).
- **F6 Cadence.** One minor release (0.x.0) per completed user-visible
  milestone, roughly every 1-2 months; patch releases (0.x.y) for fixes
  only; docs/tooling changes ride the next release with a CHANGELOG entry.
  Each release: gate record under `release_records/`, tag, GitHub release
  with asset checksum, CITATION date.
- **F7 Required fixes for any future TVP protocol** (from PR #38 and the
  T2 results review; owner decision O14, 2026-12-28). Not open work on the
  T2 files: they stay frozen under O9 and O14 (`run_t2.ps1` and
  `selftest/` are in `PRERUN_MANIFEST.json`, `results/make_final_manifest.py`
  is in `results/FINAL_MANIFEST.json`), so none of these is fixed in the T2
  tree. A future TVP speed harness, if O9 is ever reopened, must include:
  - **`Get-CalRecordDir` bug** (`dev/experiments/tvp_speed_t2/run_t2.ps1`
    line 893): it tests `$ResultsDir`, which is the same variable as the
    internal `$resultsDir` (PowerShell names are case-insensitive), so a
    calibration run without `-ResultsDir` writes the calibration record to
    the results folder instead of `calibration/`. Fix it with a selftest
    that fails before the fix and passes after.
  - **N2** (`reviews/INDEPENDENT_RESULTS_REVIEW_T2.md`): the protocol lists
    "a gate stop in an earlier `n1` left this `n1` unrun" as an INCOMPLETE
    trigger.
  - **N5**: `make_final_manifest.py --verify` checks the recorded freeze and
    pre-run manifest digests, and `--write` and `--verify` hash files the
    same way.
  - **N7**: per-start P0 log names, so a resume does not overwrite the logs
    of an earlier start.
  - Known, not fixed: `python -I dev/experiments/tvp_speed_t2/make_freeze_manifest.py --prerun-verify`
    already fails on master, because `RESULTS.md` and
    `reviews/INDEPENDENT_RESULTS_REVIEW_T2.md` were added after the run and
    are covered by the pre-run rule but not listed. `--verify` (the freeze
    manifest) passes. A future harness should exclude post-run records from
    the pre-run coverage rule.
    Likewise `results/make_final_manifest.py --verify` reports
    `RESULTS.md` as changed on master, because `RESULTS.md` was edited after
    the run head `fb80e50` (results review nits N1, N3); it verifies at
    `fb80e50`, as `RESULTS.md` itself states.
- **F8 Exogenous-mode guard gap** (done; from the PR #42 review, N5;
  predates PR #41): `quaidsCurvatureBootstrapFit` and
  `quaidsStabilityMultiStart` reject exogenous mode in code, as the docs
  state. Guard scripts
  `curvature_bootstrap_exogenous_unsupported.e` and
  `stability_multistart_exogenous_unsupported.e` now check this; both
  fail when the guard is removed. No `src/` change.

## 3. Cross-workstream dependencies and sequence

```
A0 (manifest re-issue) ─> A1 ─> A2 ─┐
                          A3 ───────┼─> A5 ─> D-C1 ─> D-C3 ─> (D-C7 exact, C9, C10, C12)
                          A4 ───────┘     ^      │
E1 ─> (A1, E4)                            │      ├─> B2, B3 (deferred, O4)
E2 ─> E3 (open-source refs) ─────────────>┤      └─> O7 default decision
D-C2 (exogenous mode) ───────────────────>┘
D-C4, D-C8, F*                              (independent)
TVP: T0 ─> T1 ─> T2 (done; speed parked, O9) ; T3 ─> T4 (IV, uncertainty)

Done: A0, A1, A2 (PASS), E1, T0, T1, T2, D-C2.1-D-C2.5, D-C4.1, D-C4.3-D-C4.5, F8.
```

**Critical path:** A (covariance and go/no-go) plus D-C2 plus E3 feed
D-C1; D-C3 and most later items wait for D-C1.

### Recommended sequence

**0.7.0: exogenous mode and applied welfare.** Released 2026-12-31:
all items below merged; release step O12 merged as PR #47 (`9ab6b83`),
tagged `v0.7.0`, GitHub release published (see O12). A3 done
(exploratory) and E2 merged (#49); next: A4, A5, E3, then 0.8.0.
- D-C2.5: public integration of the exogenous mode (alongside the
  mandatory-IV default, with a printed warning), the endogeneity test
  reported by default and weak-IV reporting (public API, version bump),
  with the D-C2.4 claim in its template wording only.
- D-C4 scenario engine, first public slice (household CV/EV and
  weighted aggregation, with strata/FPC as implemented in D-C4.3).
- In parallel, dev-only (no release content beyond records): A3
  comparison (done) and E2 data sourcing (merged, #49); F1 CI review. F7 is recorded as
  required fixes for a future TVP protocol only (O14).

**0.8.0: opt-in full-information estimator.**
- D-C1 for AIDS (and QUAIDS if A4 allows) as an opt-in sibling estimator,
  Experimental or Supported (scoped) per its frozen protocol, with
  `micEconAids`, published-table and independent-replica references from
  E3 (no Stata; QUAIDS claim worded accordingly).
- D-C6-A Shonkwiler-Yen inference fix.
- In parallel: A4 if not done, D-C8 differential family as a
  self-contained stage.

**0.9.0: demographics and TVP completion.**
- D-C3 demographic scaling and equivalence scales on the D-C1 objective.
- T3-T4 TVP IV and uncertainty.
- Default-estimator decision (O7) after D-C1's coverage evidence; if the
  default changes, it is a documented breaking change in 0.x.
- Then D-C7 EASI and the remaining ranked items.

**1.0.0: default flips and removal of deprecated names.** Decided by the
owner on 2027-01-01 (O20); announced now in `CHANGELOG.md` and
`docs/COMMAND_REFERENCE.md`, effective in 1.0.0 and not earlier:
- `quaidsControlCreate()` defaults to `"la-aids"` (the Stable tier)
  instead of iterated QUAIDS. Through `0.x` it stays unchanged and silent,
  because frozen gates capture its output.
- `quaidsScenarioWorkflowFit()` clusters on `des.psu` by default when
  `clusterId` is omitted, instead of HC1. Through `0.x` it keeps HC1 and
  prints its one-per-session note when `des.psu` is set.
- The deprecated names from stage E (O19) are removed.
- Release gate: both flips are documented breaking changes in the 1.0.0
  CHANGELOG entry.

**What can run in parallel** (separate workers, separate workspaces):
A3 with A1-A2; D-C2 and D-C4 with all of A; E1-E3 with everything; TVP
work (C) with A and D except that heavy GAUSS studies are serialized on
this machine; F at any time. What cannot: D-C1 before A5; D-C3 before
D-C1; any TVP upstream speed change concurrently with another sslib repin.

## 4. Owner decisions

### 4.1 Decided (owner, 2026-12-23 unless dated otherwise)

| ID | Decision | Roadmap consequence |
| --- | --- | --- |
| O1 | **Symmetry freeze-manifest drift:** re-issue the direct-LM symmetry freeze manifest, accepting the additions-only changes to `src/quaids.sdf` and `tests/quaidsfixtures.src`. | Stage A0, before the covariance study A1. Separate PR, not this one. |
| O2 | **Boundary-aware TVP inference branch** (`ec78/tvp-boundary-inference-b0`): merge as dev-only evidence, no public claim. | Stage T0. Separate PR, not this one. Public `Q` inference stays out of scope (T4). |
| O3 | **TVP-AIDS material speed-up:** yes. | Stages T1-T2 with a frozen speed protocol. Done; superseded by O9. |
| O5 | **Stata access:** no licence. Reference numbers come from published tables, R `micEconAids`, or other open software. | "Validation without Stata" in workstream D and stage E3. QUAIDS (C1) and demographic-scaling (C3) validation is weaker; claims are worded accordingly. |
| O6 | **Exogenous-expenditure mode:** yes, offered alongside the mandatory-IV default, with a printed warning and the endogeneity test reported by default. | D-C2 in 0.7.0. |
| O9 | **TVP speed-up parked** (2026-12-25). T2 (PR #35, `dev/experiments/tvp_speed_t2/RESULTS.md`) found BFGS does not ship: `n1 = 2` gain below threshold (geometric mean 1.6434, 4 cells below 1.00), `n1 = 3` not equivalent (E2 gate stop), `n1 = 4` incomplete. | No TVP speed claim; library unchanged. Removed from the 0.8.0 sequence. Any retry would be a new design and a new protocol with fresh seeds; none is planned. |
| O10 | **D-C4.4 deferred** (2026-12-26, PR #40 review finding B1). The D-C4.4 validation run (full suite, references, recovery K5, timing on `H = 10,000`, with its own independent review and owner approval) moves to before the 0.7.0 release step. | Not a prerequisite for merging D-C4.5. No release may be cut until D-C4.4 is done and approved. **Done:** merged as PR #43. |
| O11 | **`pubtable` adapter for the 0.7.0 features left for later** (2026-12-26): scenario engine and exogenous mode. | After 0.7.0. `src/pubtable_quaids.src` and the D-C2.2 freeze manifest stay unchanged. |
| O12 | **One 0.7.0 version bump and release-script update** (2026-12-26, PR #41 review finding B2), done as a separate release step after both 0.7.0 public PRs (D-C4.5, merged as #40, and D-C2.5) merge. | Neither public PR bumps the version. Until the release step, `docs/public-api.json` keeps `"version": "0.6.1"` while listing the new API. **Done 2026-12-28** on branch `ec78/release-0.7.0`. 2026-12-30: rebased onto `master` `1fdd7d7` (the `quaidsFull()` G0071 fix, PR #46, O15); release gate run 4 GO on `c554ad8` (`dev/experiments/v070_release_gate/README.md`); independent review of `6d83eec`: MERGE. Owner decisions (2026-12-30): push and open the PR; redate the release (CHANGELOG, `CITATION.cff`) to the publish day at merge time (done: 2026-12-30); after the merge, install the gate-built 0.7.0 into `C:\gauss26\pkgs\quaids` for CI. **Released:** merged as PR #47 (`9ab6b83`); tag `v0.7.0` on `9ab6b83`; GitHub release "QUAIDS 0.7.0" published 2026-12-31 with asset `quaids.0.7.0.zip` (SHA-256 `fa98a9951319d435176bef0dec9461954888755c5fbf31345de62f9bb9b18f4a`, the gate run 4 artifact); installed into `C:\gauss26\pkgs\quaids` for the CI runner 2026-12-30; master CI run 52880309736 passed (attempt 2; attempt 1 failed only because the install ran during it). |
| O13 | **D-C2.5 per-feature test extensions in a follow-up stage** (2026-12-26, PR #41 review finding B2): workflow, survey, robust, replicate, schema and print-format tests for exogenous mode (`dev/experiments/dc2_exogenous/README.md` section 5 item 6). | Not a prerequisite for merging D-C2.5. They land before the 0.7.0 release; no release is cut until they are merged. **Done:** merged as PR #42. |
| O14 | **T2 harness follow-ups recorded as notes only** (2026-12-28). The `Get-CalRecordDir` bug and review nits N2, N5 and N7 touch files covered by the T2 pre-run and final manifests. | No edit to any hash-covered T2 file and no manifest re-issue; the T2 files stay frozen with O9. F7 lists them as required fixes for any future TVP protocol. |
| O15 | **D-C2.2 freeze manifest: one pinned modification** (2026-12-30), for the `quaidsFull()` G0071 fix (branch `ec78/fix-quaidsfull-one-instrument`). `src/quaidsformula.src` is a v1 entry of the D-C2.2 freeze manifest, which hashes all of `src/`. The owner accepted exactly that one changed file, pinned by content, because no D-C2.4 harness driver reaches it: `dc2_includes.inc` includes only `quaids.sdf`, `quaidsutil`, `quaidsiv`, `quaidselas`, `quaidsslutzky`, `quaids`, `quaidsrobust` and `quaidsendog`, and no harness driver or other `src/` file includes `quaidsformula.src` or calls `quaidsFull`. The only frozen caller of `quaidsFull` is `tests/quaids_exogenous_test.e`, run through `tests/run_source_tests.ps1` (protocol section 11.3 prerequisite 3); its `instrVars` inputs (`0`, `12`, `"z"`) select identically before and after the fix. | Second re-issue by `dc2_reissue_manifest.py reissue-modified`: only the `quaidsformula.src` digest changes, from v1 blob `abf27ca` (`8357607e…`) to blob `e51e14e` (`de5334ac…`). The first re-issue is kept as `FREEZE_MANIFEST.r1.json` (`7d6ffde6…`), v1 as `FREEZE_MANIFEST.v1.json`; new digest `ff45d887…668c`. `check`/`verify` still fail on any other change to that file or to any other v1 file, so any future revert of `quaidsformula.src` needs another re-issue. Known limit: the no-reach screen is lexical and does not follow scripts that the `.ps1` runners launch. No protocol, seed, gate or design change; the D-C2.4 run (PR #34) is unaffected. |
| O16 | **"Stone QUAIDS" model label** (2026-12-31), option (a) of the D1 code half of the fresh-user audit (`dev/reviews/user_readiness_audit/REPORT.md`). `quaidsFit()` labelled every `aCtl.maxiter = 1` fit `"LA-AIDS"`, so the default `aCtl.linear = 0` plus `maxiter = 1` (a one-step Stone-index fit that keeps the quadratic term) printed and exported as LA-AIDS, and the scenario engine reported it as Stable. Now `qOut.model = "Stone QUAIDS"` and `_qsModelName` returns the same string, so `_qsTier` gives Experimental; LA-AIDS (`linear = 1, maxiter = 1`), AIDS and QUAIDS are unchanged. Both edits are additions only (`src/quaids.src` +14, `src/quaidsscenario.src` +5, commits `33a8e0e` and `df16d3e`; the second adds `printQuaids`' one-step heading `STONE QUAIDS (ONE STEP, STONE PRICE INDEX, QUADRATIC TERM)` for `linear = 0`, the old `LINEARIZED AIDS WITH STONE PRICE INDEX` heading kept in the else arm, after the Codex review); new test `tests/quaids_model_label_test.e`; CHANGELOG Unreleased "Changed". **Reach analysis** (before editing, per covering manifest): no frozen harness, analyzer, gate or result reads `qOut.model` or a scenario tier for `linear = 0, maxiter = 1`. a1_covariance: `_quaidsSymMvpFit` with `linear = 1`; no `.model` read. convergence-anderson and PR-202 D1/D2/D5: their Stone-QUAIDS start fits (`*CtlStone = aCtl; .maxiter = 1`) use only coefficients, never `.model`; the analyzers key models by integer codes (`d1_analyze.py`, `d5_lib.py`); `quaidsfit_anderson_prototype.src` sets its own label. dc2_size_power_d2 (run by the D-C2.4 harness, which includes `src/quaids.src` but not `quaidsscenario.src`): cells are `linear = 1/maxiter = 1`, `linear = 1/maxiter = 100` and `linear = 0/maxiter = 100`; `.model` appears only as a print label in `dc2_prereq.e` on `linear = 1` cells; no driver reads a tier. tvp_speed_t2: TVP harness, no `.model` read. Frozen outputs that print a label (`dc2_size_power_d4/out/prerun_checks`) are all `linear = 1` LA-AIDS cells. `quaidsStabilityMultiStart`'s internal Stone-QUAIDS reference fit does not read `.model`. | Every manifest that hashes either file is re-issued as a pinned modification of exactly these two files (git blob and LF SHA-256 on both sides: `quaids.src` `4c29795`/`115d0e0b…` -> `e0615c6`/`0a8c72e9…`; `quaidsscenario.src` `d28b383`/`6a4a9de7…` -> `6b910ed`/`cfc5f964…`), keeping every previous manifest. D-C2.2 freeze: third re-issue by `dc2_reissue_manifest.py reissue-modified-o16` (second kept as `FREEZE_MANIFEST.r2.json`, `ff45d887…`; new `aede2818…`; two-record `verify` checks the O15 state, three-record the O16 pins, so it passes at `314c85d` and at the head; `check` adds an O16 screen: additions only, same defined names, no harness driver compares a label or reads a tier). The D-C2.3 chain plus A1 and TVP T2, by the new `dev/experiments/o16_stone_quaids_label/reissue_o16.py` (imports the frozen D-C2.3 tool unchanged; any drifted frozen file other than the two pins fails; the nine pre-O16 manifest digests are pinned, and `verify` rebuilds each re-issued manifest from its kept copy with only the permitted substitutions and one matching record and compares bytes; negative tests `test_reissue_o16.py`, no GAUSS): convergence-anderson `9c8b281b` -> `e9fbbc62`, PR-202 D1 `1cd0bf37` -> `f877799a`, symmetry `85860db9` -> `7d73150c` (kept as v3), PR-202 D2 `b8a04adc` -> `8bda4040`, D5 pre-run `abcf7651` -> `70afdb7e`, D5 `3e8da47b` -> `44405850`, A1 `095789d5` -> `ecc5c449`, T2 freeze `066fabf5` -> `52e9e8b2`, T2 pre-run `09b9d530` -> `8499212d` (T2 copies under `o16_stone_quaids_label/kept/`). convergence-anderson is re-issued with the rest: its own `--verify` already fails on master only because it hashes raw working-tree bytes while its entries are recorded in committed blob forms; every entry matches in its recorded form (the chain tool's `verify`). A2 pre-run check, accepted by the owner on 2026-12-31: the A2 pre-run manifest records the A1 freeze digest and, by its protocol (section 14), flags any A1 re-issue, so `a2_covariance/make_manifest.py --verify-prerun` now fails by design, reporting "an A1 re-issue" (it passed on master), because A1 was re-issued for O16. The A2 run was complete before the re-issue, so its results and claim are unchanged; there is no A2 re-issue and no A2 file was changed. The A1 rule also asks an agent that did not make the change to check additions-only and no shadowing (the Codex review). |
| O17 | **Stage C additive API: D-C2.2 freeze manifest, four pinned additions** (2027-01-01), stage C of the fresh-user audit (`dev/reviews/user_readiness_audit/REPORT.md`, run record `STAGE_C_RUN.md`; owner approved stages C, D and E, with the rule that a hashed file may change only by additions, re-issued in the O16 pattern). Stage C puts all its new public API in four new files, `src/quaidspost.src`, `src/quaidsslutzkyfit.src`, `src/quaidsdata.src` (in the `package.json` `src` array) and `src/pubtable_quaidsext.src` (optional module), and **edits no hashed file**. Where the audit proposed a new field or an edit to a frozen file, stage C uses a helper instead: `quaidsTier()` (U10, no `qOut.tier` field), `quaidsRobustFullFit()` (U11), `quaidsAddEndogTest()` (U14; `quaidsFit()` still leaves `endogTest*` empty, owner decision Q3), `quaidsSetNames()`/`quaidsFullFit()` (U3, U12; `quaidsFull()` unchanged), and new `ptFrom*V` adapters (U4; `ptFromQuaids()` unchanged). **Reach analysis** (before editing; every manifest under `dev/experiments` and `dev/prototypes`): D-C2.2 (`dc2_size_power_d2`) hashes the whole `src/` tree and its `make_freeze_manifest.py --verify` reports any new `src/` file, so it is the only manifest the new files reach. The D-C2.3 chain (convergence-anderson, PR-202 D1/D2/D5 and pre-run, symmetry), A1, A2 and TVP T2 hash named files only (`quaids.sdf`, `quaids.src`, `quaidselas`, `quaidsiv`, `quaidsslutzky`, `quaidsutil`, `quaidsrobust`, `quaidsstability`, the TVP files, `tests/quaidsfixtures.src`, `examples/example_data.src`), none changed; no manifest lists `tests/`, `docs/`, `package.json` or the example `.e` files by directory (A2's pattern list is under `dev/prototypes/aids_direct_lm` only). | Fourth D-C2.2 re-issue by `dc2_reissue_manifest.py reissue-added-o17`: the four files are added with git blob and LF SHA-256 pins, no earlier digest changes, the third re-issue is kept as `FREEZE_MANIFEST.r3.json` (`aede2818…`). `check` (issue 4) adds an O17 screen: none of the four is a harness src include, and no harness driver and no frozen `src/` file (v1 entries plus `quaidsscenario.src`) names any of the four files or any name they define, comments included; `verify` accepts four records, rebuilds the chain (r1 = v1 + additions, r2, r3 = r2 + O16 pins, current = r3 + O17 additions) and fails on any other change. Negative tests: `dev/experiments/dc2_size_power_d2/test_dc2_reissue_o17.py` (no GAUSS; 14 tests, including deleting an older entry). After the Codex review of stage C, three of the four files changed (fixes inside the new files only); the fourth issue had not left the branch, so it was regenerated through the same tool from the kept r3 with refreshed pins (`quaidspost` `c5020c8`, `quaidsslutzkyfit` `e1cc10a`, `pubtable_quaidsext` `aaa9e95`, `quaidsdata` unchanged `699c220`; new digest `d9c45af1…`); r3 and every earlier issue are byte-identical. No protocol, seed, gate, design or result change; the other manifests need no re-issue (their verifies are unchanged; the A2 pre-run check still fails by design, O16). |
| O18 | **Stage D behaviour changes: pinned re-issues of every manifest that hashes a changed file, and an additions-only re-issue of the G0 print golden** (2027-01-01), stage D of the fresh-user audit (`dev/reviews/user_readiness_audit/REPORT.md`, run record `STAGE_D_RUN.md`; owner approved stages C, D and E; the print-golden option A chosen by the owner on 2027-01-01). Thirteen `src/` files change, not additions only (`quaidsutil.src` since the 2027-01-01 review). **Changed behaviours, each with why no frozen result depends on it** (reach analysis before editing, every manifest under `dev/experiments` and `dev/prototypes`, and every harness driver of the D-C2.2/D-C2.4, D-C2.3 chain, A1, A2 and T2 studies): (1) `quaidsSlutzky()` evaluates the direct compensated derivative and prints eigenvalues of its symmetric part (`src/quaidsslutzky.src`): printed output only; for symmetric gamma the two forms agree to rounding (3e-16, `tests/quaids_slutzky_legacy_test.e`); the only frozen caller, `convergence-anderson/slutzky_eig_check.e`, fits with symmetry imposed, records no output, and that study's curvature results use its own replica `_slutzkyMaxEig`, unchanged; no other harness calls it. (2) `quaidsRobustFit()` refuses a sample or weight that is not the fit's, up to scale: `quaidsFit` stores its normalized weight as the new field `qOut.weightNorm`, compared elementwise (absent = ones; U8, `src/quaidsrobust.src`, `src/quaids.src`); unchanged result when they match, for a rescaled copy and for a constant weight; `quaidsRobustFullFit` forwards its default weight 0 and so now stops on a weighted fit without `weight=`; the only frozen caller, `aids_direct_lm/quaidsdirectcov_test.e`, passes the fit's own unweighted sample; the D-C2.4 harness uses its own sandwich; Kish n is scaled before squaring only when every weight is below 1e-100 (`src/quaidsutil.src`), otherwise bit-identical (the G0 numeric golden dumps effN for 24 weighted fits and is unchanged). (3) `errorlog` instead of `print`+`stop` in `quaidsFit`, `quaidsFull` and the three tests, setter-naming messages (also `quaidsTrendFit`, `quaidsCurvature*`), and a `quaidsFit` row-count guard, where only a nonmissing scalar 0 is a sentinel (U13): error paths only; a case-insensitive scan of every driver under `dev/experiments` and `dev/prototypes` finds 164 files calling `quaidsFit`, always with matrix or scalar-0 shifters and instruments, the G0 numeric golden (28 IV fits, every field) stays bit-identical. (4) `printQuaids` warns before a fit that did not converge: print only; the one frozen gate that reads it, the D-C2.3 G0 print golden (`tests/fixtures/g0/g0_print_golden.txt`, two of its five fits do not converge), is re-issued additions only (owner decision): the adce0bd golden is kept as `g0_print_golden.pre-o18.txt` (sha256 `a81f52c4…` CRLF, as recorded), the new golden (LF `e4934f88…`) is it plus exactly one 4-line warning block before old lines 348 and 844, checked by `tests/quaids_iv_regression_golden_test.e` with seven negative cases and by `reissue_o18.py verify`. (5) `ptFromQuaids`/`ptModelFromQuaids` refuse a non-converged fit, export exogenous fits, keep full `GAMMA_` names and add SE/tier notes (`src/pubtable_quaids.src`): no harness calls them. (6) new `quaidsRobustBootOut` fields `bestB`/`bestV`/`bestSE` and the `quaidsOut` field `weightNorm` (additions to `src/quaids.sdf`); no harness builds those structs by hand, and no file saves or loads a struct. (7) comments only: `src/quaids.sdf` history (P8), and source docs in `quaidsslutzkyfit`, `quaidspost`, `pubtable_quaidsext`. No protocol, seed, gate, design or result changes; no frozen protocol was edited. Breaking items (the `othnam` type, whose `matrix` form rejects `aCtl.othnam = ""` with G0071) are left for stage E. | New tool `dev/experiments/o18_stage_d_behaviour/reissue_o18.py` (imports the frozen D-C2.3 tool, `reissue_o16.py` and `dc2_reissue_manifest.py` unchanged). D-C2.3 chain, A1 and T2 (the O16 set): a pinned modification of `quaids.sdf`, `quaids.src`, `quaidsslutzky.src`, `quaidsutil.src` (and `quaidsrobust.src` in A1), blob and LF SHA-256 on both sides, deleted lines allowed only for these pins; kept copies `<stem>.pre-o18.json` (symmetry `SYM_FREEZE_MANIFEST.v4.json`, T2 pair under `o18_stage_d_behaviour/kept/`). D-C2.2: fifth issue with all thirteen pins, fourth kept as `FREEZE_MANIFEST.r4.json` (`d9c45af1…`); the `src/` tree membership must equal BASE's, and the D-C2.4 harness screen (case-insensitive; the changed procedures plus every `src` procedure that calls one, transitively, so the legacy `quaids()` wrapper and `quaidsRobustFullFit` are covered) allows only the listed compatible calls, each with its exact count and reason (`dc2_lib.src` `quaidsFit` x2, `_quaidsAuxIVFit`, `_quaidsNormalizeWeight(0, ...)`, `quaidsWeakIVFit` without weight; `dc2_prereq.e` `quaidsFit` x2), and requires the only new definition, `_quaidsSlutzkyEigObs`, to be absent from the frozen set. `verify` rebuilds the complete O18 issue of every manifest and sidecar (every record field, from the authorized revision, the parent of the last commit that changed a re-issued manifest, the pins and the approved decision and date, pinned in the tool) and compares them byte for byte; each kept copy must equal the manifest at BASE `177816f`; re-hashes every entry, checks the golden, and runs the O16 chain verify and the D-C2.2 verify at BASE, so the chain is checked end to end. Negative tests `test_reissue_o18.py` (no GAUSS), including forged record fields on the terminal manifests (A1, the T2 pre-run, D-C2.2), a sidecar with a wrong file name, and upper-case, wrapper, indirect and extra driver calls; the O16 and O17 tests now read BASE. The A2 pre-run check still fails by design (O16), and `verify_b3_freeze.py` fails as on master; neither is touched. **Review round (2027-01-01):** an independent review returned FIX FIRST (weight identity, verifier records copied from the candidate, the reach screen, scalar row guards, docs, one-draw bootstrap, base evidence); the first re-issue (`659ea5d`) was withdrawn (manifests restored to their `177816f` content) and the manifests re-issued through the fixed tool (`4c16c0c`). **Recheck (2027-01-01):** two partial findings fixed: the weight check now requires zeros in the same rows and a per-row tolerance (`1e-10` times the larger of the two values; guards for a zero swap and a tiny-weight swap), and every driver with allow-listed calls must equal BASE, with each allowed call compared to BASE including its arguments (same-count substitution negative test); the issue was withdrawn again and re-issued (`a41991f`). **Post-merge fix (2027-01-01):** after the squash merge `4e447ab`, the verifier's authorized revision (from git history) became `177816f`, and the recorded branch commit `2cac67c` is not on master, so `verify` failed on a fresh clone. It now rebuilds from BASE plus the pinned blobs (a private commit object; nothing is written to the repository), with `2cac67c` pinned as the recorded text; the rebuilds from both are byte-identical. The stock `dc2_reissue_manifest.py` `verify`/`check` defer the fifth issue to `reissue_o18.py`, keyed on the manifest's own fifth record (stage O18, tool). A cat-file transport brings `verify` to about 10 s and the tests to about 20 s. Checked on a simulated squash clone (`ec78/o18-postmerge-fix`, `STAGE_D_RUN.md`). Review of `7a3dbd0`: the stock deferral trusted the candidate, so a fake O18 record with an empty file map passed `check`, and a deleted `FREEZE_MANIFEST.r3.json` passed `verify`. The file map is now derived from BASE's fourth issue plus the pins, stock `check` for issue 5 runs the full `dc22_verify`, and the retained v1-r3 copies must equal BASE byte for byte. |
| O19 | **Stage E renames and signature changes with a deprecation path: pinned re-issues of every manifest that hashes a changed file** (2027-01-01), stage E of the fresh-user audit (`dev/reviews/user_readiness_audit/REPORT.md`, run record `STAGE_E_RUN.md`; owner approved stages C, D and E). Fifteen `src/` files change, not additions only; no `src/` file is added. **Changes, each with why no frozen result depends on it** (reach analysis before editing, modelled on the fixed O18 verifier): (1) renamed public names with deprecated aliases that give the same results plus a one-time notice naming the replacement and the removal version 1.0.0: `getDefaultQuaidsControl` -> `quaidsControlCreate`, `quaidsSetHomogeneity`/`quaidsGetHomogeneity` -> `quaidsSetRestrictions`/`quaidsGetRestrictions` (U15), `quaidsFull` -> `quaidsFullFit` (shifters second), `quaidsWorkflowScenarioFit` -> `quaidsWorkflowWelfareFit` (U1), the notice on `quaidsElas_` (P1), and the four internal scenario helpers renamed with a leading underscore (P2). (2) `quaidsSetModel(aCtl, model)` (U5); `quaidsControlCreate()` is unchanged, takes no arguments (a `model=` keyword broke the frozen no-parentheses spelling `quaidsControlCreate;` with G0159, found by the full suite, so it was dropped) and prints nothing, because the D-C2.3 G0 print golden captures it (`tests/quaidsg0print.src`); its default changes only in 1.0.0. (3) `quaidsControl` gains `goodNames`/`shifterNames`/`instrNames` at the end and `quaidsSetControlNames()`; `othnam` stays a string (U3: a `matrix` field would reject `aCtl.othnam = ""`); a non-empty one, which always stopped with G0053 at BASE, is read as space- or comma-separated names in its documented layout (shifters, goods, instruments) with a one-time notice. (4) `quaidsEndogOut` gains ten aligned fields at the end (U16). (5) `quaidsSurveyWorkflowFit(..., weight=0, clusterId=0)` with a missing-weight guard (positional still binds) and `quaidsScenarioWorkflowFit` keeps HC1 when `clusterId` is omitted, with a note when `des.psu` is set (U7; the default flips only in 1.0.0). (6) `quaidsFullFit`/`quaidsFullData` (unreleased) reordered in place. (7) error-message text names `quaidsSetRestrictions`. **Frozen callers** (case-insensitive scan, comments and strings stripped, of every `.e`/`.src`/`.inc` under `dev/experiments` and `dev/prototypes` and every manifest-hashed `tests/`/`examples/` file): every `quaidsControlCreate` call is bare (with or without parentheses); no `quaidsControl` `othnam` is set to anything but `""` (`tvp_p6_scale/p6_fit_body.inc` sets the TVP control's own matrix `othnam`, unchanged); the new fields are never named; old names are called only by `dc4_4_validation/timing_h10000.e` (`quaidsScenarioWorkflowFit` without `clusterId`, `quaidsScenarioReplicateFit`: a descriptive timing run with no gate on its output; it now prints the clusterId note and one notice) and by the hashed `tests/quaids_exogenous_test.e` (`quaidsFull` x3, `quaidsWorkflowScenarioFit`, `quaidsSurveyWorkflowFit` with a positional weight: same results, notices printed, no check compares them). The G0 print golden and the numeric golden are unchanged. No protocol, seed, gate, design or result changes; no frozen protocol was edited. | New tool `dev/experiments/o19_stage_e_renames/reissue_o19.py` (imports `reissue_o18.py`, and through it the frozen D-C2.3 tool and `dc2_reissue_manifest.py`, unchanged). D-C2.3 chain, A1 and T2: a pinned modification of `quaids.sdf`, `quaids.src`, `quaidselas.src` and `quaidsutil.src`; kept copies `<stem>.pre-o19.json` (symmetry `SYM_FREEZE_MANIFEST.v5.json`, T2 pair under `o19_stage_e_renames/kept/`). D-C2.2: sixth issue with all fifteen pins, fifth kept as `FREEZE_MANIFEST.r5.json` (`856e4443…`); `src/` tree membership must equal BASE's; the D-C2.4 harness screen (changed procedures derived from the pinned bodies and required to equal the tool's list, plus their transitive `src` callers) allows only `dc2_lib.src` `quaidsFit` x2, `_quaidsAuxIVFit`, bare `quaidsControlCreate` and `dc2_prereq.e` `quaidsFit` x2, bare `quaidsControlCreate`, each compared with BASE including its arguments; the twelve new definitions must be absent from the frozen set. `verify` rebuilds every record and sidecar byte for byte from the authorized state, BASE's tree plus exactly the pinned blobs (a private commit object, as O18 after PR #56), so it needs only master commits and the pins, never a branch commit; the D-C2.2 file map is derived from BASE's fifth issue plus the pins and the retained v1-r4 copies must equal BASE's; it runs the frozen-caller scan and the golden check (unchanged from the O18 pin) and the O18 verify at BASE, master `67f4808`; git reads go through O18's cat-file transport. The stock `dc2_reissue_manifest.py` defers a sixth (O19) record to `reissue_o19.py` as it defers the fifth to O18; `test_reissue_o18.py` defaults to `67f4808`. Verified on a temporary clone of master with the branch squashed into one commit. Negative tests `test_reissue_o19.py` (57, no GAUSS). Found during the run: a `model=` keyword on `quaidsControlCreate` broke the frozen no-parentheses spelling (G0159, 14 suite files), so the model setter is `quaidsSetModel` and the tool checks that no frozen file names a changed-signature procedure without parentheses. The A2 pre-run check still fails by design (O16), and `verify_b3_freeze.py` fails as on master; neither is touched. |
| O20 | **1.0.0 default flips** (owner, 2027-01-01): `quaidsControlCreate()` defaults to `"la-aids"` (Stable tier) instead of iterated QUAIDS, and `quaidsScenarioWorkflowFit()` clusters on `des.psu` instead of HC1 when `clusterId` is omitted. Announced now, effective in 1.0.0, not earlier. | Listed under 1.0.0 in the recommended sequence. No `0.x` behaviour change; `CHANGELOG.md` and `docs/COMMAND_REFERENCE.md` already announce both. Separate from O7 (whether a new estimator becomes the default), which stays open. |

### 4.2 Still open

| ID | Decision | Options | Recommendation |
| --- | --- | --- | --- |
| O4 | **Diagnostics excluded from 0.5.0** (custom start grids, Hessian/rank/profile, score thresholds, fixed-point residuals, automatic retry, parallel fitting). Deferred until after the new estimator. | Take up any, each with its own design and protocol; drop. | Revisit after D-C1 ships (stage B3). |
| O7 | **Whether a new estimator becomes the default.** | D-C1 stays opt-in; becomes default after a prespecified coverage study passes; replaces FGLS. | Opt-in first; default only after its frozen evidence passes. A default change is a documented breaking change in 0.x. |
| O8 | **GAUSS 27 pre-release information.** None found publicly as of 2026-12-23. | Share any Aptech pre-release info (system estimators, Bayesian tools). | Re-check before fixing D-C1's optimizer engine and before C10. |

## 5. Maintenance of this document

Update this file when a stage finishes or an owner decision is taken
(status lines and section 4); record the work itself in
`PROJECT_STATUS.md` and the history in `dev/GOLD_STANDARD_TODO.md`.
