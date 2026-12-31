# Fresh-user readiness audit: QUAIDS 0.7.0

Base: `origin/master` at `cc51dd8`. Read-only paper review: no GAUSS run, no
library, test or docs file changed. Reviewer role: an applied economist who
knows AIDS/QUAIDS and GAUSS basics and has never seen this library. Sources
used for the walkthrough were only what ships to users: `README.md`,
`docs/` (guides, `COMMAND_REFERENCE.md`, `command-reference/*`,
`public-api.json`), `examples/` (README, all `.e` files, `example_data.src`),
`SUPPORT.md`, `CHANGELOG.md`, and the public `src/` signatures, struct
definitions and error strings. `dev/` was read only afterwards, to note
whether a gap is already known.

## Summary

The library is unusually honest about its own limits. Support tiers, the
"converged is not correct" caveat, the exogenous-mode warning and the
`seParam`/`seDesign` separation are stated clearly, and several of them are
enforced at runtime. Example 15 (endogeneity) and example 16 (distributional
scenarios) read well and can be adapted. The weak points are (1) a few
places where the docs or labels tell the user something the code does not
do, (2) how the user is onboarded: the first examples use the riskiest
model, the deprecated field, and boilerplate the user must copy, and
(3) API surface ergonomics: transposed entry-point names, the `intcpt`
convention changing between procedures, three different ways to pass
weights, no printer for the main workflow, and no way to label goods.

Counts: **1 blocker, 18 major, 21 minor, 8 polish** (48 findings).

The blocker: the documented "LA-AIDS" recipe that sets only
`aCtl.maxiter = 1` (on top of the default `linear = 0`) fits a Stone-index
model **with the quadratic term**, labels it `"LA-AIDS"` and so puts it in
the Stable tier. It is a valid model, but it is not the one the user asked
for, and its tier is not established.

### Task walkthrough (where a new user gets stuck)

| # | Task | Path a user follows | Result |
| --- | --- | --- | --- |
| 1 | Install, first estimate from own CSV | README Installation, then Quick Start, then example 00 | Mostly works. No link to the release zip. The Quick Start assumes `w/intcpt/prices/totexp/instr` already exist. Example 00 is the real path but hard-codes coefficient row slicing. Goods cannot be named in output (U3). No printed report from the recommended workflow (U2). |
| 2 | Choose a model and know its reliability | README tier table, USAGE_GUIDE "Choosing A Model" | Tiers are clear, but the two-switch model selection is mislabelled for `linear=0, maxiter=1` (D1). The defaults select the highest-risk model (U5). The tier text is dense with internal gate jargon (D14). |
| 3 | Elasticities and Slutzky with SEs, printed | USAGE_GUIDE "Elasticities At Any Point", examples 05 and 00 | Elasticities with SEs work. Every user copies 4 lines of index arithmetic for the mean point (U9). Slutzky is print-only: no returned matrix and no SEs (U6). |
| 4 | CV/EV, then a distributional tax scenario with survey weights | examples 06 and 16, USAGE_GUIDE | Works. The USAGE_GUIDE VAT recipe hits D1. The two nearly identically named workflows (U1) and the weight passing (U7) are confusing. The units of point CV/EV (money at `exp(mean ln x)`) are not stated (D17). |
| 5 | Robust/cluster SEs and survey design | example 08, USAGE_GUIDE, DATA_PREPARATION_GUIDE section 7 | Works. The docs contradict each other on whether strata and FPC exist (D3). Stale "sandwich is conservative" advice (D4). Weight is not checked between the fit and the robust call (U8). |
| 6 | Zero shares | DATA_PREPARATION_GUIDE section 4, example 07 | Clear. Caveats (simplified SE, possible `glm()` crash) are stated where the user reads them. |
| 7 | Endogenous expenditure | USAGE_GUIDE IV section, example 15 | Good. Small surprise: `qOut.endogTest*` is missing for IV fits (U14). |
| 8 | Diagnose a failed or suspicious fit | TROUBLESHOOTING_GUIDE, stability section | Good coverage. Legacy errors use `print`+`stop` and recommend the deprecated field (U13). Synthetic examples may fail preflight silently (S3). |
| 9 | Publication tables | README Reporting, example 13 | Coefficient and elasticity tables only. Classical SE only (no robust option), no convergence guard, nothing for welfare, incidence, zero-share, robust or TVP output (U4). The include recipe differs between pages (D12). |

## Findings

Severity: blocker / major / minor / polish. Category: docs / examples / API.
Each finding gives what a user hits and a suggested fix. "Breaking" marks
API changes that need a deprecation or a 0.x minor-version note.

### Blocker

**D1. Blocker, docs+API: "LA-AIDS" with `linear = 0` silently fits a quadratic Stone-index model.**
- *Evidence:* `src/quaids.src:213-218` sets `model = "LA-AIDS"` whenever
  `maxiter == 1`. `src/quaids.src:317-321` still adds `lx^2` when
  `aCtl.linear == 0`. The default is `linear = 0` (`src/quaidsutil.src:9`).
  Docs say `linear` does not matter: `docs/USAGE_GUIDE.md` model table
  ("LA-AIDS | either | 1"), `docs/USAGE_GUIDE.md:161` and `:529` (the VAT
  walkthrough sets only `aCtl.maxiter = 1;  // LA-AIDS`),
  `docs/METHODOLOGY_NOTES.md:49-50`,
  `docs/command-reference/quaidsControlCreate.md` Remarks, and the tier rows
  in `README.md:140` and `docs/FEATURE_SUPPORT_MATRIX.md` ("LA-AIDS
  (`aCtl.maxiter = 1`)", "Quadratic term: No").
- *What a user hits:* following the USAGE_GUIDE they get a quadratic model
  that prints and exports as "LA-AIDS" (`printQuaids`,
  `ptFromQuaids` titles) and that they believe is in the Stable tier.
  Welfare, elasticities and incidence then use `lambda`.
- *Fix:* docs: every LA-AIDS snippet sets `aCtl.linear = 1;
  aCtl.maxiter = 1;`, and the tables say "`linear = 1`". API: label the
  combination honestly (for example `"LA-QUAIDS"`/`"Stone QUAIDS"`) and state
  its tier, or reject it. A label change alters shipped output, so it needs
  a CHANGELOG "Changed" entry.

### Major

**D2. Major, docs+examples: the deprecated `aCtl.homogenous` is what users are taught.**
- *Evidence:* README says new code should use `quaidsSetHomogeneity`
  (`README.md:267-272`), but `README.md:336`, 15 of 17 examples
  (`examples/01_basic_estimation.e:70` and others; only example 00 uses the
  setter), and about 40 doc lines (`USAGE_GUIDE.md:397-406,592,628`,
  `command-reference/quaidsFit.md:144`, `quaidsControlCreate.md:87` and
  others) assign the field directly. The error messages also tell the user
  to set it (`src/quaidstests.src:74,129,208`).
- *What a user hits:* code that copies the examples is written against a
  deprecated field and will need rewriting at 1.0.
- *Fix:* docs/examples only: replace every assignment with
  `aCtl = quaidsSetHomogeneity(aCtl, v);` and every condition with
  `qOut.homogeneous`. Update the error strings at the same time (U13).

**D3. Major, docs: survey-design scope is described three different ways.**
- *Evidence:* `docs/USAGE_GUIDE.md:139` (strata and FPC "remain roadmap
  items"), `:878` ("not implemented yet"),
  `docs/command-reference/quaidsSurveyWorkflowFit.md:76` (replicate-weight
  variance is "still a future roadmap item", but `quaidsReplicateWeightFit`
  ships), against `README.md:225-227` and `DATA_PREPARATION_GUIDE.md` section 7
  (strata/PSU/FPC exist for incidence `seDesign` only).
- *What a user hits:* they cannot tell whether a stratified design is
  supported.
- *Fix:* docs only. One sentence used everywhere: "Strata/PSU/FPC enter
  only the incidence `seDesign`; parameter covariance supports weights,
  clusters and replicate weights, but not strata or FPC."

**D4. Major, docs: stale advice says the robust sandwich is a conservative upper bound.**
- *Evidence:* `docs/TROUBLESHOOTING_GUIDE.md:116-121` recommends the
  sandwich when "conservatism doesn't matter ... a defensible upper bound",
  and says to switch to the bootstrap if the gap "looks implausibly large".
  That reasoning came from the pre-0.6.1 `sqrt(nobs)` bug, which the same
  page says is fixed.
- *What a user hits:* they draw the wrong inference about how conservative
  the sandwich is.
- *Fix:* docs only. Rewrite the recommendation around what the simplified
  bread omits (price-index feedback, restriction stage, first-stage
  variance) and when the bootstrap is worth its cost.

**D5. Major, docs: the Stone index is described as using observed shares, but the code uses sample-mean shares.**
- *Evidence:* `docs/METHODOLOGY_NOTES.md:36-37` says "`log(P) =
  sum_i(w_i*log(p_i))`, using observed budget shares". The code uses
  `stone = absolutePrices*meanc(w)` (`src/quaids.src:313-314`). dev already
  knows this (`dev/DC2_ENDOGENEITY_SIZE_POWER_PROTOCOL.md:289`); the
  user-facing note does not say it.
- *What a user hits:* a replication against another package that uses the
  observation-level Stone index will not match, and the user cannot see why.
- *Fix:* docs only. State the fixed-weight (mean-share) Stone index and why
  it is used.

**D6. Major, docs+examples: internal developer material in user-facing text.**
- *Evidence:* `examples/README.md:49` and
  `examples/14_tvp_aids_estimation.e:18-25` send the user to `CLAUDE.md`
  ("this machine's own gauss.cfg"), which is not in the release zip
  (`scripts/build_package.ps1:67` ships src/docs/examples/scripts/tests).
  Many docs link relative `dev/...` paths that are not shipped
  (`FEATURE_SUPPORT_MATRIX.md:64`, `METHODOLOGY_NOTES.md:161,322`,
  `quaidsStabilityDiagnostics.md:91-92`, `quaidsWeightedQuantileGroups.md:43`,
  `quaidsTVPFit.md:180`). Gate and decision codes ("owner decision Q2" in
  `quaidsSurveyDesignCreate.md:41-42`, "D-C2.2", "P8", "G2", "PR-202 D5",
  "O11") and the "Milestone 26" history in `examples/11_survey_weighted_estimation.e:59`
  and the struct comments are internal. `quaids.sdf:27-31` comments point
  to `GOLD_STANDARD_TODO.md`/`CLAUDE.md`.
- *What a user hits:* TVP users meet a required environment workaround
  documented only in a file they do not have. Other users meet dead links
  and jargon.
- *Fix:* docs only. Move the `GAUSS26_CFG`/tsmt-shadowing workaround into
  `TROUBLESHOOTING_GUIDE.md` (as "if `library sslib` gives Undefined symbol
  in a tsmt proc"). Use absolute GitHub URLs for evidence links. Replace
  gate codes with plain words.

**D7. Major, examples: the first examples teach the highest-risk model.**
- *Evidence:* examples 01-07, 12 and 13 use `aCtl.linear = 0;
  aCtl.maxiter = 100;` (iterated QUAIDS, Experimental, 76% measured failure).
  Example 11 uses the bare defaults (also iterated QUAIDS) without comment
  (`examples/11_survey_weighted_estimation.e:40-42`). Example 01 is billed as
  "The starting point" (`examples/01_basic_estimation.e:4`). README says to
  start from LA-AIDS (`README.md:75-81`).
- *What a user hits:* the pattern they copy is the one the README tells
  them not to rely on. On their own data it will often not converge.
- *Fix:* examples only. Use LA-AIDS (`linear=1, maxiter=1`) in 01-13 unless
  the feature needs iteration. Keep one clearly marked QUAIDS section (in 01
  or 04) that shows the convergence and stability checks.

**U1. Major, API: two entry points with transposed names.**
- *Evidence:* `quaidsWorkflowScenarioFit` (`src/quaidsworkflow.src:371`:
  one mean-point CV/EV, explicit price points) against
  `quaidsScenarioWorkflowFit` (`src/quaidsscenario.src:1667`: household
  incidence, scenario struct, survey design, errors on non-convergence).
  Their printers are also asymmetric: there is a `printQuaidsScenarioWorkflow`
  but no `printQuaidsWorkflow`.
- *What a user hits:* autocompletion and memory mix them up. The argument
  lists differ completely, and the GAUSS error does not say "you meant the
  other one".
- *Fix:* API, deprecation. Rename the mean-point one (for example
  `quaidsWorkflowWelfareFit`) and keep the old name as a deprecated alias
  through 0.x. Docs can fix part of it now: add a "which workflow?" table to
  the USAGE_GUIDE "Choosing An API" section.

**U2. Major, API: the recommended workflow has no printer and no coefficient report.**
- *Evidence:* there is no `printQuaidsWorkflow` (proc list in `src/*.src`).
  `quaidsWorkflowOut` (`src/quaids.sdf:447`) carries `b/v/bS/vS` but no SE
  tables, no IV first stage and no `qOut`, so `printQuaids` cannot be
  called on it. The README Quick Start (`README.md:96-118`) prints raw
  vectors by hand.
- *What a user hits:* the "shortest supported path" ends with unlabelled
  numbers. To get a coefficient table they must refit with `quaidsFit`.
- *Fix:* API, additive: `printQuaidsWorkflow(wfOut)`, with labelled shares,
  elasticities, robust SEs, tests, stability label and tier. Optionally add a
  `qOut` member or a documented "refit" note.

**U3. Major, API: goods cannot be named in core output.**
- *Evidence:* `quaidsControl.othnam` is declared `string`
  (`src/quaids.sdf:7`), but `quaidsFit` indexes it as a
  `(K+N+H)x1` name vector (`src/quaids.src:52-57,186-209`). The TVP page
  itself says a `string` field rejects a character-matrix assignment with
  `G0071` (`docs/command-reference/quaidsTVPControlCreate.md:26-37`). The
  only control-struct doc is "Optional alternate variable names for printed
  output" (`quaidsControlCreate.md:28`), with no layout given. `quaidsFull`
  does not use the dataframe column names either. Known in dev
  (`dev/GOLD_STANDARD_TODO.md:3936-3942`) but not fixed for the core struct.
- *What a user hits:* every table and printed report says `W1..Wn`,
  `X1..`, `Z1..`, and `ptFromQuaids` exports `GAMMA_W1`. Example 00 prints
  its names separately.
- *Fix:* API. Change `othnam` to `matrix` (a struct-field type change, so
  note it as breaking in 0.x), or add a new `goodNames`/`shifterNames`/
  `instrNames` set of fields (additive), plus a `quaidsSetNames()` setter
  that coerces `$|` input. `quaidsFull` should pass column names through.

**U4. Major, API: publication export covers little and uses classical SEs only.**
- *Evidence:* `ptModelFromQuaids` uses `qOut.bestV` SEs with normal
  p-values and no convergence check (`src/pubtable_quaids.src:110-140`).
  `ptTablesFromQuaidsWorkflow` exports `sharesSE`/`incomeElasSE` even when
  `*RobustSE` exist (`:248-283`). There are no adapters for welfare,
  incidence, zero-share, robust, replicate or TVP output, and exogenous
  mode is untested (`ptFromQuaids.md:41-46`). Example 13 exports a
  non-checked iterated QUAIDS fit (`examples/13_pubtable_reporting.e:33`).
- *What a user hits:* a paper table with robust or cluster SEs, or an
  incidence table, has to be built by hand.
- *Fix:* API, additive. Add an `seType=`/`v=` option, refuse
  `converged == 0`, and add adapters for `quaidsIncidenceOut` and
  `quaidsWelfareOut`. Docs: an explicit "what can be exported" table.

**U5. Major, API: the defaults select the highest-risk model.**
- *Evidence:* `quaidsControlCreate()` sets `linear=0, maxiter=50`
  (`src/quaidsutil.src:6,9`). This is documented as "kept unchanged for 0.x
  compatibility" (`quaidsControlCreate.md` Remarks). No runtime message
  marks the fit as Experimental.
- *What a user hits:* `aCtl = quaidsControlCreate(); qOut = quaidsFit(...)`,
  the most natural first call, is iterated QUAIDS.
- *Fix:* now (docs): every page that shows a bare `quaidsControlCreate()`
  call should also set the model explicitly (`USAGE_GUIDE.md` "Choosing An
  API" and IV snippets, `quaidsFull.md` example). Later (API, breaking):
  announce in 0.8 and switch the default to LA-AIDS in 0.9 or 1.0, or add
  `quaidsControlCreate(model="la-aids")`.

**U6. Major, API: Slutzky is print-only.**
- *Evidence:* `proc 0 = quaidsSlutzky(...)` (`src/quaidsslutzky.src:27`)
  prints eigenvalue summaries and returns nothing.
  `docs/command-reference/quaidsSlutzky.md:27-33`.
- *What a user hits:* task 3 ("Slutzky with SEs") is not possible. There
  is no Slutzky matrix, no per-observation violation flag, and no SE.
- *Fix:* API, additive: `quaidsSlutzkyFit(b, v, intcptPt, pricesPt,
  totexpPt, aCtl)` returning the matrix, its delta-method SEs and the
  eigenvalues, plus a sample-wide variant that returns the share of
  observations violating NSD.

**U7. Major, API: weights, clusters and the survey design are passed four different ways.**
- *Evidence:* `quaidsFit(..., weight=0)`; `quaidsWorkflowFit(...,
  clusterId=0, weight=0)`; `quaidsSurveyWorkflowFit(..., weight,
  clusterId=0)` (positional, opposite order, `src/quaidssurvey.src:42`);
  `quaidsScenarioWorkflowFit(..., des, grp, clusterId=0)` takes the weight
  inside `des.weight` but the cluster separately from `des.psu`
  (`quaidsScenarioWorkflowFit.md:30-34`); `quaidsRobustFit(qOut, w, prices,
  totexp, aCtl, clusterId, weight)` needs both passed again.
  `quaidsScenarioWorkflowFit` errors on non-convergence
  (`src/quaidsscenario.src:1677`), while `quaidsWorkflowFit` returns
  `converged = 0`.
- *What a user hits:* argument-order mistakes, and a cluster-robust
  scenario workflow that is not clustered on the PSU unless the user
  passes the PSU twice.
- *Fix:* API, deprecation. Settle on keyword `weight=`/`clusterId=`
  everywhere (accept the positional `weight` in the survey workflow during
  0.x). Default `clusterId` to `des.psu` in the scenario workflow when it is
  set. Document a single failure convention.

**U8. Major, API: the robust SE call does not check that its weight matches the fit's.**
- *Evidence:* `quaidsRobustFit` normalizes whatever `weight` it is given
  and never compares it with `qOut.weighted` (`src/quaidsrobust.src:481-522`).
  It checks `cols(w)` and `rows(prices) == rows(w)`, but not `rows(w) ==
  qOut.nobs`.
- *What a user hits:* a weighted fit followed by
  `quaidsRobustFit(qOut, w, prices, totexp, aCtl)` gives an unweighted
  sandwich around weighted coefficients, with no warning.
- *Fix:* API, behavior change (0.x minor note): error, or at least warn,
  when `qOut.weighted /= (weight supplied)` or `rows(w) /= qOut.nobs`.
  Optionally store the weight in `qOut` so it never has to be passed again.

**U9. Major, API: `intcpt` means two different things.**
- *Evidence:* fit-level procedures take `intcpt` *without* the constant
  (`quaidsFit.md:20`, `quaidsHouseholdWelfareFit.md:31-34`). Point
  procedures take it *with* the constant (`quaidsElasFit.md:23-25`,
  `quaidsSharesFit.md:24-27`, `quaidsWelfareFit.md:23-25`), and so does
  `quaidsSlutzky` for the whole sample (`quaidsSlutzky.md:19-20`). Every
  example repeats manual slicing of
  `meanc(qOut.intcptFull~prices~totexp)` (`README.md:302-307`,
  `examples/00_real_data_quickstart.e:184-189`, `examples/05_...:45-48`,
  `examples/13_...:47-52`), and USAGE_GUIDE uses yet another form
  (`meanc(qOut.intcptFull)`, welfare section).
- *What a user hits:* passing `intcpt` from the fit into
  `quaidsElasFit` (or the reverse) gives a dimension error or a silently
  shifted intercept.
- *Fix:* API, additive: `{ intcptPt, pricesPt, totexpPt } =
  quaidsEvalPoint(qOut, prices, totexp, weight=0)`, and rename the point
  argument in the docs to `intcptPt` (with constant). Breaking alternative:
  make the point procedures accept either form.

**U10. Major, API: the core fit does not surface its support tier at runtime.**
- *Evidence:* the exogenous mode prints a warning
  (`src/quaids.src:1353-1358`) and the scenario workflow carries a `tier`
  field and prints it. `quaidsOut`, `quaidsWorkflowOut` and `printQuaids`
  carry no tier (`src/quaids.sdf:32-162,447-581`).
- *What a user hits:* the reliability information lives only in the
  README, never in the output they save or export.
- *Fix:* API, additive: `qOut.tier`/`wfOut.tier`
  (`"Stable"`/`"Experimental"`), printed by `printQuaids`/`ptFromQuaids`.

**E1. Major, examples: example 14's "static LA-AIDS" fit is iterated AIDS.**
- *Evidence:* `examples/14_tvp_aids_estimation.e:76-81` sets `linear = 1`
  but leaves the default `maxiter = 50`, then prints "Static LA-AIDS fit
  converged". `README.md:395` uses `quaidsFit(w, 0, ...)` with an unset
  `aCtl`.
- *What a user hits:* their `H` comes from an Experimental iterated fit
  without their knowing it.
- *Fix:* examples/docs only: add `aCtl.maxiter = 1;` (and set the model
  explicitly in the README TVP snippet).

**D8. Major, docs: Slutzky and TVP pages describe features as missing that ship.**
- *Evidence:* `docs/command-reference/quaidsSlutzky.md:40-43` says
  curvature imposition is "explicitly out of scope" (`quaidsCurvatureFit`
  ships). `docs/COMMAND_REFERENCE.md:75` and
  `docs/command-reference/quaidsTrendFit.md:12,86` call TVP "planned"
  (`quaidsTVPFit` ships).
- *What a user hits:* they conclude the feature is absent and look
  elsewhere.
- *Fix:* docs only: cross-link `quaidsCurvatureFit` and `quaidsTVPFit`.

### Minor

**D9. Minor, docs: stale version strings.**
- *Evidence:* `README.md:35`, `SUPPORT.md:9` ("not supported for `0.1.0`")
  and `SUPPORT.md:69` ("public alpha (`0.1.0`)").
- *Fix:* say "the current release" or 0.7.0.

**D10. Minor, docs: the examples README counts are stale and it points at `CLAUDE.md`.**
- *Evidence:* `examples/README.md:12` ("Examples 01-15 share
  `example_data.src`"; 16 has its own generator), `:35` ("those 13", there
  are 16), `:49` (`CLAUDE.md`).
- *Fix:* correct the counts and drop the `CLAUDE.md` reference.

**D11. Minor, docs: the preflight checklist contradicts section 5.**
- *Evidence:* `docs/DATA_PREPARATION_GUIDE.md:300` ("checked via
  `ivFstat`/`weakIV`") against section 5 ("do not judge instrument strength
  by `ivFstat`").
- *Fix:* say `ivPartialF`/`weakIV`.

**D12. Minor, docs: the include recipe for optional modules differs between pages.**
- *Evidence:* README and USAGE_GUIDE pubtable snippets `#include
  quaids.sdf` first (`README.md:353-356`). `ptFromQuaids.md:51-52` omits
  it, and its Remarks give a third order (`:37-40`). Curvature needs no
  `.sdf` include. TVP needs seven ordered includes (`README.md:381-388`).
- *What a user hits:* copy-paste from one page fails where another works
  (unverified, see S4).
- *Fix:* docs now: one canonical block per module, quoted from
  `public-api.json`'s `setup`. API later: ship one wrapper include per
  module (for example `quaidstvp_all.src`).

**D13. Minor, docs: the command index has names only.**
- *Evidence:* `docs/COMMAND_REFERENCE.md` lists about 80 links without a
  one-line purpose and with no "start here" entry.
- *What a user hits:* the entry point is hard to find. `quaids`,
  `quaidsFit`, `quaidsFull` and three workflows sit side by side.
- *Fix:* docs only: one-line purpose per entry, plus a task-to-procedure
  table at the top (the nine tasks in this audit are a good list).

**D14. Minor, docs: the tier table is too dense for a first read.**
- *Evidence:* `README.md:140-149`. The TVP row is about 350 words with
  dates, gate names and per-`n1` timings. The stability row has CP95
  intervals.
- *Fix:* keep one line per component in the README (tier plus the
  must-check field). Move the evidence to FEATURE_SUPPORT_MATRIX.

**D15. Minor, docs: the README mixes maintainer and user material.**
- *Evidence:* `README.md:62-71` (build from repo) and `:453-484` (Testing:
  maintainer scripts, a `gauss` code fence around a shell command, and a
  "full release gate" that names `run_release_verification.ps1` rather
  than `run_release_gate.ps1`). Installation gives no link to the release
  zip. Citation and References repeat each other (`:492-516`).
- *Fix:* link the GitHub Releases page, move Testing to CONTRIBUTING, and
  deduplicate the references.

**D16. Minor, docs: the elasticity section leads with the deprecated procedure.**
- *Evidence:* `docs/USAGE_GUIDE.md:439` ("`quaidsElas_()` (the low-level
  computation) always accepted...").
- *Fix:* lead with `quaidsElasFit`.

**D17. Minor, docs: welfare units and the LA-AIDS caveat are missing at the point of use.**
- *Evidence:* `quaidsWelfareFit.md:37-40` says "money" but not that money
  is measured at `exp(totexpPt0)` (the geometric mean when the mean of
  logs is used, as in every example). The Stone-index `alpha0` caveat
  appears only for incidence (`DATA_PREPARATION_GUIDE.md` section 9), not on
  `quaidsWelfareFit`.
- *Fix:* add both sentences to the page.

**D18. Minor, docs: the welfare example blames curvature for wrong-signed CV.**
- *Evidence:* `examples/06_welfare_analysis.e:52-61` attributes a
  negative CV under a price increase to Slutzky non-NSD. To first order
  `CV ~ x*w_i*dlnp`, so the sign follows the fitted share, which this
  synthetic data allows to be negative. Unverified, see S6.
- *Fix:* reword after checking.

**D19. Minor, docs: CHANGELOG entries are written in internal codes.**
- *Evidence:* `CHANGELOG.md:12-35` (D-C4.5, O11, O12, F7, F8, T2).
- *Fix:* open each release with a short "For users" paragraph: new
  procedures, changed output, upgrade steps.

**E2. Minor, examples: synthetic examples may fail preflight without saying so.**
- *Evidence:* the example data has negative shares by design
  (`examples/example_data.src:30-48`). Negative shares are a hard preflight
  error (`src/quaidsdiagnostics.src:313-315`). Example 12 prints
  `wfOut.preflightOk` and carries on (`examples/12_applied_workflow.e:50`).
  Unverified, see S3.
- *What a user hits:* they learn to ignore `preflightOk = 0`.
- *Fix:* say so in the example, or make the generators produce valid
  shares.

**E3. Minor, examples: example 00 is the real-data path but is not adaptable as is.**
- *Evidence:* hard-coded `qOut.bS[2:5, .]`/`[6, .]` row slicing
  (`examples/00_real_data_quickstart.e:139-141`) only works for 4 goods
  with no shifters. A plain-text export via `output file` is used instead
  of a real CSV. The comment refers to a nonexistent `#include
  example_data.src above` (`:33`).
- *Fix:* index by `qOut.n`/`qOut.nint`, and add a short "adapt to your
  CSV" block (column lists, logs, normalization).

**E4. Minor, examples: TVP example timings and evidence live in the header.**
- *Evidence:* `examples/14_tvp_aids_estimation.e:27-36`.
- *Fix:* keep a single sentence ("about 4 min for 5 goods; set caps") and
  link the evidence.

**U11. Minor, API: robust procedures return different coefficient bases.**
- *Evidence:* `quaidsRobustFit` returns a reduced `k x n1` basis that
  needs `quaidsRobustCovariance` before post-estimation. The bootstrap
  needs `quaidsRobustBootstrapCovariance`. `quaidsReplicateWeightFit`
  returns the full basis directly (`USAGE_GUIDE.md` replicate section).
- *Fix:* API, additive: add `robustBestB/V` (full basis) to `quaidsRobustOut`
  and `quaidsRobustBootOut`, as the workflow already does.

**U12. Minor, API: the dataframe entry point is a dead end.**
- *Evidence:* `quaidsFull(data, shareVars, priceVars, totexpVar, instrVars,
  extraVars, aCtl)` (`src/quaidsformula.src:60`) has no `weight` and does
  not use names. Its shifter argument comes 6th, where the matrix API has
  it 2nd. There is no dataframe workflow. Post-estimation still needs the
  matrices.
- *Fix:* API, additive: `weight=`, name pass-through, and a
  `quaidsFullData()` that returns the matrices.

**U13. Minor, API: there are two error idioms, and the legacy one is unclear.**
- *Evidence:* `print "ERROR - ..."; stop;` in `src/quaids.src:126-127`,
  `src/quaidsformula.src:65-67` and `src/quaidstests.src:73-75,128-130,207-216`,
  against `errorlog "proc: ..."; end;` elsewhere (96 distinct messages).
  The legacy messages go to stdout without the proc name in a fixed place,
  and recommend `aCtl.homogenous = 0`. `quaidsFit` does not check row
  counts (the TROUBLESHOOTING_GUIDE row "raw GAUSS shape error" depends on
  this).
- *Fix:* API, behavior change (message text only): convert to `errorlog
  "quaidsX: ..."`, recommend `quaidsSetHomogeneity`, and add a row-count
  guard to `quaidsFit`.

**U14. Minor, API: `qOut.endogTest*` is missing for IV fits.**
- *Evidence:* `src/quaids.sdf:150-158` ("IV fits: missing, use
  quaidsExogeneityTest").
- *What a user hits:* in the default mode, where the test matters most,
  the field they find is empty.
- *Fix:* API, additive: fill the fields for IV fits too (the same Wald
  test), or rename them `auxEndogTest*`.

**U15. Minor, API: `quaidsSetHomogeneity` also imposes symmetry.**
- *Evidence:* `quaidsControlCreate.md` table ("impose homogeneity (and
  test/report symmetry)"). `qOut.bestB` is the symmetric fit.
- *Fix:* docs now; later an additive alias such as
  `quaidsSetRestrictions(aCtl, "none"|"homogeneity+symmetry")`.

**U16. Minor, API: weak-IV and endogeneity procedures use different argument conventions.**
- *Evidence:* `quaidsWeakIVFit(intcpt, prices, totexp, instr, ...)` takes no
  `w` and no `aCtl`. The endogeneity output names the robust field
  `robustReason`, while the workflow names it `endogRobustReason`
  (`TROUBLESHOOTING_GUIDE.md` table).
- *Fix:* document the asymmetry; align field names at the next minor
  release.

**U17. Minor, API: curvature and robust entry points differ on whether they take a fit or refit.**
- *Evidence:* `quaidsCurvatureFit(qOut, w, prices, totexp, aCtl)` and
  `quaidsRobustFit(qOut, ...)` take a fit.
  `quaidsCurvatureBootstrapFit(w, intcpt, prices, totexp, instr, aCtl, B,
  seed)` and `quaidsRobustBootstrapFit(..., B, clusterId, seed, weight)`
  refit.
- *Fix:* docs: say per family "takes a fit" or "refits".

### Polish

**P1. Polish, API: three elasticity entry points and an alias.**
- *Evidence:* `quaidsElas` (prints), `quaidsElasFit` and `quaidsElas_`
  (deprecated), plus `getDefaultQuaidsControl`, an alias "named to match
  gauss-qardl" (`src/quaidsutil.src:21-24`).
- *Fix:* mark `quaidsElas` "console convenience" in the index.

**P2. Polish, API: internal procedures are installed without an underscore.**
- *Evidence:* `quaidsScenarioCompare`, `quaidsScenarioReplicateFit`,
  `quaidsScenarioBootstrapFit` and `printQuaidsScenarioCompare` are
  internal (`docs/public-api.json` `internal_procedures`), and 12
  `quaidsIncidenceOut` fields are always empty (`CHANGELOG.md:196-205`).
- *Fix:* prefix them with an underscore, or document them as "preview".

**P3. Polish, docs: pubtable pages talk about qardl.**
- *Evidence:* `ptFromQuaidsFamily.md:32`, `ptFromQuaids.md:28`.
- *Fix:* drop the qardl comparison from user pages.

**P4. Polish, docs: `quaidsElasFit` gives `b` contradictory guidance.**
- *Evidence:* `quaidsElasFit.md:17-21`: "Typically `qOut.bestB`. Do not
  include the `u` block ... extra trailing rows are silently ignored."
- *Fix:* "Pass `qOut.bestB`; trailing `u` rows are ignored."

**P5. Polish, docs: the Quick Start points at a count as if it were text.**
- *Evidence:* `README.md:102` ("see `wfOut.preflightWarnings`"), which is
  a count.
- *Fix:* point to `quaidsPreflight`/`printQuaidsPreflight` for the
  detail.

**P6. Polish, docs: the argument name `intcpt` is a misnomer.**
- *Evidence:* it holds demographic shifters, not intercepts
  (`DATA_PREPARATION_GUIDE.md` section 6).
- *Fix:* say "shifters (`intcpt`)" in prose.

**P7. Polish, examples: comments repeat GAUSS-internal findings.**
- *Evidence:* the 30-line working-directory explanation in
  `examples/00_real_data_quickstart.e:29-40` and `examples/README.md:30-43`.
- *Fix:* one sentence each.

**P8. Polish, docs: the struct definitions shipped to users cite internal history.**
- *Evidence:* `src/quaids.sdf` comments reference "Milestone N" and
  `GOLD_STANDARD_TODO.md`.
- *Fix:* replace with one-line field meanings.

## Ranked fix list and proposed stages

Docs-only stages can land in a 0.7.x patch (no version bump under the
project's own policy). API stages need a version bump. Breaking items need a
CHANGELOG "Changed/Deprecated" entry under the 0.x policy (`README.md:259-272`).

### Stage A: docs correctness (docs-only, effort S)
Fixes text that is wrong or contradicts the code, in rank order:
1. D1 (docs half): set `aCtl.linear = 1` in every LA-AIDS snippet
   (USAGE_GUIDE 161/529, METHODOLOGY 49-50, quaidsControlCreate Remarks,
   tier tables).
2. D5: describe the mean-share Stone index.
3. D3: one consistent sentence on survey-design scope.
4. D4: rewrite the robust-vs-bootstrap recommendation.
5. D8: fix the "out of scope" and "planned" text on the Slutzky and TVP
   pages.
6. E1: add `maxiter = 1` to example 14 and the README TVP snippet.
7. D9, D10, D11, D16, D17, P4, P5.

### Stage B: onboarding and examples (docs/examples-only, effort M)
1. D2: replace `aCtl.homogenous` assignments with the setter across docs
   and examples (mechanical, about 55 sites).
2. D7: switch examples 01-13 to LA-AIDS by default, with one explicit
   QUAIDS section that shows the checks. Also U5 (docs half): set the model
   explicitly in every bare-default snippet.
3. D6: remove `CLAUDE.md`/`dev/` dependencies, move the tsmt/`GAUSS26_CFG`
   workaround into TROUBLESHOOTING, and use absolute links.
4. D13 + D14 + D15: task-to-procedure table and one-liners in
   COMMAND_REFERENCE, a one-line-per-row README tier table, and a link to
   the releases page.
5. E2, E3, E4, D12, D18 (after S6 is checked), D19, P3, P6, P7, P8.

### Stage C: additive API (non-breaking, minor version, effort M)
1. U2 `printQuaidsWorkflow`.
2. U9 `quaidsEvalPoint`.
3. U6 `quaidsSlutzkyFit` with SEs.
4. U3 names: new name fields plus a `quaidsSetNames()` setter, and
   `quaidsFull` passing column names through.
5. U4 pubtable: an `seType`/`v` option, a convergence guard, and incidence
   and welfare adapters.
6. U10 `tier` field.
7. U11 full-basis robust fields.
8. U14 endogeneity test fields on IV fits.
9. U12 `weight=` on `quaidsFull`.

### Stage D: behavior changes (0.x minor with CHANGELOG "Changed", effort S)
1. D1 (API half): honest model label, or rejection, for `linear = 0,
   maxiter = 1`.
2. U8: weight and row-count consistency guard in `quaidsRobustFit`.
3. U13: convert the legacy `print`+`stop` errors to `errorlog`, and add a
   `quaidsFit` row-count guard.

### Stage E: renames and defaults (breaking, deprecate in 0.8 and remove at 1.0, effort M)
1. U1: rename `quaidsWorkflowScenarioFit`, keeping a deprecated alias.
2. U7: keyword-only `weight=`/`clusterId=` everywhere (accept the
   positional form during 0.x), and default the cluster to `des.psu` in the
   scenario workflow.
3. U5: change the `quaidsControlCreate()` default to LA-AIDS (announce
   one minor release ahead), or add a `model=` argument.
4. U3 (if the `othnam` type is changed rather than adding fields), U15
   restrictions alias, U16 field-name alignment, P1/P2 namespace cleanup.

## Statements to verify with a GAUSS run

These are read from code or docs but not executed. A later run should
confirm or refute each.

- **S1 (D1).** `linear = 0, maxiter = 1` produces an extra `lambda` row in
  `qOut.bestB` (`rows` differ from `linear = 1, maxiter = 1`) while
  `qOut.model == "LA-AIDS"`. Run the USAGE_GUIDE VAT snippet as written.
- **S2 (U3).** `aCtl.othnam = "Food"$|"Housing"...;` and `aCtl.othnam =
  0$+...` both fail (`G0071`) on the `string`-typed field, so there is no
  working way to name goods in `quaidsFit` output.
- **S3 (E2).** `examples/03` and `examples/12` on `quaidsExampleData(3000,
  204)` report negative shares, so `pOut.ok = 0` / `wfOut.preflightOk = 0`.
- **S4 (D12).** `ptFromQuaids.md`'s example (`library pubtable, quaids;
  #include pubtable_quaids.src` without `#include quaids.sdf`) compiles and
  returns a table under `library`-only loading.
- **S5 (U4).** `ptFromQuaids(qEx)` on an exogenous-mode fit (`unam = 0`,
  no `u` row) fails or mislabels rows because of the name/row count
  mismatch in `ptModelFromQuaids`.
- **S6 (D18).** In example 06 any negative CV under the Housing price
  increase coincides with a negative fitted Housing share at the mean, not
  with an NSD failure.
- **S7 (E1).** Example 14's static fit reports `qOut.model == "AIDS"` and
  `iterations > 1`.
- **S8 (U8).** `quaidsRobustFit` on a weighted `qOut` without `weight=`
  returns SEs different from the weighted call, with no message.
- **S9 (U13).** `quaidsFit` with `rows(totexp) /= rows(w)` fails with a
  raw GAUSS error rather than a named guard.
- **S10 (D5).** The LA-AIDS coefficients change if the Stone index is
  rebuilt from per-observation shares (a quick confirmation that the doc
  wording matters for replication).

## Already known in dev/ (checked after the walkthrough)

- The `quaidsControl.othnam` string-type problem is recorded for the TVP
  control only (`dev/GOLD_STANDARD_TODO.md:3936-3942`). It has not been
  fixed or documented for the core struct.
- The mean-share Stone index is stated in a dev protocol
  (`dev/DC2_ENDOGENEITY_SIZE_POWER_PROTOCOL.md:289`), not in the user notes.
- The QUAIDS default is a known, deliberate 0.x compatibility choice
  (documented in `quaidsControlCreate.md`). The audit asks only for
  point-of-use mitigation and a deprecation path.
- No dev document found covering D1, U1, U2, U6, U7, U8 or U9.
