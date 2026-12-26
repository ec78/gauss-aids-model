# Distributional scenario engine (household welfare and incidence): design

Status: **owner decisions taken** (2026-12-23; section 12 Q1-Q9 all
accepted as recommended, binding for D-C4.3 onwards). Awaiting owner
approval of this PR. Roadmap stage **D-C4.1**
(`dev/ROADMAP.md`, workstream D, item C4). Design only: no `src/`, test,
public API or version change is made by this document. It plans work and
makes no claim about shipped behaviour.

Inputs: `dev/ROADMAP.md` sections 2.0, D and the 0.7.0 sequence; research
report `dev/research/MODELLING_EXPANSIONS_RESEARCH.md` section C4 and
"Considered and not ranked" (strata/FPC); the D-C2.1 design
`dev/EXOGENOUS_EXPENDITURE_MODE_DESIGN.md` (exogenous mode, decided
2026-12-23, implemented in D-C2.3 and merged to master); the 0.6.1
robust-covariance fix (CHANGELOG 0.6.1); owner decision **O5** (no Stata licence; references come from
published tables, R or other open software).

## 1. Scope and claims

D-C4 turns the library's single-point exact welfare calculation into a
household-level, survey-weighted policy tool. The first public slice
(0.7.0) adds:

1. **Household-level exact CV/EV.** Exact compensating and equivalent
   variation for every household in a sample, each at its own
   demographics, base prices and total expenditure, from any fitted
   LA-AIDS, iterated AIDS or QUAIDS coefficient matrix.
2. **Scenario builders.** Price scenarios (log-price changes, common or
   household-specific) and tax/subsidy scenarios (ad valorem and specific,
   with a pass-through rate) converted into new household prices.
3. **First- and second-order approximations next to the exact values**:
   the Laspeyres (first-order) loss and the Banks-Blundell-Lewbel (1996)
   second-order approximation, per household.
4. **Survey-weighted aggregation and incidence tables** by caller-supplied
   groups (region, household type) or by weighted quantile groups
   (income/expenditure deciles), with population totals, weighted means
   and welfare loss as a share of expenditure.
5. **Uncertainty**, reported by component: parameter uncertainty (delta
   method under any supplied covariance), design uncertainty of the
   aggregation given the parameters (Taylor linearization **with strata,
   PSU and finite-population correction**), and a full refit-and-
   reaggregate replicate-weight or cluster-bootstrap variance.
6. **Multi-scenario comparison** and `pubtable` export.

It does **not** claim:
- that the welfare numbers are reliable where the underlying estimator is
  not. Iterated AIDS and QUAIDS stay **Experimental** (roadmap 1.2); the
  scenario engine inherits their tier and prints it;
- general-equilibrium, behavioural-tax-incidence or producer-side effects.
  Prices are moved exogenously; pass-through is a caller assumption;
- regularity of the fitted expenditure function at every household. The
  engine flags households where it is violated but does not impose it;
- coverage of any reported interval. No coverage study is planned in
  D-C4 (section 7.4); SEs are labelled by component and method;
- equivalence-scale or demographic-scaling welfare (item C3, after C1).
  Demographics enter only as the shipped `intcpt` translation.

Because no reliability or coverage claim is made, **no frozen protocol
(D-x.2) is needed** for the first slice: every check in section 7 is an
exact identity or an external numerical reference with a fixed tolerance,
not a statistical claim. If the owner later wants a coverage claim for the
aggregate SEs, that is a new D-C4.2 protocol (Q8: decided later, after D-C1, LA-AIDS first).

## 2. Current state (what exists, what GAUSS 26 already provides)

### 2.1 In this repository (reused, not rebuilt)

| Piece | Where | What the engine takes from it |
| --- | --- | --- |
| Exact CV/EV closed form | `_quaidsWelfareCVEV()` in `src/quaidswelfare.src` | The formula, verified two ways in Milestone 11 (Shephard's lemma reproduces the share equation; `lambda = 0` gives the AIDS form). Point inputs only: one household per call. |
| Exact CV/EV with delta-method SE | `quaidsWelfareFit(b, v, intcpt, p0, p1, x0, aCtl)` | The numerical-Jacobian delta method (same step rule as `quaidsElasFit()`). |
| One scenario at one point | `quaidsWorkflowScenarioFit()` (`src/quaidsworkflow.src`) | The `postValid` gate and the plain/robust SE pair pattern. |
| Predicted shares | `_quaidsSharesAt()` (`src/quaidsshares.src`) | Base shares `w0` for the first-order approximation and the share-validity flag. |
| Elasticities | `_quaidsElas()` (`src/quaidselas.src`) | Compensated elasticities for the second-order approximation. |
| Estimator sampling weights | `quaidsFit(..., weight)` (Milestone 26; first stage also weighted) | Weighted fit for the base parameters. |
| Survey evaluation point | `quaidsSurveyWorkflowFit()` (`src/quaidssurvey.src`) | Validation messages for `weight`. |
| Replicate-weight refits | `_quaidsReplicateOneRep()` and `quaidsReplicateWeightFit()` (`src/quaidsreplicate.src`) | The trapped refit with the `effN` pre-check (avoids the untrappable G0058 crash) and the `V = sum_r c_r (theta_r - theta)^2` form. |
| Cluster bootstrap | `quaidsRobustBootstrapFit()` (`src/quaidsrobust.src`) | The cluster-resampling scheme, seed handling and failure bookkeeping. |
| Robust/bootstrap covariance in full basis | `quaidsRobustCovariance()`, `quaidsRobustBootstrapCovariance()` | `v` inputs for the delta method. Robust covariance as fixed in 0.6.1 (section 5). |
| TVP coefficients | `quaidsTVPOut.bFinal`, `quaidsTVPStateToFullB()` | Point coefficients for TVP scenarios (no covariance exists). |
| `pubtable` adapter | `src/pubtable_quaids.src` (optional module) | `ptModelCreate`/`ptModelTable` pattern of `ptTablesFromQuaidsWorkflow()`. |

What is missing: vectorization over households, scenario construction,
the two approximations, weighted grouping and aggregation, design-based
(strata/PSU/FPC) variance, and refit-and-reaggregate replication. None of
the existing procedures records *which* replicate or bootstrap draw
produced a stored coefficient vector (`quaidsReplicateOut.bReplicate`
drops failed replicates without an index; `quaidsRobustBootOut.bBoot` is
in the reduced basis and does not store the draw), so neither output can
be re-aggregated after the fact. The engine therefore runs its own loop
around the existing private refit helper (section 4.5).

### 2.2 What GAUSS 26 provides (checked in `C:\gauss26\src`, 26.1.4)

| Need | GAUSS 26 | Decision |
| --- | --- | --- |
| Group aggregation | `aggregate(X, method, id_cols)` (`aggregate.src`): dataframe, methods mean/median/sum/sd/variance; **unweighted**. | Use `aggregate(..., "sum", ...)` on `weight .* value` and on `weight` to get weighted totals and ratio means. No new aggregation code beyond the ratio. |
| Quantiles | `quantile()`/`quantiled()` (`quantile.src`): **unweighted** only. | Weighted quantile cut points (deciles) need a ~20-line helper (sort, cumulative weight share). Not provided by GAUSS. |
| Sorting/unique/indexing | `sortc`, `sortind`, `unique`, `indnv`, `counts` | Used as is. |
| Numerical derivatives | `gradmt` | Not needed: the existing step rule from `quaidsWelfareFit()` is reused so plain and household SEs agree. |
| Survey design variance (strata, PSU, FPC) | **Not provided**: no strata or finite-population routine in core `src` (searched for `strata`, `fpc`, `finite population`). | Implement the standard stratified-cluster linearization variance (section 3.5). Small. |
| Random draws for the bootstrap | `rndu()` with `ceil(rndu(G,1)*G)` cluster draws, as `quaidsRobustBootstrapFit()` already does | Reused with the same seeding convention. |

Nothing in the installed add-on packages (`cmlmt`, `tsmt`, `sslib`,
`gml`, ...) offers survey-design variance or welfare incidence.

## 3. Method

Notation follows `docs/METHODOLOGY_NOTES.md` ("Welfare Measures"). For
household `h` with intercept shifters `z_h` (with the leading constant),
base log prices `p0_h` (absolute), new log prices `p1_h`, log total
expenditure `ln x_h`:

```
ln V(x,p) = 1 / ( b(p)/(ln x - a(p)) + lambda(p) )
ln e(u,p) = a(p) + b(p) / ( 1/u - lambda(p) )
CV_h = e(p1_h, u0_h) - x_h ,  EV_h = x_h - e(p0_h, u1_h)
```

with `a(p)` including the demographic translation `z_h' alpha p` exactly as
`_quaidsWelfareCVEV()` does. Sign convention unchanged: positive = loss.

### 3.1 Household vectorization

A private `_quaidsWelfareCVEVRows(b, nint, n, alpha0, Z, P0, P1, lnx,
linear)` evaluates the same formula for `H` rows at once (element-wise
operations on `H x 1` vectors; `Z` is `H x (1+nint)`, `P0`/`P1` are
`H x n`). It is a new sibling, not an edit to `quaidswelfare.src`. Its
first test (section 7, check I1) is that row `h` equals
`_quaidsWelfareCVEV()` on that row to machine precision.

**Validity flags per household** (never silent drops):
- `ln x_h - a(p0_h)` with `|.| < 1e-10`, or a QUAIDS denominator
  `1/u - lambda(p)` with `|.| < 1e-10` (division blow-up);
- non-finite `CV`/`EV`;
- predicted base shares outside `[0, 1]` (the fitted demand is outside
  its economic domain at that household);
- optional (`checkCurvature = 1`): the Slutsky matrix at the household is
  not negative semi-definite (reuses the `quaidsSlutzky()` computation in a
  silent private form; off by default because it is `O(H n^3)`).

Invalid households get missing values, are counted (`nInvalid`, by
reason), and are **excluded from aggregates with the excluded weight
share reported** per group. The caller may instead request a hard stop
(`onInvalid = "error"`).

### 3.2 Scenarios

Every scenario is a map from `p0_h` to `p1_h`; the engine only ever sees
`P1`. Builders (pure, no estimation):

| Builder | `p1_h` | Notes |
| --- | --- | --- |
| Price, common | `p0_h + d` (`d` is `1 x n` log change) | Most common case. |
| Price, household-specific | `p0_h + D_h` (`D` is `H x n`) | Regional shocks. |
| Ad valorem tax/subsidy | `p0_h + rho .* ( ln(1+t1) - ln(1+t0) )` | `t0`, `t1` rates `1 x n` (or `H x n`); `rho` pass-through in `[0, 1]`, default 1; subsidies are negative rates, `t > -1` required. Prices `p0` are tax-inclusive at rate `t0`. |
| Specific (per-unit) tax | `ln( exp(p0_h) + rho .* (tau1 - tau0) )` | Needs price **levels**, so `p0` must be in the units the tax is levied in; guard: new price must stay positive. |

Revenue: for tax scenarios the engine also reports, per household, the
change in tax paid at the new Marshallian demand,
`R_h = sum_i t1_i/(1+t1_i) w_i(p1_h, x_h) x_h - sum_i t0_i/(1+t0_i) w_i(p0_h, x_h) x_h`
(ad valorem; analogous for specific taxes with `q_i = w_i x / P_i`), so the
excess burden `CV_h - R_h` (Hicksian-loss-minus-revenue convention of
Deaton-Muellbauer) can be tabulated. Revenue uses the fitted Marshallian
shares (`_quaidsSharesAt` row form) with nominal expenditure fixed; this
is a partial-equilibrium accounting identity, stated as such.

### 3.3 Approximations next to the exact values

With `r_h = exp(p1_h - p0_h) - 1` (proportional price change) and base
shares `w0_h`:

- **First order (Laspeyres / Stone):** `CV1_h = x_h * w0_h' r_h`.
- **Second order (Banks-Blundell-Lewbel 1996):**
  `CV2_h = x_h * ( w0_h' r_h + 0.5 * sum_ij w0_hi * Ec_hij * r_hi * r_hj )`
  where `Ec_h` is the compensated (Hicksian) price-elasticity matrix at the
  household's base point, from the existing `_quaidsElas()` (one call per
  household; vectorizing it is an implementation-stage optimization only
  if timing requires).

Reported per household and in every incidence table as "exact", "first
order", "second order", plus the gaps. The point of C4 for applied users
is exactly the BBL question: how far are the cheap approximations from the
exact value, and does the gap differ across the distribution.

### 3.4 Grouping and aggregation

Inputs: survey weight `s_h` (population expansion weight), group codes
`g_h` (any integer coding), and optionally a ranking variable for
quantile groups.

- **Quantile groups.** `quaidsWeightedQuantileGroups(y, weight, k)` gives
  groups `1..k` with (approximately) equal weight shares by `y` (usually
  `x_h`, total expenditure; a per-capita or equivalized `y` is the caller's
  choice until C3). Cut points come from the weighted empirical CDF; ties
  at a cut point stay in the lower group; the realised weight share per
  group is reported. Cut points are **fixed at the full-sample values** in
  every replicate/bootstrap draw (standard incidence-table practice; the
  variance therefore treats group membership as given; Q4, decided).
- **Statistics per group and overall** (exact, first-, second-order, and
  revenue where available):
  - population count `N_g = sum s_h`, sample count `n_g`;
  - total loss `T_g = sum s_h CV_h` (money);
  - mean loss `T_g / N_g`;
  - **loss as a share of expenditure, ratio of totals**
    `sum s_h CV_h / sum s_h x_h` (the headline incidence measure);
  - mean of household ratios `sum s_h (CV_h/x_h) / N_g` (secondary);
  - share of the total loss borne by the group `T_g / T`;
  - the same for EV, and the excluded (invalid) weight share.
- Ratio and mean estimators are computed from `aggregate()` group sums.

**Identity built into the output:** `sum_g T_g = T` exactly (groups
partition the valid sample), checked in tests (I3).

### 3.5 Uncertainty (three components, reported separately)

Each aggregate `theta` (a group total, mean or ratio) depends on the
parameters `b` and on which households were sampled.

**(a) Parameter uncertainty, `seParam`.** Delta method with the numerical
Jacobian `d theta / d vec(b)` (same perturbation rule as
`quaidsWelfareFit()`; one vectorized household pass per coefficient, so
cost is `K` passes over `H` rows, `K = rows(b)*cols(b)`), and any supplied
`v`: `qOut.bestV`, the expanded robust or bootstrap covariance, or
`quaidsReplicateOut.v`. Sampling of households is ignored (weights and
households held fixed). `v = 0` (for example TVP) gives missing `seParam`,
not zero.

**(b) Design uncertainty given `b`, `seDesign`.** Taylor linearization of
the weighted total/ratio with the standard stratified multi-stage
with-replacement-at-first-stage estimator, plus FPC:

```
z_h = s_h * (linearized value; CV_h for totals,
       (CV_h - R x_h)/X for the ratio R = T/X, (CV_h - m)/N for means)
z_hc = sum of z_h over PSU c in stratum s (domain: z_h = 0 outside group g)
V = sum_s (1 - f_s) * n_s/(n_s - 1) * sum_c (z_sc - zbar_s)^2
```

with `n_s` PSUs in stratum `s` and `f_s` the first-stage sampling fraction
(`fpc` given as a fraction or as the stratum PSU population count;
`f_s = 0` when absent). Singleton-PSU strata: error by default, with
`singletonPSU = "certainty"` (contributes 0) or `"centered"` (deviation
from the grand mean), mirroring the common R `survey` options (Q5, decided).
Domains (groups) are handled by zeroing, not subsetting, so the PSU and
stratum counts stay those of the full design. This is the "strata/FPC if
small" bundle: it is self-contained (~80 lines) and touches no existing
procedure. It does **not** add strata/FPC to the parameter covariance
(`quaidsRobustFit()`), which would mean an edit to shipped inference code
and a stacked-estimating-equation treatment; that stays open (section 10).

**(c) Full variance by refit and reaggregation, `seRep`.**
- **Replicate weights:** for each replicate column `r`, refit `b_r` with
  `quaidsFit(..., weight = repW[., r])`, recompute every household value
  under `b_r`, reaggregate with `repW[., r]` as the expansion weight, and
  form `V = sum_r c_r (theta_r - theta)^2` (the formula of
  `quaidsReplicateWeightFit()`, with its caller-supplied scale factors).
  This captures parameter and design uncertainty jointly, including the
  covariance between them, and design features (strata, FPC) are whatever
  the survey's replicate weights and scale factors encode.
- **Cluster bootstrap:** draw PSUs with replacement (within strata if
  `strata` is given), express each draw as a **frequency-weight replicate**
  `s_h * m_c(h)` (multiplicity of the household's PSU), then run the same
  refit-and-reaggregate loop with `c_r = 1/(B-1)` and percentile intervals.
  This reuses one loop for both methods. The frequency-weight equivalence
  of `quaidsFit()` (weighted fit equals duplicated-row fit, including the
  weighted first stage) is **verified in D-C4.3 before relying on it**
  (check I7); if it fails, the bootstrap resamples rows explicitly.
- Failed refits are dropped and counted exactly as in
  `quaidsReplicateWeightFit()`; `nCompleted` and the replicate indices used
  are stored, and the output carries a warning if more than 10% failed.

**Reporting.** `seParam` and `seDesign` are reported side by side; no
combined "total" SE is computed from them, because their covariance
(same sample estimates both) is not zero in general. `seRep`, when run, is
the recommended full SE. (Q3, decided: no combined
`sqrt(seParam^2 + seDesign^2)` is shown, not even labelled as an
approximation.)

## 4. Public API

All new procedures go in a **new file `src/quaidsscenario.src`**, which
also defines its own structs (the `quaidsstability.src` precedent), so
`src/quaids.sdf` and every file covered by a freeze manifest is untouched.
The file is added to `package.json`'s `src` array **after
`quaidsreplicate.src`** (it calls procedures from `quaidswelfare.src`,
`quaidsshares.src`, `quaidselas.src`, `quaidsrobust.src` and
`quaidsreplicate.src`). No new package dependency. Callers that use
`library quaids;` reference the structs via the file's own
`#include`-guarded definitions, verified under `library` in D-C4.3 (the
CLAUDE.md `.sdf`/lazy-loading gotcha).

`quaidsFit()` is not changed. `quaidswelfare.src`, `quaidsreplicate.src`
and `quaidsrobust.src` are not changed; their private helpers are called.

### 4.1 Scenario specification

```
sc = quaidsScenarioPrice("Food +10%", dlnp);                     // 1 x n or H x n
sc = quaidsScenarioAdValorem("VAT 20% on food", t0, t1, rho=1);  // rates 1 x n or H x n
sc = quaidsScenarioSpecific("Sugar tax", tau0, tau1, rho=1);      // per-unit, price levels
P1 = quaidsScenarioApply(sc, P0);                                 // H x n new log prices
```

`struct quaidsScenario`: `name` (string), `kind` (`"price"`,
`"advalorem"`, `"specific"`), `dlnp`, `t0`, `t1`, `tau0`, `tau1`, `rho`.
Builders validate dimensions and domains (`t > -1`, `0 <= rho <= 1`,
positive new prices) and fail with a clear message.

### 4.2 Household welfare

```
struct quaidsHHWelfareOut hw;
hw = quaidsHouseholdWelfareFit(b, intcpt, P0, sc, totexp, aCtl, onInvalid="flag", checkCurvature=0);
```

- `b`: coefficient matrix in the `bestB` layout (with or without the `u`
  row(s), so exogenous-mode fits work unchanged; section 5).
- `intcpt`: `H x nint` shifters **without** the constant, or scalar `0`.
  This is the estimation-sample convention of `quaidsFit()` (the
  procedure adds the constant), deliberately not the point convention of
  `quaidsWelfareFit()`/`quaidsElasFit()` (a single row *with* the
  constant), because the caller passes the survey matrix itself.
- `P0`: `H x n` absolute log base prices; a `1 x n` row is broadcast.
- `sc`: a `struct quaidsScenario`, or an `H x n` matrix taken as `P1`.
- `totexp`: `H x 1` log total expenditure.
- No `v` here: household-level SEs are not computed (an `H x H`
  covariance is rarely needed and expensive). Uncertainty is attached to
  aggregates (4.3).

`struct quaidsHHWelfareOut` fields: `n`, `nint`, `nobs` (`H`), `model`
(string, from `aCtl`), `scenarioName`, `cv`, `ev`, `cvShare`
(`CV/x`), `evShare`, `cv1` (first order), `cv2` (second order), `revenue`
(missing for price scenarios), `excessBurden`, `u0`, `u1`, `w0`
(`H x n` base shares), `valid` (`H x 1`), `invalidReason` (`H x 1` code:
0 ok, 1 domain, 2 non-finite, 3 shares out of `[0,1]`, 4 curvature),
`nInvalid`, `P1`.

### 4.3 Aggregation and incidence

```
grp = quaidsWeightedQuantileGroups(exp(totexp), weight, 10);   // deciles
des = quaidsSurveyDesignCreate(weight);                       // strata/psu/fpc optional
des.strata = strata; des.psu = psu; des.fpc = fpc;
struct quaidsIncidenceOut inc;
inc = quaidsWelfareIncidence(hw, des, grp);                    // seDesign only
inc = quaidsWelfareIncidenceFit(b, v, intcpt, P0, sc, totexp, aCtl, des, grp);  // seParam and seDesign
call printQuaidsIncidence(inc);
```

- `struct quaidsSurveyDesign`: `weight` (`H x 1`, required, positive),
  `strata` (`H x 1` codes or 0), `psu` (`H x 1` codes or 0 = each
  household its own PSU), `fpc` (0, a per-household stratum sampling
  fraction, or a stratum PSU population count; disambiguated by value
  range with a guard), `singletonPSU` (`"error"` default).
- `quaidsWelfareIncidence()` aggregates an existing `hw` and computes
  `seDesign` only. `quaidsWelfareIncidenceFit()` evaluates `hw` itself and
  also computes `seParam` by re-evaluating every household under perturbed
  `b`; it is two procedures rather than keyword defaults because a
  `struct quaidsControl` argument cannot take a keyword default. Any
  keyword-defaulted signature is written on one line (the `build_lcg.ps1`
  catalog rule in CLAUDE.md).

`struct quaidsIncidenceOut` (`G` groups plus one "All" row, so `G+1`
rows): `groupCode`, `groupLabel` (legacy character matrix), `nSample`,
`popWeight`, `weightShare`, `excludedWeightShare`, and for each of
`cv`, `ev`, `cv1`, `cv2` and (tax scenarios) `revenue`, `excessBurden`:
`<m>Total`, `<m>Mean`, `<m>Ratio` (ratio of totals to expenditure),
`<m>MeanRatio`, `<m>LossShare`, each with `<m>...SeParam` and
`<m>...SeDesign` for the exact CV and EV statistics (approximations get
point values only in 0.7.0). Plus `designStrata`, `designPSU`,
`designFPC` flags, `seParamSource` (string: `"bestV"`, `"robust"`,
`"bootstrap"`, `"replicate"`, `"none"`; declared by the caller through a
`vSource="bestV"` keyword on `quaidsWelfareIncidenceFit()`, since the
covariance matrix itself does not say where it came from), and
`model`/`scenarioName` echoes. Field names are finalised in D-C4.3 against
`verify_public_api.ps1`.

### 4.4 Multi-scenario comparison

```
inc = quaidsScenarioCompare(b, v, intcpt, P0, totexp, aCtl, scList, des, grp);
```

`scList` is a struct array of `quaidsScenario` (GAUSS struct arrays, the
`ptTable` precedent). Returns a struct array of `quaidsIncidenceOut`, one
per scenario, plus `printQuaidsScenarioCompare()` printing one compact
table per statistic with scenarios as columns.

### 4.5 Full replication (refit and reaggregate)

```
rep = quaidsScenarioReplicateFit(w, intcpt, prices, totexp, instr, aCtl, sc, P0, grp, des, replicateWeights, scaleFactor, method="custom");
boot = quaidsScenarioBootstrapFit(w, intcpt, prices, totexp, instr, aCtl, sc, P0, grp, des, B, seed=0);
```

- Both return a `quaidsIncidenceOut` whose point values come from the
  full-sample fit and whose `<m>...SeRep` fields (plus `ciLow`/`ciHigh`
  for the bootstrap, percentile) are filled; `nRequested`, `nCompleted`,
  `nFailed`, `repUsed` (indices) are recorded.
- The refit uses `_quaidsReplicateOneRep()` unchanged, so the `effN`
  pre-check and trap idiom are inherited.
- `prices` (estimation sample) and `P0` (scenario base prices) are
  separate arguments because a scenario is often evaluated on the
  estimation sample's own prices but need not be; when the welfare sample
  is the estimation sample, rows must align (guard: `rows(P0) ==
  rows(w)` for replication, since the same replicate weight column
  drives both the refit and the reaggregation).

### 4.6 Workflow entry point

```
wfOut = quaidsWorkflowScenarioFit(...)   // unchanged, single point
scOut = quaidsScenarioWorkflowFit(w, intcpt, prices, totexp, instr, aCtl, sc, des, grp, clusterId=0);
```

`quaidsScenarioWorkflowFit()` runs `quaidsWorkflowFit()` with
`des.weight` as the estimator weight, refuses to continue if
`postValid /= 1` (non-converged fit), evaluates `hw` on the sample, and
returns a `struct quaidsScenarioWorkflowOut` holding the workflow summary
fields it needs (`model`, `converged`, `stabilityStatus`,
`stabilityLabel`), `hw` and `inc` (both `seParam` from `bestV` and, when
`clusterId` is given, from the robust covariance). It prints nothing;
`printQuaidsScenarioWorkflow()` prints the model tier banner
("Experimental" for iterated AIDS/QUAIDS) above the incidence table.

## 5. Interaction with existing features

| Feature | Behaviour | Note |
| --- | --- | --- |
| **LA-AIDS** (`maxiter = 1`, Stone index) | Same treatment as the shipped `quaidsWelfareFit()`: the fitted `alpha`, `gamma`, `beta` are plugged into the exact AIDS expenditure function with the translog `a(p)` and `aCtl.alpha0`. | This is the standard applied practice but is internally inconsistent with Stone-index estimation; documented, as it already is for `quaidsWelfareFit()`. CV depends on `alpha0` only through `a(p0)` scaled by `b(p1)/b(p0) - 1`; a test reports the sensitivity (T5). |
| **Iterated AIDS** | Exact, Experimental tier inherited. | Workflow entry point refuses non-converged fits; direct callers get the tier in the printed banner. |
| **QUAIDS** | Exact, Experimental. Domain flags matter most here (the `1/u - lambda(p)` denominator). | Second-order approximation uses QUAIDS compensated elasticities. |
| **Exogenous mode (D-C2)** | `bestB` has no `u` row (`nu = 0`). The welfare formula reads only the intercept, gamma, beta and lambda rows, indexing from the top, so it works unchanged; the delta-method Jacobian loops over all rows of `b` whichever layout. | D-C2.3 is merged, so tests run on IV and exogenous fits from D-C4.3 (T9). The refitting procedures pass `aCtl` through, so exogenous mode reaches them. They follow D-C2.3's "warn once per top-level call" rule the way `quaidsReplicateWeightFit()` does: the base fit warns and runs the endogeneity test, and each refit uses a copy of `aCtl` with the private `_exogInner = 1` (no warning, no auxiliary IV fit). The effective-sample pre-check counts `nu = 0` design columns, as `quaidsReplicateWeightFit()` now does. |
| **TVP-AIDS** | `quaidsTVPOut.bFinal` (`(n+2) x n`: intercept, absolute-price gamma, beta; Stone-index LA-AIDS, no shifters) can be passed as `b` with `aCtl.linear = 1`, `intcpt = 0`. Period-`t` coefficients come from `quaidsTVPStateToFullB()` on a column of the smoothed (or filtered) state. | Point values only: TVP has no coefficient covariance (C5/T4), so `seParam` is missing and replication is not offered for TVP. A helper `quaidsTVPScenarioB(tvpOut, t)` is a D-C4.5 candidate, not in the first slice (Q6, decided). TVP's `alpha0` convention must be checked against `aCtl.alpha0` in D-C4.3 before any TVP example is published. |
| **Robust / bootstrap covariance** | Pass `quaidsRobustCovariance()` or `quaidsRobustBootstrapCovariance()` output as `v`. | `seParamSource` records the caller's declaration. Robust `v` is valid only from **0.6.1**: up to 0.6.0 `quaidsRobustFit()` returned about `T` times the covariance (SE about `sqrt(T)` too large), plus three smaller defects (CHANGELOG 0.6.1). The engine ships after 0.6.1, so it always uses the fixed covariance; the docs warn not to reuse robust `v` saved from 0.6.0 or earlier. Bootstrap and replicate-weight covariances were not affected. |
| **Replicate weights** (`quaidsReplicateWeightFit`) | Its `rOut.v` can be used as `v` (parameter-only); the full refit-and-reaggregate is `quaidsScenarioReplicateFit()`. | Documentation explains the difference. |
| **Curvature** (`quaidsCurvatureFit`) | Its coefficients can be passed as `b`; curvature-imposed fits should show fewer curvature flags. | Optional module; no dependency added. |
| **Zero-share correction** (`quaidsZeroFit`) | Not supported in the first slice: its shares include a CDF/PDF correction, so the expenditure function above is not the model's. | Guard by documentation; a `quaidsZeroOut` cannot be passed by type anyway (the engine takes `b`). |
| **Demographics (C3)** | `intcpt` translation only. Equivalence-scale welfare (per adult equivalent) is a C3 follow-up. | The ranking variable for quantile groups is caller-chosen. |
| **`quaidsFull` (dataframe entry)** | Not extended in 0.7.0. | Possible formula entry later. |

## 6. Version impact

**0.7.0**, together with D-C2 (roadmap sequence): new public procedures,
new structs, no change to any existing signature or output. The first
public slice is sections 4.1-4.3 and 4.6 (household CV/EV, scenarios,
approximations, aggregation with `seParam` and `seDesign` including
strata/FPC). Sections 4.4 (comparison) and 4.5 (replication) are in 0.7.0
if D-C4.3 finishes them in time, otherwise 0.7.x/0.8.0 (Q1, decided). CHANGELOG
"Added" entries; `package.json` version bump and `src` array entry;
`docs/public-api.json` additions. No freeze manifest covers the new file.

## 7. Validation plan

CLAUDE.md requires two independent checks for new estimation logic: (1) a
synthetic fixture with a known true answer and (2) a cross-implementation
check or an internal-consistency check against an already-correct sibling.
No Stata is used (O5). No published incidence table with open microdata
was found (Banks-Blundell-Lewbel 1996 uses UK FES microdata that are not
openly redistributable), so no published-table check is claimed; this is
stated in the docs.

### 7.1 Check 1: synthetic fixtures with a known exact answer

New fixture `quaidsScenarioFixture()` in `tests/quaidsfixtures.src`: a
synthetic household sample (`H` about 2,000, `n = 4`, two shifters,
regional price variation) generated from **known true parameters**, with
strata, PSUs, an FPC and survey weights, plus a noiseless variant.

- **K1 Cobb-Douglas closed form.** `gamma = 0`, `beta = 0`, `lambda = 0`:
  `CV_h = x_h (exp(alpha_h' d) - 1)`, `EV_h = x_h (1 - exp(-alpha_h' d))`
  exactly (with `alpha_h` including the shifters). Tolerance `1e-10`
  relative.
- **K2 Path-integral check (independent of `e()`).** For true QUAIDS
  parameters, integrate the **compensated** budget share along the
  log-price path, `ln e(p1,u0) - ln x0 = int_0^1 w^H(p(s), u0)' (p1 - p0) ds`
  with `w^H` obtained by holding `u0` fixed through the indirect utility
  function (solve `ln V(e, p(s)) = u0` for `ln e` by a root finder, not
  by the closed-form `e()`), Gauss-Legendre quadrature with 40 nodes.
  Agreement with the closed-form CV to `1e-8` relative. This checks the
  closed form and its vectorization against Shephard's lemma by an
  independent route.
- **K3 Root-finding EV.** `EV_h = x_h - e(p0, u1)` re-derived by solving
  `ln V(y, p0) = u1` for `y` numerically; agreement `1e-10`.
- **K4 Known-truth aggregates.** With true parameters and the full
  synthetic population (FPC = 1, census), every group total equals the
  hand-computed population sum and `seDesign = 0` exactly (FPC check).
- **K5 Recovery.** On the noisy fixture (LA-AIDS and QUAIDS, IV mode),
  the decile mean CV from estimated parameters lies within a documented
  tolerance of the true-parameter value; tolerance fixed in D-C4.3 from
  the fixture's own parameter SEs (not tuned after seeing results).

### 7.2 Check 2: independent implementation and internal consistency

- **R1 Independent Python reference** (`tests/fixtures/scenario/
  scenario_reference.py`, numpy/scipy, run with `python -I`), written by a
  **different agent** from the D-C4.3 implementer, from the published
  formulas (BBL 1997 indirect utility; BBL 1996 second order;
  stratified-cluster linearization from Wolter 2007 / Lohr 2022), not
  from this code. It computes household CV/EV, CV1, CV2, decile groups,
  ratio estimators and `seDesign` with strata/PSU/FPC on the fixture
  exported to CSV. Tolerances: `1e-8` relative on point values, `1e-6`
  on SEs. Reference numbers are committed with the script, like
  `tests/fixtures/published/python_reference_check.py`.
- **R2 R `survey` package for the design variance** (third-party open
  software, CRAN): `svydesign(ids = ~psu, strata = ~strata, fpc = ~fpc,
  weights = ~w)`, `svyby(~cv, ~decile, design, svytotal)` and `svyratio`,
  and `svrepdesign` with the fixture's replicate weights for the
  replicate formula given fixed household values. This is the only
  genuinely third-party check of the strata/FPC piece. `survey` is **not
  installed** on this machine (only `micEcon`, `micEconAids`); installing
  it under R 4.5.0 from CRAN, for reference generation only (never a
  runtime dependency), was decided under Q7; the install is done in
  D-C4.3, not before.
- **I1 Sibling equality.** `_quaidsWelfareCVEVRows` row `h` equals
  `quaidsWelfareFit()` point CV/EV for that household (machine precision),
  for LA-AIDS, AIDS and QUAIDS.
- **I2 Delta-method agreement.** For a one-household "group" with weight
  1 and `seDesign` off, `seParam` equals `quaidsWelfareFit()`'s `seCV`
  (same `v`, same step rule) to `1e-8` relative; and with the robust
  covariance (`quaidsRobustCovariance()`, 0.6.1) it equals
  `quaidsWorkflowScenarioFit()`'s `seCVRobust`/`seEVRobust`.
- **I3 Aggregation identities.** Group totals sum to the overall total;
  weight shares sum to 1; ratio of totals equals `T/X`; scaling all
  weights by `c` scales totals by `c` and leaves means/ratios unchanged.
- **I4 Approximation ordering.** For a sequence of shrinking price
  changes `d/2^k`, `|CV2 - CV| = O(|d|^3)` and `|CV1 - CV| = O(|d|^2)`
  (log-log slope within 0.2 of 3 and 2); and `CV <= CV1` (the Laspeyres
  bound from concavity of `e(p, u)`) at every household where the
  curvature flag is clear.
- **I5 Zero scenario.** `p1 = p0` gives CV, EV, CV1, CV2, revenue all
  exactly zero.
- **I6 Replicate formula.** With fixed `b` (refit switched off by a test
  hook), `seRep` equals the R2 `svrepdesign` result; with refit on and a
  replicate design equal to the base weight in every column, `seRep = 0`.
- **I7 Frequency weights.** `quaidsFit()` with integer weights `m_h` equals
  `quaidsFit()` on the data with row `h` duplicated `m_h` times (bestB to
  `1e-8`), LA-AIDS and QUAIDS, before the bootstrap relies on it.
- **I8 Tax mapping.** An ad valorem scenario with `rho = 1` equals the
  price scenario `d = ln(1+t1) - ln(1+t0)`; revenue at `t0 = t1` is zero.

### 7.3 Frozen protocol

None for the first slice (section 1): every check above is an identity or
a fixed-tolerance numerical reference. If the owner wants a coverage claim
for `seDesign`/`seRep`/`seParam` (Q8), that is a separate D-C4.2 protocol
with fresh seeds.

### 7.4 What can be said after validation

"Household CV/EV agree with an independent path-integral computation and
an independently written Python reference; design-based SEs with strata,
PSU and FPC agree with R `survey`" (Q7, decided). Not: coverage of
any interval, reliability of iterated AIDS/QUAIDS fits, or agreement with
Stata.

## 8. Tests, guards, docs and `pubtable`

### 8.1 New tests (`tests/`)

| File | Content |
| --- | --- |
| `quaids_scenario_test.e` | Builders and `quaidsScenarioApply` (I8, guards' happy paths); `quaidsHouseholdWelfareFit` on LA-AIDS, AIDS, QUAIDS (K1-K3, I1, I5); validity flags on a constructed out-of-domain household. |
| `quaids_incidence_test.e` | Weighted quantile groups (equal weight shares, tie rule), aggregation identities (I3), `seDesign` vs. committed Python/R numbers (R1, R2), FPC census case (K4), singleton-PSU options, `seParam` vs. `quaidsWelfareFit` (I2). |
| `quaids_scenario_approx_test.e` | CV1/CV2 convergence orders (I4). |
| `quaids_scenario_replicate_test.e` | Replication loop (I6), failure bookkeeping, frequency-weight equivalence (I7), small `B` bootstrap with fixed seed; marked slow, skipped by `-SkipBootstrap`. |
| `quaids_scenario_workflow_test.e` | `quaidsScenarioWorkflowFit` end to end, non-converged refusal, printing runs. |
| `quaids_scenario_recovery_test.e` | K5 on the noisy fixture. |
| (T5, in `quaids_scenario_test.e`) | `alpha0` sensitivity for LA-AIDS reported, not asserted beyond finiteness. |
| (T9, in each file above) | Same checks on exogenous-mode fits (`nu = 0`), with and without instruments. |
| `package_public_api.e` | New procedures callable under `library quaids;` (struct availability from a non-`.sdf` file). |

All tests print one `PASS`/`FAIL` line per check and the `ALL N CHECKS
PASSED` summary line, using a leading string literal in every `print` of
an `ftocv()` result (CLAUDE.md gotcha).

### 8.2 New guard scripts (`tests/guard_error_cases/`)

One script per guard, each asserting the specific message:
1. `P0` columns differ from `n` (number of goods in `b`).
2. `totexp`, `intcpt`, `P0` row counts disagree.
3. Ad valorem rate `<= -1`; pass-through outside `[0, 1]`.
4. Specific tax making a new price non-positive.
5. Survey weight non-positive, missing or wrong length.
6. Singleton-PSU stratum with `singletonPSU = "error"`.
7. `fpc` inconsistent (fraction outside `[0, 1]`, or count below the
   number of sampled PSUs).
8. Group codes missing or wrong length; `k` quantile groups `< 1` or
   greater than the number of distinct values.
9. Replication: `rows(P0) /= rows(w)`; `scaleFactor` length mismatch.
10. `quaidsScenarioWorkflowFit` on a non-converged fit (`postValid /= 1`).
11. `onInvalid = "error"` with an invalid household.

### 8.3 Documentation

- `docs/command-reference/`: one page per new public procedure (about 12),
  plus `docs/COMMAND_REFERENCE.md` index rows.
- `docs/METHODOLOGY_NOTES.md`: new section "Distributional welfare and
  incidence" (formulas of 3.1-3.5, the three SE components and why they
  are not added, LA-AIDS caveat, no coverage claim).
- `docs/USAGE_GUIDE.md`: a VAT/food-price incidence walkthrough.
- `docs/DATA_PREPARATION_GUIDE.md`: survey weights, strata, PSU, FPC and
  replicate weights for scenarios; price units for specific taxes.
- `docs/FEATURE_SUPPORT_MATRIX.md`: rows for household welfare,
  incidence, design-based SE and replication per model, with tiers.
- `docs/TROUBLESHOOTING_GUIDE.md`: invalid-household flags, singleton
  PSUs, high replicate failure rates.
- `docs/public-api.json`: new procedures and structs.
- `README.md`: one feature bullet; `CHANGELOG.md`: 0.7.0 "Added".
- `examples/16_distributional_scenarios.e` (number 15 is reserved for
  the D-C2.5 exogenous-mode example; renumber at D-C4.5 if needed; shared data from `examples/example_data.src`).

### 8.4 `pubtable` adapter (`src/pubtable_quaids.src`, optional module)

- `ptTablesFromQuaidsIncidence(inc)`: one table per statistic (loss share
  of expenditure, mean loss, total loss) with groups as rows, exact /
  first / second order as columns, SEs in parentheses labelled by
  component.
- `ptTablesFromQuaidsScenarioCompare(incArray)`: scenarios as columns.
- `ptFromQuaidsFamily()` dispatcher gains the new struct type.
- `quaids_pubtable_test.e` gains the corresponding checks. `pubtable`
  stays an optional dependency.

## 9. Risks

| ID | Risk | Mitigation |
| --- | --- | --- |
| R1 | Out-of-domain households (QUAIDS denominator near zero, shares outside `[0,1]`, curvature violations) give extreme CV values that dominate weighted totals. | Per-household flags with reasons; excluded weight share reported per group; `onInvalid = "error"`; optional curvature flag; docs. |
| R2 | Users read `seParam` or `seDesign` as the total SE. | Side-by-side labels, no combined SE (Q3), replication documented as the full SE. |
| R3 | Frequency-weight equivalence of `quaidsFit()` fails (for example in the weighted first stage or weight normalization), breaking the bootstrap shortcut. | Check I7 before use; explicit row resampling fallback. |
| R4 | Replicate refits fail often for iterated AIDS/QUAIDS (58%/76% sweep failure rates), biasing `seRep`. | `nFailed`, indices and a >10% warning; recommend LA-AIDS or the D-C1 estimator when available. |
| R5 | Cost: `seParam` needs `K` household passes; replication needs `R` refits. | Vectorized household pass; refit loops reuse existing helpers; replication tests use small `R`/`B` and are behind `-SkipBootstrap`. |
| R6 | Struct definitions outside `quaids.sdf` not available under `library quaids;` lazy loading. | `quaidsstability.src` precedent; installed-API test (`package_public_api.e`). |
| R7 | GAUSS struct arrays (`quaidsScenarioCompare`) behave differently under `library` or with keyword defaults. | Isolated repro in D-C4.3; fallback to a `K x n` matrix of common log-price changes. |
| R8 | LA-AIDS welfare uses a translog `a(p)` the Stone-index estimate never fitted. | Same as shipped `quaidsWelfareFit()`; documented; `alpha0` sensitivity output. |
| R9 | Concurrency with D-C2 edits in `package.json`, `CHANGELOG.md`, docs. | Additions only, separate file; rebase at D-C4.5. |

## 10. Out of scope

- Strata/FPC in the parameter covariance (`quaidsRobustFit()` sandwich);
  a stacked (joint) linearization of estimation and aggregation.
- General-equilibrium or behavioural pass-through models; producer surplus.
- Equivalence-scale welfare and demographic scaling (C3).
- Welfare under the Shonkwiler-Yen corrected model (C6).
- Coverage claims (would need D-C4.2).
- Inequality and poverty indices of post-reform real expenditure (Gini,
  FGT): small follow-up if users ask, since money-metric household values
  are already produced.

## 11. Stages after this design

| Stage | Content | Gate |
| --- | --- | --- |
| D-C4.2 | Not needed for the first slice (no claim). A coverage protocol comes later (Q8, decided), after D-C1 and for LA-AIDS first. | — |
| D-C4.3 | Implementation in `src/quaidsscenario.src` with tests and guards; the independent Python reference (R1) written by a separate agent in parallel; install R `survey` from CRAN (Q7, decided; reference generation only) and generate the R2 numbers. | Independent review; owner approval. |
| D-C4.4 | Validation run: full suite, references, recovery (K5), timing on `H = 10,000`. Results committed. **2026-12-26 (owner decision O10, `dev/ROADMAP.md` 4.1):** deferred to before the 0.7.0 release step; not a prerequisite for merging D-C4.5; no release until D-C4.4 is done and approved. | Independent review; owner approval. |
| D-C4.5 | Public integration: docs, `public-api.json`, command-reference pages, example 16, `pubtable` adapter, `package.json` 0.7.0, release gate. **2026-12-26:** the `pubtable` adapter is left for after 0.7.0 (owner decision O11); the version bump and release gate are the separate 0.7.0 release step. | Owner approval; release per F6. |

## 12. Owner questions (decided 2026-12-23)

All nine recommendations were accepted by the owner on 2026-12-23. The
Decision column is binding for D-C4.3 onwards; a change needs a new owner
decision recorded here.

| ID | Question | Options | Recommendation | Decision (owner, 2026-12-23) |
| --- | --- | --- | --- | --- |
| Q1 | What is in the 0.7.0 slice? | (a) household CV/EV, scenarios, approximations, aggregation with `seParam`/`seDesign` (strata/FPC) and the workflow entry point; replication and multi-scenario comparison later; (b) all of section 4. | (b) if D-C4.3 finishes before D-C2 is ready to release, else (a). The 0.7.0 release is not held for replication. | **(b) if ready, else (a)**: 0.7.0 is not held for replication or comparison. |
| Q2 | Strata/FPC: aggregation-stage linearization only (this design), or also in the parameter covariance? | Aggregation only; both. | Aggregation only in 0.7.0; the parameter-side version is a separate inference stage. | **Aggregation only**; parameter-side strata/FPC is a separate inference stage. |
| Q3 | Show a combined `sqrt(seParam^2 + seDesign^2)`? | No; yes, labelled "approximate, ignores covariance". | No. Replication gives the full SE. | **No combined SE.** |
| Q4 | Quantile cut points in replication: fixed at full-sample values or recomputed per replicate? | Fixed; recomputed. | Fixed (standard incidence-table practice), documented. | **Fixed** at full-sample cut points. |
| Q5 | Default for singleton-PSU strata? | Error; certainty; centered. | Error, with the two options available. | **Error** by default; `certainty` and `centered` available. |
| Q6 | TVP scenarios: point values from `bFinal` only, or also a per-period helper in 0.7.0? | `bFinal` only; per-period helper. | `bFinal` and documented manual per-period use; helper later. | **`bFinal` only** plus documented manual per-period use; helper later. |
| Q7 | Install the R `survey` package (CRAN) on this machine, for reference generation only (not a runtime dependency)? | Yes; no (Python reference only). | Yes: it is the only third-party check of the strata/FPC piece. | **Install R `survey`** from CRAN, for reference generation only, during D-C4.3 (not before). |
| Q8 | Is a coverage claim for aggregate SEs wanted (needs a frozen D-C4.2 protocol)? | Now; later; never. | Later, after D-C1, and only for LA-AIDS first. | **Later**, after D-C1, LA-AIDS first. |
| Q9 | Report revenue and excess burden for tax scenarios in 0.7.0? | Yes; later. | Yes: small, and it is what tax-policy users need next to CV. | **Yes**, revenue and excess burden in 0.7.0. |

## References

- Banks, J., Blundell, R. and Lewbel, A. (1996), "Tax reform and welfare
  measurement: do we need demand system estimation?", *Economic Journal*
  106(438), 1227-1241.
- Banks, J., Blundell, R. and Lewbel, A. (1997), "Quadratic Engel curves
  and consumer demand", *Review of Economics and Statistics* 79(4),
  527-539.
- Deaton, A. and Muellbauer, J. (1980), *Economics and Consumer
  Behavior*, Cambridge University Press (welfare measures, excess burden).
- Wolter, K. M. (2007), *Introduction to Variance Estimation*, 2nd ed.,
  Springer (linearization, replication, BRR/jackknife).
- Lohr, S. L. (2022), *Sampling: Design and Analysis*, 3rd ed., CRC
  (stratified cluster designs, FPC, domain estimation).
- Lumley, T. (2004), "Analysis of complex survey samples", *Journal of
  Statistical Software* 9(8) (R `survey` package).
