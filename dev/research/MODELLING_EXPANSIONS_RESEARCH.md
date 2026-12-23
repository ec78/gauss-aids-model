# Modelling Expansions Research: GAUSS QUAIDS Library

> Added to the repository on 2026-12-23 as the input to [`dev/ROADMAP.md`](../ROADMAP.md). The report is kept as written. Its section 7 questions on Stata access and mandatory IV were decided by the owner on 2026-12-23; see the roadmap, section 4.

Date: 2026-12-23. Status: read-only research input for the strategic roadmap. No repository file other than this report was created or changed.

## 1. Executive summary

The library has a wide inference and workflow layer: robust, cluster, bootstrap, replicate-weight and survey weighting; exact CV/EV; curvature; Shonkwiler-Yen zeros; and TVP-AIDS. Its estimation core is narrow. It has one family (AIDS/QUAIDS), one estimator (iterated FGLS with minimum-distance restrictions), demographics only as linear intercept shifters, and mandatory IV. The binding weakness is not missing features. It is that the default estimator is unreliable: 58% (AIDS) and 76% (QUAIDS) combined failure in the 200-seed sweep. The PR-202 diagnostic also failed its held-out false-alarm gate for QUAIDS. QUAIDS also has no cross-implementation reference.

The recommended order therefore starts with the estimator, then adds the expansions that mainstream software (Stata `quaids`/`demandsys`) has and this library lacks. Larger model-family work comes last.

| Rank | Candidate | Effort | Research risk | Main value |
| --- | --- | --- | --- | --- |
| 1 | Full-information NLSUR/ML estimator (productize direct LM), with QUAIDS validated against Stata `quaids` | L | M | Fixes the reliability problem and gives QUAIDS a reference |
| 2 | Exogenous-expenditure mode plus an expenditure-endogeneity test and weak-IV reporting | S | L | Like-for-like comparisons with R/Stata; a standard applied test |
| 3 | Demographic scaling (Ray 1983 / Poi 2012) and equivalence scales | M | L-M | Parity with Stata; core household-survey need |
| 4 | Distributional scenario engine (household-level CV/EV, aggregation, tax/subsidy incidence) | S-M | L | Main applied use of demand systems |
| 5 | TVP-AIDS completion: control-function IV and parameter uncertainty | M | M | Closes the two documented TVP gaps |
| 6 | Censoring upgrade: correct two-step inference for Shonkwiler-Yen, then an ML censored system | M, then L | M, then H | Microdata with many zeros |
| 7 | EASI demand system (Lewbel and Pendakur 2009) | L | M | The modern flexible-Engel standard; nothing in GAUSS |
| 8 | Differential demand family (Rotterdam, CBS, NBR, Barten general system) and nesting tests | M | L | Time-series users; functional-form choice |
| 9 | Separability and multi-stage budgeting tests | M | M | A standard theory test that is missing |
| 10 | Bayesian estimation with inequality-constrained regularity | L | M-H | Global curvature/monotonicity with valid uncertainty |
| 11 | System structural-break tests (Qu-Perron style) | M | M | Fills the gap between the trend screen and full TVP |
| 12 | Panel demand systems (household fixed or correlated random effects) | M-L | M | Panel expenditure surveys |

Excluded because GAUSS or an Aptech package already covers it, or because it is out of scope, with how to call it instead: see Section 3 and the "GAUSS already covers it" line under each candidate.

## 2. What the library already does (baseline)

From `README.md`, `docs/FEATURE_SUPPORT_MATRIX.md`, `docs/COMMAND_REFERENCE.md`, `PROJECT_STATUS.md`, `dev/GOLD_STANDARD_TODO.md`, `dev/AIDS_DIRECT_LM_DESIGN.md`, `docs/METHODOLOGY_NOTES.md`:

- **Models:** LA-AIDS (Stone index, stable), iterated AIDS (translog index, experimental), QUAIDS (experimental, and the shipped default). All come from one estimator, `quaidsFit()`: iterated FGLS with homogeneity/symmetry imposed by a minimum-distance reparametrization.
- **Expenditure endogeneity:** a control function is always applied, and `instr` is required. There is no exogenous mode; the roadmap lists one as "methodology extension 7".
- **Demographics:** `intcpt` columns enter `alpha_i` linearly, which is demographic translation only. There is no scaling, no equivalence scale, and no demographic effect in `b(p)` or `lambda`.
- **Tests:** a homogeneity Wald test, joint homogeneity+symmetry, symmetry-given-homogeneity, overidentification, and the AIDS-vs-QUAIDS quadratic test.
- **Post-estimation:** elasticities at any point with delta-method SE; predicted shares; a Slutsky negativity diagnostic; exact CV/EV for one scenario (`quaidsWorkflowScenarioFit`).
- **Inference:** robust/cluster sandwich (simplified bread), cluster bootstrap, sampling weights, replicate weights, and percentile CIs for curvature. Strata and finite-population correction are open.
- **Extensions:**
  - local Diewert-Wales curvature (`optmt`; SE unreliable at the boundary);
  - Shonkwiler-Yen zero correction (simplified SE, approximate adding-up, `glm()` crash risk);
  - a linear-drift trend screen;
  - TVP-AIDS through `sslib` (Supported, scoped: diagonal fixed `H`, no SE, no IV);
  - the PR-202 stability diagnostic (failed G2 for QUAIDS).
- **Validated against:** R `micEconAids` on Blanciforti86 for LA-AIDS and iterated AIDS. QUAIDS has synthetic recovery only.
- **Private and in progress:** a direct Levenberg-Marquardt estimator for AIDS (`dev/prototypes/aids_direct_lm/`). The E2 confirmation passed 170/170 for AIDS L16 and for QUAIDS L16+C16. The symmetry study verdict was PROCEED. A private symmetric point-estimate MVP was approved on 2026-12-18. Covariance and coverage are not yet studied.

## 3. What GAUSS 26/27 and installed packages already provide

**Version status.** The local install is GAUSS 26.1.4. Aptech's changelog lists 26.1.4 as its newest entry, and no GAUSS 27 release notes, changelog entry or announcement were found on aptech.com or docs.aptech.com as of 2026-12-23 ([changelog](https://docs.aptech.com/gauss/changelog.html), [GAUSS 26 blog](https://www.aptech.com/blog/gauss26/)). Every "GAUSS 27" statement below is therefore "not found"; re-check before the roadmap is finalized. The GAUSS 26 announcement says Bayesian VAR (Minnesota priors) is planned for later; it is not in 26.x.

### Core GAUSS (no extra package), relevant to this roadmap

| Capability | Function / file | Version | Use in this library |
| --- | --- | --- | --- |
| Bound-constrained L-BFGS-B optimizer | `minimize()` | new in 26.0.1; fixes 26.1.0-26.1.4 | Candidate engine for NLSUR/ML (#1), with no `optmt` dependency |
| SQP with nonlinear constraints | `sqpSolveMT()` (`sqpsolvemt.src`) | core; more robust in 26.0.1 | Inequality-constrained regularity (#10 alternative, local curvature) |
| Quasi-Newton / Nelder-Mead / LS | `qnewtonmt`, `optim`, `minimize.src`, `eqsolvemt` | core | Fallback solvers |
| Numerical gradients/Hessians | `gradmt`, `hessmt`, `gradp`, `hessp` | core | Sandwich covariance for NLSUR (#1), two-step SE (#6) |
| Single-equation IV-GMM with HAC | `gmmFitIV`, `gmm_*.src` | core | First stage / weak-IV statistics (#2); not a system estimator |
| GLM incl. probit | `glm()` | core | Already used by `quaidsZeroFit`; known crash mode |
| Single-equation FGLS (AR errors) | `fgls()` | core | Not a SUR; not reusable for systems |
| Wald test | `waldTest()` | 25.0.0 | Generic Wald for separability (#9) and break tests (#11), if its interface accepts a supplied covariance |
| Quantile regression | `quantileFit()`, `qfitSlopeTest()` | 25.x; updated in 26.0.1 | Quantile Engel curves (not ranked) |
| Panel data management | `pdBalance()` (26.0.0), `pdLag`, `pdSummary`, `pdAllBalanced` (25.0.0) | core | Data handling for panel demand (#12); no panel estimator |
| Random draws for samplers | `rndMVn`, `truncnorm.src`, `wishartinv.src` | core | Gibbs/MH building blocks (#10) |
| Kernel density, loess | `kerneldensity.src`, `loess` | core | Nonparametric Engel-curve checks |
| Dataframes, formula parsing | `loadd`, `formula_parse.src` | core | Already used by `quaidsFull` |

**Not in core GAUSS 26.x:** no SUR, 3SLS or NLSUR system estimator; no demand system of any kind; no censored or Tobit system; no Bayesian sampler; no system structural-break test. The first and second points confirm the library's own earlier finding in `dev/GOLD_STANDARD_TODO.md`.

### Add-on packages installed at `C:\gauss26\pkgs`

| Package | Version (package.json) | Relevant content | Use |
| --- | --- | --- | --- |
| `optmt` | 0.0.0 (Aptech) | constrained optimization | Already used for curvature; NLSUR alternative |
| `cmlmt` | 0.0.0 (Aptech) | constrained ML; `cmlmtBayes` (weighted-likelihood-bootstrap "Bayesian" limits, not MCMC); bootstrap; profile-likelihood limits; chi-bar-square (`cmlmtchibar.src`); Tobit example | ML for censored systems (#6); inequality-restriction LR tests via chi-bar-square (#10) |
| `maxlikmt` | 0.0.0 (Aptech) | unconstrained ML with bootstrap/Bayes/profile | ML alternative |
| `comt` | 0.0.0 (Aptech) | constrained optimization | Alternative to `optmt` |
| `sslib` | 2.1.2 (gauss-state-space) | Kalman filter/smoother, TVP filters, ARIMA, DFM, diagnostics | Already used by TVP-AIDS (#5) |
| `tsmt` | 0.0.0 (Aptech) | `sbreak` (Bai-Perron, single equation), `partialbreak`, `zandrews`, `chow`, `cusum`, `lsdvmt`, `tscsmt` (single-equation panel), robust SE | Break dates per equation (#11 start values); single-equation panel only |
| `timeseries` | 1.0.0 | ARIMA, GARCH, VAR, VECM | Not relevant to cross-section demand |
| `dccelib` | 1.2.0 | CCE / dynamic CCE panels | Only if macro panels of countries are a target (not ranked) |
| `tspdlib` | 3.0.2 | unit-root/cointegration tests, panel causality | Pre-tests for time-series Rotterdam/AIDS (#8) |
| `coint` | 2.1.1 | cointegration, includes `bayes.src` | Not directly relevant |
| `pubtable` | (in use) | table export | Extend adapters to every new estimator |
| `gml` | 0.0.5 | ML utilities (k-means, forests, PCA) | Not relevant |

**Rule for every candidate below:** use `minimize`, `sqpSolveMT`, `optmt` or `cmlmt` for optimization; `gradmt`/`hessmt` for derivatives; `glm` for probits; `rndMVn`/`truncnorm` for draws; `sslib` for state space; and `tsmt`'s `sbreak` for single-equation break dating. The new work is always the demand-system structure, its restrictions, and its validation.

## 4. External landscape (what users compare against)

- **Stata `quaids`** (Poi 2012, Stata Journal 12(3)). AIDS and QUAIDS fitted by iterated feasible nonlinear SUR via `nlsur`, with demographics through Ray (1983) scaling, and elasticities ([IDEAS](https://ideas.repec.org/a/tsj/stataj/v12y2012i3p433-446.html), [PDF](https://ageconsearch.umn.edu/record/229434/files/sjart_st0268.pdf)). This is the de facto QUAIDS reference that this library currently cannot validate against.
- **Stata `demandsys`** (official since Stata 18). Eight systems: Cobb-Douglas, LES, translog, generalized translog, AIDS, generalized AIDS, QUAIDS and generalized QUAIDS. Estimation is NLS then FGNLS. Demographics enter by translation (Pollak-Wales) or scaling (Ray; Poi). `estat elasticities` gives expenditure, Marshallian and Hicksian elasticities ([overview](https://www.stata.com/features/overview/flexible-demand-system-estimation/), [manual](https://www.stata.com/manuals/rdemandsys.pdf)). Endogeneity and censoring support was not confirmed from the overview page.
- **Stata community modules:**
  - `quaidsce`: censored QUAIDS by Shonkwiler-Yen two-step ([Stata 2021 slides](https://www.stata.com/meeting/us21/slides/US21_Melo.pdf));
  - Araar's `easi`: iterated linear 3SLS with symmetry ([RePEc s459914](https://econpapers.repec.org/RePEc:boc:bocode:s459914));
  - `equaids`: survey data, Ray scaling ([RePEc s459917](https://ideas.repec.org/c/boc/bocode/s459917.html)).
- **R `micEconAids` 0.6-20** (2022). AIDS and LA-AIDS by ILLE (Blundell-Robin 1999), demand shifters (translation), elasticities, a consistency check. No QUAIDS, no scaling ([CRAN](https://cran.csiro.au/web/packages/micEconAids/index.html), [reference manual](https://cran.csiro.au/web/packages/micEconAids/refman/micEconAids.html)). R `systemfit` (SUR/3SLS) is useful for any linear-in-parameters reference (LA-AIDS, Rotterdam, approximate EASI).
- **Python.** No established demand-system package was found. `linearmodels` (SUR, IV3SLS) and `statsmodels` are usable as references for linear systems only; this repo already keeps a supplementary Python replica.
- **EASI:**
  - Lewbel and Pendakur (2009), AER 99(3) ([RePEc](https://econpapers.repec.org/RePEc:aea:aecrev:v:99:y:2009:i:3:p:827-63)), with replication data on openICPSR ([113307](https://www.openicpsr.org/openicpsr/project/113307));
  - Pendakur's "EASI made easier" ([RePEc](https://econpapers.repec.org/RePEc:eme:ceazzz:s0573-8555(2009)0000288010));
  - a Bayesian replication in JAE 36(4) 2021 ([IDEAS](https://ideas.repec.org/a/wly/japmet/v36y2021i4p484-491.html)).
- **Censoring:** Shonkwiler and Yen (1999), with its efficiency and adding-up criticisms; Yen and Lin (2006) sample-selection ML; and a GMM approach for longitudinal censored systems by Meyerhoefer, Ranney and Sahn ([AgEcon search results summarised](https://ageconsearch.umn.edu/record/19992/files/sp04me03.pdf), [Cornell WP](https://ageconsearch.umn.edu/record/127252/files/Cornell_Dyson_wp0333.pdf), [Wang and Capps AAEA](https://ageconsearch.umn.edu/record/404727)).
- **Bayesian regularity:** Chua, Griffiths and O'Donnell (2001), CJAE 49(3). MCMC for translog and AIDS with monotonicity and concavity as inequality constraints, plus Bayesian model averaging ([IDEAS](https://ideas.repec.org/a/bla/canjag/v49y2001i3p269-291.html)).
- **Further literature cited from domain knowledge** (search was not used to verify links for these, so cite after checking):
  - Ray (1983); Pollak and Wales (1981) on demographic translation and scaling;
  - Blundell and Robin (1999) ILLE;
  - Barten (1993) and Brown, Lee and Seale (1995) on differential-system nesting;
  - Moschini, Moro and Green (1994) on separability in AIDS;
  - Moschini (1999) on curvature;
  - Lewbel (1989) and Blackorby-Donaldson on equivalence scales;
  - Banks, Blundell and Lewbel (1996) on tax reform with QUAIDS;
  - Qu and Perron (2007) on multivariate breaks;
  - Deaton (1988) and Crawford, Laisney and Preston (2003) on unit values.

## 5. Candidate expansions

Each entry gives: what it is, whether GAUSS already covers it, how it builds on existing code, effort and risk, validation, and dependencies.

### C1. Full-information NLSUR/ML estimator for AIDS and QUAIDS

- **What and why.** Estimate the nonlinear share system directly: minimize the concentrated Gaussian log-likelihood or the FGNLS criterion, with homogeneity and symmetry in the parametrization. This is what Stata `quaids` and `demandsys` do. It replaces successive substitution, the root cause of the 58% and 76% failure rates, and it yields a standard sandwich covariance. Users want a default QUAIDS fit they can trust.
- **GAUSS already covers it?** Only the optimizers: `minimize()` (core since 26.0.1), `optmt` and `cmlmt`. There is no system estimator, so this is new work.
- **How it builds on existing code.**
  - Productize the private direct-LM prototype (`dev/prototypes/aids_direct_lm/`), which already has E2 evidence (AIDS L16 170/170; QUAIDS L16+C16), in-objective symmetry (PROCEED) and continuation.
  - Ship it as a new sibling (`quaidsNLFit()` or a `aCtl.method` switch), leaving `quaidsFit()` untouched, per CLAUDE.md.
  - Use the control-function residual `u` as a regressor, as now.
  - The PR-202 multi-start can be reused as its stability check.
- **Effort and risk.** L. Risk M: the covariance with a generated regressor `u` needs a two-step (Murphy-Topel) correction or a bootstrap, and coverage has not been studied (protocol section 11 items 1-6).
- **Validation.**
  - Synthetic DGPs (existing fixtures).
  - Stata `quaids` and `demandsys` on Blanciforti86 or the Poi (2012) example data, in exogenous mode (needs C2). This is the first cross-implementation QUAIDS check the library would have.
  - R `micEconAids` for AIDS.
- **Dependencies.** C2 (exogenous mode) for like-for-like comparison. A Stata license for the reference numbers, or published `quaids` outputs.

### C2. Exogenous-expenditure mode, endogeneity test and weak-IV reporting

- **What and why.** Allow `instr = 0` (no control function), as every reference implementation does. Report:
  - a Durbin-Wu-Hausman/control-function test of expenditure exogeneity (joint Wald on the `u` coefficients across equations);
  - first-stage F with weak-IV guidance (Stock-Yogo thresholds for one endogenous regressor).

  Applied users routinely report all of these. Without the mode, R and Stata comparisons mix in an IV-versus-no-IV difference; the documented 0.11 gap against R's IL method has exactly this cause.
- **GAUSS already covers it?** Partly. `gmmFitIV` gives first-stage diagnostics for a single equation and could compute the first stage and its F. The system-level exogeneity test is new but small.
- **How it builds on existing code.** The first stage is in `quaidsiv.src`; `u` is already in the regressor block. The `u`-coefficient Wald test reuses the existing Wald machinery. `quaidsPreflight` already flags weak instruments.
- **Effort and risk.** S. Risk L. The one design issue is that "mandatory IV" is a documented contract, so this is a public API change (version bump).
- **Validation.** `micEconAids` `aidsEst` without `instNames` (3SLS becomes SUR) and the IL method. Stata `quaids`. The test size is checked by simulation under exogeneity.
- **Dependencies.** None. It unblocks C1's validation.

### C3. Demographic scaling and equivalence scales

- **What and why.** Ray (1983) scaling as implemented by Poi (2012). Demographics enter through `m0(z, p) = (1 + rho'z) * c(p, z, u)`, which modifies `beta` and `lambda` terms, not only `alpha`. This allows:
  - equivalence scales (Lewbel 1989; Blackorby-Donaldson independence of base);
  - welfare comparisons across household types;
  - household-specific elasticities.

  Stata `quaids`, `demandsys` and `equaids` all offer it. Here demographics are only linear intercept shifters (translation).
- **GAUSS already covers it?** No.
- **How it builds on existing code.** Translation already exists through `intcpt`. Scaling makes the model nonlinear in `rho`, so it is natural inside C1's NLSUR objective. Inside the FGLS loop it would need another fixed-point layer, which is not recommended. Further extensions:
  - `quaidsElasFit`, `quaidsSharesFit` and `quaidsWelfareFit` take a demographic profile at the evaluation point;
  - CV/EV formulas gain the `m0` term;
  - a new `quaidsEquivScale()` returns scales with delta-method SE.
- **Effort and risk.** M. Risk L-M. The formulas are published, but `rho` is weakly identified in small samples.
- **Validation.** Stata `quaids` with `demographics()` (Poi's example dataset), synthetic DGP recovery of `rho`, and a check that `rho = 0` reproduces the translation-free fit exactly.
- **Dependencies.** C1, strongly recommended.

### C4. Distributional scenario engine

- **What and why.** The roadmap's item 6 "scenario engine". It would provide:
  - household-level exact CV/EV for price, tax or subsidy changes;
  - weighted aggregation by decile, region or household type;
  - first-order (Laspeyres) and second-order (Banks-Blundell-Lewbel 1996) welfare approximations next to the exact values;
  - multi-scenario comparison and export-ready tables.

  This is the main reason policy users estimate QUAIDS (VAT reform, food price shocks, sugar taxes).
- **GAUSS already covers it?** No. Aggregation uses core `aggregate`/dataframe tools; export uses `pubtable`.
- **How it builds on existing code.** `quaidsWelfareFit` already evaluates exact CV/EV in closed form. `quaidsWorkflowScenarioFit` does one scenario at one point. Survey weights and replicate weights already exist, so household-level results can carry design-based SE through `quaidsReplicateWeightFit` or the bootstrap.
- **Effort and risk.** S-M. Risk L. It is mostly vectorization, aggregation and inference plumbing.
- **Validation.**
  - Internal consistency: aggregation of exact household values equals the sum, and the second-order approximation converges to the exact value for small changes.
  - Replicate a published incidence table (BBL 1996 style) only if the data are accessible.
- **Dependencies.** None. It is better after C3, since welfare by household type needs demographics.

### C5. TVP-AIDS completion: IV and uncertainty

- **What and why.** TVP-AIDS is Supported (scoped), with documented "no SE claim" and "no IV" gaps.
  1. Add the control-function residual `u` (from `quaidsiv.src`) as a fixed-coefficient regressor in the measurement equation.
  2. Report uncertainty: smoothed-state variances from the Kalman smoother (`sslib` already returns them) for time-varying elasticities, plus Hessian-based or parametric-bootstrap SE for the `Q` hyperparameters.
- **GAUSS already covers it?** The filtering and smoothing (`sslib` 2.1.2) and ML (`cmlmt`) are covered. The demand-specific delta method for time-varying elasticities is new.
- **How it builds on existing code.** `quaidstvp*.src` state-vector plumbing; `quaidstvpelas.src` point elasticities; the existing diagnostics.
- **Effort and risk.** M. Risk M: the loosely identified `Q` diagonal is already documented, and a generated regressor inside a state-space model complicates SE.
- **Validation.** statsmodels `UnobservedComponents`/`MLEModel` with exogenous regressors (the repo already validates the log-likelihood against statsmodels). Synthetic random-walk DGP coverage. The constant-`Q = 0` limit must reproduce the static fit.
- **Dependencies.** `sslib` pin; the `tsmt` shadowing workaround.

### C6. Censoring upgrade (two stages)

- **What and why.** The current Shonkwiler-Yen fit has simplified SE and approximate adding-up.
  - **Stage A** (M, risk M): correct two-step inference, either a Murphy-Topel covariance or the default full-pipeline bootstrap (probits plus IV plus second stage). Add the adding-up-consistent variant (estimate n-1 equations and recover the last, as in Yen, Lin and Smallwood 2003). Pre-check `glm()` degeneracy (perfect separation) to avoid the non-trappable crash.
  - **Stage B** (L, risk H): a full ML censored system (Amemiya-Tobit or Yen-Lin sample selection) with simulated likelihood (GHK) for more than two censored goods. Microdata users cite efficiency and adding-up as the main criticism of two-step methods.
- **GAUSS already covers it?** The probit (`glm`) and ML optimizers (`cmlmt`, including its Tobit example) are covered. A multivariate censored system is not.
- **How it builds on existing code.** `quaidszerocorrect.src`, the bootstrap infrastructure, and `quaidsfixtures.src` latent-DGP fixtures.
- **Validation.** Stata `quaidsce`, and a synthetic latent DGP (existing). Stage B needs a published Tobit-system application with data, which must be sourced.
- **Dependencies.** `cmlmt` for Stage B. C1 helps Stage A, since NLSUR makes the corrected system a single objective.

### C7. EASI demand system

- **What and why.** Lewbel and Pendakur's (2009) Exact Affine Stone Index implicit Marshallian demands. Its features:
  - Engel curves of any polynomial order in implicit utility `y`;
  - error terms that are random utility parameters (unobserved heterogeneity);
  - demographic interactions;
  - an approximate version that is linear (iterated 3SLS), so it is estimable without a nonlinear solver.

  It is the main modern alternative to QUAIDS. There is nothing in GAUSS, no R CRAN package was found, and in Stata it exists only as a community module.
- **GAUSS already covers it?** No.
- **How it builds on existing code.** Reuse:
  - the symmetric-restriction `design(vec(xpnd(...)))` idiom;
  - the FGLS/minimum-distance machinery;
  - the control-function IV (EASI's `y` is endogenous by construction, and LP instrument it);
  - robust, cluster and bootstrap inference;
  - the elasticity and welfare layers (EASI has closed-form log cost and CV).

  Add it as a new sibling file (`quaidseasi.src`), not a branch of `quaidsFit()`.
- **Effort and risk.** L. Risk M. Approximate EASI is low risk; exact EASI with its nonlinear `y` needs C1-style optimization.
- **Validation.** Replicate Lewbel and Pendakur (2009) Canadian data results (openICPSR 113307 has the data and code). Cross-check against Araar's Stata `easi`. The JAE 2021 Bayesian replication provides a second set of published numbers.
- **Dependencies.** None for approximate EASI. C1 for exact EASI.

### C8. Differential demand family and nesting tests

- **What and why.** Rotterdam, CBS, NBR and the first-differenced AIDS, nested in Barten's (1993) general system with two nesting parameters, so a Wald or LR test chooses the form. These are popular for aggregate time-series (meat demand, alcohol, imports). They are linear in parameters given the share-weighted Divisia index.
- **GAUSS already covers it?** No. `tspdlib` and `tsmt` cover the unit-root pre-tests.
- **How it builds on existing code.** The minimum-distance homogeneity/symmetry restriction and the existing FGLS iteration fit directly. The robust, HAC and bootstrap inference and the elasticity output structure can be reused; Rotterdam coefficients map directly to compensated elasticities.
- **Effort and risk.** M. Risk L.
- **Validation.** R `systemfit`/Python `linearmodels` SUR on the same constructed variables. Replicate a published Barten-system application (for example Brown, Lee and Seale 1995 style data; source to be confirmed).
- **Dependencies.** None.

### C9. Separability and multi-stage budgeting tests

- **What and why.** Tests of weak separability between goods groups (Moschini, Moro and Green 1994 restrictions for AIDS), and two-stage budgeting with group price indices. Applied papers need these to justify the goods grouping and conditional demand systems.
- **GAUSS already covers it?** Generic `waldTest()` (core 25.0.0) may compute the statistic if it accepts a supplied covariance; this needs checking. The demand-specific nonlinear restrictions and their Jacobian are new.
- **How it builds on existing code.** `quaidstests.src` (homogeneity and joint tests); delta-method Jacobians already in `quaidselas.src`. The LR version needs C1.
- **Effort and risk.** M. Risk M: nonlinear Wald tests are not invariant and have small-sample size problems, so bootstrap critical values are recommended.
- **Validation.** Size and power by simulation under separable and non-separable DGPs. A published separability test result on public data (source to be confirmed).
- **Dependencies.** C1 for LR tests (optional).

### C10. Bayesian estimation with inequality-constrained regularity

- **What and why.** Gibbs/Metropolis-Hastings for AIDS, QUAIDS and EASI with:
  - homogeneity and symmetry as exact equalities;
  - concavity and monotonicity as inequality constraints over the sample or a region, by accept-reject (Chua, Griffiths and O'Donnell 2001);
  - optional Bayesian model averaging across forms.

  This removes the Diewert-Wales boundary SE problem and the "local only" limit of current curvature, and gives exact finite-sample uncertainty for elasticities and welfare.
- **GAUSS already covers it?** No sampler. The building blocks are core (`rndMVn`, `truncnorm`, `wishartinv`). `cmlmtBayes` is a weighted-likelihood bootstrap, not MCMC, and does not do this. Aptech's announced Bayesian VAR is a different model.
- **How it builds on existing code.** The likelihood from C1, `quaidsSlutzky` for the curvature check per draw, and elasticity and welfare functions applied per draw.
- **Effort and risk.** L. Risk M-H: mixing under tight constraints, prior sensitivity, and run time.
- **Validation.** Replicate Chua, Griffiths and O'Donnell (2001) (USDA beef, pork and poultry; data availability to be confirmed) and the JAE 2021 Bayesian EASI replication. Prior-dominated and data-dominated limiting cases must match the MLE.
- **Dependencies.** C1. C7 for Bayesian EASI.

### C11. System structural-break tests

- **What and why.** Sup-Wald/LR tests and break dating for all share equations jointly (Qu and Perron 2007 style), between the cheap linear-trend screen (`quaidsTrendFit`) and full TVP-AIDS. They address the applied question "did preferences shift after event X?".
- **GAUSS already covers it?** Partly. `tsmt` has single-equation `sbreak` (Bai-Perron), `partialbreak`, `zandrews`, `chow` and `cusum`. These can date breaks per equation for start values or screening, but no system version exists.
- **How it builds on existing code.** The split-sample `quaidsFit` (or C1) with a dummy-interacted design; the Wald machinery; the bootstrap for critical values.
- **Effort and risk.** M. Risk M: nonstandard critical values with a generated regressor; use a bootstrap.
- **Validation.** Size and power simulation. With one known break date, results must match the Chow-type `quaidsFit` comparison. Compare per-equation dates with `tsmt` `sbreak`.
- **Dependencies.** None. C1 helps.

### C12. Panel demand systems

- **What and why.** Household fixed effects (within transformation for LA-AIDS; first differences) or correlated random effects (Mundlak means), with cluster-robust SE. For censored panels, the Meyerhoefer, Ranney and Sahn GMM. Panel expenditure surveys (scanner data, rotating panels) are common.
- **GAUSS already covers it?** Panel data management is covered (`pdBalance`, `pdLag`, `pdSummary`, core 25 and 26). `tsmt`'s `lsdvmt`/`tscsmt` are single-equation. `dccelib` covers CCE macro panels, which are a different problem.
- **How it builds on existing code.** For LA-AIDS, apply the within transformation to the data and then use `quaidsFit` with clustering by household, which mostly needs correct degrees of freedom and documentation. The nonlinear translog index under FE needs C1.
- **Effort and risk.** M (LA-AIDS FE/CRE), L (nonlinear or censored). Risk M: the incidental-parameter problem in nonlinear FE.
- **Validation.** Stata or R `plm`/`fixest` per-equation within estimates for the linear case; synthetic panel DGP.
- **Dependencies.** C1 for the nonlinear case.

### Considered and not ranked

- **Generalized AIDS/QUAIDS and translog/generalized translog/LES** (Stata `demandsys` forms). They add parity, but little beyond QUAIDS and EASI for most users. Add them later as extra objectives once C1 exists, which would be cheap at that point. Validation against `demandsys` would be direct.
- **Unit values and price endogeneity** (Deaton 1988; Crawford, Laisney and Preston 2003). Valuable for developing-country surveys without market prices, but research-heavy and specialized. L, risk H.
- **Quantile/nonparametric Engel curves.** Use core `quantileFit()` and `kerneldensity`/`loess` directly. A small example in the examples suite would be enough, and no new estimator is needed.
- **Strata and finite-population correction.** An inference gap rather than a modelling expansion (roadmap item 4). S effort, and worth bundling with C4.
- **Global curvature by `sqpSolveMT` with constraints at every observation** (Ryan-Wales style). A lighter alternative to C10. Consider it if C10 is judged too costly.

## 6. Recommended order and rationale

1. **C2 Exogenous mode plus endogeneity and weak-IV tests (S).** This is a quick win. It produces like-for-like reference comparisons immediately and is a prerequisite for credible C1 validation.
2. **C1 Full-information NLSUR/ML estimator (L).** It addresses the library's most damaging documented weakness, and the private direct-LM work already carries most of the evidence. It is the foundation for C3, C7 (exact), C9 (LR), C10 and C12 (nonlinear). It also gives QUAIDS its first independent reference (Stata `quaids`). Ship it opt-in first; make it the default only after a prespecified coverage study (protocol section 11).
3. **C3 Demographic scaling and equivalence scales (M).** It reaches parity with Stata on the most-requested household-survey feature and builds directly on C1.
4. **C4 Distributional scenario engine (S-M).** It has the highest applied payoff per unit of effort, mostly reuses existing exact-welfare and survey code, and can run in parallel with C1.
5. **C6-A Correct Shonkwiler-Yen inference and the `glm` crash guard (M).** It hardens an already-shipped experimental feature.
6. **C5 TVP-AIDS IV and uncertainty (M).** It closes the two documented gaps of a Supported (scoped) feature.
7. **C7 EASI (L).** The approximate version is independent of C1 and could move earlier if differentiation matters more than reliability. It has the cleanest public replication target (openICPSR).
8. **C8 Differential/Barten family (M).** Low risk, it serves time-series users, and it is a good self-contained contributor task.
9. **C9 Separability tests (M).**
10. **C11 System break tests (M).**
11. **C10 Bayesian regularity (L).**
12. **C12 Panel systems and C6-B ML censored system (L).** Do these only with a concrete user dataset that justifies the effort.

Sequencing notes:
- C2 and C4 can start immediately and in parallel.
- C1 is the critical path.
- Every estimator item should follow the repo's two-independent-checks rule and its frozen-protocol practice for any claim about default behaviour.
- Every new estimator should get a `pubtable` adapter and a numbered example.

## 7. Open questions for the owner

- **Stata access.** Is a Stata license available to generate `quaids`, `demandsys`, `quaidsce` and `easi` reference numbers? If not, published tables or co-author outputs must substitute, and C1's QUAIDS validation weakens.
- **Mandatory IV.** Is an exogenous mode (C2) acceptable given that mandatory IV was a deliberate differentiator? It could be offered with a printed warning, with the endogeneity test reported by default.
- **C1 as default.** Should C1 replace FGLS as the default eventually, or stay a parallel estimator? This affects version policy (0.x allows documented breaking changes).
- **GAUSS 27.** It was not found publicly as of this date. If Aptech has shared pre-release information (for example a system estimator or Bayesian tools), re-check C1 and C10 against it before committing effort.

## Sources

- Aptech: [GAUSS changelog](https://docs.aptech.com/gauss/changelog.html); [GAUSS 26 announcement](https://www.aptech.com/blog/gauss26/); [GAUSS 26 interface/time-series post](https://www.aptech.com/?p=11585667); [Additive GAUSS 26 page](https://www.additive-net.de/en/software/produkte/aptech/gauss/neu)
- Local install inspected: `C:\gauss26\src` (302 files), `C:\gauss26\pkgs\*` (`package.json` versions; `cmlmt/src/cmlmtbayes.src` header; `tsmt/src/sb.src`; `sslib/src/*.src`)
- Stata: [demandsys overview](https://www.stata.com/features/overview/flexible-demand-system-estimation/); [demandsys manual](https://www.stata.com/manuals/rdemandsys.pdf); [demandsys postestimation](https://www.stata.com/manuals/rdemandsyspostestimation.pdf); [Poi 2012 quaids, IDEAS](https://ideas.repec.org/a/tsj/stataj/v12y2012i3p433-446.html); [Poi 2012 PDF](https://ageconsearch.umn.edu/record/229434/files/sjart_st0268.pdf); [equaids](https://ideas.repec.org/c/boc/bocode/s459917.html); [easi (Araar)](https://econpapers.repec.org/RePEc:boc:bocode:s459914); [quaidsce slides](https://www.stata.com/meeting/us21/slides/US21_Melo.pdf)
- R: [micEconAids on CRAN](https://cran.csiro.au/web/packages/micEconAids/index.html); [micEconAids reference manual](https://cran.csiro.au/web/packages/micEconAids/refman/micEconAids.html); [R-help on demographic shifters](https://stat.ethz.ch/pipermail/r-help/2012-March/305743.html)
- EASI: [Lewbel and Pendakur 2009 AER](https://econpapers.repec.org/RePEc:aea:aecrev:v:99:y:2009:i:3:p:827-63); [replication data openICPSR 113307](https://www.openicpsr.org/openicpsr/project/113307); [EASI made easier](https://econpapers.repec.org/RePEc:eme:ceazzz:s0573-8555(2009)0000288010); [Bayesian EASI replication, JAE 2021](https://ideas.repec.org/a/wly/japmet/v36y2021i4p484-491.html)
- Censoring: [Meyerhoefer et al. / two-step critique](https://ageconsearch.umn.edu/record/19992/files/sp04me03.pdf); [Cornell Dyson WP 0333](https://ageconsearch.umn.edu/record/127252/files/Cornell_Dyson_wp0333.pdf); [Wang and Capps AAEA](https://ageconsearch.umn.edu/record/404727); [censored non-alcoholic beverage demand](https://ageconsearch.umn.edu/record/60462)
- Bayesian: [Chua, Griffiths and O'Donnell 2001](https://ideas.repec.org/a/bla/canjag/v49y2001i3p269-291.html); [Melbourne WP 806](https://ideas.repec.org/p/mlb/wpaper/806.html)
- Repository documents read: `README.md`, `CLAUDE.md`, `docs/FEATURE_SUPPORT_MATRIX.md`, `docs/METHODOLOGY_NOTES.md`, `PROJECT_STATUS.md` (Current Objective, Next Steps), `dev/GOLD_STANDARD_TODO.md` ("What GAUSS Already Provides", Post-20 roadmap), `dev/AIDS_DIRECT_LM_DESIGN.md`
