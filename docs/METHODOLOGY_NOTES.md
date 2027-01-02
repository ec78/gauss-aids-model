# Methodology Notes

This file summarizes the estimator implemented by this package. It is
intentionally concise; command-reference pages document argument syntax
and return structures.

## The Almost Ideal Demand System

The Almost Ideal Demand System (Deaton & Muellbauer, 1980) models budget
shares `w_i` for `N` goods as a function of log prices and log real total
expenditure:

```
w_i = alpha_i + sum_j(gamma_ij * log(p_j)) + beta_i * log(x / P)
```

where `P` is a price index (the translog price aggregator `a(p)`) and `x`
is total expenditure. Demand theory implies:

- **Adding-up**: `sum_i(alpha_i) = 1`, `sum_i(gamma_ij) = 0` for each `j`,
  `sum_i(beta_i) = 0`.
- **Homogeneity** (degree zero in prices and expenditure): `sum_j(gamma_ij)
  = 0` for each `i`.
- **Slutzky symmetry**: `gamma_ij = gamma_ji`.

This package always imposes adding-up by construction (the `N`-th
equation is recovered from the other `N-1` via the adding-up identity,
never separately estimated) and optionally imposes homogeneity and
symmetry via iterated FGLS with cross-equation restrictions, applied
through a minimum-distance reparametrization
(`design(vec(xpnd(seqa(1,1,k*(k+1)/2))))` builds the selection matrix `R`
such that `vec(G) = R*vech(G)` for a symmetric `G`).

## Price Index: Stone vs. Translog

- **Stone price index** (linear approximation): `log(P_t) =
  sum_i(wbar_i * log(p_ti))`, where `wbar_i` is the **sample-mean** budget
  share of good `i` (`meanc(w)`: the same weights for every observation,
  and the *unweighted* mean even when a sampling `weight` is supplied;
  absolute prices, not the relative prices used inside the fit). This is
  a fixed-weight Stone index, not the observation-level form
  `sum_i(w_ti * log(p_ti))` that some packages use. Fixed weights keep the
  index free of the current observation's own shares, so the deflated
  expenditure on the right-hand side does not contain the dependent
  variable. A replication against a package that uses the
  observation-level index will not match exactly. Used for the one-step
  **LA-AIDS** special case (`aCtl.linear = 1`, `aCtl.maxiter = 1`), where
  the model is linear in parameters and estimable by a single FGLS/IV
  step, and as the starting value for the iterated models.
- **Translog price index** (nonlinear): `log(P) = alpha_0 + sum_i(alpha_i *
  log(p_i)) + 0.5 * sum_i sum_j(gamma_ij * log(p_i) * log(p_j))`. Used for
  **iterated AIDS**/**QUAIDS** (`aCtl.maxiter > 1`) -- the price index
  depends on the parameters being estimated, so the model is fit by
  iterating: form the price index from the current parameter estimates,
  re-estimate, repeat until the relative parameter change falls below
  `aCtl.err` or `aCtl.maxiter` is reached. `aCtl.alpha0` fixes the
  translog intercept (a normalization choice, not estimated).

With `aCtl.maxiter == 1` the fit never advances past the Stone-index
starting value, whatever `aCtl.linear` is; iteration only applies when
`aCtl.maxiter > 1`. `aCtl.linear` still decides whether the quadratic
term is included: LA-AIDS is `aCtl.linear = 1` **and** `aCtl.maxiter = 1`.
`aCtl.linear = 0` with `aCtl.maxiter = 1` is a one-step Stone-index
QUAIDS (with a `lambda` row), labelled `"Stone QUAIDS"` in `qOut.model`
(Experimental; 0.7.0 and earlier labelled it `"LA-AIDS"`).

## QUAIDS: The Quadratic Extension

Banks, Blundell & Lewbel (1997) extend the linear-in-`log(x)` AIDS Engel
curve with a quadratic term:

```
w_i = alpha_i + sum_j(gamma_ij * log(p_j)) + beta_i * log(x/P) + (lambda_i / b(p)) * [log(x/P)]^2
```

where `b(p) = exp(sum_i(beta_i * log(p_i)))`. This allows goods to be
luxuries at low expenditure and necessities at high expenditure (or vice
versa), which a purely linear Engel curve cannot represent. Set
`aCtl.linear = 0` (with `aCtl.maxiter > 1`) to fit QUAIDS; `aCtl.linear =
1` drops the quadratic term (`lambda_i = 0` for all `i`), giving iterated
AIDS instead.

## Instrumental Variables: Control-Function Approach

By default, log total expenditure is treated as endogenous (the
opt-in exogenous mode is described in the next section). The first stage (`_quaidsIVFirstStage()`, `src/quaidsiv.src`)
regresses log total expenditure on the supplied instruments; the
first-stage residual `u` is then included as an additional regressor in
every share equation (the control-function/residual-inclusion approach to
endogeneity, as opposed to two-stage least squares or three-stage least
squares). This is a different, but equally valid, IV algorithm from the
3SLS approach used by R's `micEconAids` package -- cross-validation
against `micEconAids` on published data found close but not bit-for-bit
agreement (~0.021 max absolute difference in `alpha`/`beta`/`gamma`),
consistent with two different valid algorithms for the same model rather
than a discrepancy in either implementation.

`ninst > nu` (more instruments than endogenous regressors) activates an
overidentification test comparing the instrumented and non-instrumented
coefficient estimates.

## Exogenous Expenditure Mode

`quaidsSetExpenditureMode(aCtl, "exogenous")` (Experimental) fits the same
share system without the control function: the `u` regressor is dropped
(`qOut.nu = 0`), so `bestB` has no `u` row, and the estimator is the
restricted SUR/FGLS (LA-AIDS) or the same fixed-point iteration (iterated
AIDS, QUAIDS) with `ln x` treated as exogenous. With instruments, the first
stage is still run, but only to report the endogeneity test and the weak-IV
statistics below; it does not enter estimation. Every exogenous fit prints
a warning that cannot be switched off. Estimates are inconsistent if
expenditure is endogenous.

Checks: synthetic recovery on noiseless exogenous DGPs for all three
models; exogenous LA-AIDS with homogeneity and symmetry equals R
`systemfit` restricted SUR (no degrees-of-freedom correction) to `1e-9` in
coefficients and standard errors, and without restrictions equals R
`micEconAids` `aidsEst(method = "LA")` to `1e-9`, on Blanciforti86;
exogenous iterated AIDS without restrictions equals `micEconAids`
`aidsEst(method = "IL")` to `1e-8` there
(`tests/quaids_exogenous_published_test.e`). QUAIDS has synthetic
recovery and internal consistency only (no external reference). None of
this changes the tier of iterated AIDS or QUAIDS.

## Expenditure-Endogeneity Test and Weak-Instrument Statistics

**Test.** A system control-function Durbin-Wu-Hausman test (Wooldridge
2010, section 6.2). In the IV fit, the coefficients on the first-stage
residual `u` in equations `1..n-1` are `r = L'vec(bestB)`; the statistic is
`W = r' inv(L'VL) r`, asymptotically `chi2(n-1)` under H0 "log total
expenditure is exogenous" (the `n`-th equation is dropped by adding-up).
`V` is the fit's `bestV`, which contains the generated-regressor
correction for `u`; that term is zero at the null, so the null
distribution does not depend on it, though it can cost power under the
alternative. For an exogenous-mode fit with instruments the same
statistic is computed on an auxiliary IV fit with the same data and
settings, started at the H0 point (the exogenous estimate with a zero `u`
row) for the iterated models; if that fit does not converge the test is
reported as unavailable with the reason, never replaced by another model.
For QUAIDS the single control function for `ln x` also covers the
quadratic term (the Banks-Blundell-Lewbel 1997 assumption
`E[e | z, v] = rho v`). The robust (HC1/CR1) Wald version is not reported
in this release: the robust covariance it needs was mis-scaled before
0.6.1, and re-enabling it on the fixed covariance with its own external
check is pending.

**Weak instruments.** For the first stage `ln x = Z1 pi1 + Z2 pi2 + v`
(`Z1`: constant, intercept shifters, the `n-1` relative log prices and the
absolute reference price; `Z2`: the `L` excluded instruments), the
classical partial F is `pi2' inv(V22) pi2 / L` with the homoskedastic
covariance, and the robust F is the same Wald with an HC1 (or CR1, with
clusters) covariance; with weights the regression is weighted and the
robust F is primary. With one endogenous regressor the classical partial F
equals the Cragg-Donald F and the robust F the Kleibergen-Paap rk Wald F,
up to degrees-of-freedom conventions. Stock and Yogo (2005) critical values
(2SLS maximal size for `L = 1..30`, relative bias for `L = 3..30`) are
printed as guidance only: they assume linear 2SLS with homoskedastic
errors, not a control function in a nonlinear share system, and none
exist for the robust F. `quaidsPreflight()`'s `weakIV` flag compares the
classical partial F with the 10% maximal-size value (10 beyond the
table); it used to compare the overall first-stage F, which strong price
effects can make large even with irrelevant instruments. Not provided:
the Montiel Olea-Pflueger effective F and weak-IV-robust inference
(Anderson-Rubin, conditional LR).

**Checks.** On Blanciforti86 (LA-AIDS, no restrictions) the `u`
coefficients equal an R/Python regression with the residual added, and the
statistic equals an independent numpy replica of the
generated-regressor-corrected Wald. The classical, HC1 and CR1 partial F
and the partial R-squared equal R (`car`, `sandwich`) and Python
`statsmodels` to `1e-8` relative on Blanciforti86 and a synthetic `L = 3`
dataset (`tests/quaids_endogeneity_test.e`, `quaids_weakiv_test.e`,
`quaids_exogenous_published_test.e`).

**Size and power.** A frozen Monte Carlo study
(protocol [`dev/DC2_ENDOGENEITY_SIZE_POWER_PROTOCOL.md`](https://github.com/ec78/gauss-aids-model/blob/master/dev/DC2_ENDOGENEITY_SIZE_POWER_PROTOCOL.md), independently
reviewed before the run and after it) met the protocol's pass rule (an
overlap rule, not size control; see the template sentence) for all three
models. Its claim is limited to the protocol's template sentence, one per
model, in exactly this wording:

> Under the D-C2.2 protocol (catalogue DGP with N = 5 goods, one excluded
> instrument, homoskedastic i.i.d. errors, no weights or clusters,
> homogeneity and symmetry imposed, default `err`, `maxiter = 100` for the
> iterated models, T = 250, 1000 and 3000, first-stage concentration
> parameter at least 100; for LA-AIDS: LA-AIDS fitted to AIDS-generated
> data), the classical expenditure-endogeneity test for LA-AIDS, both as
> `quaidsExogeneityTest()` on an IV fit (the same number
> `quaidsWorkflowFit()` reports in IV mode) and as the exogenous-mode
> `endogTestStat`, had an empirical rejection rate at the nominal 5% level
> whose 95% Clopper-Pearson interval overlaps [3%, 7%] in every cell,
> conditional on the test being available; the test was unavailable in at
> most 0% of replications per cell. Power under the stated
> alternatives is reported in [`dev/experiments/dc2_size_power_d4/RESULTS.md`](https://github.com/ec78/gauss-aids-model/blob/master/dev/experiments/dc2_size_power_d4/RESULTS.md) and is descriptive.

> Under the D-C2.2 protocol (catalogue DGP with N = 5 goods, one excluded
> instrument, homoskedastic i.i.d. errors, no weights or clusters,
> homogeneity and symmetry imposed, default `err`, `maxiter = 100` for the
> iterated models, T = 250, 1000 and 3000, first-stage concentration
> parameter at least 100; for LA-AIDS: LA-AIDS fitted to AIDS-generated
> data), the classical expenditure-endogeneity test for iterated AIDS, both as
> `quaidsExogeneityTest()` on an IV fit (the same number
> `quaidsWorkflowFit()` reports in IV mode) and as the exogenous-mode
> `endogTestStat`, had an empirical rejection rate at the nominal 5% level
> whose 95% Clopper-Pearson interval overlaps [3%, 7%] in every cell,
> conditional on the test being available; the test was unavailable in at
> most 0% of replications per cell. Power under the stated
> alternatives is reported in [`dev/experiments/dc2_size_power_d4/RESULTS.md`](https://github.com/ec78/gauss-aids-model/blob/master/dev/experiments/dc2_size_power_d4/RESULTS.md) and is descriptive.

> Under the D-C2.2 protocol (catalogue DGP with N = 5 goods, one excluded
> instrument, homoskedastic i.i.d. errors, no weights or clusters,
> homogeneity and symmetry imposed, default `err`, `maxiter = 100` for the
> iterated models, T = 250, 1000 and 3000, first-stage concentration
> parameter at least 100; for LA-AIDS: LA-AIDS fitted to AIDS-generated
> data), the classical expenditure-endogeneity test for QUAIDS, both as
> `quaidsExogeneityTest()` on an IV fit (the same number
> `quaidsWorkflowFit()` reports in IV mode) and as the exogenous-mode
> `endogTestStat`, had an empirical rejection rate at the nominal 5% level
> whose 95% Clopper-Pearson interval overlaps [3%, 7%] in every cell,
> conditional on the test being available; the test was unavailable in at
> most 0% of replications per cell. Power under the stated
> alternatives is reported in [`dev/experiments/dc2_size_power_d4/RESULTS.md`](https://github.com/ec78/gauss-aids-model/blob/master/dev/experiments/dc2_size_power_d4/RESULTS.md) and is descriptive.


Caveats from the same results file
([RESULTS.md](https://github.com/ec78/gauss-aids-model/blob/master/dev/experiments/dc2_size_power_d4/RESULTS.md)): the
overlap rule does not establish a size within [3%, 7%], and 10 of the 36
gated (cell, variant) pairs have a Clopper-Pearson upper end above 7%, so
they are compatible with a size somewhat above 7%. At T = 100 (not gated,
outside the protocol envelope) the test over-rejected: 8.90% (LA-AIDS), 8.00%
(iterated AIDS) and 8.95% (QUAIDS) at the nominal 5% level. Everything the
template sentence does not list is outside the protocol envelope,
including more than one excluded instrument, heteroskedastic errors,
weights or clusters, N other than 5, homogeneity/symmetry not imposed,
other `err`/`maxiter` settings, T other than 250, 1000 and 3000, a
first-stage concentration parameter below 100, and other DGPs; weak-instrument cells were reported descriptively
and are not a claim of size control.

## Estimation Algorithm Summary

1. **Starting values**: linearized AIDS with the Stone price index (fixed
   for `aCtl.maxiter == 1`; a starting point for the iteration otherwise).
2. **IV first stage**: regress log total expenditure on instruments;
   residual becomes an added regressor.
3. **Homogeneity-constrained (or unconstrained) FGLS**, iterating the
   translog price index when `aCtl.maxiter > 1`, until relative parameter
   change (guarded against a near-zero denominator, `b0 + (b0 .== 0)`)
   falls below `aCtl.err` or `aCtl.maxiter` is reached. Each step is a
   plain fixed-point update (`b_new = relax*b + (1-relax)*b_old`,
   `aCtl.relax` default `1` = no damping); this has no global-convergence
   guarantee -- see the [README's Model & Feature Support
   Tiers](../README.md#model--feature-support-tiers) for a measured
   failure-rate characterization and `aCtl.relax`'s effect.
4. **Overidentification test**, if `ninst > nu`.
5. **Symmetry test given homogeneity**, and a **symmetry-constrained
   re-estimation** via minimum distance, if homogeneity is imposed
   (`quaidsSetRestrictions(aCtl, "homogeneity+symmetry")`).
6. **Recovery**: reparametrized/relative-price-form coefficients are
   converted back to absolute-price, full-`N`-equation form
   (`qOut.b`/`qOut.v`/`qOut.bS`/`qOut.vS`; `qOut.bestB`/`qOut.bestV` holds
   whichever is most-constrained).

Standard errors throughout are asymptotic (delta-method/FGLS), valid under
large-T, correctly-specified-instrument regularity conditions -- no claim
of finite-sample exactness.

## Elasticities

Income and price (Marshallian/Hicksian) elasticities are computed
analytically from the fitted budget-share function and its derivatives at
an arbitrary evaluation point, with delta-method standard errors from a
numerically differenced Jacobian. Given adding-up/homogeneity (always
imposed by construction), the resulting elasticities satisfy three exact
algebraic identities -- Engel aggregation, Cournot aggregation, and
elasticity homogeneity -- as consequences of the functional form, checked
to floating-point precision in `tests/quaids_elasticities_test.e`. See
[quaidsElasFit](command-reference/quaidsElasFit.md) for the formulas.

## Welfare Measures

[quaidsWelfareFit](command-reference/quaidsWelfareFit.md) computes exact
compensating variation (CV) and equivalent variation (EV) for a price
change, holding nominal expenditure fixed, for LA-AIDS, iterated AIDS,
and QUAIDS alike -- unlike curvature imposition, this needs no new
estimation, just a closed-form evaluation of the already-fitted
expenditure function at two points.

**The QUAIDS indirect utility function** (Banks, Blundell & Lewbel 1997):

```
ln V(x,p) = 1 / ( b(p)/L(p,x) + lambda(p) )
```

where `a(p)`/`b(p)` are the same translog price-index/scale terms used
throughout this library, `L(p,x) = ln(x) - a(p)` (the same `lx` computed
elsewhere), and `lambda(p) = lambda . p` (a scalar; zero when
`aCtl.linear=1`, since there is no quadratic term to weight).

**Inverting for the expenditure function** (the money needed to achieve
utility `u` at prices `p`):

```
ln e(u,p) = a(p) + b(p) / ( 1/u - lambda(p) )
```

**Verified before implementation, not assumed from memory**: an initial
derivation attempt produced a different (incorrect) formula. It was
checked -- and found wrong -- by confirming whether
`w_i = d ln(e)/d ln(p_i)` (Shephard's lemma, holding `u` fixed) reproduces
the *already validated* QUAIDS share equation
(`w_i = alpha_i + sum_j gamma_ij ln p_j + beta_i*L + (lambda_i/b(p))*L^2`).
The corrected formula above reproduces it exactly, term by term, and
collapses to the simpler, independently-verified AIDS expenditure
function `a(p) + u*b(p)` when `lambda=0`.

**Welfare measures**, comparing base prices `p0` (expenditure `x0`) to new
prices `p1`, with nominal expenditure held fixed at `x0` (sign
convention: both positive when the price change reduces welfare, zero
when `p0=p1`, matching Deaton & Muellbauer's own applied convention):

```
u0 = ln V(x0, p0)              // utility actually enjoyed at the base point
CV = e(p1, u0) - x0             // extra cost, at NEW prices, to keep the OLD utility
u1 = ln V(x0, p1)               // utility x0 actually buys at the NEW prices
EV = x0 - e(p0, u1)             // at OLD prices, cost difference between old and new utility
```

`tests/quaids_welfare_test.e` checks this via exact algebraic identities
rather than tolerance-based approximation: `CV`/`EV` are exactly zero at
`p0=p1`; feeding `e(p1,u0)` back into `ln V(.,p1)` returns `u0` exactly
(the defining inverse-function property); and `CV`/`EV` for a small price
change converge to the standard Marshallian first-order (share-weighted)
approximation as the change shrinks toward zero.

## Distributional Welfare and Incidence

The distributional scenario engine (`src/quaidsscenario.src`; design
[`dev/SCENARIO_ENGINE_DESIGN.md`](https://github.com/ec78/gauss-aids-model/blob/master/dev/SCENARIO_ENGINE_DESIGN.md)) evaluates the closed form above for every
household of a sample and aggregates the results with survey weights.
Entry points: [quaidsHouseholdWelfareFit](command-reference/quaidsHouseholdWelfareFit.md),
[quaidsWelfareIncidence](command-reference/quaidsWelfareIncidence.md),
[quaidsWelfareIncidenceFit](command-reference/quaidsWelfareIncidenceFit.md),
[quaidsScenarioWorkflowFit](command-reference/quaidsScenarioWorkflowFit.md).

**Households.** Household `h` has shifters `z_h` (with the constant), base
and new absolute log prices `p0_h`, `p1_h` and log expenditure `ln x_h`;
`a(p)` includes the demographic translation exactly as in
`quaidsWelfareFit()`:

```
u0_h = ln V(x_h, p0_h),   CV_h = e(p1_h, u0_h) - x_h
u1_h = ln V(x_h, p1_h),   EV_h = x_h - e(p0_h, u1_h)
```

Positive values are losses; nominal expenditure is fixed. A household is
flagged invalid, given missing values and excluded from aggregates (with
its weight share reported) when `ln x - a(p0)` or the QUAIDS denominator
`1/u - lambda(p)` is within `1e-10` of zero, a result is not finite, a
fitted base share lies outside `[0, 1]`, or (optionally) the Slutsky matrix
at the household is not negative semi-definite.

**Scenarios.** Price: `p1 = p0 + d`. Ad valorem tax with pass-through
`rho`: `p1 = p0 + rho (ln(1+t1) - ln(1+t0))`, base prices tax-inclusive at
`t0`. Specific tax: `p1 = ln(exp(p0) + rho (tau1 - tau0))`, which needs
price levels in the tax's units. Pass-through is the caller's assumption:
there are no general-equilibrium, behavioural-incidence or producer-side
effects. For tax scenarios the change in tax paid at the fitted Marshallian
demands, `R_h`, and the excess burden `CV_h - R_h` (Deaton-Muellbauer
convention) are an accounting identity at fixed nominal expenditure.

**Approximations.** With `r_h = exp(p1_h - p0_h) - 1` and base shares
`w0_h`, the first-order (Laspeyres) loss is `CV1_h = x_h w0_h' r_h` and the
second-order (Banks, Blundell & Lewbel 1996) loss is
`CV2_h = x_h (w0_h' r_h + 0.5 sum_ij w0_hi Ec_hij r_hi r_hj)`, with `Ec_h`
the compensated price-elasticity matrix at the household's base point.
The tables report both next to the exact value, since how far the cheap
approximations are from the exact loss, and whether the gap differs across
the distribution, is the question BBL (1996) asked.

**Aggregation.** With survey weight `s_h`, group indicator `d_h` and
`N_g = sum s_h d_h`: total `T_g = sum s_h d_h y_h`, mean `T_g/N_g`, loss as
a share of expenditure (ratio of totals) `T_g / sum s_h d_h x_h` (the
headline incidence measure), mean of household ratios
`sum s_h d_h (y_h/x_h) / N_g`, and loss share `T_g / T_All`. Weighted
quantile groups use the weighted empirical CDF, with ties at a cut point
kept in the lower group.

**Uncertainty: two components, reported separately.**
- `seParam`: delta method with the numerical Jacobian of each statistic
  with respect to `vec(b)` (the `quaidsWelfareFit()` step rule) under a
  supplied covariance (`bestV`, robust, bootstrap or replicate-weight).
  Households and weights are held fixed.
- `seDesign`: Taylor linearization given `b`. Each statistic
  `theta = Y/X` is linearized as `z_h = s_h (y*_h - theta x*_h)/X` (totals:
  `z_h = s_h d_h y_h`), summed to PSU totals `z_sc`, and

  ```
  V = sum_s (1 - f_s) * n_s/(n_s - 1) * sum_c (z_sc - zbar_s)^2
  ```

  with `n_s` sampled PSUs in stratum `s` and first-stage sampling fraction
  `f_s` (`0` without FPC): the standard stratified multi-stage estimator,
  with replacement at the first stage, plus FPC (Wolter 2007; Lohr 2022).
  Domains are handled by zeroing, not subsetting. A stratum with a single
  PSU is an error by default, or contributes `0` (`"certainty"`), or is
  centred on the grand mean of PSU totals (`"centered"`, R `survey`'s
  `lonely.psu = "adjust"`).

The two components are estimated from the same sample, so their
covariance is not zero in general; no combined
`sqrt(seParam^2 + seDesign^2)` is reported. Strata and FPC enter only the
aggregation stage, not the parameter covariance.

**What has been checked, and what has not.** Household CV/EV agree with an
independent path-integral computation (Shephard's lemma, 40-node
Gauss-Legendre, `1e-8` relative) and a root-finding EV, and, together with
CV1, CV2, revenue, decile groups, all group statistics and all `seDesign`
values, with an independently written Python reference (check R1,
`tests/fixtures/scenario/scenario_reference.py`; `1e-8` relative on point
values, `1e-6` on SEs) on a 2,000-household, four-stratum, 50-PSU fixture
with FPC. Design-based SEs agree with R `survey` (check R2, R 4.5.0 and
`survey` 4.5 from CRAN, reference generation only:
`tests/fixtures/scenario/generate_r_survey_reference.R`) for the
strata/PSU/FPC design, the same design without FPC, and a singleton-PSU
stratum under both options. `seParam` for a one-household group equals
`quaidsWelfareFit()`'s delta-method SE. Not checked or claimed: coverage of
any interval built from these SEs, reliability of iterated AIDS/QUAIDS
fits (Experimental), agreement with Stata, or agreement with a published
incidence table (none with open microdata was found).

**LA-AIDS and TVP.** Stone-index estimates have no deflator constant, so
they should be evaluated at `aCtl.alpha0 = 0` (the default); another value
changes the results materially without any error, and the outputs carry a
`stoneAlpha0` flag and a printed note. The exact AIDS expenditure function
with a translog `a(p)` is applied to Stone-index estimates, as in
`quaidsWelfareFit()`.

## Slutzky Negativity

Demand theory implies the Slutzky (compensated price-response) matrix
should be negative semi-definite. `quaidsSlutzky()` computes this matrix
observation by observation across a sample and reports descriptive
statistics on its eigenvalues -- a diagnostic, always available regardless
of whether curvature is imposed.

## Curvature Imposition (Diewert-Wales)

Concavity of a flexible functional form like AIDS/QUAIDS cannot be imposed
*globally* without over-restricting the functional form -- a standard
result in the demand-systems literature (Diewert & Wales, 1987), not a gap
in this implementation. [quaidsCurvatureFit](command-reference/quaidsCurvatureFit.md)
imposes it *locally*, at the sample mean, for LA-AIDS/AIDS
(`aCtl.linear = 1`) and QUAIDS (`aCtl.linear = 0`) too -- see
[Feature Support Matrix](FEATURE_SUPPORT_MATRIX.md).

The reparametrization: write the upper-left `(n-1) x (n-1)` block of the
gamma matrix as `gamma = -A*A' - K0`, where `A` is lower triangular and
`K0` is the non-gamma part of `quaidsSlutzky()`'s own matrix, evaluated at
the sample mean. This makes the Slutzky matrix equal `-A*A'` at that
point by construction -- negative semidefinite for *any* `A`, regardless
of the data. Estimation is a profiled/concentrated nonlinear IV problem:
GAUSS's `optmt` package searches only over `A`'s free elements
(`vech(A)`), with the remaining coefficients exactly identified by OLS
once the reparametrized gamma is substituted in as a fixed offset --
within an outer iteration that mirrors `quaidsFit()`'s own translog-
price-index iteration. For QUAIDS, `beta` and `lambda` are profiled out
alongside the intercept/gamma the same way -- `beta` appears both in the
plain `beta'beta` term (shared with AIDS) and, via `b(p)=exp(beta'p)`,
inside a `lambda`-scaled cross-term; both are lagged by one outer round
to build that round's regressors, exactly mirroring how `quaidsFit()`'s
own loop lags `beta` to build its `lx2` regressor -- so `optmt`'s search
dimension (`vech(A)` only) never grows for QUAIDS. QUAIDS's outer loop is
measurably less stable than AIDS's own, found empirically: `aCtl.relax`
(the same field `quaidsFit()` uses, see "Estimation Algorithm Summary"
above) is effectively required for QUAIDS, not just optional.

Standard errors are a simplified, homoskedastic-NLS delta-method
approximation, not a full SUR/GMM sandwich, and are known to be
unreliable when the estimated Cholesky factor has boundary (near-zero)
entries -- a standard complication of Cholesky-based negative-
semidefinite-cone estimation, analogous to inference on non-negativity-
constrained variance components elsewhere in econometrics. Point
estimates and the exact curvature property are unaffected. See
[quaidsCurvatureFit](command-reference/quaidsCurvatureFit.md) and the
[usage guide's Limitations section](USAGE_GUIDE.md#limitations).

### Bootstrap Standard Errors

[quaidsCurvatureBootstrapFit](command-reference/quaidsCurvatureBootstrapFit.md)
closes the gap above with a nonparametric i.i.d. row (pairs) bootstrap:
resample `T` rows with replacement (one draw of row indices applied
identically to `w`/`intcpt`/`prices`/`totexp`/`instr`), refit the *whole*
pipeline (`quaidsFit()` then `quaidsCurvatureFit()`) on each resample, and
take the empirical standard deviation of the resulting coefficient draws.
Refitting the whole pipeline, not just perturbing the already-fitted
curvature struct, is deliberate -- it captures first-stage IV sampling
variability as well as the curvature reparametrization's own variability.
A replication is included only if both stages converge and the resulting
coefficient vector is finite; up to `5*B` resamples are attempted before
giving up on reaching `B` completed replications.

No default replication count is given: a single AIDS curvature fit
measures well under a second, but a single QUAIDS curvature fit measures
several seconds (and typically needs `aCtl.relax < 1` to converge, as
above) -- at conventional bootstrap sizes (200-1000), QUAIDS alone can
take on the order of half an hour to a couple of hours. `B` is a required
argument so this tradeoff is chosen deliberately rather than defaulted.

Building this bootstrap surfaced a real, separate finding about
[quaidsCurvatureFit](command-reference/quaidsCurvatureFit.md) itself: on a
sufficiently degenerate resample, its internal eigendecomposition calls
(`eighv()`, used both for the warm start and for the Hessian-based
standard error) can fail outright rather than merely return a poor answer
-- and this specific failure mode (GAUSS returning fewer values than a
multiple-assignment expects) is not intercepted by this codebase's usual
`trap`/`scalmiss` guard (confirmed directly: trapping the call alone did
not prevent it). `quaidsCurvatureFit()` was hardened with an explicit
pre-call finiteness check (catching both NaN, via `x .eq x`, and plain
Inf, which is *not* caught by that check since `Inf .eq Inf` is true under
IEEE 754 and requires a separate magnitude bound) ahead of both `eighv()`
calls, falling back to a harmless identity decomposition on failure --
this degrades the standard error for that one fit rather than crashing
the entire bootstrap run.

## Zero Budget Share Correction (Shonkwiler-Yen)

Real survey/microdata routinely has corner solutions: some households
report zero expenditure on some goods. The linear/log-linear AIDS/QUAIDS
share equation has no mechanism for a censored dependent variable, so
fitting `quaidsFit()` directly on such data is a known source of bias.
[quaidsZeroFit](command-reference/quaidsZeroFit.md) implements the
Shonkwiler & Yen (1999) two-step correction.

**The method**: for each good `i`, a first-stage probit estimates
`F_i = Pr(w_i > 0 | intcpt, prices, totexp)`. The second stage fits

```
w_i = F_i*(alpha_i + sum_j gamma_ij*ln(p_j) + beta_i*lx [+ lambda_i*lx2]) + f_i*delta_i + e_i
```

where `f_i` is the probit density at the same point and `delta_i` is an
estimated coefficient on the resulting inverse-Mills-ratio-like hazard
term -- the mechanism that lets the corrected model account for the
selection into a positive share.

**The architectural constraint this library is built around**: every
stage of `quaidsFit()` (the GLS solve, the variance formula, the
homogeneity/symmetry minimum-distance restriction, the overidentification
test, the absolute-price recovery) relies on a Kronecker-product identity
(e.g. `S[1:n-1,1:n-1].*.gg`, `src/quaids.src`) that holds only because
every equation shares the *same* design matrix `X`. A literal Shonkwiler-
Yen implementation rescales *every* regressor in equation `i` by that
equation's own `F_i`, which breaks that shared-`X` assumption outright.

**The reformulation used here** avoids this by dividing the whole equation
by `F_i` (a known, first-stage-fitted quantity, held fixed during the
second stage):

```
w_i/F_i = alpha_i + sum_j gamma_ij*ln(p_j) + beta_i*lx [+ lambda_i*lx2] + (f_i/F_i)*delta_i + e_i/F_i
```

This turns the problematic *regressor* rescaling into a **dependent-
variable transform** (`wTilde_i = w_i/F_i`, computed once from the
first-stage probit) plus **one new shared regressor column per equation**
(`h_i = f_i/F_i`) -- structurally the same kind of addition as the `u`
(IV-residual) column `quaidsFit()` already appends to its own shared `X`.
The shared-design-matrix machinery, and everything built on it (including
the whole translog-price-index outer iteration, reused unchanged with
`wTilde`/`h` substituted for `w`), survives intact.

**The diagonal-delta restriction**: appending `n` hazard columns to a
shared `X` means the one-shot GLS solve initially estimates a full
`n x n` cross-equation `delta` block (every equation's response to
*every* good's hazard term), when Shonkwiler-Yen only wants the diagonal
(good `i`'s own hazard term in good `i`'s own equation). This is imposed
by a minimum-distance restriction forcing the off-diagonal entries to
exactly zero -- the same `design()`-based selection-matrix construction
`quaidsFit()`'s own symmetry-restriction stage already uses, just with a
diagonal (not `gamma_ij=gamma_ji`) restriction pattern.

**Homogeneity and symmetry** (`quaidsSetRestrictions(aCtl, "homogeneity+symmetry")`) impose homogeneity
via the same `n1 = n - h` (`h = 1` under `"homogeneity+symmetry"`, `0` under `"none"`) reparametrization `quaidsFit()`
uses (only `n1` relative price columns as regressors), and symmetry
simultaneously with the diagonal-delta restriction in one combined
minimum-distance projection. A genuinely new derivation was needed here,
not just a copy of `quaidsFit()`'s own symmetry stage: an initial design
symmetrized only the `n1 x n1` gamma sub-block and left the redundant
price row's column entries free, reasoning they had "no symmetric
partner pre-recovery" -- found, by direct testing against a
known-symmetric synthetic DGP, to leave the *recovered* (absolute-price)
gamma measurably asymmetric (~0.05-0.8 depending on the cell). The
correct restriction additionally constrains those column entries to be a
deterministic function of the *same* symmetric sub-block, via
homogeneity's own row-sum-zero identity (`gammaRel[i,n] =
-sum_{k=1}^{n1} gammaRel[k,i]`, derived from `gammaAbs[n,j] =
-sum_{k=1}^{n1} gammaRel[k,j]` applied at `j=i` together with the
sub-block's own symmetry). This is why the symmetry test's degrees of
freedom are `n1*(n1+1)/2` (the within-sub-block restrictions,
`n1*(n1-1)/2`, plus `n1` more from this cross-constraint), not the
smaller `n1*(n1-1)/2` the incomplete design implied -- independently
confirmed via a free-parameter count (`n1*n` free `gammaRel` parameters
before symmetry, `n1*(n1+1)/2` after, matching the standard AIDS
homogeneity+symmetry count `n(n-1)/2`).

**A real, previously-shipped bug, found and fixed**: `quaidsZeroFit()`
never converted its estimated gamma coefficients out of the internal
"relative price" basis `_quaidsIVFirstStage()` applies (columns `1..n-1`
become `p_i-p_n`, column `n` stays absolute) into genuine absolute-price
form -- unlike `quaidsFit()`, which has a dedicated final recovery block
for exactly this. This meant `zOut.b`'s gamma columns `1..n-1` held
`gamma_ij-gamma_in` (a coefficient on the relative-price regressor), not
genuine `gamma_ij`, in the originally-shipped unconstrained mode. Fixed
in both modes via a new recovery step mirroring `quaidsFit()`'s own
two-branch design, but implemented as a direct per-column matrix
left-multiply (`bRecovered = SmallX*b`) rather than `quaidsFit()`'s own
vec/sortind selection-matrix idiom -- simpler to verify directly since
the same transform applies identically and independently to every one of
the `n` equation columns here (unlike `quaidsFit()`, which also recovers
an entire missing equation column via adding-up). Verified with a
hand-constructed matrix carrying a distinctive marker value per cell,
confirming every row lands at its expected output position before
trusting it against real data. This changes `zOut.b`'s *values* (not its
shape, confirmed to be `1+nint+nendog+nu+2n` regardless of
the homogeneity setting) for existing unconstrained callers.

**A related consequence**: `aCtl.b0` now expects `zOut.bRaw`'s shape/
basis (the raw, pre-recovery internal form), not `zOut.b`'s -- mirroring
`quaidsFit()`'s own `qOut.homogB`/`aCtl.b0` pairing, and unavoidable once
`zOut.b` stopped being that raw internal form.

**Scope of this implementation, deliberately limited**:

- **Standard errors are a simplified formula**
  (`V(vec(b)) = S .*. inv(gg)`, the classic SUR-with-shared-regressors
  covariance) -- unlike `quaidsFit()`'s own variance, it does not correct
  for the nonlinear translog-price-index feedback, nor for first-stage
  probit/IV generated-regressor uncertainty. The symmetry test statistic
  reuses this same simplified covariance for consistency with the
  existing diagonal-delta machinery.
- **Adding-up does not hold exactly** for the corrected coefficients --
  a real, known property of Shonkwiler-Yen itself (each equation is
  independently rescaled by its own good-specific `F_i`), not a bug. No
  post-hoc renormalization is applied.

**Validation**: `tests/quaids_zero_test.e` fits a synthetic 5-good QUAIDS
fixture (`_quaidsZeroSyntheticDGP`, `tests/quaidsfixtures.src`) whose
*latent* (uncensored) shares are known exactly and genuinely symmetric by
construction, then censors them the economically correct way -- `w_i =
max(0, latent_i) / sum_j max(0, latent_j)`, an accounting identity, not
an ad hoc redistribution -- to produce genuine, non-degenerate per-good
zero-share fractions (found by direct screening at `seed=1`: roughly
17-84% depending on the good). The core check compares
`quaidsZeroFit()`'s recovered coefficients against the true latent-DGP
parameters, and against a naive `quaidsFit()` fit to the same censored
data, in both modes: the corrected fit recovers the truth measurably
better on both a max-absolute-difference and a mean-absolute-difference
basis. Also checks the diagonal-delta restriction holds exactly in both
modes (off-diagonal entries exactly zero, on-diagonal entries genuinely
estimated), and, in homogeneous mode, that the recovered `n x n` gamma
block is exactly symmetric (to floating-point precision) -- the direct
regression guard for the cross-constraint bug above.

**A known, unresolved limitation**: GAUSS's built-in `glm()` (used for the
first-stage probits, no new package dependency) can hard-crash on some
degenerate inputs (`error: Intel MKL ERROR ... DGELS`) -- a failure mode
that is *not* intercepted by this codebase's usual `trap 1,1;`/
`scalmiss()` guard idiom, the same class of non-trappable failure already
documented for `eighv()` inside
[quaidsCurvatureBootstrapFit](command-reference/quaidsCurvatureBootstrapFit.md).
Confirmed empirically (some seeds trigger it, others don't); not hardened
against in this pass.

## Robust and Cluster-Robust Standard Errors

Every covariance elsewhere in this library (`quaidsFit()`'s
`qOut.homogV`/`symcV`, the IV first stage, `quaidsCurvatureFit()`'s
`cOut.v`, `quaidsZeroFit()`'s `zOut.v`) rests on a single pooled,
homoskedastic `S = sse/nobs` combined with the shared-design-matrix
`S.*.inv(gg)` Kronecker sandwich -- a real, if standard, simplification:
it assumes the same error covariance for every observation, and does not
allow for correlation within groups (e.g. multiple observations per
household or region). [quaidsRobustFit](command-reference/quaidsRobustFit.md)
generalizes this to a heteroskedasticity-robust (White) or cluster-robust
sandwich.

**Why this needed genuinely new math, not an existing utility**: GAUSS's
base runtime (`robustSE`/`clusterSE`/`hacSE` in `robust.src`) and the
separately-licensed `tsmt` package's near-identical procs are both
single-equation `(X'X)^-1 (...) (X'X)^-1` sandwiches for one dependent
variable and shared regressors -- neither generalizes to this library's
*stacked multi-equation* system, where `n1` share equations share the
same design matrix `X` but have their own residual columns. Reusing them
would require unpacking into exactly the same per-cluster score
aggregation this library builds directly, for zero net simplification --
the same conclusion this project reached about `gmmFitIV`.

**The construction**: given an already-fitted `qOut` and the raw sample,

1. Rebuild per-observation model-implied fitted shares at `qOut.bestB`
   (the same formula `quaidsElas_()`/`quaidsSharesFit()` already
   duplicate independently, vectorized across the whole sample). Residuals
   `U = w[.,1:n1] - fittedW[.,1:n1]` (only the `n1` independently-
   estimated equations). The fitted shares include the control-function
   term `u*rho`, and `lx` is the deflated expenditure `quaidsFit()` used
   (Stone index for LA-AIDS, translog `a(p)` for iterated models).
2. Rebuild the shared regressor block `X` at the converged point (one
   evaluation, not a re-iteration) -- the same reduced-form regressor set
   `quaidsFit()`'s own STARTING VALUE block uses (`intcptFull~prices~endog~u`,
   with prices relative to good `n` when homogeneity is imposed and
   absolute when it is not).
3. `Infl[.,(i-1)*k+1:i*k] = X.*U[.,i]` for each of the `n1` equations --
   the standard "per-observation score contribution."
4. Aggregate `Infl`'s rows by cluster label (or leave ungrouped for the
   robust case): `Meat = c*(InflG'InflG)`, with a CR1 finite-sample
   correction `c = (G/(G-1))*((nobs-1)/(nobs-k))`, `k = cols(X)` the
   per-equation regressor count, unifying the robust (`G=nobs`, HC1) and
   cluster (`G<nobs`, CR1) cases through the same formula.
5. `gg = X'X`; `bread = eye(n1).*.inv(gg)`; `v = bread*Meat*bread`,
   which is `Var(b)` directly.

**Scale bug fixed in 0.6.1**: in 0.6.0 and earlier `gg` and the meat
were both divided by `nobs`, so `v` was `nobs*Var(b)` -- the variance of
`sqrt(nobs)(b - beta)` -- and was reported as `Var(b)`. Every robust and
cluster-robust SE was about `sqrt(nobs)` too large, and every robust Wald
statistic about `nobs` times too small. The small-sample factor also
used `K = n1*k` instead of the per-equation `k`. The test suite's
"independent" hand check re-typed the same formula, so it did not catch
this. Since 0.6.1 `tests/quaids_robust_test.e` checks `rOut.se` against
R's `sandwich::vcovHC`/`vcovCL` (type `"HC1"`) per equation on
Blanciforti86 (LA-AIDS and QUAIDS, `aCtl.maxiter = 1`,
`quaidsSetRestrictions(aCtl, "none")`), to `1e-7` relative.

Robust is the literal `G=nobs` (every row its own cluster) special case
of cluster-robust -- confirmed by an exact-identity regression test
(`tests/quaids_robust_test.e`: `clusterId=0` and an explicit
`seqa(1,1,nobs)` per-row label give byte-identical output), not just
argued algebraically.

**Simplified bread**: the bread is `inv(X'X)` per equation, conditional
on the first-stage residual `u` and on `lx` at the converged estimate.
It does *not* replicate `quaidsFit()`'s nonlinear-translog-price-index
Jacobian (its `Ji`/`J` construction), the minimum-distance homogeneity/
symmetry stage, or the first-stage (generated-regressor) variance of
`u`. For LA-AIDS/QUAIDS with `aCtl.maxiter = 1` and
`quaidsSetRestrictions(aCtl, "none")` it is exactly the per-equation OLS sandwich. Under
homoskedasticity its SE agree with `qOut`'s classical SE up to those
omitted terms. Earlier documentation reported robust SE "often more than
an order of magnitude larger" than `qOut`'s and attributed it to this
bread; that gap was the `sqrt(nobs)` scale bug above.
[quaidsRobustBootstrapFit](command-reference/quaidsRobustBootstrapFit.md)'s
bootstrap SE resamples and refits the actual estimator, so it includes
the omitted terms.

**Scope, deliberately limited** (the same "new sibling, not a
modification of already-shipped code" choice as curvature/welfare/
shares/zero-correction): covers only the `n1` independently-estimated
equations in its printed coefficient table.
[quaidsRobustCovariance](command-reference/quaidsRobustCovariance.md)
expands this reduced covariance into `qOut.bestB`'s full basis: equation
`n` is recovered through adding-up, and under homogeneity the reference-
price gamma row/column are recovered through the same linear restrictions
used by the point estimates. The bootstrap analogue,
[quaidsRobustBootstrapCovariance](command-reference/quaidsRobustBootstrapCovariance.md),
forms the empirical covariance of `rbOut.bBoot` first, then applies the
same recovery. These helpers let
[quaidsSharesFit](command-reference/quaidsSharesFit.md),
[quaidsElasFit](command-reference/quaidsElasFit.md), and
[quaidsWelfareFit](command-reference/quaidsWelfareFit.md) consume robust
or bootstrap covariance directly, without changing point estimates or
mutating `qOut.symcV`. The cluster bootstrap still resamples whole clusters
and refits `quaidsFit()` only, not `quaidsRobustFit()`'s own sandwich,
mirroring `quaidsCurvatureBootstrapFit()`'s identical "refit the estimator,
not its SE stage, each replication" pattern.

## Sampling-Weighted Estimation

[quaidsFit](command-reference/quaidsFit.md) accepts an optional trailing
`weight` argument -- a survey/sampling weight applied to the point
estimate, with a matching weighted sandwich SE available through
[quaidsRobustFit](command-reference/quaidsRobustFit.md)/
[quaidsRobustBootstrapFit](command-reference/quaidsRobustBootstrapFit.md).

**The point-estimate math**: standard survey-weighted least squares
pre-multiplies both sides of every cross-product by `sqrt(weight)` before
the product, exact via the identity

```
(sqrt(w).*A)'(sqrt(w).*B) = A'diag(w)B
```

`quaidsFit()` applies this at every site in the estimator where raw
sample rows enter a `moment()` call or cross-product: the IV first stage's
`m1`/`sse` moments (`_quaidsIVFirstStage()`), the starting-value moment,
the in-loop coefficient re-estimation, the Jacobian-corrected variance's
chunked products, and the overidentification test's `instr'w`/`endog'instr`
terms. The symmetry-restriction minimum-distance stage needs no changes --
it is a pure function of the already-computed `b`/`v`, so it inherits
correct weighting automatically. `weight` is internally renormalized so
it sums to `nobs` before use (the point estimate is invariant to any
overall rescaling of `weight`, so this keeps every existing
`nobs`-denominated formula in the estimator unaffected). Kish's effective
sample size, `effN = (sum w)^2 / sum(w^2)`, is reported alongside the raw
`weightSum` as a standard diagnostic for how much unequal weighting has
degraded precision.

**The sandwich math is a DIFFERENT convention, deliberately** --
[quaidsRobustFit](command-reference/quaidsRobustFit.md)'s bread keeps the
`sqrt(weight)` convention above (`gg = moment(sqrt(weight).*X, 0)/nobs`,
matching the weighted design the point estimate was fit under), but its
per-observation score contribution (`Infl`) is scaled by **plain**
`weight`, not `sqrt(weight)` -- the standard Horvitz-Thompson
pweight-robust-sandwich convention used by, e.g., Stata's `vce(robust)`
combined with `pweight`. Getting this backwards (scaling the score
contribution by `sqrt(weight)` too) is numerically distinguishable from
the correct formula whenever `weight` is non-uniform, and is exactly the
kind of subtle error this project's own testing discipline exists to
catch: `tests/quaids_survey_test.e` checks `quaidsRobustFit()`'s output
against two independent hand-evaluations -- one using the documented
(correct) convention, one deliberately using the wrong one -- and confirms
the implementation matches only the correct one.

**Scope, deliberately limited** (the same phased-scope precedent as
curvature imposition's AIDS-then-QUAIDS split, or zero-share correction's
unconstrained-only first pass): this is a weighted point estimate plus a
matching weighted/clustered sandwich SE (replicate-weight variance is a
separate procedure, `quaidsReplicateWeightFit`, described below). It is
**not** a full survey-design estimator: strata, PSUs and a
finite-population correction (FPC) enter only the design-based SE
(`seDesign`) of distributional incidence tables; the parameter estimates
and their covariance support sampling weights, clusters and replicate
weights, but not strata or FPC. `weight` and
`clusterId` are independent arguments: a stratified-and-clustered survey
design can supply both a `weight` (for the point estimate) and a
`clusterId` (for the sandwich's cluster dimension), but there is no
separate strata argument beyond that.

[quaidsPreflight](command-reference/quaidsPreflight.md) gained the same
weight validation (a required positional argument, mirroring `clusterId`'s
own convention in that proc, since it is a diagnostic pass rather than an
opt-in estimator extension) so bad weights are caught before fitting.
[quaidsWorkflowFit](command-reference/quaidsWorkflowFit.md) threads an
optional `weight` through its own `quaidsFit()`/`quaidsPreflight()`/
`quaidsRobustFit()` calls.
[quaidsSurveyWorkflowFit](command-reference/quaidsSurveyWorkflowFit.md)'s
own `weight` argument does double duty: it both fits the weighted
estimator (via `quaidsWorkflowFit()`'s argument) and recomputes the
representative post-estimation evaluation point.

## Replicate-Weight (Jackknife/BRR) Variance Estimation

[quaidsReplicateWeightFit](command-reference/quaidsReplicateWeightFit.md)
supports replicate-weight (BRR/jackknife) variance for survey/microdata
designs. Many real household-expenditure survey designs ship a set of **pre-computed
replicate weight columns** rather than requiring the analyst to implement
their own resampling scheme -- one alternate `Tx1` weight vector per
replicate, together with a scale factor prescribed by the survey's own
documentation.

**The math**: given a full-sample point estimate `b_full = qOutFull.bestB`
(fit under the caller's own base `weight`, reusing `quaidsFit()`'s own
`weight` argument unchanged) and `R` replicate refits `b_r`
(each `qOutR.bestB` from `quaidsFit()` called with
`replicateWeights[.,r]` in place of the base weight), the replicate-weight
covariance is

```
V = sum_r c_r * vec(b_r - b_full) * vec(b_r - b_full)'
```

the general linear form underlying every linearized replication variance
estimator -- jackknife (JK1, JKn), balanced repeated replication (BRR),
Fay's BRR -- only the value(s) of `c_r` differ by design (e.g. JK1's
`(R-1)/R`, constant across replicates; BRR's `1/R`). This proc does not
implement, auto-detect, or validate any specific design: `replicateWeights`
and `scaleFactor` are always required, caller-supplied inputs, matching
the "never silently guess an inference-affecting parameter" discipline
already established by `quaidsCurvatureBootstrapFit()`'s own `B`.

**Known limitation (LA-AIDS):** a zero-weight row is not removed from
an LA-AIDS fit. Such rows still enter `quaidsFit()`'s Stone price index,
which uses unweighted mean shares. As a result, delete-PSU (jackknife)
replicates are not exact refits for LA-AIDS: the deleted PSU's rows still
enter the index. Fixing this would require a change to the estimation core.

**Two genuine simplifications relative to the bootstrap procs this
otherwise resembles**, both real (not assumed) properties of the
replicate-weight design:

1. **No resampling loop, no `seed`, no retry.** Replicate weights are
   FIXED, caller-supplied columns -- a failed replicate cannot be
   redrawn, since it is not random. A replicate that fails to converge is
   simply dropped from the sum (`nFailed` bookkeeping), documented as a
   real simplification: the formal JK1/BRR literature does not, in
   general, define a missing-replicate adjustment this library
   implements.
2. **No expansion helper is needed.** Every replicate's fit is already a
   plain `quaidsFit()` call, in the EXACT SAME basis as the full-sample
   fit -- unlike `quaidsRobustFit()`'s own reduced regressor-aligned
   basis, `rOut.b`/`rOut.v` need no `quaidsRobustCovariance()`-style
   conversion before feeding `quaidsSharesFit()`/`quaidsElasFit()`/
   `quaidsWelfareFit()` directly.

**A known crash mode is guarded against rather than relying on `trap` to
catch it**: a replicate weight column that leaves too few
*effectively*-weighted observations relative to the number of estimated
design columns (Kish's effective sample size, `(sum w)^2 / sum(w^2)` --
the same quantity `quaidsFit()`'s own `effN` field reports) can drive
`quaidsFit()`'s internal iteration into a rank-deficient intermediate
state and fail with a plain GAUSS indexing error,
`error G0058: Index out of range` -- a failure mode `trap 1,1;` does
**not** catch (the same class of non-trappable failure documented for
`eighv()` in `quaidsCurvatureBootstrapFit` and `glm()` in
`quaidsZeroFit`). Since the cause is cheaply and reliably checkable
*before* ever calling `quaidsFit()`, `quaidsReplicateWeightFit()`
computes each replicate's own effective sample size in advance and skips
(counts as failed, no crash) any replicate falling below `2x` the number
of design columns (`(1+nint) + n1 + nendog + nu`, mirroring
`quaidsRobustFit()`'s own `X` construction) -- a defensive heuristic
margin, not a formal statistical requirement.

**Testing**: `tests/quaids_replicate_test.e` includes an EXACT
zero-variance identity check -- when every replicate weight column is
identical to the base weight, every replicate refit reproduces the
full-sample `bestB` exactly, so `v`/`se` must be exactly zero, not just
small. This is the strongest possible correctness check of the variance
formula itself (contrasted directly against a genuine JK1-style design,
which gives non-vacuous, nonzero `se`).

## References

- Deaton, A., Muellbauer, J. (1980). "An Almost Ideal Demand System."
  *American Economic Review*, 70(3), 312-326.
- Banks, J., Blundell, R., Lewbel, A. (1996). "Tax Reform and Welfare
  Measurement: Do We Need Demand System Estimation?" *Economic Journal*,
  106(438), 1227-1241. The second-order welfare approximation of the
  scenario engine.
- Banks, J., Blundell, R., Lewbel, A. (1997). "Quadratic Engel Curves and
  Consumer Demand." *Review of Economics and Statistics*, 79(4), 527-539.
- Blanciforti, L., Green, R., King, G. (1986). *U.S. Consumer Behavior Over
  the Postwar Period: An Almost Ideal Demand System Analysis*. Giannini
  Foundation Monograph No. 40. Used for published-data cross-validation --
  see `tests/fixtures/published/SOURCE.md`.
- Diewert, W. E., Wales, T. J. (1987). "Flexible Functional Forms and
  Global Curvature Conditions." *Econometrica*, 55(1), 43-68. The
  Cholesky reparametrization used by `quaidsCurvatureFit()`.
- Lumley, T. (2004). "Analysis of Complex Survey Samples." *Journal of
  Statistical Software*, 9(8). The R `survey` package, used only to
  generate the scenario engine's reference numbers (check R2).
- Shonkwiler, J. S., Yen, S. T. (1999). "Two-Step Estimation of a
  Censored System of Equations." *American Journal of Agricultural
  Economics*, 81(4), 972-982. The two-step zero-budget-share correction
  used by `quaidsZeroFit()`.
- Stock, J. H., Yogo, M. (2005). "Testing for Weak Instruments in Linear
  IV Regression." In *Identification and Inference for Econometric
  Models*, Cambridge University Press. Critical values used as guidance by
  `quaidsWeakIVFit()` and `quaidsPreflight()`.
- Wolter, K. M. (2007). *Introduction to Variance Estimation*, 2nd ed.
  Springer. Lohr, S. L. (2022). *Sampling: Design and Analysis*, 3rd ed.
  CRC. Stratified cluster linearization variance with FPC and domain
  estimation, used by the scenario engine's `seDesign`.
- Wooldridge, J. M. (2010). *Econometric Analysis of Cross Section and
  Panel Data*, 2nd ed., MIT Press, section 6.2. The control-function
  endogeneity test behind `quaidsExogeneityTest()`.
