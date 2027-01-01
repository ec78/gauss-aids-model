# quaidsFit

## Purpose

Estimates a linearized AIDS, iterated AIDS, or QUAIDS demand system with
instrumental-variables treatment of log total expenditure (the default) or,
opt-in, with log total expenditure treated as exogenous, returning a
`quaidsOut` structure. Silent (no console output) in the default IV mode.

## Format

```gauss
qOut = quaidsFit(w, intcpt, prices, totexp, instr, aCtl);
qOut = quaidsFit(w, intcpt, prices, totexp, instr, aCtl, weight=myWeight);
```

## Parameters

- `w` (*TxN matrix*) - budget shares.
- `intcpt` (*TxK matrix, or scalar `0`*) - demographic shifters
  (household size, region, etc.) that shift each share equation's
  intercept; `0` for none. Despite the name it holds shifters, not the
  constant: `quaidsFit` adds the constant itself.
- `prices` (*TxN matrix*) - **absolute** log prices (not relative -- the
  proc converts internally).
- `totexp` (*Tx1 vector*) - log total expenditure, treated as endogenous
  in the default IV mode.
- `instr` (*TxH matrix*) - instruments for log total expenditure. Scalar
  `0` (no instruments) is allowed only in exogenous mode
  ([quaidsSetExpenditureMode](quaidsSetExpenditureMode.md)); in IV mode it
  is an error.
- `aCtl` (*`quaidsControl` structure*) - see
  [quaidsControlCreate](quaidsControlCreate.md) for fields and defaults.
- `weight` (*Tx1 vector, OPTIONAL, keyword argument, default `0`*) - a
  sampling/survey weight. Omit, or pass scalar `0`
  (explicitly or via the default), for the unweighted estimator. When
  supplied, must be finite, nonnegative, and sum to a positive value.
  Scalar `0` is the only scalar sentinel; scalar nonzero weights are
  rejected. The vector is internally renormalized so it sums to `nobs`
  (the point estimate is
  invariant to any overall rescaling of the weight, so every existing
  `nobs`-denominated formula in this proc is unaffected). Applies the
  standard survey WLS trick (`(sqrt(w).*A)'(sqrt(w).*B) = A'diag(w)B`) at
  every cross-product site in the starting value, iteration loop,
  Jacobian-corrected variance, and overidentification test -- an exact
  no-op when `weight` is uniform. Callable by name (`weight=myWeight`) or
  positionally.

## Returns

`qOut` is a `quaidsOut` structure (~75 fields; see `src/quaids.sdf`),
grouped by phase:

- Metadata: `model` (`"LA-AIDS"`/`"Stone QUAIDS"`/`"AIDS"`/`"QUAIDS"`; `"Stone QUAIDS"` is `aCtl.linear = 0` with `aCtl.maxiter = 1`), `n`, `nint`, `ninst`,
  `nu`, `nobs`, name vectors (`xnam`, `wnam`, `znam`, `unam`), `intcptFull`.
- IV first-stage diagnostics: `ivB`, `ivSE`, `ivT`, `ivPvt`, `ivRsq`, `ivFstat`, ...
- Homogeneity-constrained (or unconstrained) estimates: `homogB`, `homogV`, ...
- Overidentification test (valid only when `ninst > nu`): `overidValid`,
  `overidGamma`, `overidFstat`, `overidPvf`, ...
- Symmetry test given homogeneity, and symmetry-constrained estimates
  (valid only when `qOut.homogeneous == 1`): `symValid`, `symStat`,
  `symPval`, `symcB`, `symcV`, ...
- Final absolute-price-form estimates: `b`, `v`, `bS`, `vS` -- the same
  four matrices the legacy [quaids](quaids.md) wrapper returns as
  `(b1, v1, b2, v2)`. If `qOut.homogeneous == 1`, `b`/`v` are
  homogeneity-constrained and `bS`/`vS` are homogeneity+symmetry
  constrained. If `qOut.homogeneous == 0`, `b`/`v` are the unconstrained
  (reparametrized) estimates and `bS`/`vS` are `0`.
- `bestB`/`bestV`: whichever is the most-constrained estimate actually fit
  (symmetric if homogeneity was imposed, else the recovered unconstrained
  fit) -- what elasticities ([quaidsElasFit](quaidsElasFit.md)) and the
  Slutzky diagnostic ([quaidsSlutzky](quaidsSlutzky.md)) should be
  evaluated against.
- `weighted`/`weightSum`/`effN`: `weighted` is `1` if a
  `weight` argument was supplied, `0` otherwise. `weightSum` is the sum of
  the raw (as-supplied) weight vector; equals `nobs` when unweighted.
  `effN` is Kish's effective sample size, `(sum w)^2 / sum(w^2)` -- a
  standard survey diagnostic for how much unequal weighting has degraded
  precision; also equals `nobs` when unweighted. Informational only, not
  used to override degrees of freedom anywhere in this proc. From 0.8.0,
  when every weight is below `1e-100`, it is computed after scaling by the
  largest weight, so a very small scale does not underflow.
- `weightNorm` (0.8.0): the T x 1 weight the fit used, normalized to sum to
  `nobs`, in fit order; `ones(T,1)` when unweighted.
  [quaidsRobustFit](quaidsRobustFit.md) compares its own `weight` against it.
- Expenditure mode (additions; IV-mode values of every other field are
  unchanged): `exogenous` (`0` IV, `1` exogenous). For exogenous fits:
  `nu = 0` and no `u` row in `homogB`/`b`/`bS`/`bestB` or their
  covariances; `overidValid = 0`; `u` and the `iv*` first-stage fields are
  filled when instruments were given (not used in estimation);
  `endogTestValid`, `endogTestStat`, `endogTestPval`, `endogTestDf`,
  `endogTestReason` (the endogeneity test from the auxiliary IV fit, or
  `"no instruments"`, `"auxiliary IV fit did not converge"`,
  `"u-block covariance not positive definite"`,
  `"not computed for an internal refit"`); `ivPartialF`,
  `ivPartialFPval`, `ivPartialRsq`. In IV mode these new fields are left
  missing (`endogTestValid = 0`, `endogTestReason = ""`): the IV path of
  `quaidsFit()` is unchanged; use
  [quaidsExogeneityTest](quaidsExogeneityTest.md) and
  [quaidsWeakIVFit](quaidsWeakIVFit.md) for an IV fit.

## Remarks

**Input shapes (0.8.0).** `quaidsFit()` checks, before fitting, that
`prices` has one column per share, that `prices` and `totexp` (T x 1)
have one row per row of `w`, and that `intcpt` and `instr` do too unless
they are a nonmissing scalar `0` (any other scalar, such as `1` or a
missing value, is refused; `instr = 0` is further refused in the default IV
mode with its own message). A mismatch stops
with an `errorlog` message naming `quaidsFit` (for example `quaidsFit:
prices and totexp must have one row per row of w (totexp a T x 1
vector).`). Before 0.8.0 a column mismatch printed `ERROR - not same
number of prices and shares.` and a row mismatch failed with a raw GAUSS
shape error.

In the default IV mode `quaidsFit()` prints nothing. Use [printQuaids](printQuaids.md) to
reproduce the estimation-stage console report from the returned struct, or
use the backward-compatible [quaids](quaids.md) wrapper to fit, print, and
reproduce the full legacy report in one call.

Log total expenditure is treated as endogenous **by default**: the
first-stage residual `u` enters every share equation (control function).
`aCtl = quaidsSetExpenditureMode(aCtl, "exogenous")` selects the opt-in,
**Experimental** exogenous mode, which drops `u` and **always prints a
warning** (it cannot be switched off): with instruments, the warning
reports the expenditure-endogeneity test from an auxiliary IV fit; with
`instr = 0`, it says exogeneity is untested. Iterated AIDS and QUAIDS keep
their Experimental tier and convergence caveats in this mode. See
[Instrumental Variables (default) and Exogenous Mode](../USAGE_GUIDE.md#instrumental-variables-default-and-exogenous-mode).

Call `aCtl = quaidsSetRestrictions(aCtl, "none")` before fitting for
[quaidsHomogeneityTest](quaidsHomogeneityTest.md) or
[quaidsJointTest](quaidsJointTest.md), which both require an unconstrained
fit and error clearly otherwise.

Convergence is not guaranteed for the iterated estimator (`aCtl.maxiter >
1`): a committed 200-seed sweep measured 58% combined failure for
iterated AIDS and 76% for QUAIDS at default settings -- see
[Model & Feature Support Tiers](../../README.md#model--feature-support-tiers).
Check `qOut.converged` and `qOut.iterations` after fitting.

If `aCtl.b0` is supplied, it must be the reduced raw coefficient matrix
shape used internally before final absolute-price recovery. In practice,
use a previous compatible fit's `qOut.homogB` as the template. Scalar `0`
uses the built-in linearized-AIDS starting values.

The optional `weight` argument is a weighted point-estimate
extension only -- it does not implement formal strata or replicate-weight
(BRR/jackknife) design-based variance. For a matching robust/cluster-robust
SE under the same weight, pass the same `weight` to
[quaidsRobustFit](quaidsRobustFit.md) (which uses a different, Horvitz-
Thompson-style scaling convention for its sandwich -- see that page).
[quaidsWorkflowFit](quaidsWorkflowFit.md) and
[quaidsSurveyWorkflowFit](quaidsSurveyWorkflowFit.md) thread the same
argument through the applied workflow layer.

## Examples

```gauss
aCtl = quaidsControlCreate();
aCtl.linear = 0;
aCtl.maxiter = 100;
aCtl = quaidsSetRestrictions(aCtl, "homogeneity+symmetry");

qOut = quaidsFit(w, intcpt, prices, totexp, instr, aCtl);

call printQuaids(qOut);
print qOut.bestB;
```

With a sampling weight, using GAUSS's keyword-argument syntax:

```gauss
qOutW = quaidsFit(w, intcpt, prices, totexp, instr, aCtl, weight=surveyWeight);
```

Dataframe/column-name entry point instead of assembling matrices by hand:

```gauss
data = loadd("mydata.csv");
qOut = quaidsFullFit(data, shareVars, extraVars, priceVars, "totexp", "instr", aCtl);
```

## Source

`quaids.src`

## See Also

[printQuaids](printQuaids.md), [quaids](quaids.md),
[quaidsFullFit](quaidsFullFit.md), [quaidsControlCreate](quaidsControlCreate.md),
[quaidsHomogeneityTest](quaidsHomogeneityTest.md),
[quaidsJointTest](quaidsJointTest.md),
[quaidsElasFit](quaidsElasFit.md), [quaidsSlutzky](quaidsSlutzky.md)
