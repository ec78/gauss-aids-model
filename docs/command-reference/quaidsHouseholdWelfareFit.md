# quaidsHouseholdWelfareFit

## Purpose

Computes exact compensating and equivalent variation (CV/EV) for **every
household** in a sample, each at its own demographics, base prices and
total expenditure, from a fitted LA-AIDS, iterated AIDS or QUAIDS
coefficient matrix. Next to the exact values it reports the first-order
(Laspeyres) and second-order (Banks-Blundell-Lewbel 1996) approximations,
and for tax scenarios the change in tax paid and the excess burden. Each
household gets validity flags; invalid households are never dropped
silently. Prints nothing.

This is the household-level form of the single-point
[quaidsWelfareFit](quaidsWelfareFit.md) and uses the same closed form.

## Format

```gauss
hw = quaidsHouseholdWelfareFit(b, intcpt, P0, sc, totexp, aCtl, onInvalid="flag", checkCurvature=0);
```

## Parameters

- `b` (*matrix*) - coefficient matrix in the `qOut.bestB` layout of
  [quaidsFit](quaidsFit.md) (intercepts, shifters, gamma, beta, and
  lambda for QUAIDS), with or without the trailing `u` row(s). Exogenous
  mode fits (no `u` row) work unchanged. A `b` with more than one row
  beyond what `intcpt` and `aCtl` imply stops (pass the `intcpt` the
  coefficients were estimated with).
- `intcpt` (*matrix*) - `H x nint` demographic shifters **without** the
  constant, or scalar `0`. This is the estimation-sample convention of
  `quaidsFit()`, not the single-row-with-constant point convention of
  `quaidsWelfareFit()`/`quaidsElasFit()`.
- `P0` (*matrix*) - `H x n` absolute log base prices; a `1 x n` row is
  broadcast to every household.
- `sc` (*`quaidsScenario` structure*) - from
  [quaidsScenarioPrice](quaidsScenarioPrice.md),
  [quaidsScenarioAdValorem](quaidsScenarioAdValorem.md),
  [quaidsScenarioSpecific](quaidsScenarioSpecific.md) or
  [quaidsScenarioNewPrices](quaidsScenarioNewPrices.md).
- `totexp` (*matrix*) - `H x 1` log total expenditure.
- `aCtl` (*`quaidsControl` structure*) - `aCtl.linear` selects AIDS
  (`1`) or QUAIDS (`0`), `aCtl.alpha0` is the translog constant in `a(p)`,
  and `aCtl.maxiter = 1` labels the model LA-AIDS (in 0.7.0 this label
  is also used for `aCtl.linear = 0`, which is a one-step Stone-index
  QUAIDS, not LA-AIDS). Use the control the
  coefficients were estimated with.
- `onInvalid` (*string*, optional) - `"flag"` (default): invalid
  households get missing values and are counted. `"error"`: stop if any
  household is invalid.
- `checkCurvature` (*scalar*, optional) - `1` also flags households where
  the Slutsky matrix is not negative semi-definite (cost `O(H n^3)`).
  Default `0`.

## Returns

`hw` is a `quaidsHHWelfareOut` structure (per-household fields are
`H x 1` unless stated; positive values are losses):

- `n`, `nint`, `nobs` (`H`), `model` (`"LA-AIDS"`, `"AIDS"`, `"QUAIDS"`),
  `scenarioName`, `scenarioKind`.
- `cv`, `ev` - exact CV and EV in money; `cvShare`, `evShare` - the same
  divided by `x = exp(totexp)`.
- `cv1` - first order, `x * w0' r` with `r = exp(P1 - P0) - 1`.
- `cv2` - second order, `x * (w0' r + 0.5 * sum_ij w0_i Ec_ij r_i r_j)`,
  `Ec` the compensated price-elasticity matrix at the household's base
  point.
- `revenue`, `excessBurden` - change in tax paid and `cv - revenue` for
  ad valorem and specific scenarios; missing for `price`/`newprices`.
- `u0`, `u1` - base and new utility (`ln V`); `w0` - `H x n` fitted base
  shares (kept for invalid households too).
- `valid` - `1` for a valid household. `invalidReason` - `0` valid,
  `1` domain (`ln x - a(p0)` or the QUAIDS denominator `1/u - lambda(p)`
  within `1e-10` of zero), `2` non-finite result, `3` a fitted base share
  outside `[0, 1]`, `4` curvature (only when `checkCurvature = 1`). The
  first applicable reason in that order is recorded.
- `nInvalid`, `nInvalidByReason` (`4 x 1`), `curvatureChecked`.
- `alpha0` - the `aCtl.alpha0` used; `stoneAlpha0` - `1` when the control
  is LA-AIDS (`maxiter = 1`) and `alpha0 /= 0` (see Remarks).
- `P0`, `P1` (`H x n`), `totexp` - the evaluation inputs.

Invalid households carry missing values in every per-household measure.

## Remarks

**Formula.** For household `h`, `ln V(x,p) = 1/(b(p)/(ln x - a(p)) +
lambda(p))` and `ln e(u,p) = a(p) + b(p)/(1/u - lambda(p))`, with the
demographic translation in `a(p)` exactly as in
[quaidsWelfareFit](quaidsWelfareFit.md). `CV = e(p1, u0) - x` and
`EV = x - e(p0, u1)`, nominal expenditure fixed. See the
[methodology notes](../METHODOLOGY_NOTES.md#distributional-welfare-and-incidence).

**LA-AIDS and `alpha0`.** Stone-index fits (`aCtl.maxiter = 1`, and TVP
coefficients) have no deflator constant, so their welfare should be
evaluated at `aCtl.alpha0 = 0`, the `quaidsControlCreate()` default. A
different value is allowed (it is a normalization choice), but it changes
the results materially and silently, so `stoneAlpha0` is set and the
printed tables carry a note. The exact AIDS expenditure function with a
translog `a(p)` is applied to Stone-index estimates, as in the shipped
`quaidsWelfareFit()`; this is standard applied practice but internally
inconsistent with Stone-index estimation.

**Tier.** The results are only as reliable as the fit. Iterated AIDS and
QUAIDS stay Experimental; check `qOut.converged` and the
[stability diagnostics](quaidsStabilityDiagnostics.md) first.
`quaidsZeroFit()` coefficients are not supported (their shares include a
censoring correction, so this expenditure function is not that model's).

**TVP coefficients.** `quaidsTVPOut.bFinal` (or a period's coefficients
from [quaidsTVPStateToFullB](quaidsTVPStateToFullB.md)) can be passed as
`b` with `aCtl.linear = 1`, `aCtl.maxiter = 1`, `aCtl.alpha0 = 0` and
`intcpt = 0`. Point values only: TVP has no coefficient covariance.

**No household SEs.** Uncertainty is attached to aggregates; see
[quaidsWelfareIncidenceFit](quaidsWelfareIncidenceFit.md).

**Validation** (`tests/quaids_scenario_test.e`,
`tests/quaids_scenario_approx_test.e`): row `h` equals the point
`quaidsWelfareFit()` CV/EV for that household; Cobb-Douglas closed form;
the closed-form CV equals a Shephard path integral (40-node Gauss-Legendre)
and EV equals a root-finding solution, to `1e-8` relative; the zero scenario
gives zeros (CV1/CV2 exactly, CV/EV to rounding); `|CV1 - CV| = O(d^2)` and `|CV2 - CV| = O(d^3)`; and
CV, EV, CV1, CV2, revenue and excess burden agree to `1e-8` relative with
the independent Python reference R1
(`tests/fixtures/scenario/scenario_reference.py`, written by a different
agent from the published formulas) on a 2,000-household fixture, AIDS and
QUAIDS, five scenarios. No published incidence table with open microdata
was found, so no published-table check is claimed.

## Examples

```gauss
aCtl = quaidsControlCreate();
aCtl.linear = 1;
aCtl.maxiter = 1;                     // LA-AIDS (alpha0 stays 0)
qOut = quaidsFit(w, intcpt, prices, totexp, instr, aCtl);

sc = quaidsScenarioPrice("Food +10%", ln(1.10)~0~0~0);
hw = quaidsHouseholdWelfareFit(qOut.bestB, intcpt, prices, sc, totexp, aCtl);
print "invalid households: " hw.nInvalid;
print "mean CV share of expenditure: " meanc(packr(hw.cvShare));
```

## Source

`quaidsscenario.src`

## See Also

[quaidsWelfareIncidence](quaidsWelfareIncidence.md),
[quaidsWelfareIncidenceFit](quaidsWelfareIncidenceFit.md),
[quaidsWelfareFit](quaidsWelfareFit.md),
[quaidsScenarioPrice](quaidsScenarioPrice.md),
[quaidsScenarioWorkflowFit](quaidsScenarioWorkflowFit.md)
