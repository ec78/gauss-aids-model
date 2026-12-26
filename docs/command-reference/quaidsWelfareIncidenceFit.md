# quaidsWelfareIncidenceFit

## Purpose

Household welfare and the incidence table in one call, with **two**
uncertainty components side by side for the CV and EV statistics:
`seParam` (parameter uncertainty, delta method under a supplied covariance
of `vec(b)`) and `seDesign` (design uncertainty of the aggregation,
strata/PSU/FPC linearization). The two are never added. Prints nothing.

## Format

```gauss
inc = quaidsWelfareIncidenceFit(b, v, intcpt, P0, sc, totexp, aCtl, des, grp, vSource="bestV");
```

## Parameters

- `b`, `intcpt`, `P0`, `sc`, `totexp`, `aCtl` - as in
  [quaidsHouseholdWelfareFit](quaidsHouseholdWelfareFit.md) (evaluated
  with `onInvalid = "flag"`, `checkCurvature = 0`).
- `v` (*matrix*) - `K x K` covariance of `vec(b)`, `K = rows(b)*cols(b)`,
  in the same layout as `b`: `qOut.bestV`, the output of
  [quaidsRobustCovariance](quaidsRobustCovariance.md) or
  [quaidsRobustBootstrapCovariance](quaidsRobustBootstrapCovariance.md),
  or `rOut.v` of [quaidsReplicateWeightFit](quaidsReplicateWeightFit.md).
  Scalar `0` (for example for TVP coefficients, which have no covariance)
  gives missing `seParam`, not zero.
- `des` (*`quaidsSurveyDesign` structure*) - from
  [quaidsSurveyDesignCreate](quaidsSurveyDesignCreate.md).
- `grp` (*matrix*) - `H x 1` group codes or scalar `0`.
- `vSource` (*string*, optional) - declares where `v` came from:
  `"bestV"` (default), `"robust"`, `"bootstrap"`, `"replicate"` or
  `"none"`. Echoed in `inc.seParamSource` only; the matrix itself does not
  say where it came from.

## Returns

`inc` is a `quaidsIncidenceOut` structure, as from
[quaidsWelfareIncidence](quaidsWelfareIncidence.md), with `cvSeParam` and
`evSeParam` (`(G+1) x 5`) filled and `seParamSource` set (`"none"` when
`v` is `0`, all missing or all zero).

## Remarks

**`seParam`.** The numerical Jacobian of every CV/EV statistic with
respect to `vec(b)` uses the same perturbation rule as
[quaidsWelfareFit](quaidsWelfareFit.md), one vectorized household pass
per coefficient. Households, their validity flags and the weights are held
fixed, so `seParam` ignores sampling of households. For a one-household
group with weight 1 it equals `quaidsWelfareFit()`'s `seCV`/`seEV` to
`1e-8` relative, under `bestV` and under the robust covariance
(`tests/quaids_incidence_test.e`, check I2, LA-AIDS and QUAIDS).

**No combined SE** (owner decision Q3). `seParam` and `seDesign` are
estimated from the same sample, so their covariance is not zero in
general, and `sqrt(seParam^2 + seDesign^2)` is not reported, not even as
an approximation. A full variance needs refitting and reaggregation under
replicate or bootstrap weights, which is not part of the 0.7.0 public
slice.

**Robust covariance.** A robust `v` is valid only from QUAIDS **0.6.1**
on: up to 0.6.0 `quaidsRobustFit()` returned about `T` times the
covariance (CHANGELOG 0.6.1). Do not reuse a robust covariance saved from
0.6.0 or earlier. Bootstrap and replicate-weight covariances were not
affected.

**Cost.** `K` household passes (for QUAIDS with `n = 4` goods and two
shifters, `K` is about 40) plus the incidence aggregation.

## Examples

```gauss
qOut = quaidsFit(w, intcpt, prices, totexp, instr, aCtl, weight);
sc   = quaidsScenarioAdValorem("VAT 20% on food", zeros(1, 4), 0.2~0~0~0);
grp  = quaidsWeightedQuantileGroups(totexp, weight, 10);
des  = quaidsSurveyDesignCreate(weight);
des.strata = stratum;
des.psu = psu;
inc  = quaidsWelfareIncidenceFit(qOut.bestB, qOut.bestV, intcpt, prices, sc, totexp, aCtl, des, grp);
call printQuaidsIncidence(inc);
```

## Source

`quaidsscenario.src`

## See Also

[quaidsWelfareIncidence](quaidsWelfareIncidence.md),
[printQuaidsIncidence](printQuaidsIncidence.md),
[quaidsHouseholdWelfareFit](quaidsHouseholdWelfareFit.md),
[quaidsScenarioWorkflowFit](quaidsScenarioWorkflowFit.md),
[quaidsRobustCovariance](quaidsRobustCovariance.md)
