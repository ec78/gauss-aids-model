# quaidsSurveyDesignCreate

## Purpose

Creates the survey design used by the aggregation stage of the scenario
engine: expansion weights and, optionally, strata, primary sampling units
(PSUs), a finite-population correction (FPC) and the rule for strata with
a single sampled PSU.

## Format

```gauss
des = quaidsSurveyDesignCreate(weight);
```

## Parameters

- `weight` (*matrix*) - `H x 1` survey expansion weights. They are
  validated when the design is used: positive, finite, one per household.

## Returns

`des` is a `quaidsSurveyDesign` structure. Set its other fields after
creation:

| Field | Default | Meaning |
| --- | --- | --- |
| `weight` | (argument) | `H x 1` expansion weights `s_h > 0` |
| `strata` | `0` | `0` (one stratum) or `H x 1` finite stratum codes |
| `psu` | `0` | `0` (each household its own PSU) or `H x 1` finite PSU codes; PSUs are taken as nested in strata |
| `fpc` | `0` | `0` (no FPC), or `H x 1`, constant within each stratum: a first-stage sampling fraction `f_s` (all values `<= 1`) or the stratum PSU population count `N_s` (then `f_s = n_s / N_s`) |
| `singletonPSU` | `"error"` | rule for a stratum with one sampled PSU: `"error"`, `"certainty"` (contributes 0) or `"centered"` (deviation from the grand mean of PSU totals, R `survey`'s `lonely.psu = "adjust"`) |

## Remarks

The design enters only the aggregation-stage variance `seDesign` of
[quaidsWelfareIncidence](quaidsWelfareIncidence.md) and
[quaidsWelfareIncidenceFit](quaidsWelfareIncidenceFit.md), and the
estimator weight of [quaidsScenarioWorkflowFit](quaidsScenarioWorkflowFit.md).
It does **not** add strata or FPC to the parameter covariance
(`quaidsRobustFit()`); that is a separate, unplanned inference stage
(owner decision Q2).

Whether `fpc` is a fraction or a count is decided from its values: all
values `<= 1` mean fractions. Guards stop on: a fraction outside `[0, 1]`,
a count below the number of sampled PSUs in its stratum, `fpc` not
constant within a stratum, or a singleton-PSU stratum under `"error"`.
Domains (groups) are handled by zeroing, so PSU and stratum counts stay
those of the full design.

## Examples

```gauss
des = quaidsSurveyDesignCreate(weight);
des.strata = stratum;
des.psu = psu;
des.fpc = psuPopCount;          // or a sampling fraction per stratum
des.singletonPSU = "certainty";
```

## Source

`quaidsscenario.src`

## See Also

[quaidsWelfareIncidence](quaidsWelfareIncidence.md),
[quaidsWelfareIncidenceFit](quaidsWelfareIncidenceFit.md),
[quaidsWeightedQuantileGroups](quaidsWeightedQuantileGroups.md)
