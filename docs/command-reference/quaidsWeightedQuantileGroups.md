# quaidsWeightedQuantileGroups

## Purpose

Assigns households to `k` groups of (approximately) equal **weighted**
population share by a ranking variable, for example expenditure deciles
for an incidence table. GAUSS's own `quantile()` is unweighted.

## Format

```gauss
grp = quaidsWeightedQuantileGroups(y, weight, k);
```

## Parameters

- `y` (*matrix*) - `H x 1` finite ranking variable (usually total
  expenditure or log total expenditure; per-capita or equivalized
  expenditure is the caller's choice).
- `weight` (*matrix*) - `H x 1` positive, finite survey weights.
- `k` (*scalar*) - number of groups, an integer between `1` and the number
  of distinct values of `y`.

## Returns

`grp` (*matrix*) - `H x 1` group codes `1..k` (`1` = lowest `y`).

## Remarks

Cut points come from the weighted empirical CDF
`F(y) = sum_{y_j <= y} s_j / sum_j s_j`:
`c_g = min{ y_h : F(y_h) >= g/k - 1e-12 }` for `g = 1..k-1`, and
`grp_h = 1 + #{ g : y_h > c_g }`. Ties at a cut point stay in the lower
group. With heavy ties a group can be empty; the realised weight shares
are reported by the incidence table (`inc.weightShare`).

A monotone transformation of `y` (for example `exp(totexp)` instead of
`totexp`) gives the same groups.

The groups are computed once on the caller's sample. Pass the returned
`grp` to the incidence procedures; the design variance treats group
membership as given (a design decision; see
[`dev/SCENARIO_ENGINE_DESIGN.md`](https://github.com/ec78/gauss-aids-model/blob/master/dev/SCENARIO_ENGINE_DESIGN.md)).

Validation: the decile groups equal those of the independent Python
reference R1 on the 2,000-household fixture, and hand-checked tie and
heavy-weight cases are in `tests/quaids_incidence_test.e`.

## Examples

```gauss
grp = quaidsWeightedQuantileGroups(totexp, weight, 10);   // deciles
```

## Source

`quaidsscenario.src`

## See Also

[quaidsWelfareIncidence](quaidsWelfareIncidence.md),
[quaidsWelfareIncidenceFit](quaidsWelfareIncidenceFit.md),
[quaidsSurveyDesignCreate](quaidsSurveyDesignCreate.md)
