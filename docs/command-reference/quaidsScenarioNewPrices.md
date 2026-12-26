# quaidsScenarioNewPrices

## Purpose

Wraps a caller-computed matrix of new log prices as a scenario, for price
paths the other builders do not cover.

## Format

```gauss
sc = quaidsScenarioNewPrices(name, P1);
```

## Parameters

- `name` (*string*) - label echoed in the results.
- `P1` (*matrix*) - new absolute log prices, `1 x n` (broadcast to every
  household) or `H x n`. Must be finite.

## Returns

`sc` is a `quaidsScenario` structure with `kind = "newprices"`; the new
prices are stored in `sc.dlnp`.

## Remarks

[quaidsScenarioApply](quaidsScenarioApply.md) returns `P1` itself
(broadcast to `H x n`), whatever `P0` is. A `newprices` scenario is not a
tax scenario, so no revenue or excess burden is computed.

## Examples

```gauss
sc = quaidsScenarioNewPrices("Observed 2027 prices", P1obs);
```

## Source

`quaidsscenario.src`

## See Also

[quaidsScenarioPrice](quaidsScenarioPrice.md),
[quaidsScenarioApply](quaidsScenarioApply.md),
[quaidsHouseholdWelfareFit](quaidsHouseholdWelfareFit.md)
