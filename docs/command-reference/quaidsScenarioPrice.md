# quaidsScenarioPrice

## Purpose

Builds a price scenario for the distributional scenario engine: a
log-price change applied to every household's base log prices. The
builder only checks and stores the change. It does no estimation. Pass the
scenario to [quaidsHouseholdWelfareFit](quaidsHouseholdWelfareFit.md),
[quaidsWelfareIncidenceFit](quaidsWelfareIncidenceFit.md) or
[quaidsScenarioWorkflowFit](quaidsScenarioWorkflowFit.md), or turn it into
new prices with [quaidsScenarioApply](quaidsScenarioApply.md).

## Format

```gauss
sc = quaidsScenarioPrice(name, dlnp);
```

## Parameters

- `name` (*string*) - label echoed in the results and printed tables.
- `dlnp` (*matrix*) - change in log prices, `1 x n` (common to all
  households) or `H x n` (household-specific, for example regional
  shocks). Must be finite. The shape is checked against the base prices
  when the scenario is applied.

## Returns

`sc` is a `quaidsScenario` structure with `kind = "price"`, `name`, and
`dlnp`. The tax fields `t0`, `t1`, `tau0`, `tau1` are `0`, and `rho` is `1`.

## Remarks

New log prices are `P1 = P0 + dlnp`. A 10% price rise of good 1 out of
four is `dlnp = ln(1.10)~0~0~0`, not `0.10~0~0~0`.

Build scenarios with the four builders
(`quaidsScenarioPrice`, [quaidsScenarioAdValorem](quaidsScenarioAdValorem.md),
[quaidsScenarioSpecific](quaidsScenarioSpecific.md),
[quaidsScenarioNewPrices](quaidsScenarioNewPrices.md)) rather than by
filling the structure by hand: the builders validate their inputs, and
the scenario `kind` decides which revenue formula applies.

## Examples

```gauss
// Food (good 1) +10%, other goods unchanged
sc = quaidsScenarioPrice("Food +10%", ln(1.10)~0~0~0);
P1 = quaidsScenarioApply(sc, P0);
```

## Source

`quaidsscenario.src`

## See Also

[quaidsScenarioAdValorem](quaidsScenarioAdValorem.md),
[quaidsScenarioSpecific](quaidsScenarioSpecific.md),
[quaidsScenarioNewPrices](quaidsScenarioNewPrices.md),
[quaidsScenarioApply](quaidsScenarioApply.md),
[quaidsHouseholdWelfareFit](quaidsHouseholdWelfareFit.md)
