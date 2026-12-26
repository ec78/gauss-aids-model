# quaidsScenarioApply

## Purpose

Returns the new log prices a scenario implies at given base log prices.
The welfare procedures call it internally; call it directly to inspect or
export the scenario prices.

## Format

```gauss
P1 = quaidsScenarioApply(sc, P0);
```

## Parameters

- `sc` (*`quaidsScenario` structure*) - from one of the builders
  [quaidsScenarioPrice](quaidsScenarioPrice.md),
  [quaidsScenarioAdValorem](quaidsScenarioAdValorem.md),
  [quaidsScenarioSpecific](quaidsScenarioSpecific.md),
  [quaidsScenarioNewPrices](quaidsScenarioNewPrices.md).
- `P0` (*matrix*) - `H x n` absolute log base prices. Must be finite.

## Returns

`P1` (*matrix*) - `H x n` new absolute log prices:

| `sc.kind` | `P1` |
| --- | --- |
| `price` | `P0 + dlnp` |
| `advalorem` | `P0 + rho .* (ln(1+t1) - ln(1+t0))` |
| `specific` | `ln(exp(P0) + rho .* (tau1 - tau0))` |
| `newprices` | the stored `P1`, broadcast to `H x n` |

## Remarks

The scenario matrices must be `1 x n` or `H x n`, matching the columns
(and rows) of `P0`; otherwise the call stops. A specific tax that makes
any new price non-positive stops with a clear message. An unknown `kind`
(a hand-built structure) also stops.

## Examples

```gauss
sc = quaidsScenarioAdValorem("VAT", zeros(1, 4), 0.2~0~0~0);
P1 = quaidsScenarioApply(sc, P0);
print maxc(abs(P1 - (P0 + ln(1.2)~0~0~0)));   // 0
```

## Source

`quaidsscenario.src`

## See Also

[quaidsScenarioPrice](quaidsScenarioPrice.md),
[quaidsHouseholdWelfareFit](quaidsHouseholdWelfareFit.md)
