# quaidsScenarioSpecific

## Purpose

Builds a specific (per-unit) tax or subsidy scenario, for example a sugar
tax per litre, for the distributional scenario engine.

## Format

```gauss
sc = quaidsScenarioSpecific(name, tau0, tau1, rho=1);
```

## Parameters

- `name` (*string*) - label echoed in the results.
- `tau0` (*matrix*) - base per-unit taxes, `1 x n` or `H x n`, in the
  **price-level units** of `exp(P0)`. Must be finite.
- `tau1` (*matrix*) - new per-unit taxes, same rules, conformable with
  `tau0`.
- `rho` (*scalar or 1 x n*, optional) - pass-through rate in `[0, 1]`.
  Default `1`.

## Returns

`sc` is a `quaidsScenario` structure with `kind = "specific"` and the
fields `tau0`, `tau1`, `rho`.

## Remarks

New log prices are `P1 = ln(exp(P0) + rho .* (tau1 - tau0))`. A specific
tax needs price **levels**, so `P0` must be the log of prices in the units
the tax is levied in (for example currency per litre). Prices normalised
to `1` in a base year are not in those units; see the
[data preparation guide](../DATA_PREPARATION_GUIDE.md#9-scenario-and-incidence-inputs).

The new price must stay positive at every household:
[quaidsScenarioApply](quaidsScenarioApply.md) stops when
`exp(P0) + rho*(tau1 - tau0) <= 0`
(`tests/guard_error_cases/scenario_specific_nonpositive.e`).

Revenue for a specific tax is
`x * sum_i (tau1_i w_i(p1)/exp(p1_i) - tau0_i w_i(p0)/exp(p0_i))`, the change
in tax paid at the fitted Marshallian quantities `q_i = w_i x / P_i`.

## Examples

```gauss
// 0.25 per unit on good 2, no tax before
sc = quaidsScenarioSpecific("Sugar tax", zeros(1, 4), 0~0.25~0~0);
```

## Source

`quaidsscenario.src`

## See Also

[quaidsScenarioAdValorem](quaidsScenarioAdValorem.md),
[quaidsScenarioPrice](quaidsScenarioPrice.md),
[quaidsScenarioApply](quaidsScenarioApply.md)
