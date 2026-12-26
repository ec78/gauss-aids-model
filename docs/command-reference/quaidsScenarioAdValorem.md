# quaidsScenarioAdValorem

## Purpose

Builds an ad valorem tax or subsidy scenario (for example a VAT change) for
the distributional scenario engine. Base prices are taken as
tax-inclusive at the old rates `t0`; the new rates `t1` are passed through
to consumer prices at rate `rho`.

## Format

```gauss
sc = quaidsScenarioAdValorem(name, t0, t1, rho=1);
```

## Parameters

- `name` (*string*) - label echoed in the results.
- `t0` (*matrix*) - base ad valorem rates, `1 x n` or `H x n`, as
  fractions (`0.2` for 20%). Subsidies are negative rates. Every rate must
  be finite and greater than `-1`.
- `t1` (*matrix*) - new rates, same rules, conformable with `t0`.
- `rho` (*scalar or 1 x n*, optional) - pass-through rate in `[0, 1]`.
  Default `1` (full pass-through).

## Returns

`sc` is a `quaidsScenario` structure with `kind = "advalorem"`, the rates
`t0`, `t1`, `rho`, and the implied log-price change
`dlnp = rho .* (ln(1+t1) - ln(1+t0))`.

## Remarks

New log prices are `P1 = P0 + rho .* (ln(1+t1) - ln(1+t0))`. With
`rho = 1` this is exactly the price scenario with that `dlnp` (checked in
`tests/quaids_scenario_test.e`, design check I8).

For a tax scenario the household results also carry the change in tax
paid, `revenue`, and the excess burden `CV - revenue` (see
[quaidsHouseholdWelfareFit](quaidsHouseholdWelfareFit.md)). Revenue is a
partial-equilibrium accounting identity at the fitted Marshallian demands
with nominal expenditure fixed; pass-through is the caller's assumption,
not an estimate. With `rho < 1`, part of the statutory tax falls on
producers: revenue still counts the full new rate, while CV reflects only
the consumer price change, so `CV - revenue` can be negative. The excess
burden is a consumer-side deadweight-loss measure only under full
pass-through.

Guards: rates `<= -1`, non-finite rates, non-conformable `t0`/`t1`, or
`rho` outside `[0, 1]` stop with a clear message
(`tests/guard_error_cases/scenario_advalorem_rate.e`,
`scenario_passthrough.e`).

## Examples

```gauss
// VAT on food from 0% to 20%, other goods unchanged, 80% pass-through
t0 = zeros(1, 4);
t1 = 0.2~0~0~0;
sc = quaidsScenarioAdValorem("VAT 20% on food", t0, t1, rho=0.8);
```

## Source

`quaidsscenario.src`

## See Also

[quaidsScenarioPrice](quaidsScenarioPrice.md),
[quaidsScenarioSpecific](quaidsScenarioSpecific.md),
[quaidsScenarioApply](quaidsScenarioApply.md),
[quaidsHouseholdWelfareFit](quaidsHouseholdWelfareFit.md)
