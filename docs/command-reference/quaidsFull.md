# quaidsFull

## Purpose

**Deprecated (0.8.0, removal 1.0.0).** The first dataframe entry point. It
takes the shifter columns sixth, after the instruments, where the matrix API
takes them second, and it has no sampling weight and no names. Use
[quaidsFullFit](quaidsFullFit.md).

## Format

```gauss
qOut = quaidsFull(data, shareVars, priceVars, totexpVar, instrVars, extraVars, aCtl);
```

## Parameters

- `data` (*dataframe*).
- `shareVars`, `priceVars` (*n x 1 string arrays*) - share and log-price
  columns, in matching order.
- `totexpVar` (*string*) - the log-total-expenditure column.
- `instrVars` - instrument column name(s) or indices, or `0` for none
  (exogenous mode only).
- `extraVars` (*string array, or scalar `0`*) - shifter columns, or `0`.
- `aCtl` (*`quaidsControl` structure*).

## Returns

`qOut` - `quaidsFit` on the selected matrices, unchanged: the goods are
named `W1..Wn`, the shifters `X1..`, the instruments `Z1..`.

## Remarks

`quaidsFull(data, s, p, x, z, e, aCtl)` gives the estimates of
`quaidsFullFit(data, s, e, p, x, z, aCtl)` exactly; only the names differ
(`quaidsFullFit` uses the column names). One exception: `quaidsFullFit`
needs the column names within each block to be distinct in their first 8
characters (`food_exp1`, `food_exp2`, ... stop there, while `quaidsFull`,
which names the goods `W1..Wn`, accepts them). For such data, rename the
columns or use [quaidsFullData](quaidsFullData.md) plus `quaidsFit` (the
same estimates); see [quaidsFullFit](quaidsFullFit.md). `shareVars` and `priceVars` of
different lengths stop with `quaidsFull: shareVars and priceVars must be
the same length (one price column per share column, in matching order).`

The first call in a GAUSS session prints one line, `NOTE: quaidsFull() is
deprecated and will be removed in 1.0.0; use quaidsFullFit(data, shareVars,
extraVars, priceVars, totexpVar, instrVars, aCtl, weight=0) instead (shown
once per session).`; later calls print nothing. See the
[migration table](../COMMAND_REFERENCE.md#migrating-from-deprecated-names).

## Examples

```gauss
// old
qOut = quaidsFull(data, shareVars, priceVars, "TOTEXP", "Z1", "X1", aCtl);
// new
qOut = quaidsFullFit(data, shareVars, "X1", priceVars, "TOTEXP", "Z1", aCtl);
```

## Source

`quaidsformula.src`

## See Also

[quaidsFullFit](quaidsFullFit.md), [quaidsFullData](quaidsFullData.md)
