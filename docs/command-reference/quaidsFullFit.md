# quaidsFullFit

## Purpose

The dataframe entry point: estimates a demand system from a GAUSS dataframe
by column name, with an optional sampling weight, and with the share,
shifter and instrument column names as the names of the goods, shifters
and instruments in the returned fit.

## Format

```gauss
qOut = quaidsFullFit(data, shareVars, extraVars, priceVars, totexpVar, instrVars, aCtl);
qOut = quaidsFullFit(data, shareVars, extraVars, priceVars, totexpVar, instrVars, aCtl, weight=wt);
```

## Parameters

The column selections come in the order of [quaidsFit](quaidsFit.md)'s
`w, intcpt, prices, totexp, instr`:

- `data` (*dataframe*) - as returned by `loadd()` or built with
  `asDF()`/`dfaddcol()`.
- `shareVars` (*n x 1 string array*) - budget-share column names, in the
  order the goods should appear.
- `extraVars` (*string array, or scalar `0`*) - intercept-shifter column
  names (demographics etc.), or `0` for none (`quaidsFit`'s `intcpt = 0`).
- `priceVars` (*n x 1 string array*) - log-price column names, in the
  **same** order as `shareVars` (matched by position only).
- `totexpVar` (*string*) - the log-total-expenditure column name.
- `instrVars` - instrument column name(s) or numeric column indices, or
  scalar `0` for none (allowed only in exogenous mode,
  [quaidsSetExpenditureMode](quaidsSetExpenditureMode.md)).
- `aCtl` (*`quaidsControl` structure*).
- `weight` (*OPTIONAL keyword, default `0`*) - `0`, or a T x 1 sampling
  weight, as for [quaidsFit](quaidsFit.md).

## Returns

- `qOut` (*`quaidsOut` structure*) - the fit of `quaidsFit` on the
  selected matrices; `wnam`, `xnam` and `znam` are the column names (cut to
  8 characters).

## Remarks

The estimates equal `quaidsFit`'s on the same matrices and weight, exactly
(`tests/quaids_data_test.e`, `tests/quaids_stage_e_test.e`). Instruments
selected by column index keep the default names `Z1..`. `shareVars` and
`priceVars` of different lengths stop with an error.

Within each block (shares, shifters, instruments) the column names must be distinct in their first 8 characters, because they become the legacy 8-character name cells; `food_exp1`, `food_exp2`, ... stop with `quaidsNameVector: names must be distinct in their first 8 characters`. Rename the columns (e.g. `dfname`), or select with [quaidsFullData](quaidsFullData.md) and fit with `quaidsFit(fd.w, fd.intcpt, fd.prices, fd.totexp, fd.instr, aCtl)` (the same estimates, default names), then name the goods with [quaidsSetNames](quaidsSetNames.md) if wanted (`tests/quaids_stage_e_test.e`, `tests/guard_error_cases/fullfit_name_collision.e`).

0.8.0 (stage E): this is the documented dataframe entry point. The old
[quaidsFull](quaidsFull.md) (deprecated, removal 1.0.0) took the shifters
sixth, after the instruments; `quaidsFullFit` takes them second, as the
matrix API does. `quaidsFull(data, s, p, x, z, e, aCtl)` is
`quaidsFullFit(data, s, e, p, x, z, aCtl)`, with the column names.

Not a `"y ~ x1 + x2"` formula string, deliberately: AIDS/QUAIDS is a
multi-equation system (N budget shares against N parallel log prices),
which does not fit GAUSS's single-equation formula grammar.

## Examples

```gauss
aCtl = quaidsSetModel(quaidsControlCreate(), "la-aids");
qOut = quaidsFullFit(data, "wFood" $| "wHouse" $| "wOther", "age",
    "pFood" $| "pHouse" $| "pOther", "lnx", "lninc", aCtl, weight=wt);
call printQuaids(qOut);

// no shifters
qOut = quaidsFullFit(data, "wFood" $| "wHouse" $| "wOther", 0,
    "pFood" $| "pHouse" $| "pOther", "lnx", "lninc", aCtl);
```

## Source

`quaidsdata.src`

## See Also

[quaidsFullData](quaidsFullData.md), [quaidsFit](quaidsFit.md), [quaidsSetNames](quaidsSetNames.md),
[Data Preparation Guide](../DATA_PREPARATION_GUIDE.md)
