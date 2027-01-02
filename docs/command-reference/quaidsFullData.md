# quaidsFullData

## Purpose

Select the [quaidsFit](quaidsFit.md) inputs from a dataframe by column
name, as [quaidsFullFit](quaidsFullFit.md) does, and return them with their
names instead of fitting.

## Format

```gauss
fd = quaidsFullData(data, shareVars, extraVars, priceVars, totexpVar, instrVars);
```

## Parameters

The column selections of [quaidsFullFit](quaidsFullFit.md), in the order
of `quaidsFit`'s `w, intcpt, prices, totexp, instr`:

- `data` (*dataframe*).
- `shareVars` (*n x 1 string array*) - share columns.
- `extraVars` - shifter column names, or `0` for none.
- `priceVars` (*n x 1 string array*) - log-price columns, in the order of
  `shareVars`.
- `totexpVar` (*string*) - the log total expenditure column.
- `instrVars` - instrument column names or indices, or `0` for none
  (exogenous mode only).

## Returns

- `fd` (*`quaidsData` structure*):
  - `w`, `intcpt`, `prices`, `totexp`, `instr` - the matrices, in the
    form `quaidsFit` takes (`intcpt` and `instr` are `0` when absent).
  - `goodNames`, `priceNames`, `shifterNames`, `instrNames` (*string
    arrays*), `totexpName` (*string*) - the column names (`""` when absent
    or selected by index).
  - `nobs`.

## Remarks

Use it when the matrix API or post-estimation needs the matrices
(robust SEs, elasticities, the workflows, scenarios), so the data are
selected once and the names travel with them. The selection is exactly
`quaidsFullFit`'s (`tests/quaids_data_test.e`).

0.8.0 (stage E): the argument order changed to the matrix API's (shifters
second). It was `quaidsFullData(data, shareVars, priceVars, totexpVar,
instrVars, extraVars)` in the unreleased stage C version, which no release
shipped.

## Examples

```gauss
fd = quaidsFullData(data, "wFood" $| "wHouse" $| "wOther", "age",
    "pFood" $| "pHouse" $| "pOther", "lnx", "lninc");
wfOut = quaidsWorkflowFit(fd.w, fd.intcpt, fd.prices, fd.totexp, fd.instr, aCtl);
wfOut.wnam = quaidsNameVector(fd.goodNames);
printQuaidsWorkflow(wfOut);
```

## Source

`quaidsdata.src`

## See Also

[quaidsFullFit](quaidsFullFit.md), [quaidsSetNames](quaidsSetNames.md), [quaidsNameVector](quaidsNameVector.md)
