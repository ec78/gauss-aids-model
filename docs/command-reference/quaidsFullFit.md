# quaidsFullFit

## Purpose

[quaidsFull](quaidsFull.md) with an optional sampling weight, and with
the share, shifter and instrument column names as the names of the goods,
shifters and instruments in the returned fit.

## Format

```gauss
qOut = quaidsFullFit(data, shareVars, priceVars, totexpVar, instrVars, extraVars, aCtl);
qOut = quaidsFullFit(data, shareVars, priceVars, totexpVar, instrVars, extraVars, aCtl, weight=wt);
```

## Parameters

- The seven arguments of [quaidsFull](quaidsFull.md); see
  [quaidsFullData](quaidsFullData.md).
- `weight` (*OPTIONAL keyword, default `0`*) - `0`, or a T x 1 sampling
  weight, as for [quaidsFit](quaidsFit.md).

## Returns

- `qOut` (*`quaidsOut` structure*) - as from `quaidsFull`; only `wnam`,
  `xnam` and `znam` differ (the column names, cut to 8 characters).

## Remarks

The estimates equal `quaidsFull`'s, and, with a weight, `quaidsFit`'s on
the same matrices and weight, exactly (`tests/quaids_data_test.e`).
`quaidsFull` itself is unchanged and still names goods `W1..Wn`.

Instruments selected by column index keep the default names `Z1..`.

## Examples

```gauss
aCtl = quaidsControlCreate();
aCtl.linear = 1;
aCtl.maxiter = 1;                         // LA-AIDS
qOut = quaidsFullFit(data, "wFood" $| "wHouse" $| "wOther", "pFood" $| "pHouse" $| "pOther",
    "lnx", "lninc", "age", aCtl, weight=wt);
call printQuaids(qOut);
```

## Source

`quaidsdata.src`

## See Also

[quaidsFull](quaidsFull.md), [quaidsFullData](quaidsFullData.md), [quaidsSetNames](quaidsSetNames.md)
