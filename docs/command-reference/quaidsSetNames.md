# quaidsSetNames

## Purpose

Name the goods, and optionally the intercept shifters and the
instruments, of a fit, so [printQuaids](printQuaids.md),
[ptFromQuaids](ptFromQuaids.md) and the other reports show them instead of
`W1..Wn`, `X1..` and `Z1..`.

## Format

```gauss
qOut = quaidsSetNames(qOut, goodNames);
qOut = quaidsSetNames(qOut, goodNames, shifterNames=sn, instrNames=zn);
```

## Parameters

- `qOut` (*`quaidsOut` structure*) - from [quaidsFit](quaidsFit.md).
- `goodNames` - `qOut.n` names, in the order of the share columns.
- `shifterNames` (*OPTIONAL keyword, default `0`*) - `0` keeps the current
  names; otherwise `qOut.nint` names, one per shifter column. The constant
  keeps the name `CONSTANT`.
- `instrNames` (*OPTIONAL keyword, default `0`*) - `0` keeps the current
  names; otherwise `qOut.ninst` names, one per instrument column.

Each may be a string, a string array or a character matrix.

## Returns

- `qOut` (*`quaidsOut` structure*) - the input with `wnam` (and, when
  given, `xnam` and `znam`) replaced. No estimate changes.

## Remarks

To name the goods before the fit, for every report that takes `aCtl`,
use [quaidsSetControlNames](quaidsSetControlNames.md) (0.8.0); the old
`aCtl.othnam` never worked for this (it is a `string` field) and is
deprecated. Names are cut to 8 characters, as in
[quaidsNameVector](quaidsNameVector.md).

Post-estimation procedures build their own names from `aCtl` (`W1..Wn`
unless it carries names), so copy the fit's names into their results: `elasOut.wnam = qOut.wnam;`,
`wfOut.wnam = qOut.wnam;`.

[quaidsFullFit](quaidsFullFit.md) sets the names from the dataframe column
names.

Errors (`errorlog` + `end`) when a name count does not match the fit, or
names are passed for shifters or instruments the fit does not have.

## Examples

```gauss
qOut = quaidsFit(w, intcpt, prices, totexp, instr, aCtl);
qOut = quaidsSetNames(qOut, "Food" $| "Housing" $| "Transport" $| "Other",
    shifterNames="Age", instrNames="Income");
call printQuaids(qOut);
```

## Source

`quaidspost.src`

## See Also

[quaidsNameVector](quaidsNameVector.md), [quaidsFullFit](quaidsFullFit.md), [printQuaids](printQuaids.md), [ptFromQuaids](ptFromQuaids.md)
