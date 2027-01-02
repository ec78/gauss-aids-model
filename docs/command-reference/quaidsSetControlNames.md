# quaidsSetControlNames

## Purpose

Names the goods (and optionally the intercept shifters and the
instruments) in the control struct, so [quaidsFit](quaidsFit.md) and every
procedure that takes `aCtl` label their output with them.

## Format

```gauss
aCtl = quaidsSetControlNames(aCtl, goodNames);
aCtl = quaidsSetControlNames(aCtl, goodNames, shifterNames=sn, instrNames=zn);
```

## Parameters

- `aCtl` (*`quaidsControl` structure*).
- `goodNames` - the n good names, in the order of the share columns (a
  string array such as `"Food" $| "Housing"`, a string, or a character
  matrix), or scalar `0` to clear them.
- `shifterNames` (*OPTIONAL keyword, default `0`*) - one name per
  intercept-shifter column; the constant keeps the name `CONSTANT`.
- `instrNames` (*OPTIONAL keyword, default `0`*) - one name per instrument
  column.

## Returns

`aCtl` with the fields `goodNames`, `shifterNames` and `instrNames` set
(legacy character vectors, or `0`).

## Remarks

The names change labels only: the estimates are the same with and without
them (`tests/quaids_stage_e_test.e`). A legacy name cell holds 8
characters, so longer names are cut, and names must be distinct in their
first 8 characters ([quaidsNameVector](quaidsNameVector.md)). The counts
are checked when the fit runs: a count that does not match the data stops
`quaidsFit` with an error.

Since 0.8.0 (stage E) this replaces `aCtl.othnam` (deprecated, removal
1.0.0), a `string` field that could never hold the name vector. A
non-empty `othnam` is now read as names separated by spaces, commas or
tabs (shifters, goods, instruments, in that order), with a one-time
notice; a name set here takes precedence over it.
After a fit, [quaidsSetNames](quaidsSetNames.md) renames a `quaidsOut`;
[quaidsFullFit](quaidsFullFit.md) takes the names from the dataframe.

## Examples

```gauss
aCtl = quaidsSetModel(quaidsControlCreate(), "la-aids");
aCtl = quaidsSetControlNames(aCtl, "Food" $| "Housing" $| "Other",
    shifterNames="Age", instrNames="Income");
qOut = quaidsFit(w, intcpt, prices, totexp, instr, aCtl);
call printQuaids(qOut);      // Food, Housing, Other; Age; Income
```

## Source

`quaidspost.src`

## See Also

[quaidsSetNames](quaidsSetNames.md), [quaidsNameVector](quaidsNameVector.md), [quaidsControlCreate](quaidsControlCreate.md)
