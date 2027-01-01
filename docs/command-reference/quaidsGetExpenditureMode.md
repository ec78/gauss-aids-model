# quaidsGetExpenditureMode

## Purpose

Reads back the expenditure mode of a `quaidsControl` structure as a string,
matching [quaidsSetExpenditureMode](quaidsSetExpenditureMode.md).

## Format

```gauss
mode = quaidsGetExpenditureMode(aCtl);
```

## Parameters

- `aCtl` (*`quaidsControl` structure*) - a control struct.

## Returns

`mode` (*string*) - `"iv"` (the default) or `"exogenous"`.

## Remarks

An unset `aCtl.exogenous` field (a `quaidsControl` built by hand without
[quaidsControlCreate](quaidsControlCreate.md)) reads as `"iv"`. A value
other than `0`, `1` or unset is an error; set the field with
`quaidsSetExpenditureMode()` rather than by assignment.

## Examples

```gauss
aCtl = quaidsControlCreate();
aCtl.linear = 1;
aCtl.maxiter = 1;   // LA-AIDS (Stable); set both switches
print quaidsGetExpenditureMode(aCtl);      // iv

aCtl = quaidsSetExpenditureMode(aCtl, "exogenous");
print quaidsGetExpenditureMode(aCtl);      // exogenous
```

## Source

`quaidsutil.src`

## See Also

[quaidsSetExpenditureMode](quaidsSetExpenditureMode.md),
[quaidsControlCreate](quaidsControlCreate.md)
