# getDefaultQuaidsControl

## Purpose

**Deprecated (0.8.0, removal 1.0.0).** Alias of [quaidsControlCreate](quaidsControlCreate.md), named after a convention of another package. One name for one procedure: use `quaidsControlCreate`.

## Format

```gauss
aCtl = getDefaultQuaidsControl();
```

## Parameters

None.

## Returns

The struct of `quaidsControlCreate()`, unchanged.

## Remarks

Returns `quaidsControlCreate()`. The first call in a GAUSS session prints one line,
`NOTE: getDefaultQuaidsControl() is deprecated and will be removed in 1.0.0; use ... instead
(shown once per session).`; later calls print nothing. See the
[migration table](../COMMAND_REFERENCE.md#migrating-from-deprecated-names).

## Examples

```gauss
// old
aCtl = getDefaultQuaidsControl();
// new (and pick the model)
aCtl = quaidsSetModel(quaidsControlCreate(), "la-aids");
```

## Source

`quaidsutil.src`

## See Also

[quaidsControlCreate](quaidsControlCreate.md)
