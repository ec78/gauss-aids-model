# quaidsGetHomogeneity

## Purpose

**Deprecated (0.8.0, removal 1.0.0).** Reads the setting of the deprecated [quaidsSetHomogeneity](quaidsSetHomogeneity.md). Use [quaidsGetRestrictions](quaidsGetRestrictions.md).

## Format

```gauss
h = quaidsGetHomogeneity(aCtl);
```

## Parameters

- `aCtl` (*`quaidsControl` structure*).

## Returns

`h` - `aCtl.homogenous` (`1` or `0`), unchanged.

## Remarks

`quaidsGetHomogeneity(aCtl) == 1` is `quaidsGetRestrictions(aCtl) $== "homogeneity+symmetry"`. The first call in a GAUSS session prints one line,
`NOTE: quaidsGetHomogeneity() is deprecated and will be removed in 1.0.0; use ... instead
(shown once per session).`; later calls print nothing. See the
[migration table](../COMMAND_REFERENCE.md#migrating-from-deprecated-names).

## Examples

```gauss
// old
if quaidsGetHomogeneity(aCtl) == 1; print "restricted"; endif;
// new
if quaidsGetRestrictions(aCtl) $== "homogeneity+symmetry"; print "restricted"; endif;
```

## Source

`quaidsutil.src`

## See Also

[quaidsGetRestrictions](quaidsGetRestrictions.md), [quaidsSetRestrictions](quaidsSetRestrictions.md)
