# quaidsSetHomogeneity

## Purpose

**Deprecated (0.8.0, removal 1.0.0).** Its name says homogeneity, but `1` imposes homogeneity **and symmetry**. Use [quaidsSetRestrictions](quaidsSetRestrictions.md), which names both.

## Format

```gauss
aCtl = quaidsSetHomogeneity(aCtl, homogeneous);
```

## Parameters

- `aCtl` (*`quaidsControl` structure*).
- `homogeneous` (*scalar*) - `1` impose homogeneity and symmetry; `0` unrestricted.

## Returns

`aCtl` with its historical `homogenous` field set, unchanged.

## Remarks

`quaidsSetHomogeneity(aCtl, 1)` is `quaidsSetRestrictions(aCtl, "homogeneity+symmetry")` and `quaidsSetHomogeneity(aCtl, 0)` is `quaidsSetRestrictions(aCtl, "none")`; both write the same field, so the fits are identical. A value other than scalar 0 or 1 still stops with the same error. The first call in a GAUSS session prints one line,
`NOTE: quaidsSetHomogeneity() is deprecated and will be removed in 1.0.0; use ... instead
(shown once per session).`; later calls print nothing. See the
[migration table](../COMMAND_REFERENCE.md#migrating-from-deprecated-names).

## Examples

```gauss
// old
aCtl = quaidsSetHomogeneity(aCtl, 0);
// new
aCtl = quaidsSetRestrictions(aCtl, "none");
```

## Source

`quaidsutil.src`

## See Also

[quaidsSetRestrictions](quaidsSetRestrictions.md), [quaidsGetRestrictions](quaidsGetRestrictions.md)
