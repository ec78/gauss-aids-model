# quaidsSetRestrictions

## Purpose

Sets the cross-equation restrictions of the fit: homogeneity and symmetry
imposed together, or none.

## Format

```gauss
aCtl = quaidsSetRestrictions(aCtl, restrictions);
```

## Parameters

- `aCtl` (*`quaidsControl` structure*) - for example from
  [quaidsControlCreate](quaidsControlCreate.md).
- `restrictions` (*string*) - `"homogeneity+symmetry"` (the default of
  `quaidsControlCreate`) imposes homogeneity and symmetry; `"none"` fits
  the system unrestricted. Case does not matter.

## Returns

`aCtl` with its historical `homogenous` field set to `1`
(`"homogeneity+symmetry"`) or `0` (`"none"`).

## Remarks

Homogeneity and symmetry are imposed together: the restricted fit
`qOut.bestB` satisfies both, and the symmetry test is reported against it.
The name says so; the deprecated
[quaidsSetHomogeneity](quaidsSetHomogeneity.md) (the same setting, 1 or 0)
did not. Any other string, including a bare `"homogeneity"`, stops with an
error.

[quaidsHomogeneityTest](quaidsHomogeneityTest.md),
[quaidsJointTest](quaidsJointTest.md) and
[quaidsQuadraticTest](quaidsQuadraticTest.md) need an unrestricted fit
(`"none"`); [quaidsCurvatureFit](quaidsCurvatureFit.md) and
[quaidsTrendFit](quaidsTrendFit.md) need the restricted one.

## Examples

```gauss
aCtl = quaidsSetModel(quaidsControlCreate(), "la-aids");
aCtl = quaidsSetRestrictions(aCtl, "none");
qU = quaidsFit(w, intcpt, prices, totexp, instr, aCtl);
{ stat, pval, df } = quaidsHomogeneityTest(qU);
```

## Source

`quaidsutil.src`

## See Also

[quaidsGetRestrictions](quaidsGetRestrictions.md), [quaidsControlCreate](quaidsControlCreate.md), [quaidsFit](quaidsFit.md)
