# quaidsGetRestrictions

## Purpose

Reads back the restriction setting of a control struct, as set by
[quaidsSetRestrictions](quaidsSetRestrictions.md).

## Format

```gauss
r = quaidsGetRestrictions(aCtl);
```

## Parameters

- `aCtl` (*`quaidsControl` structure*).

## Returns

`r` (*string*) - `"homogeneity+symmetry"` or `"none"`.

## Remarks

Stops with an error if the historical `aCtl.homogenous` field is unset (a
hand-built struct) or is not `0` or `1`.

## Examples

```gauss
aCtl = quaidsSetModel(quaidsControlCreate(), "la-aids");
if quaidsGetRestrictions(aCtl) $== "homogeneity+symmetry";
    print "homogeneity and symmetry are imposed";
endif;
```

## Source

`quaidsutil.src`

## See Also

[quaidsSetRestrictions](quaidsSetRestrictions.md), [quaidsControlCreate](quaidsControlCreate.md)
