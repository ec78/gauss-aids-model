# quaids

## Purpose

Estimates a linearized AIDS, iterated AIDS, or QUAIDS demand system
(backward-compatible wrapper): fits via `quaidsFit()`, prints the full
console report (estimation tables, elasticities at the mean/quartiles,
descriptive statistics, and the Slutzky negativity diagnostic), and
returns the same four positional matrices this proc has always returned.

## Format

```gauss
{ b1, v1, b2, v2 } = quaids(w, intcpt, prices, totexp, instr, aCtl);
```

## Parameters

Same as [quaidsFit](quaidsFit.md): `w`, `intcpt`, `prices`, `totexp`,
`instr`, `aCtl`.

## Returns

- `b1`, `v1` (*matrix*) - if `quaidsGetRestrictions(aCtl) $== "homogeneity+symmetry"`,
  homogeneity-constrained estimates/covariance; if `quaidsGetRestrictions(aCtl) $== "none"`,
  the unconstrained (reparametrized) estimates/covariance.
- `b2`, `v2` (*matrix*) - if `quaidsGetRestrictions(aCtl) $== "homogeneity+symmetry"`,
  homogeneity+symmetry-constrained estimates/covariance; if
  `quaidsGetRestrictions(aCtl) $== "none"`, `0`.

Identical to `qOut.b`, `qOut.v`, `qOut.bS`, `qOut.vS` from
[quaidsFit](quaidsFit.md) -- verified exactly (not approximately) equal by
`tests/quaids_schema_test.e`.

## Remarks

For a silent call that returns a struct without printing, use
[quaidsFit](quaidsFit.md) directly. `quaids()` is a backward-compatible
wrapper that fits, prints the full console report, and returns the same
four legacy matrices this proc has always returned.

In exogenous mode ([quaidsSetExpenditureMode](quaidsSetExpenditureMode.md)) the legacy wrapper prints the exogenous-mode
warning and the [printQuaids](printQuaids.md) banner; its IV-mode output is
unchanged.

## Examples

```gauss
aCtl = quaidsSetModel(quaidsControlCreate(), "la-aids");   // LA-AIDS (Stable)
aCtl = quaidsSetRestrictions(aCtl, "homogeneity+symmetry");

{ b1, v1, b2, v2 } = quaids(w, intcpt, prices, totexp, instr, aCtl);
```

## Source

`quaids.src`

## See Also

[quaidsFit](quaidsFit.md), [printQuaids](printQuaids.md),
[quaidsElas](quaidsElas.md), [quaidsSlutzky](quaidsSlutzky.md)
