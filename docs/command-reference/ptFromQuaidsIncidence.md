# ptFromQuaidsIncidence

## Purpose

Distributional incidence table from a
[quaidsWelfareIncidence](quaidsWelfareIncidence.md) or
[quaidsWelfareIncidenceFit](quaidsWelfareIncidenceFit.md) result: mean CV
and EV per household and as a share of expenditure, by group and for All.

## Format

```gauss
tbl = ptFromQuaidsIncidence(inc, seType);
```

## Parameters

- `inc` (*`quaidsIncidenceOut` structure*).
- `seType` (*string*) - `"param"` (parameter uncertainty, `cvSeParam`/
  `evSeParam`) or `"design"` (sampling design, `cvSeDesign`/`evSeDesign`).
  Any other value is an error.

## Returns

- `tbl` (*`ptTable` structure*) - one value row and one `(SE)` row per
  group and All (rows labelled `G` plus the group code, with as many
  digits as distinct labels need: `G1`, `G2`, ... for integer codes,
  `G1.1`, `G1.2` for codes 1.1 and 1.2); columns CV mean, CV % of expenditure, EV mean, EV % of
  expenditure; notes with the SE source, model and tier.

## Remarks

Load order: the Reporting extension block in
[Loading Optional Modules](../COMMAND_REFERENCE.md#loading-optional-modules)
(`pubtable_quaids.src` first, then `pubtable_quaidsext.src`). The `quaidsIncidenceOut` struct is defined in
`quaidsscenario.src`; under `library quaids;` it is found through the
package catalog.

The two SE components are separate and are not added (see
[printQuaidsIncidence](printQuaidsIncidence.md)); export one table per
component if both are needed. The percentage columns are ratios of totals,
as printed by `printQuaidsIncidence`.

## Examples

```gauss
library pubtable, quaids;
#include quaids.sdf
#include pubtable_quaids.src
#include pubtable_quaidsext.src
inc = quaidsWelfareIncidenceFit(qOut.bestB, qOut.bestV, intcpt, prices, sc, totexp, aCtl, des, grp);
call ptExport(ptFromQuaidsIncidence(inc, "design"), "incidence_design.csv");
```

## Source

`pubtable_quaidsext.src`

## See Also

[quaidsWelfareIncidenceFit](quaidsWelfareIncidenceFit.md), [printQuaidsIncidence](printQuaidsIncidence.md), [ptFromQuaidsWelfare](ptFromQuaidsWelfare.md)
