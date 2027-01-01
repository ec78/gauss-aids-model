# ptFromQuaidsWelfare

## Purpose

CV/EV table from a [quaidsWelfareFit](quaidsWelfareFit.md) result.

## Format

```gauss
tbl = ptFromQuaidsWelfare(wOut);
```

## Parameters

- `wOut` (*`quaidsWelfareOut` structure*) - from `quaidsWelfareFit`.

## Returns

- `tbl` (*`ptTable` structure*) - rows CV and EV with their
  delta-method standard errors.

## Remarks

Load order: the Reporting extension block in
[Loading Optional Modules](../COMMAND_REFERENCE.md#loading-optional-modules)
(`pubtable_quaids.src` first, then `pubtable_quaidsext.src`).

The SEs come from the covariance passed to `quaidsWelfareFit` (pass a
robust full-basis covariance there for robust SEs). CV and EV are money at
the base point; positive is a loss.

## Examples

```gauss
library pubtable, quaids;
#include quaids.sdf
#include pubtable_quaids.src
#include pubtable_quaidsext.src
wOut = quaidsWelfareFit(qOut.bestB, qOut.bestV, intcptPt, pricesPt0, pricesPt1, totexpPt0, aCtl);
tbl = ptFromQuaidsWelfare(wOut);
```

## Source

`pubtable_quaidsext.src`

## See Also

[quaidsWelfareFit](quaidsWelfareFit.md), [ptTablesFromQuaidsWorkflowV](ptTablesFromQuaidsWorkflowV.md), [ptFromQuaidsIncidence](ptFromQuaidsIncidence.md)
