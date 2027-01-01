# ptTablesFromQuaidsWorkflowV

## Purpose

The workflow table bundle (predicted shares, income elasticities, the two
price-elasticity matrices and, when present, the welfare scenario) with
classical or robust standard errors.

## Format

```gauss
tbls = ptTablesFromQuaidsWorkflowV(wfOut, seType);
```

## Parameters

- `wfOut` (*`quaidsWorkflowOut` structure*) - with `postValid == 1`.
- `seType` (*string*) - `"classical"` or `"robust"`.

## Returns

- `tbls` (*4 x 1 or 5 x 1 `ptTable` array*) - as
  [ptTablesFromQuaidsWorkflow](ptTablesFromQuaidsWorkflow.md), each with
  notes naming the SE type, the model and the support tier.

## Remarks

Load order: the Reporting extension block in
[Loading Optional Modules](../COMMAND_REFERENCE.md#loading-optional-modules)
(`pubtable_quaids.src` first, then `pubtable_quaidsext.src`).

`"classical"` gives the same bodies as `ptTablesFromQuaidsWorkflow`;
`"robust"` uses `sharesRobustSE`, `incomeElasRobustSE`,
`priceElasRobustSE`, `compPriceElasRobustSE` and `seCVRobust`/`seEVRobust`.
Errors (`errorlog` + `end`) if `postValid /= 1`, or if robust SEs were
requested and not computed.

## Examples

```gauss
library pubtable, quaids;
#include quaids.sdf
#include pubtable_quaids.src
#include pubtable_quaidsext.src
wfOut = quaidsWorkflowFit(w, intcpt, prices, totexp, instr, aCtl, clusterId=psu);
tbls = ptTablesFromQuaidsWorkflowV(wfOut, "robust");
call ptExportAll(tbls, "workflow.md");
```

## Source

`pubtable_quaidsext.src`

## See Also

[ptTablesFromQuaidsWorkflow](ptTablesFromQuaidsWorkflow.md), [printQuaidsWorkflow](printQuaidsWorkflow.md), [ptFromQuaidsV](ptFromQuaidsV.md)
