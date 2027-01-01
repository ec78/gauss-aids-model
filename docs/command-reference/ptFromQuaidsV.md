# ptFromQuaidsV

## Purpose

Coefficient table of a fit (one column per good) with standard errors
from any full-basis covariance, a note naming the SE type and the support
tier, and a convergence guard.

## Format

```gauss
tbl = ptFromQuaidsV(qOut, v, seLabel);
```

## Parameters

- `qOut` (*`quaidsOut` structure*) - a converged fit.
- `v` - `0` for `qOut.bestV`, or a covariance of `vec(qOut.bestB)`; see
  [ptModelFromQuaidsV](ptModelFromQuaidsV.md).
- `seLabel` (*string*) - how the SEs are described in the table note, for
  example `"classical"` or `"cluster-robust (PSU)"`.

## Returns

- `tbl` (*`ptTable` structure*) - the table, titled like
  [ptFromQuaids](ptFromQuaids.md)'s, with the notes
  `Standard errors: <seLabel>; ...` and `Support tier: <tier>.`

## Remarks

Load order: the Reporting extension block in
[Loading Optional Modules](../COMMAND_REFERENCE.md#loading-optional-modules)
(`pubtable_quaids.src` first, then `pubtable_quaidsext.src`).

With `v = 0` the body equals that of `ptFromQuaids` whenever the
`GAMMA_` row names are distinct in both. From 0.8.0 `ptFromQuaids` also
refuses a fit that did not converge, exports an exogenous-mode fit, keeps
full-length `GAMMA_` row names (`GAMMA_Food`, `GAMMA_Footwear`; before
0.8.0 both were cut to `GAMMA_Fo` and their rows merged), and notes the
SE type and tier. What remains here is the choice of covariance and the
check for repeated row names (see
[ptModelFromQuaidsV](ptModelFromQuaidsV.md)). Name the goods first with
[quaidsSetNames](quaidsSetNames.md).

What can be exported, and with which adapter:

| Result | Adapter |
| --- | --- |
| Coefficients, classical SEs | [ptFromQuaids](ptFromQuaids.md), `ptFromQuaidsV(qOut, 0, ...)` |
| Coefficients, robust, bootstrap or replicate SEs | `ptFromQuaidsV(qOut, v, ...)` |
| Elasticities at a point | [ptTablesFromQuaidsElas](ptTablesFromQuaidsElas.md) |
| Workflow shares, elasticities, welfare | [ptTablesFromQuaidsWorkflowV](ptTablesFromQuaidsWorkflowV.md) (classical or robust) |
| CV/EV at a point | [ptFromQuaidsWelfare](ptFromQuaidsWelfare.md) |
| Distributional incidence | [ptFromQuaidsIncidence](ptFromQuaidsIncidence.md) |

Not covered: zero-share, curvature, TVP and Slutzky results.

## Examples

```gauss
library pubtable, quaids;
#include quaids.sdf
#include pubtable_quaids.src
#include pubtable_quaidsext.src
qOut = quaidsSetNames(qOut, "Food" $| "Housing" $| "Other");
rfOut = quaidsRobustFullFit(qOut, w, prices, totexp, aCtl, clusterId=psu);
tbl = ptFromQuaidsV(qOut, rfOut.bestV, "cluster-robust (PSU)");
call ptExport(tbl, "coefficients.tex");
```

## Source

`pubtable_quaidsext.src`

## See Also

[ptModelFromQuaidsV](ptModelFromQuaidsV.md), [ptFromQuaids](ptFromQuaids.md), [quaidsRobustFullFit](quaidsRobustFullFit.md), [quaidsTier](quaidsTier.md)
