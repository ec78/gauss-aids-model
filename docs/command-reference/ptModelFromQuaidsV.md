# ptModelFromQuaidsV

## Purpose

One equation of a fit as a `pubtable` model, with standard errors from
any full-basis covariance: classical, robust, bootstrap or
replicate-weight.

## Format

```gauss
mdl = ptModelFromQuaidsV(name, qOut, eqIdx, v);
```

## Parameters

- `name` (*string*) - the model (column) name.
- `qOut` (*`quaidsOut` structure*) - a converged fit.
- `eqIdx` (*scalar*) - the equation (good), `1..qOut.n`.
- `v` - `0` for `qOut.bestV`, or a covariance of `vec(qOut.bestB)` (for
  example `bestV` of [quaidsRobustFullFit](quaidsRobustFullFit.md),
  [quaidsReplicateWeightFit](quaidsReplicateWeightFit.md) or
  [quaidsRobustBootstrapCovariance](quaidsRobustBootstrapCovariance.md)).

## Returns

- `mdl` (*`ptModel` structure*) - estimates `qOut.bestB[., eqIdx]`,
  standard errors from `v`, normal p-values, and `N`.

## Remarks

Load order: the Reporting extension block in
[Loading Optional Modules](../COMMAND_REFERENCE.md#loading-optional-modules)
(`pubtable_quaids.src` first, then `pubtable_quaidsext.src`).

With `v = 0` the model equals [ptModelFromQuaids](ptModelFromQuaids.md)'s.
Both refuse a fit with `converged /= 1` (`errorlog` + `end`) and export an
exogenous-mode fit (no `u` row); `ptModelFromQuaids` does so from 0.8.0.
The row names are native strings, so `GAMMA_` plus a good name is not cut
to 8 characters: Food and Footwear give `GAMMA_Food` and `GAMMA_Footwear`
(before 0.8.0 `ptModelFromQuaids` gave `GAMMA_Fo` for both). Only this
adapter checks for repeated names. The names must be distinct
(case-insensitively), because `ptModelCompare` matches rows by name; a
repeated name, such as a shifter called `BETA_LX`, is an error.

## Examples

```gauss
library pubtable, quaids;
#include quaids.sdf
#include pubtable_quaids.src
#include pubtable_quaidsext.src
rfOut = quaidsRobustFullFit(qOut, w, prices, totexp, aCtl);
mdl = ptModelFromQuaidsV("Food", qOut, 1, rfOut.bestV);
```

## Source

`pubtable_quaidsext.src`

## See Also

[ptFromQuaidsV](ptFromQuaidsV.md), [ptModelFromQuaids](ptModelFromQuaids.md), [quaidsRobustFullFit](quaidsRobustFullFit.md)
