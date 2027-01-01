# ptModelFromQuaids

## Purpose

Builds a `pubtable` `ptModel` (one coefficient column) for a single
good/equation from a `quaidsOut` fit. Optional -- requires the `pubtable`
package.

## Format

```gauss
mdl = ptModelFromQuaids(name, qOut, eqIdx);
```

## Parameters

- `name` (*string*) - column label (e.g. the good's name).
- `qOut` (*`quaidsOut` structure*) - from [quaidsFit](quaidsFit.md).
- `eqIdx` (*scalar*) - 1-based index of the good/equation to extract.

## Returns

`mdl` is a `pubtable` `ptModel` structure: `estimates`/`stdErrors` from
`qOut.bestB[., eqIdx]`/the corresponding block of `qOut.bestV`, p-values,
and term names. Row order: intercept block (`qOut.xnam`) | price/gamma
block (`GAMMA_` + good name, one row per good) | `BETA_LX` |
`LAMBDA_LX2` (QUAIDS only) | one row per IV control-function residual term
(`qOut.unam`, `qOut.nu` rows -- present for every default IV-mode fit;
an exogenous-mode fit, see
[quaidsSetExpenditureMode](quaidsSetExpenditureMode.md), has `nu = 0` and,
from 0.8.0, no residual row). From 0.8.0 the `GAMMA_` names are not cut to
8 characters, and a fit with `qOut.converged /= 1` is refused
(`ptModelFromQuaids: qOut.converged is not 1; a fit that did not converge
is not exported.`).

## Remarks

Uses `qOut.bestB`/`qOut.bestV` -- the same "most-constrained estimate
actually fit" that elasticities and the Slutzky diagnostic are evaluated
against. Requires `pubtable.sdf`'s `ptModel` struct type declared before
this file compiles (`#include pubtable.sdf`/`pubtable.src` or `library
pubtable;`), and errors with a clear stub message if `quaids.sdf` was not
included first (guarded by `#ifDef QUAIDS_SDF_INCLUDED`).

Not part of `package.json`'s `src` array -- see
[ptFromQuaids](ptFromQuaids.md) for why, and how to include this file.

## Examples

```gauss
library pubtable, quaids;
#include quaids.sdf
#include pubtable_quaids.src

mdl = ptModelFromQuaids("Good 1", qOut, 1);
```

## Source

`pubtable_quaids.src`

## See Also

[ptFromQuaids](ptFromQuaids.md), [ptFromQuaidsFamily](ptFromQuaidsFamily.md)
