# ptFromQuaids

## Purpose

Builds a `pubtable` `ptTable` coefficient comparison table -- one column
per good/equation -- from a `quaidsOut` fit, ready to export. Optional --
requires the `pubtable` package.

## Format

```gauss
coefTbl = ptFromQuaids(qOut);
```

## Parameters

- `qOut` (*`quaidsOut` structure*) - from [quaidsFit](quaidsFit.md).

## Returns

`coefTbl` is a `pubtable` `ptTable`: one comparison column per good, built
via `ptModelCompare` over [ptModelFromQuaids](ptModelFromQuaids.md) called
for each good. Title reflects the fitted model (`"LA-AIDS results"` /
`"Stone QUAIDS results"` / `"AIDS results"` / `"QUAIDS results"`). From
0.8.0 the table carries two notes: the SE type (classical, `qOut.bestV`)
and the support tier ([quaidsTier](quaidsTier.md)). A fit with
`qOut.converged /= 1` is refused with `ptFromQuaids: qOut.converged is not
1; a fit that did not converge is not exported.` (before 0.8.0 it was
exported without comment). For robust or bootstrap SEs use
[ptFromQuaidsV](ptFromQuaidsV.md).

## Remarks

The adapter ships with this package (`src/pubtable_quaids.src`), not
inside the installed `pubtable` package. **Not** listed in `package.json`'s
`src` array: its
return-type annotation (`proc (struct ptTable) = ...`) needs
`pubtable.sdf`'s struct types declared unconditionally, which would make
`pubtable` a hard compile-time dependency for the whole `quaids` package
to compile. A caller `#include`s it directly. With `library` loading the
order is `library pubtable, quaids;`, then `#include quaids.sdf`, then
`#include pubtable_quaids.src`. Without the `quaids.sdf` include the
adapter compiles but every call stops with `'ptFromQuaids' : QUAIDS not
installed.`, because its body is guarded by the `quaids.sdf` define,
which `library` loading does not set.

**Exogenous mode.** From 0.8.0 an exogenous-mode fit
([quaidsSetExpenditureMode](quaidsSetExpenditureMode.md)), which has no
`u` row in `qOut.bestB`, exports with no residual row (before 0.8.0 the
adapter added a `qOut.unam` name anyway and stopped with
`ptModelSetNames: termNames must contain N labels.`). The table does not
report the expenditure-endogeneity test or the first-stage partial F; add
those from `qOut.endogTest*`/`ivPartialF` (or the workflow fields).

**Row names.** From 0.8.0 the `GAMMA_` row names are native strings, so a
good name is not cut: Food and Footwear give `GAMMA_Food` and
`GAMMA_Footwear`. Before 0.8.0 both became `GAMMA_Fo` (an 8-character
legacy cell) and `ptModelCompare` merged their rows. Name the goods with
[quaidsSetNames](quaidsSetNames.md).

## Examples

```gauss
library pubtable, quaids;
#include quaids.sdf
#include pubtable_quaids.src

qOut = quaidsFit(w, intcpt, prices, totexp, instr, aCtl);

coefTbl = ptFromQuaids(qOut);
call ptExport(coefTbl, "results.tex");
```

## Source

`pubtable_quaids.src`

## See Also

[ptModelFromQuaids](ptModelFromQuaids.md), [ptFromQuaidsFamily](ptFromQuaidsFamily.md)
