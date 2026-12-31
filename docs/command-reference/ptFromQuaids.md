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
`"AIDS results"` / `"QUAIDS results"`).

## Remarks

Mirrors `pubtable`'s own bundled `pubtable_qardl.src` adapter pattern
(`ptFromQardl`'s per-quantile comparison table), but lives inside this
repo (`src/pubtable_quaids.src`) rather than physically inside the
installed `pubtable` package, so it stays self-contained and git-tracked
like every other file in `src/`. **Not** listed in `package.json`'s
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

**Exogenous mode not supported.** The adapter does not yet report
the expenditure mode, the expenditure-endogeneity test or the first-stage
partial F. An exogenous-mode fit
([quaidsSetExpenditureMode](quaidsSetExpenditureMode.md)) has no `u`
row in `qOut.bestB`, but the adapter still adds a `qOut.unam` row name,
so `ptFromQuaids`/`ptModelFromQuaids` stop with `ptModelSetNames:
termNames must contain N labels.` For those, add
the numbers by hand from `qOut.endogTest*`/`ivPartialF` (or the workflow
fields). Adapter support is left for after 0.7.0.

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
