# ptFromQuaidsElas

## Purpose

Builds the single canonical `pubtable` `ptTable` for a `quaidsElasOut` --
the income elasticities table. Optional -- requires the `pubtable`
package.

## Format

```gauss
elasIncomeTbl = ptFromQuaidsElas(elasOut);
```

## Parameters

- `elasOut` (*`quaidsElasOut` structure*) - from
  [quaidsElasFit](quaidsElasFit.md).

## Returns

`elasIncomeTbl` is a `pubtable` `ptTable`, titled `"Income elasticities"`.

## Remarks

Optional module (`pubtable`): load it with the block in
[Loading Optional Modules](../COMMAND_REFERENCE.md#loading-optional-modules)
before this call; `library quaids;` alone does not load it.

For the full report including the `n x n` uncompensated/compensated price
elasticity matrices, use
[ptTablesFromQuaidsElas](ptTablesFromQuaidsElas.md) instead, which returns
a 3-table bundle.

## Examples

```gauss
elasIncomeTbl = ptFromQuaidsElas(elasOut);
call ptExport(elasIncomeTbl, "income_elasticities.md");
```

## Source

`pubtable_quaids.src`

## See Also

[ptModelFromQuaidsElas](ptModelFromQuaidsElas.md), [ptTablesFromQuaidsElas](ptTablesFromQuaidsElas.md),
[ptFromQuaidsFamily](ptFromQuaidsFamily.md)
