# quaidsNameVector

## Purpose

Convert good (or other) names to the legacy character-matrix column the
printers and `pubtable` adapters read (`qOut.wnam`, `wfOut.wnam`,
`elasOut.wnam`, `sharesOut.wnam`, ...).

## Format

```gauss
nm = quaidsNameVector(names);
```

## Parameters

- `names` (*string, string array, or character matrix*) - for example
  `"Food" $| "Housing" $| "Other"`.

## Returns

- `nm` (*k x 1 character matrix*) - one name per row.

## Remarks

The `wnam`-style fields are legacy character matrices, and assigning a
`$|`-built string array to them directly fails with `G0071 : Type
mismatch`. This procedure does the conversion.

A legacy cell holds 8 characters, so longer names are cut to 8
(`"Transportation"` becomes `"Transpor"`). Names that are identical after
the cut are an error (`errorlog` + `end`).

[quaidsSetNames](quaidsSetNames.md) uses it to name a whole fit.

## Examples

```gauss
gn = "Food" $| "Housing" $| "Transport" $| "Other";
elasOut = quaidsElasFit(qOut.bestB, qOut.bestV, intcptPt, pricesPt, totexpPt, aCtl);
elasOut.wnam = quaidsNameVector(gn);
call printQuaidsElas(elasOut);
```

## Source

`quaidspost.src`

## See Also

[quaidsSetNames](quaidsSetNames.md), [printQuaidsElas](printQuaidsElas.md), [printQuaidsWorkflow](printQuaidsWorkflow.md)
