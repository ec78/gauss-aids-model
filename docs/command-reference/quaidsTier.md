# quaidsTier

## Purpose

The support tier of a [quaidsFit](quaidsFit.md) result: `"Stable"` or
`"Experimental"`.

## Format

```gauss
tier = quaidsTier(qOut);
```

## Parameters

- `qOut` (*`quaidsOut` structure*) - from `quaidsFit` (or
  [quaidsFullFit](quaidsFullFit.md), [quaidsFull](quaidsFull.md)).

## Returns

- `tier` (*string*) - `"Stable"` or `"Experimental"`.

## Remarks

The rule is the README tier table: `"Stable"` only for LA-AIDS
(`aCtl.linear = 1`, `aCtl.maxiter = 1`) in the default IV mode;
`"Experimental"` for Stone QUAIDS, iterated AIDS, QUAIDS and the exogenous
mode. The scenario engine
([quaidsScenarioWorkflowFit](quaidsScenarioWorkflowFit.md),
[quaidsWelfareIncidence](quaidsWelfareIncidence.md)) reports the same
tier in its `tier` field.

The tier describes the estimator, not this fit. An Experimental fit still
needs `converged == 1` and the
[stability diagnostic](quaidsStabilityDiagnostics.md) before use; a Stable
one still needs the data checks ([quaidsPreflight](quaidsPreflight.md)).

`printQuaids` does not print the tier (its output is unchanged in this
release); [ptFromQuaidsV](ptFromQuaidsV.md) writes it into the table
notes.

## Examples

```gauss
qOut = quaidsFit(w, intcpt, prices, totexp, instr, aCtl);
print "" $+ qOut.model $+ ", support tier " $+ quaidsTier(qOut);
```

## Source

`quaidspost.src`

## See Also

[quaidsWorkflowTier](quaidsWorkflowTier.md), [quaidsControlCreate](quaidsControlCreate.md), [ptFromQuaidsV](ptFromQuaidsV.md)
