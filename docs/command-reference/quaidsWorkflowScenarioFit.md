# quaidsWorkflowScenarioFit

## Purpose

**Deprecated (0.8.0, removal 1.0.0).** Old name of [quaidsWorkflowWelfareFit](quaidsWorkflowWelfareFit.md), renamed because it was one word-swap away from the household-level [quaidsScenarioWorkflowFit](quaidsScenarioWorkflowFit.md).

## Format

```gauss
wfOut = quaidsWorkflowScenarioFit(w, intcpt, prices, totexp, instr, aCtl,
    intcptPt, pricesPt0, pricesPt1, totexpPt0, clusterId=0, weight=0);
```

## Parameters

The parameters of [quaidsWorkflowWelfareFit](quaidsWorkflowWelfareFit.md), in the same order.

## Returns

The `quaidsWorkflowOut` of [quaidsWorkflowWelfareFit](quaidsWorkflowWelfareFit.md), unchanged.

## Remarks

Calls `quaidsWorkflowWelfareFit` with the same arguments; the result is identical. The first call in a GAUSS session prints one line,
`NOTE: quaidsWorkflowScenarioFit() is deprecated and will be removed in 1.0.0; use ... instead
(shown once per session).`; later calls print nothing. See the
[migration table](../COMMAND_REFERENCE.md#migrating-from-deprecated-names).

## Examples

```gauss
// old
wfOut = quaidsWorkflowScenarioFit(w, intcpt, prices, totexp, instr, aCtl, iPt, p0, p1, x0);
// new
wfOut = quaidsWorkflowWelfareFit(w, intcpt, prices, totexp, instr, aCtl, iPt, p0, p1, x0);
```

## Source

`quaidsworkflow.src`

## See Also

[quaidsWorkflowWelfareFit](quaidsWorkflowWelfareFit.md), [quaidsScenarioWorkflowFit](quaidsScenarioWorkflowFit.md)
