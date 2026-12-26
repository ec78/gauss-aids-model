# printQuaidsScenarioWorkflow

## Purpose

Prints the result of
[quaidsScenarioWorkflowFit](quaidsScenarioWorkflowFit.md): the model and
tier banner, the convergence and stability echo, the incidence table, and
the CV table with the robust `seParam`.

## Format

```gauss
call printQuaidsScenarioWorkflow(scOut);
```

## Parameters

- `scOut` (*`quaidsScenarioWorkflowOut` structure*) - from
  [quaidsScenarioWorkflowFit](quaidsScenarioWorkflowFit.md).

## Returns

Nothing. Output only.

## Remarks

For iterated AIDS and QUAIDS the banner carries an "Experimental" note:
check convergence and diagnostics, the welfare numbers are only as
reliable as the fit. The status line shows `converged`, the cheap-tier
stability label, the number of households and the number of invalid
households. The incidence table is printed by
[printQuaidsIncidence](printQuaidsIncidence.md) with `seParam` from
`bestV`. When the robust covariance is available, a second CV table
follows with the robust `seParam`.

## Examples

```gauss
scOut = quaidsScenarioWorkflowFit(w, intcpt, prices, totexp, instr, aCtl, sc, des, grp);
call printQuaidsScenarioWorkflow(scOut);
```

## Source

`quaidsscenario.src`

## See Also

[quaidsScenarioWorkflowFit](quaidsScenarioWorkflowFit.md),
[printQuaidsIncidence](printQuaidsIncidence.md)
