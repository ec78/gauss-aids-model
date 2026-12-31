# quaidsEndogeneityFit

## Purpose

One-call expenditure-endogeneity and weak-instrument report for either
expenditure mode: fits the IV model, runs the classical endogeneity test
([quaidsExogeneityTest](quaidsExogeneityTest.md)'s statistic) and computes
the weak-IV statistics ([quaidsWeakIVFit](quaidsWeakIVFit.md)'s), and
returns them in one `quaidsEndogOut` structure. **Experimental.**

## Format

```gauss
eOut = quaidsEndogeneityFit(w, intcpt, prices, totexp, instr, aCtl);
eOut = quaidsEndogeneityFit(w, intcpt, prices, totexp, instr, aCtl, clusterId=myClusters, weight=myWeight);
```

## Parameters

- `w`, `intcpt`, `prices`, `totexp` - as for [quaidsFit](quaidsFit.md).
- `instr` (*TxL matrix, L >= 1*) - excluded instruments. Required: scalar
  `instr` is an error, since neither the test nor the weak-IV statistics
  exist without instruments.
- `aCtl` (*`quaidsControl` structure*) - model settings and the
  expenditure mode ([quaidsSetExpenditureMode](quaidsSetExpenditureMode.md)).
- `clusterId` (*Tx1 vector, OPTIONAL, keyword argument, default `0`*) -
  cluster labels for the robust weak-IV F (CR1 instead of HC1).
- `weight` (*Tx1 vector, OPTIONAL, keyword argument, default `0`*) - a
  sampling weight, passed to the fits and the first stage.

## Returns

`eOut` is a `quaidsEndogOut` structure (defined in `src/quaidsendog.src`):

| Field | Meaning |
| --- | --- |
| `mode`, `model`, `n` | `"iv"` or `"exogenous"` (from `aCtl`); `"LA-AIDS"`/`"Stone QUAIDS"`/`"AIDS"`/`"QUAIDS"`; number of goods |
| `testValid`, `testReason` | `1` if the test was computed; otherwise why not (`"IV fit did not converge"`, `"auxiliary IV fit did not converge"`, `"u-block covariance not positive definite"`) |
| `stat`, `pval`, `df` | classical Wald chi-square on the `u` coefficients (uses the IV fit's `bestV`), p-value, `n-1` |
| `robustValid`, `robustType`, `robustStat`, `robustPval`, `robustReason` | robust Wald: **not reported in this release** (`robustValid = 0`, statistics missing, `robustReason` says why); `robustType` is what it would be (`"HC1"`/`"CR1"`) |
| `ivConverged`, `ivIterations` | convergence of the IV fit the test uses |
| `uCoef`, `uSE` | `(n-1) x 1` `u` coefficients of that fit and their classical standard errors |
| `weakValid`, `weakNinst`, `weakPartialF`, `weakPartialFPval`, `weakPartialFDf1`, `weakPartialFDf2`, `weakRobustF`, `weakRobustFPval`, `weakRobustType`, `weakPartialRsq`, `weakSyCritSize`, `weakSyCritBias`, `weakWeak10Size`, `weakPrimaryStat` | the [quaidsWeakIVFit](quaidsWeakIVFit.md) fields, with a `weak` prefix |

## Remarks

- **IV mode** (the default): the IV fit is the caller's own model, fitted
  once; the test is computed on its `bestB`/`bestV` and needs it to have
  converged.
- **Exogenous mode**: the exogenous fit is run, then the auxiliary IV fit
  (same data and settings with the control function, started at the H0
  point for the iterated models), whose `u` coefficients are tested. The
  exogenous-mode warning is printed once. The numbers equal the
  `endogTest*` fields a top-level exogenous `quaidsFit()` stores.

Prints nothing else; use [printQuaidsEndogeneity](printQuaidsEndogeneity.md).

The robust Wald version of the test is withheld: the
[quaidsRobustFit](quaidsRobustFit.md) covariance it needs was mis-scaled
before 0.6.1, and re-enabling the test on the fixed covariance, with its
own external validation, is pending. The weak-IV robust F is computed
independently and is not affected.

Size and power evidence and its limits: see
[quaidsExogeneityTest](quaidsExogeneityTest.md) and the
[methodology notes](../METHODOLOGY_NOTES.md#expenditure-endogeneity-test-and-weak-instrument-statistics).

## Examples

```gauss
aCtl = quaidsControlCreate();
aCtl.linear = 1;
aCtl.maxiter = 1;                                   // LA-AIDS
eOut = quaidsEndogeneityFit(w, intcpt, prices, totexp, instr, aCtl);
call printQuaidsEndogeneity(eOut);

if eOut.testValid == 1 and eOut.pval < .05;
    print "Exogeneity rejected at 5%: keep the IV estimator.";
endif;
```

## Source

`quaidsendog.src`

## See Also

[printQuaidsEndogeneity](printQuaidsEndogeneity.md),
[quaidsExogeneityTest](quaidsExogeneityTest.md),
[quaidsWeakIVFit](quaidsWeakIVFit.md),
[quaidsSetExpenditureMode](quaidsSetExpenditureMode.md),
[quaidsWorkflowFit](quaidsWorkflowFit.md)
