# quaidsAddEndogTest

## Purpose

Fill `qOut.endogTestValid`, `endogTestStat`, `endogTestPval`,
`endogTestDf` and `endogTestReason` for a fit in the default IV mode,
where [quaidsFit](quaidsFit.md) leaves them missing. **Experimental**
(the tier of the endogeneity test).

## Format

```gauss
qOut = quaidsAddEndogTest(qOut);
qOut = quaidsAddEndogTest(qOut, v=vAlt);
```

## Parameters

- `qOut` (*`quaidsOut` structure*) - from `quaidsFit`.
- `v` (*OPTIONAL keyword, default `0`*) - `0` uses `qOut.bestV`;
  otherwise a covariance of `vec(qOut.bestB)`, as for
  [quaidsExogeneityTest](quaidsExogeneityTest.md).

## Returns

- `qOut` (*`quaidsOut` structure*) - the input with the five
  `endogTest*` fields set. No estimate changes.

## Remarks

The test is the Wald test that the `n-1` control-function (`u`)
coefficients are zero: the statistic of
[quaidsExogeneityTest](quaidsExogeneityTest.md) and of
`wfOut.endogTestStat` in [quaidsWorkflowFit](quaidsWorkflowFit.md), exactly
(`tests/quaids_post_test.e`). On LA-AIDS it also equals the auxiliary-IV
test that an exogenous-mode fit on the same data reports.

`quaidsFit` does not compute these fields for IV fits, by design (the
decision is recorded in `src/quaids.src`); this helper is the opt-in way
to have them in `qOut`, for example before saving or exporting the struct.

An exogenous-mode fit (`qOut.nu == 0`) already carries its own test and is
returned unchanged. A fit that did not converge gets `endogTestValid = 0`
and the reason `"IV fit did not converge"`, as in the workflow.

The robust (sandwich) version of the test is not validated in this
release; read the Remarks of
[quaidsExogeneityTest](quaidsExogeneityTest.md) before passing a robust
`v`.

## Examples

```gauss
qOut = quaidsFit(w, intcpt, prices, totexp, instr, aCtl);
qOut = quaidsAddEndogTest(qOut);
print "endogeneity: chi2 = " qOut.endogTestStat "  p = " qOut.endogTestPval;
```

## Source

`quaidspost.src`

## See Also

[quaidsExogeneityTest](quaidsExogeneityTest.md), [quaidsEndogeneityFit](quaidsEndogeneityFit.md), [quaidsWorkflowFit](quaidsWorkflowFit.md)
