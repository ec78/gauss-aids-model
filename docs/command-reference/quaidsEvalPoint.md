# quaidsEvalPoint

## Purpose

Build the evaluation point the point procedures take
([quaidsElasFit](quaidsElasFit.md), [quaidsSharesFit](quaidsSharesFit.md),
[quaidsWelfareFit](quaidsWelfareFit.md),
[quaidsSlutzkyFit](quaidsSlutzkyFit.md)) from a fit: the mean intercept
block **with the leading constant**, the mean log prices and the mean log
total expenditure. Replaces the manual
`meanc(qOut.intcptFull~prices~totexp)` slicing.

## Format

```gauss
{ intcptPt, pricesPt, totexpPt } = quaidsEvalPoint(qOut, prices, totexp);
{ intcptPt, pricesPt, totexpPt } = quaidsEvalPoint(qOut, prices, totexp, weight=wt);
```

## Parameters

- `qOut` (*`quaidsOut` structure*) - from [quaidsFit](quaidsFit.md) on the same sample.
- `prices` (*T x n matrix*) - log prices, as passed to `quaidsFit`.
- `totexp` (*T x 1 vector*) - log total expenditure, as passed to `quaidsFit`.
- `weight` (*OPTIONAL keyword, default `0`*) - `0` for the unweighted
  mean, or a T x 1 vector of finite, nonnegative weights (no NaN, missing
  or infinite value) with a finite, positive sum for the weighted mean.

## Returns

- `intcptPt` (*(1+nint) x 1 vector*) - the intercept point; the first element is the constant, 1.
- `pricesPt` (*n x 1 vector*) - the mean log prices.
- `totexpPt` (*scalar*) - the mean log total expenditure.

## Remarks

`intcpt` has two meanings in this package. The fit-level procedures
(`quaidsFit`, the workflows, `quaidsHouseholdWelfareFit`) take the shifters
**without** the constant; the point procedures take an intercept point
**with** it. This procedure returns the second form, so its output goes
straight into the point procedures.

The unweighted point equals `wfOut.evalIntcpt`/`evalPrices`/`evalTotexp`
of [quaidsWorkflowFit](quaidsWorkflowFit.md), and the weighted one that of
[quaidsSurveyWorkflowFit](quaidsSurveyWorkflowFit.md), exactly
(`tests/quaids_post_test.e`). Any other point (a quantile, one household,
a scenario) is built by hand in the same layout.

Errors (`errorlog` + `end`) if `prices` or `totexp` do not match the
fit's sample, or on an invalid weight.

## Examples

```gauss
aCtl = quaidsControlCreate();
aCtl.linear = 1;
aCtl.maxiter = 1;                         // LA-AIDS
qOut = quaidsFit(w, intcpt, prices, totexp, instr, aCtl);

{ intcptPt, pricesPt, totexpPt } = quaidsEvalPoint(qOut, prices, totexp);
elasOut = quaidsElasFit(qOut.bestB, qOut.bestV, intcptPt, pricesPt, totexpPt, aCtl);
call printQuaidsElas(elasOut);
```

## Source

`quaidspost.src`

## See Also

[quaidsElasFit](quaidsElasFit.md), [quaidsSharesFit](quaidsSharesFit.md), [quaidsWelfareFit](quaidsWelfareFit.md), [quaidsSlutzkyFit](quaidsSlutzkyFit.md), [quaidsWorkflowFit](quaidsWorkflowFit.md)
