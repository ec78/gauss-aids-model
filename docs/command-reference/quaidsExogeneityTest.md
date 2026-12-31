# quaidsExogeneityTest

## Purpose

Expenditure-endogeneity test on an **IV-mode** fit: a system
control-function Durbin-Wu-Hausman test of H0 "log total expenditure is
exogenous", computed as the joint Wald test that the coefficients on the
first-stage residual `u` are zero in share equations `1..n-1` of
`qOut.bestB`. **Experimental.**

## Format

```gauss
{ stat, pval, df } = quaidsExogeneityTest(qOut);
{ stat, pval, df } = quaidsExogeneityTest(qOut, v);
```

## Parameters

- `qOut` (*`quaidsOut` structure*) - from an IV-mode
  [quaidsFit](quaidsFit.md) (`qOut.nu == 1`).
- `v` (*matrix, OPTIONAL, default `0`*) - `0` uses `qOut.bestV`.
  Otherwise a covariance of `vec(qOut.bestB)` in the same basis as
  `qOut.bestV` (size checked), for example the `bestV` of
  [quaidsReplicateWeightFit](quaidsReplicateWeightFit.md) or the
  covariance from
  [quaidsRobustBootstrapCovariance](quaidsRobustBootstrapCovariance.md).

## Returns

- `stat` (*scalar*) - the Wald chi-square statistic; missing if the `u`
  block of `v` is not positive definite.
- `pval` (*scalar*) - its chi-square p-value; missing with `stat`.
- `df` (*scalar*) - `n-1`.

## Remarks

The test uses `bestB` only (owner decision Q6): the most-constrained
estimate the fit produced. With the default `v = 0` it uses `qOut.bestV`,
which includes the generated-regressor correction for `u`; that term is
zero under H0, so the test's null distribution does not depend on it.

Errors (`errorlog` + `end`) on an exogenous-mode fit (`qOut.nu == 0`):
such a fit has no `u` coefficients, and its test, computed from an
auxiliary IV fit, is already in `qOut.endogTestStat`/`endogTestPval`.
Also errors on a `v` of the wrong size.

The **robust (HC1/CR1) version is not reported in this release.** Do not
pass the covariance from
[quaidsRobustCovariance](quaidsRobustCovariance.md) or
[quaidsRobustFit](quaidsRobustFit.md) expecting a validated robust test:
that covariance was mis-scaled before 0.6.1, and re-enabling the robust
test on the fixed covariance, with its own external check, is a pending
follow-up. [quaidsEndogeneityFit](quaidsEndogeneityFit.md) and the
workflow helpers report the robust statistics as missing, with the reason.

**Evidence.** On the Blanciforti86 data (LA-AIDS, no restrictions), the
`u` coefficients equal an independent R/Python regression with the
first-stage residual added (to `1e-9`), and the statistic equals an
independent numpy replica of the generated-regressor-corrected Wald (to
`1e-7` relative; `tests/quaids_exogenous_published_test.e`). In a frozen size and power study (roadmap stage D-C2.4) the
test met the protocol's pass rule (an overlap rule, not size control; see
the template sentence) for all three models; what may be claimed from it
is stated, in its only permitted wording, in the
[methodology notes](../METHODOLOGY_NOTES.md#expenditure-endogeneity-test-and-weak-instrument-statistics).
Any other setting is outside the protocol envelope (see the methodology
notes); at T = 100, for example, the test over-rejected (8.0% to 8.95% at
the nominal 5% level). A non-rejection
does not establish exogeneity: check the first-stage partial F
([quaidsWeakIVFit](quaidsWeakIVFit.md)) as well.

## Examples

```gauss
aCtl = quaidsControlCreate();
aCtl.linear = 1;
aCtl.maxiter = 1;                         // LA-AIDS
qOut = quaidsFit(w, intcpt, prices, totexp, instr, aCtl);

{ stat, pval, df } = quaidsExogeneityTest(qOut);
print "endogeneity test: chi2(" $+ ftos(df, "%*.*lf", 1, 0) $+ ") = "
    $+ ftos(stat, "%*.*lf", 1, 3) $+ ", p = " $+ ftos(pval, "%*.*lf", 1, 4);
```

## Source

`quaidsendog.src`

## See Also

[quaidsEndogeneityFit](quaidsEndogeneityFit.md),
[quaidsWeakIVFit](quaidsWeakIVFit.md),
[quaidsSetExpenditureMode](quaidsSetExpenditureMode.md),
[quaidsFit](quaidsFit.md), [quaidsHomogeneityTest](quaidsHomogeneityTest.md)
