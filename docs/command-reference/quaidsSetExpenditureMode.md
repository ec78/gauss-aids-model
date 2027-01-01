# quaidsSetExpenditureMode

## Purpose

Chooses how [quaidsFit](quaidsFit.md) treats log total expenditure:
instrumented through the control function (`"iv"`, the default) or as
exogenous (`"exogenous"`, no control function). Exogenous mode is
**Experimental** and is offered alongside the IV default, not as a
replacement for it.

## Format

```gauss
aCtl = quaidsSetExpenditureMode(aCtl, mode);
```

## Parameters

- `aCtl` (*`quaidsControl` structure*) - a control struct, typically from
  [quaidsControlCreate](quaidsControlCreate.md).
- `mode` (*string*) - `"iv"` (the default; log total expenditure is
  instrumented and the first-stage residual `u` enters every share
  equation) or `"exogenous"` (no control function). Case-insensitive.

## Returns

`aCtl` - the same `quaidsControl` structure with `aCtl.exogenous` set to
`0` (`"iv"`) or `1` (`"exogenous"`).

## Remarks

Any other `mode`, or a non-string argument, is an error (`errorlog` +
`end`).

In exogenous mode, `quaidsFit()` estimates the share system without `u`
(`qOut.nu = 0`, no `u` row in `qOut.bestB`) and **always prints a
warning**, which cannot be switched off:

- with instruments (`instr` a `T x L` matrix), the warning reports the
  expenditure-endogeneity test from an auxiliary IV fit, and the test is
  stored in `qOut.endogTestValid`, `endogTestStat`, `endogTestPval`,
  `endogTestDf`, `endogTestReason`; the first-stage weak-IV statistics are
  stored in `qOut.ivPartialF`, `ivPartialFPval`, `ivPartialRsq`;
- with `instr = 0` (allowed only in exogenous mode), the warning says
  exogeneity is **untested** and `qOut.endogTestReason = "no instruments"`.

Estimates are inconsistent if expenditure is in fact endogenous. Use
exogenous mode for like-for-like comparisons with software that does not
instrument expenditure, or when the endogeneity test does not reject with
adequate instruments; do not use it to make a fit converge or to get
different numbers. Iterated AIDS and QUAIDS stay Experimental in this mode
(it removes the control function, not the fixed-point iteration). See the
[usage guide](../USAGE_GUIDE.md#instrumental-variables-default-and-exogenous-mode).

Procedures that refit (`quaidsRobustBootstrapFit`,
`quaidsReplicateWeightFit`, the workflow helpers, `quaidsEndogeneityFit`)
read the mode from `aCtl` and print the warning once per call.
`quaidsZeroFit`, `quaidsTrendFit`, `quaidsStabilityDiagnostics`,
`quaidsStabilityMultiStart`, `quaidsCurvatureFit` and
`quaidsCurvatureBootstrapFit` do not support exogenous mode and stop with
a clear error.

A `quaidsControl` built by hand that never sets `exogenous` reads as the
IV default. `quaidsControl` also has a private field `_exogInner`, which
the package's own refitting helpers set on their inner fits; it is not a
user option and must never be set by hand (a fit with it set skips the
warning and the endogeneity test; with instruments it reports
`endogTestReason = "not computed for an internal refit"`, and with
`instr = 0` the reason stays `"no instruments"`).

## Examples

```gauss
aCtl = quaidsControlCreate();
aCtl.linear = 1;
aCtl.maxiter = 1;   // LA-AIDS (Stable); set both switches
aCtl = quaidsSetExpenditureMode(aCtl, "exogenous");

// With instruments: warning plus the endogeneity test from an auxiliary IV fit
qEx = quaidsFit(w, intcpt, prices, totexp, instr, aCtl);
print qEx.nu;               // 0
print qEx.endogTestPval;

// Without instruments: warning that exogeneity is untested
qEx0 = quaidsFit(w, intcpt, prices, totexp, 0, aCtl);
```

## Source

`quaidsutil.src`

## See Also

[quaidsGetExpenditureMode](quaidsGetExpenditureMode.md),
[quaidsControlCreate](quaidsControlCreate.md), [quaidsFit](quaidsFit.md),
[quaidsEndogeneityFit](quaidsEndogeneityFit.md),
[quaidsExogeneityTest](quaidsExogeneityTest.md)
