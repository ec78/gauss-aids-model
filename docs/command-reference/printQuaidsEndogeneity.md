# printQuaidsEndogeneity

## Purpose

Prints the expenditure-endogeneity and weak-instrument report stored in a
`quaidsEndogOut` structure from
[quaidsEndogeneityFit](quaidsEndogeneityFit.md).

## Format

```gauss
call printQuaidsEndogeneity(eOut);
```

## Parameters

- `eOut` (*`quaidsEndogOut` structure*) - from `quaidsEndogeneityFit()`.

## Returns

Nothing; prints to the console.

## Remarks

Prints the mode and model; H0; the classical Wald `chi2(n-1)` and p-value
(or "unavailable" with the reason); the robust-test line, which in this
release prints the reason it is not reported; the `u` coefficient and
standard error of each equation; and a one-line weak-IV summary (classical
and robust partial F, partial R-squared, and the Stock-Yogo 10% maximal
size value as guidance). For the full weak-IV block use
[printQuaidsWeakIV](printQuaidsWeakIV.md) on
[quaidsWeakIVFit](quaidsWeakIVFit.md)'s output.

## Examples

```gauss
eOut = quaidsEndogeneityFit(w, intcpt, prices, totexp, instr, aCtl);
call printQuaidsEndogeneity(eOut);
```

## Source

`quaidsendog.src`

## See Also

[quaidsEndogeneityFit](quaidsEndogeneityFit.md),
[printQuaidsWeakIV](printQuaidsWeakIV.md)
