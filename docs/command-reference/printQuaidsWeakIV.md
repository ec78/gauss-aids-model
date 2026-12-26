# printQuaidsWeakIV

## Purpose

Prints the weak-instrument report stored in a `quaidsWeakIVOut` structure
from [quaidsWeakIVFit](quaidsWeakIVFit.md).

## Format

```gauss
call printQuaidsWeakIV(ivOut);
```

## Parameters

- `ivOut` (*`quaidsWeakIVOut` structure*) - from `quaidsWeakIVFit()`.

## Returns

Nothing; prints to the console.

## Remarks

Prints the number of observations, excluded instruments and included
regressors; the classical partial F with its `F(df1, df2)` p-value; the
robust (HC1 or CR1) partial F; the partial R-squared; which statistic is
primary; the Stock-Yogo 2SLS maximal-size (and, for `L >= 3`,
relative-bias) critical values with the "weak at 10% maximal size" flag,
or a note that the table has no value for this `L`; and a closing line
that the Stock-Yogo values are guidance only (derived for linear 2SLS with
homoskedastic errors, not for this control-function share system and not
for the robust F).

## Examples

```gauss
ivOut = quaidsWeakIVFit(intcpt, prices, totexp, instr);
call printQuaidsWeakIV(ivOut);
```

## Source

`quaidsendog.src`

## See Also

[quaidsWeakIVFit](quaidsWeakIVFit.md),
[printQuaidsEndogeneity](printQuaidsEndogeneity.md)
