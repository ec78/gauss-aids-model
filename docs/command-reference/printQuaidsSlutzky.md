# printQuaidsSlutzky

## Purpose

Print a [quaidsSlutzkyFit](quaidsSlutzkyFit.md) result: the Slutzky
matrix with standard errors in parentheses, the eigenvalues of its
symmetric part and the negative-semidefiniteness verdict.

## Format

```gauss
printQuaidsSlutzky(sOut);
```

## Parameters

- `sOut` (*`quaidsSlutzkyOut` structure*) - from `quaidsSlutzkyFit`.

## Returns

Nothing. Prints to the output window.

## Remarks

Goods print as `sOut.wnam` (`W1..Wn`); set `sOut.wnam = qOut.wnam;` or
use [quaidsNameVector](quaidsNameVector.md) to name them.

## Examples

```gauss
sOut = quaidsSlutzkyFit(qOut.bestB, qOut.bestV, intcptPt, pricesPt, totexpPt, aCtl);
printQuaidsSlutzky(sOut);
```

## Source

`quaidsslutzkyfit.src`

## See Also

[quaidsSlutzkyFit](quaidsSlutzkyFit.md), [quaidsSlutzkySampleFit](quaidsSlutzkySampleFit.md), [quaidsSlutzky](quaidsSlutzky.md)
