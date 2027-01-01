# quaidsSlutzkyFit

## Purpose

The Slutzky matrix at one point, its delta-method standard errors and
the eigenvalues of its symmetric part, with a negative-semidefiniteness
flag. Silent; see [printQuaidsSlutzky](printQuaidsSlutzky.md).

## Format

```gauss
sOut = quaidsSlutzkyFit(b, v, intcptPt, pricesPt, totexpPt, aCtl);
sOut = quaidsSlutzkyFit(b, v, intcptPt, pricesPt, totexpPt, aCtl, tol=1e-6);
```

## Parameters

- `b`, `v` - `qOut.bestB` and `qOut.bestV`, or another full-basis pair
  (for example `bestB`/`bestV` of [quaidsRobustFullFit](quaidsRobustFullFit.md)).
- `intcptPt` (*(1+nint) x 1 vector*) - the intercept point **with** the
  constant. [quaidsEvalPoint](quaidsEvalPoint.md) gives the mean.
- `pricesPt` (*n x 1 vector*) - log prices at the point.
- `totexpPt` (*scalar*) - log total expenditure at the point.
- `aCtl` (*`quaidsControl` structure*) - the control struct of the fit.
- `tol` (*OPTIONAL keyword, default `1e-8`*) - relative tolerance for the
  NSD flag.

## Returns

- `sOut` (*`quaidsSlutzkyOut` structure*):
  - `n`, `wnam` - number of goods and their names (`W1..Wn`).
  - `s` (*n x n*) - `s[i, j] = w_i * e*_ij`: rows are goods, columns
    prices (the layout of `quaidsElasFit`'s `epc`).
  - `se` (*n x n*) - delta-method standard errors of `s`.
  - `v` (*n^2 x n^2*) - delta-method covariance of `vec(s)` (column
    stacking: `se[i, j] = sqrt(v[(j-1)n+i, (j-1)n+i])`).
  - `shares` (*n x 1*) - fitted shares at the point.
  - `eigval` (*n x 1*) - eigenvalues of `(s + s')/2`, ascending.
  - `maxEig` - the largest; `nsd` - 1 if `maxEig <= tol * max(1, max|eigval|)`.
  - `tol` - the tolerance used.

## Remarks

`s` is the share form of the Slutzky matrix: `s = diag(w) * epc`,
exactly the compensated elasticities of
[quaidsElasFit](quaidsElasFit.md) times the shares
([quaidsSharesFit](quaidsSharesFit.md)), so it is the derivative of the
fitted demands. Its columns sum to zero (adding-up), so one eigenvalue is
zero; with homogeneity imposed its rows sum to zero too, and with symmetry
imposed it is symmetric.

Negative semidefiniteness depends only on the symmetric part, which is
why the eigenvalues are those of `(s + s')/2`.

**Relation to [quaidsSlutzky](quaidsSlutzky.md).** `quaidsSlutzky`
prints eigenvalue summaries of a closed-form matrix that equals `s'`
only when gamma is symmetric. With homogeneity and symmetry imposed (the
default) the two agree to rounding; on an unconstrained fit they differ
(on the test data by up to 0.09, on entries up to 13), and `s` here is the
exact one.

The standard errors use the one-sided numerical Jacobian of
`quaidsElasFit`; they match an independent central-difference delta
method (`tests/quaids_slutzkyfit_test.e`). The test also checks a 3-good
LA-AIDS written out term by term.

For every observation of a sample, use
[quaidsSlutzkySampleFit](quaidsSlutzkySampleFit.md).

## Examples

```gauss
qOut = quaidsFit(w, intcpt, prices, totexp, instr, aCtl);
{ intcptPt, pricesPt, totexpPt } = quaidsEvalPoint(qOut, prices, totexp);
sOut = quaidsSlutzkyFit(qOut.bestB, qOut.bestV, intcptPt, pricesPt, totexpPt, aCtl);
sOut.wnam = qOut.wnam;
printQuaidsSlutzky(sOut);
```

## Source

`quaidsslutzkyfit.src`

## See Also

[quaidsSlutzkySampleFit](quaidsSlutzkySampleFit.md), [printQuaidsSlutzky](printQuaidsSlutzky.md), [quaidsSlutzky](quaidsSlutzky.md), [quaidsElasFit](quaidsElasFit.md), [quaidsEvalPoint](quaidsEvalPoint.md)
