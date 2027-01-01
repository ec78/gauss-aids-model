# quaidsSlutzkySampleFit

## Purpose

The Slutzky matrix at every observation of a sample, and which
observations violate negative semidefiniteness: the returned counterpart
of [quaidsSlutzky](quaidsSlutzky.md)'s printed summary.

## Format

```gauss
ssOut = quaidsSlutzkySampleFit(b, intcpt, prices, totexp, aCtl);
ssOut = quaidsSlutzkySampleFit(b, intcpt, prices, totexp, aCtl, tol=1e-6);
```

## Parameters

- `b` - `qOut.bestB`, in the layout of a fit with this `aCtl` (the row
  count is checked against the expenditure mode, as in
  [quaidsSlutzkyFit](quaidsSlutzkyFit.md)).
- `intcpt` (*T x (1+nint) matrix*) - the intercept block **with** the
  constant column: `qOut.intcptFull` (the argument `quaidsSlutzky` takes).
  Its first column must be 1 in every row (checked).
- `prices` (*T x n matrix*) - log prices.
- `totexp` (*T x 1 vector*) - log total expenditure.
- `aCtl` (*`quaidsControl` structure*) - the control struct of the fit.
- `tol` (*OPTIONAL keyword, default `1e-8`*) - relative tolerance, as in
  [quaidsSlutzkyFit](quaidsSlutzkyFit.md): a finite, nonnegative scalar.

All inputs must be finite. Observations with a zero fitted share are
evaluated directly (no division by the share).

## Returns

- `ssOut` (*`quaidsSlutzkySampleOut` structure*):
  - `n`, `nobs`.
  - `eigval` (*nobs x n*) - eigenvalues of the symmetric part, ascending per row.
  - `maxEig` (*nobs x 1*) - the largest per observation.
  - `violates` (*nobs x 1*) - 1 where the matrix is not NSD within `tol`.
  - `nViolate`, `shareViolate` - their count and share.
  - `tol`.

## Remarks

Each row equals [quaidsSlutzkyFit](quaidsSlutzkyFit.md) at that
observation; see its Remarks for the matrix and its relation to
`quaidsSlutzky` (they agree when symmetry is imposed). No standard errors
are computed here.

Curvature fails at many observations when fitted shares leave [0, 1], as
on the package's synthetic example data. To impose curvature, see
[quaidsCurvatureFit](quaidsCurvatureFit.md).

## Examples

```gauss
qOut = quaidsFit(w, intcpt, prices, totexp, instr, aCtl);
ssOut = quaidsSlutzkySampleFit(qOut.bestB, qOut.intcptFull, prices, totexp, aCtl);
print "share of households violating NSD:" ssOut.shareViolate;
```

## Source

`quaidsslutzkyfit.src`

## See Also

[quaidsSlutzkyFit](quaidsSlutzkyFit.md), [quaidsSlutzky](quaidsSlutzky.md), [quaidsCurvatureFit](quaidsCurvatureFit.md)
