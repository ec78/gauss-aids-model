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
  (for example `bestB`/`bestV` of [quaidsRobustFullFit](quaidsRobustFullFit.md)),
  in the layout of a fit with this `aCtl`: the `1 + nint` intercept rows
  (constant first), `n` gamma rows, beta, lambda (QUAIDS) and, for an IV
  fit only, the `u` row. The expenditure mode of `aCtl` sets the expected
  row count (IV: `k + 1`, exogenous: `k`, with
  `k = 1 + nint + n + 1`, plus 1 for QUAIDS); any other count is an
  error. A hand-built `b` for an IV control needs a `u` row (zeros will
  do). `v` must be finite and have no materially negative variance; a
  singular `v` (from restrictions) is fine.
- `intcptPt` (*(1+nint) x 1 vector*) - the intercept point **with** the
  constant: its first element must be 1 (checked, to rounding).
  [quaidsEvalPoint](quaidsEvalPoint.md) gives the mean.
- `pricesPt` (*n x 1 vector*) - log prices at the point.
- `totexpPt` (*scalar*) - log total expenditure at the point.
- `aCtl` (*`quaidsControl` structure*) - the control struct of the fit.
- `tol` (*OPTIONAL keyword, default `1e-8`*) - relative tolerance for the
  NSD flag: a finite, nonnegative scalar.

All inputs must be finite (no missing, NaN or infinite values).

## Returns

- `sOut` (*`quaidsSlutzkyOut` structure*):
  - `n`, `wnam` - number of goods and their names (`W1..Wn`).
  - `s` (*n x n*) - `s[i, j] = w_i * e*_ij`: rows are goods, columns
    prices (the layout of `quaidsElasFit`'s `epc`).
  - `se` (*n x n*) - delta-method standard errors of `s`, the square roots
    of the diagonal of `v`. Only rounding-sized negative variances (relative
    to the largest) are set to zero, in `v` and `se` alike; a materially
    negative one is an error.
  - `v` (*n^2 x n^2*) - delta-method covariance of `vec(s)` (column
    stacking: `se[i, j] = sqrt(v[(j-1)n+i, (j-1)n+i])`).
  - `shares` (*n x 1*) - fitted shares at the point.
  - `eigval` (*n x 1*) - eigenvalues of `(s + s')/2`, ascending.
  - `maxEig` - the largest; `nsd` - 1 if `maxEig <= tol * max(1, max|eigval|)`.
  - `tol` - the tolerance used.

## Remarks

`s` is the share form of the Slutzky matrix. Algebraically it is
`s = diag(w) * epc`, the compensated elasticities of
[quaidsElasFit](quaidsElasFit.md) times the shares
([quaidsSharesFit](quaidsSharesFit.md)). It is computed directly,
without dividing by the shares, so a zero or near-zero fitted share still
gives a finite matrix:
`s = M - diag(w) + (w + dw/dln x) * w'`, where `M` is the log-price
derivative of the shares at fixed `ln x`.

**What it measures.** `s` is the structural AIDS/QUAIDS demand system
evaluated at the supplied coefficients, with the translog price index: the
same post-estimation convention as `quaidsElasFit`, for every model. For
the one-step models (LA-AIDS, Stone QUAIDS) it is **not** the derivative
of the estimated regression. Those fits deflate expenditure by a fixed
Stone index built from mean shares (and Stone QUAIDS uses the plain square
of the deflated expenditure), which has different log-price derivatives.

Adding-up makes the columns of `s` sum to zero, so `s` has a zero
eigenvalue. That need not be an eigenvalue of the symmetric part
`(s + s')/2` reported here: it is one only when the rows sum to zero as
well. The rows sum to zero when homogeneity was imposed, and `s` is
symmetric when symmetry was imposed **successfully** (`qOut.homogeneous
= 1` and `qOut.symValid = 1`). A failed symmetry step leaves the
homogeneity-only estimate.

Negative semidefiniteness depends only on the symmetric part, which is
why the eigenvalues are those of `(s + s')/2`. The NSD flag is a
numerical check with a relative tolerance, not a statistical test.

**Relation to [quaidsSlutzky](quaidsSlutzky.md).** From 0.8.0
`quaidsSlutzky` prints summaries of the eigenvalues of this same
symmetric part, observation by observation. Before 0.8.0 it used a
closed form that equals `s'` only when gamma is symmetric, so on an
unconstrained fit its eigenvalues were wrong (on the test data by up to
0.09). With symmetry imposed the two always agreed to rounding.

The standard errors use the one-sided numerical Jacobian of
`quaidsElasFit`. The whole covariance `J v J'`, off-diagonal elements
included, matches an independent central-difference delta method
(`tests/quaids_slutzkyfit_test.e`). `b` and `v` carry no convergence
flag: check `qOut.converged` before calling. The test also checks a 3-good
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
