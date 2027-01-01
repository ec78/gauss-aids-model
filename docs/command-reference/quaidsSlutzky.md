# quaidsSlutzky

## Purpose

Tests negativity of the Slutzky matrix observation by observation, and
prints descriptive statistics on the eigenvalues.

## Format

```gauss
call quaidsSlutzky(b, intcpt, prices, totexp, aCtl);
```

## Parameters

- `b` (*matrix*) - parameter matrix; each column corresponds to a specific
  share; row order is intercept | prices | lx | lx2 | u. Typically
  `qOut.bestB`.
- `intcpt` (*Txnint matrix*) - independent variables, **including** the
  leading constant column -- typically `qOut.intcptFull`.
- `prices` (*Txn matrix*) - log prices, the full sample (not a single
  point).
- `totexp` (*Tx1 vector*) - log total expenditure, the full sample.
- `aCtl` (*`quaidsControl` structure*).

## Returns

Nothing (prints to the console): a table of eigenvalue descriptive
statistics (mean, std dev, min, Q1, Q2, Q3, max) computed observation by
observation, from smallest to biggest. The eigenvalues are those of the
symmetric part `(s + s')/2` of the share-form Slutzky matrix
`s = dw/dln p' + (dw/dln x) w' - diag(w) + w w'`, the matrix
[quaidsSlutzkyFit](quaidsSlutzkyFit.md) returns at one point. Demand theory implies the Slutzky
matrix should be negative semi-definite; negative eigenvalues are
consistent with theory, positive eigenvalues indicate a theory violation
at that observation.

## Remarks

**Changed in 0.8.0.** Before 0.8.0 the matrix was the closed form
`-diag(w) + w'w + gamma + (beta'beta + ...) * lx`, which is the Slutzky
matrix only when gamma is symmetric. On an unconstrained fit it dropped
the term `dw/dln x * p'(gamma - gamma')/2` and took the eigenvalues of a
possibly nonsymmetric matrix, so the printed eigenvalues were wrong (by up
to 0.07 on the test data). A fit with symmetry imposed prints the same
table as before (the two agree to rounding). The check is
`tests/quaids_slutzky_legacy_test.e`, against compensated finite
differences of the share equations.

Unlike [quaidsElasFit](quaidsElasFit.md), which evaluates at one point,
`quaidsSlutzky()` accepts an arbitrary sample (any number of rows).

This procedure only diagnoses curvature. To **impose** local concavity
(negative semi-definiteness of the Slutzky matrix at the sample mean) as
a constrained re-estimation, use the optional
[quaidsCurvatureFit](quaidsCurvatureFit.md) module (requires `optmt`).

## Examples

```gauss
qOut = quaidsFit(w, intcpt, prices, totexp, instr, aCtl);
call quaidsSlutzky(qOut.bestB, qOut.intcptFull, prices, totexp, aCtl);
```

## Source

`quaidsslutzky.src`

## See Also

[quaidsFit](quaidsFit.md), [quaidsElasFit](quaidsElasFit.md)
