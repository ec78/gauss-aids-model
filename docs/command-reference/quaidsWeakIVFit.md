# quaidsWeakIVFit

## Purpose

Weak-instrument statistics for the first stage of log total expenditure,
computed from the data alone (no share-system fit): the classical
excluded-instrument (partial) F, its heteroskedasticity-robust (HC1) or
cluster-robust (CR1) version, the partial R-squared of the instruments,
and Stock-Yogo (2005) critical values as guidance. Silent; returns a
`quaidsWeakIVOut` structure. **Experimental.**

## Format

```gauss
ivOut = quaidsWeakIVFit(intcpt, prices, totexp, instr);
ivOut = quaidsWeakIVFit(intcpt, prices, totexp, instr, clusterId=myClusters, weight=myWeight);
```

## Parameters

- `intcpt` (*TxK matrix, or scalar `0`*) - intercept shifters, as for
  [quaidsFit](quaidsFit.md); `0` for none.
- `prices` (*TxN matrix*) - **absolute** log prices, as for `quaidsFit()`.
- `totexp` (*Tx1 vector*) - log total expenditure.
- `instr` (*TxL matrix, L >= 1*) - the excluded instruments. Scalar
  `instr` (for example `0`) is an error: there is no first stage to test.
- `clusterId` (*Tx1 vector, OPTIONAL, keyword argument, default `0`*) -
  cluster labels; switches the robust F from HC1 to CR1.
- `weight` (*Tx1 vector, OPTIONAL, keyword argument, default `0`*) - a
  sampling weight, validated and normalized as in `quaidsFit()`.

## Returns

`ivOut` is a `quaidsWeakIVOut` structure (defined in `src/quaidsendog.src`):

| Field | Meaning |
| --- | --- |
| `nobs`, `ninst`, `nincluded` | observations; `L`; included exogenous regressors (`1 + K + N`) |
| `weighted`, `clustered`, `nClusters` | flags; number of clusters (`nobs` when not clustered) |
| `pi2` | `L x 1` first-stage coefficients on `instr` |
| `partialF`, `partialFPval`, `partialFDf1`, `partialFDf2` | classical (homoskedastic) partial F and its `F(L, T-k)` p-value |
| `robustF`, `robustFPval`, `robustFDf2`, `robustType` | robust Wald / `L`; `"HC1"` (`F(L, T-k)`) or `"CR1"` (`F(L, G-1)`) |
| `partialRsq` | partial R-squared of the excluded instruments |
| `syCritSize` | `4 x 1` Stock-Yogo 2SLS maximal-size critical values (10/15/20/25%); missing beyond the table |
| `syCritBias` | `4 x 1` Stock-Yogo 2SLS relative-bias critical values (5/10/20/30%); missing where undefined (`L < 3`) |
| `weak10Size` | `1` if `partialF` is below the 10% maximal-size value (missing if there is no value) |
| `primaryStat` | `"classical"`, or `"robust"` when weighted |

## Remarks

The first stage is the one [quaidsFit](quaidsFit.md) uses: log total
expenditure on a constant, `intcpt`, the `n-1` relative log prices plus
the absolute reference price, and `instr`. With one endogenous regressor
the classical partial F equals the Cragg-Donald and Sanderson-Windmeijer
F, and the robust F the Kleibergen-Paap rk Wald F, up to small-sample
degrees-of-freedom conventions (`ivreg2`, for example, scales its F
statistics by its own factors).

**Stock-Yogo values are guidance only.** They are derived for linear
2SLS or LIML with homoskedastic errors; here log total expenditure enters
a nonlinear share system through a control function, and the robust F
has no tabulated critical values. The table covers the published `n = 1`
range: maximal size for `L = 1..30` and relative bias for `L = 3..30`
(double-entry checked). Under sampling weights the robust F is the
primary statistic. The statistics refer to the `ln x` first stage only;
the quadratic QUAIDS term is covered by the same control function, not by
a separate first stage. The Montiel Olea-Pflueger effective F and
weak-IV-robust inference are not provided.

**Evidence.** Classical, HC1 and CR1 partial F and partial R-squared
match R (`car`, `sandwich`) and Python `statsmodels` to `1e-8` relative on
Blanciforti86 and on a synthetic `L = 3` clustered, weighted dataset
(`tests/quaids_weakiv_test.e`).

[quaidsPreflight](quaidsPreflight.md)'s `weakIV` flag uses the same
classical partial F.

## Examples

```gauss
ivOut = quaidsWeakIVFit(intcpt, prices, totexp, instr);
call printQuaidsWeakIV(ivOut);

// Cluster-robust (CR1) version
ivOutC = quaidsWeakIVFit(intcpt, prices, totexp, instr, clusterId=hhCluster);
print "robust type: " $+ ivOutC.robustType;
print "robust partial F:" ivOutC.robustF;
```

## Source

`quaidsendog.src`

## See Also

[printQuaidsWeakIV](printQuaidsWeakIV.md),
[quaidsEndogeneityFit](quaidsEndogeneityFit.md),
[quaidsExogeneityTest](quaidsExogeneityTest.md),
[quaidsPreflight](quaidsPreflight.md)
