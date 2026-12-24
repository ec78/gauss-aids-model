# Stock-Yogo critical values in `_quaidsStockYogo()` (D-C2.3)

`src/quaidsutil.src` `_quaidsStockYogo(L)` returns the Stock and Yogo
(2005) critical values for **one** endogenous regressor (n = 1) and L
excluded instruments:

| Table | L | Columns |
| --- | --- | --- |
| 2SLS maximal size (their Table 5.2) | 1..30 | 10% / 15% / 20% / 25% |
| 2SLS relative bias (their Table 5.1) | 3..30 | 5% / 10% / 20% / 30% |

The table returns missing values in three cases: for relative bias at L < 3
(undefined), for any L > 30, and for any non-integer L. `weak10Size`
(the weak-IV and workflow output) and `quaidsPreflight()`'s `weakIV` both
compare the classical partial F with the 10% maximal-size value. Preflight
falls back to 10 **only** for L > 30 (review finding 2; design 3.5).

The values are for linear 2SLS with homoskedastic errors. Here they are
guidance only: this is a control-function share system, and they do not
apply to the robust F. The printers say so.

## Double-entry check (all 232 values)

The files are in `stock_yogo/`, and `compare_stock_yogo.py` reruns the
whole check from the repository root:

1. **Independent entry**: `entry_size_2sls_n1.csv` and
   `entry_bias_2sls_n1.csv`, entered for this stage before any outside
   source was opened.
2. **Outside source A**: `cragg_*_2sls_n1.csv`, the N = 1 rows of
   `sy_size` / `sy_bias` in the cragg R package (`R/sysdata.rda`,
   github.com/beniaminogreen/cragg, loaded in R 4.5.0). The independent
   review anchored it to Stata's *ivregress postestimation* manual, which
   reprints the L = 4 row (size 24.58 / 13.96 / 10.26 / 8.31, bias
   16.85 / 10.27 / 6.71 / 5.34).
3. **Outside source B**: `ivreg2transcription_*_2sls_n1.csv`, an
   independent transcription of ivreg2's `s_cdsy()` table
   (`econlab/inference.py`, github.com/Joey2627/econ-data-lab).

**Results**:

- **Size, 120 values:** the entry, A and B all agree.
- **Relative bias, 112 values:** A and B agree on 111 values. They differ
  on one cell: **5% bias, L = 24: A gives 21.42, B gives 21.41.** The
  table uses **21.42**, from source A, which the Stata manual's reprinted
  row anchors to a published reprint. B's column reads
  `21.40 21.41 21.41 21.42` for L = 22..25, A's reads
  `21.40 21.41 21.42 21.42`. Both are monotone, so neither is obviously a
  typo. **This cell is not resolved against the paper.** The NBER, Harvard,
  Wisconsin and MIT copies of the paper all returned 403 or 404 from this
  machine. The cell is a relative-bias value, which is reported only: no
  decision in the package (`weak10Size`, preflight `weakIV`) uses the
  bias table.
- **The independent entry** had 21 wrong bias values, all at L >= 21 and
  off by 0.01 to 0.04. The double-entry check exists to catch exactly
  this: none of those values was used. The table in `src/` was taken from
  the cells where both outside sources agree, plus A for the one disputed
  cell.
- **GAUSS:** the table in `src/quaidsutil.src` was compared with the
  sources cell by cell (`compare_stock_yogo.py`: 232 cells OK). Its
  `_quaidsStockYogo(L)` output for L = 1..31 was also compared with the
  checked reference (0 mismatches; L = 31 all missing). The weak-IV test
  (`tests/quaids_weakiv_test.e`) checks the rows for L = 1, 3, 4 and 30,
  and checks that L = 31 is missing.

**Open (minor):** at D-C2.5, check the L = 24, 5% bias cell against the
paper or a Stata session if either becomes available.
