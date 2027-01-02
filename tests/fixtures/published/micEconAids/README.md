# R `micEconAids` AIDS references (roadmap E3)

`generate_miceconaids_reference.R` writes `miceconaids_reference.json`:
LA-AIDS and iterated AIDS (`method = "IL"`) fits from the R package
`micEconAids` (Arne Henningsen, CRAN, GPL >= 2), with homogeneity and
symmetry imposed and expenditure exogenous (`estMethod = "SUR"`,
systemfit defaults: `maxiter = 1`, i.e. one-step FGLS, and
`methodResidCov = "geomean"`, checked in `systemfit:::systemfit.control`).

```
Rscript tests/fixtures/published/micEconAids/generate_miceconaids_reference.R
```

Tools used: R 4.5.0, micEconAids 0.6.20, systemfit 1.1.30, miscTools
0.6.30, haven 2.5.4, jsonlite 2.0.0, digest 0.6.37 (all already in the
user library; nothing installed for E3). The JSON records these
versions, the script's sha256 and the input sha256s.

| Run id | Data | Spec |
| --- | --- | --- |
| `blanciforti86_LA_S` | Blanciforti86 rows 1-32 | LA, Stone index |
| `blanciforti86_LA_Ls` | same | LA, simplified Laspeyres, base = sample-mean prices (`pxBase = 1:32`) |
| `blanciforti86_IL_alpha0_0` | same | IL, start "Ls", alpha0 = 0, ILtol 1e-10 (11 iterations) |
| `food_LA_S` | `food.dta` | LA, Stone index |
| `food_LA_Ls` | same | LA, "Ls", `pxBase = 1:4048` |
| `food_IL_alpha0_5` | same | IL, start "Ls", alpha0 = 5, ILtol 1e-10 (8 iterations) |

Each run stores alpha, beta, gamma (K x K, row i = equation i) and
micEconAids's `coef$stat` table (estimate and SE for every parameter of
all K equations).

**Data.** Blanciforti86 is taken from the package and checked equal (max
abs diff 0) to `../blanciforti86_food32.csv`. That CSV is a text file (git `text=auto`):
its committed blob is LF, but a Windows checkout with `core.autocrlf` has
CRLF. The JSON records `blanciforti86_csv_sha256_lf` (sha256 of the file
with CR bytes removed, `0278e4f0...c6333d`, equal to the committed blob in
any checkout) and `blanciforti86_csv_sha256_checkout_raw` (raw bytes of
the checkout the script ran on, `79f82bb6...b885e9` for a CRLF checkout). `food.dta` is read with
`haven`; prices and expenditure are rebuilt as `exp(lnp1..4)` and
`exp(lnexp)` so that micEconAids's internal logs equal the stored
regressors used by Poi and [R] nlsur.

**Consistency checks.** `blanciforti86_IL_alpha0_0` equals line B2 of the
older `../r_exogenous_reference_output.txt` (max abs diff 4.7e-13 over
all 24 coefficients), with the
same 11 iterations. On `food.dta`, `food_IL_alpha0_5` differs from the
nonlinear ML AIDS (`../replica_quaids/replica_output.json`, equal to
[R] nlsur Example 5) by about 2e-4 in alpha1 (0.3166106 vs 0.3163958).
That gap is expected, not a failure: the IL fixed point holds the translog
index fixed at the previous coefficients, so it is not the ML estimate,
and its SUR step is one-step FGLS with systemfit's `geomean` residual-
covariance divisor. Use these runs as references for the library's LA-AIDS and
iterated AIDS in exogenous mode, not for nonlinear AIDS.
