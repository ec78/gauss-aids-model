# PR-202 D5: 200-seed sweep with stability columns (design section 7.5)

Seeds 1-200, `_quaidsSyntheticDGP(3000, seed, q, 1)`, `maxiter = 100`, `err = 1e-4`, `homogenous = 1`, `relax = 1` (the Milestone 12 sweep configuration). Seeds 1-30 come from the D5 equivalence run (dev), 31-200 from H1. Per-seed rows: `sweep_200.csv`.

## AIDS

| sweep bucket | n | startStable = 1 | startStable = 0 | cheap NO-CAUTION |
|---|---:|---:|---:|---:|
| never-converged | 78 | 0 | 78 | 0 |
| converged-but-wrong | 38 | 20 | 18 | 38 |
| converged-correctly | 84 | 84 | 0 | 84 |

| population (protocol section 6) | n | startStable = 1 | startStable = 0 |
|---|---:|---:|---:|
| NC | 78 | 0 | 78 |
| SW | 18 | 0 | 18 |
| UO | 20 | 20 | 0 |
| CC | 84 | 84 | 0 |
| LM | 0 | 0 | 0 |

| multi-start status | n |
|---|---:|
| 0 ok | 103 |
| 1 NOT-CONVERGED | 78 |
| 4 DOMINATED | 18 |
| 6 CAUTION | 1 |

## QUAIDS

| sweep bucket | n | startStable = 1 | startStable = 0 | cheap NO-CAUTION |
|---|---:|---:|---:|---:|
| never-converged | 109 | 0 | 109 | 0 |
| converged-but-wrong | 43 | 9 | 34 | 36 |
| converged-correctly | 48 | 39 | 9 | 44 |

| population (protocol section 6) | n | startStable = 1 | startStable = 0 |
|---|---:|---:|---:|
| NC | 109 | 0 | 109 |
| SW | 33 | 0 | 33 |
| UO | 10 | 9 | 1 |
| CC | 48 | 39 | 9 |
| LM | 0 | 0 | 0 |

| multi-start status | n |
|---|---:|
| 0 ok | 47 |
| 1 NOT-CONVERGED | 109 |
| 4 DOMINATED | 38 |
| 5 MULTIPLE-SOLUTIONS | 4 |
| 6 CAUTION | 1 |
| 8 PROBE-FAILED | 1 |
