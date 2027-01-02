# Independent Python replica of QUAIDS (roadmap E3)

`replica_quaids.py` fits QUAIDS and AIDS on `../poi_food/food.dta` and
reproduces the published tables in `../poi_quaids/` (Poi 2002, Poi 2008,
[R] nlsur Example 5). Pinned output: `replica_output.json`.

**Authorship and independence.** Written on 2027-01-02 by a Claude agent
(Claude Opus 5.5) working roadmap stage E3, from the model equations in
Poi (2002, eq. 1-8) and the FGNLS definition in [R] nlsur (methods and
formulas). The author did not read, port or run this repository's GAUSS
code (`src/`). **The D-C1 implementer must be a different agent** from
this replica's author (roadmap E3 gate).

## Run

```
python -I tests/fixtures/published/replica_quaids/replica_quaids.py
```

Python 3.12.0, numpy 2.5.1, scipy 1.18.0, pandas 3.0.3 (recorded in the
JSON). About 10 seconds. It checks the `food.dta` sha256, rewrites
`replica_output.json` and prints the comparison with the published
targets. Reruns give the same numbers up to floating-point noise.

## What it computes

- **Model.** Shares w_i = alpha_i + sum_j gamma_ij ln p_j + beta_i ln(m/P)
  + (lambda_i / b(p)) [ln(m/P)]^2, with ln P = alpha0 + sum alpha_i ln p_i
  + 1/2 sum_ij gamma_ij ln p_i ln p_j, ln b(p) = sum beta_i ln p_i, alpha0
  = 5. AIDS is the same with lambda = 0. Regressors are the stored `lnp1`-
  `lnp4` and `lnexp` (not `log(expfd)`, which differs by up to 2.4e-7).
- **Restrictions.** Adding-up, homogeneity and symmetry by construction:
  15 free parameters for QUAIDS in Poi (2008)'s order (a1-a3, b1-b3, g11
  g12 g13 g22 g23 g33, l1-l3), 12 for AIDS; the fourth equation follows
  from the restrictions (a linear map, so the delta method is exact).
- **Estimator.** Iterated FGNLS on equations 1-3: NLS start, then
  Sigma = E'E/N and a Gauss-Newton minimisation of sum e' Sigma^-1 e,
  repeated to parameter change < 1e-13. At convergence this is the ML
  estimate: the analytic score of the concentrated log likelihood (Poi 2002,
  eq. 7) is below 4e-8 at the solution.
- **SEs.** (a) Gauss-Newton, inverse of sum_t J_t' Sigma^-1 J_t, the
  nlsur default; (b) Hessian, inverse of minus the numerical Hessian of
  the concentrated log likelihood (central differences of the analytic
  score), the `ml` form of Poi (2002).
- **Self-checks in the output.** Analytic Jacobian against finite
  differences (max error about 1e-10), score at the optimum, number of
  FGNLS iterations.

## Result (details in `../poi_quaids/README.md`)

| Target | Coef max abs diff | SE max abs diff |
| --- | --- | --- |
| Poi (2002) QUAIDS ML | 5.5e-8 | 3.4e-7 (Hessian SEs; Stata numerical Hessian) |
| Poi (2008) QUAIDS ifgnls | 5.5e-8 | 4.3e-8 |
| [R] nlsur Example 5 AIDS | 4.8e-8 | 4.7e-8 |

Log likelihood 13093.48744 (published 13093.487). AIDS log likelihood
13093.20198 (not published).

## Intended use

Reference for the GAUSS-side comparison (a later, separately scheduled
step): the library's exogenous-expenditure mode, nonlinear QUAIDS/AIDS,
alpha0 = 5, homogeneity and symmetry, zero shares included (do not apply
`quaidsZeroFit()`), against `replica_output.json` and the published
tables. Keep in mind: the library's parameter order, its `b(p)` and
lambda normalisation, and its SE type may differ from Poi's and need a
mapping.
