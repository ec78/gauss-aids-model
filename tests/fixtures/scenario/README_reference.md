# Scenario engine: independent Python reference (check R1)

`scenario_reference.py` is check **R1** of `dev/SCENARIO_ENGINE_DESIGN.md`
section 7.2. It was written by a different agent from the D-C4.3
implementer, from the published formulas (Banks, Blundell and Lewbel 1997
indirect utility; Banks, Blundell and Lewbel 1996 second-order
approximation; stratified cluster linearization from Wolter 2007 and
Lohr 2022) and design sections 3 and 7 only. No GAUSS implementation code
was read. Every formula is written out, with its source, in the header of
the script ([F1]-[F12]).

Dependencies: Python 3, numpy, scipy (standard library otherwise). Run in
isolated mode:

```
python -I scenario_reference.py --self-test
```

## Self-test (synthetic, hand-checkable)

34 checks, independent of the fixture:

| ID | Check |
| --- | --- |
| S1 | Cobb-Douglas (`G = beta = lambda = 0`): CV/EV equal `x(exp(alpha_h'd)-1)`, `x(1-exp(-alpha_h'd))` (design K1). |
| S2 | Zero scenario: CV1/CV2 exactly 0, CV/EV 0 to rounding (I5). |
| S3 | `ln V(e(u,p),p) = u`. |
| S4 | Closed-form QUAIDS CV equals the Shephard path integral (40-node Gauss-Legendre, compensated `ln e` by root finding, not by the closed form) (K2). |
| S5 | EV equals EV by root finding of `ln V(y,p0) = u1` (K3). |
| S6 | Analytic Hicksian elasticities match the finite-difference Hessian of `ln e(u0,p)`; gradient equals the shares; rows sum to 0. |
| S7 | `|CV1-CV| = O(d^2)`, `|CV2-CV| = O(d^3)` (log-log slopes), `CV <= CV1` (I4). |
| S8 | Two-good case with CV, CV1, CV2 computed by hand. |
| S9 | Weighted quantile groups: equal weights, ties at a cut (stay low), unequal weights. |
| S10 | Stratified cluster variance with FPC as fraction and as PSU population count, census (`f = 1` gives 0), singleton options error/certainty/centered, all against hand arithmetic. |
| S11-S12 | Aggregation identities (I3), with-replacement SE by hand, domain ratio SE by hand, weight scaling, invalid exclusion and excluded weight share. |

## Reference numbers for the D-C4.3 fixture

The input CSVs (`scenario_config.csv`, `scenario_params.csv`,
`scenario_households.csv`, `scenario_spec.csv`) and their format note
(`README.md`) are defined by the D-C4.3 implementer (PR #24). Only those
files were read, and the script follows the "Definitions" section of
that note. With the inputs in this directory:

```
python -I scenario_reference.py --fixture-dir . --out .
```

writes (deterministic, byte-identical on rerun, about 7 s):

- `scenario_reference_households.csv`: `model,scenario,hh_id,group,cv,ev,cv1,cv2,revenue,excessburden`
  (2 models x 5 scenarios x 2000 households);
- `scenario_reference_groups.csv`: `model,scenario,group,measure,stat,value,se_design`
  (groups 0 = all, 1..10 = weighted lnx deciles; `se_design` for `cv`, `ev`
  under the main strata/psu/fpc design);
- `scenario_reference_summary.txt`: headline numbers plus the run's own
  checks.

The run also re-checks itself on the real fixture and stops on any failure:
- adding-up, homogeneity and symmetry of the parameters;
- CV by the Shephard path integral and EV by root finding, on every 50th
  household, against the closed form (max relative error 3e-12);
- `CV <= CV1` at every household where the Slutsky matrix is negative
  semi-definite. Two AIDS households fail curvature, and they are the
  only places `CV > CV1` occurs. QUAIDS has no curvature failures;
- group totals summing to the overall total, and loss shares summing to 1.

The decile cuts are not on a knife edge: all `lnx` values are distinct,
and the closest cumulative weight share to any `g/10` is 6.8e-5 away.

Every household is valid under the design section 3.1 flags, so no
household is excluded. Tolerances for comparison (design section 7.2):
`1e-8` relative on point values and `1e-6` relative on `se_design`.

Interpretation choices where the design left room:
- Hicksian elasticities in CV2 are the exact model-implied ones (header [F6]).
- The FPC column is treated as a sampling fraction if `<= 1`, and as the
  PSU population count otherwise.
- Singleton strata: `centered` follows the R `survey` "adjust" rule. The
  fixture's main design has no singleton strata.

Inputs used (PR #24 head `ffb92d3`), sha256:

```
850bf6a93b9ee4406fec436e61b5ec339e883435d00638d3d0776c3b8b6c2c16 *scenario_config.csv
ec8196032e0409e28d7ab03eac38b14a8d12260915a0117e65af150a715a0576 *scenario_households.csv
ec96872881bb73660c9bc16adb428cbf28c2457af8959388bb60f10ef8b6b60a *scenario_params.csv
0d01296b21c6cf7e2567959289e01d9433ff909f6d7dcb2307b8bfd871f43e87 *scenario_spec.csv
```

If the fixture is regenerated, rerun the script and commit the new outputs.
