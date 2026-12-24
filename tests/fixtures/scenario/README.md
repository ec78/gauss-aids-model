# Scenario-engine fixture (D-C4.3)

Shared fixture for the distributional scenario engine
(`dev/SCENARIO_ENGINE_DESIGN.md`, section 7). It is the **only coordination
point** between the GAUSS implementation (`src/quaidsscenario.src`) and the
independent references:

- **R1**: `scenario_reference.py` (numpy/scipy, run with `python -I`),
  written by a different agent from the published formulas, never from
  the GAUSS code;
- **R2**: `generate_r_survey_reference.R` (R `survey` package, design
  variance only).

The inputs are generated once by `make_scenario_fixture.py` (data only, no
formula) and committed. GAUSS tests read these CSV files, so every
implementation sees bit-identical doubles. Do not regenerate the CSVs
unless every reference output is regenerated too.

## Input files

All files are comma-separated with a header row. Numbers are written in
shortest round-trip form.

### `scenario_config.csv` (`key,value`)

| key | value | meaning |
| --- | --- | --- |
| `alpha0` | 5.0 | the translog constant `alpha_0` in `a(p)` |
| `n` | 4 | number of goods |
| `nint` | 2 | number of demographic shifters (`z1`, `z2`) |
| `k_groups` | 10 | number of weighted quantile groups (deciles) |
| `seed` | 20261223 | generator seed (information only) |

### `scenario_params.csv` (`model,row,label,g1..g4`)

Coefficient matrix `b` for model `aids` (8 rows) and `quaids` (9 rows), in
the row layout of `quaidsFit()`'s `bestB` without the `u` row:
`const | z1 | z2 | gamma1..gamma4 | beta | [lambda]`. Column `gj` is the
equation of good `j`. Adding-up, homogeneity and symmetry hold exactly.

### `scenario_households.csv` (H = 2000 rows)

| column | meaning |
| --- | --- |
| `hh_id` | 1..2000 |
| `stratum` | stratum code, 1..4 |
| `psu` | PSU code (`100*stratum + c`), nested in strata; 10, 12, 15, 13 PSUs |
| `psu_lonely` | as `psu`, except every household of stratum 1 is in PSU 101 (a singleton-PSU stratum; used only for the singleton-PSU checks) |
| `fpc` | stratum **PSU population count** `N_s` (40, 60, 30, 130) |
| `weight` | survey expansion weight `s_h` (> 0) |
| `z1`, `z2` | demographic shifters (without the constant) |
| `lnp1..lnp4` | absolute log base prices `p0_h` |
| `lnx` | log total expenditure `ln x_h` |
| `d5_1..d5_4` | household-specific log price change of scenario `S5` |

### `scenario_spec.csv` (`scenario,kind,good,dlnp,t0,t1,tau0,tau1,rho`)

One row per (scenario, good). Kinds:

| scenario | kind | new log price `p1_h` |
| --- | --- | --- |
| S1, S2 | `price` | `p0_h + dlnp` |
| S3 | `advalorem` | `p0_h + rho * (ln(1+t1) - ln(1+t0))` |
| S4 | `specific` | `ln( exp(p0_h) + rho * (tau1 - tau0) )` |
| S5 | `price_hh` | `p0_h + d5_h` (columns `d5_1..d5_4` of the household file) |

## Definitions every implementation must follow

Notation per household `h`: `z_h = (1, z1, z2)`, `alpha_i(z) = z' b[1:3, i]`,
`x_h = exp(lnx_h)`.

1. **Model functions** (Banks, Blundell and Lewbel 1997):
   `a(p) = alpha0 + sum_i alpha_i(z) p_i + 0.5 sum_ij gamma_ij p_i p_j`,
   `b(p) = exp(sum_i beta_i p_i)`, `lambda(p) = sum_i lambda_i p_i`
   (`= 0` for `aids`). Indirect utility
   `ln V(x, p) = 1 / ( b(p)/(ln x - a(p)) + lambda(p) )`.
   Marshallian share `w_i = alpha_i(z) + sum_j gamma_ij p_j + beta_i L +
   lambda_i L^2 / b(p)`, `L = ln x - a(p)`.
2. **Welfare** (sign: positive = loss; nominal expenditure fixed at `x_h`):
   `u0 = ln V(x_h, p0_h)`, `CV_h = e(p1_h, u0) - x_h`;
   `u1 = ln V(x_h, p1_h)`, `EV_h = x_h - e(p0_h, u1)`, where
   `e(p, u)` solves `ln V(e, p) = u`.
3. **First order**: `r_h = exp(p1_h - p0_h) - 1` (element-wise),
   `CV1_h = x_h * w0_h' r_h`, `w0_h` = Marshallian shares at `(p0_h, x_h)`.
4. **Second order** (Banks, Blundell and Lewbel 1996):
   `CV2_h = x_h * ( w0_h' r_h + 0.5 * sum_ij w0_hi Ec_hij r_hi r_hj )`,
   `Ec_h` = compensated (Hicksian) price-elasticity matrix of the model at
   `(p0_h, x_h, z_h)`, `Ec_ij = d ln h_i / d ln p_j`.
5. **Revenue** (tax scenarios only; empty for `price`/`price_hh`):
   - `advalorem`: `R_h = x_h * sum_i ( t1_i/(1+t1_i) w_i(p1_h) - t0_i/(1+t0_i) w_i(p0_h) )`;
   - `specific`: `R_h = x_h * sum_i ( tau1_i w_i(p1_h)/exp(p1_hi) - tau0_i w_i(p0_h)/exp(p0_hi) )`;
   with Marshallian shares at the household's own `x_h` and `z_h`.
   **Excess burden** `EB_h = CV_h - R_h`.
6. **Quantile groups** (k = 10) on `y_h = lnx_h` with weights `s_h`:
   `F(y) = sum_{j: y_j <= y} s_j / sum_j s_j`; cut point
   `c_g = min{ y_h : F(y_h) >= g/k - 1e-12 }` for `g = 1..k-1`; household
   group `g_h = 1 + #{ g in 1..k-1 : y_h > c_g }` (ties at a cut point stay
   in the lower group).
   With heavy ties a group can be empty (not the case in this fixture).
7. **Group statistics**, group `g` (indicator `d_h`; `g = 0` is "All",
   `d_h = 1` for every household), for each measure `y` in
   `cv, ev, cv1, cv2, revenue, excessburden`:
   - `nsample = sum d_h`; `popweight N_g = sum s_h d_h`;
     `weightshare = N_g / N_0`;
   - `total T_g = sum s_h d_h y_h`; `mean = T_g / N_g`;
   - `ratio = T_g / sum s_h d_h x_h` (ratio of totals to expenditure);
   - `meanratio = sum s_h d_h (y_h / x_h) / N_g`;
   - `lossshare = T_g / T_0`.
8. **Design variance** (`se_design`, only for measures `cv` and `ev`, for
   each of `total, mean, ratio, meanratio, lossshare`). Every statistic is
   `theta = Y/X` and is linearized as
   `z_h = s_h (y*_h - theta x*_h) / X`, with
   | stat | `y*_h` | `x*_h` | `X` |
   | --- | --- | --- | --- |
   | total | `d_h y_h` | 0 | 1 |
   | mean | `d_h y_h` | `d_h` | `N_g` |
   | ratio | `d_h y_h` | `d_h x_h` | `sum s d x` |
   | meanratio | `d_h y_h/x_h` | `d_h` | `N_g` |
   | lossshare | `d_h y_h` | `y_h` (all households) | `T_0` |

   Then, with PSU totals `z_sc = sum_{h in PSU c of stratum s} z_h`,
   `n_s` sampled PSUs in stratum `s`, `zbar_s` their mean, and
   `f_s = n_s / fpc_s`:
   `V = sum_s (1 - f_s) * n_s/(n_s - 1) * sum_c (z_sc - zbar_s)^2`,
   `se_design = sqrt(V)`. Strata `stratum`, PSU `psu`, fpc `fpc` (the
   main design). Domains by zeroing (`d_h`), never by subsetting.

## Reference output format (R1, `scenario_reference.py`)

Written next to the script, `%.17g` (or `repr`) formatting, empty field for
"not applicable":

- `scenario_reference_households.csv`: columns
  `model,scenario,hh_id,group,cv,ev,cv1,cv2,revenue,excessburden`
  (models `aids`, `quaids`; scenarios `S1..S5`; 20,000 rows).
- `scenario_reference_groups.csv`: columns
  `model,scenario,group,measure,stat,value,se_design`, groups `0..10`,
  measures as in 7, stats `nsample, popweight, weightshare` (measure
  `none`) and `total, mean, ratio, meanratio, lossshare`; `se_design`
  filled for measures `cv`, `ev` only.

Tolerances used by the GAUSS tests: `1e-8` relative on point values,
`1e-6` relative on `se_design` (design section 7.2).

## R2 (`generate_r_survey_reference.R`)

Design variance only, from household values the R script recomputes with
the closed form of 1-2 above. Output `r_survey_reference.csv`
(`model,scenario,design,group,measure,stat,value,se`), designs:
`main` (strata/psu/fpc), `lonely_certainty` and `lonely_adjust`
(`psu_lonely`, `options(survey.lonely.psu = ...)`), `nofpc` (main without
fpc), and `jkn` (replicate weights: delete-one-PSU jackknife within
strata, `rscales = (n_s-1)/n_s`, `mse = TRUE`, no fpc; built as described
in the script).
