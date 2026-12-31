# A3: descriptive comparison of the direct-LM symmetric MVP with shipped `quaidsFit()`

Roadmap stage **A3** (`dev/ROADMAP.md` workstream A), owner decision **D6**
(`dev/AIDS_DIRECT_LM_DESIGN.md` section 12: "a later, separate descriptive
study against shipped `quaidsFit()`"). Base: `master` `9ab6b83` (version
0.7.0). Branch `ec78/a3-mvp-comparison`.

## 1. Status: exploratory, claims nothing

This stage is **exploratory** in the sense of roadmap section 2.0. It has no
frozen protocol, no hypotheses, no pass/fail rule and no gate. It makes **no
evidence claim** of any kind: not that either estimator is better, more
accurate, more reliable or faster, and nothing beyond the seeds actually
run. It changes no shipped behaviour, no tier and no public API. The MVP
stays private (D2). Nothing here may be cited as evidence for D-C1; a claim
would need its own frozen protocol with fresh seeds.

This note was written, and committed together with the harness, **before**
the study run. The design was fixed after a 2-replication timing pilot
(section 6), whose seeds are the study's own `r = 1, 2`.

## 2. What is compared

All arms run on the same data in the same process. The configuration is
the MVP's scope: iterated AIDS (`aCtl.linear = 1`), homogeneity imposed
(`aCtl.homogenous = 1`), symmetry, unweighted, no user start (`aCtl.b0 = 0`),
IV control function for log expenditure (shipped default), the demographic
shifter `d` included (`intcpt` from the generator), `alpha0 = 0`.

| Arm | Estimator | Field |
| --- | --- | --- |
| MS | `_quaidsSymMvpFit()`: direct LM, symmetry in the objective (16 starts, design section 5 selection) | `mOut.bFull` |
| MH | the same call's homogeneity-only H endpoint (U3) | `mOut.hBFull` |
| QS | shipped `quaidsFit()`, `quaidsControlCreate` defaults (maxiter 50, err 1e-4, relax 1): symmetry by minimum distance on the converged homogeneity fit | `qOut.bS` |
| QH | the same shipped call's homogeneity-constrained fixed point | `qOut.b` |
| LS / LH | shipped `quaidsFit()` with only `maxiter = 1000`, `err = 1e-10` changed (a diagnostic arm, to separate stopping tolerance from the estimator) | `lOut.bS` / `lOut.b` |

All six are full `(ng+1) x n` matrices in the same row layout (intercept
rows, `n` gamma rows, beta, u). The MVP's `bFull` is documented as
relative-price form; with homogeneity imposed (gamma columns sum to zero)
it gives the same fitted values with absolute prices, which is how the
shipped `b`/`bS` are stated. `quaidsdirect_test.e` check 2c (an independent
absolute-price recomputation equals the MVP criterion to 1e-9) relies on
the same identity, and Table 8 of the results re-checks it on every
replication.

**Two pairs of different estimators.** Both comparisons set two
different estimators side by side; neither is a test of whether one
implementation reaches the other's answer.
- MH vs QH, the homogeneity-only model: the MVP's H endpoint maximises
  `-ln det(Sigma)` with the translog index built from the same
  coefficients (Gaussian quasi-ML; E2 evidence). The shipped iterated
  fixed point solves the share-equation OLS normal equations with the
  index evaluated at the estimate (frozen-index normal equations,
  `src/quaids.src` iteration loop). Iterated FGLS coincides with ML only
  for systems linear in the parameters, and here the regressor `lx`
  depends on them, so these are two different estimators, both consistent
  under correct specification. The shipped covariance's Jacobian is the
  derivative of those frozen-index equations, so shipped inference is
  consistent with the estimator it computes.
- MS vs QS, the symmetric model: the MVP maximises the criterion subject
  to symmetry; shipped `quaidsFit()` projects its homogeneity estimate
  onto symmetry by minimum distance, weighted by the inverse of that fit's
  covariance `v` (a sandwich `Ji'Sgma*Ji` that, in IV mode, includes the
  control-function generated-regressor term) and with the price index of
  the homogeneity estimate.

Differences in both pairs are therefore expected even when every fit
converges. They are described, not judged, and none is evidence of a
defect in either estimator.

## 3. Designs (E1 catalogue, `tests/quaidsdgp.src`) and sample sizes

Only designs with an AIDS truth (or, for D18, an AIDS fit to a QUAIDS truth
with the catalogue's pseudo-true target) are in the MVP's scope. Cell `c`:

| c | Design | T | N | Why |
| --- | --- | --- | --- | --- |
| 1 | D01 BASE-AIDS | 3000 | 5 | reference |
| 2 | D01, field 2 (T) = 1000 | 1000 | 5 | sample-size ladder |
| 3 | D01, T = 250 (as A2 design k = 3) | 250 | 5 | sample-size ladder |
| 4 | D06 SMALL-T100-AIDS | 100 | 5 | sample-size ladder |
| 5 | D03 N3-AIDS | 3000 | 3 | fewer goods |
| 6 | D04 N10-AIDS | 3000 | 10 | more goods (45 free gamma) |
| 7 | D08 PRICE-LOW | 3000 | 5 | weak price variation |
| 8 | D09 PRICE-HIGH | 3000 | 5 | strong price variation |
| 9 | D10 IV-MODERATE | 3000 | 5 | instrument strength |
| 10 | D11 IV-WEAK | 3000 | 5 | instrument strength |
| 11 | D12 IV-VERYWEAK | 3000 | 5 | stress (near unidentified) |
| 12 | D13 EXOG-NULL | 3000 | 5 | u row zero |
| 13 | D15 CURV-INTERIOR-AIDS | 3000 | 5 | larger gamma |
| 14 | D16 CURV-BOUNDARY-AIDS | 3000 | 5 | near the curvature boundary |
| 15 | D17 SHARE-BOUNDARY | 3000 | 5 | a small share |
| 16 | D18 MISSPEC-QUAIDS-STRONG, AIDS fit | 3000 | 5 | misspecification; truth = `_quaidsDGPPseudoTrue(18, 0)` |
| 17 | D21 HET-AIDS | 3000 | 5 | heteroskedastic errors |
| 18 | D22 CLUSTER-AIDS | 3000 | 5 | clustered errors and prices |
| 19 | D23 IV-L3 | 3000 | 5 | three instruments, total `mu2` = 30 |
| 20 | D24 CURV-VIOLATED-AIDS | 3000 | 5 | truth violates curvature |

Not included: QUAIDS-truth designs fitted as QUAIDS (D02, D05, D07, D20;
outside the MVP's scope, A4 territory), D14 (differs from D01 only in the
u row's size; D13 and D01 bracket it), D19 (its interesting fit omits `d`,
a different model). Clustering and heteroskedasticity matter for
covariances, not for these point estimates; D21/D22 are kept because they
change the data.

**Replications.** R = 100 per cell, except D04 (cell 6) R = 50 because a
replication takes about 43 s there (pilot). Total 1,950 replications. This
size is for description only; no power or precision target was set.

## 4. Metrics (all descriptive)

Per replication (`a3_job.template.e`, columns in `a3_analyze.py`
`REP_COLS`), reported per cell by `a3_analyze.py`:

- **Coefficient differences.** max |MS - QS| and max |MH - QH|, overall
  and by block (intercept rows, gamma, beta, u); the same against the
  long-iteration arms; max |QS - LS|.
- **Objective values.** The exact criterion `-ln det(Sigma)` (first n-1
  equations, price index from the same coefficients, `u` from the first
  stage) at every arm, by one function (`_a3Crit`, a copy of
  `sym_harness.src` `_symCritFromFull`). `dCrit` = MVP minus shipped.
  The shipped fit's own reported `homogCrit`/`symcCrit` and the MVP's
  reported `crit`/`hCrit` are kept to check the recomputation.
- **Convergence and iterations.** Shipped: `converged`, `iterations`,
  `finalErr` (default and long). MVP: `ok`, `status`, iterations of the
  selected start, `gnorm`, `selStart`, `nEligible`, `exactTies`,
  `marginOtherBasin`, `nearTie`, for both S and H.
- **Distance to the truth** (context): pfErr = max |b - truth| over every
  row except u (the A2/symmetry-study definition).
- **Runtime** (context only, no speed claim): `hsec` wall time of each call.
- **Stationarity** (a likely-cause diagnostic): inf-norm of the
  central-difference gradient (step 1e-5, unscaled) of the exact criterion
  at each estimate, over the free coordinates of its own model
  (homogeneity-only for MH/QH/LH, symmetric for MS/QS/LS; `_a3Grad`).
- **Harness checks**: the MVP and shipped first stages (`u`, intercepts)
  equal bitwise; reported vs recomputed criteria; gamma asymmetry.

Two bands are used **only to count rows** in the tables, not as gates:
`|dCrit| <= 1e-8` is a criterion tie; max |coefficient difference|
`<= 1e-6` is "the same point". They were fixed here before the study run.
**Amendment (after study cell 1, before any other cell was analysed):**
Table 7 originally listed every replication whose H endpoints differ by more
than 1e-6; cell 1 showed that this is every replication (a systematic gap
of about 1e-5), so Table 7 now lists only outliers: H difference > 1e-3
(`H_OUTLIER`), shipped higher by more than 1e-8, a missing MVP S or H
result, or a shipped fit not converged (default `qConv` or long-iteration
`lConv`). Only that table's row filter changed; no harness, data or other
table. There is no intermediate commit for this amendment; its timing is
as recorded by the author. The pooled counts of Tables 2-3 report every
replication regardless of this filter.

The full coefficient matrices of all six arms and the truth are written
too (`COEF` rows), so any other summary can be computed later from the raw
output without rerunning.

Not computed: elasticities (they are functions of the same coefficients;
A3 asks for point estimates), standard errors (A2's subject), anything
weighted, QUAIDS.

## 5. Seeds

Data seed of cell `c`, replication `r`: **61,000,000 + 10,000·c + r**
(`_a3Seed`, guarded in every job; `a3_analyze.py` re-checks every row).
Used: 61,010,001-61,010,100, ..., 61,200,001-61,200,100 (c = 1..20,
r <= 100). The block is A3's alone and is not a confirmatory block: A3 is
exploratory, so these seeds must not be reused for a later confirmatory
claim either.

**Overlap check (2026-12-31, on `9ab6b83`; rerun with `seed_scan.py`,
section 8).** Searched for any integer in
60,000,000-62,999,999 (plain or with thousands separators, not part of a
hexadecimal digest or decimal number) in every tracked file of the
checkout (CSV/JSON/TXT outputs included), and with `git grep` on all 122
local and remote branch refs (JSON and `.sha256` excluded there, because
their hex digests contain such digit runs; the working-tree scan covered
the JSON files with the hex-aware pattern): **no hits**. The ranges of the
frozen and confirmatory protocols, from their own inventories, are all
outside it:

| Protocol | Seeds |
| --- | --- |
| A1/A2 covariance (`a1_covariance/seeds.csv`, protocol 8.2) | 90,000,000-97,999,999 |
| PR-202 D1/D2/D5 | 1-30, 31-200, 6001-6400 |
| D-C2.2/D-C2.4 size/power (`DC2_ENDOGENEITY_SIZE_POWER_PROTOCOL.md` 7.2) | 31,010,001-33,801,000; 41,010,001-43,801,000; 51,010,001-53,801,000 |
| E2 confirmation (convergence-anderson) | 31-200 (held-out), 51001-54007 (start/benchmark) |
| Symmetry study | 602, 1001-1030, 2001-2170, 2201-2370, 3001-3050 |
| TVP T1/T2 speed | 7001-7999 (7901-7910 calibration), 1001-1110, 7 |
| TVP B1-B3.1 | 70,000,000-89,999,999 (rule space) |
| Fixed internal streams | 20261009 (MVP starts, unchanged), 20261223 (E1 `paramSeed`), others in the A1 inventory |

The MVP's own start stream (internal seed 20261009) and E1's `paramSeed`
(20261223, one truth per design) are fixed parts of the procedures, not
data seeds, and are used as is. As E1 notes, designs with the same N share
common random numbers for the same seed; cells here have different seeds,
so that does not arise.

## 6. Pilot (timing only)

`run_a3.ps1 -Pilot` ran r = 1, 2 of every cell into `out_pilot/`. Fit
time per replication (the three fits): about 3.4 s on the T = 3000, N = 5
cells, 0.3 s at T = 100, 0.9 s for N = 3 and 43 s for N = 10; with the
gradient diagnostic below a job takes about 4-5 s per replication (47 s for
N = 10). The pilot set R (section 3) and nothing else. Its rows are compared
with the study's r = 1, 2 rows as a determinism check (Table 8 of the
results).

The first pilot showed that the long-iteration shipped fixed point is not
the same point as the MVP's H endpoint. To describe that without a claim,
one diagnostic was added **before** the study run, and the pilot was rerun
with it (the version committed here): the finite-difference gradient of
the exact criterion at each estimate (`_a3Grad`, section 4). The first
pilot's output was discarded; apart from adding that diagnostic, the
design did not change.

## 7. How it runs (GAUSS isolation)

    powershell -ExecutionPolicy Bypass -File run_a3.ps1 -ProbeCfg
    powershell -ExecutionPolicy Bypass -File run_a3.ps1 -Pilot
    powershell -ExecutionPolicy Bypass -File run_study.ps1
        (detached; runs run_a3.ps1 in-process: the N = 5 cells at R = 100,
        then cell 6 at R = 50; powershell -File cannot pass -Cells 1,2,...
        as an array, so the study goes through this wrapper)
    python -I a3_analyze.py --out out --pilot out_pilot
    python -I verify_manifests.py before   (and: after)

- One `tgauss` process at a time, one job per (cell, block of 10
  replications). A job that dies mid-block has its unfinished replication
  recorded as `FAILED_REP` in `runlog.csv` (not retried: exploratory) and
  the block continues in a new process.
- **No shared package is read or written.** `run_a3.ps1` builds a private
  GAUSS home (`%TEMP%\a3_gauss_home`) and sets `GAUSS26_CFG` to it. Its
  `gauss.cfg` is `C:\gauss26\gauss.cfg` with `PACKAGEDIR` = an empty
  private `pkgs`, the package wildcard removed from `extra_lib_path`,
  `src_path` = this repository's `src\` then GAUSS's own `src`, and
  `err_path`/`log_file` inside the private home. The jobs use no `library`
  statement; every source file is `#include`d from the repository
  (`a3_includes.inc`). `-ProbeCfg` checks the override: `library optmt;`
  fails with G0290 under the private home and succeeds under the shared
  configuration (`logs/probe_cfg.txt`; the control was run once by hand).
- Only processes the runner started are ever stopped (watchdog, by PID).
- The job files the runner wrote (`out*/jobs/*.e`) are the template with
  four tokens filled in and are not committed; `python -I regen_jobs.py out`
  (and `out_pilot`) rebuilds them exactly. `run_a3.ps1` writes them anew
  on a rerun.

## 8. Files

| File | Role |
| --- | --- |
| `a3_includes.inc` | include list (repository `src/`, `tests/quaidsdgp.src`, the three MVP prototype files, `a3_lib.src`) |
| `a3_lib.src` | cell table, seed rule and guard, truth (D18 pseudo-true), `_a3Crit`, difference metrics, output |
| `a3_job.template.e` | one job: per replication, data, the three fits, metrics, `REP` and `COEF` rows |
| `run_a3.ps1` | private GAUSS home, runner, watchdog, resume, `runlog.csv` |
| `run_study.ps1` | the study run as executed (both `run_a3.ps1` calls, console logs, `logs/study_finished.txt`) |
| `a3_analyze.py` | tables (`out/analysis/tables.md`) and `summary.json` |
| `seed_scan.py` | the seed-overlap scan of section 5 (working tree, hex/decimal-aware, plus `git grep` over all refs) |
| `verify_manifests.py` | runs every freeze/pre-run manifest verifier in `dev/` plus a `git diff` against the base; `logs/manifest_verify_<label>.txt` |
| `out/`, `out_pilot/` | raw output (`c<cc>_r<first>_<last>.txt`), job logs (`jobs/*.log`, `*.log.err`), `runlog.csv`, analysis. The generated job files `jobs/*.e` are not committed (`.gitignore`). |
| `regen_jobs.py` | rebuilds `out*/jobs/*.e` from the template and the output file names, byte for byte as `run_a3.ps1` wrote them (checked against all 215 run copies before they were removed) |
| `REVIEW_A3.md` | the independent review and the author's responses |
| `RESULTS.md` | results, written after the run |

## 9. Frozen files

A3 edits no file outside this directory. In particular nothing covered by
a freeze or pre-run manifest is touched (`src/`, `tests/quaidsfixtures.src`,
`tests/quaidsdgp.src`, the `dev/prototypes/aids_direct_lm/` files, the A1/A2
and other experiment directories). `verify_manifests.py` is run before and
after the study; the result, and the `git diff` against `9ab6b83`
restricted to paths outside this directory, are in RESULTS.md.
