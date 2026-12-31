# A3 results: descriptive comparison of `_quaidsSymMvpFit()` with shipped `quaidsFit()`

Exploratory stage (README section 1). **This file describes what happened
on the seeds run. It makes no evidence claim**: not that either estimator
is better, more accurate, more reliable or faster, and nothing about
designs, sample sizes or data not run. It changes no shipped behaviour,
tier or API. Design, cells, metrics and seeds: `README.md` (committed with
the harness at `7678fcb`, before the study run).

- Base `master` `9ab6b83` (0.7.0); harness commit `7678fcb`, results
  commit `e055677`; branch `ec78/a3-mvp-comparison`. After the independent
  review the branch was rebased onto `master` `314c85d`, so these two
  commits are now `6b7248b` and `c3dbf94` (same A3 content; the rebase
  touched nothing in this directory). The hashes in the logs and below are
  the ones recorded at run time.
- Run 2026-12-31 06:29-10:09 (local time), GAUSS 26.1.4 (`C:\gauss26\tgauss.exe`)
  with a private GAUSS home (`GAUSS26_CFG`, README section 7), Python 3.12.0.
  One tgauss process at a time.
- 20 cells, 1,950 replications (R = 100; D04 R = 50), seeds
  61,000,000 + 10,000·c + r. **No job failed, no replication was lost**
  (`out/runlog.csv`: every job EXIT0, no `FAILED_REP`).
- Full tables: `out/analysis/tables.md` (Tables 1-8, every cell);
  machine-readable: `out/analysis/summary.json`; raw rows: `out/c*.txt`
  (`REP` rows plus the full coefficient matrices of all six arms and the
  truth as `COEF` rows). Regenerate with
  `python -I a3_analyze.py --out out --pilot out_pilot`.

Arms (README section 2): **MS/MH** = MVP symmetric estimate / its
homogeneity-only H endpoint; **QS/QH** = shipped `quaidsFit()` defaults,
`bS` / `b`; **LS/LH** = shipped with only `maxiter = 1000`, `err = 1e-10`.
"Criterion" is always the exact `-ln det(Sigma)` recomputed by `_a3Crit`
at the estimate, with the price index built from that estimate.

## 1. Harness checks (all held)

| Check | Result |
| --- | --- |
| MVP and shipped first stage (`u`, intercept matrix) bitwise equal | 1950 / 1950 |
| MVP reported S / H criterion vs `_a3Crit` | max abs difference 1.4e-14 / 1.4e-14 |
| shipped `homogCrit` vs `_a3Crit` at shipped `b` | max 3.0e-08 |
| every arm satisfies adding-up and homogeneity (full -> raw -> full round trip) | max 1.6e-12 |
| gamma asymmetry, MS / QS | 0 / 2.8e-17 |
| determinism: the 40 pilot rows (r = 1, 2 of every cell, separate processes, earlier) vs the study rows, wall times excluded | 40 equal, 0 differ |

The `_a3Crit` cross-check (exact for the MVP to 1e-14, and to 3e-8 for the
shipped `homogCrit`) is what makes the criterion comparisons below
meaningful: both estimators are scored by one function that reproduces
each one's own number. The 3e-8 is not noise: shipped `homogCrit`
(`src/quaids.src`, homogeneity stage) is computed from the residual moments
of the last iteration, whose `lx` is built from the previous iterate `b0`,
not from the returned `b`; with the default `err = 1e-4` a gap of this
size is expected. The long-iteration arm's `homogCrit` was not recorded, so
the gap cannot be shown to shrink with `err = 1e-10` from these files.

## 2. Outcomes and convergence

Every fit returned a result. MVP S ok and H ok in 1950/1950; all 16 starts
eligible in every run (`nEligible` 16); `nearTie` (margin < 0.01) never
set; other eligible starts with exactly the selected criterion in 3 S runs
(the selection rule then takes the lower start index).
Shipped defaults reported `converged` in 1950/1950, after 2-5
iterations (median 2-4 per cell). The long-iteration arm converged to
`err <= 1e-10` in 1949/1950, median 4-6 iterations; the exception is D13
r = 51, which hit `maxiter = 1000` without reaching 1e-10 (its point is
4e-11 from the shipped default, its last relative change was 1.1e-10, and
its criterion equals the default's to 1e-13; Table 7 of `tables.md`). A few long runs needed more
iterations (max 135 on D10, 63 on D11, 18 on D23, 15 on D12). The MVP's
selected start needed 3-10 LM iterations. MVP selected starts are spread
over many recipes (H: start 5 in 574 runs, 14 in 372, 3 in 228, ...), so
the selection is not dominated by recipe 1 (Stone).

## 3. Homogeneity-only model (MH vs QH): two estimators

Condensed from Table 3 (max |difference| over all coefficients, median
[max] over replications; dCrit = crit(MH) - crit(QH)):

| Cell | max coef diff | dCrit | MH higher / tie / QH higher |
| --- | --- | --- | --- |
| D01 T = 3000 | 1.1e-05 [2.7e-05] | 1.3e-07 [3.2e-07] | 100 / 0 / 0 |
| D01 T = 1000 | 1.8e-05 [3.3e-05] | 3.7e-07 [9.2e-07] | 100 / 0 / 0 |
| D01 T = 250 | 3.7e-05 [7.3e-05] | 1.4e-06 [3.4e-06] | 100 / 0 / 0 |
| D06 T = 100 | 5.9e-05 [1.4e-04] | 3.6e-06 [1.8e-05] | 100 / 0 / 0 |
| D03 N = 3 | 3.8e-06 [1.1e-05] | 6.5e-09 [3.5e-08] | 28 / 72 / 0 |
| D04 N = 10 | 3.6e-06 [5.3e-06] | 1.8e-07 [2.8e-07] | 50 / 0 / 0 |
| D08 PRICE-LOW | 1.6e-05 [3.2e-05] | 2.8e-09 [1.1e-08] | 1 / 99 / 0 |
| D17 SHARE-BOUNDARY | 5.0e-07 [9.7e-07] | 3.4e-09 [1.3e-08] | 1 / 99 / 0 |
| D22 CLUSTER | 3.1e-05 [5.5e-05] | 5.6e-07 [1.4e-06] | 100 / 0 / 0 |
| other 11 cells | 9.7e-06 to 1.2e-05 (medians) | 3e-08 to 1.1e-06 (medians) | 98-100 MH higher |

Pooled: MH has the higher criterion in 1677 replications, ties (|d| <=
1e-8) in 273, and **QH is never higher by more than the 1e-8 tie band (0 of 1950;
smallest dCrit -1.4e-9)**. The two points are
"the same point" (max difference <= 1e-6) in 101 replications (all 100 of
D17, 1 of D03). Largest difference anywhere: 1.4e-04 (D06). Nothing
crossed Table 7's 1e-3 outlier line.

**This gap is not a stopping-tolerance effect.** The long-iteration shipped
fit is the same point as the default fit to within 1e-7 (per-cell median
of max |QS - LS| 2e-12 to 1.2e-08, max 7.3e-08) and leaves the gap to MH
unchanged (Table 4: MH-LH equals MH-QH to two digits in every cell).

**Cause: they are different estimators.** The MVP's H endpoint maximises
`-ln det(Sigma)` with the translog index built from the same coefficients
(Gaussian quasi-ML). The shipped iteration (`src/quaids.src`, iteration
loop) re-solves the share regressions with `lx` built from the previous
iterate; the regressors are the same in every equation, so OLS equals SUR
given the index, and its fixed point solves the OLS normal equations with
the index frozen at the estimate. It does not solve the first-order
conditions of the criterion, in which the index also moves with alpha and
gamma. Iterated FGLS coincides with ML only for systems linear in the
parameters, and here `lx` depends on them. Both estimators are consistent
under correct specification; this is the standard iterated-linear AIDS
fixed point, not a defect of `quaidsFit()`. The shipped covariance's
Jacobian is the derivative of exactly those frozen-index equations, so the
shipped inference is consistent with the estimator it computes. Under
misspecification (D18) the two may have different pseudo-true values.

As expected for an estimator that solves different equations, the shipped
fixed point is not a stationary point of this criterion. Table 6b gives
the gradient of the exact criterion (central difference, step 1e-5, over
the homogeneity-only free coordinates):

| | MVP H | shipped `b` | long `b` |
| --- | --- | --- | --- |
| median per cell (range of medians) | 1.1e-06 to 1.0e-04 | 9.8e-03 to 2.8e-01 | identical to shipped `b` |
| over all 1950 | max 1.5e-04 | min 1.6e-03 | min 1.6e-03 |

The two distributions do not overlap: every MVP H endpoint has a smaller
gradient than every shipped fixed point. The MVP H endpoint is a
near-stationary point of the criterion (as the LM stopping rule intends);
the shipped fixed point, even iterated to 1e-10, is not, as its own
estimating equations imply. The finite-difference step was not varied
(see section 7, limitations). The independent review checked that each
shipped gradient has the size a local quadratic model predicts from the
observed criterion and coefficient gaps (median ratio 2.0), so it is not
finite-difference noise.

The difference between the two estimators is small next to sampling error
(Table 5: MH and QH are at the same distance from the truth to four digits
in every cell). It grows as T falls (1.1e-5 at T = 3000 to 5.9e-5 at
T = 100, roughly like T^-1/2, as a difference between two consistent
estimators would; a description, not a test) and is largest on D22.
Possibly it is smallest where the index's dependence on the coefficients
matters least or the objective is flat: D17 (small shares, small gamma),
D03, and D08 (little price variation: coefficients differ by 1.6e-5 but
the criteria tie). That explanation was not tested.

## 4. Symmetric estimates (MS vs QS): two different estimators

Condensed from Table 2 (dCrit = crit(MS) - crit(QS)):

| Cell | max coef diff | of which gamma | dCrit | MS higher / tie |
| --- | --- | --- | --- | --- |
| D01 T = 3000 | 1.5e-03 [3.7e-03] | 1.5e-03 | 1.4e-03 [6.6e-03] | 100 / 0 |
| D01 T = 1000 | 2.4e-03 [5.7e-03] | 2.4e-03 | 3.5e-03 [2.1e-02] | 100 / 0 |
| D01 T = 250 | 5.6e-03 [1.2e-02] | 5.6e-03 | 1.5e-02 [7.2e-02] | 100 / 0 |
| D06 T = 100 | 8.9e-03 [2.4e-02] | 8.9e-03 | 3.5e-02 [1.9e-01] | 100 / 0 |
| D03 N = 3 | 1.2e-04 [5.2e-04] | 1.2e-04 | 3.1e-06 [5.8e-05] | 98 / 2 |
| D04 N = 10 | 6.4e-04 [1.4e-03] | 6.4e-04 | 3.2e-03 [9.6e-03] | 50 / 0 |
| D08 PRICE-LOW | 7.7e-03 [1.7e-02] | 7.7e-03 | 1.4e-03 [5.8e-03] | 100 / 0 |
| D09 PRICE-HIGH | 5.0e-04 [1.1e-03] | 5.0e-04 | 1.2e-03 [6.1e-03] | 100 / 0 |
| D10 / D11 / D12 / D23 (instrument strength) | 1.7e-03 to 2.2e-03 | 1.5e-03 to 1.7e-03 (beta and u differ by as much: 1.3e-03 to 1.7e-03) | 1.4e-03 to 1.9e-03 | 100 / 0 each |
| D13 EXOG-NULL | 1.9e-05 [6.2e-05] | 1.0e-05 | 5.6e-07 [4.4e-06] | 100 / 0 |
| D22 CLUSTER | 4.9e-03 [1.1e-02] | 4.9e-03 | 1.2e-02 [5.6e-02] | 100 / 0 |
| other cells (D15-D18, D21, D24) | 4.7e-04 to 3.5e-03 | gamma | 1.1e-03 to 1.8e-03 | 100 / 0 each |

Pooled: MS has the higher criterion in 1948 of 1950 replications, ties in
2 (both D03), QS is never higher. MS and QS are never the same point
(smallest max difference 1.7e-06, largest 2.4e-02). The differences are
mostly in the gamma block; on the instrument-strength cells (D10-D12,
D23) beta and the u row differ about as much as gamma.

**Not a tolerance effect either** (Table 4: max |QS - LS| median 2e-12 to
1.2e-08; MS-LS equals MS-QS).

**Likely cause: the symmetry step.** MS maximises the criterion subject to
symmetry. QS is shipped `quaidsFit()`'s minimum-distance projection of its
homogeneity estimate onto symmetry, weighted by the inverse of that fit's
covariance `v` and with the price index of the homogeneity estimate held
fixed (`src/quaids.src`, symmetry block). That `v` is the sandwich
`Ji'Sgma*Ji` of the homogeneity stage; in IV mode `Sgma` includes the
control-function (generated-regressor) term, so it is not the classical
covariance. It is not designed to maximise
the criterion, and Table 6b shows it does not: the symmetric-coordinate
gradient at QS has per-cell medians 3.2e-02 to 4.1 (min 6.0e-03 over all
1950), against 2.4e-05 to 2.4e-03 at MS (max 8.3e-03; the two overlap
slightly at the extremes). The median MS-QS difference is 31 to 930 times the
median MH-QH difference in every cell except D13 (1.9 times), so outside
D13 the symmetry step, not the H-stage algorithm difference of section 3,
accounts for almost all of it (the H-stage difference is itself an
estimator difference, section 3). It
grows as T falls (median 1.5e-3 at T = 3000, 8.9e-3 at T = 100: a factor
5.8 for a factor 30 in T, close to the square root), which is what two
different consistent estimators would show; this is a description, not a
test of their asymptotic relation. It is smallest on D13 (u row zero in the truth; why the
two symmetry methods nearly agree there was not investigated) and next on
D03 (N = 3, a single symmetry restriction).

The shipped `symcCrit` field is computed from the homogeneity fit's
moment matrices (price index of `b`, not of `bS`), so it differs from the
criterion recomputed at `bS` by up to 3.1e-03 (Table 8). This is how the
shipped code defines that field, noted so that nobody compares MS's `crit`
with QS's `symcCrit` directly.

## 5. Distance to the truth (context only, Table 5)

pfErr = max |estimate - truth| over every row except u (D18: the
catalogue's IV-mode pseudo-true value). MH and QH are equally far from the
truth to four digits in every cell. For the symmetric estimates the
medians are close, and **in 16 of 20 cells QS is the closer of the two
more often than MS** (pooled: QS closer in 1190 of 1950):
pfErr(MS) < pfErr(QS) in 760 of 1950 replications (24-48 of 100 on most
cells; 46 of 100 on D11; MS closer more often on D10 (55), D12 (58), D13
(55) and D23 (61); 15 of 50 on D04). Median pfErr, MS vs QS: e.g.
0.0033 vs 0.0029 (D01), 0.0212 vs 0.0189 (D06), 0.0182 vs 0.0153 (D08),
0.0052 vs 0.0057 (D23). This is one summary (a max-norm) of one
replication count per cell; it says nothing about bias, variance or
efficiency, and the higher criterion of MS is not the same thing as being
nearer the truth. It is reported because it is the opposite of what one
might assume from section 4 and a later protocol may want to look at it
properly (e.g. per-parameter RMSE and elasticities from the stored
`COEF` rows).

## 6. Runtime (context only, Table 6; not a speed claim)

Median wall seconds per replication: shipped default 0.001-0.008, shipped
long about the same, MVP 0.25 (T = 100) to 9 (D10) for N = 5 and 48 for
D04 (N = 10). The MVP runs two 16-start LM fits (H and S) with
finite-difference Jacobians; the shipped fit is a few closed-form
regressions. The ratio of medians is about 250x at T = 100, 500x on D03
(N = 3), 950-1,600x on the T = 3000, N = 5 cells and 6,000x on D04. Jobs ran one at a time on a shared
machine with other users' GAUSS jobs present.

## 7. Summary of disagreements and their likely causes

1. **Homogeneity-only model.** The MVP H endpoint and the shipped
   iterated fixed point differ by about 1e-5 in the coefficients (up to
   1.4e-4 at T = 100) and 1e-7 to 1e-6 in the criterion, always in the
   MVP's favour or tied. Not tolerance (the 1e-10 fixed point is
   unchanged). Cause: the shipped iterated fixed point is a different
   estimator (frozen-index normal equations), not the Gaussian quasi-ML;
   as expected, it is not a stationary point of `-ln det(Sigma)`
   (gradient 1.6e-3 to 0.66, against at most 1.5e-4 at the MVP endpoint).
   The difference is far below sampling error and is not evidence of a
   defect in `quaidsFit()`.
2. **Symmetric estimates.** MS and QS differ by about 1e-3 to 1e-2 in the
   coefficients, mostly gamma, and MS has the higher criterion in 1948 of
   1950 replications. Likely cause: different symmetry methods
   (in-objective maximisation vs a fixed-index minimum-distance
   projection), so a different estimator, not a convergence failure of
   either. Despite the lower criterion, QS was nearer the truth (pfErr) in
   more replications than MS in 16 of 20 cells.
3. **No failures** of either estimator on these seeds. One long-iteration
   shipped run (D13 r = 51) did not reach 1e-10 in 1000 iterations;
   shipped defaults converged everywhere in at most 5 iterations.

None of this is a claim: the seeds are exploratory, the designs are
synthetic and one-at-a-time departures from one baseline, and no
threshold was tested.

**Limitations** (review N5, N6):
- The finite-difference step of the gradient diagnostic was fixed at
  h = 1e-5 and not varied. At the extremes the MVP's largest H gradient
  (1.5e-4) is only about 10 times below the shipped smallest (1.55e-3).
  The review's quadratic-consistency check supports the separation, but
  if A5 or D-C1 cites it, an h in {1e-4, 1e-6} check on the pilot
  replications should come first.
- The first pilot (r = 1, 2 of the study seeds, before the gradient
  diagnostic existed) informed adding that diagnostic. Its output was
  discarded and not committed; apart from the diagnostic, the design did
  not change.
- The long-iteration arm's `homogCrit` was not recorded (section 1).

## 8. Frozen files and manifest verification

A3 changed no file outside `dev/experiments/a3_comparison/`.
`verify_manifests.py` ran every freeze/pre-run manifest verifier in `dev/`
before the study (`logs/manifest_verify_before.txt`, HEAD `9ab6b83` plus
the untracked A3 directory) and after it
(`logs/manifest_verify_after.txt`, HEAD `7678fcb` plus the uncommitted
study output). The OK/FAIL status of every verifier is identical before
and after, and `git diff 9ab6b83` plus `git status` outside this directory
show **0 changed or untracked paths** both times.

| Verifier | Before | After |
| --- | --- | --- |
| A1 `make_freeze_manifest.py --verify` | OK (24 files) | OK |
| A2 `make_manifest.py --verify-prerun` | OK (37 files) | OK |
| D-C2.3 `reissue_frozen_manifests.py verify` | OK | OK |
| D-C2.2 d2 `make_freeze_manifest.py --verify`, `dc2_reissue_manifest.py verify` | OK, OK (43 files) | OK, OK |
| PR-202 D2 `--verify`; D5 `--verify-prerun`, `reissue_manifest.py --verify` | OK; OK; OK | OK; OK; OK |
| TVP T2 `make_freeze_manifest.py --verify` | OK | OK |
| TVP B2, B3, B3 v2, B3 v3 freeze verifiers | OK | OK |
| symmetry `sym_reissue_manifest.py verify` (the current, re-issued manifest; 25 files) | OK | OK |
| convergence-anderson `make_freeze_manifest.py --verify` | FAIL | FAIL (same output) |
| D-C2.4 d4 `make_prerun_manifest.py --verify` | FAIL | FAIL (see below) |
| TVP T2 `--prerun-verify`; `results/make_final_manifest.py --verify` | FAIL; FAIL | FAIL; FAIL (same output) |
| TVP B3 v3.1 freeze verifier | FAIL | FAIL (same output) |
| symmetry `sym_analyze.py verify-manifest` (v1 working-copy form) | FAIL | FAIL (same output) |

The seven FAILs are on clean `master` `9ab6b83` and are not caused by A3:
they check superseded manifests or working-copy forms (convergence-anderson
predates later additions to `src/`; the symmetry v1 form fails on the CRLF
checkout and the re-issued manifest verifies, design section 14), or
stage-local states (T2 results/review files added after its pre-run
manifest; B3 v3.1 results directory content). Each FAIL's full output is
byte-identical before and after, except D-C2.4's pre-run verifier: it
lists every repository file changed since its recorded HEAD, and after the
A3 commit that list also contains the A3 files. None of them is covered by
any manifest.

After the review (rebased onto `314c85d`, documentation-only changes)
the verifiers were run again (`logs/manifest_verify_post_review.txt`).
Every verifier has the same status as above. The `git diff` against the
new base `314c85d` outside this directory shows 0 paths apart from the two
status documents this closure updates (`dev/ROADMAP.md`,
`PROJECT_STATUS.md`), which the script lists separately. The four
repository docs checks (`verify_package_manifest.ps1`,
`verify_public_api.ps1`, `verify_docs_consistency.ps1`,
`verify_docs_quality.ps1`) pass. `314c85d`'s own changes since `9ab6b83`
touch no `src/`, `tests/` or prototype file, so the run's inputs are
unchanged on the new base.

## 9. For the owner

- Nothing here needs a decision to keep the status quo; A3's gate is
  review plus owner approval (roadmap table A).
- If D-C1 goes ahead, two descriptive facts here bear on its scope
  questions (A5) without settling them: (a) the shipped iterated fixed
  point is a different estimator from the MVP's quasi-ML H endpoint
  (frozen-index normal equations), so it is, as expected, not a
  stationary point of `-ln det(Sigma)`; the difference is far below
  sampling error and is not evidence of a defect in `quaidsFit()`; (b) the MVP's symmetric estimate and the shipped
  symmetric estimate are different estimators, and on these designs the
  shipped one was nearer the truth (max-norm) in most cells. Any claim
  about either would need a frozen protocol with fresh seeds; these seeds
  (61,000,000 + 10,000·c + r) are exploratory and should not be reused for
  one.
- Output size: `out/` is about 16 MB of text, almost all the `COEF` rows
  (full coefficient matrices of all arms), kept uncompressed so later
  summaries need no rerun. The 215 generated job files (`out*/jobs/*.e`)
  were removed from the repository after the review; `regen_jobs.py`
  rebuilds them byte for byte from the template.
- Independent review and author responses: `REVIEW_A3.md`.
