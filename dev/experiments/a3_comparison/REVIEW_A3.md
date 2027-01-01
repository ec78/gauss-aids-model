# Independent review: A3 descriptive comparison (`ec78/a3-mvp-comparison`)

Reviewer: independent worker (did not author A3). Read-only review: GAUSS
was not run and no study file was edited. Reviewed at `e055677`, base
`9ab6b83`. Paths are relative to `dev/experiments/a3_comparison/` unless
they start with `src/` or `dev/`.

## Verdict: FIX FIRST (documentation only, no rerun needed)

There are no blocking findings. The harness is correct, the numbers
reproduce, the seeds are fresh, the design note was committed before the
run, and no file outside the A3 directory changed. Before merge, though,
the text should stop framing MH vs QH as "two algorithms for the same
estimator". The shipped iterated estimator is a different estimator: it
solves the OLS normal equations with the index evaluated at the estimate,
which is not Gaussian quasi-ML. The README/RESULTS also misdescribe the
covariance that weights the shipped symmetry step, and the accidentally
committed `__pycache__/` should be removed. All of these are text or
hygiene fixes.

## What I verified independently

- **Diff scope.** `git diff 9ab6b83..e055677 -- . ':!dev/experiments/a3_comparison'`
  is empty. No hash-covered file changed.
- **Commit order.** `7678fcb` (design note, harness, pilot) was committed
  at 2026-12-31 06:28:40 -0600. The first study job log
  (`out/jobs/c01_r001_010.log.err`) starts at 06:29:09. Between `7678fcb`
  and `e055677`, `a3_job.template.e`, `a3_lib.src` and `run_a3.ps1` are
  unchanged. Only the README (amendment, run commands, file table) and
  the Table 7 filter in `a3_analyze.py` changed, and `run_study.ps1` was
  added.
- **Job files match the template.** `out/jobs/c01_r001_010.e` equals the
  template with the tokens filled in.
- **The analysis reproduces.** Running `python -I a3_analyze.py --out out
  --pilot out_pilot` on a `git archive` copy gives `tables.md` and
  `summary.json` identical to the committed ones (only line endings
  differ).
- **Recounts from raw REP rows with my own script all match RESULTS:**
  - H: MH higher 1677, tie 273, QH higher 0. The minimum dCrit is
    -1.39e-9, inside the tie band.
  - S: MS higher 1948, tie 2, QS higher 0.
  - pfErr(MS) < pfErr(QS) in 760 replications, QS closer in 1190, no ties.
    The per-cell counts match section 5.
  - Gradients: max gMH 1.50e-4; gQH from 1.55e-3 to 0.662; min gLH
    1.55e-3; max gMS 8.3e-3; min gQS 6.0e-3.
  - Max |homogCrit - critQH| 2.96e-8; max dH 1.41e-4; max |QS - LS|
    7.3e-8. lConv 1949, qConv 1950.
- **The gradient check holds up.** For every replication with a non-tied
  H gap, I compared gQH with what a local quadratic model predicts from
  the observed criterion gap and coefficient gap (2*dCrit / max|dB|). The
  median ratio is 2.0 and the range is 0.3-10, so the gradient at the
  shipped point has the size the observed criterion gap implies; it is
  not finite-difference noise. Other checks:
  - Central differences with h = 1e-5 on an O(10) criterion have
    round-off of about 1e-10. Truncation error does not depend on the gap.
  - The gradient is taken in the right space: perturbations of the
    reduced raw are rebuilt through `_quaidsDirectFull`, so adding-up and
    homogeneity hold; off-diagonal gamma steps move both entries for the
    symmetric model.
  - It is evaluated at the right point: each arm's own estimate, with its
    own `u` and `intcptFull`, which are bitwise equal across arms.
- **The criterion is comparable.** One function (`_a3Crit`) scores every
  arm:
  - Sigma is e'e/T on the first n-1 equations with no df correction (a df
    correction would only add a constant).
  - The same sample, the same first-stage `u`, and `alpha0 = 0` are used
    everywhere.
  - The absolute-price index equals the shipped relative-price index plus
    ln p_n under homogeneity. `src/quaids.src:370-373` adds `prices[., n]`
    for this, and the 3e-8 agreement with `homogCrit` confirms it.
- **The seed overlap scan is credible.** I re-ran a cruder scan for
  60,000,000-62,999,999 over `9ab6b83` and all 129 local and remote refs.
  The only hits were false positives (digit runs inside floats, and
  adjacent CSV fields such as `1662,604,218`), consistent with the
  author's hex/decimal-aware scan finding nothing. `_a3Seed` guards the
  rule and `a3_analyze.py` re-checks every row.

## On finding (1): is "not a stationary point" justified?

Yes, if it is scoped as it is now: "of the exact `-ln det(Sigma)` with
the translog index built from the same coefficients". Three things
support it:

- the finite-difference evidence;
- the quadratic-consistency check above;
- the code itself. `src/quaids.src:361-392` re-solves
  `b = solpd(gw, gg)` with `lx` built from the previous iterate `b0`, and
  the regressors are identical across equations, so OLS = SUR given the
  index. The fixed point therefore satisfies E[x(b)' e(b)] = 0, the normal
  equations with the index frozen at b. It does not satisfy the full
  first-order conditions, in which the index also moves with alpha and
  gamma.

This is not a defect of the shipped estimator. It is a different, also
consistent estimator, the standard "iterated linear" AIDS fixed point.
Iterated FGLS equals Gaussian (quasi-)ML only for a system that is linear
in the parameters; here the regressor lx depends on the parameters.
Notably, the shipped covariance's Jacobian (`src/quaids.src:444-466`,
`J = eye(n-1).*.gg - _beta'.*.(g'y2)`) is the derivative of exactly those
frozen-index estimating equations. So the shipped inference is internally
consistent with the estimator it computes.

RESULTS section 3, lines 105-110, states the mechanism correctly. The
problem is the framing around it (finding S1 below). "Not at the MVP
criterion's optimum" would also be acceptable wording, but I would keep
"not a stationary point of this criterion" and add "as expected for this
estimator".

## Findings

### Blocking

None.

### Should-fix

**S1. MH vs QH is framed as one estimand reached by two algorithms; it is
two estimators.**

- Where: `README.md:47-51` ("two algorithms aimed at the same
  estimator"), `RESULTS.md:63` (heading "the same estimand, two
  algorithms"), `RESULTS.md:92-93` and `RESULTS.md:202-208` ("different
  points of the same objective"; "Likely cause: the shipped fixed point
  is not a stationary point"), and `RESULTS.md:266-268` (to the owner:
  "the shipped H fixed point is not the criterion maximiser").
- Problem: read together, these suggest the shipped iteration is trying
  to maximise `-ln det(Sigma)` and stops short, which reads like a
  shipped defect. The evidence shows something else: the shipped
  iteration solves different estimating equations, the frozen-index
  normal equations (`src/quaids.src:361-392`). Iterated FGLS coincides
  with ML only for systems linear in the parameters. Both estimators are
  consistent under correct specification. The gap shrinks roughly like
  T^-1/2 (5.9e-5 at T = 100 to 1.1e-5 at T = 3000), as a difference
  between two consistent estimators would; this is a description, not a
  test. Under misspecification (D18) the two may have different
  pseudo-true values.
- Fix:
  - Retitle RESULTS section 3 "two estimators of the homogeneity-only
    model".
  - Turn the text at lines 105-110 into the main statement rather than an
    aside, and keep the "not tested separately" hedge only for the
    magnitude pattern.
  - In section 7 item 1 and section 9(a), say: "the shipped iterated
    fixed point is a different estimator (frozen-index normal equations),
    not the Gaussian quasi-ML; as expected, it is not a stationary point
    of `-ln det(Sigma)`; the difference is far below sampling error and
    is not evidence of a defect in `quaidsFit()`".
  - Optionally note that the shipped covariance Jacobian matches that
    estimator (`src/quaids.src:444-466`).

**S2. The shipped symmetry step's weight is described as the "classical
covariance".**

- Where: `README.md:54` and `RESULTS.md:150-151`.
- Problem: the minimum-distance projection at `src/quaids.src:672-692`
  uses `v`, the inverse of the `v = Ji'Sgma*Ji` from line 488. That `v`
  is a sandwich, and in IV mode `Sgma` includes the control-function
  term `O.*.(D*zzi*D')` (`src/quaids.src:480-485`). It is not the
  classical covariance.
- Fix: say "weighted by the inverse of that fit's (generated-regressor-
  corrected, sandwich) covariance `v`".

**S3. The 3e-8 `homogCrit` mismatch is cited as "reproducing" the
shipped number, with no explanation.**

- Where: `RESULTS.md:36` and `RESULTS.md:41-44`.
- Problem: the gap is not unexplained noise. `homogCrit`
  (`src/quaids.src:498`) uses the residual moments from the last
  iteration, whose `lx` is built from `b0`, the previous iterate, not
  from the returned `b`. With the default err of 1e-4, a 3e-8 gap is
  expected.
- Fix: add one sentence giving this cause, and point to the 1e-10 arm if
  its `homogCrit` was recorded (it is not recorded now; fine to say so).

**S4. `__pycache__/` is committed.**

- Where: `__pycache__/a3_analyze.cpython-312.pyc`, added in `e055677`.
- Problem: a 31 KB build artifact, specific to one interpreter.
- Fix: `git rm -r --cached __pycache__`, and add `__pycache__/` to the
  repository `.gitignore` (or a local one).

**S5. The roadmap section 2.0 gate requires the review and the author's
responses to be committed next to the results.**

- Where: `dev/ROADMAP.md`, section 2.0, item 2.
- Fix: commit this review, for example as `REVIEW.md` in the A3
  directory, together with a short author-response section before merge.

### Nit

**N1. "QH is never higher" should be "QH is never higher by more than
1e-8".**

- Where: `RESULTS.md:82`.
- Problem: the minimum dCrit is -1.39e-9, a tie under the stated band.
  The current wording is correct only under the band's definition.
- Fix: "QH is never higher by more than the 1e-8 tie band (0 of 1950)".

**N2. The section 3 explanation for small gaps reads as fact; it is a
conjecture.**

- Where: `RESULTS.md:115-117`.
- Problem: the explanation (D17, D03 and D08 gaps are small "where the
  index's dependence on the coefficients matters least or the objective
  is flat") was not tested.
- Fix: prefix it with "Possibly".

**N3. The `H_OUTLIER` comment points to the wrong file.**

- Where: `a3_analyze.py:43`.
- Problem: the comment says "see RESULTS.md", but the amendment is
  documented in `README.md:128-134`.
- Fix: change it to "see README.md section 4".

**N4. The Table 7 amendment is disclosed and harmless, but its timing
cannot be verified, and the summary is incomplete.**

- Where: `README.md:128-134`.
- Problem: "after cell 1, before any other cell was analysed" is not
  backed by an intermediate commit. The filter change touches only the
  Table 7 listing, and it widened the filter in three ways (it now also
  lists rows where the long run did not converge, the MVP S result is
  missing, or the shipped criterion is higher). It cannot hide anything
  that the pooled counts in Tables 2-3 do not already report. The README
  summary of the change omits the long-run condition.
- Fix: add "(no intermediate commit; timing as recorded by the author)".
  Mention `lConv` in the amendment's list of conditions.

**N5. The finite-difference step size is not varied.**

- Where: `a3_job.template.e:122-127`.
- Problem: h = 1e-5 is fixed. The MVP floor (up to 1.5e-4) sits only
  about 10x below the shipped minimum (1.55e-3) at the extremes. The
  quadratic-consistency check above makes the separation credible, but a
  step-size sweep was not run.
- Fix: no rerun is needed for merge. If A5 or D-C1 cites this, add an
  h in {1e-4, 1e-6} check on the pilot replications. Or say in RESULTS
  that the step was not varied.

**N6. The first pilot (without the gradient diagnostic) is not
committed.**

- Where: `README.md:190-194`.
- Problem: that pilot ran on study seeds r = 1, 2 and informed the
  addition of the diagnostic. This is disclosed, and acceptable for an
  exploratory stage.
- Fix: optional. State that its output was discarded and that the design
  otherwise did not change.

**N7. The seed-overlap scan cannot be rerun.**

- Where: `README.md:153-161`.
- Problem: the exact regex and command used for the scan are not
  committed.
- Fix: add the command, or a small script, so a reader can rerun the scan.

**N8. A heading overstates the pfErr result.**

- Where: the heading at `RESULTS.md:177-178`, and line 214.
- Problem: the pooled count (QS closer in 1190/1950) and "most cells"
  are correct; in 16 of 20 cells QS is closer more often. But in D10,
  D12, D13 and D23 MS is closer more often.
- Fix: none is strictly needed beyond keeping "most cells" (already
  there). Do not shorten it to "QS is nearer the truth".

## Reproducibility and output size

- **Rerunnable.** The README commands are complete for this machine:
  `C:\gauss26`, `%TEMP%` private home, about 3.7 h serial. The private
  GAUSS home means no shared package is read or written. The determinism
  check (40 pilot rows equal to the study rows) supports a bitwise
  rerun. The analysis step needs no GAUSS, and I confirmed it
  reproduces.
- **Size.** `out/` is about 18 MB:
  - about 16 MB in `out/c*.txt`, mostly `COEF` rows (about 66 KB per
    10-replication file);
  - about 2.2 MB in `out/jobs/` (585 files: 195 generated `.e` copies of
    the template plus `.log.err` banners).
- **Recommendation** (not changed here). This is a public repository and
  history is permanent.
  1. Drop `out/jobs/*.e` and `out_pilot/jobs/*.e`. They are regenerable
     from the template with the tokens in the file name. Keep the
     `.log.err` banners or one example.
  2. Either gzip the `COEF` rows into one `out/coef.csv.gz` (likely
     about 5 MB), or keep `out/c*.txt` as is if the owner values plain
     text diffs. The `REP` rows and `analysis/` should stay uncompressed.

  Neither change affects any result.

---

## Author responses

By the A3 author, after the review, on branch `ec78/a3-mvp-comparison`
rebased onto `master` `314c85d` (the reviewed commits `7678fcb` and
`e055677` are now `6b7248b` and `c3dbf94`, with identical content in this
directory). The review text above is unchanged. All responses are
documentation or repository hygiene. GAUSS was not run and no result
changed: `a3_analyze.py` regenerates `out/analysis/tables.md` and
`summary.json` identical to the committed files except for line endings.

| Finding | Response |
| --- | --- |
| **S1** | Accepted and fixed. README section 2 now introduces both comparisons as two pairs of different estimators. MH is Gaussian quasi-ML. QH solves the frozen-index OLS normal equations, and iterated FGLS equals ML only for systems linear in the parameters. Both are consistent; the shipped covariance Jacobian matches the shipped estimator. RESULTS section 3 is retitled "Homogeneity-only model (MH vs QH): two estimators". The mechanism (former lines 105-110) is now the main statement, with "not a stationary point" given "as expected for this estimator" and the review's quadratic-consistency check cited. The T^-1/2 pattern and the D18 pseudo-true caveat are added as descriptions. Section 7 item 1 and section 9(a) use the wording proposed in the review, including "not evidence of a defect in `quaidsFit()`". |
| **S2** | Fixed in README section 2 and RESULTS section 4. The weight is the inverse of the homogeneity fit's covariance `v`, the sandwich `Ji'Sgma*Ji`, which in IV mode includes the control-function generated-regressor term. It is not the classical covariance. |
| **S3** | Fixed in RESULTS section 1. `homogCrit` uses the residual moments of the last iteration, whose `lx` comes from the previous iterate `b0`, so a 3e-8 gap is expected at `err = 1e-4`. The long-iteration arm's `homogCrit` was not recorded, which is stated there and in the section 7 limitations. |
| **S4** | Fixed. `__pycache__/a3_analyze.cpython-312.pyc` is removed from the index. A local `.gitignore` in this directory ignores `__pycache__/` and `*.pyc`; the review allowed a local file, and it keeps the change inside the A3 directory. |
| **S5** | Done. This file is committed next to the results, and RESULTS section 9 and README section 8 point to it. |
| **N1** | Fixed: "QH is never higher by more than the 1e-8 tie band (0 of 1950; smallest dCrit -1.4e-9)". |
| **N2** | Fixed: the small-gap explanation now starts "Possibly" and ends "That explanation was not tested". |
| **N3** | Fixed: the `H_OUTLIER` comment in `a3_analyze.py` now points to README section 4. The comment change does not affect the output. |
| **N4** | Fixed in the README section 4 amendment. It now lists every condition of the Table 7 filter, including `lConv` (long-iteration convergence) and a missing MVP S or H result. It also says "no intermediate commit; its timing is as recorded by the author", and that the pooled counts of Tables 2-3 do not depend on the filter. |
| **N5** | Stated as a limitation (RESULTS section 7, and section 3 refers to it): h = 1e-5 was not varied. If A5 or D-C1 cites the separation, an h in {1e-4, 1e-6} check on the pilot replications comes first. |
| **N6** | Stated (README section 6 and RESULTS section 7 limitations): the first pilot's output was discarded and not committed; apart from adding the gradient diagnostic, the design did not change. |
| **N7** | Done. `seed_scan.py` commits the scan: the hex/decimal-aware working-tree pattern over every tracked file, plus `git grep` over every local and remote ref. Rerun on the rebased branch: 10,465 files, 0 hits; 128 refs, 0 hits. README section 5 points to it. |
| **N8** | Fixed: RESULTS section 5 says "in 16 of 20 cells QS is the closer of the two more often than MS (pooled: QS closer in 1190 of 1950)" and names the four cells where MS is closer more often (D10, D12, D13, D23). Section 7 item 2 says "in 16 of 20 cells". |
| **Output size** | Recommendation 1 done: the 215 generated job files (`out/jobs/*.e`, `out_pilot/jobs/*.e`) are removed and ignored. `regen_jobs.py` rebuilds them; before removal it was checked byte for byte against all 215 run copies, with 0 differences. The `.log.err` banners and job logs stay. Recommendation 2 not taken, by the coordinator's instruction: the `COEF` rows stay as plain text in `out/c*.txt` and are not gzipped. |

**Manifest verification after these changes** is
`logs/manifest_verify_post_review.txt`. The script now diffs against the
merge base with `origin/master` (`314c85d`) and lists the two status
documents this closure updates (`dev/ROADMAP.md`, `PROJECT_STATUS.md`)
separately. Neither is covered by any manifest.
