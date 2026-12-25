# D-C2.4 results: endogeneity-test size and power study (D-C2.2 protocol v1)

Results as run, published as is (protocol §8.3, §11.1). Generated tables:
`out/tables.md`, `out/summary.json`, `out/power_curves.png`. Run log:
`out/run_log.txt`. The §12 independent results review has been done and
found **no blocking finding** (`INDEPENDENT_REVIEW.md` in this directory,
verdict MERGE); with it, the §8.3 pass holds for all three models.

## Verdict (§8.3, after the §12 review)

| Model | G-SIZE (V1 and V2) | G-ID | G-DET | G-COMPAT | Unavailable | Status |
| --- | --- | --- | --- | --- | --- | --- |
| LA-AIDS | holds (6/6 gated cells, both variants) | holds | PASS | PASS | 0 | **pass** (review: `INDEPENDENT_REVIEW.md`) |
| iterated AIDS | holds (6/6) | holds | PASS | PASS | 0 | **pass** (review: `INDEPENDENT_REVIEW.md`) |
| QUAIDS | holds (6/6) | holds | PASS | PASS | 0 | **pass** (review: `INDEPENDENT_REVIEW.md`) |

- No failing (variant, gated cell) pair. All 36 gated (cell, variant)
  pairs pass the §8.1 overlap rule; 26 are "clean" (CP interval inside
  [3%, 7%]). The 10 that pass but are not clean (CP upper end above 7%):
  cells 101 (LA-AIDS, T 250, S: 6.55% [5.51, 7.72]), 113 (iterated AIDS,
  T 250, S: 6.15% [5.14, 7.29]), 114 (iterated AIDS, T 250, M: 5.95%
  [4.95, 7.08]), 125 (QUAIDS, T 250, S: 6.80% [5.74, 7.99]) and 129
  (QUAIDS, T 1000, S: 6.30% [5.27, 7.46]), each for V1 and V2. As §2.2
  says, the overlap rule does not establish a size within [3%, 7%]; these
  cells are compatible with a size somewhat above 7%.
- 258,000 replications; V1, V2 and V3 were available in every one (0
  unavailable; `<x>` = 0 in the §2.2 template).
- V1 and V2 have identical rejection counts at 1%, 5% and 10% in all 39
  size cells;
  for LA-AIDS they agree within the G-ID 1e-8 tolerance by construction,
  for iterated AIDS and QUAIDS the statistic difference is small (for
  example max |V1 - V2| 1.6e-07 in cell 113, 1.2e-05 in cell 115; full
  table in `out/tables.md`).

With the §12 review recorded with no blocking finding, §2.2 allows for
each of the three models only its template sentence, in exactly this
wording, with `<model>` = LA-AIDS, iterated AIDS or QUAIDS (one sentence
per model), `<x>` = 0 and `<results file>` =
`dev/experiments/dc2_size_power_d4/RESULTS.md`:

> Under the D-C2.2 protocol (catalogue DGP with N = 5 goods, one excluded
> instrument, homoskedastic i.i.d. errors, no weights or clusters,
> homogeneity and symmetry imposed, default `err`, `maxiter = 100` for the
> iterated models, T = 250, 1000 and 3000, first-stage concentration
> parameter at least 100; for LA-AIDS: LA-AIDS fitted to AIDS-generated
> data), the classical expenditure-endogeneity test for `<model>`, both as
> `quaidsExogeneityTest()` on an IV fit (the same number
> `quaidsWorkflowFit()` reports in IV mode) and as the exogenous-mode
> `endogTestStat`, had an empirical rejection rate at the nominal 5% level
> whose 95% Clopper-Pearson interval overlaps [3%, 7%] in every cell,
> conditional on the test being available; the test was unavailable in at
> most `<x>`% of replications per cell. Power under the stated
> alternatives is reported in `<results file>` and is descriptive.

No other wording (in particular not "size between 3% and 7%" or "empirical
size within [3%, 7%]").

## Reported, not gated

- **T = 100 (cells 141-143, strong instruments):** V1/V2 over-reject:
  LA-AIDS 8.90% [7.69, 10.23] (fail label), iterated AIDS 8.00% [6.85,
  9.28] (pass label, not clean), QUAIDS 8.95% [7.73, 10.29] (fail label).
  Not gated (§8.2); outside the §2.2 envelope.
- **Weak (W) and very weak (V) instruments** (descriptive, §4.2): every
  W/V size cell at T = 250, 1000, 3000 has the pass label for V1/V2 (rates
  3.60%-6.15%); this is not a claim of size control under weak
  instruments.
- **V3** (H0 covariance, §3.3): rates equal to or above V1 in every size
  cell; at T = 250 with M/W/V instruments V3 rejects more (for example
  cell 114 7.15% vs 5.95%), the paired tables are in `out/tables.md`. T =
  100 V3 cells all fail labels.
- **Power** (descriptive, `out/tables.md`, `out/power_curves.png`): power
  rises with `rhoMult` and T; at `rhoMult` 0.2 it is at least 0.84 in every
  (model, T, instrument level) and 1.000 at T >= 1000; at `rhoMult` 0.025
  it ranges 0.045-0.632. V1 vs V3 power is reported as a paired
  comparison; per §8.2 no V1-V3 power difference is interpreted where
  either size cell is outside the band (only T = 100, which has no power
  cells).
- **First stage:** mean classical partial F tracks 1 + mu2 at every level
  (S 2197 vs 2251 at T 250; M 98.6-100.9 vs 101; W 10.7-11.0 vs 11; V
  2.9-3.0 vs 3).
- **Runtime:** 2665 s (44.4 min) of logged cell time for the 219 study
  cells (projection after cell 101: 2255 s; cap 6 h, never approached);
  1728 s of fit time; no replication over 60 s. Study wall clock
  01:57:37-02:42:44 (2026-12-25, machine local time), G-DET 02:43:00.

## How the run went (§9)

- Pre-run (§11.3), on the run commit `23375c3`: pre-run manifest
  committed on its own and verified; freeze manifest `MANIFEST OK (42
  files)`; G-COMPAT (additions only under this directory against
  `f0769df`); smoke rerun of 13 cells on seeds 1-5 identical to the
  committed `out_smoke/` in all 2340 non-timing values; `-GuardCheck`
  passed; `out_smoke` refused; `dc2_prereq.e` 39/39; `test_run_dc2.ps1`
  73/73; `test_dc2_analyze.py` 33 OK. `run_source_tests.ps1` (no skips)
  PASS on `3835d8c` before the run (identical tree outside this
  directory) and again on `23375c3` after the study (42 test files, 0
  failed), recorded as `SOURCE-TESTS PASS` lines.
- Study: all 219 cells in order, R = 2000 (size) and 1000 (power, no R
  reduction), one interim look after cell 101 (counts, runtime and
  integrity only; `out/interim.txt`), 0 integrity failures, 0
  interruptions, no decisions logged. G-DET PASS on cells 101, 136, 143,
  201, 380 (r = 1 and R). Final analysis run once on the closed run.

## Defects found and fixed during the run phase (published as is)

Each was fixed with a test. Defect 1 was fixed before the first pre-run
manifest (`3835d8c`) was written, so that manifest already covers it;
defects 2 and 3 each got a new committed pre-run manifest (`23375c3`,
`485ff83`), following the README's mid-run procedure (`out/` committed as
it was first). None changed a GAUSS file, a cell file, a seed or a
protocol constant.

1. **Round-3 review nit N3-1** (before the run): the runner now checks the
   `DIAGNOSIS c=N` line that `-AfterIntegrityFix` needs (`eaea091`). Not
   exercised in the run.
2. **G-COMPAT pathspec** (run start, before any cell): the runner's and
   `dc2_analyze.py`'s `git diff ... -- . ':(exclude)dev/...'` ran from this
   directory, so they compared this directory only and G-COMPAT always
   failed; the first study start (on `3835d8c`) was refused by it. Fixed
   with top-relative pathspecs (`fb375c0`), new manifest `23375c3`; the
   pre-run checks were redone on it. The protocol's §8.2 command, run from
   the repository root, is what the fixed code does.
3. **`+DEN` in `pV3`** (final analysis): GAUSS `sprintf("%.17g")` writes a
   positive denormal (0 < p < 2.2251e-308) as `+DEN`. 1604 V3 p-values in
   the 12 `rhoMult` = 1.0 power cells at T = 250/1000 (c205, 230, 235,
   240, 265, 290, 295, 300, 325, 350, 355, 360; `statV3` >= 1430 there)
   carry it; the first `--mode final` stopped on it. The cell files are
   kept as run; the analysis reads the token as 5e-324 (`ee39f6c`, test
   added), which gives the same decision at every level for any value in
   that interval. V3 is not gated and no size cell has the token. New
   manifest `485ff83` after this fix; final manifest after RESULTS.md.

**How each defect was classified (§9.2, §9.3) and why no cell was
rerun** (review nit N2):
- Defect 1 was a review nit fixed before any pre-run manifest; not a
  failure of any kind.
- Defect 2 was a **failed prerequisite** (§9.3 first bullet, §11.3
  step 0): the runner's own G-COMPAT guard refused the first study start
  before any GAUSS job or study seed, so it is not an integrity failure
  during the run and does not count toward the two-failure stop. No cell
  existed, so none could be rerun.
- Defect 3 was found after the run had closed (G-DET PASS), in the
  analysis script's parsing, not in the harness output. It is logged as
  `ANALYSIS-DEFECT`, not counted as an integrity failure, so
  `summary.json` says "integrity failures logged: 0". A strict reading of
  §9.2 ("a harness error") could count it as one; it would then be the
  only integrity failure, below the two-failure stop, so nothing changes.
  No cell rerun was needed because the cell data are correct: `+DEN` is
  GAUSS's text for a value in (0, 2.2251e-308), and the review's own GAUSS
  rerun of c235 r = 1-5 printed the same `+DEN` rows bit for bit.

**What was opened during the diagnoses (§9.3; review nit N3)**, as far as
the record (run log and session transcript) shows:
- Defect 2: `out/prerun_checks/study_pass1.err` (the runner's refusal
  text) and the runner and analysis source. No cell file existed.
- Defect 3, after the run had closed and before any rate was tabulated:
  (a) a scan of every column except the `reason*` columns of every
  `out/cells/*.csv` and `out/determinism/*.csv` for non-numeric tokens
  other than `NA`, which printed only (column, token, count, cell names):
  `pV3`, `+DEN`, 1604 rows, 12 cells; (b) in the `+DEN` rows, `statV3`
  (its minimum, 1430.03) and the first characters of a few `pV1` values;
  (c) across all cells, the `pV3` values that were finite and below
  1e-250 (printed, to see whether denormals also appeared as numbers);
  (d) the header row and the GAUSS probe `out/prerun_checks/denprobe.e`.
  No rejection indicator, rate or p-value summary was tabulated before
  the fix; the only tabulation was the single `--mode final` after it.

## Manifests and commits

- Freeze: `f0769df`, D-C2.2 v1 digest `0017b9c0...d89219` (`MANIFEST OK`).
- Pre-run manifests: `3835d8c` (first; its study start was refused by
  defect 2), `23375c3` (used by the study and det runs), `485ff83` (after
  the `+DEN` fix, used by the final analysis).
- Final manifest: the last `PRERUN_MANIFEST.json` commit on the branch,
  written after RESULTS.md, `INDEPENDENT_REVIEW.md` and the README update
  (the manifest only allows later changes to itself and `out/`, so it is
  refreshed after any other commit here); `make_prerun_manifest.py
  --verify` prints `PRERUN MANIFEST OK`. The harness file hashes are
  unchanged since `485ff83`.
- **Where these verify (review B3):** the freeze manifest, the pre-run
  manifest and G-COMPAT are verified at the run and review-commit heads
  on the run branch `dc2-size-power-d4` (run commit `23375c3`, results
  head `33320c2`, and the final head after the review commit), not on
  `master` after a merge. On `master`, the freeze manifest is the
  additions-only re-issue and other files have changed since `f0769df`,
  so `--verify` and `dc2_analyze.py`'s "G-COMPAT (git diff, now)" would
  report a failure there; that is expected. The PR is to be merged with a
  merge commit (not squash) so these commits stay reachable from
  `master`, and the CHANGELOG entry goes in a follow-up commit on
  `master` after the merge.
- GAUSS 26.1.4 (Aug 17 2026, 5565) 64-bit; Python 3.12, scipy 1.18.0,
  pandas 3.0.3.
