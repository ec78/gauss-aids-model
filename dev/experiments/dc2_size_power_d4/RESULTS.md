# D-C2.4 results: endogeneity-test size and power study (D-C2.2 protocol v1)

Results as run, published as is (protocol §8.3, §11.1). Generated tables:
`out/tables.md`, `out/summary.json`, `out/power_curves.png`. Run log:
`out/run_log.txt`. **The §8.3 pass also needs the independent review
(§12), which has not happened yet**; until then each model is a pass
*candidate* only, and the §2.2 claim below may not be used.

## Verdict (before the independent review)

| Model | G-SIZE (V1 and V2) | G-ID | G-DET | G-COMPAT | Unavailable | Status |
| --- | --- | --- | --- | --- | --- | --- |
| LA-AIDS | holds (6/6 gated cells, both variants) | holds | PASS | PASS | 0 | pass candidate |
| iterated AIDS | holds (6/6) | holds | PASS | PASS | 0 | pass candidate |
| QUAIDS | holds (6/6) | holds | PASS | PASS | 0 | pass candidate |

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

If the independent review has no unresolved blocking finding, §2.2 allows
for each of the three models exactly the template sentence with `<x>` = 0
and `<results file>` = this file. No other wording (in particular not
"size between 3% and 7%").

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

All three were fixed with a test and a new committed pre-run manifest,
following the README's mid-run procedure (`out/` committed as it was
first). None changed a GAUSS file, a cell file, a seed or a protocol
constant.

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
   that interval. V3 is not gated and no size cell has the token. Final
   manifest after this fix.

## Manifests and commits

- Freeze: `f0769df`, D-C2.2 v1 digest `0017b9c0...d89219` (`MANIFEST OK`).
- Pre-run manifest used by the study and det runs: `23375c3`.
- Final manifest (after the `+DEN` fix and this file): the last
  `PRERUN_MANIFEST.json` commit on the branch; `make_prerun_manifest.py
  --verify` prints `PRERUN MANIFEST OK`. Note for the review: a later
  commit of `INDEPENDENT_REVIEW.md` in this directory makes `--verify`
  report it as a non-`out/` change after the recorded HEAD; that is
  expected and is not a harness change.
- GAUSS 26.1.4 (Aug 17 2026, 5565) 64-bit; Python 3.12, scipy 1.18.0,
  pandas 3.0.3.
