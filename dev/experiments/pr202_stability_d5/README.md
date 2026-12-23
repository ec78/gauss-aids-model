# PR-202 stage D5: held-out evaluation (procedure)

Stage D5 of `dev/PR202_STABILITY_DIAGNOSTIC_DESIGN.md` (section 9), run
exactly as fixed by the frozen protocol `dev/PR202_STABILITY_D2_PROTOCOL.md`
(v1; freeze manifest `dev/experiments/pr202_stability_d2/FREEZE_MANIFEST.json`,
re-issued once in D4 for the `src/quaids.sdf` hash only, owner-approved).
Results: `RESULTS.md`. Pre-run manifest: `PRERUN_MANIFEST.json`. Final
manifest: `MANIFEST.json` (+ `MANIFEST.sha256`).

This file and every script below were written, and listed with their
SHA-256 in `PRERUN_MANIFEST.json`, **before** any held-out seed was run.
Nothing listed there changes afterwards (`make_manifest.py --verify-prerun`).

The independent review (protocol section 12) is not part of this
directory's authoring; a separate agent session writes
`INDEPENDENT_REVIEW.md` later.

## What is run

- **Diagnostic under test:** the shipped `src/quaidsstability.src`
  (`quaidsStabilityMultiStart()`, `quaidsStabilityDiagnostics()`) at
  origin/master `e9dea8f`, through `#include` of the source tree
  (`d5_includes.inc`, the D3 include list). No dev code is used by the
  diagnostic.
- **Labels** (protocol section 6) come from the harness, never the
  diagnostic: the frozen `d1_lib.src` `_d1Labels` (`bsErr` all rows incl. u;
  `pfErr` E0 projection-free, u row excluded), threshold 1.0.
- **Configuration** (section 7): `_quaidsSyntheticDGP(3000, seed, q, 1)`,
  `quaidsControlCreate()` with `linear = 1-q`, `maxiter = 100`,
  `err = 1e-4`, `homogenous = 1`, `relax = 1`, `b0 = 0`, unweighted.
- **Per seed** (one fresh `tgauss` process each, `run_d5.ps1` from
  `d5_seed.template.e`): the caller fit `quaidsFit()`, its labels, the
  cheap tier on it, the multi-start tier on the same data and `aCtl`, a
  caller-RNG check round each call (`rndseed` fixed, the next
  `rndn`/`rndu` draws compared with and without the call), and wall times.
  Output `out/<set>/m<q>_s<seed>.txt` (columns: `columns.txt`), numbers in
  `%.17g` (round-trip exact), never overwritten.

## Order (protocol sections 8.2-8.3)

1. Freeze verification: `python -I dev/experiments/pr202_stability_d2/make_freeze_manifest.py --verify`
   -> `MANIFEST OK` (`out/freeze_verify.txt`).
2. Pre-run manifest: `python -I make_manifest.py --prerun`, committed before step 4.
3. A1, held-out part (fits only, no diagnostic): `tgauss -b -x d5_a1_integrity.e > out\a1_console.txt`,
   then `python -I d5_a1_check.py out\a1_console.txt ..\convergence-anderson\anderson_sweep_output.txt`
   (`out/a1_check.txt`). Any difference stops D5.
4. Equivalence E on dev seeds 1-30, both models:
   `run_d5.ps1 -Mode dev -Model 0`, `-Model 1`, then `python -I d5_equiv_check.py`
   (`out/equiv_check.txt`). A failure stops D5 before any held-out diagnostic.
5. Seed guard: `run_d5.ps1` refuses any seed outside the requested set, and
   the job repeats the check before generating data; `d5_lib.py` repeats it
   on every output file name before parsing. Sets: dev 1-30, H1 31-200,
   H2 6001-6200, det {31, 115, 200, 6001, 6100, 6200}. The revision block
   6201-6400 is refused everywhere.
6. Execution, ascending seeds, AIDS then QUAIDS, H1 then H2:
   - H1 AIDS 31-50, then the single **interim look**
     `python -I d5_interim.py > out\interim.txt` (integrity and runtime only;
     no detection, false-alarm, population or status statistic);
   - H1 AIDS 51-200; H1 QUAIDS; H2 AIDS; H2 QUAIDS;
   - determinism reruns (G4): `run_d5.ps1 -Mode det` for both models (fresh
     processes, compared token-for-token with the H1/H2 outputs);
   - G6: `tgauss -b -x d5_g6.e` (Blanciforti86, AIDS and QUAIDS);
   - the analysis, once: `python -I d5_analyze.py` -> `out/analysis/`
     (`d5_summary.json`, `d5_tables.md`, the section 7.5 sweep artifact
     `sweep_200.csv` / `sweep_200_report.md`, seeds 1-200 = dev + H1).
7. G5: `git diff --exit-code 229e10b -- src/quaids.src src/quaidsutil.src`,
   the `quaidsControlCreate()` defaults, and `tests\run_source_tests.ps1`
   (full suite) on the D5 commit (`out/g5_*.txt`).
8. `python -I make_manifest.py --final` -> `MANIFEST.json`.

Stop rules (section 9) apply as written: an integrity failure (crash,
harness error, seed guard trip, determinism difference) means fix and rerun
**all** seeds of the affected set, keeping the failed outputs and a written
reason; after two, D5 stops. No rerun for any other reason; no constant,
label or gate changes after any held-out output exists.

## Harness checks done before the pre-run manifest

Only on development seeds and in a scratch directory that was deleted
afterwards (no output kept, no held-out seed): `d5_seed.template.e` on dev
QUAIDS seed 7 (reproduced D1's probe gap 0.0343534), the job-level seed
guard (H1 with seed 30 stops), `run_d5.ps1` on dev AIDS seeds 1-2 (exit-code
capture fixed after this), and `d5_g6.e` compiled and loaded the data with
its model loop disabled (no fit run). `test_d5_analyze.py` (13 tests,
synthetic files only) passes.

## Files

| file | role |
|---|---|
| `d5_includes.inc` | include list (= D3's): shipped `src/`, `tests/quaidsfixtures.src`, frozen label/writer procs |
| `d5_seed.template.e`, `run_d5.ps1` | per-seed job and runner (seed guard, timeouts, run logs `out/<set>/runlog_m<q>.csv`) |
| `d5_a1_integrity.e`, `d5_a1_check.py` | prerequisite 3 (A1 held-out) |
| `d5_equiv_check.py` | prerequisite 4 (E) |
| `d5_interim.py` | the interim look |
| `d5_g6.e` | G6 |
| `d5_lib.py`, `d5_analyze.py`, `test_d5_analyze.py` | analysis and its unit tests |
| `make_manifest.py` | pre-run and final manifests |
| `columns.txt` | output columns |
