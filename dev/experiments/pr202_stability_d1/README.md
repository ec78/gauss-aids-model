# PR-202 stage D1: private calibration study (dev seeds 1-30)

**Experiment only.** Nothing here is shipped, in `package.json`, or public
API. `src/` and `quaidsFit()` are untouched. Design:
`dev/PR202_STABILITY_DIAGNOSTIC_DESIGN.md` (D0, owner-approved for D1 on
2026-12-18). Results: `RESULTS.md`. Manifest: `MANIFEST.json`.

This file is the D1 study protocol. It was written and committed to the
working tree **before** the main study run (`d1_run_m0.e`/`d1_run_m1.e`)
produced any output. Only the A1 integrity check had run at that point.

## Seed discipline

- Development seeds **1-30 only**, both models. Held-out seeds 31-200
  and the reserved seeds 3001-3050 are not run, read or scored by
  anything in this directory.
- A1 (design §7.1) is therefore run on the 60 dev-seed fits only. The
  design's full 400-fit A1 includes 340 held-out fits; per the owner's D1
  instruction not to touch held-out seeds, that part is deferred to the
  start of D5, before any held-out diagnostic output is produced.

## Fixed settings

`_quaidsSyntheticDGP(3000, seed, q, 1)`; caller `aCtl`: `linear = 1-q`,
`maxiter = 100`, `err = 1e-4`, `homogenous = 1`, `relax = 1`, `b0 = 0`.

## Labels (owner Q3)

- **Primary:** the sweep bucket, `max|bS - truth| > 1.0` over all rows
  including u (`bsErr`).
- **Secondary, every seed:** E0 projection-free structural error excluding
  the u row (`pfErr`, `_quaidsDirectFull` recovery of `homogB`).
- Seeds where `bsErr > 1` and `pfErr > 1` disagree are listed separately.

## Common criterion

`critExact = -ln det(Sigma[1:n1,1:n1])` from the frozen
`direct_objective.src` evaluator (`_directObjCoreHomotopy`, homotopy 1),
with the Stone fit's `intcptFull` and first-stage `u`, evaluated at each
candidate's reduced raw `homogB` (or probe endpoint). `critUser` is that
value at the caller's `homogB`. `critGap = critCandidate - critUser`.

## Candidate generators (owner Q1: measure both)

1. **Fixed-point restarts.** 17 arms, all `quaidsFit()` with the caller's
   `aCtl` except as noted:
   - arm 1: the caller's fit;
   - arm 2: Stone start, `relax = .75`;
   - arms 3-17: start recipes 2-16 of the benchmark family
     (`d1_lib.src` `_d1Start`: `quaidsdirect.src`'s rndKMn recipe, plus the
     benchmark's QUAIDS branch), passed through `aCtl.b0`, fixed internal
     seed 20261009 (caller RNG untouched).
   Two configurations are scored:
   - **R8 (the design's provisional K = 8), fixed now:** arms 1, 2 and
     recipes 2 (relative .3), 5 (standardized .3), 9 (price block .3),
     11 (gamma sign flip), 13 (beta sign flip), 14 (core standardized .3)
     = arms 1, 2, 3, 6, 10, 12, 14, 15.
   - **R17:** all 17 arms.
2. **Criterion probe (reference criterion only, never an estimate).**
   Run only when the caller converged.
   - AIDS: the frozen prototype `_quaidsDirectFit()` (E2 primary `L16`:
     cold LM from 16 starts).
   - QUAIDS: E2 primary `L16+C16` (cold LM `_directLMHomotopyDiag` and
     continuation `_pilotContinuation`, E2 constants: LM maxIter 500,
     gradTol 1e-3, FD step 1e-6; step .25, minStep .01, stage zero on)
     from the 16 `_d1AllStarts` QUAIDS starts. `L16` alone is also scored.
   - Eligible endpoint: solver success flag (E2 rules), feasible, finite.
     `probeCrit` = max eligible `critExact`.

## Signals scored (on caller-converged fits)

| ID | Definition (prespecified) |
|---|---|
| C1 | `converged == 0` or `iterations == maxiter` |
| C2 | nonfinite `bestB`/`homogB`, `symValid == 0`, or nonfinite `critUser` |
| C3a | any increase of the convergence criterion among the last min(10, K-1) steps of `iterHistory` |
| C3b | tail geometric-mean contraction ratio > 0.9 (plateau) |
| C4 | `iterations > 0.8*maxiter` |
| C5 | `critStone - critUser > critTol` (Stone `maxiter = 1` reference) |
| clustering | valid arms form two or more clusters: arm *a* and *b* distinct when max abs difference of `homogB` structural rows (u row excluded) > `coefTol = 0.05` **or** sample-average fitted shares (goods 1..n1) differ by > `shareTol = 1e-3`; nClusters by single-linkage on "not distinct" |
| restart dominance | `max(valid arm crit) - critUser > critTol` |
| probe dominance | `probeCrit - critUser > critTol` |

A valid arm: converged, finite `homogB`/`bestB`, `symValid == 1`, finite
crit. `critTol` is not chosen here. Every dominance signal is reported on
the grid {0, 1e-6, 1e-4, 1e-3, 1e-2, 0.1, 1} so D2 can set it, together
with the full `critGap` distribution at correctly converged fits.

The share proxy (sample-average fitted shares rather than shares at the
sample-mean point) is a D1 simplification, stated as such.

## Rates

Detection rate = flagged wrong / wrong; false-alarm rate = flagged
correct / correct, both among caller-converged fits, with exact
Clopper-Pearson 95% intervals. The dev denominators are small (AIDS 3
wrong / 13 correct, QUAIDS 6 wrong / 6 correct, from the seed list of
record; an earlier draft of this sentence miscounted them as 3/14 and
7/6, corrected after the AIDS run, no definition changed); every rate is
descriptive calibration evidence, not a gate result.

## Files

| File | Role |
|---|---|
| `d1_includes.inc` | shared `#include` list (src read-only, frozen research procs read-only) |
| `d1_lib.src` | D1 helpers (starts, common criterion, labels, history features) |
| `d1_a1_integrity.e`, `d1_a1_check.py` | A1 on dev seeds; `out/a1_console.txt`, `out/a1_check.txt` |
| `d1_core.inc`, `d1_run_m0.e`, `d1_run_m1.e` | main run per model -> `out/seeds_m*.csv`, `out/arms_m*.csv`, `out/probe_m*.csv`, `out/columns.txt`, `out/run_m*_console.txt` |
| `d1_analyze.py` | tables -> `out/d1_tables.md`, `out/d1_summary.json` |
| `make_manifest.py` | `MANIFEST.json` (source commit, GAUSS version, SHA-256) |

Run (from this directory):
```
C:\gauss26\tgauss.exe -b -x d1_a1_integrity.e > out\a1_console.txt
python -I d1_a1_check.py out\a1_console.txt ..\convergence-anderson\anderson_sweep_output.txt
C:\gauss26\tgauss.exe -b -x d1_run_m0.e > out\run_m0_console.txt
C:\gauss26\tgauss.exe -b -x d1_run_m1.e > out\run_m1_console.txt
python -I d1_analyze.py
python -I make_manifest.py
```
