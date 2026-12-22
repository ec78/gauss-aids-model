# PR-202 stage D5: held-out evaluation results

Protocol: `dev/PR202_STABILITY_D2_PROTOCOL.md` v1 (D2 freeze commit
`229e10b`; freeze manifest digest `6ca9796f…5be2`). Procedure: `README.md`.
Every number below comes from `out/analysis/d5_tables.md` and
`out/analysis/d5_summary.json`. Those files were written by one run of
`d5_analyze.py` (console output in `out/analysis_console.txt`). No
threshold, label or gate was changed after any output was seen.

## Verdict

| gate | binding | result |
|---|---|---|
| G1 detection | yes | **PASS**: zero SW seeds with `startStable = 1` in every set and model |
| G2 false alarm | yes | **FAIL** for QUAIDS (13/95 = 13.7%, CP95 7.5-22.3%, over the 10% ceiling); PASS for AIDS (2/159 = 1.3%, CP95 0.2-4.5%) |
| G3 non-convergence | yes | **PASS**: AIDS 141/141 and QUAIDS 210/210 NC seeds are status 1 in both tiers with `startStable = 0` |
| G4 determinism | yes | **PASS**: all 12 determinism seed and model pairs are bit-identical in a fresh process, and the caller RNG is unchanged |
| G5 compatibility | yes | **PASS**: the `git diff` is empty, defaults are unchanged, and the full source suite passes |
| G6 real data | no | descriptive: AIDS `START-STABLE-OBSERVED`; QUAIDS caller fit not converged (both tiers `NOT-CONVERGED`) |

**Fail rule applies (protocol section 10).** G2 failed for QUAIDS, so:
- this result is published as is;
- iterated AIDS/QUAIDS stay Experimental;
- the diagnostic may ship only with that failure stated;
- the gate is not reinterpreted.

The pass rule is not met, so PR-202's multi-start tier cannot support a
production claim from this D5. The D5 independent review (section 12) is
still required and has not been written. This document does not include it.

## Provenance

- Source commit for the held-out run: `e9dea8f` (origin/master at the
  start of D5). The harness and pre-run manifest are in `b356ca4`, committed
  before any held-out output existed.
- The D2 freeze manifest verified `MANIFEST OK (33 files)` before the run
  (`out/freeze_verify.txt`) and again after the analysis. The D5 pre-run
  manifest verified `PRERUN OK (30 files)` after the analysis, so no frozen
  harness or analysis file changed during D5.
- Versions: GAUSS 26.1.4 (Aug 17 2026, 5565) 64-bit; Python 3.12.0; scipy 1.18.0.
- The diagnostic under test is the shipped public procedures
  `quaidsStabilityMultiStart()` and `quaidsStabilityDiagnostics()` in
  `src/quaidsstability.src`, not dev code. Labels come from the frozen D1
  definitions (`d1_lib.src`). critTol is 0.12.
- Seed sets: H1 = 31-200 and H2 = 6001-6200, for both models. The revision
  block 6201-6400 was never touched.

## Pre-held-out checks (section 8)

- **A1 integrity (H1, 340 fits): PASS** (`out/a1_check.txt`).
  - AIDS: NC 64, bucket-wrong 35, bucket-correct 71.
  - QUAIDS: NC 91, bucket-wrong 37, bucket-correct 42.
- **E equivalence with D1 (dev seeds 1-30): OK** (`out/equiv_check.txt`).
  - Every compared difference is exactly 0.
  - AIDS: SW 2/2, UO 0/1, CC 0/13.
  - QUAIDS: SW 4/4, UO 1/2, CC 0/6.
- **Interim look (integrity and runtime only): OK** (`out/interim.txt`).
  No efficacy statistic was computed.

## G1 detection (binding): PASS

SW means the structural error excluding the u row (pfErr) is above 1.

| set, model | SW detected | signals | UO detected (not gated) | bucket-wrong flagged | bucket-correct flagged |
|---|---|---|---|---|---|
| H1 AIDS | 16/16 = 100% (CP95 79.4-100%) | dominance-probe 16, dominance-arm 2, clustering 2 | 0/19 (CP95 0-17.6%) | 16/35 = 45.7% (CP95 28.8-63.4%) | 0/71 = 0.0% (CP95 0-5.1%) |
| H1 QUAIDS | 29/29 = 100% (CP95 88.1-100%) | dominance-probe 25, clustering 3, probe-failed 1 | 0/8 (CP95 0-36.9%) | 29/37 = 78.4% (CP95 61.8-90.2%) | 9/42 = 21.4% (CP95 10.3-36.8%) |
| H2 AIDS | 11/11 = 100% (CP95 71.5-100%) | dominance-probe 11, clustering 1 | 0/24 (CP95 0-14.2%) | 11/35 = 31.4% (CP95 16.9-49.3%) | 2/88 = 2.3% (CP95 0.3-8.0%) |
| H2 QUAIDS | 22/22 = 100% (CP95 84.6-100%) | dominance-probe 20, probe-failed 1, clustering 1 | 0/6 (CP95 0-45.9%) | 22/28 = 78.6% (CP95 59.0-91.7%) | 4/53 = 7.5% (CP95 2.1-18.2%) |

**u-row-only (UO) cases, reported separately (known limitation, not gated).**
- **What UO means:** fits wrong only in the u row (pfErr ≤ 1 < bsErr).
- **Result:** none of these 57 fits was flagged. All have `startStable = 1`.
  - AIDS: 43 seeds (H1 19, H2 24).
  - QUAIDS: 14 seeds (H1 8, H2 6).
- **probeGap:**
  - AIDS: at most 0.047.
  - QUAIDS: at most 0.052.
- **Statuses:** two H2 QUAIDS UO seeds (6008, 6075) are cheap/multi
  `CAUTION`.
- **Bucket view:** the sweep bucket "converged-but-wrong" therefore has
  partial detection (the bucket-wrong column above).
- **Seed lists:** per seed in `out/analysis/d5_tables.md`.

## G2 false alarm (binding): FAIL (QUAIDS)

CC means both label errors are ≤ 1. The gate is the rate of
`startStable = 0` over the CC seeds of H1 ∪ H2, judged on the point
estimate against a 10% ceiling.

| model | H1 ∪ H2 (gated) | CP95 upper bound | H1 | H2 | gate |
|---|---|---:|---|---|---|
| AIDS | 2/159 = 1.3% (CP95 0.2-4.5%) | 4.5% | 0/71 = 0.0% (0-5.1%) | 2/88 = 2.3% (0.3-8.0%) | PASS |
| QUAIDS | 13/95 = 13.7% (CP95 7.5-22.3%) | 22.3% | 9/42 = 21.4% (10.3-36.8%) | 4/53 = 7.5% (2.1-18.2%) | **FAIL** |

**Flagged CC seeds, AIDS:** H2 6048 and H2 6110.
- Both are `NOT-CONVERGED` in the multi-start tier only (nValid = 1 <
  minValid = 2); the caller's own fit converged.

**Flagged CC seeds, QUAIDS** (gap is probeGap):

| set | seed | status | signal | gap |
|---|---:|---|---|---:|
| H1 | 45 | `DOMINATED` | probe | 0.275 |
| H1 | 97 | `DOMINATED` | probe | 0.302 |
| H1 | 126 | `DOMINATED` | probe | 0.162 |
| H1 | 146 | `DOMINATED` | probe | 0.207 |
| H1 | 148 | `DOMINATED` | probe + clustering | 0.239 |
| H1 | 166 | `DOMINATED` | probe | 0.162 |
| H1 | 177 | `DOMINATED` | probe | 0.166 |
| H1 | 188 | `MULTIPLE-SOLUTIONS` | clustering | 0.081 |
| H1 | 198 | `DOMINATED` | probe | 0.162 |
| H2 | 6092 | `DOMINATED` | probe | 0.238 |
| H2 | 6124 | `DOMINATED` | probe | 0.485 |
| H2 | 6132 | `DOMINATED` | probe | 1.424 |
| H2 | 6151 | `DOMINATED` | probe | 0.125 |

**Pattern in the QUAIDS false alarms.**
- In 12 of the 13, the probe found a criterion higher (better) than the
  caller's by more than critTol, while the caller's fit is still within the label
  threshold of the truth.
- This is a description of the failures. It is not a reinterpretation of
  the gate.

## G3 non-convergence (binding): PASS

Every NC seed in H1 and H2 is status 1 (`NOT-CONVERGED`) in both tiers and
has `startStable = 0`. This holds for 141/141 AIDS seeds and 210/210
QUAIDS seeds, with no failures.

## G4 determinism (binding): PASS

The determinism seeds were 31, 115, 200, 6001, 6100 and 6200, for both
models (`out/det/`). They were rerun in a fresh process:
- every result was bit-identical to the held-out output in both tiers;
- the caller RNG was unchanged around both calls (the `rndKMn` check);
- the caller RNG was also unchanged around every held-out call.

## G5 compatibility (binding): PASS

- **Diff:** `git diff --exit-code 229e10b -- src/quaids.src src/quaidsutil.src`
  returned exit code 0 with an empty diff (`out/g5_git_diff.txt`).
- **`quaids.sdf`:** the diff since the freeze shows only the 3 additive
  `quaidsWorkflowOut` fields from D4. `quaidsControl` and `quaidsOut` are
  unchanged.
- **D5 changes:** D5 changes no `src` file.
- **Defaults:** `quaidsControlCreate()` defaults are unchanged, because
  `quaidsutil.src` is unchanged.
- **Full suite:** `tests\run_source_tests.ps1` with no skip flags reported
  `run_source_tests.ps1: PASS` (exit 0) on the D5 branch
  (`out/g5_source_tests_console.txt`).

## G6 real data (descriptive, not binding)

The data is Blanciforti86 (n = 4, T = 32). The fits are iterated with
intcpt 0, homogenous 1, maxiter 100 and err 1e-4 (`out/g6/`).

**AIDS:**
- The caller converged in 7 iterations.
- Multi-start: `START-STABLE-OBSERVED` with startStable 1, nValid 8,
  nClusters 1, critGap 0.00086, probeValid 1 (16 eligible) and probeGap
  0.00086.
- Cheap tier: `NO-CAUTION` with tailRatio 0.072 and iterFrac 0.07.
- The multi-start tier took 0.05 s.

**QUAIDS:**
- The caller did **not** converge in 100 iterations.
- Both tiers are `NOT-CONVERGED`, with startStable 0 and nValid 0.
- Cheap tail ratio 0.78, iterFrac 1.0.
- This is a truth-free, out-of-envelope description and blocks nothing.

### G6 harness error (owner decision: not an integrity failure)

**The error.** The first G6 run (`run_d5_resume.ps1`, 2026-12-21 12:38:07)
aborted with `error G0122 : Bad file handle` at `d5_g6.e` line 86, the
`fopen` of `out/g6/m0_s0.txt`.
- **Cause:** `out/g6/` did not exist. `run_d5.ps1` creates `out/<set>/`
  only for synthetic sets, and G6 is not run through it.
- **Why the smoke test missed it:** the pre-run smoke test ran in a scratch
  copy where the folder had been made by hand.
- **Evidence:** no G6 output was written. The console logs of that attempt
  are kept in `out/g6_attempt1_failed/`, and the error record is
  `out/G6_HARNESS_ERROR.md`.

**Owner decision, 2026-12-21:** option (i). This is **not** counted as
integrity failure 2.
- `out/g6/` was created and `d5_g6.e`, unchanged, was rerun for the two
  Blanciforti86 fits only.
- The rerun exited with code 0 and wrote both output files.
- No file in `PRERUN_MANIFEST.json` was edited.
- Rerun record (time, command, exit code): `out/G6_RERUN.txt`. The
  `done G6` / `D5 RESUME COMPLETE` lines in `out/resume_console.txt` came
  from a wrapper that did not check G6's exit code; that log is annotated
  accordingly (review finding F5).

## Integrity failures and reruns (section 9)

**Integrity failure 1 of 2.** The agent tool's 2 h background-command limit
killed the first H2 attempt while it was running H2 QUAIDS seed 6173
(`out/INTEGRITY_FAILURE_1.md`, `STOP_NOTE.md`). Seed 6173 in that attempt:
stalled; cause unknown; not reproduced (it took 7.59 s in the rerun and gave identical output in
the independent review's re-run).
- **Owner decision, 2026-12-21:** option (b).
- **Rerun:** all of H2 6001-6200 was rerun for both models, detached, with
  no per-seed limit (`run_d5_resume.ps1`, `out/resume_console.txt`).
  - Seed 6173 took 7.59 s in the rerun.
- **Kept outputs:** the failed attempt's outputs are kept unchanged in
  `out/H2_attempt1_failed/` and are excluded from the analysis.

**No further integrity failures.** The G6 error was classified by the owner
as not an integrity failure (see above). The analysis found 0 integrity
problems and no seeds with a missing label.

**Seeds over 900 s:** none in the analysed runs (the slowest job was
27.46 s, H2 QUAIDS). In the failed first H2 attempt, H2 QUAIDS 6173 ran
about 4,740 s without finishing before it was killed; it took 7.59 s in the
rerun.

## Separately reported (not gated)

**Multi-start status by population** (all of H1 ∪ H2):

| population | AIDS | QUAIDS |
|---|---|---|
| NC (141 / 210) | `NOT-CONVERGED` 141 | `NOT-CONVERGED` 210 |
| SW (27 / 51) | `DOMINATED` 27 | `DOMINATED` 45, `MULTIPLE-SOLUTIONS` 4, `PROBE-FAILED` 2 |
| UO (43 / 14) | ok 43 | ok 12, `CAUTION` 2 |
| CC (159 / 95) | ok 155, `CAUTION` 2, `NOT-CONVERGED` 2 | ok 80, `CAUTION` 2, `DOMINATED` 12, `MULTIPLE-SOLUTIONS` 1 |

**Cheap tier:**
- The cheap tier gives `NO-CAUTION` ("ok") for every AIDS SW seed (27/27)
  and for 46/51 QUAIDS SW seeds.
- On its own it does not detect wrong fits, as D1 found.

**Probe failures:**
- QUAIDS SW: 6/51. Two of these give status `PROBE-FAILED`; the other four
  are caught by clustering.
- 0 in every other population.

**probeGap distribution (medians):**

| model | CC | UO | SW |
|---|---:|---:|---:|
| AIDS | 0.0031 | 0.0039 | 1.87 |
| QUAIDS | 0.0148 | 0.0116 | 8.12 |

**CC seeds with probeGap in (0.0344, 0.12]:** AIDS 2, QUAIDS 12. Full
distributions are in `out/analysis/d5_tables.md`.

## 200-seed sweep artifact (design section 7.5)

`out/analysis/sweep_200.csv` and `out/analysis/sweep_200_report.md` cover
seeds 1-200, made up of dev 1-30 and H1 31-200. They use the Milestone 12
sweep configuration and add the stability columns, with sweep buckets shown
next to the protocol populations.

| model, sweep bucket | n | startStable = 1 | startStable = 0 |
|---|---:|---:|---:|
| AIDS never-converged | 78 | 0 | 78 |
| AIDS converged-but-wrong | 38 | 20 | 18 |
| AIDS converged-correctly | 84 | 84 | 0 |
| QUAIDS never-converged | 109 | 0 | 109 |
| QUAIDS converged-but-wrong | 43 | 9 | 34 |
| QUAIDS converged-correctly | 48 | 39 | 9 |

**What the `startStable = 1` cases in converged-but-wrong are.** All 20
AIDS cases and all 9 QUAIDS cases are UO: wrong only in the u row. No
seed whose pfErr is above 1 is in them.

**Not done.** The release-gate item "the captured-not-gated sweep step
gains the stability summary" (design section 7.5) was not done. It changes
release tooling and is outside D5's stated deliverables.

## Cost (descriptive)

| run | jobs | wall s | median s/job | max s/job |
|---|---:|---:|---:|---:|
| H1 AIDS | 170 | 478.0 | 3.59 | 6.04 |
| H1 QUAIDS | 170 | 825.9 | 1.02 | 25.40 |
| H2 AIDS | 200 | 419.4 | 2.69 | 6.44 |
| H2 QUAIDS | 200 | 609.0 | 0.71 | 27.46 |
| det AIDS / QUAIDS | 6 / 6 | 8.4 / 29.1 | 0.67 / 3.13 | 3.02 / 11.64 |
| dev AIDS / QUAIDS | 30 / 30 | 76.6 / 140.2 | 3.43 / 1.21 | 5.19 / 16.18 |

**Multi-start tier time per converged fit:**
- AIDS: median 2.72 s, p95 3.73 s, max 5.57 s.
- QUAIDS: median 6.42 s, p95 13.94 s, max 26.87 s.
- A non-converged caller fit costs about 0.04 s.

**Runtime against the 8 h cap:**
- Held-out plus determinism wall time was 0.658 h.
- D5 execution wall time counted against the 8 h cap was about 2.4 h:
  - 7,497 s up to the integrity-failure kill, which includes the 79 min on
    seed 6173 (stalled; cause unknown; not reproduced);
  - 1,071 s for the detached rerun of H2, det and the first G6 attempt;
  - about 1 s for the G6 rerun.
- The cap was not reached.

## Files

See `MANIFEST.json`, whose own SHA-256 is in `MANIFEST.sha256`, for
every D5 file and its hash.

**Manifest reissue (2026-12-22, review finding F4).** The first final
manifest (`85fe3a46…344b`, written by `make_manifest.py --final`) omitted
`run_d5_resume.ps1`, `STOP_NOTE.md` and `.gitignore`. `MANIFEST.json` was
reissued by `reissue_manifest.py`, which uses the same hash rule and file
groups and adds a `post_run_records` group: those three files, the
independent review `INDEPENDENT_REVIEW.md` and `reissue_manifest.py`
itself. The reissue also covers the review-response edits to this file,
`STOP_NOTE.md`, `out/INTEGRITY_FAILURE_1.md`, `out/resume_console.txt` and
the new `out/G6_RERUN.txt`. No raw per-seed output changed.
`make_manifest.py` itself is in `PRERUN_MANIFEST.json` and was not edited.
`python -I reissue_manifest.py --verify` checks every entry and the
sidecar digest.
