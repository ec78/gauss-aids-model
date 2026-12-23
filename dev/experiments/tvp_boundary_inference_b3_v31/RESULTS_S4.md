# TVP-AIDS Phase B3, protocol v3.1: Stage S4 results (final private B3 v3.1 result)

_Measured 2026-10-29 (UTC) under the frozen v3.1 protocol (`PROTOCOL.md` =
v1 + Amendment A1, HI-1, HF-1), authorization commit `649a406`
(`649a4068b64f81347cfae123882357ace7cf0ce2`) = measurement HEAD. Supervisor
session `20261029T194500Z-S4-37682345`. Recorded from the completed S4 run's
evidence and the accepted read-only audit by Orca task `task_553ba90641b3`.
**Private dev-only evidence.** This is the final result of B3 v3.1 (S4 is the
last stage and carries the single frozen final analysis), not an operational
checkpoint. It is not a public inference claim, not a method-validation claim
and not a speed or performance claim._

## Verdict

**v3.1 S4 COMPLETED with no stop; the frozen final analysis reports verdict
`NOMINAL`** (frozen rule `DECISION.md` 6.3 / `PROTOCOL.md`, alpha 0.05;
`results/verdict.json`, `verdict_withheld` false).

- Supervisor exit class **`stage_done`**, driver rc 0 (`0x00000000`,
  `returned`), PID 24116, 19:51:01.68Z-21:41:24.04Z (6,622.36 s).
- HI-1.6 host gate: all **11/11** items passed (`gate.json` `passed` true);
  RAM floor min **6.036 GiB** over 31 samples / 300 s (floor 4.0 GiB);
  identical-path canary `canary_ok`, rc 0, **60.85 s** (>= 60 s).
- Exactly **600 study jobs + 4 replay jobs** ran in S4 (200 `mout`, 200
  `mwarp`, 200 `moracle`, r = 151..200 x 4 designs; 4 `replay`), all `done`;
  zero timed out, budget-, memory- or GAUSS-error-killed; zero skipped,
  duplicated or restarted (2,420 job ids in `jobs.csv`, all unique).
- **3,600 S4 fit rows**; **14,625 total v3.1 fits = the frozen ceiling**
  (`summary_S4.json`: `fit_ceiling` 14625, `fits_attempted` 14625,
  `fits_completed` 14625).
- Replay: **2,400 simulated / 2,400 replayed / 2,400 exact**; every
  `replay.csv` `maxdiff` is 0.

## Final unit statuses (cumulative S1-S4, `summary_S4.json` `counts`)

| family | COMPLETE | LR_VIOLATION | CAPPED | INVALID / TIMEOUT / REPLAY_MISMATCH / NOT_RUN / SKIPPED | planned |
|---|---:|---:|---:|---:|---:|
| outer | 796 | 4 | 0 | 0 | 800 |
| warp | 796 | 3 | 1 | 0 | 800 |
| oracle | 798 | 2 | 0 | 0 | 800 |

S4 itself added no non-COMPLETE unit in any family (`counts_by_stage` S4:
outer 0, warp 0, oracle 0); the non-COMPLETE units are the S1-S3 ones
recorded in `RESULTS_S1.md`-`RESULTS_S3.md`. Every family is within the frozen
failure budgets (per stage 4, overall 16).

## Operational checks

| check | result |
|---|---|
| floor | 40 checks (S1 by protocol), **0 material** |
| INV-E-lite (S0) | **240/240** rows, max abs(dLL) **4.1e-12**, **10/10** datasets match, pass |
| CRN | **800** pairs |
| replay | 2,400 / 2,400 / 2,400 exact, all `maxdiff` 0 |

## Final analysis (frozen analyzer output, read only)

Frozen protocol: alpha 0.05; paired-unit percentile bootstrap, **B = 4000,
seed 20261103**; the frozen `analyze_b3.pct` takes the **101st and 3,900th**
order statistics of the 4,000 sorted replicates (indices
`floor(0.025 x 4000)` and `ceil(0.975 x 4000) - 1`, zero-based). Verdict
**`NOMINAL`**.

Point estimates and reported 95% percentile intervals at alpha 0.05
(`results/verdict.json` / `estimands.csv`, n_outer 796):

| estimand | estimate | reported interval |
|---|---:|---|
| S_W (`warpSizeEstimate`) | 0.0502513 | [0.03383, 0.07296] |
| S_O (`oracleWarpSizeEstimate`) | 0.0527638 | [0.03270, 0.07268] |
| Delta (`nuisanceEffect`) | -0.0025126 | [-0.01129, 0.01134] |

The frozen NC range (`analyze_b3.NC_RANGE`, `DECISION.md` 6.2/6.3) is
[0.0250, 0.0813]. This is the decision band, not the S_O interval. The
intervals above were **read from the frozen analyzer's output**. The audit
**did not recompute the bootstrap** and did not rerun the analyzer. This file
reports no per-unit LR magnitudes.

## Scope and limits

The result covers only the frozen B3 v3.1 study design: 4 designs, R = 200
outer replications per design, n1 = 2, tobs = 200, fixed H and Z, run on
this one machine. It is private dev-only evidence of how the frozen
procedure behaved in that design. It makes no public inference, size,
coverage, calibration or general-validity claim beyond those designs. It
makes no speed or performance claim; job walls are operational budget
records only. It also does not change any public API, documentation or
release.

## Verifier finding (recorded, not fixed)

`verify_b3_freeze.py` (frozen) now rejects the post-S4 `results/` directory
with `unexpected content in results/`. Its `RESULTS_ALLOWED`/`STUDY_TABLES`
allowlist omits `boundary.csv`, `estimands.csv`, `law.csv`, `per_design.csv`
and `verdict.json`. `PROTOCOL.md` (results section) names exactly these as
expected S4-only analyzer outputs. This is an **allowlist gap in the
verifier, not evidence tampering**. The flagged files are the protocol's
own S4 outputs. The frozen verifier and protocol were **not modified**. Any
fix is a separate owner decision.

## Evidence

`S4_EVIDENCE.sha256` pins all **9,825** files under `results/` present at S4
completion by raw-byte SHA-256, excluding `results/README.md` as in the
S0-S3 manifests. It uses the same format as `S3_EVIDENCE.sha256`
(`<sha256>  results/<path>`, LF, byte-order (C-locale) sort by path) and does
not list itself. No file under `results/` is newer than the S4 supervisor's
`exit.json`. Relative to S3, 7,372 manifest lines are unchanged; 16 pinned
files changed (S4-appended tables, the analyzer-rewritten `outer`/`warp`/
`oracle`/`floor.csv` and `run_state.json`); and 2,437 files are new
(including the five S4 analyzer outputs, `summary_S4.json`, the S4 job
scripts, logs, work files and supervisor session). As for S0-S3, the hashes
pin working-tree bytes as written, not a fresh checkout under `* text=auto`.

The full manifest also includes **7,291 ignored files** (4,830 `results/work/*.fmt`
intermediates and 2,461 `*.log` files; 87,719,441 bytes at audit time). These
were present and hash-verified in the original run worktree, but remain excluded
from Git by the repository/experiment `.gitignore` rules and are not force-added.
Consequently, the full `S4_EVIDENCE.sha256` verifies the original run workspace;
a clean checkout needs those ignored files from that workspace or a separate
archive to verify all manifest entries.

`S3_EVIDENCE.sha256` is **historical**. It pins the tree as of S3 and does
**not** verify the S4-modified tree (16 of its files have since changed by
design).

## Status

This file records the final private B3 v3.1 result. It authorizes nothing
further. No commit, publication or public claim is made here.
