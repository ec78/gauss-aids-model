# A2: direct-LM covariance study harness (roadmap prerequisite P3)

This harness implements the A2 study in
`dev/AIDS_DIRECT_LM_COVARIANCE_PROTOCOL.md` (v2.3, frozen 2026-12-23;
PR #27 head `9403595`, merged as `8fc4eb9`; A1 freeze manifest `942f774`).
It is modelled on
`dev/experiments/pr202_stability_d5/`.

**No study seed has been run.** Everything here has been exercised on the
smoke block only: data seeds 97,000,000 + 10,000k + r and bootstrap seeds
97,500,000 + 10,000k + r. Those seeds are never in
`../a1_covariance/seeds.csv` and lie outside the reserved block
90-96,000,000. The covariance is P2's `_quaidsSymMvpCov` (PR #30, master
`a0a2797`), swapped in as recorded in `SWAP_IN.md`; no stand-in remains.

The freeze-time items are in `../a1_covariance/`: `a1_seeds.py`,
`seeds.csv`, `make_freeze_manifest.py` and `test_a1_seeds.py`.

## Files

| File | Role |
|---|---|
| `a2_includes.inc` | The only include list (repo `src/`, `tests/quaidsdgp.src`, direct-LM prototype, P2 line commented). Never `C:\gauss26\pkgs`. |
| `a2_interfaces.src` | **The only file that calls the prerequisites** (DGP catalogue, P2 covariance). Stand-ins are marked `A2_STANDIN`. |
| `a2_lib.src` | Seed rule, mode/block/PB guards, test hooks, the 90 targets, resampling, output formatting. |
| `a2_block.template.e` | Per-(k, block of 50) job: data, MVP fit, covariance, main-fit row written and flushed, **then** the WB fit. |
| `a2_pb.template.e` | Per-(k, r) PB job: B = 199 full-procedure replicates. Every resample is drawn in order from the replication's 93M/96M stream, so a continuation or an isolated rerun replays the identical resamples. |
| `a2_preflight.e` | Section 7.1/7.2/6.4 checks for all ten designs. These are the `_quaidsDirectFull` layout mapping, the catalogue elasticities, the elasticity identities and the share bounds. It also checks the target order. |
| `run_a2.ps1` | Runner. Frozen limits, watchdog, isolated rerun of aborts and timeouts, continuation, resume, integrity and budget accounting, interim look, pre-run conditions. Full usage is in its header. |
| `a2_lib.py` | Output schema and parsers, seed table, excluded-column rule, merge/compare/resume helpers, Wilson/Clopper-Pearson. |
| `a2_analyze.py` | Coverage with MC error and CP intervals, the missing-as-miss rule, integer gates C1-C3, WB and PB intervals, the closed verdict set, the interim projection, `results.json` and `tables.md`. |
| `make_manifest.py` | `--prerun` / `--verify-prerun` / `--reissue "<reason>"` / `--final` (10.1 step 4, 10.2, 13.2). |
| `test_a2_analyze.py` | Analysis unit tests on synthetic results with known coverage, and one test per review P3 finding. |
| `test_make_manifest.py` | Pre-run manifest guards (stand-in, A2-dev closed, committed manifest, A1 digest). |
| `test_runner_smoke.ps1`, `check_runner_smoke.py` | Runner scenario tests on the smoke block, and their assertions. |
| `SWAP_IN.md` | Record of the P2 swap-in, and the four layers that refuse a stand-in. |

## Run order (protocol 10.1)

Done: P2 landed and `SWAP_IN.md` applied; the A1 freeze manifest is on
master (`942f774`, `make_freeze_manifest.py --verify`: MANIFEST OK).

1. A2-dev:

       powershell -ExecutionPolicy Bypass -File run_a2.ps1 -Mode dev -StudyRun

   Then run `-Part pb` and `python -I a2_analyze.py --mode dev`. Fix and commit.
2. `python -I make_manifest.py --prerun`, then commit `PRERUN_MANIFEST.json`.
   It refuses until A2-dev is complete and closed (every dev block and the
   dev PB DONE, no open integrity entry), and `--verify-prerun` refuses
   until the manifest is committed and while its recorded A1 digest differs
   from the current `FREEZE_MANIFEST.sha256`.
3. Confirmatory: run `run_a2.ps1 -Mode conf -StudyRun`. It stops after k=1
   block 1 for the interim look:

       python -I a2_analyze.py --mode conf --interim --write-interim

   Then, per design k = 1..10 in order: the main loop, then `-Part pb` for
   k = 1, 2, 3. Last, `-Mode det` (the I1 reruns).
4. Run `python -I a2_analyze.py --mode conf --det --export-csv`, then
   `python -I make_manifest.py --final`.

A revision run (10.3) is the same with `-Mode rev` and its I1 reruns
`-Mode detrev`, which use the revision seeds;
`a2_analyze.py --mode rev --det` compares `detrev` against `rev`.

## Harness rules where the protocol leaves a choice

These are the harness's readings, fixed here and hashed by `--prerun`.
Each one answers a finding of the independent review of PR #29
(`INDEPENDENT_REVIEW_P3.md`, head `cd0c11d`).

- **Run order is enforced (finding 7).** In conf and rev,
  `a2_lib.py --order-check` refuses these:
  - a design before designs 1..k-1 are complete (main loop and PB);
  - a block before the earlier blocks of its design;
  - PB of a design before its main loop is complete;
  - a PB replication before the earlier ones;
  - anything other than block 1 of k = 1 before the interim look, PB
    included.

  det and detrev are refused until the whole run they check is complete.
- **Reproduction means the same outcome (finding 12, decided
  conservatively).** An abort must abort again in the isolated rerun, and a
  timeout must time out again, in the same fit: MVP, covariance, WB or PB
  replicate. A different kind or fit is a non-reproducing abort, which is
  an integrity failure. The recorded status is then 91 (abort) or 92
  (timeout).
- **Isolated reruns never reuse a file (finding 2).** Each attempt writes
  `iso/<unit>.a<n>.txt` with a fresh `n`, also across runner invocations.
  A job that refuses to overwrite, or reports `A2 I/O ERROR` or
  `A2 HARNESS ERROR`, is an integrity failure, never an abort.
- **Retiring (finding 4).** `-Retire 2,3 -Reason "..."` retires every
  design the fix of one open integrity failure affects. All open entries
  must be among the listed designs. Each design's outputs move to
  `retired_<n>_k<k>/` and are kept, and each design is then rerun in full.
- **Integrity accounting (finding 5).** One file per study run,
  `<run>/integrity.csv`, counts every integrity failure:
  - runner-detected ones;
  - a manifest mismatch once the run has output;
  - an I1 or caller-RNG failure found by `a2_analyze.py`.

  det and detrev count in the run they check. The second failure gives
  STOPPED-INTEGRITY.
- **Runtime cap (finding 8).** `budget.json` keeps `firstJob` (the start of
  the first job of the run), `lastJobEnd` and the summed job seconds, with
  det and detrev included. `results.json` / `tables.md` report the elapsed
  wall time `lastJobEnd - firstJob` against the 72 h cap, next to the
  summed job time. The cap stops the run only at the interim look; a later
  overrun is reported and does not change the verdict (11.2).
- **Interim projection (finding 8).** The projected total hours are
  41.5 h × (observed wall seconds per replication of the k = 1 block-1
  job, from `runlog.csv`, harness overhead included) / 12.3 s. 41.5 h is
  11.2's 43 h total minus 1.5 h of A2-dev, and 12.3 s is 11.2's
  per-replication estimate at T = 3000. The protocol states no formula, so
  this is the harness's reading. The independent P3 re-review accepted
  it as a faithful reading of 11.2, without a protocol revision: 72 h ×
  12.3 s / 41.5 h makes the run feasible iff the observed time is at most
  21.3 s per replication. That acceptance is recorded next to the rule as
  `INTERIM_RULE_REVIEW` in `a2_analyze.py`. `results.json`, `tables.md`
  and `interim.json` repeat both. The
  interim look prints availability and runtime only: no coverage and no
  estimator-accuracy counts (nit 16).
- **PB completeness and RNG (findings 9, 10).** In conf and rev, every
  `(k, r)` of the 6.3 PB subset needs its file. A SKIP record for an
  original `ok = 0` counts as a file. The caller's rndseed state is checked
  per PB replicate (`rngPb`), every segment's `RNG` line is ANDed in the
  merge, and both enter the integrity gate.
- **Analysis scope (finding 1).** `--designs` and `--rmax` are refused
  outside smoke, so a study verdict always covers every design.
- **Output format (nit 14).** The primary record is the tagged block files
  (`HDR/START/MARK/MAIN/TGT/WB/WBV/ENDREP`, PB `HDR/START/PB/RNG`). They
  carry every 13.1 field. `a2_analyze.py --export-csv` also writes 13.1's
  `k<k>_reps.csv` / `k<k>_pb.csv`, derived from them, under
  `analysis/csv/`.
- **Where a job stopped (nit 18).** A `MARK,k,r,3` line precedes the
  covariance. `aborts.csv` has a `detail` column: `mvp`, `cov`, `wb` or
  `pb`. A covariance abort is still recorded as MVP status 91/92 with
  `ok = 0`, because the replication has no result (7.3).

One tgauss process at a time. The machine is shared.

## Test evidence (smoke block and synthetic data only)

| Check | Result |
|---|---|
| `tgauss -b -x a2_preflight.e` | ALL 41 CHECKS PASSED (~10 s). The layout map is exact at 1e-12. The catalogue elasticities agree within 0.001. Share bounds: k7 [0.0280, 0.3720], k8 [0.0363, 0.3637], k10 [0.0043, 0.2674]. |
| `python -I test_a2_analyze.py` | 48 tests OK. See the coverage list below. |
| `python -I test_make_manifest.py` | 4 tests OK. |
| `test_runner_smoke.ps1` + `check_runner_smoke.py` | ALL 59 CHECKS PASSED, with the real P2 covariance. See the scenario list below. |
| `python -I ../a1_covariance/test_a1_seeds.py` | 22 tests OK; `make_freeze_manifest.py --verify`: MANIFEST OK (24 files). |
| `make_manifest.py --prerun` | Refuses, as it must, until A2-dev is complete and closed. |

`test_a2_analyze.py` covers:
- exact known coverage;
- the integer gate boundaries: C1 32550/32549/33950/33951 and 51150/53350, C2 900/899/990/991, C3 20/21;
- missing-as-miss, target-level SE misses, and D22 gating on CR;
- statistical coverage: about 0.95 passes, and SE × 0.8 fails;
- WB bookkeeping and the 50/51 boundary;
- the PB rank rule with failures and skips;
- the verdicts;
- the file pipeline, resume compare/merge and the excluded columns;
- the seed rule against `seeds.csv`, and the smoke block lying outside the reserved range;
- one test class per review P3 finding: 1, 3, 5-11, and nits 14, 16 and 18.
  Each fails on `cd0c11d`, the reviewed head.

`test_runner_smoke.ps1` runs these scenarios:
- a clean run;
- a forced MVP abort, a WB abort, a hang killed by the watchdog and a PB abort. Each reproduces in an isolated rerun and is followed by a continuation with status 91/92;
- a non-reproducing abort, which is an integrity failure. A second one gives STOPPED-INTEGRITY, and the design can then be retired;
- killing the runner mid-block and resuming, which gives identical compared fields with the earlier copy kept;
- PB replay with identical resamples;
- seed and block guards;
- refusal of the study modes: no `-StudyRun`, conf without a verifying pre-run manifest, and test options;
- the real P2 covariance: finite, positive SEs, and CR columns missing on unclustered designs;
- review P3 findings 2, 3, 4 and 12, and nit 18, as scenarios. The first
  three findings reproduced on `cd0c11d`:
  - a stale isolated-rerun file on resume (`isostale`): a hang was recorded
    as 91 instead of 92;
  - an abort whose isolated rerun times out (`kindmix`): it was recorded as
    a reproduced 92;
  - retiring several designs (`retmulti`): `-Retire 2,3` was parsed as 23
    and refused.

  The other two scenarios:
  - an abort inside the covariance (`abortcov`), which `aborts.csv` records
    with `detail` = `cov`;
  - the stand-in job guard on the real block template (`implguard`).
