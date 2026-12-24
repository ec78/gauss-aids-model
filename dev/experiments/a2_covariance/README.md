# A2: direct-LM covariance study harness (roadmap prerequisite P3)

This harness implements the A2 study in
`dev/AIDS_DIRECT_LM_COVARIANCE_PROTOCOL.md` (draft v2.1). It is modelled on
`dev/experiments/pr202_stability_d5/`.

**No study seed has been run.** Everything here has been exercised on the
smoke block only: data seeds 97,000,000 + 10,000k + r and bootstrap seeds
97,500,000 + 10,000k + r. Those seeds are never in
`../a1_covariance/seeds.csv` and lie outside the reserved block
90-96,000,000. The covariance is a **marked stand-in** until P2 lands; see
`SWAP_IN.md`.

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
| `test_a2_analyze.py` | Analysis unit tests on synthetic results with known coverage. |
| `test_runner_smoke.ps1`, `check_runner_smoke.py` | Runner scenario tests on the smoke block, and their assertions. |
| `SWAP_IN.md` | Exactly what changes when P2 lands. |

## Run order (protocol 10.1)

1. Land P2 and apply `SWAP_IN.md`. Rerun the preflight and the smoke tests.
2. A1 freeze: run `python -I ../a1_covariance/make_freeze_manifest.py --write`
   on a clean, committed tree.
3. A2-dev:

       powershell -ExecutionPolicy Bypass -File run_a2.ps1 -Mode dev -StudyRun

   Then run `-Part pb` and `python -I a2_analyze.py --mode dev`. Fix and commit.
4. `python -I make_manifest.py --prerun`, then commit `PRERUN_MANIFEST.json`.
5. Confirmatory: run `run_a2.ps1 -Mode conf -StudyRun`. It stops after k=1
   block 1 for the interim look:

       python -I a2_analyze.py --mode conf --interim --write-interim

   Then continue the main part, followed by `-Part pb` and `-Mode det`.
6. Run `python -I a2_analyze.py --mode conf`, then
   `python -I make_manifest.py --final`.

One tgauss process at a time. The machine is shared.

## Test evidence (smoke block and synthetic data only)

| Check | Result |
|---|---|
| `tgauss -b -x a2_preflight.e` | ALL 41 CHECKS PASSED (~8 s). The layout map is exact at 1e-12. The catalogue elasticities agree within 0.001. Share bounds: k7 [0.0280, 0.3720], k8 [0.0363, 0.3637], k10 [0.0043, 0.2674]. |
| `python -I test_a2_analyze.py` | 25 tests OK. See the coverage list below. |
| `test_runner_smoke.ps1` + `check_runner_smoke.py` | ALL 42 CHECKS PASSED. See the scenario list below. |
| `python -I ../a1_covariance/test_a1_seeds.py` | 22 tests OK. |
| `make_manifest.py --prerun` | Refuses, as it must, while the stand-in is present and before the A1 freeze. |

`test_a2_analyze.py` covers:
- exact known coverage;
- the integer gate boundaries: C1 32550/32549/33950/33951 and 51150/53350, C2 900/899/990/991, C3 20/21;
- missing-as-miss, target-level SE misses, and D22 gating on CR;
- statistical coverage: about 0.95 passes, and SE × 0.8 fails;
- WB bookkeeping and the 50/51 boundary;
- the PB rank rule with failures and skips;
- the verdicts;
- the file pipeline, resume compare/merge and the excluded columns;
- the seed rule against `seeds.csv`, and the smoke block lying outside the reserved range.

`test_runner_smoke.ps1` runs these scenarios:
- a clean run;
- a forced MVP abort, a WB abort, a hang killed by the watchdog and a PB abort. Each reproduces in an isolated rerun and is followed by a continuation with status 91/92;
- a non-reproducing abort, which is an integrity failure. A second one gives STOPPED-INTEGRITY, and the design can then be retired;
- killing the runner mid-block and resuming, which gives identical compared fields with the earlier copy kept;
- PB replay with identical resamples;
- seed and block guards;
- refusal of every study mode under the stand-in.
