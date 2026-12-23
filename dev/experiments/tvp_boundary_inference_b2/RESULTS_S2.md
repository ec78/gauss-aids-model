# TVP-AIDS Phase B2: Stage S2 final evidence (REDESIGN)

_Recorded 2026-10-26 under the frozen protocol (`PROTOCOL.md`, freeze hash
`0e892a0ac9adcb662542f2a235282a184127383d7d4c3974beb3e9f640b29cfe`, freeze
commit `c634f2c`, S0 evidence `657a339`, S1 evidence `75cac5b`, owner S2
authorization commit `809deb9`, interrupted-run evidence `f8e0daf`, Orca task
`task_fa0acbb6fa93`). Private dev-only evidence. It does not change shipped
source, API, documentation, examples, tests, package metadata or version._

## Verdict

**REDESIGN the boundary-inference calibration before any public inference
claim.** S2 completed after the single protocol-allowed `-Resume`. No frozen
stop rule fired, failure counts stayed inside the 2% budgets, INV-E and INV-F
passed, floor sensitivity was immaterial, and all 1,220 simulated datasets
replayed exactly. However, the prespecified D6 size criterion failed:

- pooled gamma warp-size estimate at alpha 0.05: 10/398 = 0.02510;
- exact 95% Clopper-Pearson interval: [0.01211, 0.04572];
- the upper bound 0.04572 is below the approved [0.05, 0.10] band;
- treating both non-COMPLETE gamma-outer replicates as rejections gives a
  failure-bound upper value of 0.05182, so the failure-bound interval changes
  the verdict.

The point estimate is conservative, not anti-conservative, but that is not a
calibration pass. Under `DESIGN.md` section 13 this is a REDESIGN result, not
ADVANCE and not a public p-value, coverage, identification or production
inference claim. Cell K is still separately locked and was not run.

## Execution and accounting

- The original S2 session was interrupted after 305 of 900 measurement jobs
  by Claude Code's background-shell memory-pressure reaper. Commit `f8e0daf`
  preserved that evidence; no scientific or frozen operational stop fired.
- On 2026-10-26 the owner approved continuation. The driver used exactly the
  one permitted `run_b2.ps1 -Stage S2 -Resume`; `run_state.json` records
  `restarts = 1` and S2 in `stages_done`.
- The resumed session reran the complete preflight and continued from the
  first unrecorded job. It did not rerun or replace S0/S1 rows and did not
  execute cell K.
- `results/jobs.csv` contains 1,230 unique job ids: 52 S0, 274 S1 and 904 S2.
  There are no duplicate ids. Of the S2 rows, 903 completed and one timed out.
- The E track attempted 6,389 of its 6,390-fit ceiling and completed 6,388
  fits. The missing attempt/completion is entirely the timed-out warp job.
- Accumulated E wall was 316.04 of 360 minutes. `k_elapsed_min = 0`.
- `results/STOP.txt` is absent. `stop_reason` is empty.

## One timed-out job

`mwarp-s4-r61` (gamma warp, design slot 4, replicate 61) exceeded its 900 s
outer-job limit. The Windows process-tree termination returned after 2,719.55
s; the row records `timed_out=True`, `done=False`, `gauss_error=False`,
`budget_killed=False`, `mem_killed=False`, peak working set 46 MB and 3.03 GB
free at start. It contributed no completed replicate and one fewer fit than the
6,390 ceiling. The analyzer classified it as `TIMEOUT`, counted it in the
gamma-warp failure budget, and continued mechanically. No rerun was attempted.

This was an operational outlier, not evidence of a memory-cap breach. It is
nevertheless part of the frozen failure accounting and is not discarded.

## Status and failure budgets

| family | COMPLETE | LR_VIOLATION | TIMEOUT | planned | non-COMPLETE rate |
|---|---:|---:|---:|---:|---:|
| global outer | 399 | 1 | 0 | 400 | 0.25% |
| gamma outer | 398 | 2 | 0 | 400 | 0.50% |
| gamma warp | 399 | 0 | 1 | 400 | 0.25% |

The ninth non-COMPLETE stopping threshold was not approached in any family.
Both I2 gate groups were 10/10 COMPLETE. There were no INVALID, CAPPED,
REPLAY_MISMATCH or NOT_RUN statuses in the planned completed grid.

## Calibration evidence

Gamma warp-size estimates from `results/size.csv`:

| design | usable n | rejects at 0.05 | estimate | CP 95% interval |
|---|---:|---:|---:|---:|
| 1 | 100 | 2 | 0.0200 | [0.00243, 0.07038] |
| 2 | 100 | 3 | 0.0300 | [0.00623, 0.08518] |
| 3 | 98 | 2 | 0.0204 | [0.00248, 0.07178] |
| 4 | 100 | 3 | 0.0300 | [0.00623, 0.08518] |
| pooled | 398 | 10 | 0.0251 | [0.01211, 0.04572] |

No design's alpha-0.05 point estimate exceeds 0.10, so that component passes.
The pooled confidence-bound component and failure-bound-stability component do
not pass. The frozen analyzer therefore records:

```text
pooled_cp_hi_in_band=false
no_design_above_0.10=true
failure_bounds_same_verdict=false
size_criterion_pass=false
```

The alpha-0.10 rows and the null-law quantiles are preserved in `size.csv` and
`law.csv` as private design evidence. They do not override D6 and are not a
released inference procedure.

## Invariance, floors and replay

- INV-E: 540/540 expected rows, max `|dLL|` 7.73e-12, pass.
- INV-F: 20/20 pairs, max `|dLR|` 1.00e-11, pass.
- Floor reoptimization: 399 global and 100 gamma checks; zero material, max
  `|dLR|` 5.00e-7.
- Replay: 1,220 simulated, 1,220 replayed, 1,220 exact.
- No result was clipped.

These results support the frozen initial-state and numerical-stability
premises. They do not rescue the failed calibration criterion.

## Cell K and next decision

Cell K was not authorized and did not run. `AUTHORIZATION.txt` contains only
`AUTHORIZE B2 S2`, `jobs.csv` has no cell-2 row, and `k_elapsed_min = 0`.
Because the E calibration criterion already requires redesign, running K under
the current frozen design would not produce an ADVANCE verdict. The next step
is an owner-approved B3/redesign decision that examines why the warp-size
procedure is conservative and specifies a new frozen protocol. It must remain
separate from public API work and from the performance track.

## Non-claims

1. This is private calibration evidence, not a supported Q-inference API or a
   public p-value, confidence interval, coverage or identification claim.
2. The pooled estimate is based on the frozen known-truth designs and oracle H;
   it does not establish behavior with estimated Z/H or other model families.
3. The timed-out job is counted as a failure and was not rerun.
4. Cell K has no evidence because it was deliberately not run.
5. Nothing here changes the released v0.5.0 package or its documented
   diagnostics.

## Verify

```powershell
cd dev\experiments\tvp_boundary_inference_b2
python -I verify_b2_freeze.py
python -I analyze_b2.py --results results --plan B --seeds seeds.csv --stage S2 --mode check --replay-done
python -I analyze_b2.py --results results --plan B --seeds seeds.csv --stage S2 --mode final --replay-done
```
