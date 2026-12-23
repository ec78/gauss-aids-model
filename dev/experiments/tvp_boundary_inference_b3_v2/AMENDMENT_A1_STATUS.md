# TVP-AIDS Phase B3, protocol v2: Amendment A1 status (frozen, zero-measurement)

_Recorded 2026-10-27, Orca task `task_1cbc18b9d8d6`. Private dev-only. This
is a protocol amendment and re-freeze only. No GAUSS study job, optimized
study fit, simulation, empirical S0-S4 stage or cell K ran, and no LR level,
p value, S_W, S_O, Delta, size, calibration, inference or speed quantity was
computed, inspected or claimed._

## Freeze

| item | value |
|---|---|
| v2 freeze hash (SHA-256 of `FREEZE.sha256`, CR removed) | `865a5ff246da5892c8f5fe50ff901f938077420a8dea3c8bd546392c2561983f` |
| frozen files | 24 (v1's 23 plus `V1_EVIDENCE.sha256`) |
| `python -I -B verify_b3_freeze.py` | `B3V2_FREEZE_OK 865a5ff2... files=24 seeds=800 copies=6 same_as_v1=23 v1_evidence=98 v1_freeze=b0ed260a28bd b2_freeze=0e892a0ac9ad` |
| v1 freeze (unchanged) | `b0ed260a28bd9c431161ab428859359f0eafc06e58eb6492df61616d0b2cbf26`; v1's own verifier prints `B3_FREEZE_OK` at it |
| v1 evidence | `V1_EVIDENCE.sha256`: 98 git-tracked v1 files (SHA-256 of that manifest `148a353d...`); `git diff 8b5774a -- dev/experiments/tvp_boundary_inference_b3` is empty |
| seed schedule | `seeds.csv` `8cabbabd...` and `b3_seeds.py` byte-identical to v1 (no provenance reason to change) |
| authorization | `AUTHORIZATION.txt` holds no `AUTHORIZE` line: S0-S4 refused, K not a stage |
| results namespace | `results/` holds only `README.md` (fresh; verifier-enforced until the first v2 session) |

`PROTOCOL.md`, section "Amendment A1", is the authoritative text: the v1 stop
and supersession, the defect fix, the skip accounting, the fresh namespace
and restart rule, what is unchanged, and the owner gate.

## Changes (A1 amends 6 files; everything else is byte-identical to v1)

- `run_b3.ps1`: study `moracle` dependencies are a typed empty
  `[string[]]`, not `$null`. `New-Job` throws `plan defect` on a null or
  blank dependency list. A shared `Get-MissingInputs` serves both the main
  loop and the plan listing. A skip is recorded through `analyze_b3.py --mode
  skip`, and the driver stops on its exit code. Recorded skips are never
  planned again. `--stage-complete` runs before a stage is marked done.
  `-PlanOnly` is inspection only. The changes also bring the token
  `AUTHORIZE B3V2`, `B3V2_REFUSED`, protected-path base `8b5774a` (allowed:
  this directory and `PROJECT_STATUS.md`) and the `B3V2_FREEZE_OK` preflight
  marker.
- `analyze_b3.py`: adds status `SKIPPED` and the `skipped.csv` table. It
  stops when a job is both run and skipped, or skipped twice. It infers an
  unrecorded gap from driver order, and `--stage-complete` counts the
  stage's unrecorded tail. Any S0 skip is a stop. Failure-budget thresholds
  are unchanged: the 17th per family, or more than 4 of 200 per family and
  stage.
- `test_analyze_b3.py`, `test_run_b3_guards.ps1`, `verify_b3_freeze.py`:
  the coverage and the checks listed below.
- `PROTOCOL.md`: the v2 status header, Amendment A1, the S0 heading, the
  stop-rule bullet, outputs and running.

## Validation (all run at the frozen state)

| check | result |
|---|---|
| `test_analyze_b3.py` | ALL 94 CHECKS PASSED (v1's 71 unchanged + 23 A1) |
| `test_run_b3_guards.ps1` (zero authorization) | ALL 31 CHECKS PASSED |
| `test_run_b3_guards.ps1` with a temporary, uncommitted `AUTHORIZE B3V2 S0`/`S1` (dry runs only; reverted) | ALL 40 CHECKS PASSED; authorized S1 still refused (needs a passed v2 S0) |
| negative control: v1 if/else form re-injected into a scratch copy outside the repository | 19 guard checks FAIL (`plan defect: moracle-s1-r1 has a null dependency list`); copy deleted |
| `test_b3.py` | ALL 30 CHECKS PASSED (B0/B1/B2 unchanged vs HEAD) |
| `scripts/verify_sslib_pin.ps1 -Strict` | PASS (`a32885be`, 10 files, version 2.1.2) |
| Stage 6 `quaidstvpfit_test.e` / P5 `quaidstvp_loglik_xcheck_test.e` | ALL 30 CHECKS PASSED / ALL 12 CHECKS PASSED (tgauss under `tests/gauss26_cfg_override`) |
| `git diff --check`; protected diff since `8b5774a` | clean; only `dev/experiments/tvp_boundary_inference_b3_v2/` and `PROJECT_STATUS.md` |

A1-relevant fixture coverage:

- **Non-null empty dependencies.** The root-cause snippet shows that the v1
  form yields `$null` and the v2 form an empty `string[]`. `-PlanOnly` uses
  the real plan builder: every study `moracle` has `needs=-` and
  `missing=0`. Under v1 this was 1.
- **Every expected moracle.** S1, S2, S3 and S4 each plan exactly 200
  `moracle-sD-rR` jobs (600 jobs per stage, 3,720 or 3,600 fits, plan total
  14,625).
- **CRN and dependency linkage.** Each oracle has oracle mode 1, 6 fits,
  and seeds equal to its `mwarp` and to the `seeds.csv` boot streams.
  `mwarp` needs `nq_`/`a1_` of its outer job, with 2 missing before it runs
  and 0 once the files exist. G-EQ oracles keep their B2 dependencies, mode
  0 and B2 seeds. `-PlanOnly` writes nothing.
- **Skipped jobs trip thresholds.** The v1 S1 sequence was replayed through
  the CLI the driver calls. Four oracle skips continue, and the 5th stops
  with `oracle family: 5 non-COMPLETE units in stage S1`. The same stop
  happens with no skip record, by inference. `--stage-complete` stops on 5
  unrecorded tail jobs. A double skip, a skip of a job that ran, an
  unplanned id and any S0 skip are all refused. The final summary counts
  `SKIPPED` per family and stage.
- **Later-stage refusal.** S0-S4 are refused without a `B3V2` line, the v1
  token does not authorize, `-Stage K` fails parameter validation, and an
  authorized S1 still needs a passed v2 S0.

**Temporary smoke:** none. No GAUSS study-mode oracle smoke was needed or
run. The fix is driver orchestration, and the GAUSS templates are unchanged
and were smoke-tested on the reserve design before the v1 freeze. Stage 6
and P5 are the repository's standing regression tests (preflight gates), not
study fits.

## Risks and notes

- v2 ceilings start from zero in v2 (14,625 fits, 795 min). v1's 219 fits
  and 5.93 min are reported as sunk cost and are not counted. This is A1.4,
  for owner ratification with A1.
- A v2 S0 re-runs the S0 gates (G-EQ on B2 seeds; INV-E-lite LL evaluations
  on the study slot-1 r1..10 outer datasets, as in v1). v2 S1 re-simulates
  the datasets v1 already simulated for slot 1 r1..8 from identical seeds.
  This is by design, since the seed schedule is preserved, and v1 recorded
  only operational quantities for them.
- The gap-inference rule assumes the driver's plan order. A driver that
  reorders jobs would need a new amendment.

## Exact next owner decision

Approve Amendment A1 and v2 freeze hash `865a5ff2...` (including the A1.4
budget/namespace ruling), and authorize **v2 S0 only**. That authorization is
a commit adding `AUTHORIZE B3V2 S0` to `AUTHORIZATION.txt`, which allows 16
jobs, 105 fits and about 3 min. A v2 S1 needs a separate explicit
authorization after S0 passes. S2-S4 and cell K stay locked. The alternative
is to decline, which leaves B3 stopped with the B2 REDESIGN verdict final.
