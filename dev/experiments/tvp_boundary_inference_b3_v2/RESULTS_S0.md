# TVP-AIDS Phase B3, protocol v2 (B3-W/O): Stage S0 results (gates only)

_Measured 2026-10-27 under the frozen v2 protocol (`PROTOCOL.md` = v1 +
Amendment A1, freeze hash
`865a5ff246da5892c8f5fe50ff901f938077420a8dea3c8bd546392c2561983f`, freeze
commit `02f3dba`, authorization commit `ab806f4` = measurement HEAD, Orca
task `task_5a0cd1fdeb05`). Private dev-only gate evidence. No p value,
size, coverage, calibration, identification or speed claim is made or
implied. S0 computes no LR level, p value, S_W, S_O or Delta._

## Verdict

**v2 S0 PASSED.** Every preflight gate passed. G-EQ reproduced the
committed B2 rows bitwise (30/30 table comparisons). The theta_hat-mode
oracle equaled the warp rows (15/15). INV-E-lite passed (240/240, max
`|dLL|` 4.09e-12). All 16 planned jobs ran, and all 105 planned fits were
attempted and completed. No job was skipped, no stop rule fired, and no job
was rerun. There is no `STOP.txt`, no `skipped.csv`, no restart and no
session cap.

The analyzer gate line was `B3_S0_GATES_PASS inv_e_lite_max_abs_dll=4.093e-12
inv_e_lite_rows=240 geq_equal=45/45 geq_fits=105 crn_pairs=5`.
`run_state.json` records `s0_passed = true`, `stages_done = [S0]`,
`restarts = 0` and `stopped = false`.

Under the protocol (A1.7) this licenses only asking the owner for an
explicit, separate **v2 S1 authorization**. S1, S2, S3, S4 and cell K remain
unrun and locked. `AUTHORIZATION.txt` holds only `AUTHORIZE B3V2 S0`.

## Authorization (pre-run commit `ab806f4`)

`AUTHORIZATION.txt` was changed from the zero-authorization comment block to
exactly the single line `AUTHORIZE B3V2 S0`. It was committed on its own
before any empirical job. The file is outside the freeze manifest, so the
freeze hash is unchanged. Refusals were checked before the commit and
again after the run:

| invocation | before the run | after the run |
|---|---|---|
| `run_b3.ps1 -Stage S0 -DryRun` | plans 16 jobs / 105 fit starts (plan total 14,625) | `B3V2_REFUSED stage S0 already completed` (exit 4) |
| `-Stage S1` / `S2` / `S3` / `S4 -DryRun` | `B3V2_REFUSED ... requires the line 'AUTHORIZE B3V2 S<k>'` (exit 4) | same (exit 4) |
| `-Stage K` | fails `ValidateSet` parameter validation (not a stage) | unchanged |

The preflight's own `test_run_b3_guards.ps1` run (40/40 under the committed
S0 line) also asserts S1-S4 refused and K not runnable.

## Preflight

The gates were run twice. They ran standalone before the launch, and then
again inside the driver's own preflight (`results/preflight.csv`, 06:17:57
to 06:21:04).

| gate | standalone | driver preflight |
|---|---|---|
| frozen hashes (driver, 24 files); freeze hash `865a5ff2...` | n/a | pass |
| `verify_b3_freeze.py` (manifest, 800 seeds, 6 copies vs frozen B2, 23 files same as v1, 98 v1 evidence files, v1 freeze `b0ed260a...`, B2 freeze `0e892a0a...`) | `B3V2_FREEZE_OK` | `B3V2_FREEZE_OK` |
| v1's own verifier | `B3_FREEZE_OK b0ed260a...` | (checked inside `verify_b3_freeze.py`) |
| reused Q0 `q0_data.inc`/`q0_design.inc`, Phase C `conv_lib.src` | n/a | pass |
| `seeds.csv` equals a fresh `b3_seeds.py --write` | n/a | pass |
| protected paths: changes since `8b5774a` only under this directory or `PROJECT_STATUS.md`; clean tree | pass (no path outside) | pass (HEAD `ab806f4`) |
| `verify_sslib_pin.ps1 -Strict` | PASS (`a32885be`, 10 files, 2.1.2) | PASS |
| `test_analyze_b3.py` | 94/94 | 94/94 |
| `test_b3.py` | 30/30 | 30/30 |
| `test_run_b3_guards.ps1` (S0 line committed) | 40/40 | 40/40 |
| Stage 6 `quaidstvpfit_test.e` | 30/30 (3.7 s) | 30/30 (4.47 s, 44 MB) |
| P5 `quaidstvp_loglik_xcheck_test.e` | 12/12 (1.1 s) | 12/12 (1.3 s, 40 MB) |

## S0 gates (slot 1, design seed 1001)

| gate | comparisons | result | threshold |
|---|---|---|---|
| **G-EQ** B3 v2 rerun vs committed B2 rows: `mout` (9 fits, floor arm on) and `mwarp` (6), r = 1..5, B2 seeds | 30 table comparisons (`fits`, `fitq`, `sims` x 2 kinds x 5 units; 75 fit rows, 75 Q rows, 10 dataset rows) | **30/30 equal** as printed text (17 significant digits) | bitwise, `fits.sec` excluded |
| **moracle theta_hat mode** vs B3 v2 `mwarp`, same unit | 15 (`fits`, `fitq`, `sims` x 5) | **15/15 equal** | bitwise, `kind` and `fits.sec` excluded |
| **INV-E-lite**: LL at 3 fixed Q for y vs y + X c (aStar - a1 and 7 unit shifts), 10 fresh B3 slot-1 outer datasets | 240/240 rows, 10/10 datasets, 0 failures | max `|dLL|` **4.09e-12** | 1e-7, finite |
| CRN seed check (G-EQ oracle rows carry their warp draw's boot seeds) | 5 pairs | pass | exact |
| seeds/design consistency (B3 rule for INV-E-lite, B2 rule for G-EQ) | all rows | pass | exact |
| no study unit run | study `fits.csv`/`sims.csv` header-only | pass | exact |

All 15 G-EQ unit members (5 outer, 5 warp, 5 oracle) are COMPLETE under
B2's rules. There is no capped start, no clipped LR, no LR violation and no
SKIPPED unit. The largest valid-start LL gap is 3.96e-11, against `tol`
2e-4. Iterations per member range from 69 to 121. Per-member values are in
`results/geq_units.csv` and `results/geq.csv`. Raw rows are in
`results/geq/*.csv`, `results/inve.csv` and `results/invsim.csv`.

**Supplementary consistency check (not a protocol gate).** The v2 S0 rows
were also compared with v1's committed S0 rows
(`../tvp_boundary_inference_b3/results/`, read-only). Every G-EQ table
(`fits`, `fitq`, `fitstarts` with 105 rows each, `sims` 15, `nullq` 5,
`init` 5, `design` 15) is equal field by field, excluding wall seconds.
`inve.csv` (240 rows) and `invsim.csv` (10) are fully equal. The v1 to v2
driver/analyzer amendment therefore changed no S0 numerical output.

## Accounting

| quantity | value | limit |
|---|---|---|
| GAUSS jobs | **16** (1 INV-E-lite + 5 `geq-mout` + 5 `geq-mwarp` + 5 `geq-moracle`), all `done`, 0 GAUSS errors, 0 timeouts, 0 budget kills, 0 memory kills, 0 skipped | S0 16 |
| fits attempted / completed | **105 / 105** (G-EQ 5 x 21; 0 study fits) | S0 105; v2 overall 14,625 |
| accumulated wall (measurement clock) | **5.76 min** | 795 min |
| session wall | 5.76 min measurement; about 8.9 min including preflight (06:17:57-06:26:51) | 240 min |
| sum of GAUSS job walls | 163.6 s (2.73 min) | |
| peak working set | 46 MB max per job (INV-E-lite 43 MB) | 6,144 MB |
| free memory at job start | 1.96-2.72 GB | >= 1 GB |
| GAUSS processes | one tgauss job at a time (driver-enforced) | 1 |
| restarts / host kills / reruns | 0 / 0 / 0 | at most 1 restart per session; reruns never |
| remaining v2 budget after S0 | 14,520 fits; 789.2 min | |

Mean (max) job walls: INV-E-lite 2.52 s; `geq-mout` with floor arm 13.0
(16.3) s; `geq-mwarp` 9.6 (11.9) s; `geq-moracle` 9.6 (11.0) s. These are
this machine's timings, not a speed claim.

**Wall-clock note.** The measurement clock (5.76 min) is about 2.9 min
above v1's S0 (2.90 min), even though the summed job walls are similar.
The excess is driver time between jobs. A GAUSS 26.1 GUI process
(`gauss.exe`, PID 16204) was already open on the host before this session
started. It was idle when checked before launch (0 CPU over 3 s), so the
driver's other-GAUSS gate admitted every job. The gate's CPU probe takes
3 s each time it runs while such a process exists, which adds about 3 s to
every job boundary. Three boundaries took longer, and their lengths
(about 21 s, 21 s and 95 s, before `geq-mout-s1-r4`, `geq-moracle-s1-r4` and
`geq-mwarp-s1-r5`) are multiples of one gate wait cycle (3 s probe + 15 s
sleep + 3 s). Free memory never fell below 1.96 GB, so the most likely
trigger is brief CPU use by that GUI. The driver does not log gate waits,
so this cause is inferred from timing and code, not observed. The gate
behaved as frozen: it waited instead of running two GAUSS processes, and it
never reached the 600-s wait stop. No threshold was involved.

## Integrity after the run

| check | result |
|---|---|
| `verify_b3_freeze.py` (v2) | `B3V2_FREEZE_OK 865a5ff2...` (same line as before) |
| v1 verifier | `B3_FREEZE_OK b0ed260a...` |
| v1 evidence pins (`V1_EVIDENCE.sha256`, 98 files) | pass (inside the v2 verifier) |
| `verify_sslib_pin.ps1 -Strict` | PASS (`a32885be`) |
| paths changed since `8b5774a` outside this directory / `PROJECT_STATUS.md` | none; no diff in B0/B1/B2, v1, `src/`, `docs/`, `examples/`, `tests/`, `package.json`, `CHANGELOG.md` |
| `git diff --check` | clean |

Committed evidence follows v1's convention: the results CSVs, `run_log.txt`,
`run_state.json`, `preflight.csv`, `summary_S0.json`, `geq/` and `gen/`.
Per-job logs (`*.log`) and `results/work/` (binary datasets) stay local and
gitignored.

## Scope confirmation

- Run: v2 S0 only (preflight, INV-E-lite, G-EQ), in one driver invocation
  and one session. No study unit (designs 1001-1004 with B3 seeds) was
  fitted or simulated beyond INV-E-lite's 10 slot-1 outer datasets, which
  are evaluated for LL only.
- Not run: S1, S2, S3, S4, cell K, replay, the final B3 analysis, any LR
  level, p value, S_W, S_O, Delta, verdict, calibration or performance work.
- No change to frozen files (`PROTOCOL.md`, `FREEZE.sha256`, seeds, harness,
  analyzer, driver), v1, B0/B1/B2, shipped source/API, public
  docs/examples/tests, package metadata, version or changelog. No push,
  merge, tag or publication.
- The B2 REDESIGN verdict remains final.

## Limitations

1. G-EQ covers design slot 1, r = 1..5. Equality there, plus byte-identical
   GAUSS code, is the fidelity argument for the other designs.
2. INV-E-lite covers slot 1 and the gamma-null truth only, without B2's I2
   draw direction.
3. The A1 fix (study `moracle` dependencies) is not exercised by S0: G-EQ
   oracles run in theta_hat mode with B2 dependencies. The study-mode
   `moracle` path's first study use would be v2 S1, if it is authorized. It
   is covered so far by the `-PlanOnly` guard fixtures and v1's reserve-design
   smoke.
