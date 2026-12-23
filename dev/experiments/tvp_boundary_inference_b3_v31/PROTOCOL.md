# TVP-AIDS Phase B3: frozen protocol (B3-W/O), v2

**Status: FROZEN v2 = v1 + Amendment A1 (2026-10-27, Orca task
`task_1cbc18b9d8d6`); zero-measurement, no stage authorized.** v1 (below,
unchanged in substance) was stopped in S1 by a driver defect. See
**Amendment A1** before reading the v1 text it supersedes.

**v1 status: FROZEN v1 (2026-10-26, Orca task `task_3c1b16b96d57`).** Derived
from `DECISION.md` (design commit `ff56cac`) after the owner approved
decisions O1-O10 **exactly as recommended there**. Freeze: `FREEZE.sha256`
lists the SHA-256 (UTF-8 text, CR removed) of every frozen file. The freeze
hash is the SHA-256 of `FREEZE.sha256`, computed the same way. Both are
checked by `run_b3.ps1` (PowerShell) and independently by `python -I -B
verify_b3_freeze.py`. The protocol, harness and seed table are committed
locally before any study measurement. Any later change needs a dated
amendment section here and a new freeze hash.

Private, dev-only research. Nothing here changes shipped source, public API,
documentation, examples, tests, package metadata, version, changelog, tags,
the SSLib install or earlier evidence (B0, B1, B2, Q0, D0, P6, Phase C, D5).
**The B2 REDESIGN verdict is final** and B2's S2 data never enter B3's pool.

## Amendment A1 (2026-10-27): v1 stop, supersession and re-freeze

**Status: FROZEN v2, zero-measurement (2026-10-27, Orca task
`task_1cbc18b9d8d6`).** Prepared after the coordinator stop of v1 S1 (task
`task_4135c6d56424`). Nothing is authorized: `AUTHORIZATION.txt` holds no
`AUTHORIZE` line, so `run_b3.ps1` refuses S0 to S4, and cell K is not a
stage. A1 takes effect for measurement only after a fresh, explicit owner
approval of A1 and a committed `AUTHORIZE B3V2 <stage>` line.

**A1.1 The v1 record is final and untouched.** v1 lives in
`../tvp_boundary_inference_b3/` (freeze hash
`b0ed260a28bd9c431161ab428859359f0eafc06e58eb6492df61616d0b2cbf26`, freeze
commit `04a51fc`, S0 passed, S1 STOPPED at commit `8b5774a`; see
`RESULTS_S0.md` and `RESULTS_S1.md` there). It is superseded by this v2
directory for every later measurement and stays byte-for-byte as committed.
`V1_EVIDENCE.sha256` (frozen here) lists the SHA-256 of every git-tracked v1
file: 98 files, including its protocol, freeze, authorization, results,
`STOP.txt` and `run_state.json` (`stopped = true`). `verify_b3_freeze.py`
checks that set and those hashes, checks that v1's own verifier still prints
`B3_FREEZE_OK b0ed260a...`, and checks that v1 is still recorded as stopped.
The v2 preflight's protected-path base is commit `8b5774a`, and only this
directory and `PROJECT_STATUS.md` may change after it, so a run cannot
proceed if v1 (or B0/B1/B2) changed.

**A1.2 The defect fixed.** The v1 driver built the study `moracle`
dependency list as `if ($geq) { @(...) } else { @() }`. In PowerShell the
empty branch yields `$null`, and the main loop tested `work\.fmt` and skipped
every study oracle job (`RESULTS_S1.md`). In v2:

- The list is a typed `[string[]]` initialized to `@()` and filled only for
  G-EQ. `New-Job` throws `plan defect` on a `$null` list or a blank name, so
  a recurrence fails every invocation before anything runs, `-PlanOnly` and
  `-DryRun` included.
- The main loop and the plan listing share one input test
  (`Get-MissingInputs`). It iterates a checked array and never pipes
  `$null`.
- `-PlanOnly` prints each planned job with its dependencies, its
  missing-input count against the results directory, its seeds and its
  oracle mode. It runs, writes and authorizes nothing, so no scope lock
  applies to it.

**A1.3 Skipped planned jobs count (no threshold changed).** v1's analyzer
treated a skipped job as `NOT_RUN`, which its failure budget ignores. v2
adds status `SKIPPED`. It is non-COMPLETE, so it counts in the unchanged
budget: stop at the 17th non-COMPLETE unit per family, or at more than 4 of
200 per family within one stage.

- When a job's inputs are missing, the driver calls `analyze_b3.py --mode
  skip`. That call appends the job to `results/skipped.csv` (job, stage and
  reason) and runs the check, and the driver stops on its exit code. A
  skipped job is never planned again, like a recorded job. A job cannot be
  both run and skipped, or skipped twice.
- A planned unit with no job row and no skip record, before the last
  recorded planned job in driver order (stage, slot, r, then
  `mout`/`mwarp`/`moracle`), is `SKIPPED`. This catches a silent skip even
  without a record.
- When a stage's job loop ends, `--stage-complete` counts every unit of
  that stage still unrecorded as `SKIPPED` before the stage is marked done.
- In S0, every gate job is required, so any skip is a stop.

Applied to the v1 S1 sequence, v2 stops at the fifth skipped study
`moracle` (`oracle family: 5 non-COMPLETE units in stage S1`). The fixtures
test this both through the driver's analyzer CLI and with no skip record.

**A1.4 Fresh namespace and restart.** v2 results go only to
`results/` in this directory. That namespace is fresh: at freeze it holds
only `README.md`, and the verifier enforces this until the first v2 session.
Nothing from v1 (`jobs.csv`, rows, `run_state.json`, clocks or fit counts)
is read, reused or carried over. The tokens are new
(`AUTHORIZE B3V2 <stage>`; v1's `AUTHORIZE B3 <stage>` does not authorize
v2). The full v2 stage sequence applies. S1 requires a passed **v2** S0,
because the driver and analyzer changed and the fresh `run_state.json` has
no S0 record. A later-approved v2 S1 therefore restarts at r = 1 for every
design, and none of v1's 15 recorded S1 jobs or 114 S1 fits are reused. The
v2 ceilings are the approved O5 values, counted from zero in v2: 14,625 fits
and 795 min accumulated over at most four 240-min sessions plus S0. v1's
spent 219 fits and 5.93 min are sunk program cost. They are reported, not
counted against v2, and they do not enter any v2 pool.

**A1.5 What is unchanged.** O1-O10 as approved (section "Owner approval"),
the cell, DGP, statistic, caps, timeouts, stop rules and thresholds, the
final analysis and decision rule, the non-claims, and the seed schedule:
`seeds.csv` and `b3_seeds.py` are byte-identical to v1. No provenance
necessity to change seeds exists, because v1 computed no LR level, p value,
S_W, S_O, Delta or verdict. Every GAUSS file, `DECISION.md`, `budget.*`,
`b3_budget.py`, `b3_diag.py`, `diag/`, `test_b3.py` and `.gitignore` is
byte-identical to v1, and the verifier checks each one. A1 amends only
`PROTOCOL.md` (this section and the text it supersedes), `run_b3.ps1`,
`analyze_b3.py`, `test_analyze_b3.py`, `test_run_b3_guards.ps1` and
`verify_b3_freeze.py`, and adds `V1_EVIDENCE.sha256` to the manifest.
Wherever the v1 sections below say `AUTHORIZE B3 <stage>`, design commit
`ff56cac`, "this task" or `B3_FREEZE_OK`, read `AUTHORIZE B3V2 <stage>`,
base commit `8b5774a`, a future owner-authorized v2 task and
`B3V2_FREEZE_OK`.

**A1.6 Validation at freeze (no GAUSS, no fit, no simulation).** No GAUSS
process, optimized fit, simulation or empirical stage ran for A1, and no
temporary study-mode oracle smoke was needed. The GAUSS templates are
unchanged. Their study-mode oracle path ran in v1's pre-freeze smoke on the
reserve design, and the defect was in driver orchestration only. The
following checks ran:

- `test_analyze_b3.py`: v1's 71 checks unchanged, plus the A1 fixtures.
- `test_run_b3_guards.ps1`: refusals, cell K, the root-cause snippet, and
  `-PlanOnly` for S0-S4 on the real plan builder. Every expected S1-S4
  study `moracle` is planned with an empty non-null dependency list, 0
  missing inputs, oracle mode 1 and CRN boot seeds equal to its `mwarp` and
  to `seeds.csv`. `mwarp` has its `nq_`/`a1_` dependencies, and they resolve
  when present. G-EQ oracle jobs keep their B2 dependencies.
- An uncommitted, reverted dry-run of the state-dependent locks under a
  temporary S0/S1 authorization line.
- A negative control: the v1 form re-injected into a scratch copy fails the
  guards.
- `verify_b3_freeze.py`, `test_b3.py`, the strict SSLib pin, and Stage 6 and
  P5 (the frozen preflight tests).

**A1.7 Owner gate.** The next step is the owner's decision, and none is
taken here. To proceed, the owner (1) approves A1 and this v2 freeze hash
and (2) authorizes **v2 S0 only**: the commit adds `AUTHORIZE B3V2 S0` to
`AUTHORIZATION.txt`, and the run uses 16 jobs, 105 fits and about 3 min
under the unchanged S0 gates. A v2 S1 then needs its own separate, explicit
authorization. S2-S4 and cell K remain locked.

## Owner approval (recorded 2026-10-26)

The owner approved O1-O10 of `DECISION.md` section 7 **exactly as
recommended** and authorized **stage S0 only**. The approval was given in
writing and relayed by the Orca coordinator in the dispatch for task
`task_3c1b16b96d57`. S1, S2, S3, S4 and cell K remain locked and unrun.

| id | decision | approved value (the DECISION.md recommendation) |
|---|---|---|
| O1 | next experiment | B3-W/O: option A with the oracle CRN control |
| O2 | size | D = 4, R = 200 (800 units) |
| O3 | estimands and intervals | S_W, S_O, Delta at 0.05 (0.10 secondary); paired-unit bootstrap, 4,000 resamples, seed 20261103 |
| O4 | decision rule | section 6.3 table, including the NC range [0.0250, 0.0813] and the 2 x alpha upper bound |
| O5 | budgets | 14,625 fits; 795 min accumulated wall; 4 sessions of at most 240 min |
| O6 | staging and authorization | S0..S4, each with an `AUTHORIZE B3 S<k>` line; operational checkpoints only |
| O7 | failure and stop policy | section 6.6 (2% per family, 4-of-200 per stage, one restart per session) |
| O8 | A2 holdout | exploratory secondary analysis only |
| O9 | cell K | remains deferred and locked (`DECISION.md` section 8) |
| O10 | B2 record | B2 REDESIGN stays final; S2 data stay diagnostic only and never enter B3's confirmatory pool |

**Authorization mechanism (O6).** `run_b3.ps1` refuses every stage, S0
included, unless the committed `AUTHORIZATION.txt` in this directory holds
the line `AUTHORIZE B3 <stage>`. The preflight requires a clean tree, so the
line must be committed. At freeze the file holds only `AUTHORIZE B3 S0`.
Each later stage needs a separate, explicit owner authorization and its own
committed line. `AUTHORIZATION.txt` is not in the freeze manifest, so adding a
line does not change the freeze hash.

## Frozen constants

| item | value |
|---|---|
| cell / DGP | cell E only: Phase C designs 1001-1004 (slots 1-4) via Q0's frozen `q0_data.inc`/`q0_design.inc`; `n1 = 2`, tobs 200, oracle `H = 2.5e-5*I`, Phase C true-Q scale 0.01 |
| `q_scale`, floor, alt floor | `0.1*mean(diag(H)) = 2.5e-6`; `1e-12*q_scale`; `1e-10*q_scale` (reoptimized floor arm) |
| Ngamma truth | alpha `1e-7`, gamma exactly 0, beta `1e-6`; initial state `aStar = _convState0(2)` |
| hypothesis | gamma null only (no global-null arm) |
| statistic | B2 unchanged: `LR = max(0, 2(LL_H1 - LL_H0))`, exact-diffuse filter, fixed H, three starts `{0.1, 1, 10} x q_scale`, best-valid rule, `tol = 2e-4`, clipping/violation rule, LR tolerance `4e-4` |
| caps per start | CMLMT `maxIters 500`, `maxTime 2` min |
| outer job timeout | 900 s (replay 600 s), each bounded by the remaining wall ceiling |
| fit ceiling (driver refuses beyond) | **14,625** = 800 x 18 + 4 x 10 x 3 + 5 x 21 |
| wall ceiling (accumulated over sessions) | **795 min** |
| session cap | 240 min; a session that reaches it ends at the next job boundary |
| processes / memory | M = 1 (one replicate per GAUSS process); one GAUSS process at a time under `tests/gauss26_cfg_override`; >= 1 GB free before each job (wait <= 10 min, then stop); 6 GB peak working-set cap (kill and stop) |
| SSLib | `scripts/verify_sslib_pin.ps1 -Strict` in every preflight |

## Harness (DECISION.md 6.1)

The B3 GAUSS files are byte-copies of the frozen B2 harness, renamed `b3_*`.
`verify_b3_freeze.py` checks each copy against its frozen B2 original. The
only permitted differences are the listed include-name substitutions:

| B3 file | frozen B2 original | permitted difference |
|---|---|---|
| `b3_lib.src` | `b2_lib.src` | none (byte-identical; procs keep their `_b2*` names) |
| `b3_cell.inc` | `b2_cell.inc` | none |
| `b3_head.inc` | `b2_head.inc` | none |
| `b3_includes.inc` | `b2_includes.inc` | `#include b2_lib.src` -> `b3_lib.src` |
| `b3_mout.template.e` | `b2_mout.template.e` | `#include b2_includes.inc`/`b2_head.inc` -> `b3_*` |
| `b3_mwarp.template.e` | `b2_mwarp.template.e` | same |

B2 row tags (`B2_FIT`, `B2_SIM`, ...) are kept, so extraction and analysis
rules apply unchanged. Three templates are derived rather than copied:

- `b3_moracle.template.e` is `b3_mwarp.template.e` except for the source of
  the simulation nuisance and initial state. With `__OMODE__ = 1` (study)
  it uses the TRUE Ngamma Q (`qNg`) and `aStar` with the unit's boot streams
  3 and 4 (the CRN), and it needs no input from the outer job. With
  `__OMODE__ = 0` ("theta_hat mode", G-EQ only) it loads theta_hat and a1
  exactly as `mwarp` does.
- `b3_inve.template.e` is B2's INV-E template without the I2 draw (B3 has no
  init_draw stream). It evaluates cid 2 (`aStar - a1`) and cids 3-9 (unit
  shifts) at the three fixed Q.
- `b3_replay.template.e` is B2's replay template without cell K and the
  I2 member. Kind 3 is the oracle draw (`aStar`, `qNg`, boot streams).

`run_b3.ps1` is derived from `run_b2.ps1` (same job runner, memory/process
gates, extraction, preflight pattern, no-rerun rule and wall accounting).
`analyze_b3.py` imports the frozen B2 analyzer's validity rule
(`start_valid` through `arm_endpoint`), `lr_from`, `job_status`, `quantile_ci`
and `ks_distance` **unchanged** rather than copying them. B2's per-start
validity, best-valid, clipping/violation and status rules are therefore
applied by the frozen code itself. The B2 freeze hash
(`0e892a0ac9adcb662542f2a235282a184127383d7d4c3974beb3e9f640b29cfe`) is
re-verified in every preflight.

## Units, jobs and RNG

**Unit r** (design d = slot 1-4, r = 1..200) has three jobs. Each fits both
arms with 3 starts (6 fits). The tag is (cell 1, slot, hyp 2, r, kind):

| job | kind | content | fits |
|---|---|---|---|
| `mout-sD-rR` | 1 | outer y from Ngamma (outer streams 1/2), gamma-null and unrestricted arms; r <= 10 also the reoptimized floor arm (gamma at `1e-10 x q_scale`); frozen smoother at the best null Q, saving theta_hat and a1 (I1) | 6 (+3) |
| `mwarp-sD-rR` | 2 | y* from (theta_hat, a1) with boot streams 3/4; not run if `mout` saved no theta_hat (INVALID) | 6 |
| `moracle-sD-rR` | 3 | oracle y from (true Ngamma Q, aStar) with the **same** boot streams 3/4 as `mwarp` | 6 |

**Seeds:** `seed = 80,000,000 + cell*1,000,000 + slot*100,000 + hyp*10,000 +
stream*1,000 + r`, cell 1, hyp 2, streams 1 outer_state, 2 outer_obs, 3
boot_state, 4 boot_obs. The range is 81,121,001..81,424,200. Seeds are
unique, below 2^31 - 1 and disjoint from every B2 and earlier seed
(`test_b3.py`). One `rndCreateState("mrg32k3a", seed)` per stream and one
fixed-shape `rndn` call (B2 `_b2Draw`); the global `rndseed` is never read
or advanced. The frozen table is `seeds.csv` (800 rows), generated by
`python -I -B b3_seeds.py --write seeds.csv`.
`seeds.csv` SHA-256 `8cabbabd1ce7fe2fc79ffebe1338243cbcffdbf1d0a2c777bf9261d3cd39122a`.
G-EQ uses B2's own frozen `seeds.csv` rows (E, slot 1, hyp 2, r 1..5).
Analysis resampling seed: **20261103**.

## Stage S0 (v1: authorized and passed; v2: locked until authorized, A1.7)

S0 = preflight + measurement + S0 gate evaluation, in one session.

**Preflight (every session, before measurement):**

1. `FREEZE.sha256` matches every frozen file (driver). `verify_b3_freeze.py`
   passes: manifest set and hashes, `seeds.csv` equal to the seed rule and
   to the hash above, copy fidelity of the six B3 copies against the frozen
   B2 originals, and `verify_b2_freeze.py` at the B2 freeze hash.
   `seeds.csv` is byte-equal to a fresh `b3_seeds.py --write`.
2. Reused files equal their own studies' freezes: Q0 `q0_data.inc`,
   `q0_design.inc`; Phase C `conv_lib.src`.
3. Protected paths: every path changed since the design commit `ff56cac`
   (committed or not) lies under this directory or is `PROJECT_STATUS.md`.
   The working tree is clean outside `results/`. B0/B1/B2 are therefore
   unchanged.
4. `scripts/verify_sslib_pin.ps1 -Strict`.
5. `test_analyze_b3.py` (analyzer fixtures: B2's set plus the oracle, CRN,
   NC, decision-rule and bootstrap paths), `test_b3.py` (B3 design checks)
   and `test_run_b3_guards.ps1` (driver scope locks): ALL CHECKS PASSED.
6. Stage 6 `quaidstvpfit_test.e` ALL 30 and P5
   `quaidstvp_loglik_xcheck_test.e` ALL 12 CHECKS PASSED.

**Measurement (the clock starts here), 16 jobs, 105 fits:** `inve-s1`
(INV-E-lite, 0 fits). Then for r = 1..5: `geq-mout-s1-rR` (B2 seeds, floor
arm on, 9 fits), `geq-mwarp-s1-rR` (6) and `geq-moracle-s1-rR` in theta_hat
mode (6). The analyzer runs a check after every job. G-EQ rows are written
to `results/geq/` (work files in `results/work/geq/`), apart from the study
rows, because they reuse B2 tags and seeds.

**S0 gate (analyzer `--mode gate`):**

- **G-EQ (B3 vs B2):** for slot 1, r = 1..5, kinds 1 (`mout`) and 2
  (`mwarp`), every committed B2 `fits.csv`, `fitq.csv` and `sims.csv` value
  (read-only from `../tvp_boundary_inference_b2/results/`) is equal,
  field by field as printed text, to the B3 rerun, except `fits.sec`. GAUSS
  prints 17 significant digits, so equal text means equal doubles
  (bitwise). Row counts must match (9 + 6 fit rows per unit).
- **moracle theta_hat equivalence:** the theta_hat-mode oracle rows equal the
  B3 `mwarp` rows of the same unit, field by field, except `kind` and
  `fits.sec`.
- **INV-E-lite** (0 fits): 10 fresh slot-1 outer datasets (B3 seeds, r =
  1..10, regenerated exactly as `mout` will), with LL at three fixed Q
  (all-floor; Ngamma truth with gamma at the floor; interior Phase C truth)
  for y and y + X c, c in {aStar - a1, 0.1 e_j (j = 1..7)}. That gives
  10 x 3 x 8 = 240 comparisons. **Pass iff all 240 rows are present and
  every `|dLL| <= 1e-7` (finite).** Later stage summaries also report
  whether each dataset equals the study `mout` dataset (sums).
- Exactly the 16 S0 jobs ran, none failed or timed out, and no study unit
  was run. The fit accounting is exactly 105 G-EQ fits. Seeds and design
  are consistent (B3 rule for INV-E-lite, B2 rule for G-EQ). The CRN seed
  check holds on the G-EQ oracle rows. The fit ceiling and the wall ceiling
  are respected.

**S0 stop:** any preflight failure, freeze mismatch, pin failure, G-EQ or
INV-E-lite failure, memory cap or wait, ceiling, seed or design
inconsistency, attempted rerun, or a second host kill in the session. A stop
writes `results/STOP.txt`, runs the partial (operational) analysis and locks
the track. Thresholds are never relaxed. A host-killed S0 may be restarted
once with `-Resume` (documented); a second kill is a stop.

**What a passed S0 licenses:** only asking the owner for an explicit S1
authorization. It is not a calibration, size, p-value, coverage,
identification or speed result.

## Stages S1-S4 (frozen, locked; not run in this task)

| stage | content | jobs | fits |
|---|---|---:|---:|
| S1 | r = 1..50 for every design (`mout` with floor arm for r <= 10) | 600 | 3,720 |
| S2 | r = 51..100 | 600 | 3,600 |
| S3 | r = 101..150 | 600 | 3,600 |
| S4 | r = 151..200, then replay of every simulated dataset (2,400; 4 replay jobs, 0 fits) and the single final analysis | 600 (+4) | 3,600 |

S1 needs a passed S0, and S2-S4 each need the previous stage completed.
Each stage is its own session of at most 240 min. A session that reaches
240 min ends at the next job boundary (exit 5). The stage then continues in
a new session with `-Continue` (same authorization) at the first unrecorded
job. A host kill allows one documented `-Resume` per session; a second kill
in the same session is a stop. Checkpoints use **only operational
quantities**: statuses, fit counts, walls, memory and replay. Before the S4
final analysis no LR level, p value, S_W, S_O or Delta is computed for any
output or decision. The per-session `summary_<stage>.json` and the unit
tables carry statuses, gaps, caps, iterations, walls and floor `|dLR|` only.

**Stop rules (analyzer after every job):**

- Fit ceiling 14,625 (the driver also refuses a job that could pass it) and
  795 min of accumulated wall.
- Failure budget per family (outer, warp, oracle; B2 status taxonomy; LR
  violations count): stop at the 17th non-COMPLETE unit overall (more than
  2% of 800), or at more than 4 of 200 in one family within one stage.
- Floor: the reoptimized floor arm on r <= 10 per design (40 checks). More
  than 2 material results (`|dLR| > 4e-4`; an unevaluable arm counts as
  material) is a stop.
- CRN invariance: every `moracle` `sims` row carries the boot seeds of its
  unit's `mwarp` row, and every dataset carries its frozen seeds.
- Replay: after S4 every simulated dataset is regenerated and compared
  bitwise. Any mismatch, or any unreplayed dataset, is a stop.
- Memory cap or wait, rerun attempt, second host kill in a session.
- (A1.3) A planned job not run is `SKIPPED` and counts in the failure
  budget above: recorded by `--mode skip`, inferred from a gap before the
  last recorded planned job, or left unrecorded at the end of a stage.

## Final analysis (S4 only, evaluated once)

With n_d^W and n_d^O the COMPLETE pool sizes in design d:

```text
p^W_{d,r} = (1 + #{s COMPLETE: LR*_{d,s} >= LR_{d,r}}) / (n_d^W + 1)
p^O_{d,r} = (1 + #{s COMPLETE: LR°_{d,s} >= LR_{d,r}}) / (n_d^O + 1)
S_W(alpha) = sum_d #{r COMPLETE outer: p^W_{d,r} <= alpha} / sum_d n_d
S_O(alpha) = same with p^O;   Delta(alpha) = S_W(alpha) - S_O(alpha)
```

Labels: `warpSizeEstimate`, `oracleWarpSizeEstimate`, `nuisanceEffect`. They
are never labeled `pValue`, size of the test or coverage. Alpha 0.05 is
primary and 0.10 is secondary.

**Intervals:** paired-unit percentile bootstrap. Units r (all 200 planned
units per design, with their statuses) are resampled with replacement
within design, keeping (LR, LR*, LR°) together. Pools, p-values, S_W, S_O
and Delta are recomputed. B = 4,000 resamples come from one
`random.Random(20261103)` stream. The 95% interval is the
(floor(0.025 B) + 1)-th and ceil(0.975 B)-th order statistics, i.e. the
101st and 3,900th.

**Decision rule (alpha 0.05), applied in this order:**

| verdict | condition |
|---|---|
| NC_FAIL | S_O point estimate outside [0.0250, 0.0813] |
| ANTI | S_W lower bound > 0.05, or S_W upper bound > 0.10 |
| CONSERVATIVE | S_W upper bound < 0.05 and Delta upper bound < 0 |
| NOMINAL | S_W interval contains 0.05 (and upper bound <= 0.10) |
| INCONCLUSIVE | anything else |

Consequences are as in `DECISION.md` 6.3. A verdict is given only if S4
finished with no stop, every planned unit run and every dataset replayed
exactly. Otherwise the analysis is written without a verdict. A stop before
S4 writes the operational summary only. R is never extended or reduced
automatically. An NC_FAIL verdict is a defect finding, not a calibration
result.

**Secondary (exploratory, never verdict-setting):** alpha 0.10; per-design
S_W, S_O and Delta with bootstrap intervals; quantiles (0.5, 0.9, 0.95, 0.99)
and KS (with p) of the outer, W and O laws, per design and pooled; the
`DECISION.md` 3.2 boundary stratification on fresh data (a warp unit is on
the boundary if any alpha/beta element of its theta_hat is below
`1e-9 x q_scale`; exceedance of the design's outer q95; Fisher two-sided
p); the A2 holdout. For A2, odd r is the training split and even r the
validation split, with pools built within each split. alpha' is the largest
of {0.05, ..., 0.10} with training S_W(alpha') <= 0.05. Validation
S_W(alpha') gets a paired-unit bootstrap interval (4,000 resamples,
continuing the same random stream after the main bootstrap).

## Implementation rulings fixed at freeze

1. **NC range literal.** The approved range is [0.0250, 0.0813] (O4). The
   unrounded simulated quantile in `budget.json` is 0.08125. The approved
   rounded literal is frozen.
2. **G-EQ separation.** G-EQ reruns B2 tags (cell 1, slot 1, hyp 2, r 1..5)
   with B2 seeds. Its rows and work files are kept in `results/geq/` and
   `results/work/geq/`, so they can never be confused with the study units
   of the same tag. Their 105 fits count toward the 14,625 ceiling.
3. **INV-E-lite** omits B2's I2-draw shift (cid 1), because B3 has no
   init_draw stream (240 comparisons, not 270).
4. **Replay jobs** (4, after S4, 0 fits) are outside the 2,416-job count of
   `DECISION.md` 6.4, as in B2. Their wall counts toward the 795-min ceiling.
5. **Analyzer reuse.** B2's frozen classification primitives are imported,
   not copied (see Harness). `b3_diag.py` supplies `fisher_two_sided` and
   `ks_pvalue` for the secondaries.
6. **Wall clock.** Accumulated over sessions from each session's measurement
   start (after preflight), job walls plus driver time. Every job's outer
   timeout is `min(frozen timeout, remaining)`. The session clock counts
   separately for the 240-min cap and survives a `-Resume`.

## Outputs (`results/`)

Driver-extracted: `fits.csv`, `fitstarts.csv`, `fitq.csv`, `sims.csv`,
`init.csv`, `nullq.csv`, `invsim.csv`, `inve.csv`, `replay.csv`, `design.csv`,
`jobs.csv`, `skipped.csv` (A1), `preflight.csv`, `run_log.txt`, `run_state.json`, `STOP.txt` (if
any), `geq/*.csv` (S0), `gen/*.e`, `logs/*.log`. Analyzer: `summary_<stage>.json`
for each stage; `geq.csv` and `geq_units.csv` (S0); `outer.csv`, `warp.csv`,
`oracle.csv` and `floor.csv` for S1-S4, with LR columns in S4 only; and,
in S4 only, `estimands.csv`, `per_design.csv`, `law.csv`, `boundary.csv`
and `verdict.json`. Kept locally and gitignored: `results/work/` (binary
datasets).

## Non-claims

B3 makes **no** public p-value, size, power, coverage, identification,
calibration or speed claim, and establishes no supported Q-inference API.
Everything is conditional on fixed Z, oracle H, `n1 = 2`, tobs 200, the four
Phase C designs, the near-zero floor statistic, the warp-speed
approximation and this machine's timings. S0 evidence is gate evidence only.

## Pre-freeze development (non-study data only)

Before the freeze, the harness was exercised only by Python fixtures and by
one GAUSS smoke on the reserve design 1101 (slot 9, B3 seed rule slot 9, r
1; results in the session scratchpad outside the repository; 2026-10-26).
The smoke ran INV-E-lite (24 comparisons, max `|dLL|` 1.4e-12), `mout`
with floor arm (9 fits), `mwarp` (6), `moracle` study mode (6), replay of
kinds 1-3 (3/3 exact) and `moracle` theta_hat mode (6). The theta_hat-mode
`sims` and fit rows equaled the `mwarp` rows except kind and seconds. All
27 fits returned rc 0. Walls: INV-E-lite 2.9 s, `mout` 12.4 s, `mwarp`
11.0 s, `moracle` 8.6-10.9 s, replay 1.3 s. No study design seed (1001-1004)
was simulated or fitted by B3 before the freeze, and no LR level was
inspected. No setting was chosen or changed in response to a smoke value.

## Running

```powershell
python -I -B verify_b3_freeze.py                       # B3V2_FREEZE_OK <hash> ...
powershell -ExecutionPolicy Bypass -File .\run_b3.ps1 -Stage S1 -PlanOnly   # inspection; runs nothing
powershell -ExecutionPolicy Bypass -File .\run_b3.ps1 -Stage S0 -DryRun     # refused until authorized
powershell -ExecutionPolicy Bypass -File .\run_b3.ps1 -Stage S0             # only after AUTHORIZE B3V2 S0
```
