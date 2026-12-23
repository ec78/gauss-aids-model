# TVP-AIDS Phase B3 (B3-W/O): Stage S0 results (gates only)

_Measured 2026-10-26 under the frozen protocol (`PROTOCOL.md`, freeze hash
`b0ed260a28bd9c431161ab428859359f0eafc06e58eb6492df61616d0b2cbf26`, freeze
commit `04a51fc`, measurement HEAD `04a51fc`, Orca task `task_3c1b16b96d57`).
Private dev-only gate evidence. No p-value, size, coverage, calibration,
identification or speed claim is made or implied. S0 computes no LR level,
p value, S_W, S_O or Delta._

## Verdict

**S0 PASSED.** Every preflight gate passed. G-EQ reproduced the committed B2
rows bitwise (30/30 table comparisons). The theta_hat-mode oracle equaled
the warp rows (15/15). INV-E-lite passed (240/240, max `|dLL|` 4.1e-12). All
105 planned S0 fits were attempted and completed, and no stop rule fired.
There is no `STOP.txt`, no restart and no session cap.

Under the protocol this licenses only asking the owner for an explicit
**S1 authorization**. S1, S2, S3, S4 and cell K remain unrun and locked:
`AUTHORIZATION.txt` holds only `AUTHORIZE B3 S0`, and `run_b3.ps1` refuses
the other stages, as the driver guard fixtures confirm.

## Preflight (`results/preflight.csv`)

| gate | result |
|---|---|
| frozen hashes (driver, 23 files) and `verify_b3_freeze.py` (manifest, 800 seed rows, 6 byte-copies vs frozen B2 originals, B2 freeze `0e892a0a...` re-verified) | pass |
| reused Q0 `q0_data.inc`/`q0_design.inc` and Phase C `conv_lib.src` vs their freezes | pass |
| `seeds.csv` equal to a fresh `b3_seeds.py --write` | pass |
| protected paths: changes since `ff56cac` only under the B3 directory or `PROJECT_STATUS.md`; tree clean; B0/B1/B2 unchanged | pass |
| `verify_sslib_pin.ps1 -Strict` | pass (pinned commit `a32885be`, 10 files, version 2.1.2) |
| `test_analyze_b3.py` (analyzer fixtures, including the oracle, CRN, NC, decision-rule and bootstrap paths) | 71/71 |
| `test_b3.py` (B3 design checks) | 30/30 |
| `test_run_b3_guards.ps1` (driver scope locks) | 15/15 |
| Stage 6 `quaidstvpfit_test.e` / P5 `quaidstvp_loglik_xcheck_test.e` | 30/30, 12/12 |

## S0 gates (slot 1, design seed 1001)

| gate | comparisons | result | threshold |
|---|---|---|---|
| **G-EQ** B3 rerun vs committed B2 rows: `mout` (9 fits, floor arm on) and `mwarp` (6), r = 1..5, B2 seeds | 30 table comparisons (`fits`, `fitq`, `sims` x 2 kinds x 5 units; 75 fit rows, 75 Q rows, 10 dataset rows) | **30/30 equal** as printed text (17 significant digits) | bitwise, `fits.sec` excluded |
| **moracle theta_hat mode** vs B3 `mwarp`, same unit | 15 (`fits`, `fitq`, `sims` x 5) | **15/15 equal** | bitwise, `kind` and `fits.sec` excluded |
| **INV-E-lite**: LL at 3 fixed Q for y vs y + X c (aStar - a1 and 7 unit shifts), 10 fresh B3 slot-1 outer datasets | 240/240 rows, 10/10 datasets | max `|dLL|` **4.1e-12** | 1e-7 |
| CRN seed check (G-EQ oracle rows carry their warp draw's boot seeds) | 5 pairs | pass | exact |
| seeds/design consistency (B3 rule for INV-E-lite, B2 rule for G-EQ; one design row set) | all rows | pass | exact |

All 15 G-EQ unit members (5 outer, 5 warp, 5 oracle) are COMPLETE under
B2's rules. There is no capped start, no clipped LR and no LR violation.
The largest valid-start LL gap is 4.0e-11, against `tol` 2e-4. Iterations
per member range from 69 to 121. Per-member values are in
`results/geq_units.csv` and `results/geq.csv`, and raw rows in
`results/geq/*.csv`, `results/inve.csv` and `results/invsim.csv`.

The harness therefore reproduces B2 exactly. B3's `mout`/`mwarp` reruns are
bit-identical to the frozen B2 evidence. The new `moracle` template differs
from `mwarp` only in its nuisance/initial-state source. With the oracle
inputs it consumes the same CRN streams. F1 (initial-state invariance of
the exact-diffuse LL with fixed Z) holds at round-off level on fresh B3
outer data.

## Accounting

| quantity | value | limit |
|---|---|---|
| fits attempted / completed | 105 / 105 (G-EQ only; 0 study fits) | S0 105; overall 14,625 |
| GAUSS jobs | 16 (1 INV-E-lite + 15 G-EQ), all done, 0 errors, 0 timeouts | S0 16 |
| accumulated wall | **2.90 min** (measurement clock) | 795 min |
| session wall | 2.90 min measurement; about 5.5 min including preflight (15:14:41-15:20:08) | 240 min |
| peak working set | 46 MB max per job | 6,144 MB |
| free memory at job start | 2.27-2.31 GB | >= 1 GB |
| GAUSS processes | one at a time; no other GAUSS process at any gate | 1 |
| restarts / host kills | 0 / 0 | at most 1 per session |
| remaining after S0 | 14,520 fits; 792.1 min | |

Mean (max) job walls: INV-E-lite 2.6 s; G-EQ `mout` with floor arm 13.1
(15.0) s; `mwarp` 9.8 (11.8) s; `moracle` 10.2 (11.8) s. These are this
machine's timings, not a speed claim.

**Note on the run (no restart).** The bash wrapper that launched the driver
returned early while the driver process (PID 38472) was still in preflight.
The driver itself was never interrupted. It ran to completion in one
session, and `run_state.json` records `restarts = 0`. No job was rerun.

## Scope confirmation

- Run: S0 only (preflight, INV-E-lite, G-EQ). No study unit (designs
  1001-1004 with B3 seeds) was fitted. The study `fits`/`sims` tables in
  `results/` are empty, and the S0 gate checks this.
- Not run: S1, S2, S3, S4, cell K, replay, the full B3 analysis, any p
  value, S_W, S_O, Delta, calibration verdict or performance study.
- No change to shipped source, API, public docs/examples/tests, package
  metadata, version or changelog, or to any B0/B1/B2 file or evidence.
- The B2 REDESIGN verdict remains final.

## Limitations

1. G-EQ covers design slot 1, r = 1..5. Equality there, plus byte-identical
   GAUSS code, is the fidelity argument for the other designs.
2. INV-E-lite covers slot 1 and the gamma-null truth only, without B2's I2
   draw direction (B3 has no init_draw stream). The `aStar - a1` and unit
   shifts span every state direction.
3. The study-mode `moracle` (true nuisance) was exercised only in the
   pre-freeze reserve-design smoke, not on study data. Its first study use
   would be S1, if authorized.
