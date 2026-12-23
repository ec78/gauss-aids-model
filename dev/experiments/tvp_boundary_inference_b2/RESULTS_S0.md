# TVP-AIDS Phase B2: Stage S0 results (gates only)

_Measured 2026-10-23 under the frozen protocol (`PROTOCOL.md`, freeze hash
`0e892a0ac9adcb662542f2a235282a184127383d7d4c3974beb3e9f640b29cfe`, freeze
commit `c634f2c`, measurement HEAD `c634f2c`, Orca task
`task_10659cf7524f`). Private dev-only gate evidence. No p-value, size,
coverage, identification or speed claim is made or implied; S0 computes no
LR level, p value or rejection rate._

## Verdict

**S0 PASSED.** Every preflight gate passed, INV-E and INV-F passed, all 50
simulated datasets replayed byte-identically, no stop rule fired, and all 270
planned S0 fits (6,390 E ceiling) were attempted and returned `retcode 0`. E
wall clock used: 11.04 of 360 minutes. Under the protocol this licenses only
asking the owner for an explicit **S1 authorization**. S1, S2 and cell K
remain unrun and locked (`run_b2.ps1` refuses them without a committed
`AUTHORIZATION.txt` line).

## Preflight (`results/preflight.csv`, `results/gates.csv`)

| gate | result |
|---|---|
| frozen hashes (driver) and `verify_b2_freeze.py` (26 files, 802 seed rows) | pass, freeze hash as above |
| reused Q0 `q0_data.inc`/`q0_design.inc`, Phase C `conv_lib.src`, B1 `b1_lib.src` vs their freezes | pass |
| `seeds.csv` = fresh `b2_budget.py --plan B --write-seeds` | pass |
| protected paths: changes since `16acfa0` only under the B2 directory; tree clean | pass |
| `verify_sslib_pin.ps1 -Strict` | pass (pinned commit `a32885be`) |
| `test_analyze_b2.py` / `test_b2_budget.py` / `test_run_b2_guards.ps1` | 21/21, 15/15, 14/14 |
| Stage 6 `quaidstvpfit_test.e` / P5 `quaidstvp_loglik_xcheck_test.e` | 30/30, 12/12 |
| `b2_gates.e` G1-G6 (B1 gates on the copied harness), G7 copy fidelity vs B1, G8 I2 draw/shift helpers | all pass; G1-G2, G4-G5, G7 differences exactly 0 |

## Invariance gates (slot 1, design seed 1001)

| gate | comparisons | result | threshold |
|---|---|---|---|
| INV-E: LL at 3 fixed Q for y vs y + X c (9 shifts), 10 datasets per hypothesis | 540/540 rows; 20/20 I2 draws; 20/20 datasets equal to the outer jobs' | max `|dLL|` **7.7e-12** | 1e-7 |
| INV-F: I2 member vs I1 member, common random numbers | 20 pairs (10 global outer, 10 gamma warp), all COMPLETE/COMPLETE | max `|LR_I2 - LR_I1|` **1.0e-11** | 4e-4 |

F1 (initial-state invariance of the exact-diffuse LR with fixed Z) holds
numerically in this implementation at round-off level, both by evaluation and
after full three-start refits. Per-pair values: `results/inv.csv`; raw rows:
`results/inve.csv`, `invdraw.csv`, `invsim.csv`, `draws.csv`.

## S0 reference and I2 jobs (reusable S1 rows; statuses only)

| rows | planned | COMPLETE | other statuses |
|---|---|---|---|
| global outer `r = 1..10` | 10 | 10 | 0 |
| gamma outer `r = 1..10` (with reoptimized floor arm) | 10 | 10 | 0 |
| gamma warp `r = 1..10` | 10 | 10 | 0 |
| INV-F I2 members (global, gamma) | 20 | 20 | 0 |

No capped start, no clipped LR, no LR violation. Floor checks: 10 global (by
evaluation) and 10 gamma (reoptimized), 0 material, max `|dLR|` 9.2e-8
(threshold 4e-4). Replay: 50/50 exact. Fit iterations 5-39.

**Diagnostic (not a gate):** three gamma replicate arms have valid-start LL
gaps above `tol = 2e-4`: outer `r = 10` (gamma-null arm 0.022, unrestricted arm
0.228) and warp `r = 9` unrestricted arm 0.073 (its I2 copy shows the same
0.073). Under the protocol the valid-start gap is a stop only for the K
observed arms and a reported distribution for replicate arms; the best-valid
rule picks the higher LL. These are reported here as early evidence that the
three-start rule can matter at `n1 = 2`, not acted on.

## Cost (this machine; not a speed claim)

Mean (max) job walls: `gout` 8.2 (11.2) s, `mout` 13.0 (16.9) s, `mwarp`
9.6 (12.2) s, `gcrn` 7.7 (9.7) s, `mcrn` 9.7 (12.3) s, INV-E 4.2 s, replay
1.3 s. Preflight about 1 minute. S0 measurement 11.04 min for 51 jobs plus the
replay, inside the E clock.

## Limitations

1. The frozen smoother's `P_{1|T}` is numerically rank `n1`, so the I2
   perturbation lies in a low-rank subspace (PROTOCOL implementation ruling
   1); INV-E's unit and `aStar - a1` shifts cover the other directions.
2. INV-E/INV-F cover design slot 1 only (as approved); F1 is a property of
   the model structure, but designs 1002-1004 are not separately gated.
3. During the pre-freeze smoke, Claude Code's host-memory reaper interrupted
   one smoke driver (harness interruption, recorded in `PROTOCOL.md`); the
   real S0 ran uninterrupted.
4. Everything in `PROTOCOL.md` "Non-claims" applies.

## Reproduce / verify

```powershell
cd dev\experiments\tvp_boundary_inference_b2
python -I verify_b2_freeze.py          # B2_FREEZE_OK 0e892a0a...
python -I analyze_b2.py --results results --mode gate --stage S0 --plan B   # B2_S0_GATES_PASS (needs nothing but the CSVs)
```
