# TVP-AIDS Phase B2: Stage S1 results (operational checkpoint only)

_Measured 2026-10-23 under the frozen protocol (`PROTOCOL.md`, freeze hash
`0e892a0ac9adcb662542f2a235282a184127383d7d4c3974beb3e9f640b29cfe`, freeze
commit `c634f2c`, S0 evidence `657a339`, owner S1 authorization commit
`63b5c26` = measurement HEAD, Orca task `task_0edb00473a9f`). Private dev-only
operational evidence. No p-value, size, coverage, identification or speed
claim is made or implied. The continuation decision below uses only statuses,
counts, `|dLR|` floor checks, walls and the fit/wall ceilings. No LR level,
p value or rejection rate was computed or used._

## Verdict

**S1 CHECKPOINT PASSED. No stop rule fired.** All 270 new S1 jobs (1,620 fits)
ran, and the 30 immutable S0 slot-1 `r = 1..10` reference jobs were reused,
not rerun. All 1,890 E fits so far returned `retcode 0`. All 320 simulated
datasets replayed byte-identically. The mean-based S2 projection (231.2 min)
is inside the remaining E wall budget (277.4 min). Under the protocol this
licenses only asking the owner for an explicit **S2** (and separately **K**)
authorization. `AUTHORIZATION.txt` holds only `AUTHORIZE B2 S1`, so S2 and K
remain locked and unrun (dry runs confirmed `B2_REFUSED` for both).

## Preflight (S1 session, `results/preflight.csv`, `results/gates.csv`)

Every gate passed at HEAD `63b5c26`:

- frozen hashes (driver) and `verify_b2_freeze.py`: 26 files, 802 seed rows
- reused Q0, Phase C and B1 files equal their freezes
- `seeds.csv` regenerated identical
- protected paths unchanged since `16acfa0`, and the tree was clean
- `verify_sslib_pin.ps1 -Strict` (pin `a32885be`)
- fixtures: analyzer 21/21, budget 15/15, guards 14/14
- Stage 6 30/30 and P5 12/12
- `b2_gates.e` G1-G8

`verify_b2_freeze.py` also passed before the authorization commit and again
after the run.

## Launch and host memory

The first launch attempt found 0.55-0.86 GB of free physical memory, below the
frozen 1 GB job gate. On coordinator instruction the driver was **not** started
(so the 10-minute memory wait never began). The run waited until the owner
freed memory. Free memory then held at 2.1-2.2 GB for one minute, and the
frozen driver was launched once. During the run, free memory at every job
start was at least 1.57 GB and peak GAUSS working set was at most 46 MB. There
were no memory waits, memory kills, timeouts, budget kills or GAUSS errors. No
restart or `-Resume` was used. Only one GAUSS process ran at a time; the only
other GAUSS process was an idle GUI `gauss.exe` with no CPU activity.

## Reuse of the S0 reference rows (no rerun)

`jobs.csv` has 53 S0 rows and 274 S1 rows: 90 each of `gout`, `mout` and
`mwarp`, plus 4 replays. There are no duplicate job ids and no S2 or K job.
For slot 1 the S1 grid covers `r = 1..25`, but only `r = 11..25` ran in S1; the
`r = 1..10` jobs are the S0 rows.

Every driver-extracted table at `657a339` is a byte-identical prefix of its S1
version: `jobs`, `fits`, `fitstarts`, `fitq`, `sims`, `replay`, `evals`,
`init`, `nullq`, `draws`, `inve`, `invsim`, `invdraw` and `design`. Every S0
row of the analyzer tables is present unchanged: `outer`, `warp`, `floor`,
`crn`, `inv` and `gates`.

## Replicate accounting (statuses only; `results/outer.csv`, `warp.csv`)

| rows (S0 + S1, r = 1..25 x 4 designs) | planned | COMPLETE | other |
|---|---|---|---|
| global outer | 100 | 99 | 1 `LR_VIOLATION` (design slot 3, `r = 10`) |
| gamma outer (with reoptimized floor arm) | 100 | 100 | 0 |
| gamma warp | 100 | 100 | 0 |
| INV-F I2 rows (S0 gate rows, not budgeted) | 20 | 20 | 0 |

There is no `NOT_RUN`, `INVALID`, `CAPPED`, `TIMEOUT` or `REPLAY_MISMATCH`
row. No start was capped and no LR was clipped.

**Failure budget, per (design, hypothesis):** the stop rule is more than 1 of
25 non-COMPLETE. The maximum observed is 1 (global, slot 3), so the rule does
not fire. All other cells have 0 outer and 0 warp. **Per hypothesis over
S1 + S2:** the stop rule is a 9th non-COMPLETE. So far global outer has 1 and
gamma outer and gamma warp have 0 each. Under D10 LR violations are counted,
not stopped on. The analyzer's detail for the violation is "null LL exceeds
alternative LL by more than tol". This is reported as a status and was not
acted on.

## Floor checks (`results/floor.csv`)

The stop rule is more than 2 of 100 gamma floor checks material, or any global
check material, with materiality `|dLR| > 4e-4`.

- Gamma: 100 checked (reoptimized arm with gamma at 1e-10), 0 material.
- Global: 99 checked by evaluation, 0 material. The `LR_VIOLATION` replicate
  has no floor row.
- Maximum `|dLR|`: 5.0e-7.

## Replay

320 datasets were simulated and 320 were replayed, all exactly: 50 S0 and 270
S1. S1 ran one replay job per design slot (1-4). Already-replayed S0 datasets
were not replayed again.

## Ceilings and clock

| ceiling | used after S1 | limit | remaining |
|---|---|---|---|
| E fits | 1,890 (270 S0 + 1,620 S1) | 6,390 | 4,500 = the S2 plan exactly |
| E wall (accumulated) | 82.62 min (11.04 S0 + 71.58 S1) | 360 min | 277.4 min |

## S1 checkpoint: S2 projection (`results/checkpoint_S1.json`)

The projection follows the frozen rule. The inputs are the mean wall per job
type over all measured S0 + S1 rows, 0.034 s of replay per dataset, and the
session's measured driver overhead of 0.77 s per job. S2 is 904 jobs (300 per
job type plus 4 replays).

| input | value |
|---|---|
| mean (max) wall `gout` | 11.24 (27.77) s |
| mean (max) wall `mout` | 17.89 (36.71) s; this includes the `r <= 25` floor arm, which S2 does not run, so it overstates S2 |
| mean (max) wall `mwarp` | 14.68 (36.32) s |
| **mean-based S2 projection (binding)** | **231.2 min** vs 277.4 min remaining: PASS, margin about 46 min |
| max-based S2 projection (recorded only) | 516.1 min, which exceeds the remaining budget |

S1 job walls ran higher than S0's (for example, `gout` averaged 8.2 s in S0).
The cause is probably host load: other owner applications were open, and the
run started with about 2 GB free. That load may persist. A slower S2 would
reach the frozen 360-minute E wall ceiling, which the driver enforces as a stop
(R is never reduced). The max-based figure shows that S2 completion is not
assured. The owner should consider this before authorizing S2. If S2 is
authorized, it should run on a quieter host.

## Diagnostics (not gates)

Valid-start LL gaps above `tol = 2e-4`:

- 4 outer replicates: (slot 1, gamma, r 10), (1, gamma, 20), (2, global, 5)
  and (4, global, 25).
- 2 warp replicates: (slot 1, r 9) and (2, r 22).

Two of these were already seen in S0. Maximum valid-start gap: 0.27. Under the
protocol this is a reported distribution for replicate arms, not a stop. The
best-valid rule picks the higher LL. This supports the S0 observation that the
three-start rule matters at `n1 = 2`.

## Limitations

1. S1 is operational evidence only. Size/law tables (`size.csv`, `law.csv`)
   are produced only by the S2 final analysis. Nothing here is a calibration,
   size, p-value or speed result.
2. Walls are this machine's, under varying host load. The S2 projection is an
   estimate, and the max-based projection exceeds the remaining budget.
3. INV-E/INV-F cover design slot 1 only, and the I2 perturbation is low-rank
   (`RESULTS_S0.md` limitations 1-2).
4. Everything in `PROTOCOL.md` "Non-claims" applies.

## Reproduce / verify

```powershell
cd dev\experiments\tvp_boundary_inference_b2
python -I verify_b2_freeze.py   # B2_FREEZE_OK 0e892a0a...
python -I analyze_b2.py --results results --plan B --seeds seeds.csv --stage S1 --mode check --replay-done
```
