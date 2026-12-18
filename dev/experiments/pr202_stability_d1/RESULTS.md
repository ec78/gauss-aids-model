# PR-202 D1 results: calibration on development seeds 1-30

**Status: complete (2026-12-18).** Private study, experiment only.
Protocol: `README.md` (written before the main run). Full generated
tables: `out/d1_tables.md` and `out/d1_summary.json`. Manifest:
`MANIFEST.json` (base commit, GAUSS version, SHA-256 of inputs, scripts
and outputs). `src/` and `quaidsFit()` were not changed.

## Read this first: limitations

1. **Development seeds only, small denominators.** Among caller-converged
   fits: AIDS 3 wrong / 13 correct, QUAIDS 6 wrong / 6 correct. Every rate
   below is descriptive calibration evidence with wide Clopper-Pearson
   intervals. None of it is a gate result. Held-out seeds 31-200 and the
   reserved seeds 3001-3050 were not run.
2. **One synthetic DGP family** (N = 5, T = 3000), as in the design §2.3.
3. **Timing is descriptive.** One process at a time on one machine, with
   the research harness's finite-difference Jacobians. It is not a speed
   claim.
4. The share-distance check uses sample-average fitted shares, a D1
   simplification of "shares at the sample-mean point" (README).

## A1 integrity

The 60 dev-seed BASE fits reproduce the seed list of record exactly:
converged flag, iteration count and bucket (`out/a1_check.txt`, PASS).
The 340 held-out A1 fits are deferred to the start of D5, because the
owner's D1 instruction excludes held-out seeds (design §12.0).

Further integrity checks inside the run, all passed: the AIDS restart
starts are draw-for-draw `_quaidsDirectAllStarts()`; the caller, Stone
and probe first stages (`u`, `intcptFull`) are bitwise identical on all
60 fits; the common criterion agrees with `quaidsFit()`'s own
`homogCrit` at every converged fit to within 1.8e-5 (the known
previous-iterate offset).

## Answers to design §7.2

### 1. Per-signal detection and false-alarm rates

Caller-converged fits only. "Detected" = flagged wrong fits (primary
label); "false alarm" = flagged correct fits. Dominance signals are shown
at `critTol = 0.1`, which lies inside the separating window found in
§7.2.2. The full critTol grid is in `out/d1_tables.md`.

| Signal | AIDS detected | AIDS false alarm | QUAIDS detected | QUAIDS false alarm |
|---|---|---|---|---|
| C1 iteration cap | 0/3 | 0/13 | 0/6 | 0/6 |
| C2 invalid result/criterion | 0/3 | 0/13 | 0/6 | 0/6 |
| C3a tail increase | 0/3 | **7/13** | 3/6 | 1/6 |
| C3b tail ratio > 0.9 | 0/3 | 0/13 | 1/6 | 0/6 |
| C4 iterations > 80 | 0/3 | 0/13 | 3/6 | 0/6 |
| C5 Stone dominance (any critTol ≥ 0) | 0/3 | 0/13 | 0/6 | 0/6 |
| Restart clustering, R8 and R17 | 0/3 | 0/13 | 0/6 | 0/6 |
| Restart arm failure (some arm invalid), R17 | 0/3 | 0/13 | 3/6 | 0/6 |
| Restart dominance, R8 and R17 (critTol 0.1) | 0/3 | 0/13 | 0/6 | 0/6 |
| Probe dominance (critTol 0.1) | **2/3** | 0/13 | **5/6** | 0/6 |

Findings:

- **C1 and C2 never fire on converged fits.** They are regression checks
  for G3, not detectors.
- **C3a is noise.** It flags 7 of 13 correct AIDS fits. Recommend
  dropping it before D2 (design §4.1 rule).
- **C3b and C4 carry some QUAIDS signal** (C4: 3/6 wrong, 0/6 correct)
  and none for AIDS. They are soft CAUTION candidates only; neither can
  support G1.
- **C5 is useless on this DGP.** The Stone start's exact criterion is far
  *below* the fit's at every converged seed (gap −0.18 to −27), so it
  never dominates. This answers **Q6**: the cheap tier should be
  struct-only.
- **Restarts never produce a second cluster or a dominating arm.** Every
  valid arm of all 17 lands on the caller's fixed point, on wrong and
  correct seeds alike. The restart "dominance" gaps are fixed-point
  tolerance noise (≤ 1.1e-4) and are larger on some *correct* fits than
  on any wrong fit.
- **Restart arm failure** (some arms fail to converge, the design's
  multi-start CAUTION) flags 3/6 QUAIDS wrong and 0/6 correct. It is soft
  evidence, not a detector.
- **The criterion probe is the only signal that separates.** It finds a
  materially higher exact criterion on every structurally wrong fit, and
  its best endpoint was correct (pfErr ≤ 0.21) on all 28 converged seeds
  it ran on.

### 2. critGap at correctly converged fits (sets critTol)

The fixed point is not an exact-criterion optimum, so the probe's gap at
a *correct* fit is positive but small:

| Source | Correct fits: min / median / max | Wrong fits: min / max |
|---|---|---|
| AIDS probe (L16) | 0.0011 / 0.0038 / **0.0091** | 0.0090 / 2.53 |
| QUAIDS probe (L16+C16) | 0.0047 / 0.0156 / **0.0344** | 0.0133 / 9.38 |
| Restarts R17, both models | ~1e-8 / ~3e-7 / 1.1e-4 | 0 / 4.3e-5 |
| Stone (C5), both models | all negative | all negative |

Excluding the two u-row-only cases discussed below, the smallest wrong
gap is **0.42** (QUAIDS seed 8) and the next is 2.2. The largest correct
gap is **0.0344**. On dev seeds any `critTol` in **(0.0344, 0.42)**
separates them perfectly: AIDS 2/3 detected with 0/13 false alarms, and
QUAIDS 5/6 with 0/6. 0.1 is roughly the log-scale midpoint. The margin
above the largest correct gap is only about 3×, and it rests on 19
correct fits. D2 has to set critTol with that in mind. The
truth-criterion gap behaves the same way: the truth beats every
structurally wrong fit by 0.41 to 9.4, and is within ±0.02 of every
correct fit (and of the two u-row-only fits below).

### 3. Do restarts alone catch the all-starts-agree wrong cases?

**No.** All 9 dev wrong fits (AIDS 15, 18, 22; QUAIDS 3, 5, 8, 10, 22,
23) are single-cluster under both R8 and R17. On none of them did any
valid restart arm reach a correct answer, and no arm dominated. This is
the benchmark's distinct=1 pattern at 100%. Fixed-point restarts alone
(Q1 option a) detected **0/9** at any critTol that does not also flag
almost every correct fit. At `critTol = 0`, restarts flag every fit,
correct or wrong, on tolerance noise. Detection needs a stronger
candidate source: the direct-LM criterion probe (Q1 option b).

### 4. Cost per seed

Median (max) wall seconds per seed, from `out/d1_tables.md`:

| Component | AIDS | QUAIDS |
|---|---|---|
| Caller fit | 0.022 (0.038) | 0.029 (0.049) |
| Cheap tier incl. C5 (Stone fit + 2 criterion evaluations) | ~0.003 | ~0.003 |
| R8 restarts (incl. caller) | 0.17 (0.29) | 0.24 (0.39) |
| R17 restarts | 0.35 (0.61) | 0.52 (0.87) |
| Probe L16 | 2.9 (3.7) | 4.0 (7.8) |
| Probe C16 (QUAIDS only) | – | 28.8 (103.7) |
| Probe L16+C16 | – | 32.5 (110.3) |

The whole D1 run took about 1 minute for AIDS and about 9 minutes for
QUAIDS. The QUAIDS C16 continuation was ~88% of QUAIDS probe cost and
changed nothing on dev seeds: the L16 and L16+C16 gaps agree to 4
decimals on every seed, and C16 beat L16 only on seed 10, by a
negligible amount. Eligible probe starts: AIDS 16/16 on every seed;
QUAIDS L16 11-16/16 and C16 16/16.

## The label problem (Q3) and what it means for G1

Two dev wrong fits are wrong **only under the primary label**. AIDS
seed 22 (bsErr 1.014, pfErr 0.085) and QUAIDS seed 22 (bsErr 1.018,
pfErr 0.092) are right-basin fixed points. They fail the 1.0 cutoff
only through the u row and symmetry projection of `bS`. Their probe gaps
(0.0090 and 0.0133) and truth gaps (0.0012 and 0.0047) are
indistinguishable from correct fits. QUAIDS seed 8 (bsErr 1.21,
pfErr 0.74) also disagrees between labels, but it *is* dominated (gap
0.42) and is detected.

Consequence, measured and not assumed: **no critTol satisfies both G1
(zero undetected, primary label; Q2/Q3) and the 10% G2 ceiling (Q9) on
dev seeds.**

- To catch AIDS 22, critTol must be below 0.0090. That flags correct AIDS
  seed 27 (0.0091) and, in QUAIDS, all six correct fits (min 0.0047).
- To catch QUAIDS 22, critTol must be below 0.0133. That flags 4/6
  correct QUAIDS fits (67%).

With critTol in the separating window, every **structurally** wrong dev
fit is detected (AIDS 2/2, QUAIDS 5/5 including seed 8), with zero false
alarms. Under the frozen Q2/Q3 rules, the two u-row-only cases are
undetected wrong cases. If the held-out seeds contain such cases (E2
reported many bS-vs-pfErr disagreements for direct endpoints; the
held-out fixed-point labels were deliberately not examined here), G1
would fail as a published result under the owner's stated rule.

## What D2 must decide

1. **Candidate generator (Q1).** The dev evidence says restarts alone
   cannot meet G1 (0/9). The probe is required for detection. The
   restarts' remaining value is soft CAUTION (arm failure) and the design's
   cluster check, which never fired here.
2. **Probe configuration.** AIDS L16 (the frozen prototype). For QUAIDS,
   L16 alone (median 4 s) versus the E2-primary L16+C16 (median 33 s,
   max 110 s). They were identical on dev seeds. E2's held-out
   correctness evidence is for L16+C16, and that is the trade-off.
3. **critTol.** Dev window (0.0344, 0.42). A value must be frozen with
   its thin margin and the 19-fit basis stated.
4. **G1 under the primary label.** Either keep Q2 + Q3 as decided and
   accept that u-row-only wrong cases will very likely be published as
   undetected, or revisit Q3 before the freeze. One option is G1 on
   structurally wrong cases (pfErr), with u-row-only cases reported
   separately. This is the owner's call. D1 does not change it.
5. **Cheap tier (Q6).** C5 never fired, so struct-only is recommended.
   Drop C3a. Decide whether C3b/C4 stay as QUAIDS-only soft CAUTION.
6. **Restart grid.** R8 and R17 behaved identically. If restarts are kept,
   R8 is sufficient on this evidence.
7. **Remaining A1.** The 340 held-out A1 fits run first in D5.
