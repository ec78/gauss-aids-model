# quaidsStabilityMultiStart

## Purpose

Opt-in multi-start tier of the solution-stability diagnostic for
iterated AIDS and QUAIDS. It refits the caller's own configuration, runs a
fixed grid of fixed-point restarts and a private direct-LM criterion probe,
and reports whether every valid candidate agreed with the caller's fit and
none reached a materially higher exact criterion. It never returns or
substitutes an estimate.

## Format

```gauss
msOut = quaidsStabilityMultiStart(w, intcpt, prices, totexp, instr, aCtl, weight=0);
```

## Parameters

- `w`, `intcpt`, `prices`, `totexp`, `instr` - exactly the data passed to
  [quaidsFit](quaidsFit.md) for the fit being checked.
- `aCtl` (*`quaidsControl` structure*) - the caller's control structure.
  Arm 1 is `quaidsFit()` with this `aCtl` as given. `maxiter`, `err`,
  `relax`, `linear`, the homogeneity setting, `alpha0` and `b0` are used.
- `weight` (*scalar 0 or N x 1 vector*, default `0`) - the sampling weight
  passed to `quaidsFit()`, if any.

Malformed input stops the call with an error: non-conformable data or fewer
than 3 goods, missing values, a scalar `weight` other than `0`, or a
malformed `aCtl` (`maxiter` not a positive integer, `linear` or the homogeneity
setting not 0/1, `err <= 0`, `relax` outside `(0, 1]`). Configurations outside the
evidence (an unconstrained fit, weights, a user `b0`) are **run and flagged**,
not rejected.

## Returns

`msOut` is a `quaidsStabilityMultiStartOut` structure.

- `status`, `statusLabel` - precedence (first match wins): `7`, `1`, `2`,
  `3`, `4`, `5`, `8`, `6`, `0`.

  | code | label | condition |
  |---:|---|---|
  | 0 | `START-STABLE-OBSERVED` | no instability observed on this grid (see Remarks) |
  | 1 | `NOT-CONVERGED` | arm 1 `converged == 0` or `iterations == maxiter`; restarts and probe not run |
  | 2 | `INVALID-RESULT` | arm 1 nonfinite coefficients, or homogeneity imposed and `symValid == 0` |
  | 3 | `INVALID-CRITERION` | `critUser` missing or nonfinite |
  | 4 | `DOMINATED` | `critGap > critTol` |
  | 5 | `MULTIPLE-SOLUTIONS` | two or more clusters of valid arms, not dominated |
  | 8 | `PROBE-FAILED` | the criterion probe gave no eligible endpoint, or was not run (homogeneity not imposed, or weighted) |
  | 6 | `CAUTION` | some arm invalid while every valid arm is in one cluster |
  | 7 | `NOT-ITERATED` | `aCtl.maxiter == 1` (a one-step Stone fit: LA-AIDS, or Stone QUAIDS with `aCtl.linear = 0`): not applicable, never an error |

- `startStable` - always `0` or `1`, never missing. `1` exactly when the
  status is `0` or `6` and at least `minValid` arms are valid.
- `applicable`, `outsideEvidence` - `outsideEvidence = 1` when
  `quaidsGetRestrictions(aCtl)` is not `"homogeneity+symmetry"`, `weight` is not the scalar `0`, or `aCtl.b0` is not
  the scalar `0`.
- `nArms`, `nConverged`, `nValid`, `nClusters`, `dominated` - counts and the
  dominance flag. `dominated` stays visible under a higher-precedence status.
- `armConverged`, `armValid`, `armIterations`, `armCrit`, `armCluster`,
  `armCoefDist`, `armShareDist` - 8 x 1, in the fixed arm order below.
  Distances are to arm 1. Invalid arms have missing `armCluster`.
- `critUser`, `critBest`, `critGap`, `bestSource` - exact criterion
  `-ln det(Sigma)` at the caller's (arm 1) `homogB`, the best valid
  candidate, their difference, and its source (`1`-`8` restart arm, `9`
  probe; ties go to the lowest index).
- `probeRun`, `probeValid`, `probeNEligible`, `probeCrit`, `probeGap` - the
  criterion probe. `probeCrit` is a **reference criterion only**; the probe
  endpoint is never returned.
- `coefTol`, `shareTol`, `critTol`, `minValid` - the frozen constants
  `0.05`, `1e-3`, `0.12`, `2`.

Fields a call could not compute are missing (`.`), never `0`. For
`NOT-ITERATED`: `nArms = 0`, `probeRun = probeValid = startStable = 0`, the
four constants are set, and the rest is missing.

## Remarks

**Fixed grid (not an argument).** Arm 1 is the caller's `aCtl`; arm 2 the
Stone start with `relax = .75`; arms 3-8 are fixed perturbations of the
Stone (`maxiter = 1`) coefficients (relative and standardized noise, a
price-block perturbation, gamma and beta sign flips, a core-block
perturbation). Noise comes from a fixed internal `rndKMn()` state, so the
caller's random-number stream is never read or changed and two calls give
identical results. The probe runs cold Levenberg-Marquardt on the exact
criterion from 16 starts (AIDS and QUAIDS), only when arm 1 is converged and
valid, and only with homogeneity imposed and no weights. Restarts are
compared on the structural rows of `homogB` (the nuisance `u` row
excluded) and on sample-average fitted shares.

**What `startStable = 1` proves, and what it does not.** It means only
that, on this fixed grid, every valid candidate agreed with the caller's fit
and none reached a materially higher exact criterion: **no instability was
observed**. It is **not** proof of correctness, uniqueness, global
optimality or recovery of the true parameters, and it says nothing about
standard errors. `startStable = 0` is a reason not to treat the fit as
routine; inspect `status`, `dominated`, `nClusters` and `probeValid`.

**Known limitation: u-row-only wrong fits.** Detection rests on the
exact-criterion gap. A converged fit whose only large error is in the
nuisance `u` row (structural coefficients close to the truth) has a gap
inside the correct-fit range and is usually **not** flagged. On the
development seeds this happened for AIDS seed 22 (not flagged) and QUAIDS
seed 22 (not flagged); QUAIDS seed 8 was flagged. On the held-out seeds
none of the 57 u-row-only wrong fits was flagged (AIDS 0/43, QUAIDS 0/14).

**Evidence status: held-out validation failed the false-alarm gate (at
most 10% of correct fits flagged) for QUAIDS; no production claim.**
`critTol = 0.12` and the classification rule were calibrated on
development seeds 1-30 of one synthetic DGP family (N = 5 goods,
T = 3000; [`dev/experiments/pr202_stability_d1/`](https://github.com/ec78/gauss-aids-model/tree/master/dev/experiments/pr202_stability_d1)). On those seeds, labelled
as development evidence and not as a detection rate: all 6 structurally
wrong converged fits were flagged (AIDS 2/2, QUAIDS 4/4); 1 of 3 u-row-only
wrong fits was flagged; 0 of 19 clean correct fits were flagged (AIDS 0/13,
QUAIDS 0/6). Fixed-point restarts alone flagged none of the wrong fits;
detection came from the criterion probe. The held-out evaluation (stage
D5 of [`dev/PR202_STABILITY_D2_PROTOCOL.md`](https://github.com/ec78/gauss-aids-model/blob/master/dev/PR202_STABILITY_D2_PROTOCOL.md), seeds 31-200 and 6001-6200,
with an independent review; [results](https://github.com/ec78/gauss-aids-model/blob/master/dev/experiments/pr202_stability_d5/RESULTS.md)) gave:
- **False alarms (the binding gate): FAILED for QUAIDS.** 13/95 = 13.7%
  (CP95 7.5-22.3%) of correctly converged QUAIDS fits got
  `startStable = 0`, above the 10% ceiling. AIDS passed at 2/159 = 1.3%
  (CP95 0.2-4.5%).
- **Detection: passed.** Every known-wrong structural case got
  `startStable = 0` (AIDS 27/27, QUAIDS 51/51).
- **u-row-only wrong fits: 0/57 detected** (known limitation, not gated).
- The cheap tier alone does not detect wrong fits: it returned
  `NO-CAUTION` for all 27 AIDS and 46 of 51 QUAIDS structurally wrong fits.

Under the protocol's fail rule this result is published as is and the gate
is not reinterpreted: iterated AIDS and QUAIDS stay Experimental, and this
diagnostic carries no production claim. No revision of the diagnostic
or its protocol is planned. A QUAIDS `startStable = 0` is a
reason to investigate, not proof the fit is wrong. `outsideEvidence = 0` does not mean the data are inside the
envelope: every dataset other than that synthetic family, including all
real data, is outside it.

**Cost.** Up to 8 complete `quaidsFit()` runs plus the 16-start probe,
sequentially. On the development seeds one call took about 2 s for a
converged AIDS fit and 3-8 s for a converged QUAIDS fit (descriptive, one
machine, not a speed claim); a non-converged arm 1 returns almost at once.

**Exogenous mode is not supported.** The diagnostic and its frozen evidence are defined for the IV fit (including `u`-row checks), so `quaidsStabilityMultiStart()` stops with a clear error
(`errorlog` + `end`) when `aCtl` requests exogenous mode. See
[quaidsSetExpenditureMode](quaidsSetExpenditureMode.md).

## Examples

```gauss
aCtl = quaidsControlCreate();
aCtl.linear = 0;      // QUAIDS ...
aCtl.maxiter = 50;    // ... iterated (the defaults, set explicitly)
qOut = quaidsFit(w, intcpt, prices, totexp, instr, aCtl);
msOut = quaidsStabilityMultiStart(w, intcpt, prices, totexp, instr, aCtl);

print msOut.statusLabel;
print "critUser, critBest, critGap: " msOut.critUser~msOut.critBest~msOut.critGap;
if msOut.startStable;
    print "No instability observed on the fixed grid (not proof of correctness).";
else;
    print "Stability not established: do not treat this fit as routine.";
endif;
```

## Source

`quaidsstability.src`

## See Also

[quaidsStabilityDiagnostics](quaidsStabilityDiagnostics.md),
[quaidsFit](quaidsFit.md),
[quaidsWorkflowFit](quaidsWorkflowFit.md)
