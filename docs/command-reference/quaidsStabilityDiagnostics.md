# quaidsStabilityDiagnostics

## Purpose

Checks one completed [quaidsFit](quaidsFit.md) result for visible signs that
an iterated AIDS or QUAIDS fit should not be trusted. It reads the returned
structure only: no data, no refit. It is the cheap tier of the
solution-stability diagnostic; the opt-in multi-start tier is
[quaidsStabilityMultiStart](quaidsStabilityMultiStart.md).

## Format

```gauss
sdOut = quaidsStabilityDiagnostics(qOut);
```

## Parameters

- `qOut` (*`quaidsOut` structure*) - result returned by
  [quaidsFit](quaidsFit.md). It must carry usable scalar `maxiter`, `linear`,
  `converged` and `iterations` fields; otherwise the call stops with an error.

## Returns

`sdOut` is a `quaidsStabilityDiagOut` structure:

- `status`, `statusLabel` - one of the codes below. Precedence (first match
  wins): `7`, `1`, `2`, `3`, `6`, `0`.

  | code | label | condition |
  |---:|---|---|
  | 0 | `NO-CAUTION` | no visible sign of failure (see Remarks: this is not evidence of correctness) |
  | 1 | `NOT-CONVERGED` | `converged == 0` or `iterations == maxiter` |
  | 2 | `INVALID-RESULT` | nonfinite `homogB` or `bestB`, or homogeneity imposed and `symValid == 0` |
  | 3 | `INVALID-CRITERION` | `homogCrit` missing or nonfinite |
  | 6 | `CAUTION` | QUAIDS only: `historyCaution` or `iterFracCaution` |
  | 7 | `NOT-ITERATED` | `maxiter == 1` (a one-step Stone fit: LA-AIDS, or Stone QUAIDS with `linear = 0`): not applicable, never an error |

  Codes 4 (`DOMINATED`), 5 (`MULTIPLE-SOLUTIONS`) and 8 (`PROBE-FAILED`)
  belong to the shared vocabulary but are only produced by
  [quaidsStabilityMultiStart](quaidsStabilityMultiStart.md).
- `applicable` - `0` for any one-step fit (`maxiter == 1`), `1` otherwise.
- `outsideEvidence` - `1` when `qOut.homogeneous != 1` or the fit was
  weighted; otherwise `0`. A user `aCtl.b0` is not recorded in `quaidsOut`,
  so this tier cannot see it. `0` does **not** mean the data are inside the
  evidence envelope (see Remarks).
- `converged`, `atIterCap` - the fit's own flag and `iterations == maxiter`.
- `resultValid`, `critValid` - the integrity checks behind codes 2 and 3.
- `historyCaution`, `tailRatio` - `tailRatio` is the geometric mean of the
  step-to-step ratio of the last (up to 10) iteration errors in
  `qOut.iterHistory`; `historyCaution = 1` when it exceeds `0.9`. Missing
  when the history is too short or not usable; missing never flags.
- `iterFracCaution`, `iterFrac` - `iterFrac = iterations/maxiter`;
  `iterFracCaution = 1` when it exceeds `0.8`.

  `tailRatio` and `iterFrac` are reported for AIDS too, but only set a
  caution for QUAIDS: on the development seeds they did not separate wrong
  from correct AIDS fits.

For `NOT-ITERATED` every field except `status`, `statusLabel`, `applicable`
and `outsideEvidence` is missing. Fields that could not be computed are
missing (`.`), never `0`.

## Remarks

**What `NO-CAUTION` proves, and what it does not.** It means only that the
returned structure shows no visible sign of failure. Stability is **not
established** by this tier: the label to carry forward is "stability not
established by multi-start". On the development seeds (seeds 1-30 of the
synthetic DGP used to calibrate the diagnostic) this tier detected **none**
of the structurally wrong AIDS fits. A converged-but-wrong fixed point
usually looks clean here. Use
[quaidsStabilityMultiStart](quaidsStabilityMultiStart.md) when the result
matters.

The cheap tier never reports `DOMINATED`: the data-taking Stone
reference-dominance check considered at design time never fired on the
development seeds and was dropped.

The three workflow helpers
([quaidsWorkflowFit](quaidsWorkflowFit.md),
[quaidsWorkflowScenarioFit](quaidsWorkflowScenarioFit.md),
[quaidsSurveyWorkflowFit](quaidsSurveyWorkflowFit.md)) run this tier on
their core fit and echo `status`/`statusLabel` as
`wfOut.stabilityStatus`/`wfOut.stabilityLabel`. Their
`wfOut.stabilityEstablished` is always `0`, because this tier never
establishes stability. The echo is additive: `wfOut.postValid` still means
only that the core fit converged.

**Evidence status.** The checks and thresholds were calibrated on
development seeds 1-30 only ([`dev/experiments/pr202_stability_d1/`](https://github.com/ec78/gauss-aids-model/tree/master/dev/experiments/pr202_stability_d1)). The
held-out evaluation (under [`dev/PR202_STABILITY_D2_PROTOCOL.md`](https://github.com/ec78/gauss-aids-model/blob/master/dev/PR202_STABILITY_D2_PROTOCOL.md);
[results](https://github.com/ec78/gauss-aids-model/blob/master/dev/experiments/pr202_stability_d5/RESULTS.md)) confirmed that this tier alone does not detect wrong fits:
it returned `NO-CAUTION` for all 27 structurally wrong AIDS fits and 46 of
51 structurally wrong QUAIDS fits. The same evaluation failed the binding
false-alarm gate (at most 10% of correct fits flagged) for the multi-start tier on QUAIDS (13/95 = 13.7%,
above the 10% ceiling), so iterated AIDS and QUAIDS stay Experimental and
neither tier carries a production claim. The evidence envelope is one synthetic DGP family (N = 5 goods, T = 3000).
Every other dataset, including all real data, is outside it.

**Exogenous mode is not supported.** The diagnostic and its frozen evidence are defined for the IV fit (including `u`-row checks), so `quaidsStabilityDiagnostics()` stops with a clear error
(`errorlog` + `end`) when given an exogenous-mode fit (`qOut.nu == 0`). See
[quaidsSetExpenditureMode](quaidsSetExpenditureMode.md).

## Examples

```gauss
aCtl = quaidsControlCreate();
aCtl.linear = 0;      // QUAIDS ...
aCtl.maxiter = 50;    // ... iterated (the defaults, set explicitly)
qOut = quaidsFit(w, intcpt, prices, totexp, instr, aCtl);
sdOut = quaidsStabilityDiagnostics(qOut);

print sdOut.statusLabel;
if sdOut.status == 7;
    print "LA-AIDS: stability diagnostic not applicable.";
elseif sdOut.status /= 0;
    print "Visible sign of failure: do not use this fit as is.";
else;
    print "No visible caution; stability not established by multi-start.";
endif;
```

## Source

`quaidsstability.src`

## See Also

[quaidsStabilityMultiStart](quaidsStabilityMultiStart.md),
[quaidsFit](quaidsFit.md),
[quaidsWorkflowFit](quaidsWorkflowFit.md)
