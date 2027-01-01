# QUAIDS Usage Guide

This guide summarizes the main API choices, model-selection switches, and
output conventions for the GAUSS QUAIDS package. For getting your own raw
data into the shape this library expects (shares, log transforms, column
ordering, instruments, weights), see the
[Data Preparation Guide](DATA_PREPARATION_GUIDE.md) instead -- this guide
assumes `w`/`intcpt`/`prices`/`totexp`/`instr` are already correctly
constructed. If you hit an error message or an unexpected result instead
of a data-construction question, see the [Troubleshooting and
Interpretation Guide](TROUBLESHOOTING_GUIDE.md).

## Choosing An API

Use [quaidsPreflight](command-reference/quaidsPreflight.md) before fitting
when you want a silent data/design screen for common applied problems:
dimension mismatches, non-finite values, share adding-up failures,
zero/negative shares, weak instruments, low variation, cluster counts, and
basic convergence-risk hints:

```gauss
pOut = quaidsPreflight(w, intcpt, prices, totexp, instr, aCtl, clusterId=householdId);

if not pOut.ok;
    call printQuaidsPreflight(pOut);
    end;
endif;
```

Use [quaidsFit](command-reference/quaidsFit.md) when you want a silent,
struct-returning call with no console output -- the right choice for
scripts, simulations, and anywhere you only need the returned structure:

```gauss
aCtl = quaidsControlCreate();
aCtl.linear = 1;
aCtl.maxiter = 1;   // LA-AIDS (Stable); set both switches

qOut = quaidsFit(w, intcpt, prices, totexp, instr, aCtl);
```

Use [quaids](command-reference/quaids.md) (the original, backward-compatible
call) when you want the full console report -- estimation tables,
elasticities at the mean/quartiles, descriptive statistics, and the
Slutzky diagnostic -- printed automatically:

```gauss
{ b1, v1, b2, v2 } = quaids(w, intcpt, prices, totexp, instr, aCtl);
```

Use [quaidsFull](command-reference/quaidsFull.md) instead of
[quaidsFit](command-reference/quaidsFit.md) when your data is already a
GAUSS dataframe and you'd rather select columns by name than assemble
matrices by hand:

```gauss
data = loadd("mydata.csv");
qOut = quaidsFull(data, shareVars, priceVars, "totexp", "instr", extraVars, aCtl);
```

Use [quaidsWorkflowFit](command-reference/quaidsWorkflowFit.md) when you
want the first applied workflow bundle: run the compact preflight summary,
estimate the system, evaluate predicted shares and elasticities at the
sample mean, and compute robust or cluster-robust standard errors in one
silent, struct-returning call:

```gauss

// clusterId omitted defaults to 0 -- heteroskedasticity-robust SE.
wfOut = quaidsWorkflowFit(w, intcpt, prices, totexp, instr, aCtl);

// Or pass a Tx1 group-label vector for cluster-robust SE.
wfOut = quaidsWorkflowFit(w, intcpt, prices, totexp, instr, aCtl, clusterId=householdId);
```

The workflow object is intentionally a composition layer, not a separate
estimator. Its fit fields come from `quaidsFit()`, and its post-estimation
fields match direct calls to `quaidsSharesFit()`, `quaidsElasFit()`, and
`quaidsRobustFit()` on the same sample-mean evaluation point, including
robust/cluster-robust standard errors propagated into shares and
elasticities via `quaidsRobustCovariance()`. It also includes
model/restriction summary fields such as `symPval`, `overidPvf`, and,
for unconstrained QUAIDS fits, `quadraticPval`. Workflow preflight fields
such as `preflightOk`, `preflightWarnings`, `preflightIVFstat`, and
`preflightNClusters` are diagnostic only; call `quaidsPreflight()` first
and stop on `pOut.ok == 0` when you want a hard pre-estimation guard.

Use [quaidsWorkflowScenarioFit](command-reference/quaidsWorkflowScenarioFit.md)
when the same workflow should also return exact CV/EV for a price-change
scenario:

```gauss
pricesPt1 = wfOut.evalPrices;
pricesPt1[1] = pricesPt1[1] + ln(1.05);

wfScenario = quaidsWorkflowScenarioFit(w, intcpt, prices, totexp, instr, aCtl,
    wfOut.evalIntcpt, wfOut.evalPrices, pricesPt1, wfOut.evalTotexp);

if wfScenario.welfareValid;
    print wfScenario.cv wfScenario.seCV;
    print wfScenario.ev wfScenario.seEV;
endif;

if wfScenario.welfareRobustValid;
    print wfScenario.cv wfScenario.seCVRobust;
    print wfScenario.ev wfScenario.seEVRobust;
endif;
```

Use [quaidsSurveyWorkflowFit](command-reference/quaidsSurveyWorkflowFit.md)
when a household survey or other microdata source has sampling weights and
you want both a genuinely weighted estimator and population-representative
post-estimation summaries:

```gauss
wfSurvey = quaidsSurveyWorkflowFit(w, intcpt, prices, totexp, instr, aCtl,
    sampwt, clusterId=householdId);

print wfSurvey.weighted wfSurvey.weightSum wfSurvey.effN;
print wfSurvey.surveyWeightSum;
print wfSurvey.evalTotexp;
print wfSurvey.shares;
print wfSurvey.incomeElas;
```

`sampwt` does double duty: it both fits `quaidsFit()`
as a genuine sampling-weight-adjusted estimator (via
[quaidsWorkflowFit](command-reference/quaidsWorkflowFit.md)'s own optional
`weight` argument) and changes the evaluation point used for predicted
shares and elasticities, with classical and robust/cluster-robust
delta-method standard errors recomputed at that point using the weighted
fit. If you only want the estimator-level weighting without also
reweighting the evaluation point, call
[quaidsWorkflowFit](command-reference/quaidsWorkflowFit.md) directly with
its own optional `weight` argument instead. Weighted point estimates and a matching weighted/clustered sandwich SE
are supported directly; for replicate-weight (jackknife/BRR-style)
variance from a caller-supplied set of pre-computed replicate weight
columns, see [Replicate-Weight (Jackknife/BRR) Standard
Errors](#replicate-weight-jackknifebrr-standard-errors) below
(`quaidsReplicateWeightFit`). Strata, PSUs and a finite-population correction (FPC) enter only the design-based SE (`seDesign`) of distributional incidence tables ([quaidsSurveyDesignCreate](command-reference/quaidsSurveyDesignCreate.md)); the parameter estimates and their covariance support sampling weights, clusters and replicate weights, but not strata or FPC.

There is no formula-string (`"y ~ x1 + x2"`) API -- AIDS/QUAIDS is a
multi-equation system (N budget shares against N parallel log prices),
which doesn't fit GAUSS's single-equation formula grammar. Column-name
lists, matched positionally between `shareVars` and `priceVars`, are the
natural fit instead.

## Choosing A Model: LA-AIDS vs. Iterated AIDS vs. QUAIDS

All three are the same estimator, `quaidsFit`, selected by
`aCtl.linear` and `aCtl.maxiter`:

| Model | `aCtl.linear` | `aCtl.maxiter` | Price index | Support tier |
| --- | --- | --- | --- | --- |
| LA-AIDS | `1` | `1` | Stone (linear approximation) | **Stable** -- no iteration, no convergence-failure mode |
| Iterated AIDS | `1` | `> 1` | Nonlinear translog, iterated | Experimental -- 58% combined failure rate at defaults (see below) |
| Stone QUAIDS | `0` | `1` | Stone, plus the quadratic term | Experimental -- not LA-AIDS; no reliability measured |
| QUAIDS | `0` | `> 1` | Nonlinear translog, iterated, plus a quadratic log-expenditure term | Experimental, highest measured risk -- 76% combined failure at defaults, and `quaidsControlCreate()`'s own shipped default |

```gauss
aCtl = quaidsControlCreate();

// LA-AIDS: one-step, Stone price index, no quadratic term.
aCtl.linear = 1;
aCtl.maxiter = 1;

// Iterated (linear) AIDS: nonlinear translog price index, no quadratic term.
aCtl.linear = 1;
aCtl.maxiter = 100;

// QUAIDS: nonlinear translog price index, plus the quadratic term.
aCtl.linear = 0;
aCtl.maxiter = 100;
```

Set **both** switches for LA-AIDS. `aCtl.maxiter == 1` always uses the
Stone index and never iterates, but `aCtl.linear` still decides whether
the quadratic term is in the model. With the default `aCtl.linear = 0`,
`aCtl.maxiter = 1` fits a one-step Stone-index *QUAIDS* (an extra `lambda`
row in `qOut.bestB`), which `qOut.model` reports as `"Stone QUAIDS"`.
That combination is a valid model, but it is not LA-AIDS, and its support
tier is Experimental (no reliability has been measured for it). 0.7.0 and
earlier labelled it `"LA-AIDS"`, so for fits from those versions check
`qOut.linear` to see whether a fit has the quadratic term. For
`aCtl.maxiter > 1`, `qOut.model` reports which of `"AIDS"`/`"QUAIDS"` was
actually fit.

**Convergence is not guaranteed** for the iterated estimator. A real,
committed 200-seed sweep (`tests/quaids_convergence_sweep.e` -- run it
yourself with `tests/run_convergence_sweep.ps1`) measured, at default
settings: iterated AIDS fails (never converges, or converges to a
self-consistent but wrong answer) 58% of the time; QUAIDS 76%. An
optional damping control can help:

```gauss
aCtl.relax = .75;   // default is 1 (no damping); .75 measurably reduced
                    // the failure rate in the 200-seed sweep above
```

`aCtl.relax` under-relaxes the fixed-point update (`b_new = relax*b +
(1-relax)*b_old` each iteration); more aggressive damping (`.5`, `.3`)
did not help further in testing and often made things worse. This is a
modest, evidence-backed mitigation, not a guarantee -- always check
`qOut.converged` and `qOut.iterations` after any iterated fit before
trusting the result.

**What `qOut.converged == 1` proves, and what it does not**: for an
iterated fit it means the relative parameter change at the last iteration
was at most `aCtl.err`, possibly on the final allowed iteration -- nothing
more (a one-step fit, `aCtl.maxiter = 1`, always reports `converged = 1`
with 0 iterations). It does **not** prove the fixed
point found is unique or that it is the fixed point you intended -- the
sweep's own "converged-but-wrong" bucket (19%/21.5% above) is exactly a fit
that passes this tolerance test while landing far from the true answer.
Naive successive-substitution on this nonlinear FGLS system can have
multiple fixed points for a bad price draw; no amount of tolerance
tightening or damping changes which basin of attraction a given dataset's
iteration falls into. This caveat is specific to `aCtl.maxiter > 1`;
LA-AIDS (`aCtl.linear = 1`, `aCtl.maxiter = 1`) has no iteration to fail and `qOut.converged`
is unconditionally `1` there.

The same convergence risk propagates to every procedure that internally
refits this estimator on an iterated base model: `quaidsZeroFit`'s
zero-share correction, and every bootstrap/replicate-weight procedure
(`quaidsCurvatureBootstrapFit`, `quaidsRobustBootstrapFit`,
`quaidsReplicateWeightFit`) -- see their own sections below and the
[Feature Support Matrix's Support Tier
Summary](FEATURE_SUPPORT_MATRIX.md#support-tier-summary) for the complete,
component-by-component tier list (LA-AIDS, iterated AIDS, QUAIDS,
zero-share correction, curvature imposition, and bootstrap/replicate
procedures). For checking an individual iterated fit, see
[Checking Solution Stability](#checking-solution-stability-iterated-aidsquaids)
below.

## Checking Solution Stability (Iterated AIDS/QUAIDS)

Because a converged iterated fit can still be a wrong fixed point, 0.6.0
adds a two-tier stability diagnostic. Neither tier changes the fit
or returns other estimates.

**Cheap tier, after every iterated fit.**
[quaidsStabilityDiagnostics](command-reference/quaidsStabilityDiagnostics.md)
reads the returned structure only: no data, no refit.

```gauss
qOut = quaidsFit(w, intcpt, prices, totexp, instr, aCtl);
sdOut = quaidsStabilityDiagnostics(qOut);
print sdOut.statusLabel;
```

A status other than `NO-CAUTION` (`0`) or `NOT-ITERATED` (`7`, LA-AIDS) is a
visible sign that the fit should not be used as is. `NO-CAUTION` is **not**
evidence of correctness. Stability is not established by this tier, and on
the development seeds it detected none of the structurally wrong AIDS fits.

**Multi-start tier, when the result matters.**
[quaidsStabilityMultiStart](command-reference/quaidsStabilityMultiStart.md)
takes the same data and control structure. It refits your configuration,
runs 8 fixed restarts and a direct-LM criterion probe, and compares
candidates by an exact criterion. The probe is a reference criterion only;
no candidate is ever returned as an estimate.

```gauss
msOut = quaidsStabilityMultiStart(w, intcpt, prices, totexp, instr, aCtl);
print msOut.statusLabel;
print msOut.startStable;
```

`startStable = 0` (`DOMINATED`, `MULTIPLE-SOLUTIONS`, `PROBE-FAILED`, or an
earlier failure) means stability is not established: do not treat the
post-estimation output as routine. `startStable = 1` means only that no
instability was observed on this fixed grid. It is **not** proof of
correctness, uniqueness or global optimality. The cost is up to 8 complete
fits plus the probe; on the development seeds that was a few seconds per
call.

**What each flag proves:**

| Flag | Proves | Does not prove |
| --- | --- | --- |
| `qOut.converged == 1` | the iteration met `aCtl.err` within `aCtl.maxiter` | that the fixed point is the intended one |
| cheap `NO-CAUTION` | no visible sign of failure in the returned structure | stability, or correctness |
| `startStable == 1` | no instability observed on the fixed 8-restart grid plus probe | correctness, uniqueness, global optimality, valid standard errors |
| `outsideEvidence == 0` | the call used the evidence configuration (homogeneity imposed, unweighted; for multi-start only, also the default `b0`) | that your data are inside the evidence envelope |

**Workflow helpers.** `quaidsWorkflowFit()`, `quaidsWorkflowScenarioFit()`
and `quaidsSurveyWorkflowFit()` always run the cheap tier and echo it in
`wfOut.stabilityStatus` and `wfOut.stabilityLabel`. `wfOut.stabilityEstablished`
is always `0`, because these helpers never run the multi-start tier. This is
additive: `wfOut.postValid` still means only that the core fit converged.
Label workflow output "stability not established" unless you run
`quaidsStabilityMultiStart()` yourself and it returns `startStable = 1`.

**Known limitations.**
- A fit that is wrong only in the nuisance `u` row (with its structural
  coefficients close to the truth) is usually not flagged.
- Weighted and unconstrained (homogeneity not imposed) fits are run, not rejected. The multi-start tier
  then does not run the probe, so it always returns `startStable = 0`
  (`PROBE-FAILED` unless an earlier status applies), and both tiers set
  `outsideEvidence = 1`. A user `b0` sets
  `outsideEvidence = 1` in the multi-start tier; the cheap tier cannot see
  it.

**Evidence status.** The tolerances were calibrated on development seeds
1-30 of one synthetic DGP family (N = 5, T = 3000). On those seeds,
labelled as development evidence and not as a detection rate, the
multi-start tier flagged:
- all 6 structurally wrong converged fits;
- 1 of 3 fits wrong only in the `u` row;
- none of the 19 clean correct fits.

The held-out evaluation (independently reviewed;
[results](https://github.com/ec78/gauss-aids-model/blob/master/dev/experiments/pr202_stability_d5/RESULTS.md)) **failed the binding false-alarm gate (at most 10% of correct fits flagged) for QUAIDS**:
13/95 = 13.7% (CP95 7.5-22.3%) of correctly converged QUAIDS fits were
flagged, above the 10% ceiling. AIDS passed at 2/159 = 1.3%. Every
known-wrong structural case was detected (AIDS 27/27, QUAIDS 51/51); fits
wrong only in the `u` row were never flagged (0/57); the cheap tier alone
does not detect wrong fits. Under the protocol's fail rule iterated AIDS
and QUAIDS stay Experimental and the diagnostic carries no production
claim. No revision of the diagnostic or its protocol is planned. All real
data
are outside the evidence envelope.

## Instrumental Variables (default) and Exogenous Mode

By default `quaidsFit()`, `quaids()`, and `quaidsFull()` treat log total
expenditure as endogenous and instrument it via a control-function
approach: the first-stage residual `u` enters every share equation.
Provide at least one instrument column; provide more than one
(`ninst > nu`, where `nu` is the number of endogenous total-expenditure
regressors) to activate the overidentification test
(`qOut.overidValid`/`qOut.overidGamma`/`qOut.overidFstat`/`qOut.overidPvf`).
In the default IV mode `instr = 0` is an error.

**Check the instruments and the test.** Two reports go with the IV fit
(all **Experimental**):

- [quaidsWeakIVFit](command-reference/quaidsWeakIVFit.md): the classical
  and robust (HC1/CR1) excluded-instrument partial F of the first stage,
  the partial R-squared, and Stock-Yogo critical values as guidance only
  (they are derived for linear 2SLS with homoskedastic errors, not for this
  control-function system). `quaidsPreflight()`'s `weakIV` flag uses the
  same partial F.
- [quaidsExogeneityTest](command-reference/quaidsExogeneityTest.md): the
  expenditure-endogeneity test, a Wald test that the `u` coefficients of
  equations `1..n-1` are zero. A small p-value rejects exogeneity: keep the
  IV estimator. A large p-value does not prove exogeneity, especially with
  weak instruments.

[quaidsEndogeneityFit](command-reference/quaidsEndogeneityFit.md) returns
both in one call, and `quaidsWorkflowFit()`, `quaidsWorkflowScenarioFit()`
and `quaidsSurveyWorkflowFit()` report them by default (`endogTest*`,
`ivPartialF`, `ivRobustF`, `ivPartialRsq`, `ivWeak10Size`). The robust
(HC1/CR1) version of the endogeneity test is not reported in this release
(the fields are missing and a reason field says why).

```gauss
aCtl = quaidsControlCreate();
aCtl.linear = 1;
aCtl.maxiter = 1;   // LA-AIDS (Stable); set both switches
qOut = quaidsFit(w, intcpt, prices, totexp, instr, aCtl);
{ stat, pval, df } = quaidsExogeneityTest(qOut);

ivOut = quaidsWeakIVFit(intcpt, prices, totexp, instr);
call printQuaidsWeakIV(ivOut);
```

**Exogenous mode (opt-in, Experimental).**
`aCtl = quaidsSetExpenditureMode(aCtl, "exogenous");` fits the share
system without the control function (`qOut.nu = 0`, no `u` row in
`bestB`). Every such fit prints a warning, which cannot be switched off.
With instruments, the warning reports the endogeneity test from an
auxiliary IV fit (also stored in `qOut.endogTest*`); with `instr = 0`
(allowed only in this mode) it says exogeneity is untested.

```gauss
aCtlEx = quaidsSetExpenditureMode(aCtl, "exogenous");
qEx = quaidsFit(w, intcpt, prices, totexp, instr, aCtlEx);   // prints the warning and the test
qEx0 = quaidsFit(w, intcpt, prices, totexp, 0, aCtlEx);      // prints the "UNTESTED" warning
```

When exogenous mode is acceptable:

- like-for-like comparisons with software or published results that do
  not instrument expenditure (for example R `micEconAids` without
  `instNames`);
- the endogeneity test does not reject **and** the instruments are not
  weak (check the partial F), and you accept that a non-rejection is not
  proof.

When it is not: when the test rejects; when there are no credible
instruments and the question depends on income effects; or to make an
iterated fit converge or to get different numbers. Exogenous mode removes
the control function, not the fixed-point iteration, so iterated AIDS and
QUAIDS stay Experimental with the same convergence caveats.

Supported in exogenous mode: LA-AIDS, iterated AIDS, QUAIDS, the Wald
tests, elasticities, shares, Slutzky, welfare, robust/cluster SE, the
robust bootstrap, replicate weights, sampling weights, the workflow
helpers and `quaidsFull()` (`instrVars = 0` means no instruments). Not
supported (stop with a clear error): `quaidsZeroFit`, `quaidsTrendFit`,
`quaidsStabilityDiagnostics`/`quaidsStabilityMultiStart` and
`quaidsCurvatureFit`/`quaidsCurvatureBootstrapFit`. `quaidsTVPFit()`
remains exogenous by construction, with no warning (see its page). The
`pubtable` adapter does not yet print the expenditure mode or the test.
Full example: `examples/15_exogenous_and_endogeneity.e`; method:
[methodology notes](METHODOLOGY_NOTES.md#expenditure-endogeneity-test-and-weak-instrument-statistics).

## Homogeneity, Symmetry, and Overidentification

Use `aCtl = quaidsSetHomogeneity(aCtl, 1)` (the default) to impose homogeneity via
minimum-distance FGLS and additionally test/report symmetry given
homogeneity (`qOut.symStat`/`qOut.symPval`) and fit a
symmetry-constrained system (`qOut.symcB`/`qOut.symcV`). Use
`aCtl = quaidsSetHomogeneity(aCtl, 0)` to fit unconstrained instead -- required before
calling the standalone Wald tests:

```gauss
aCtl = quaidsControlCreate();
aCtl.linear = 1;
aCtl.maxiter = 1;   // LA-AIDS (Stable); set both switches
aCtl = quaidsSetHomogeneity(aCtl, 0);

qOut = quaidsFit(w, intcpt, prices, totexp, instr, aCtl);

{ statH, pvalH, dfH } = quaidsHomogeneityTest(qOut);
{ statJ, pvalJ, dfJ } = quaidsJointTest(qOut);
```

Both [quaidsHomogeneityTest](command-reference/quaidsHomogeneityTest.md)
and [quaidsJointTest](command-reference/quaidsJointTest.md) error clearly
if called on a `qOut.homogeneous == 1` fit.

## Is QUAIDS Needed? (`quaidsQuadraticTest`)

[quaidsQuadraticTest](command-reference/quaidsQuadraticTest.md) is a Wald
test that the quadratic log-expenditure coefficients are all zero. It
needs its own fit: one that has the quadratic term (`aCtl.linear = 0`) and
is unconstrained (homogeneity not imposed), so the LA-AIDS `qOut` above
cannot be reused. Fit it separately, here as iterated QUAIDS, which is
Experimental, so check convergence first (as in
`examples/04_hypothesis_tests.e`):

```gauss
aCtlQ = quaidsControlCreate();
aCtlQ.linear = 0;      // with the quadratic term ...
aCtlQ.maxiter = 100;   // ... and the iterated translog index: QUAIDS
aCtlQ = quaidsSetHomogeneity(aCtlQ, 0);

qOutQ = quaidsFit(w, intcpt, prices, totexp, instr, aCtlQ);
if not qOutQ.converged;
    print "QUAIDS did not converge -- do not read the quadratic-term test.";
    end;
endif;

{ statQ, pvalQ, dfQ } = quaidsQuadraticTest(qOutQ);
if pvalQ > 0.05;
    print "Insufficient evidence of a quadratic term.";
endif;
```

Not rejecting is insufficient evidence of a quadratic term, not evidence
that a model without it fits equally well. It supports considering
iterated AIDS (`aCtl.linear = 1` with the same iterated index). Choosing
LA-AIDS is a separate decision: it also replaces the translog index by the
Stone index, trading approximation bias for the Stable tier (see "Choosing
A Model" above).

The test needs a fit with the quadratic term (`qOut.linear == 0`) and
without imposed homogeneity; a one-step Stone QUAIDS fit
(`aCtl.maxiter = 1`) also qualifies, but it is Experimental and is not
LA-AIDS.

## Elasticities At Any Point

[quaidsElasFit](command-reference/quaidsElasFit.md) computes elasticities
and their delta-method SEs at any evaluation point you pass it. It is
silent and returns a struct (print it with `printQuaidsElas`). The
evaluation point includes the constant: `intcpt` here is `1` followed by
the shifter values, as in `qOut.intcptFull`.

```gauss
n = qOut.n;
nint = qOut.nint;

// At the sample mean:
m_ = meanc(qOut.intcptFull~prices~totexp~w~instr);
intcptMean = m_[1:1+nint];
pricesMean = m_[1+nint+1:1+nint+n];
totexpMean = m_[1+nint+n+1];

elasOut = quaidsElasFit(qOut.bestB, qOut.bestV, intcptMean, pricesMean, totexpMean, aCtl);
call printQuaidsElas(elasOut);

// At a synthetic counterfactual -- e.g. a hypothetical 20% price increase
// on good 1, evaluated at the sample mean otherwise:
pricesCf = pricesMean;
pricesCf[1] = pricesCf[1] + ln(1.20);
elasOut = quaidsElasFit(qOut.bestB, qOut.bestV, intcptMean, pricesCf, totexpMean, aCtl);
```

Always evaluate elasticities/[quaidsSlutzky](command-reference/quaidsSlutzky.md)
against `qOut.bestB`/`qOut.bestV` -- "whichever is the most-constrained
estimate actually fit" (symmetric if homogeneity was imposed, else the
recovered unconstrained fit).

## Predicted Budget Shares At Any Point

[quaidsSharesFit](command-reference/quaidsSharesFit.md)
exposes the same model-implied share `quaidsElasFit`'s elasticities are
built on, directly, at any evaluation point -- useful for out-of-sample
prediction and policy simulation without hand-deriving the share
equation:

```gauss
sharesOut = quaidsSharesFit(qOut.bestB, qOut.bestV, intcptMean, pricesMean, totexpMean, aCtl);
call printQuaidsShares(sharesOut);

print "sum of predicted shares:" sumc(sharesOut.w);   // exactly 1, by construction
```

Reports budget shares only (`w_i`, the fraction of expenditure spent on
good `i`), not physical quantities demanded -- converting to quantities
would require assuming `prices`/`totexp` are logs of levels in mutually
consistent units, which nothing else in this library requires. `sharesOut.v`
is the full covariance of `w` (not just marginal standard errors), so
hypotheses spanning more than one good -- e.g. whether two goods' shares
differ significantly -- can be tested with the correct combined variance.

## Welfare Analysis (Compensating/Equivalent Variation)

[quaidsWelfareFit](command-reference/quaidsWelfareFit.md) computes exact
CV/EV for a hypothetical price change, holding nominal expenditure fixed
-- works for any model choice (LA-AIDS, iterated AIDS, QUAIDS), no extra
package required:

```gauss
n = qOut.n;
nint = qOut.nint;
intcptPt = meanc(qOut.intcptFull);
pricesPt0 = meanc(prices);
totexpPt0 = meanc(totexp);

// A hypothetical 5% price increase on good 1, all else unchanged:
pricesPt1 = pricesPt0;
pricesPt1[1] = pricesPt1[1] + ln(1.05);

wOut = quaidsWelfareFit(qOut.bestB, qOut.bestV, intcptPt, pricesPt0, pricesPt1, totexpPt0, aCtl);
call printQuaidsWelfare(wOut);
```

`wOut.cv`/`wOut.ev` are positive when the price change reduces welfare,
negative when it improves welfare, and exactly zero when
`pricesPt1 == pricesPt0`. See
[Methodology Notes](METHODOLOGY_NOTES.md#welfare-measures) for the exact
formula and how it was verified.

## Distributional Welfare and Incidence (Household CV/EV)

The distributional scenario engine evaluates exact CV/EV for **every
household** of a survey sample, at its own demographics, prices and total
expenditure, and aggregates the results into a survey-weighted incidence
table: who loses how much, by expenditure decile or by region, as money
and as a share of expenditure. A VAT-on-food walkthrough with LA-AIDS:

```gauss
aCtl = quaidsControlCreate();
aCtl.linear = 1;                        // LA-AIDS needs linear = 1 ...
aCtl.maxiter = 1;                       // ... and maxiter = 1; keep aCtl.alpha0 = 0
qOut = quaidsFit(w, intcpt, prices, totexp, instr, aCtl, weight);

// 1. The scenario: VAT on good 1 from 0% to 20%, full pass-through
sc = quaidsScenarioAdValorem("VAT 20% on food", zeros(1, 4), 0.2~0~0~0);

// 2. Households: exact CV/EV, first- and second-order approximations,
//    revenue and excess burden, validity flags (prints nothing)
hw = quaidsHouseholdWelfareFit(qOut.bestB, intcpt, prices, sc, totexp, aCtl);

// 3. Groups and survey design
grp = quaidsWeightedQuantileGroups(totexp, weight, 10);     // deciles
des = quaidsSurveyDesignCreate(weight);
des.strata = stratum;
des.psu = psu;

// 4. Incidence with seParam (delta method, bestV) and seDesign
inc = quaidsWelfareIncidenceFit(qOut.bestB, qOut.bestV, intcpt, prices, sc, totexp, aCtl, des, grp);
call printQuaidsIncidence(inc);
```

`inc.cv[g, 3]` is the headline number: decile `g`'s total CV as a share of
its total expenditure. `inc.cv1`/`inc.cv2` hold the same statistics for
the first-order (Laspeyres) and second-order (Banks-Blundell-Lewbel)
approximations, so the approximation error can be read across the
distribution. [quaidsScenarioWorkflowFit](command-reference/quaidsScenarioWorkflowFit.md)
does the fit, the convergence check and steps 2-4 in one call, and
[quaidsWelfareIncidence](command-reference/quaidsWelfareIncidence.md)
aggregates an existing `hw` with `seDesign` only.

Read the two standard errors as what they are. `seParam` is the
uncertainty from the estimated coefficients with the households held
fixed; `seDesign` is the sampling uncertainty of the weighted aggregation
with the coefficients held fixed. They are not added (their covariance is
not zero), and neither is a total SE. No coverage claim is made for
intervals built from either. Iterated AIDS and QUAIDS fits stay
Experimental: check `qOut.converged` and the stability diagnostics before
using their welfare numbers. Households flagged invalid
(`hw.invalidReason`) are excluded, and their weight share is reported per
group. See the [methodology notes](METHODOLOGY_NOTES.md#distributional-welfare-and-incidence)
and [example 16](../examples/16_distributional_scenarios.e).

## Imposing Curvature (Diewert-Wales)

`quaidsSlutzky()` always diagnoses curvature (Slutzky negative
semidefiniteness) but never imposes it.
[quaidsCurvatureFit](command-reference/quaidsCurvatureFit.md) can impose
it locally, at the sample mean, for LA-AIDS/AIDS (`aCtl.linear = 1`) and
QUAIDS (`aCtl.linear = 0`) too -- requires the `optmt` package either
way.

`src/quaidscurvature.src` is **not** loaded by `library quaids;` alone --
it is an optional, opt-in adapter (like the `pubtable` reporting adapter
below), since it has a hard compile-time dependency on `optmt`'s struct
types and core estimation needs no external package at all:

```gauss
library optmt, quaids;
#include quaidscurvature.src

aCtl = quaidsControlCreate();
aCtl.linear = 1;         // or 0 for QUAIDS
aCtl.maxiter = 100;
aCtl = quaidsSetHomogeneity(aCtl, 1); // required -- quaidsCurvatureFit needs a
                        // homogeneity+symmetry-constrained starting fit

qOut = quaidsFit(w, intcpt, prices, totexp, instr, aCtl);

aCtl.relax = .25;    // recommended for QUAIDS -- its curvature outer
                     // loop is measurably less stable than AIDS's own;
                     // undamped (relax=1, the default) runs can diverge.
                     // Not needed for AIDS.

cOut = quaidsCurvatureFit(qOut, w, prices, totexp, aCtl);
call printQuaidsCurvature(cOut);

print "Slutzky eigenvalues at the sample mean:" cOut.eigenvalues';  // all <= 0
```

For QUAIDS, `cOut.b`/`cOut.se` gain a trailing `lambda` row (no `u` row
either way -- see [quaidsCurvatureFit](command-reference/quaidsCurvatureFit.md)).
See the [Limitations section](#limitations) below for the standard-error
caveat, which applies to both models.

## Zero Budget Shares (Corner Solutions)

Real survey/microdata routinely has corner solutions -- some households
report zero expenditure on some goods. Fitting [quaidsFit](command-reference/quaidsFit.md)
directly on such data is a known source of bias, since the linear/log-
linear share equation has no mechanism for a censored dependent variable.
[quaidsZeroFit](command-reference/quaidsZeroFit.md) corrects for this via
the Shonkwiler & Yen (1999) two-step procedure -- a per-good first-stage
probit (the probability of a non-zero share) followed by a corrected
second-stage GLS fit:

```gauss
aCtl = quaidsControlCreate();
aCtl.linear = 0;          // 1 for AIDS, 0 for QUAIDS
aCtl.maxiter = 100;
aCtl = quaidsSetHomogeneity(aCtl, 1); // 1 to impose homogeneity/symmetry; 0 unconstrained

zOut = quaidsZeroFit(w, intcpt, prices, totexp, instr, aCtl);
call printQuaidsZero(zOut);

print "fraction of zero shares per good:" zOut.shareZeroFrac';
```

`zOut.b`'s trailing `n x n` block (`delta`) is the estimated own-good
hazard coefficient, restricted to be diagonal (each good's correction only
depends on its own censoring probability) by construction.
`aCtl = quaidsSetHomogeneity(aCtl, 1)` (shown above, and `quaidsControlCreate()`'s own
default) additionally imposes homogeneity and symmetry on top of the
correction; `aCtl = quaidsSetHomogeneity(aCtl, 0)` leaves every good directly,
independently estimated. See
[Methodology Notes](METHODOLOGY_NOTES.md#zero-budget-share-correction-shonkwiler-yen)
for the full derivation and the [Limitations section](#limitations) below
for what remains a real, documented simplification either way (a
simplified standard-error formula, and adding-up not holding exactly for
the corrected coefficients -- a real property of the method itself, not a
bug).

## Robust and Cluster-Robust Standard Errors

[quaidsRobustFit](command-reference/quaidsRobustFit.md) generalizes every
other covariance in this library (which are all built on a pooled,
homoskedastic `S = sse/nobs`) to a heteroskedasticity-robust or
cluster-robust sandwich, given an already-fitted `qOut`:

```gauss
qOut = quaidsFit(w, intcpt, prices, totexp, instr, aCtl);

// Heteroskedasticity-robust (clusterId omitted -- defaults to 0):
rOut = quaidsRobustFit(qOut, w, prices, totexp, aCtl);
call printQuaidsRobust(rOut);

// Cluster-robust (householdId is a Tx1 vector of group labels):
rOutCluster = quaidsRobustFit(qOut, w, prices, totexp, aCtl, clusterId=householdId);
call printQuaidsRobust(rOutCluster);
```

Robust and cluster-robust are the same formula -- `clusterId = 0` means
heteroskedasticity-robust (every observation is its own cluster); a
supplied `Tx1` vector of group labels means cluster-robust with a CR1
small-sample correction.

A cluster-aware bootstrap is also available, resampling whole clusters
(or plain rows, when `clusterId` is unset) and refitting
[quaidsFit](command-reference/quaidsFit.md) on each resample:

```gauss
rbOut = quaidsRobustBootstrapFit(w, intcpt, prices, totexp, instr, aCtl, 200, clusterId=householdId, seed=42);
call printQuaidsRobustBootstrap(rbOut);
```

For shares, elasticities, or welfare, expand the reduced robust covariance
back into `qOut.bestB`'s full coefficient basis before calling the
delta-method post-estimation procs:

```gauss
{ bR, vR } = quaidsRobustCovariance(qOut, rOutCluster, aCtl);

sharesR = quaidsSharesFit(bR, vR, intcptPt, pricesPt, totexpPt, aCtl);
elasR = quaidsElasFit(bR, vR, intcptPt, pricesPt, totexpPt, aCtl);
welfareR = quaidsWelfareFit(bR, vR, intcptPt, pricesPt0, pricesPt1, totexpPt0, aCtl);

{ bB, vB } = quaidsRobustBootstrapCovariance(qOut, rbOut, aCtl);
sharesB = quaidsSharesFit(bB, vB, intcptPt, pricesPt, totexpPt, aCtl);
```

**A real, important caveat, found empirically**:
[quaidsRobustFit](command-reference/quaidsRobustFit.md)'s closed-form
sandwich uses a *simplified* bread (per-equation `inv(X'X)`, not the
nonlinear-price-index-feedback Jacobian correction
[quaidsFit](command-reference/quaidsFit.md) itself uses, and without the
restriction stage or first-stage variance). For LA-AIDS/QUAIDS with
`aCtl.maxiter = 1` and `quaidsSetHomogeneity(aCtl, 0)` it is exactly the HC1/CR1
OLS sandwich, checked against R's `sandwich` package.
**In 0.6.0 and earlier, robust and cluster-robust SE were about
`sqrt(nobs)` too large** (robust tests far too conservative); the "often
10-100x larger than `qOut`'s SE" gap that earlier versions of this guide
described as expected was that bug, fixed in 0.6.1.
`quaidsRobustBootstrapFit`'s `seBoot`, which resamples the *actual*
estimator, includes the terms the simplified bread omits. See
[Methodology Notes](METHODOLOGY_NOTES.md#robust-and-cluster-robust-standard-errors)
for the full derivation.

The reduced coefficient table only covers the `n1` independently-estimated
equations (equation `n` is recovered via adding-up, matching every other
diagnostic in this library). Use `quaidsRobustCovariance()` or
`quaidsRobustBootstrapCovariance()` for the full-basis covariance needed
by shares, elasticities, and welfare.

## Replicate-Weight (Jackknife/BRR) Standard Errors

Use [quaidsReplicateWeightFit](command-reference/quaidsReplicateWeightFit.md)
when your survey extract ships **pre-computed replicate weight columns**
(a common design for household-expenditure surveys) rather than requiring
you to implement your own resampling scheme:

```gauss
// replicateWeights: TxR matrix, one alternate Tx1 weight column per
// replicate, supplied by your survey's own documentation. scaleFactorJK1
// is that design's own prescribed scale factor -- e.g. (R-1)/R for a
// standard JK1 delete-one-PSU jackknife.
rOut = quaidsReplicateWeightFit(w, intcpt, prices, totexp, instr, aCtl,
    replicateWeights, scaleFactorJK1, weight=surveyWeight, method="JK1");

call printQuaidsReplicateWeight(rOut);
print "completed:" rOut.nCompleted "failed:" rOut.nFailed;
```

This is a genuinely different inference approach from
[quaidsRobustFit](command-reference/quaidsRobustFit.md)'s closed-form
sandwich or [quaidsRobustBootstrapFit](command-reference/quaidsRobustBootstrapFit.md)'s
own resampling bootstrap -- it refits
[quaidsFit](command-reference/quaidsFit.md) once per **caller-supplied**
replicate weight column (not a random resample), and combines the results
using the general linearized replication-variance formula
`V = sum_r c_r * vec(b_r - b_full) * vec(b_r - b_full)'`. This proc does
not implement or auto-detect jackknife, BRR, or any other specific
design -- `replicateWeights` and `scaleFactor` are always required,
caller-supplied inputs, matching this library's own established "never
silently guess an inference-affecting parameter" discipline (the same
rule `quaidsCurvatureBootstrapFit`'s own `B` already follows).

A real, practical advantage over `quaidsRobustFit()`: `rOut.b`/`rOut.v`
are already in `quaidsFit()`'s own full `bestB` basis, so they feed
directly into `quaidsSharesFit()`/`quaidsElasFit()`/`quaidsWelfareFit()`
with no separate expansion step (`quaidsRobustCovariance()` has no
counterpart needed here). See
[Methodology Notes](METHODOLOGY_NOTES.md#replicate-weight-jackknifebrr-variance-estimation)
for the full derivation, including a real, non-trappable crash mode found
and guarded against while building this (a replicate weight concentrated
on too few effectively-weighted rows).

## Reporting (`pubtable`)

`src/pubtable_quaids.src` is an optional adapter onto the `pubtable`
package for LaTeX/Markdown/CSV/RTF/HTML/XLSX table export. It is **not**
loaded by `library quaids;` -- `#include` it directly after both `quaids`
and `pubtable` are available:

```gauss
library pubtable, quaids;
#include quaids.sdf
#include pubtable_quaids.src

coefTbl = ptFromQuaids(qOut);
call ptExport(coefTbl, "results.tex");

elasTbls = ptTablesFromQuaidsElas(elasOut);   // 3x1: income, uncompensated, compensated
call ptExport(elasTbls[1], "income_elasticities.md");

workflowTbls = ptTablesFromQuaidsWorkflow(wfOut);  // shares + elasticity tables, plus welfare if present
call ptExport(workflowTbls[1], "workflow_shares.md");
```

See the [command reference](COMMAND_REFERENCE.md#reporting-optional-requires-pubtable)
for each adapter proc, and `examples/13_pubtable_reporting.e` for a full
runnable example.

## TVP Diagnostics (optional, `sslib`)

After a [quaidsTVPFit](command-reference/quaidsTVPFit.md), run the cheap
diagnostic first. It reads the completed result only; it performs no refit and
no extra Kalman-filter call:

```gauss
tvOut = quaidsTVPFit(w, prices, totexp, H, q0, tvpCtl);
dOut = quaidsTVPDiagnostics(tvOut);

print dOut.statusLabel;
if not dOut.fitOk;
    print "Do not use this fit: the Q optimizer did not converge.";
endif;
```

`SCALE-CAUTION` means that at least one fitted process variance is below
`scaleRatio*q0` (default ratio `1e-3`). Because `q0` is caller-chosen, this is
a practical start-relative warning, not a test that a variance is zero.

When the cost is justified, the multi-start diagnostic runs three complete,
sequential fits from the fixed `0.1x`, `1x`, and `10x` starts:

```gauss
tvpCtl.maxIters = 500;
tvpCtl.maxTime = 5;
msOut = quaidsTVPMultiStartDiagnostics(w, prices, totexp, H, q0, tvpCtl);

print msOut.statusLabel;
print msOut.multipliers~msOut.retcodes~msOut.loglikelihoods;
```

The worst-case optimizer budget is about three times the per-fit caps. A
`START-STABLE-OBSERVED` result means that these three fits converged and their
fixed-`Q` filter likelihoods agree within `1e-6*nobs`; it does not establish a
global optimum or `Q` identification. Fitted `Q` vectors need not agree, and
`SCALE-CAUTION` can coexist with `startStable == 1`. See the full pages for
[quaidsTVPDiagnostics](command-reference/quaidsTVPDiagnostics.md) and
[quaidsTVPMultiStartDiagnostics](command-reference/quaidsTVPMultiStartDiagnostics.md).

## Limitations

See the [Troubleshooting and Interpretation Guide](TROUBLESHOOTING_GUIDE.md)
for which result fields establish validity for each proc below, and for
a symptom-to-action table covering errors this section doesn't.

- Curvature **imposition** ([quaidsCurvatureFit](command-reference/quaidsCurvatureFit.md))
  is available for LA-AIDS/AIDS and QUAIDS, at the sample mean, and its
  standard errors are a simplified delta-method approximation that is
  known to be unreliable when the estimated Cholesky factor has boundary
  (near-zero) entries -- see the [Methodology Notes](METHODOLOGY_NOTES.md#curvature-imposition-diewert-wales)
  for why this happens and why point estimates and the exact curvature
  property are unaffected. [quaidsCurvatureBootstrapFit](command-reference/quaidsCurvatureBootstrapFit.md)
  offers a bootstrap alternative that does not share this
  weakness, reported alongside (not replacing) the delta-method SE --
  see [printQuaidsCurvatureBootstrap](command-reference/printQuaidsCurvatureBootstrap.md).
  It has no default replication count: a single AIDS curvature fit takes
  under a second, but a single QUAIDS curvature fit takes several seconds,
  so a conventional replication count (200-1000) can mean anywhere from a
  few minutes to a couple of hours depending on the model -- choose `B`
  deliberately. For QUAIDS, `aCtl.relax` is effectively required (its
  curvature outer loop is measurably less stable than AIDS's own), and
  there is no known-curvature-consistent synthetic fixture to validate
  true-parameter recovery against (unlike AIDS) --
  `tests/quaids_curvature_test.e`'s QUAIDS checks validate convergence/
  exact NSD/shape instead, a real but weaker tier of evidence.
  [quaidsCurvatureBootstrapCI](command-reference/quaidsCurvatureBootstrapCI.md)
  computes percentile confidence intervals directly from
  `quaidsCurvatureBootstrapFit()`'s raw draws (`bootOut.bBoot`) -- no new
  resampling needed, but intervals from a small `B` are correspondingly
  crude.
- No guaranteed convergence for the iterated estimator (or the curvature-
  constrained outer iteration built on top of it) -- see "Choosing A
  Model" above. `aCtl.relax` is an evidence-backed, opt-in
  mitigation, not a fix.
- IV is the default. The opt-in exogenous-expenditure mode is
  Experimental, always prints a warning, and is not supported by
  `quaidsZeroFit`, `quaidsTrendFit`, the stability diagnostics or curvature
  imposition (see
  [Instrumental Variables (default) and Exogenous Mode](#instrumental-variables-default-and-exogenous-mode)).
- [quaidsFit](command-reference/quaidsFit.md) accepts an
  optional sampling-weight argument -- a genuine weighted point estimate,
  with a matching weighted/clustered sandwich SE via
  [quaidsRobustFit](command-reference/quaidsRobustFit.md), or
  replicate-weight (jackknife/BRR-style) SE via
  [quaidsReplicateWeightFit](command-reference/quaidsReplicateWeightFit.md)
  (always against caller-supplied replicate columns and
  scale factor -- no design is auto-detected). Strata, PSUs and a
  finite-population correction (FPC) enter only the design-based SE
  (`seDesign`) of distributional incidence tables; the parameter
  estimates and their covariance support sampling weights, clusters and
  replicate weights, but not strata or FPC.
  [quaidsSurveyWorkflowFit](command-reference/quaidsSurveyWorkflowFit.md)
  wires the same base weight into both the estimator and the workflow's
  representative evaluation point.
- [quaidsReplicateWeightFit](command-reference/quaidsReplicateWeightFit.md)
  does not retry a replicate that fails to converge (fixed,
  caller-supplied columns cannot be redrawn) -- a failed replicate is
  simply dropped from the variance sum, a documented simplification since
  the formal JK1/BRR literature does not define a missing-replicate
  adjustment this library implements. A replicate whose effective sample
  size falls below a defensive `2x`-design-columns heuristic is skipped
  before ever calling `quaidsFit()`, avoiding a real, non-trappable
  `error G0058` crash mode -- see the
  [Methodology Notes](METHODOLOGY_NOTES.md#replicate-weight-jackknifebrr-variance-estimation).
- [quaidsZeroFit](command-reference/quaidsZeroFit.md)
  supports unconstrained estimation and homogeneity/symmetry imposition via
  `quaidsSetHomogeneity`, but reports a simplified standard error that does not
  account for the nonlinear
  translog-price-index feedback or first-stage probit/IV generated-
  regressor uncertainty. Adding-up does not hold exactly for its corrected
  coefficients, a real property of the Shonkwiler-Yen method itself. Its
  first-stage probit relies on GAUSS's built-in `glm()`, which can
  hard-crash (not just fail to converge) on some degenerate inputs -- a
  known, non-trappable failure mode.
- [quaidsRobustFit](command-reference/quaidsRobustFit.md)
  uses a simplified bread (no price-index Jacobian, restriction stage or
  first-stage variance -- see that proc's own Remarks). In 0.6.0 and
  earlier its `se` were about `sqrt(nobs)` too large; fixed in 0.6.1.
  [quaidsRobustBootstrapFit](command-reference/quaidsRobustBootstrapFit.md)'s
  bootstrap SE includes the omitted terms. Neither proc's covariance
  propagates automatically into `qOut.symcV` or into elasticities/shares/
  welfare's own delta-method SEs.
