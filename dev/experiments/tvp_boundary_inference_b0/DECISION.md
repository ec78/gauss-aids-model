# TVP-AIDS Phase B0: boundary-aware Q inference design

_Decision recorded 2026-10-23. This is a private feasibility design. It
changes no shipped source, API, documentation, example, package metadata or
release claim._

## Decision

The next bounded research step is a **conditional parametric-bootstrap
calibration of profile likelihood-ratio (LR) statistics for prespecified
groups of diagonal Q elements**. Phase B1 will exercise only two hypotheses
on one small `n1=2`, `tobs=200` design:

1. global no/near-zero time variation: every diagonal Q element is fixed at
   the numerical floor;
2. no/near-zero gamma variation: the gamma block is fixed at the floor while
   alpha and beta Q elements are reoptimized.

Phase B1 is an implementation and cost pilot, not an inferential result. It
will not report a production p-value, confidence interval, significance
decision, coverage claim or test-size claim.

Performance work is deferred. Phase S0 established that the available
analytic score is correct but slower in 7 of 9 measured cells. The remaining
speed candidates require an upstream `ind`-aware SSLib objective, a different
score algorithm, or a different CMLMT strategy. Boundary inference addresses
an observed correctness/interpretation limit without first requiring one of
those material optimizer changes.

## Why regular inference is not acceptable

Q0 supplies direct evidence of non-regular geometry:

- the four known-truth endpoints have zero to two fitted Q elements at the
  boundary, and their flat log-Q Hessian directions coincide with those
  elements;
- individual interior elements can also be weak while the joint Q scale is
  sharp;
- the P6 anchor is a full corner: all 12 elements are boundary-like, the
  all-floor model loses only 0.112 total log likelihood, and 10 of 12 log-Q
  Hessian directions are flat;
- group profile losses vary materially across realizations, including small
  alpha and beta losses in one known-truth endpoint.

Consequently, an inverse-Hessian/Wald interval is not meaningful at these
corners, and Wilks' ordinary chi-square calibration is not justified. Boundary
LR limits can be mixtures determined by the feasible cone and nuisance
structure, rather than a universal chi-square law [1, 2]. Even in the simpler
one-variance-component linear mixed-model case, the finite-sample LR law can
differ from commonly quoted boundary mixtures [3].

A hand-coded chi-bar-square calibration is not selected for this prototype.
The diagonal Q has 7 elements at `n1=2` and 12 at `n1=3`; group nulls place
several components on a corner, other Q groups remain nuisance parameters,
and weak/flat directions change by endpoint. The required cone weights would
therefore be design- and nuisance-dependent. Estimating those weights would be
a second method-development project, not a small extension of Q0.

Profile LR is retained as the statistic because Q0 already validated the
constrained-refit mechanism against the shipped objective. A parametric
bootstrap is selected as the smallest way to carry the fitted design,
nuisance estimates, numerical floor and complete optimization path into a
reference distribution. This is a feasibility choice, not a claim that an
ordinary boundary bootstrap is automatically valid: covariance-component
bootstrap behavior at a boundary itself requires validation [4].

## Estimands and hypotheses

Let `q` be the diagonal of Q in the existing reduced-state ordering and let
`G_alpha`, `G_gamma` and `G_beta` be the three existing Q0 index groups. Let

```text
q_scale = 0.1 * mean(diag(H))
q_floor = 1e-12 * q_scale
```

for every constrained element. This matches the shipped starting-scale rule
and Q0's relative floor convention. In B1, "zero" always means this recorded
near-zero numerical null. It must not be described as mathematically exact
`Q = 0` without a separate floor-sensitivity result.

For a prespecified group `G`, define

```text
H0(G): q_j = q_floor for j in G; q_j >= 0 otherwise
H1(G): q_j >= 0 for every j
LR(G) = max(0, 2 * (LL_H1 - LL_H0))
```

where both maxima use the same exact-diffuse filter likelihood, fixed H,
positive-variance transform, CMLMT settings, caps and deterministic start
policy. `H0(all)` is the global hypothesis; `H0(G_gamma)` is the group pilot.
Alpha and beta Q elements are nuisance parameters under the gamma null and
are reoptimized. H remains fixed because that is the scope of the released
TVP estimator and all preceding TVP evidence.

No elementwise test is proposed. Q0 shows that elementwise directions can be
flat and can trade off across groups; spending bootstrap fits on seven or
twelve separately selected hypotheses would also invite multiplicity claims
that B1 is not designed to support.

## Conditional bootstrap algorithm

For each of the two prespecified hypotheses:

1. Fit the constrained null from the fixed 0.1x, 1x and 10x common-scale
   starts. Retain the valid converged fit with greatest total LL. If the
   valid-start LL gap exceeds the D3/D5 tolerance, the hypothesis is
   operationally unresolved and stops.
2. Fit the unrestricted alternative by the same start policy and calculate
   the observed LR. Negative differences within numeric tolerance are clipped
   to zero and counted; a larger negative difference is a failure.
3. Use the constrained-null smoothed state at period 1 as the fixed simulation
   initial state. Freeze and test the exact smoother call before any bootstrap
   draw.
4. With Z and H held fixed, set that initial state deterministically. For
   `t=2,...,T`, draw state innovations from the constrained diagonal Q and
   observation innovations from H, then construct simulated y from the same
   state-space equations. Each replicate receives a prespecified seed.
5. Refit both null and alternative to each simulated dataset with exactly the
   same objective, starts, caps, validity checks and best-valid-LL rule used on
   the observed data. For the global null, the null has no free Q element and
   needs likelihood evaluation rather than optimization.
6. Store every fit outcome. For a purely descriptive Monte Carlo tail
   fraction use `(1 + count(LR_b >= LR_obs)) / (B + 1)`, but label it
   `pilotTailFraction`, not `pValue`.

### Diffuse-initialization limitation

The fitted likelihood uses exact diffuse initialization because a random-walk
state has no stationary proper prior. An improper diffuse prior cannot be
sampled. B1 therefore conditions simulation on a constrained-null initial
state estimate while refitting with the existing exact-diffuse likelihood.
This mismatch is deliberate and must be visible in every result. B1 may show
that the algorithm is reproducible and computationally feasible; it cannot by
itself establish unconditional size or validate a public test.

A later B2 would have to compare at least two prespecified initial-state
treatments (for example, fixed constrained-null state versus a documented
proper approximation) on static-null simulations before an inferential API
could be considered.

## Determinism, validity and accounting

- Use a checked-in seed table; do not advance or inherit caller RNG state.
- Derive state and observation draws from separate recorded seed streams.
- Run one GAUSS process at a time and record GAUSS, QUAIDS and SSLib versions.
- A valid fit requires a finite total LL, finite strictly positive returned Q
  for free elements, the expected vector dimensions and `retcode == 0`.
- Retain all start results. The best valid LL defines the arm endpoint; start
  gaps remain diagnostics and never silently change the statistic.
- Record attempted, completed, invalid, capped and timed-out replicates
  separately. Never remove a failed replicate from the denominator and
  silently replace it.
- Record small negative raw LR values before clipping. The clip tolerance is
  frozen before measurement.
- Evaluate the observed-data null at both `1e-12 * q_scale` and
  `1e-10 * q_scale`. A material LR change stops the bootstrap before draws;
  B1 does not double the bootstrap grid to hide floor sensitivity.
- Preserve the Q0 files byte-for-byte. B1 may copy and adapt its private
  reduced-fit logic into a new directory, but must not edit frozen Q0 evidence.

## B1 bounded pilot

### Cell

- `n1=2`, `tobs=200`, fixed oracle H;
- one prespecified observed design/data seed already retained by Phase Q0;
- hypotheses: global and gamma group only;
- `B=7` bootstrap replicates per hypothesis;
- fixed bootstrap seeds listed in the frozen protocol;
- one process; no `n1=3`, `n1=4`, P6 anchor, alternate H rule, elementwise
  test, interval inversion or public example.

Every optimized arm uses the same three fixed starts. This requires 21
unrestricted fits for the seven global-null replicates and 42
constrained/unrestricted fits for the seven gamma-null replicates. The shared
observed unrestricted arm and observed gamma-null arm add six fits. The hard
ceiling is therefore **69 optimized fits**; fixed-Q global-null likelihood
evaluations do not count as optimized fits. Phase S0's small-cell timings
suggest the ordinary case should be minutes, but boundary fits can be much
slower, so the protocol gets a **45-minute wall-clock cap** rather than a
speed promise.

`B=7` only gives tail-fraction steps of 0.125. It is sufficient to test
mechanics, determinism, failure accounting and cost while retaining the
validated three-start policy in every arm. It is deliberately too small for a
publishable tail probability or size statement.

### Required gates

Before measurement:

1. strict SSLib v2.1.2 pin, clean frozen HEAD, Stage 6 and P5 targeted checks;
2. copied reduced-fit implementation is bit-identical to the unrestricted
   public fit when no element is fixed;
3. constrained fits return fixed elements exactly and `Fct` equals the
   independently evaluated total LL;
4. simulator zero-innovation fixture reproduces its deterministic state and
   observation path exactly;
5. seed replay produces byte-identical simulated data;
6. analyzer fixtures cover success, invalid fit, cap, timeout, clipped LR and
   floor-sensitivity stop paths.

### Stop rules

Stop B1 and report partial evidence if any occurs:

- the floor-sensitivity LR difference exceeds the frozen tolerance;
- null LL exceeds alternative LL by more than numeric tolerance;
- either observed arm has no valid converged start or violates the start-gap
  tolerance;
- more than 1 of 7 replicates for either hypothesis is invalid, capped or
  timed out;
- any replicate cannot be replayed exactly from its seed;
- strict dependency pin, source integrity, memory floor or 45-minute budget
  gate fails;
- a second host-memory kill occurs after one documented restart.

### B1 acceptance

B1 succeeds only as a feasibility result if all gates pass, at least 6 of 7
replicates complete for each hypothesis, replay is exact, failure accounting
is complete, and the projected cost of `B=199` is reported from measured
times. Success authorizes a B2 calibration/size protocol decision; it does not
authorize a shipped inference routine.

## Roadmap after B1

1. **B2 calibration design:** static-null simulations across more than one
   Z/design seed; compare initial-state treatments and floors; choose a Monte
   Carlo size target and enough replicates to support it.
2. **B3 group expansion:** only if B2 supports calibration, add alpha and beta
   group hypotheses and prespecify family-wise/multiplicity semantics.
3. **B4 API decision:** decide whether the computational cost, calibration
   evidence and limitations support an explicitly opt-in public API. Continue
   to exclude Wald Q standard errors.
4. **Performance track (independent):** first candidate should be an upstream
   SSLib objective that honors CMLMT's `ind` request and skips gradient work
   for function-only evaluations. Freeze a new speed protocol and require
   endpoint parity before timing. Do not combine this change with B1/B2, since
   it would change the refit engine while calibrating the statistic.

## References

1. Self, S. G. and Liang, K.-Y. (1987), “Asymptotic Properties of Maximum
   Likelihood Estimators and Likelihood Ratio Tests under Nonstandard
   Conditions,” *Journal of the American Statistical Association* 82,
   605–610. <https://doi.org/10.1080/01621459.1987.10478472>
2. Andrews, D. W. K. (2001), “Testing When a Parameter Is on the Boundary of
   the Maintained Hypothesis,” *Econometrica* 69, 683–734.
   <https://doi.org/10.1111/1468-0262.00210>
3. Crainiceanu, C. M. and Ruppert, D. (2004), “Likelihood Ratio Tests in
   Linear Mixed Models with One Variance Component,” *Journal of the Royal
   Statistical Society: Series B* 66, 165–185.
   <https://doi.org/10.1111/j.1467-9868.2004.00438.x>
4. Andrews, D. W. K. (2000), “Inconsistency of the Bootstrap When a Parameter
   Is on the Boundary of the Parameter Space,” *Econometrica* 68, 399–405.
   <https://doi.org/10.1111/1468-0262.00114>
