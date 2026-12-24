# TVP-AIDS speed design (roadmap stage T1)

Status: **design accepted; owner decisions Q1-Q6 taken 2026-12-23, all as
recommended (section 5.1, binding).** The independent pre-freeze review of
`ad591e3` returned "freeze after fixes". Its design findings (F7-F10, F14)
are applied below and listed in section 6, and the owner accepted all of
its recommendations. Roadmap workstream
C, stage T1 (owner decision O3: pursue a material TVP-AIDS speed-up).
Companion: the draft frozen protocol
[`TVP_SPEED_PROTOCOL.md`](TVP_SPEED_PROTOCOL.md). **No `src/` change is
part of T1.** The probes below ran from a scratch harness, now kept
(dev-only) in
[`experiments/tvp_speed_t1/`](experiments/tvp_speed_t1/README.md) with
`probe_summary.txt`. They used the installed package sources
read-only and the pinned sslib v2.1.2 (`scripts/verify_sslib_pin.ps1`
PASS on 2026-12-23). `C:\gauss26\pkgs` and `sslib.pin.json` were not
touched.

Prior evidence this design builds on:
- Phase C convergence study (`experiments/tvp_conv_study/`): 120/120
  CONV-GLOBAL, frozen endpoint tolerance `tol = 1e-6 * nobs`.
- Phase S0 speed pilot (`experiments/tvp_speed_study/RESULTS.md`): sslib's
  analytic Q gradient is correct (30/30 derivative points) but not faster.
  The reason is that each gradient evaluation costs 5-8x a plain one
  (21x at `n1 = 4`), and sslib computes it on every call because it
  ignores CMLMT's `ind`.

## 1. Profile: where `quaidsTVPFit()` spends its time

**Method.** These were short single-process `tgauss` jobs, one at a time,
under `tests/gauss26_cfg_override`. The fixtures were Phase C DGP cells
at seed 1001 (S0's pilot seed, already public, never a T2 seed) and the
P6 anchor. A scratch copy of `_quaidsTVPMLEFit()` plus sslib's
`_ssFitTVPImpl()`, line for line, added `hsec` timers around each phase
and counted objective calls. Its shipped configuration reproduces
`quaidsTVPFit()`'s endpoint exactly (same iterations and evaluation
count; LL difference 0). The machine was shared with other sessions and
had about 2 GB of free memory, so absolute seconds are noisy (plain-eval
cost varied 1.5-2x between jobs). Evaluation counts do not depend on load.

**Result.** More than 99% of `quaidsTVPFit()` wall time is the single
CMLMT call, and almost all of that is objective evaluations. Each
evaluation is one full diffuse Kalman filter pass.

| phase (n1=2, t200, oracle H, shipped start) | seconds |
|---|---|
| setup (control, model build, transform) | <= 0.005 |
| **CMLMT optimisation** | **3.2-3.5** |
| final filter pass (`tvpFinal`) | <= 0.005 |
| delta-method covariance, summary stats, residual diagnostics, `ssPrint` | <= 0.005 together |
| RTS smoother (`_quaidsTVPSmoothFit`) | 0.001-0.005 |
| whole `quaidsTVPFit()` | 2.8-3.8 (see note) |

Note (F10): the whole-`quaidsTVPFit()` time and the CMLMT time come from
separate fits, so run-to-run load noise can put the former below the
latter. The paired figures, whole then CMLMT, were:
- first probe job: 2.83 s and 3.23 s;
- second job: 3.77 s and 3.53 s.

Unit costs at the start (10-call means, this load): plain evaluation
4-5 ms (n1=2, t200), 10-11 ms (t500), 7-10 ms (n1=3, t200), 13 ms (n1=3
anchor, t500). An analytic-gradient evaluation is 4.5-7.5x a plain one.
The `Q` update is <= 0.2 ms (S0).

**Why there are so many evaluations.** `ssControlCreate()` passes
`cmlmtControlCreate()` defaults: `Algorithm = .` and `Switch = .`.
CMLMT then resolves the switch to `(3 ~ 1)`: it starts with **Newton**,
using a finite-difference Hessian, and switches between Newton and BFGS
when progress stalls. The numerical gradient is CMLMT's default
`gradMethod = .`, which `cmlmtgrad` treats as **central** differences
(F7). With that numerical gradient, each Newton iteration costs about `k^2` plain
evaluations: about 40 per iteration at `k = 7` (792 evaluations in 20
iterations) and about 83 at `k = 12` (1665 in 20). The iteration count
is already small (8-24 on the DGP cells). The cost per iteration is the
problem.

**Ruled out by the profile.**
- `CovParType = 0` (skip the covariance) leaves the evaluation count
  unchanged (792 vs 792). CMLMT reuses its last Hessian, so this gives
  no gain. (`quaidsTVPFit()` does not use `covPar` at all.)
- Post-processing and the smoother are below timer resolution, so there
  is nothing to gain there.
- A faster filter (compiled or vectorised) is out of scope: the filter
  lives in sslib, and it is already about 20-50 µs per period.

## 2. Candidates and feasibility probes

All probe numbers are one run per variant per cell, at the shipped start
(`q0 = 0.1 * mean(diag(H))`, or 10x where marked), with `maxIters = 500`.
Each "speed" ratio is the shipped CMLMT seconds divided by the candidate's
(above 1 means the candidate is faster). Evaluation counts are in
parentheses, written as total/with-gradient. ΔLL is the candidate's LL
minus the shipped LL at the fitted Q (independent filter
re-evaluation). Every probe fit returned `rc = 0`.

| cell | shipped (Newton→BFGS switch, numerical) | **A: BFGS, numerical** | B: `ind`-aware analytic, default Newton | **A+B: BFGS + `ind`-aware analytic** |
|---|---|---|---|---|
| n12 t200 oracle q1 | 3.53 s (792) | 2.52x (346) | 1.17x (162/105) | 4.90x (66/25) |
| n12 t200 static q1 | 1.61 s (616) | 1.66x (377) | 0.73x (159/105) | 2.37x (69/27) |
| n12 t500 oracle q1 | 2.90 s (469) | 1.16x (359) | **0.50x** (136/89) | 1.67x (65/26) |
| n12 t200 oracle q10 | 3.84 s (856) | 1.72x (463) | 1.73x (198/121) | 4.17x (85/32) |
| n13 t200 oracle q1 | 13.46 s (1665) | 3.04x (685) | 1.97x (298/217) | 11.0x (79/34) |
| n13 t200 static q1 | 5.37 s (1344) | 2.24x (715) | 1.25x (179/136) | 3.92x (88/36) |
| max \|ΔLL\| over the six cells | 0 | 6.4e-11 | 6.8e-12 | 7.7e-12 |
| max Q rel. difference | 0 | 7.1e-6 | 3.1e-6 | 3.1e-6 |

**Boundary anchor probe (decisive).** The anchor is the P6 cell
(`quaidsExampleData(500, 204)`, `n1 = 3`, static H, shipped start q1,
2000-iteration cap). Phase C's Newton-switch fit took 847 iterations and
686 s, reaching LL -6841.86557. The best-found LL over the three Phase C
starts is -6841.86548.

| arm | rc | iterations | objective calls (with gradient) | CMLMT s | LL | vs Phase C best |
|---|---|---|---|---|---|---|
| A: BFGS, numerical | 0 | 627 | 17083 (0) | 225.5 | -6841.86528 | +2.0e-4 (within `tol` = 5e-4): CONV-GLOBAL |
| A+B: BFGS + `ind`-aware analytic | **2 (capped)** | 2001 | 6013 (2013) | 279.1 | **-8062.90** | **-1221: stalled near the start (LL at start -8062.95)** |

A second anchor start (10x the shipped start; Phase C Newton: 1050
iterations, 741 s) was probed for A only. A got rc 0 after **1524
iterations** (76% of the 2000 cap) and 41406 objective calls, in 699 s,
reaching LL -6841.86537: +1.15e-4 against the best, so CONV-GLOBAL.
Machine load was heavier in this job: the plain evaluation took 21 ms
against 13 ms in the q1 job. The evaluation-count comparison is
load-free for A (41,406 calls). Phase C did not record SHIP's
evaluation count on the anchor. A **rough estimate** (F8) follows from
Phase C's 0.706 s per iteration at about 13 ms per evaluation: roughly
50-55 calls per iteration, about 55,000 calls, so about 1.3-1.4x more
than A. Many of those iterations were probably BFGS steps under CMLMT's
bidirectional switch, so the DGP cells' Newton rate does not apply. The
gain on this anchor start is therefore modest at best, and the iteration
count is close to the cap.

So A reaches the anchor's best-found endpoint from both probed starts:
about 3x faster than Phase C's Newton time from q1, and roughly at par in
wall time (roughly 1.3-1.4x fewer evaluations, estimated) from q10. These are single runs
under different load, so they are indicative only. Because A used 1524
of 2000 iterations from q10, the anchor cap is a real risk for gate EA
(owner question Q6). A+B,
however, **fails badly on the boundary case**: BFGS driven by the exact
analytic gradient makes essentially no progress in 2000 iterations. The
cause was not diagnosed in T1. A plausible mechanism is that the exact
gradient in `p = sqrt(q)` is near zero for the boundary elements, and
together with the BFGS identity start the line search takes tiny steps.
The numerical (central-difference, F7) gradient's truncation error may
break this. This is a hypothesis, not a tested finding.


Other settings probed. Evidence for all of these is in
`experiments/tvp_speed_t1/probe_summary.txt`; the first probe job is
`p_first_job.e`, with its log summary at the end of that file (F9).
- **On n12 t200 oracle q1** (all at the same endpoint within 2.3e-12 LL,
  except DFP and BHHH):
  - Strong-Wolfe line search: 11x more evaluations (rejected);
  - CMLMT `Algorithm = 0` (modified BFGS): the same evaluations as BFGS,
    but slower in wall time;
  - `gradMethod = 0` (central): bit-identical to the default, trivially,
    because central *is* the default (F7);
  - pure Newton with no switch: 685 evaluations, no gain;
  - DFP **failed** (quadratic-program precision error, LL far off);
  - BHHH **capped** at 500 iterations.
- **Brent line search instead of STEPBT under BFGS: mixed.** The
  CMLMT-time ratio, Brent over STEPBT, was 0.96 on n12 oracle q1
  (Brent slightly faster), 1.08 on n12 static, 1.54 on n12 t500, 0.95 on
  n12 q10, 0.98 on n13 oracle and 1.41 on n13 static. This corrects
  v0's "1.07x slower" (F9). Not pursued.
- **Parked as a separate candidate (F7): BFGS with forward differences**
  (`gradMethod = 1`). The reviewer's rerun on n12 t200 static took 237
  evaluations against 377 (1.58 s against 2.37 s), so it is about 1.5x
  fewer evaluations again. It is a different endpoint path, not a T2
  tweak, and it is parked alongside A+B.

### 2.1 Candidate A: CMLMT algorithm change (BFGS, no switch)

- **What:** in `_quaidsTVPMLEFit()`, set `ssCtl.ctl.algorithm = 1` and
  `ssCtl.ctl.switch = 0` before `ssFitTVP()`. This is two lines, with no
  API or struct change.
- **Upstream:** **none.** sslib passes `ssCtl.ctl` through to CMLMT
  unchanged. There is no repin and no coordination with the
  `gauss-state-space` session.
- **Expected gain:** 1.2-3.0x on the DGP cells (geometric mean 1.7x at
  `n1 = 2` and 2.6x at `n1 = 3`). The gain grows with `k`: a numerical
  BFGS iteration costs about `2k + line search` evaluations with the
  default central-difference gradient (F7). That fits the probes: 20 per
  iteration at `k = 7` and 27 at `k = 12`, against Newton's `k^2`. The smallest gain is at t500, where Newton needed only 8
  iterations.
- **Endpoint risk:** low to moderate. All DGP probe cells match to
  <= 6.4e-11 LL. On the boundary anchor (726-1050 Newton iterations in
  Phase C), A reached a CONV-GLOBAL endpoint in 627 iterations. The
  residual risk is other boundary datasets: BFGS could stop at a lower LL
  (CONV-LOCAL) or take more time than Newton. The protocol's binding
  anchor gate EA and the DGP category gate E1 test this.
- **Compatibility:** shipped endpoints change within `tol`, not bit for
  bit. This needs a version bump and a CHANGELOG "Changed" entry in T2.
  The iteration count and `mleRetcode` path differ. `covPar` is not
  exposed by `quaidsTVPOut`.
- **Blast radius (F14):** the change in `_quaidsTVPMLEFit()` reaches
  three public procedures, with no new field or default (Q3 holds):
  - `quaidsTVPFit()`;
  - `quaidsTVPMultiStartDiagnostics()` (per-start retcodes, LL
    comparisons and status labels);
  - `quaidsTVPDiagnostics()` (through `tvOut`).

  `ssPrint`'s console output from `ssFitTVP()` also changes. All these
  values change within tolerance. Pre-T2 endpoints stay reproducible
  only from the 0.6.1 tag. Protocol section 8's ship rule requires the
  matching tests and CHANGELOG wording.

### 2.2 Candidate B: `ind`-aware sslib objective (upstream)

- **What:** sslib's `tvpLFN` sets `use_grad = (_ssActiveGradProc /= 0)`
  and ignores `ind`. The upstream change is `use_grad = ... and ind[2]`
  (and the same in `ssLFN` for symmetry), so function-only calls skip the
  gradient filter. quaids then supplies S0's derivative-gated constant
  `dQ` gradproc.
- **Upstream:** **yes.** This is a `gauss-state-space` change, a new
  sslib release, a deliberate repin (F2) and the TVP gate rerun. The
  probe emulated it with a scratch objective that calls sslib's private
  `_tvpLFNImpl` with `use_grad = ind[2]`.
- **Expected gain alone:** inconsistent, 0.50x-1.97x. Under the default
  Newton route CMLMT still requests about `k` gradients per Hessian, so
  B alone repeats S0's finding and is **rejected as a standalone
  candidate.**

### 2.3 Candidate A+B combined

- **Expected gain:** 1.7-11x on the DGP cells, much the largest. BFGS
  needs only one gradient per iteration plus function-only line-search
  steps, which is exactly where `ind` matters.
- **Blocking defect found:** on the boundary anchor it **stalls at the
  start** (rc 2 at 2000 iterations, LL 1221 below the optimum; see the
  anchor probe above). A+B is therefore not viable as probed. Any revival
  needs a diagnosis first, for example a scaled initial BFGS Hessian, a
  BFGS-to-Newton switch, or a different parameterisation at the
  boundary.
- **Cost:** everything in B (upstream release, repin, coordination,
  roadmap rule against a concurrent repin), plus a new quaids `gradproc`
  in `src/` (a constant `nobs * k` page `dQ` array, about
  `8 * nobs * k^3` bytes: 2.7 MB at `n1 = 2` t200, 58 MB at `n1 = 4`
  t500; memory matters on this machine). It also adds a derivative path
  to the shipped estimator, so S0's derivative gate becomes a permanent
  test.
- **Scaling caveat:** a gradient evaluation costs 21x a plain one at
  `n1 = 4` (S0), so A+B's advantage over A narrows as `k` grows. This is
  not probed here (memory).

### 2.4 Candidate C: smoother-based Q score

- **Idea:** the Fisher-identity score
  `dl/dq_j = 1/2 sum_t (E[eta_tj^2 | Y]/q_j^2 - 1/q_j)` from one filter
  plus one smoother pass. That costs about 1.6x a plain evaluation
  (measured: 7.5 ms vs 4.7 ms plain and 23.6 ms for the gradient filter,
  n1=2 t200).
- **Probe:** this score was computed from the shipped RTS smoother's
  moments with lag-one covariances `P_{t+1|n} J_t'`, then compared with
  sslib's derivative-gated analytic gradient at three points. Over all
  periods it is **wrong by a factor of 350-980** (the diffuse-phase
  filtered covariances are not proper). Dropping the first `k` (diffuse)
  periods still leaves **2-3% error**. An exact score needs the exact
  diffuse disturbance smoother (Koopman-Durbin `r_t`, `N_t` with the
  diffuse-phase recursions). That is a new derivative algorithm that
  neither sslib nor quaids has.
- **Verdict:** not feasible within T1/T2. The research effort is M-L,
  with real derivative-correctness risk. If A+B is taken later, C is the
  natural follow-on for `n1 >= 4`, where the gradient filter's 21x cost
  dominates. It would be its own design.

## 3. Choice: Candidate A (CMLMT BFGS, no switch)

**Chosen for T2: Candidate A.** Reasons:

1. **Material on its own.** The probe gives 1.2-3.0x on every DGP cell
   with no extra code path: a geometric mean of about 1.7x (`n1 = 2`) and
   2.6x (`n1 = 3`). The gain grows with `n1`, which is where users wait.
2. **No upstream change and no repin.** It is a two-line setting in
   quaids's own `_quaidsTVPMLEFit()`. T2 avoids the F2 repin, the
   `gauss-state-space` coordination and the roadmap's rule against
   concurrent repins. The sslib pin and the TVP gate stay as they are.
3. **Smallest blast radius.** The objective, transform, initialisation,
   filter and derivative path are unchanged. Only the descent rule
   differs. A failure is easy to revert.
4. **It is the only fast candidate that survived the boundary anchor.**
   A+B is 1.4-3.6x faster than A on the DGP cells, but it stalled on the
   anchor (section 2.3). A reached the anchor's best-found LL.
5. **It is the prerequisite for any later A+B work anyway.** B pays off
   only under BFGS, so measuring A first gives a clean baseline.

**Not chosen now:** A+B (fails on the boundary anchor as probed; a
diagnosis-first follow-on is possible, see owner question Q2); B alone (no consistent
gain); C (infeasible without a new exact diffuse disturbance smoother);
covariance or post-processing changes (no gain).

**What could make A fail its protocol:**
- the t500 `n1 = 2` cells, where the probe gain was only 1.16x, could pull
  the `n1 = 2` aggregate under the threshold;
- the boundary/anchor geometry. Two of three anchor starts passed in the
  probe, one of them at 1524 of 2000 iterations. The 0.1x start and the
  `n1 = 4` anchor were not probed (cost and memory). A capped (rc 2)
  anchor fit fails EA.

The protocol prespecifies both. A failure is published as is.

## 4. T2 implementation sketch (not done in T1)

```gauss
/* _quaidsTVPMLEFit(), after ssCtl.ctl.maxTime = maxTime; */
ssCtl.ctl.algorithm = 1;   /* BFGS (T2, dev/TVP_SPEED_PROTOCOL.md) */
ssCtl.ctl.switch = 0;      /* no Newton switch */
```

There is no new public field in the first instance (see owner question
Q3 on exposing it). The T2 study runs the shipped and candidate arms from
one harness, as S0 did. Only after the protocol passes does the change
land in `src/`, with a version bump, a CHANGELOG entry, the TVP test suite
and the release gate. The shipped arm is defined by the frozen file hashes
(protocol section 9), not by `src/` at T2 time.

## 5. Owner questions

### 5.1 Owner decisions (2026-12-23, binding)

The owner accepted every recommendation below:

| item | decision |
|---|---|
| Q1 | Candidate A (CMLMT BFGS, `algorithm = 1`, `switch = 0`; quaids-only, no repin) is the single T2 candidate. |
| Q2 | A+B is parked until T2 closes. Any revival is a diagnosis-first exploratory stage (anchor stall), with no upstream sslib request until it passes the anchor. |
| Q3 | The algorithm stays internal: no new `quaidsTVPControl` field and no public API change in T2. |
| Q4 | Threshold: a per-`n1` geometric mean of per-cell median speed ratios of at least 1.5x, and no cell below 1.0x. |
| Q5 | `n1 = 4` (Stage C) is conditional on the S0 memory rule (at least 4 GB free). A claim covers only the `n1` values that ran. |
| Q6 | The anchor gate EA is binding for endpoints and reported for speed, at Phase C's caps unchanged (2000 iterations at `n1 = 3`, 500 at `n1 = 4`). |

### 5.2 Questions as posed (for the record)

- **Q1. Approve Candidate A** (CMLMT BFGS, no switch; quaids-only, no
  repin) as the single T2 candidate? *Recommendation: yes.*
- **Q2. A+B follow-on.** A+B is 1.4-3.6x faster than A on the DGP cells,
  but it stalled on the boundary anchor. Should a later stage first
  diagnose that stall in a scratch copy (no upstream work), and only then
  consider the upstream `ind`-aware `tvpLFN`/`ssLFN`, a repin and a quaids
  `gradproc`? *Recommendation: park it until T2 closes. Then open it only
  as a diagnosis-first exploratory stage, with no upstream request until
  it passes the anchor.*
- **Q3. Expose the algorithm?** Add a `quaidsTVPControl.algorithm` field
  (default BFGS, Newton-switch available as the old behaviour) in T2, or
  keep it internal? *Recommendation: internal in T2 (no public API
  change), revisit if a user needs the old path. The pre-T2 endpoint
  stays reproducible from the pinned release tag.*
- **Q4. Threshold.** Is the protocol's material-gain threshold (a per-`n1`
  geometric mean of at least 1.5x, and no cell below 1.0x) the right bar?
  *Recommendation: yes. It is below the probe's 1.7x/2.6x, so it can
  fail honestly, and above what timing noise (+-10-20%) could produce.*
- **Q5. `n1 = 4` scope.** On this machine, `n1 = 4` stays conditional on
  the S0 memory rule (at least 4 GB free). Should T2 instead require
  `n1 = 4` (run when memory allows, otherwise wait)? *Recommendation:
  conditional, as in S0. A claim then covers only the `n1` values that
  actually ran.*
- **Q6. Anchor gate.** Should the P6 anchor (`n1 = 3`, example-14 data)
  be a binding gate (CONV-GLOBAL against the Phase C best LL) and not
  only a reported cell? Should it keep Phase C's 2000-iteration cap, which
  BFGS approached (1524) from the 10x start? *Recommendation: binding for
  endpoints and reported for speed, at Phase C's caps unchanged. Raising
  the cap only for the candidate would bias the comparison. If the
  anchor caps, A fails, and that is published.*

## 6. Pre-freeze review corrections (2026-12-23)

The independent pre-freeze review of PR #28 at `ad591e3`
(committed at
`experiments/tvp_speed_t2/reviews/INDEPENDENT_PREFREEZE_REVIEW_T1.md`,
with its re-check of v0.1) returned
"freeze after fixes". It reproduced the probe numbers and confirmed the
choice of Candidate A. The design-side findings were applied as follows:
- **F7:** both arms use central differences (CMLMT's default). The BFGS
  cost is `2k + line search` per iteration. The A+B stall hypothesis was
  restated. BFGS with forward differences is parked as a separate
  candidate.
- **F8:** the q10 anchor evaluation comparison is relabelled a rough
  estimate, about 1.3-1.4x, replacing the unsupported "about 2x".
- **F9:** the evidence for the remaining probe claims (pure Newton, DFP,
  BHHH) is now committed (`p_first_job.e` and its summary in
  `probe_summary.txt`). The Brent claim is corrected to "mixed".
- **F10:** B's max Q relative difference is 3.1e-6, not 1.6e-6. The
  whole-fit versus CMLMT timing note was added.
- **F14:** the blast radius now names the three public procedures.

No owner decision (Q1-Q6) changed, and the choice of Candidate A
stands. The protocol-side findings (F1-F6 and F11-F15) are recorded in
protocol section 12.
