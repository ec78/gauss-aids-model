# Independent pre-freeze review: TVP-AIDS speed T1 design and T2 protocol

Reviewed: PR #28 head `ad591e3` (`dev/TVP_SPEED_DESIGN.md`,
`dev/TVP_SPEED_PROTOCOL.md`, `dev/experiments/tvp_speed_t1/`), against
`origin/master` `8fc4eb9`. The reviewer had no authoring role in T1.
Owner decisions Q1-Q6 (design 5.1) and P1-P6 (protocol 11) were treated
as binding. None of the fixes below reopens them.

Read-only. Nothing was pushed, commented on or labelled. `C:\gauss26\pkgs`
and `sslib.pin.json` were not touched (`verify_sslib_pin.ps1`: PASS,
v2.1.2). No T2 seed (7001-7999) was simulated. There was one GAUSS job,
about 15 s, on public seed 1001, and its scratch copy has been deleted.
At the time, the machine had three other `tgauss` processes, 100% CPU
and 1.86 GB free memory.

## Verdict: **freeze after fixes**

The choice of Candidate A is sound and supported by the evidence. The
probe numbers behind the choice reproduce. The gate structure correctly
reuses Phase C. Before the freeze, however:
- three protocol defects need fixing (F1-F3: Stage C budget arithmetic,
  the `n1 = 4` anchor semantics, and the load-outlier rule);
- the freeze manifest needs completing (F4);
- several smaller wording and evidence corrections are needed.

All of these are pre-freeze edits within the owner's decisions. None
needs a new owner decision, except where F1 or F2 offers an option.

## Check (1): profile and probe evidence

- **Reproduced.** Rerunning cell `n12 t200 s1001 static`, shipped arm and
  arm A, with `t1_prof.template.e`, gave the same result as
  `probe_summary.txt` exactly: shipped 14 iterations and 616 evaluations,
  A 19 iterations and 377 evaluations, LL 1503.628202, ΔLL 3.18e-12, Q
  relative difference 2.58e-6. The wall ratio was 4.08/2.37 = 1.72x at
  100% CPU load, against 1.66x in the probe.
- I recomputed every speed ratio in the design's section 2 table from
  `probe_summary.txt`. All agree to the stated precision, and so do the
  geometric means (1.70x at `n1 = 2`, 2.61x at `n1 = 3`) and the 1.4-3.6x
  A+B/A range.
- The anchor rows match the log and Phase C's `summary.csv`:
  - Phase C q1: 847 iterations, 686 s, LL -6841.86557;
  - Phase C q10: 1050 iterations, 741 s;
  - Phase C best-found -6841.8654840 (from the 0.1x start);
  - `n1 = 4` best-found -5093.0797856.

## Findings

### Blocking for freeze (protocol)

**F1. The Stage C projection double-counts repetitions, so Stage C is
excluded in practice before any data are seen.** Protocol section 3
projects C as `3 x 1.5 x median x 2 arms x 3 repetitions x 12 cells`. S0's
rule, which this copies, uses `3 x 1.5 x` where the 3 *is* the three
repetitions. Here the repetitions are counted again.

With Phase C's `n1 = 4` median wall of 52.6 s, the projection is
3 x 1.5 x 52.6 x 2 x 3 x 12 = **17,040 s, about 284 minutes**. Stages A
and B are about 60-70 minutes at Phase C rates, which leaves about 230 of
the 300 minutes. So C can never pass the projection, whatever the memory.
This silently overrides owner decision Q5/P3, which made C conditional
on *memory*.

Fix: drop the leading `3 x`. That gives `1.5 x median x 2 arms x 3
repetitions x 12 cells`, about 95 minutes. Also carry over S0's per-job
check ("each projected job at most half its outer timeout"). If the owner
prefers that C stays effectively excluded, say so explicitly.

**F2. The stage order, the budget and the `n1 = 4` anchor are
underspecified, and EA can become undefined.**
- The ANCHOR row covers `n1 = 3` and `n1 = 4` with no conditionality.
  EA requires "all six anchor B fits".
- Section 8 applies EA per `n1` ("EA for `n1 = 3/4`").
- Section 7 stops the whole study on any EA failure, or on any job
  projected past 300 minutes.
- No stage order is given.

The S-arm anchor time alone is about 32 minutes at `n1 = 3` (Phase C: 687,
743 and 475 s) plus about 9 minutes at `n1 = 4`. A from the 10x start took
699 s in T1, so the anchor needs about 70-90 minutes in total. If the
anchor runs after C, or after an A/B overrun, a budget stop leaves EA
unevaluated. The `n1 = 3` claim is then neither MATERIAL GAIN nor NOT
EQUIVALENT.

Separately, the `n1 = 4` anchor is the least-probed risk. Newton needed
only 61-93 iterations there, while BFGS needed 627-1524 at the `n1 = 3`
anchor, and the `n1 = 4` cap is 500. A failure of the `n1 = 4` anchor would
stop the study and could block shipping, even when Stage C itself was
excluded.

Fix:
- fix the order: A, B, ANCHOR `n1 = 3`, then the C decision, then C
  together with ANCHOR `n1 = 4`;
- state that the `n1 = 4` anchor runs if and only if Stage C runs, and
  that EA is evaluated per `n1`;
- state the outcome of any non-gate stop (budget, load, timeout,
  reserves): it is **INCOMPLETE, no claim** for every `n1` whose gates did
  not all run. Section 8 currently has no such category.

**F3. The load-outlier rule leaves a result-dependent choice.**
Section 5 item 3 says:
- an outlier cell is "redone once, as a whole new job, and the first
  attempt is kept and reported";
- if it is "still an outlier, the cell is timed as is and flagged".

The rule does not say which attempt's seconds enter `r`, either when the
redo is clean or when it is still an outlier. The baseline is also "the
stage's first value". A loaded first job inflates the baseline and hides
real outliers.

Fix:
- the redo's timing enters `r` if the redo is not an outlier; otherwise
  the redo's timing enters `r` and is flagged. Either way the first
  attempt is reported only;
- set each stage's baseline as the median of the reference probe over
  calibration (seeds 7901-7910) on the frozen harness. If that is not
  available, use the minimum of the first three jobs;
- check memory too: below 1 GB free counts as a load condition, because
  this machine sits near 2 GB and paging distorts wall time.

**F4. The freeze manifest (section 9) omits files and versions that
define arm S or the fixtures.**
- `tvp_speed_study/s0_lib.src`: the T1 harness uses `_s0Zarr`, `_s0Ctl`
  and `_s0Eval` from it, and T2 presumably will.
- The `src/` files that the anchor's H depends on: the anchor H comes
  from `quaidsFit()`'s `homogSse` (`quaids.src`, `quaidsutil.src`,
  `quaidsiv.src`). `quaidsiv.src`, `quaidselas.src`, `quaidsslutzky.src`
  and `quaidstvpelas.src` are also in the include chain.
- `tests/gauss26_cfg_override/gauss.cfg`.
- Most importantly, the **CMLMT installation**. Arm S *is* CMLMT's
  defaults, resolved inside `cmlmt.src`: `switch = (3~1)|...`,
  `gradMethod = .` meaning central difference, STEPBT. The installed
  `cmlmt/package.json` reports version `0.0.0`, so a version string pins
  nothing. Record SHA-256 hashes of `C:\gauss26\pkgs\cmlmt\src\cmlmt.src`
  and `cmlmtutil.src`, and have P0 verify them. Shared `pkgs` is
  documented as mutable across sessions (CLAUDE.md).

### Should fix before freeze

**F5. Arm naming collides with the design's candidate names.** The
protocol's "arm B (candidate)" is the design's **Candidate A**, and the
design's "Candidate B" is the parked `ind`-aware sslib variant. "Stage B"
is a third meaning. A reader of `runs.csv`, `RESULTS.md` or the CHANGELOG
could easily read "B passed" as the parked variant. Rename the arms
(for example `S`/`A`, or `SHIP`/`BFGS`) throughout sections 2-8.

**F6. The claim wording (section 1) attaches "1.5x faster" to the anchor.**
"On the prespecified Phase C DGP grid and the P6 anchor ... at least 1.5x
faster" contradicts Q6/P4 and section 8, where anchor speed is reported,
not gated. Reword: endpoint equivalence on the grid and the anchor; 1.5x
on the DGP grid only.

**F7. The design describes the numerical gradient wrongly.**
`cmlmtControlCreate()` sets `gradMethod = {.}`, and `cmlmtgrad` handles
`1` (forward), `2` (backward) and `else` (central). So both arms use
**central** differences.

Evidence:
- probe v10 (`gm = 0`, central) is bit-identical to v2: 346 evaluations,
  the same ΔLL and the same dQ;
- my rerun with `gm = 1` (forward) took 237 evaluations against 377.

Consequences:
- section 2.1's "about `k + line search` evaluations" per BFGS iteration
  should be `2k + line search`. That also fits the data: 20/iteration at
  k=7 and 27/iteration at k=12;
- section 2's statement that "the forward-difference gradient's truncation
  error happens to break this" (the A+B anchor-stall hypothesis) rests on
  a false premise and should say central;
- the probe list says "central-difference gradient no change", which is
  trivially true because it is the default. Say so.

This does not change the choice of A: arm B in the protocol inherits the
default, and the protocol says "gradient method" is unchanged.

Not in scope for this T2: BFGS with forward differences is about 1.5x
fewer evaluations again (rerun: 1.58 s against 2.37 s). It is a different
endpoint path. If ever wanted, it is a separate candidate, not a T2
tweak. Record it as parked alongside A+B.

**F8. The q10 anchor evaluation comparison is an extrapolation stated as
a finding.** The "about 83 calls per iteration, roughly 87,000 calls, about
2x fewer" figure applies the DGP cells' Newton rate (20 iterations) to
Phase C's 1050-iteration anchor run. CMLMT's default switch is
bidirectional Newton↔BFGS on stall (`switch[3] = 10` iterations), so many
of those iterations were probably BFGS. Phase C's own per-iteration time
(0.706 s per iteration at q10, at about 13 ms per evaluation) implies
roughly 50-55 calls per iteration, about 55,000 calls, so about 1.3-1.4x.
Phase C did not record evaluation counts. Label the "2x" as a rough
estimate, or remove it. The conclusion (at par in wall time, close to the
cap) stands.

**F9. Not all probe claims are in the committed evidence.**
- "Pure Newton with no switch 685 evaluations", "DFP failed (QP
  precision error)" and "BHHH capped at 500" are not in
  `probe_summary.txt`, `vb.txt` or `vc.txt`. `t1_lib.src` supports switch
  modes 2 and 3, but no committed variant list uses them, and no variant
  list sets algorithm 2 or 4.
- "Brent 1.07x slower than STEPBT" on n12 t200 oracle q1 is contradicted
  by the committed log: v4 (Brent, cov 0) took 1.50 s against v3 (STEPBT,
  cov 0) at 1.56 s, so Brent was 1.04x *faster*, with 379 evaluations
  against 346. Across cells, Brent is mixed.

Either commit those logs and variant lists, or mark the claims as not
retained.

These do not affect the choice.

**F10. Small table and text errors in the design.**
- Section 2 table: B's "max Q rel. difference 1.6e-6" should be
  **3.1e-6** (q10 cell, v5 dQrel = 3.14e-6).
- Section 1 table: "whole `quaidsTVPFit()` 2.8-3.8 s" is lower than "CMLMT
  3.2-3.5 s" at the low end. The figures come from different jobs and
  load, so say so, or give one job's paired numbers.
- `t2_equiv.e` must match `quaidsTVPFit()`'s "iteration count", but
  `quaidsTVPOut` does not expose iterations. State that iterations are
  compared through a direct `_quaidsTVPMLEFit()` call's
  `mleResults.NumIterations`, as `quaidstvpfit_test.e` does for the
  retcode.

**F11. A non-gate stop has no resume rule.** Section 7 halts the whole
study, with "no later stage" running, for environmental conditions too:
another GAUSS process, or load above 50% for 10 minutes. On this shared
machine (three `tgauss` processes at 100% CPU during this review) that is
likely. Only crashes and harness errors get the integrity-rerun path.

State that an environmental stop is resumable at the next unstarted job,
after the condition clears:
- no data are read in between;
- the stopped job is rerun whole;
- byte-identical endpoints are required if it had started.

Environmental stops should not count toward the two-integrity-failure
limit. Otherwise the binding outcome may depend on other workers' load.

### Minor / for the record

**F12. E4 is asymmetric.** E4 fails B for CONV-FAILC3 even when S is
CONV-FAILC3 at the same endpoint. That contradicts E1's "same category
passes". It is unlikely, since Phase C had no FAILC3, but make E4 apply
only where S is not FAILC3, or report it for such cells.

**F13. The seed inventory needs two notes.**
- 7001-7004 are used in `dev/prototypes/aids_direct_lm/quaidsdirectsym_test.e`
  (on master and on every open PR) for `rndns` matrices in index
  round-trip checks. They are not a TVP/QUAIDS DGP, so section 4's range
  statement is literally true and there is no statistical overlap. List
  them in the "already in use" row anyway.
- `dev/DC2_ENDOGENEITY_SIZE_POWER_PROTOCOL.md` §7.1 (already on master)
  lists "7001-7999 (7901-7910 used)". This contradicts T1's statement
  that calibration seeds are pre-freeze only and not yet run. Correct one
  or the other.

I found no other use of 7001-7999, 7101-7120, 7201-7208 or 7901-7910 in
`dev/`, `tests/`, `src/`, `examples/` or `scripts/` on master or on open
PRs #24, #25, #29 or #30 (the `.e`, `.src`, `.ps1` and `.py` search). The
revision block 7201-7208 has no reserve of its own; add one, for example
7301-7320.

**F14. The algorithm stays internal, but the blast radius is wider than
`quaidsTVPFit()`.** The two-line change in `_quaidsTVPMLEFit()` also
changes the public `quaidsTVPMultiStartDiagnostics()` (`quaidstvpfit.src`
line 625). Its per-start retcodes, LL comparisons and status labels are
outputs. It also changes `quaidsTVPDiagnostics()` through `tvOut`. There
is no new field or default, which is consistent with Q3. User-facing
*values*, though (`Qfit` within `tol`, `bFinal`, `mleRetcode` paths, and
`ssPrint`'s console header and parameter table printed by `ssFitTVP()`),
change within tolerance, not bit for bit.

The ship rule should require:
- the multistart and diagnostics tests;
- a CHANGELOG "Changed" entry that names all three procs;
- a statement that the pre-T2 endpoints are reproducible only from the
  0.6.1 tag. The design's section 2.1 already says this.

**F15. The 1.0x floor across 72 noisy cells is strict.** The owner chose
it (Q4), so this is informational, not a fix. T1's t500 cell was 1.16x.
Even with interleaving and medians of 3, wall noise on a shared machine
can push one of 72 cells under 1.0x. The reported evaluation ratio will
show whether such a failure is noise. Per section 8, the result still
stands as GAIN BELOW THRESHOLD.

## Checks with no defect found

- **(2) Candidate description.**
  - A is exactly `algorithm = 1`, `switch = 0`. CMLMT keeps `switch = 0`
    (`c1.switch != 0` is false), and STEPBT, the trust radius,
    `covParType = 1` and the gradient default are unchanged. No sslib
    change or repin is needed.
  - Shipped is `algorithm = .` and `switch = .`, which CMLMT resolves to
    `(3~1)|(.0001~.0001)|(10~10)|(.0001~.0001)`, a Newton start. This
    matches the design.
  - The parked A+B is described accurately: the anchor stall is rc 2 at
    2001 iterations, LL -8062.90 against -8062.95 at the start. The
    diagnosis-first parking matches Q2.
  - The 1524/2000-iteration q10 result is stated correctly and flagged as
    a cap risk.
- **(4) Gates.**
  - `tol = 1e-6 * nobs`, the group key `(stage, n1, tobs, seed, H)` and
    the category order (FAILC3 → LOCAL → GLOBAL; CAPPED rc 2) match
    `analyze_conv.ps1`.
  - The anchor best-found values match Phase C's `summary.csv`.
  - The anchor caps (2000 at `n1 = 3`, 500 at `n1 = 4`, 600 minutes) and
    the DGP caps (500 / 600) are Phase C's, unchanged.
  - EA is binding and requires rc 0 plus CONV-GLOBAL.
  - Best-found includes both arms, which is symmetric.
  - If both arms are CONV-GLOBAL, E2 is implied, so E2 is consistent
    with E1.
- **(3) Timing design.** The rest is sound:
  - one process at a time;
  - interleaved S B | B S | S B;
  - medians of 3;
  - a warm-up;
  - a reference probe each job;
  - CMLMT-call seconds as the gated quantity (P2);
  - a load-free evaluation ratio reported next to it;
  - no speed ratio at the interim look;
  - calibration barred from setting the threshold or gates;
  - redo endpoints required byte-identical.
- **(5)** Fresh seeds otherwise check out. The memory rule matches S0.
  Stop and integrity rules otherwise match Phase C/S0 practice.
- **(6)** No `quaidsTVPControl` field and no default change. The
  `maxIters`/`maxTime` defaults (1e5 / 1e8) are untouched.

---

# Re-check of v0.1 (PR #28 head `bdc1704`, rebased on master `942f774`)

Read-only, as before. Nothing was pushed or commented on, no GAUSS job
was run, and no seed was touched. The open PRs (#24, #25, #29, #30) have
the same heads as at the first review. The new master content
(`a1_covariance/seeds.csv`) uses only the 90M range, with no 7xxx seeds.

## Verdict: **not FREEZE as is; FREEZE once R1 and R2 are applied**

R1 and R2 are one-sentence edits, and they do not need another review.
All of F1-F15 are closed. The changed gates do not weaken the
unchanged-endpoint gates. R1 and R2 close two small result-dependent
freedoms that the new outcome and resume rules introduced.

## Closure of F1-F15

| finding | status | check |
|---|---|---|
| F1 | closed | The N4 projection is now `1.5 x 52.6 x 2 x 3 x 12` = 94.7 min. ANCHOR4 is `1.5 x 561 x 2` = 28 min. The half-timeout checks are 473 s against 900 s and 636 s against 1350 s, both correct. |
| F2 | closed | Fixed order N2, N3, ANCHOR3, the N4 decision, then N4 + ANCHOR4. ANCHOR4 runs if and only if N4 runs. EA is per anchor stage. INCOMPLETE and EXCLUDED are defined. The 2700 s ANCHOR4 timeout is ample (Phase C SHIP ran 153-212 s). |
| F3 | closed | The redo's timing always enters `r`, and the first attempt is report-only. The baseline is the calibration median (fallback: the minimum of the first three jobs). Free memory below 1 GB is a load condition. All of these are mechanical. |
| F4 | closed, with nit R3 | `s0_lib.src`, the whole `src/` include chain, the cfg override, `calibration/` and the CMLMT `cmlmt.src`/`cmlmtutil.src` hashes are in, and P0 verifies them. The sslib pin's `verifiedFiles` covers every `src/*.src`/`.sdf` file, including `sstvp.src`, `ssmain.src` and `ssdiagnostics.src`, so arm SHIP's sslib side is fully hashed through `-Strict`. |
| F5 | closed | SHIP/BFGS, with stages N2/N3/N4/ANCHOR3/ANCHOR4, used consistently in sections 2-8 and 10. |
| F6 | closed | The claim limits 1.5x to the DGP grid, and the anchor is endpoint-only. |
| F7 | closed | Both arms are stated as central-difference. The design uses `2k + line search` (20/iteration and 27/iteration), the hypothesis is restated, and forward-difference BFGS is parked. |
| F8 | closed | q10 is relabelled a rough estimate of 1.3-1.4x. |
| F9 | closed | `p_first_job.e` and its summary are committed. Pure Newton (685 evaluations), DFP (LL off by 2.4e4) and BHHH (rc 2 at 501 iterations) are now evidenced. I recomputed the Brent ratios (0.96, 1.08, 1.54, 0.95, 0.98, 1.41) from `probe_summary.txt`, and they are correct. |
| F10 | closed | 3.1e-6 is corrected. The paired whole-fit and CMLMT timing note is added. `t2_equiv.e` iterations now come from a direct `_quaidsTVPMLEFit()` call. |
| F11 | closed, but see R1 | The resume rule exists, environmental stops do not count as integrity failures, and the budget excludes waits. |
| F12 | closed | E4 is now scoped to cells where SHIP is not FAILC3. Where SHIP is FAILC3, BFGS must still have the same category (E1), the same rc and \|ΔLL\| <= tol (E2), so nothing is weakened: "unchanged endpoint" is still enforced two-sided. |
| F13 | closed | 7001-7004 are listed, the DC2 cross-reference is corrected by statement, and the 7301-7320 revision reserve is added. |
| F14 | closed | The three public procedures, their tests and the within-tolerance wording are in the ship rule and in design 2.1. |
| F15 | closed | An informational note is added. Q4 is unchanged. |

**Gate changes and endpoint strength.**
- E1, E2 and E3 are unchanged.
- EA per stage is at least as strict for each `n1`, and a failure still
  stops the study.
- An n1=4 NOT EQUIVALENT still blocks shipping through the ship rule.
- Owner decisions Q1-Q6/P1-P6, the 1.50/1.00 threshold and the 300-minute
  budget are unchanged.

## New findings

**R1 (must fix: result-dependent).** Section 8's INCOMPLETE category
includes "an environmental stop that was **not resumed**", but section 7
never says who decides not to resume, or when. During a stop, `runs.csv`
already holds every completed fit's timings and gate columns. So the
operator could leave a study unresumed after seeing an unfavourable
trend, and turn a likely GAIN BELOW THRESHOLD into a no-fault INCOMPLETE.

Fix: an environmental stop **must** be resumed. The study may be declared
INCOMPLETE on that ground only after a prespecified wall-clock limit (for
example, 14 days after the stop), or by the owner in writing *before*
anyone looks at that study's results files. Record which applied.

**R2 (must fix: result-dependent).** The N4 inclusion check runs right
after ANCHOR3. By then the n1=2 and n1=3 gate outcomes are known: a gate
failure would already have stopped the study. Free memory is something
the operator can influence, by closing or leaving open other work.
Because the ship rule requires *every* `n1` that ran to be MATERIAL GAIN,
excluding N4 can only help shipping. So the operator could tilt N4 in or
out after seeing N2/N3.

Fix: the driver runs the N4 decision automatically, immediately after
ANCHOR3's last job, with no operator pause or intervention between them.
It logs the memory reading and the projection in `load.csv`/`run_log.txt`.
Alternatively, the owner records before N2 starts whether the machine
will be kept at 4 GB or more free memory for N4. Either way, the reading
is not taken again later.

**R3 (nit: manifest).** The CMLMT hash set should also cover:
- `cmlmt.sdf` (the `cmlmtControl` structure);
- `cmlmt.dec` and `cmlmt.ext` (global declarations and defaults);
- `C:\gauss26\pkgs\cmlmt\lib\cmlmt.lcg` (which file resolves each proc
  under `library cmlmt`).

If catalog determinism is a concern, as for `sslib.lcg`, record it as
"hashed, informational". Also add the two P0 gate test files
(`tests/quaidstvpfit_test.e`, `tests/quaidstvp_loglik_xcheck_test.e`) and
`tests/fixtures/tvp_loglik/`, because P0's meaning depends on them. These
can be added when the manifest is written. They do not need a protocol
re-review, if section 9's list is edited to match.

**R4 (nit).** Sections 12 and design 6 cite this review as being in the
"reviewer workspace", which is untracked and not durable. Commit the
review text, with this addendum, into the PR (for example
`dev/experiments/tvp_speed_t2/reviews/`), and add it to the freeze
manifest, so the freeze record is self-contained.

**R5 (note, no change needed).** The `p_first_job.e` lines in
`probe_summary.txt` are a condensed transcription in a different format
from `summarize.py`'s output, because the raw logs are gitignored by
convention. That is acceptable for a non-binding probe, and the T2 study
does not depend on it.

---

# Second re-check: v0.2 (PR #28 head `cbd72c3`, commits `be1ecb4`, `cbd72c3`)

Read-only for the PR. Nothing was pushed or commented on, no GAUSS job
was run, and no seed was touched.

`make_freeze_manifest.py` was exercised in a throwaway detached worktree
of `cbd72c3`. The local test commits made there were never pushed, and
the worktree has been removed. The installed CMLMT files were only read.

## Verdict: **FREEZE**

R1 and R2 are closed. The two-manifest split adds no result-dependent
freedom. Nothing binding is unhashed before the first study seed is
touched. The manifest script works as specified.

S1 and S2 below are recommended one-sentence pre-merge edits. They
tighten process integrity and do not need another review. S3-S5 are
nits.

## R1-R5

- **R1, closed.** Resumption is mandatory. INCOMPLETE through an
  environmental stop is reachable only by (a) 14 days without the
  condition clearing, or (b) a written owner decision committed before
  anyone reads results after the stop. `RESULTS.md` records which
  applied, and the outcome table matches section 7.
- **R2, closed.** The driver takes the N4 decision automatically
  immediately after ANCHOR3's last job, with no pause. It reads memory
  once, logs the reading with both projections, never retakes it, and
  handles a stop in between on resume by the same rule.
- **R3, closed.** `cmlmt.sdf`, `.dec` and `.ext` are binding; `cmlmt.lcg`
  is informational. The two P0 tests and every tracked file in
  `tests/fixtures/tvp_loglik/` (8 files) are covered.
- **R4, closed.** The review is committed under `tvp_speed_t2/reviews/`
  and is in the freeze manifest.
- **R5, closed.**

## Two-manifest split

**No result-dependent freedom.** Calibration (seeds 7901-7910 only) runs
after the freeze. It may set only the outer timeouts (within section 7's
values), the reference-probe baseline and the budget projections, never
a threshold, gate, outcome rule or other section 2-8 constant. No study
seed may be simulated, fitted or read before the pre-run manifest. So
nothing that is chosen after the freeze can see study data.

**Timing of hashing.**
- At the freeze: everything that exists (the documents, the review, the
  Phase C/S0 definitions, the full `src/` include chain, P0 tests and
  fixtures, the cfg override, the sslib pin and the CMLMT files).
- Before any study seed: the harness, the analysis and its tests, and
  calibration (pre-run).
- `--prerun-verify` requires `--verify` to pass and the freeze digest to
  match, and P0 runs both before every stage.

I checked the coverage list against the actual `#include` and `library`
lines of the two P0 tests, `conv_chain.inc`, `conv_lib.src` and
`s0_lib.src`. Nothing is missing.

## Script tests (`python -I`)

| test | result |
|---|---|
| `--list` | 35 repository files + 5 binding + 1 informational CMLMT, as section 9 states |
| `--verify` before `--write` | MISMATCH (missing), rc 1 |
| `--write` on a clean tree, then `--verify` | written; MANIFEST OK |
| second `--write` | refused ("written once"), rc 1 |
| CRLF-only change to a covered file | MANIFEST OK (LF normalisation works) |
| content change to `src/quaidstvpmle.src` | MISMATCH naming the file |
| new *tracked* file in `tests/fixtures/tvp_loglik/` | MISMATCH "covered but not listed" |
| edited `FREEZE_MANIFEST.json` | MISMATCH (sidecar digest) |
| `--prerun-write` with no harness tracked | refused, rc 1 |
| `--prerun-write` on a dirty harness file | refused ("modified against HEAD") |
| `--prerun-write` clean, then `--prerun-verify` | MANIFEST OK (covers `t2_*` and `calibration/`; excludes `reviews/` and the manifest files) |
| second `--prerun-write` on a clean tree | refused ("written once") |
| harness or calibration edit | MISMATCH naming the file |
| new tracked harness file | MISMATCH "covered but not listed" |
| edited pre-run sidecar | MISMATCH (sidecar digest) |
| change to a freeze-covered `src/` file | `--prerun-verify` MISMATCH (chained `--verify`) |
| new **untracked** harness file | **MANIFEST OK** (see S1) |
| edit under `reviews/` | MANIFEST OK, by design (see S2) |

## New findings (none blocking)

**S1 (recommended).** Both manifests enumerate coverage with
`git ls-files`, so an **untracked or gitignored** file under
`tvp_speed_t2/` is invisible to `--prerun-verify`. Examples are an
`#include`d helper the harness author forgot to commit, or a stray
calibration output. P0's "tree is clean except `results/`" should catch
this, but only if "clean" includes untracked and ignored files. Fix, in
P0: "clean means
`git status --porcelain --untracked-files=all --ignored` lists nothing
outside `dev/experiments/tvp_speed_t2/results/`". Alternatively,
`--prerun-verify` can fail on any untracked or ignored file under T2
outside `results/`.

**S2 (recommended).** Nothing ties the pre-run hashes to the harness the
step-3 independent review approved. The harness may still change after
that review (for example after calibration) and before `--prerun-write`.
`reviews/` is excluded from the pre-run manifest, so the harness review
record itself is never hashed either. This is integrity, not bias: only
calibration seeds are visible then. Fix: the harness review records the
commit it approved. Any harness change between that commit and the
pre-run manifest, other than files under `calibration/`, is re-reviewed.
The harness review file goes into the pre-run manifest, for example by
removing `reviews/` from `PRERUN_EXCLUDED_DIRS` while keeping the T1
review out of the pre-run manifest, since it is already in the freeze
manifest.

**S3 (nit, R1 residual).** Route (b) requires the owner's decision
"before anyone reads ... after the stop", but timings could have been
read *before* the stop (`runs.csv` is written live, and there is the
interim look after N2). Add: route (b) is available only if the interim
look used the driver's integrity and budget summary alone, and nobody
has read the timing columns of `runs.csv`/`cells.csv` since N2 began.

**S4 (nit, R2 edge).** If an integrity failure after ANCHOR3 forces
ANCHOR3 to be rerun in full (section 7), it is not stated whether the
N4 decision already taken stands. Add: an N4 decision, once logged,
stands through any later integrity rerun.

**S5 (informational).** `library cmlmt, tsmt, sslib;` loads TSMT, which
neither manifest nor the sslib pin hashes. In sslib v2.1.2, TSMT is used
by `constrain_stationary`/`unconstrain_stationary` and `cusum`
(`ssmain.src:891`, residual diagnostics). These do not affect the Q
endpoint on the positive-variance TVP path, but they are inside the
whole-chain timing. Record the TSMT catalog and source hashes as
informational, as for `cmlmt.lcg`, if cheap.
