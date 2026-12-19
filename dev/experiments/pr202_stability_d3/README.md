# PR-202 stage D3: implementation record

Stage D3 of `dev/PR202_STABILITY_DIAGNOSTIC_DESIGN.md` (section 9):
implement the frozen protocol `dev/PR202_STABILITY_D2_PROTOCOL.md` (v1,
SHA-256 `9c1fee66...`) in `src/`, with the tests and guards of design
section 8. No frozen file was edited:
`python -I dev/experiments/pr202_stability_d2/make_freeze_manifest.py --verify`
prints `MANIFEST OK (33 files)` before and after.

Only development seeds 1-30 and existing test fixtures were used. No held-out
seed (H1 31-200, H2 6001-6200, revision block 6201-6400) was run, read or
scored.

## What was built

| file | content |
|---|---|
| `src/quaidsstability.src` | `quaidsStabilityDiagnostics()` (cheap, struct-only), `quaidsStabilityMultiStart()` (8 restarts and the criterion probe), the two result structs, the private exact criterion, the LM probe solver and the start recipes (underscore names) |
| `package.json` | `quaidsstability.src` in the `src` array, right after `quaids.src` and before `quaidsworkflow.src` |
| `tests/quaids_stability_test.e` | 88 contract checks. A: classifier/helpers (every precedence branch, strict edges, ties, single linkage, NaN/Inf/missing candidates). B: cheap tier on real and mutated fits. C: multi-start on dev seeds. |
| `tests/guard_error_cases/stability_*.e` | 6 guards: non-conformable data, scalar nonzero weight, missing data, invalid `relax`, fractional `maxiter`, unusable `quaidsOut` |
| `tests/package_public_api_core_only.e` | both procedures through `library quaids;` (no `optmt`) |
| `tests/run_source_tests.ps1` | runs the new test, the 6 guards, and the dev equivalence test below |
| `quaidsstability_equiv_test.e` (here) | 38 **exact** checks that the shipped copy equals the frozen procs it was copied from (criterion core, residuals, Jacobian, a full LM run, the 16 starts, `critExact`/shares, the AIDS probe against `_quaidsDirectFit`, the QUAIDS probe against D1's loop, `tailRatio`) |
| `d3_equiv_run.e`, `d3_equiv_check.py`, `out/` (here) | the protocol section 8.2 item 4 equivalence check, run on dev seeds 1-30 |

`quaidsFit()`, `quaidsControl`, `quaidsOut`, `quaidsControlCreate()` and every
file on the freeze manifest's `shipped_unchanged` list are byte-identical
(`git diff --exit-code 229e10b -- src/quaids.src src/quaidsutil.src
src/quaids.sdf` is empty). No docs, `docs/public-api.json`, workflow
integration or version change is part of D3 (they belong to D4).

## Equivalence with D1 (dev seeds 1-30, both models)

`tgauss -b -x d3_equiv_run.e`, then `python -I d3_equiv_check.py`:

```
Dev classification at critTol = 0.12 (startStable = 0 means flagged)
  AIDS: SW detected 2/2 [15, 18]; UO detected 0/1 [22]; CC flagged 0/13 (max probeGap 0.0091); NC 14
  QUAIDS: SW detected 4/4 [3, 5, 10, 23]; UO detected 1/2 [8, 22]; CC flagged 0/6 (max probeGap 0.0344); NC 18
max |D3 - D1|: critUser 0.000e+00, armCrit 0.000e+00, probeCrit 0.000e+00, tailRatio 0.000e+00
EQUIVALENCE OK
```

So on all 60 dev fits:
- `critUser` equals D1 exactly (tolerance 1e-10).
- R8 arm convergence, iterations and validity are identical, and arm criteria
  are exactly equal.
- `probeCrit` equals D1's `probeCritL` exactly (tolerance 1e-8).
- The dev classification is the protocol section 5 table exactly.
- Every non-converged seed is status 1 in both tiers with no probe.

D5 still has to rerun this check after the pre-run manifest, as protocol
section 8.2 requires.

Runtime per multi-start call (descriptive only): converged AIDS fits about
1.7-2.4 s, converged QUAIDS fits about 3.4-8.2 s, non-converged fits about
0.03 s.

## Interpretations the owner should confirm

The protocol could be followed as written. These points are where it was
silent, or where two of its sentences pull apart; each choice is the one
most faithful to the frozen text. None changes a constant, name or status
code.

1. **Struct location.** Design section 3.3 puts the structs in
   `src/quaids.sdf`. That file is in the freeze manifest's
   `shipped_unchanged` group, so the structs are at the top of
   `src/quaidsstability.src` instead. A separate `.sdf` cannot be
   `#include`d from a `src/` file in a source-tree run, because GAUSS
   resolves the bare name on its search path.
   - `library quaids;` resolves the structs from the catalog; this was
     checked against an installed copy.
   - **D4 consequence:** `scripts/verify_public_api.ps1` only looks for
     public structs in `src/quaids.sdf`, so D4 must extend that check to
     `src/quaidsstability.src` before listing these structs in
     `docs/public-api.json`.
2. **`homogenous = 0` criterion.** Protocol section 4.4 says
   `homogenous = 0` gives status 8. That requires a finite `critUser`,
   because status 3 has precedence. The frozen criterion code only reads the
   homogeneity-reduced layout, so the residual function takes the number
   of price rows.
   - With `homogenous = 1` the operations are exactly the frozen ones (the
     equivalence test checks this).
   - With `homogenous = 0` it evaluates `quaidsFit()`'s own unrestricted
     model. At a converged dev fit it matches `qOut.homogCrit` to about
     1e-7 (test C18).
   - The start recipes use the same price-row count, so recipes 9-11 and
     13 act on the right rows.
3. **User `b0` and the Stone reference.** Read literally, the Stone
   reference ("`maxiter = 1` and otherwise the caller's `aCtl`") would
   return the user's `b0` unchanged as `bStone`. The implementation sets
   `b0 = 0` for the Stone reference and for arm 2 (the "Stone start").
   This follows section 4.4, where a user `b0` "does not stop the probe
   (its starts come from the Stone fit)". Arm 1 keeps the caller's `b0`.
4. **`startStable` when fewer than `minValid` arms are valid.** Section 4.5
   defines `startStable` by a formula and adds "equivalently 1 exactly when
   the status is 0 or 6". The two disagree in one case: only arm 1 is
   valid, so the status is 6 but `nValid < minValid`. The formula is
   implemented, giving `startStable = 0` (test A34). This never happened on
   dev seeds.
5. **Restarts after status 2 or 3.** The protocol stops the restarts only
   for status 1, and the probe for status 1, 2 or 3. So restarts still run
   when arm 1 converged but is invalid, and `dominated`/`nClusters` stay
   visible under the higher-precedence status.
6. **Failure isolation.** Restart arms 2-8 call `quaidsFit()` under
   `trap 1`. A numerical error in an arm then makes that arm invalid
   instead of aborting the caller's program. This changes nothing when no
   error occurs (all D1 arms ran without error).
7. **Fields of a `NOT-ITERATED` result.** In the cheap tier everything
   except `status`, `statusLabel`, `applicable` and `outsideEvidence` is
   missing. In the multi-start tier `nArms = 0`, `probeRun = probeValid =
   startStable = 0`, the four constants are set, and everything else is
   missing.
8. **Input guards** reject only malformed input. They do not reject a
   protocol configuration: `homogenous = 0`, weights and user `b0` are run
   and flagged, as owner Q5 requires. Rejected input:
   - non-conformable data, or fewer than 3 goods;
   - a scalar weight other than 0;
   - missing data;
   - a malformed `aCtl` (`maxiter` not a positive integer, `linear` or
     `homogenous` not 0/1, `err <= 0`, `relax` outside (0, 1]);
   - a `quaidsOut` without usable scalar `maxiter`/`linear`/`converged`/`iterations`.
9. **MULTIPLE-SOLUTIONS test data.** No dev seed gives two clusters at the
   evidence settings; D1 saw none. The end-to-end test therefore uses dev
   AIDS seed 3 with a loose caller `err = 0.1`, where the restarts stop at
   distinct endpoints (test C11). The pure classifier tests cover the rule
   itself. `INVALID-RESULT` and `INVALID-CRITERION` in the multi-start tier
   are likewise covered by the classifier tests and by the cheap-tier
   tests on mutated fits. No dev seed reaches them, and the known trigger
   (QUAIDS seed 43) is held out.

## Installed-package check

The core-only installed-package test passed through `library quaids;`, and
`package_public_api.e` also completed without error. Both ran against a
**private temporary install**: the built artifact expanded under `%TEMP%`,
`build_lcg.ps1` run on it, and a `GAUSS26_CFG` override putting that copy
first on `src_path`/`extra_lib_path`. The shared `C:\gauss26\pkgs\quaids`
was not touched. Release verification against the shared install belongs to
D4/D5.
