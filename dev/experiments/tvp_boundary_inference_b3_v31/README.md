# TVP boundary-aware Q inference: stages B3, B3 v2, B3 v3 and B3 v3.1 (dev-only evidence)

**Dev-only, no public inference claim.** This directory, and its
siblings `../tvp_boundary_inference_b3/`, `../tvp_boundary_inference_b3_v2/`
and `../tvp_boundary_inference_b3_v3/`, are private
development evidence from the boundary-aware TVP-AIDS `Q` inference track
(phases B0-B3), merged into `master` as dev-only evidence by roadmap stage
T0 (`dev/ROADMAP.md` workstream C; owner decision O2, 2026-12-23) from
branch `ec78/tvp-boundary-inference-b0` (tip `62a24e7`).

- It makes no public inference, size, coverage, calibration or speed claim
  about `quaidsTVPFit()` or any shipped procedure. Any result here, including
  the B3 v3.1 verdict `NOMINAL`, applies only to that protocol's frozen
  designs.
- Nothing in `src/`, `docs/`, `docs/public-api.json` or `examples/` depends
  on or cites it. Public `Q` inference stays out of scope; it would need its
  own new design and protocol (`dev/ROADMAP.md` stage T4).
- The files in this directory are kept exactly as recorded on the branch.
  This README was added at merge time and is not part of any freeze manifest.

Track overview: B0 decision, B1 feasibility, B2 calibration (failed,
REDESIGN), B3 / v2 / v3 (stopped or locked), B3 v3.1 (S0-S4 complete; see
`../tvp_boundary_inference_b3_v31/RESULTS_S4.md`).

## Why B3, B3 v2 and B3 v3 have no README of their own

Each later B3 freeze verifier pins the exact git-tracked file set of the
previous protocol directory (`V1_EVIDENCE.sha256`, `V2_EVIDENCE.sha256`,
`V3_EVIDENCE.sha256`). Adding a README there makes `verify_b3_freeze.py` in
v2, v3 and v3.1 fail, so this README covers those three directories too.
At the T0 merge: the B2, B3 (v1), B3 v2 and B3 v3 verifiers print
`*_FREEZE_OK`. The v3.1
verifier prints `B3V31_FREEZE_FAIL unexpected content in results/`, the
allowlist gap already recorded (not fixed) in `RESULTS_S4.md`, "Verifier
finding"; this README does not change that result.

## The v3.1 verifier's fail list is misleading

The frozen `verify_b3_freeze.py` (line 364) prints
`sorted(set(listdir) - RESULTS_ALLOWED)[:5]` without also removing
`STUDY_TABLES`, so its message
(`boundary.csv, design.csv, estimands.csv, fitq.csv, fits.csv`) mixes
legitimate study tables with the gap. The check itself (line 362) subtracts
correctly. The files it really concerns are exactly the five S4-only
analyzer outputs named in `RESULTS_S4.md`: `boundary.csv`, `estimands.csv`,
`law.csv`, `per_design.csv` and `verdict.json`. The verifier is frozen and
is left unchanged; fixing it is a separate owner decision.
