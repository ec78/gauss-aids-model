# TVP boundary-aware Q inference: stage B0 (dev-only evidence)

**Dev-only, no public inference claim.** This directory is private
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

## Stage log

The per-stage B0-B3 narrative (stage entries with task ids and
authorization commits) was kept in the branch's own `PROJECT_STATUS.md`,
which the T0 merge replaced with master's version. Read it with
`git show 62a24e7:PROJECT_STATUS.md` (about lines 19-487). See also the
pointer entry in `dev/GOLD_STANDARD_TODO.md`, "TVP boundary-aware Q
inference (B0-B3, dev-only)".
