# 0.6.0 release-gate evidence (review finding F9, branch `ec78/v060-docs-d5`)

Console output saved as run, unedited:

- `run_source_tests_3765f33.txt`: `tests\run_source_tests.ps1` (full suite)
  on commit `3765f33` (the D5 docs update). Result: `run_source_tests.ps1: PASS`.
- `run_release_gate_3da81d6.txt`: `scripts\run_release_gate.ps1` on commit
  `3da81d6` (clean worktree; adds the design section 7.5 stability summary
  to the sweep step). Result: `run_release_gate.ps1: GO`. The gate's
  embedded full source suite, artifact build and verification, install,
  installed-package API tests and all 15 example smoke tests passed.
- `0.6.0-20261223-111527.json`: the gate's release record (artifact
  SHA-256, tool versions, sweep and stability summaries).
- `convergence_sweep_report_3da81d6.txt`: the captured sweep report,
  including the per-model `STABILITY:` blocks (captured, never gated).

The stability summary reproduces the D5 `out/analysis/sweep_200_report.md`
counts exactly (startStable = 1: AIDS converged-but-wrong 20/38 and
converged-correctly 84/84; QUAIDS 9/43 and 39/48).

The artifact was not tagged or released. This directory holds evidence
only; the gate ran on `3da81d6`, and the commit that adds this directory
changes no other file.
