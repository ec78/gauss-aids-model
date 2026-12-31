# 0.7.0 release-gate evidence (release step, owner decision O12)

Console output saved as run, unedited:

- `run_release_gate_c554ad8.txt`: `scripts\run_release_gate.ps1` on commit
  `c554ad8` (branch `ec78/release-0.7.0` rebased onto `master` `1fdd7d7`,
  which has the `quaidsFull()` G0071 fix, PR #46; clean worktree). Result:
  `run_release_gate.ps1: GO`. The gate runs the full source suite
  (`run_source_tests.ps1: PASS`, bootstrap included, no skips), so this
  release has no separate source-suite log. It also covers the artifact
  build and `verify_release_artifact.ps1`, the install, the installed-package
  API tests (`package_public_api.e`, `_core_only.e`, `_tvp.e`) and all 17
  example smoke tests, including `02_dataframe_input.e` (the example that
  failed gate run 3), `15_exogenous_and_endogeneity.e` and
  `16_distributional_scenarios.e`.
- `0.7.0-20261230-184931.json`: the gate's release record (artifact
  SHA-256 `fa98a995…9b18f4a` for `quaids 0.7.0.zip`, tool versions, sweep
  and stability summaries).
- `convergence_sweep_report_c554ad8.txt`: the captured sweep report,
  including the per-model `STABILITY:` blocks (captured, never gated).

Setup: the gate ran with `-GaussExe`/`-GaussHome` pointing at a private
copy of the GAUSS 26 home. The artifact went into that copy's `pkgs\`, and
nothing was written to `C:\gauss26\pkgs`, which still has 0.6.1 for CI.
The sslib pin check reads the shared `C:\gauss26\pkgs\sslib` and passed.

The stability summary has the same counts as the 0.6.0 gate and the D5
report (startStable = 1: AIDS converged-but-wrong 20/38 and
converged-correctly 84/84; QUAIDS 9/43 and 39/48).

Earlier runs on the unrebased branch were NO-GO and are not kept here.
Run 2 failed the archive link check, fixed in the METHODOLOGY_NOTES link
commit. Run 3 failed `examples/02_dataframe_input.e` with G0071, fixed on
master by PR #46.

The artifact was not tagged or released. This directory holds evidence
only. The gate ran on `c554ad8`, and the commit that adds this directory
changes only this directory and `PROJECT_STATUS.md`.
