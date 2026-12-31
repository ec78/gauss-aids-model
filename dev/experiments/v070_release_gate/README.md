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

## Gate runs

All runs used the same private GAUSS home. Times are local (UTC-6).
Records are in `release_records/`, which is git-ignored. Only run 4's
record is copied into this directory. Logs for runs 1 to 3 are not kept.

| Run | Commit | Time | Verdict | What failed | Release record |
|-----|--------|------|---------|-------------|----------------|
| 1 | `79c07b5` | 2026-12-28, log ends 10:58:51 | none (stopped) | In the source suite's guard scripts, `#include quaids.sdf` failed with `error G0014 : File not found` under the private home, so 23 guards reported "expected guard diagnostic not observed". This was a private-home setup problem, not a `src/` defect: run 2 on the same commit passed the source suite. The run was stopped before the gate wrote a verdict. | **None.** Run 1 left no record. |
| 2 | `79c07b5` | 2026-12-28 10:59:09 to 11:12:59 | NO-GO | Artifact build: the archive-level link check failed on `docs/METHODOLOGY_NOTES.md`'s relative `../dev/...` link (`dev/` is not shipped). The source suite passed. Fixed by `953a858` (now `c554ad8`). | `0.7.0-20261228-111259.json` |
| 3 | `953a858` | 2026-12-28 11:14:16 to 11:37:23 | NO-GO | Example smoke: `examples/02_dataframe_input.e` stopped with `error G0071` in `quaidsFull()` (one instrument name longer than 8 characters). Everything before it passed, and 16 of 17 examples passed. Fixed on master by PR #46 (`1fdd7d7`). | `0.7.0-20261228-113723.json` |
| 4 | `c554ad8` | 2026-12-30 18:12:33 to 18:49:31 | **GO** | Nothing. | `0.7.0-20261230-184931.json` (copied here) |

Runs 1 to 3 were on the branch before the rebase onto `1fdd7d7`.
Commit `953a858` became `c554ad8` in the rebase.

Release date: the gate ran before the release was redated from
2026-12-28 to the publish day, 2026-12-30. The artifact built at
`c554ad8` (SHA-256 above) therefore keeps 2026-12-28 in its own
`CHANGELOG.md` and `CITATION.cff`, and the release record's
`releaseNotes` keeps it too. The same happened with 0.6.0, whose date
was set in a separate commit after its gate.

The artifact was not tagged or released. This directory holds evidence
only. The gate ran on `c554ad8`. The commit that added this directory
(`6d83eec`) changed only this directory and `PROJECT_STATUS.md`.
