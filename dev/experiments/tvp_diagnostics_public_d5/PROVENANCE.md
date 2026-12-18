# D5 payload provenance

This file records where `results/public_p6.txt` came from. It is kept
separate from the payload so the payload bytes and their recorded hash stay
unchanged. Every fact here comes from this repository and its git history.
Facts that were not recorded at run time are marked as such.

| Item | Value | Source |
|---|---|---|
| Producer | `run_public_p6.ps1`, which runs `probe_public_p6.e` and writes the `TVPDIAG_D5*` lines | runner source |
| Harness | Frozen in `d6e0c7b` (2026-10-22 16:11 -0400). Probe, runner and include chain are byte-identical at every later commit | `FREEZE.sha256`, `git diff d6e0c7b` |
| Source tree | The parent of the results commit is `d6e0c7b`. `src/`, `examples/`, `docs/`, `package.json`, `README.md` and `CHANGELOG.md` are identical to the v0.5.0 integration commit `600ec16` | `git log`, `git diff 600ec16 f595274` |
| Recorded in | `f595274` (2026-10-22 16:43:57 -0400), together with `results/public_p6.sha256` and `RESULTS.md` | `git log -- results/` |
| Run time | Not recorded. The run finished between the freeze (16:11) and the results commit (16:43) | commit timestamps |
| Elapsed time | Not recorded. Timing is left out of the payload on purpose, so that it stays deterministic. The runner's 2,400 s process timeout did not fire, because the runner throws on timeout and so would not have written a payload | runner source |
| GAUSS | 26.1.4 | `RESULTS.md` |
| SSLib | Strict pin 2.1.2 (`a32885b`, `sslib.pin.json`), checked by the runner before and after the probe | `RESULTS.md`, runner source |
| Integrity preconditions | Freeze hashes, frozen private P6 payload hash `b3383657...0d4`, and a clean tracked diff of `tvp_diagnostics_p6/`, checked before and after the probe. A written payload implies that all of them passed | runner source |
| Release | `v0.5.0` tags `cdabed7`, which is a descendant of `f595274` and leaves the payload unchanged | `git show v0.5.0` |

Commit timestamps are set by the author. The runner's freeze-hash checks,
not the timestamps, are the binding evidence (`INDEPENDENT_REVIEW.md`,
section 1).
