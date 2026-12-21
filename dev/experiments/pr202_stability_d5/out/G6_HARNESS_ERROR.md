# D5: G6 harness error (owner decision needed: does it count as integrity failure 2?)

`run_d5_resume.ps1` ran `d5_g6.e` at 2026-12-21 12:38:07. It aborted with
`error G0122 : Bad file handle` at `d5_g6.e` line 86 (`fopen` of
`out/g6/m0_s0.txt`), because the directory `out/g6/` did not exist. The
script never creates it: `run_d5.ps1` creates `out/<set>/` for synthetic
sets, but G6 is not run through it, and the pre-run smoke test ran in a
scratch copy where the directory had been made by hand. No G6 output was
written (`out/g6_console.txt`, `out/g6_console.err.txt`).

The fix needs no edit to any file in PRERUN_MANIFEST.json: create `out/g6/`
and rerun `d5_g6.e`, which covers only the two Blanciforti86 fits.

Protocol section 9 counts a "harness error" during execution as an
integrity failure, and says that after two, D5 stops and the protocol needs
a revision. Integrity failure 1 is the H2 kill (`INTEGRITY_FAILURE_1.md`).
G6 is non-binding, truth-free and uses no held-out seed. Whether this
counts as failure 2 is the owner's decision. The analysis has not been run.
