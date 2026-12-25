# A2-dev record (protocol v2.3, section 10.1 step 3)

Run on branch `ec78/danio` at `ce8484c` (master `544bade` + the
INTERIM_RULE_REVIEW record), 2026-12-24, GAUSS 26.1.4.

Pre-checks (10.1 steps 1-2): `make_freeze_manifest.py --verify` printed
MANIFEST OK (24 files); `sym_reissue_manifest.py verify` passed (sidecar
`85860db9...e71aa`, equal to the digest in the A1 freeze manifest);
`quaidsdirectmvp_test.e`: ALL 53 CHECKS PASSED.

Run: `run_a2.ps1 -Mode dev -StudyRun` (all ten designs, block 1, r = 1..50,
WB), then `-Part pb` (k = 2, r = 1..5, B = 199).

- Main: 10/10 blocks DONE; PB: 5/5 DONE. `integrity.csv` and `aborts.csv`
  are empty; no ok = 0, abort, timeout or SW-unavailable replication; caller
  rndseed unchanged everywhere; covImpl = dgpImpl = 1 on every row.
- Summed job time 0.67 h. k = 1 block 1: 276.4 s (about 5.5 s per
  replication, against the 21.3 s interim feasibility threshold).
- **Operator interruption (not an integrity failure).** The first two
  runner invocations stopped after k = 1 block 1 because an operator-side
  `tail -f` on `out/dev/runlog.csv` held the file, so the runner's
  `Add-Content` failed after the job had finished. No GAUSS job failed. The
  third invocation resumed under the harness resume rule (stopped unit
  collected into `partial/`, unit rerun from r = 1) and printed
  `RESUME OK: 50 whole units of the partial file reproduced on the compared
  fields`, which also checks determinism for that block. The first job's
  time (about 5 min) is not in `budget.json`. Rule kept afterwards: no
  process holds a file under `out/` open while the runner runs.
- No implementation or harness fix was made. `make_manifest.py`'s
  `dev_closed` reports no problem: A2-dev is closed.
- `a2_analyze.py --mode dev` verdict: NOT A STUDY RESULT (dev). The dev
  coverage numbers are development data and are published with the A2
  results, labelled as such. Nobody looked at them before this record and
  the pre-run manifest.
- Dev coverage tables (added after the independent review of PR #36):
  `out/dev/analysis_closed/`, from `a2_analyze.py --mode dev --dev-closed`.
  `out/dev/analysis/` is the earlier run without `--dev-closed`, which
  withholds coverage.
