# A2 results: direct-LM symmetric MVP covariance study

Protocol `dev/AIDS_DIRECT_LM_COVARIANCE_PROTOCOL.md` v2.3 (frozen; A1 freeze
manifest `942f774`). Pre-run manifest `PRERUN_MANIFEST.json` v1, committed
at `748fe21` (git blob sha256
`11603051cb8c586ff4ae416876534c5cab3cab57bf94c9b043a99b6e47c32b5c`;
`--verify-prerun`: PRERUN OK, 37 files). Confirmatory run 2026-12-24
09:25 to 2026-12-25 01:37 (EST), GAUSS 26.1.4, Python 3.12.0, numpy 2.5.1.

## Verdict: **PASS**, subject to the A2 independent review

`a2_analyze.py --mode conf --det` gives **PASS**: every binding design
(k = 1..8) passes C1, C2 and C3 in both families, and the integrity
requirements of section 10 held. Under section 9, PASS also requires
that the A2 independent review has no unresolved blocking finding. That
review has not been held yet. Until it closes, this is a PASS pending
review, and section 2.1 is not yet written.

## Gates (protocol 9; SW, HC form, CR form on D22; integer counts)

| k | design | R | method | S covered (mean) | E covered (mean) | S min/max | E min/max | unavail | C1 | C2 | C3 | pass |
| --: | --- | --: | --- | --: | --: | --- | --- | --: | --- | --- | --- | --- |
| 1 | D01 BASE-AIDS | 1000 | SW_HC | 33205 (0.9487) | 52262 (0.9502) | 932/963 | 933/964 | 0 | True | True | True | **True** |
| 2 | D06 SMALL-T100-AIDS | 1000 | SW_HC | 33130 (0.9466) | 51728 (0.9405) | 924/964 | 917/958 | 0 | True | True | True | **True** |
| 3 | A1-T250 (D01, T = 250) | 1000 | SW_HC | 33141 (0.9469) | 52189 (0.9489) | 929/961 | 938/963 | 0 | True | True | True | **True** |
| 4 | D10 IV-MODERATE | 1000 | SW_HC | 33258 (0.9502) | 52234 (0.9497) | 935/966 | 933/962 | 0 | True | True | True | **True** |
| 5 | D15 CURV-INTERIOR-AIDS | 1000 | SW_HC | 33316 (0.9519) | 52417 (0.9530) | 939/964 | 940/964 | 0 | True | True | True | **True** |
| 6 | D16 CURV-BOUNDARY-AIDS | 1000 | SW_HC | 33241 (0.9497) | 52333 (0.9515) | 933/968 | 933/970 | 0 | True | True | True | **True** |
| 7 | D21 HET-AIDS | 1000 | SW_HC | 33286 (0.9510) | 52331 (0.9515) | 925/966 | 934/967 | 0 | True | True | True | **True** |
| 8 | D22 CLUSTER-AIDS | 1000 | SW_CR | 32974 (0.9421) | 51665 (0.9394) | 924/956 | 923/959 | 0 | True | True | True | **True** |

C1 bounds: S [32550, 33950], E [51150, 53350]. C2: every target in
[900, 990]. C3: at most 20 unavailable. The full per-method table
(NV, IG, H1 comparators; the HC form on D22; the descriptive designs
k = 9, 10) is in `out/conf/analysis/tables.md`, and per-target detail is
in `out/conf/analysis/results.json`.

## Bootstrap check (protocol 5.4; published next to the gates, never changes them)

| k | WB attempted | WB fail | unreliable | WB basic S/E | WB pct S/E | basic meets C1+C2 | PB reps | PB median SE ratio | agrees |
| --: | --: | --: | --- | --- | --- | --- | --: | --: | --- |
| 1 | 1000 | 0 | False | 0.9490/0.9495 | 0.9480/0.9494 | True | 25 | 0.993 | True |
| 2 | 1000 | 0 | False | 0.9535/0.9505 | 0.9533/0.9500 | True | 100 | 1.008 | True |
| 3 | 1000 | 0 | False | 0.9476/0.9502 | 0.9482/0.9503 | True | 100 | 1.001 | True |
| 4 | 1000 | 0 | False | 0.9516/0.9513 | 0.9513/0.9514 | True | 0 | . | True |
| 5 | 1000 | 0 | False | 0.9508/0.9517 | 0.9510/0.9506 | True | 0 | . | True |
| 6 | 1000 | 0 | False | 0.9433/0.9474 | 0.9441/0.9481 | True | 0 | . | True |
| 7 | 1000 | 0 | False | 0.9495/0.9497 | 0.9499/0.9506 | True | 0 | . | True |
| 8 | 1000 | 0 | False | 0.9491/0.9515 | 0.9473/0.9511 | True | 0 | . | True |
| 9 | 1000 | 0 | False | 0.9523/0.9495 | 0.9529/0.9498 | True | 0 | . | True |
| 10 | 500 | 0 | False | 0.9429/0.9457 | 0.9437/0.9466 | False | 0 | . | False |

k = 10 (D17 SHARE-BOUNDARY, descriptive, R = 500) is the one
disagreement. WB basic meets C1 in both families and C2 on E, but misses
C2 on S: the lowest S target is `beta_1` at 447/500 = 0.894, below 0.900.
WB percentile gives the same pattern (`beta_1` 448/500). Under section 5.4
the bootstrap check never changes the gate result. Under section 9,
k = 10 is never gated.

## Integrity record

- A1 freeze manifest: MANIFEST OK (24 files). Symmetry manifest verify:
  OK. `quaidsdirectmvp_test.e`: ALL 53 CHECKS PASSED.
- A2-dev closed with no fixes (`A2_DEV_RECORD.md`).
- Confirmatory `integrity.csv`: **no entries**. `aborts.csv`: **no
  entries**. No ok = 0, ABORT, TIMEOUT or SW-unavailable replication on
  any design. covImpl = dgpImpl = 1 on every row. The caller's rndseed was
  unchanged on every main fit and PB replicate.
- Determinism I1 (`-Mode det`): 12 reruns (k = 1 r = 1, 500, 1000; r = 1
  of k = 2..10), **no difference** on the compared fields.
- Interim look (after k = 1 block 1, integrity and runtime only):
  3.74 s per replication, projected 12.6 h against the 72 h cap, so
  feasible. `out/conf/interim.json` repeats `INTERIM_RULE` and
  `INTERIM_RULE_REVIEW`.
- Runtime: 16.19 h elapsed wall time (16.06 h summed job time), within the
  72 h cap. No fit over 900 s.
- Operator notes, none of them an integrity failure under section 10.2:
  - Two dev runner invocations stopped on an operator-held log file.
    They were resumed under the harness rule (RESUME OK, 50/50 units
    reproduced); see `A2_DEV_RECORD.md`.
  - One confirmatory driver launch was stopped during preflight, before
    any job of k = 1 block 2 started, and relaunched. No output was
    affected. That launch left no artefact: `run_a2.ps1` overwrites
    `out/conf/logs/preflight.log` on every invocation, so the surviving
    copy is from the k = 10 launch. `out/conf/runlog.csv` has no extra or
    duplicate job: there are 190 main jobs (9 x 20 + 10 blocks) and 225 PB
    jobs (25 + 100 + 100), each unit exactly once, all DONE.
- **Timer artefact (reported as is).** k = 9 r = 497 records
  `wallMvp = -86395.648`. The job crossed midnight, and GAUSS `hsec`
  counts from midnight; the true value is about 4.35 s. `wallMvp` is an
  excluded (never compared, never gated) field, so the only effect is the
  k = 9 `wallMvp mean` of -82.53 s in `tables.md`'s runtime table. The
  harness is frozen, so it is not corrected.

## Development data (A2-dev, labelled as such)

Block 1 of every design and PB k = 2, r <= 5. Not a study result.

- `out/dev/analysis_closed/{results.json,tables.md}` holds the dev
  coverage numbers (section 10.1 step 3), from
  `a2_analyze.py --mode dev --dev-closed --outdir out/dev/analysis_closed`.
  It was produced after the confirmatory run, from the unchanged dev
  outputs, and is labelled `NOT A STUDY RESULT (dev)`.
- `out/dev/analysis/` is the earlier `--mode dev` run without
  `--dev-closed`, which withholds coverage. It is kept unchanged because
  the final manifest hashes it. The independent review (before-merge
  item 1) found that the dev coverage had at first been published only in
  this withheld form.

## Files

Committed: this file; `out/conf/analysis/{results.json,tables.md}`;
`out/conf/{integrity.csv,aborts.csv,runlog.csv,budget.json,interim.json}`;
`out/det/aborts.csv`; `out/dev/analysis/*`, `out/dev/analysis_closed/*`
and the dev accounting files;
`MANIFEST.json` and `MANIFEST.sha256`. `make_manifest.py --final` hashes
every file under `out/` (raw block files, segments, PB files, logs,
iso, and the 13.1 CSV export under `out/conf/analysis/csv/`).

The raw outputs (about 700 MB) are not committed. They stay on the run
machine, and the final manifest hashes each one, so any copy can be
checked later.

## Notes for later readers

- **Interim rule acceptance.** The interim projection rule
  (`INTERIM_RULE`) was accepted as a faithful reading of section 11.2,
  without a protocol revision, by the P3 re-review of PR #29 (merged as
  `544bade`) at head `153d542`. It was recorded as `INTERIM_RULE_REVIEW`
  in commit `ce8484c`.
- **`test_make_manifest.py` is environment-dependent after the run.**
  `test_verify_requires_commit_and_current_a1_digest` fails
  (`AssertionError: 0 != 1`) once the real `PRERUN_MANIFEST.json` is
  committed (`748fe21` onwards). The test expects `--verify-prerun` to
  report "not committed", but `committed()` finds the real committed
  manifest at the same relative path. It passes at `2cadd42`. The code
  under test is correct, so the failure is not a regression. The test
  file is hashed in the pre-run manifest and is left unchanged. It is not
  part of `run_source_tests.ps1` or CI. The harness `README.md` is also
  hashed in the pre-run manifest, so this note is here rather than there.
