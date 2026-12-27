# Independent review: PR #43 (D-C4.4 scenario engine validation run)

- PR head: `4a88ef1486295869f64de7f7b1944e000824de65` (base `b303a05`)
- Reviewer: independent agent (not the author), 2026-12-27
- Checked against: `dev/SCENARIO_ENGINE_DESIGN.md` sections 7, 8.1, 8.2, 11
  (D-C4.4 row and the O10 note); `dev/ROADMAP.md` 2.0 and O10;
  `tests/quaids_scenario_recovery_test.e` (the K5 threshold fixed in D-C4.3)

## Verdict: MERGE AFTER FIXES

The numbers are right. Every number I checked matches the raw logs, and my
own reruns of K5, R1 and the GAUSS-side R1/R2 comparisons give the same
results. The thresholds are the prespecified ones. No frozen or shipped
file changed. One blocking problem remains: the raw logs that the README
cites as the evidence are not in the PR, because `*.log` is gitignored.
The design requires "Results committed", and ROADMAP 2.0 requires the
evidence to sit next to the results, so B1 must be fixed before merge.

## What was checked

1. **Completeness.** The record covers the six scenario test files from
   design 8.1, including approx (I4), recovery (K5) and replicate (I6, I7,
   bootstrap). It covers all 15 guards from 8.2: the names in `run_suite.ps1`
   match the `run_source_tests.ps1` entries, and the expected messages are
   read from that file. It also covers R1 (self-test plus rerun), R2 (rerun
   plus GAUSS comparison), K5 and timing on `H = 10,000` (T1 to T6). The only
   8.1 item not run is `package_public_api.e`, an installed-package gate (N1).
2. **Thresholds.** K5 uses `tolK = 4`
   (`tests/quaids_scenario_recovery_test.e:67`, applied at `:93`). Its
   header says the value was "fixed before the first run" (`:11-17`). The
   file was last changed in D-C4.3 (`c81dc7d`, 2026-12-24), and this PR does
   not touch it. So the threshold is the one prespecified in D-C4.3, not one
   chosen after the run. The design sets no timing threshold: the 11 row
   says only "timing on `H = 10,000`", and section 5 mentions timing only as
   a possible future optimisation. The README says the timing is
   descriptive (`README.md:24-27`). No public doc (`docs/`, `README.md`,
   `examples/`) makes a speed or runtime claim about the scenario or
   incidence procedures.
3. **Reproducibility.**
   - The README gives the commands, environment, GAUSS version
     (26.1.4, build 5565), the K5 seeds (501, 502) and the load check.
   - I compared the uncommitted raw logs in the author's workspace (`brill`,
     same HEAD) with the summaries:
     - the recovery log shows LA-AIDS S3 at 2.32 / 2.32, S2 at 2.31,
       QUAIDS 1.58 and 1.03, and the All-row est/true values exactly as in
       `README.md:63-66`;
     - `timing_raw.log` has T6 reps 1.136, 1.119, 1.132, 1.124 and 1.100,
       giving a median of 1.124 (`timing_summary.csv:7`, README "1.12");
       the log has 115 `TIMING,` lines (10 blocks x 11 + 5);
     - `r1_selftest.log` says ALL 34 CHECKS PASSED; `r2_survey.log` says
       5500 rows, R 4.5.0, survey 4.5;
     - the I7 LA-AIDS max |dB| is 4.410e-05.
   - I checked the committed blob ids in `reference_rerun_hashes.csv`
     against `git rev-parse HEAD:tests/fixtures/scenario/*`. All four match.
4. **LA-AIDS Stone-index limitation.**
   - `README.md:47-53` and `:135-137` are accurate. `src/quaids.src:314`
     builds the index with `stone*meanc(w)`, which uses unweighted mean
     shares. The I7 log shows the weighted LA-AIDS fit differs from the
     duplicated-row fit by 4.4e-5. The wording agrees with
     `PROJECT_STATUS.md:205-208` and `src/quaidsscenario.src:1323-1327`.
   - **No public doc says anything about it, either way.** The premise that
     the PR #40 public docs already state it is not correct. `docs/` has no
     mention of "Stone" together with weights or replicates. The only
     mention is in the dev-facing CHANGELOG (`CHANGELOG.md:146-147`). See N2.
5. **No src/tests/docs/version/frozen change.**
   `git diff --stat origin/master...HEAD` lists only `CHANGELOG.md`,
   `PROJECT_STATUS.md`, `dev/ROADMAP.md` and new files under
   `dev/experiments/dc4_4_validation/`. Results of the checks:

   | Check | Result |
   | --- | --- |
   | `a1_covariance --verify` | MANIFEST OK (24 files) |
   | `dc2_reissue_manifest verify` | manifest OK (43 files) |
   | `tvp_speed_t2 --verify` | MANIFEST OK |
   | `pr202_stability_d2 --verify` | MANIFEST OK (33 files) |
   | `a2_covariance make_manifest.py --verify-prerun` | PRERUN OK (37 files) |
   | `verify_package_manifest`, `verify_public_api`, `verify_docs_consistency`, `verify_docs_quality` | all PASS |
6. **Light reruns.** All ran against the source tree from `tests/`; the
   shared install was not touched and the timing was not rerun.
   - `quaids_scenario_recovery_test.e`: ALL 6 CHECKS PASSED, with exactly
     the same printed statistics, max 2.32.
   - `scenario_reference.py --self-test`: ALL 34 CHECKS PASSED.
   - The R1 rerun to a temp directory gives all three blob ids identical to
     HEAD.
   - `quaids_incidence_test.e`: ALL 44 CHECKS PASSED, including R1 (2970
     group stats at 1e-8, 1100 `se_design` at 1e-6) and all five R2 lines.

## Findings

**B1. The raw logs the README cites are not committed. `*.log` is
gitignored.**
- `.gitignore:21` (`*.log`) excludes every log under
  `dev/experiments/dc4_4_validation/logs/`. The PR commits only
  `suite_console.txt`, `suite_summary.csv` and `timing_load.txt`.
- The README points to the missing files as the evidence:
  - `README.md:44-45`: per-job `logs/<name>.log`;
  - `:71-72`: `r1_selftest.log`, `r1_reference.log`;
  - `:86`: `r2_survey.log`;
  - `:131`: `timing_raw.log`;
  - `:155-156`: the GAUSS version "is in the job banner in
    `logs/timing_raw.stderr.log`";
  - `:187-191`: the file list.
- The GAUSS-version evidence is therefore missing from the repository. The
  committed `timing_load.txt:1` has a blank `GAUSS:` line.
- So are the K5 per-model statistics, the I7 4.41e-5 figure and the
  per-repetition timings behind `timing_summary.csv`.
- Fix: force-add them (`git add -f dev/experiments/dc4_4_validation/logs/*.log`),
  as `dev/experiments/pr202_stability_d5/out/*/logs/*.log` already were, or
  add a `!dev/experiments/dc4_4_validation/logs/*.log` negation.
- I checked the copies in the author's workspace and they match the
  summaries. Once they are committed, this finding is resolved.

**N1. The suite scope is implicit.**
- The design 11 row says "full suite". The record runs the scenario suite
  from design 8.1/8.2, which is what the D-C4.4 task names. It does not run:
  - `package_public_api.e`, which is listed in 8.1;
  - the rest of `run_source_tests.ps1`.
- This is defensible: no `src/` change since `b303a05`, and the
  installed-API gate belongs to the release gate.
- Suggest one sentence near `README.md:3-7`. It should say that "full suite"
  means the design 8.1 scenario files and the 8.2 guards, and that
  `package_public_api.e` and the full `run_source_tests.ps1` are left to
  `run_release_gate.ps1` at the 0.7.0 step.

**N2. Pre-existing public-doc gap: the LA-AIDS replicate limitation is not
in any public doc.** This was not introduced by this PR.
- `docs/command-reference/quaidsReplicateWeightFit.md:26-31` offers
  "one delete-one-PSU jackknife replicate" as a supported input column.
- `docs/METHODOLOGY_NOTES.md:843-857` presents the result as the JK1/BRR
  covariance, with no LA-AIDS caveat.
- Yet `PROJECT_STATUS.md:206-208` records that the shipped
  `quaidsReplicateWeightFit` is affected: zero-weight rows still enter the
  unweighted Stone index.
- No public doc contradicts the README; they are only silent. The scenario
  replicate procedure is internal (`docs/public-api.json:156`), so the PR #40
  public slice does not expose it directly.
- Recommend tracking a short caveat in those two public pages as a
  pre-0.7.0 item. The effect on the fixture is small (max |dB| 4.4e-5), but
  the docs should not imply exact delete-PSU refits for LA-AIDS.

**N3. Timing seeds are missing from the README.**
- `README.md:57-59` gives the K5 seeds.
- The timing seeds are only in the script header
  (`timing_h10000.e:15`, `:21`): 4401 (lnx jitter), 4402 (LA-AIDS) and
  4403 (QUAIDS).
- Add them to the timing "Sample" paragraph (`README.md:101-110`).

**N4. `reference_rerun_hashes.csv:1` is a `#` comment line in a CSV file.**
Standard CSV readers will treat it as a data row. Move the note to the
README, or rename the file to `.txt`.

**N5. CHANGELOG formatting.**
- The new `### Development` heading (`CHANGELOG.md:153`) follows the
  previous entry's last line with no blank line in between.
- It renders correctly under CommonMark, but every other heading in the
  file has a blank line before it.
