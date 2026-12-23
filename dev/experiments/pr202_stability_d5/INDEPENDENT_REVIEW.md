# Independent review: PR-202 stage D5 (PR #13, branch `ec78/pr202-d5`, head `e181cff`)

Reviewer: separate agent session with no authoring role in D2-D5 (protocol
`dev/PR202_STABILITY_D2_PROTOCOL.md` section 12). Read-only review. Nothing
was pushed, commented on, or changed on GitHub. The PR branch was checked
out detached at `e181cff` in the reviewer's own worktree. Recomputation
scripts are in `review_scratch/` (untracked).

## Verdict

**Merge after fixes.** The evidence is sound. Every binding number in
`RESULTS.md` reproduces exactly from the raw per-seed outputs and from
`sweep_200.csv`. Both manifests verify, and the frozen seed sets were used.
Both incidents are handled as the owner decided. The section 10 fail rule is
applied correctly, and I found no production overclaim in the PR. The fixes
are small: F1 (a CHANGELOG entry, required by repository policy) and F2 (one
sentence in `RESULTS.md` states the criterion direction backwards). F3-F8
are low or nit and can be fixed in this PR or tracked. F9 is a release
blocker for 0.6.0, not a merge blocker for this PR.

## What was checked, and the result

### (1) Manifests: all OK

- `dev/PR202_STABILITY_D2_PROTOCOL.md` git blob SHA-256 =
  `9c1fee660523b2b1d3f931a6802d13f9312cdf6b33293d82595da3a42bc10d49`,
  identical at `229e10b` and `e181cff`, and equal to the value in
  `FREEZE_MANIFEST.json`. The CRLF working-tree copy hashes differently
  (`c486e5f1…61bc`) only because of `autocrlf`. The manifests' hash rule
  normalises CRLF to LF.
- `make_freeze_manifest.py --verify` -> `MANIFEST OK (33 files)` (I re-ran
  it at review time). The `FREEZE_MANIFEST.sha256` sidecar matches the
  file: `6ca9796f…5be2`. The `229e10b`->`e9dea8f` (D4) re-issue changes
  only the `src/quaids.sdf` entry, as the owner approved. The diff is one
  line.
- `make_manifest.py --verify-prerun` -> `PRERUN OK (30 files)`.
  `PRERUN_MANIFEST.json` records the D2 digest `6ca9796f…` and git head
  `e9dea8f`. Pre-run commit `b356ca4` (00:38:54) predates the A1 start
  (00:38:57) and every held-out output (first committed in `fe1becb`).
  Freeze commit `229e10b` precedes all of them.
- `MANIFEST.sha256` (`85fe3a46…344b`) equals the LF-normalised git blob
  of `MANIFEST.json`. I recomputed all 3,618 entries in `MANIFEST.json`
  independently: **0 mismatches, 0 missing**. (See F4 for 4 tracked files
  it does not list.)
- The PR touches only `dev/experiments/pr202_stability_d5/`:
  `git diff --name-only e9dea8f e181cff` has no other path. No `src/` file
  changed.

### (2) Seed sets: frozen, no dev or revision seeds held out

- `out/H1/`: 340 files, seeds 31-200, 170 distinct per model.
- `out/H2/`: 400 files, seeds 6001-6200, 200 distinct per model.
- `out/det/`: 31, 115, 200, 6001, 6100, 6200, both models.
- Dev seeds 1-30 appear only in `out/dev/`, which is the E check.
- No file anywhere under `out/` has a seed above 6200, so the revision
  block 6201-6400 was never touched.
- Each file's `SEED` row model and seed match its file name.
- `run_d5.ps1:43-46` refuses seeds outside the set and the revision block.

### (3) Gates recomputed independently: all RESULTS.md numbers confirmed

I re-derived the populations from the raw `SEED` rows. The rules are:
NC = `converged == 0`; SW = `pfErr > 1`; UO = `pfErr <= 1 < bsErr`;
CC = both errors `<= 1`. `pfErr` excludes the u row (frozen `_d1Labels`).
The analysis code was not reused. Clopper-Pearson 95% intervals come from
scipy `beta.ppf`. There are 0 label-missing seeds.

| check | recomputed | RESULTS.md |
|---|---|---|
| G1 H1 AIDS / H1 QUAIDS / H2 AIDS / H2 QUAIDS SW with `startStable = 1` | 0/16, 0/29, 0/11, 0/22 (CP95 lower 79.4, 88.1, 71.5, 84.6%) | same; totals AIDS 27/27, QUAIDS 51/51, **PASS** |
| G2 AIDS CC flagged, H1 ∪ H2 | 2/159 = 1.3%, CP95 0.2-4.5% (H2 6048, 6110) | same, **PASS** |
| G2 QUAIDS CC flagged, H1 ∪ H2 | 13/95 = 13.7%, CP95 7.5-22.3% (H1 45 97 126 146 148 166 177 188 198; H2 6092 6124 6132 6151) | same, **FAIL** |
| G2 per set | AIDS H1 0/71, H2 2/88 (0.3-8.0%); QUAIDS H1 9/42 (10.3-36.8%), H2 4/53 (2.1-18.2%) | same |
| G3 NC status 1 in both tiers, `startStable = 0` | AIDS 141/141 (64+77), QUAIDS 210/210 (91+119) | same, **PASS** |
| G4 | 12/12 det files identical to the held-out files in every token except the 5 timing columns. `rngCd = rngMs = 1` on every H1/H2 seed. | **PASS** |
| G5 | `out/g5_git_diff.txt` exit 0. `out/g5_source_tests_console.txt` ends `run_source_tests.ps1: PASS`. | **PASS** |
| UO | 0/57 flagged (AIDS 19+24, QUAIDS 8+6) | same |
| Bucket view | bucket-wrong flagged AIDS 16/35, 11/35; QUAIDS 29/37, 22/28. bucket-correct flagged 0/71, 2/88, 9/42, 4/53. | same |
| SW signals | AIDS probe 16/11, arm 2/0, clustering 2/1. QUAIDS probe-invalid 4 (H1) + 2 (H2) = 6/51, 2 with status `PROBE-FAILED`, the rest clustering. | same |
| Flagged QUAIDS CC statuses and probeGaps | 12 `DOMINATED`, 1 `MULTIPLE-SOLUTIONS` (188); gaps 0.275 … 1.424 | same |

From `out/analysis/sweep_200.csv` (seeds 1-200 = dev + H1): 400 rows. The
populations recomputed from `bsErr`/`pfErr` agree with the `population`
column in every row. The bucket table at `RESULTS.md:248-255` reproduces:
AIDS 78/0, 38/20, 84/84 and QUAIDS 109/0, 43/9, 48/39 (n / stable). All
29 `startStable = 1` converged-but-wrong cases are UO.

G6: `out/g6/m0_s0.txt` shows AIDS `START-STABLE-OBSERVED`, 7 iterations,
critGap 0.00086, cheap `NO-CAUTION`. `out/g6/m1_s0.txt` shows the QUAIDS
caller not converged after 100 iterations (finalErr 842), and both tiers
`NOT-CONVERGED`. This matches `RESULTS.md:158-170`.

**Reproducibility spot check.**
- I re-ran 4 seeds through the unchanged `d5_seed.template.e` and
  `d5_includes.inc`, in an isolated scratch copy: H1 QUAIDS 45, H2 AIDS
  6048, H2 QUAIDS 6132 and H2 QUAIDS 6173.
- All 4 are identical to the committed outputs in every token except the
  timing columns. That includes 6173, which finished in 9.9 s.
- Separately, all 372 outputs of the failed first H2 attempt
  (`out/H2_attempt1_failed/`) are identical to the rerun (`out/H2/`)
  except for timing. Reproducibility therefore holds well beyond the 12
  G4 pairs.

### (4) Incidents: handled per the owner decisions

- **H2 seed 6173 (integrity failure 1 of 2):**
  - Recorded in `out/INTEGRITY_FAILURE_1.md` and `STOP_NOTE.md`.
  - The failed attempt's 372 outputs, the empty `m1_s6173.log` and the
    `.log.err` (banner and job header only) are kept in
    `out/H2_attempt1_failed/`, and the analysis excludes them.
  - All of H2 (both models, 400 seeds) was rerun by `run_d5_resume.ps1`.
    It has no per-seed cap: each call's timeout is the remaining 8 h
    budget (`run_d5_resume.ps1:28-33`).
  - Seed 6173 took 7.59 s in the rerun (`out/H2/runlog_m1.csv:173`).
  - The 8 h accounting (about 2.4 h) is consistent.
- **G6 G0122 (missing `out/g6/`):**
  - Recorded in `out/G6_HARNESS_ERROR.md` and `RESULTS.md:172-190`.
  - The first attempt's consoles are kept in `out/g6_attempt1_failed/`.
  - It is not counted as integrity failure 2, per owner option (i).
    `d5_g6.e` is unchanged (PRERUN OK).
- **No-rerun rule:** this was respected. No seed was rerun for any reason
  other than integrity, and the interim look (`out/interim.txt`) shows
  integrity and runtime only.

### (5) Fail rule and overclaim

- `RESULTS.md:21-29` applies section 10 as worded:
  - the result is published as is;
  - iterated AIDS/QUAIDS stay Experimental;
  - the diagnostic ships only with the failure stated;
  - the gate is not reinterpreted;
  - no production claim is made.
- The verdict table reports G2 as **FAIL** with its CP interval.
- The "pattern" paragraph (`RESULTS.md:118-123`) explicitly disclaims any
  reinterpretation.
- I found no claim of uniqueness, global optimality or correctness in
  `RESULTS.md` or the PR body. The cheap tier is described as unable to
  detect wrong fits on its own (`RESULTS.md:224`).
- The PR changes no docs or CHANGELOG. The already-merged D4 docs still
  say "pending" (F9). They are stale, not an overclaim.

## Findings

| # | severity | where | finding |
|---|---|---|---|
| F1 | Medium (fix before merge) | `CHANGELOG.md:7-13` (unchanged by the PR) | The PR adds no CHANGELOG entry. CLAUDE.md's version policy says "Every change gets a `CHANGELOG.md` entry regardless". The 0.6.0 header still reads "release held for PR-202 stage D5", which describes a state D5 has now ended. Add a "D5 evidence records (no package API change)" bullet stating the G2 QUAIDS FAIL, so the result is stated where releases are read. Updating `PROJECT_STATUS.md` is advisable for the same reason. |
| F2 | Medium (fix before merge) | `RESULTS.md:119-121` | "the probe found a criterion **lower** than the caller's by more than critTol" is backwards. Protocol section 4.4-4.5 (`probeCrit` = the **largest** eligible `critExact`; `critBest` = the largest; dominated iff `critBest - critUser > critTol`) makes the criterion higher-is-better. Every flagged seed has `probeCrit > critUser`. Example: H1 QUAIDS 45, critUser -5.7459, probeCrit -5.4709, gap +0.275. It should read "higher (better) than the caller's". This is a factual statement in the published result. |
| F3 | Low | `RESULTS.md:208`; the PR body ("No seed took over 900 s") | "Seeds over 900 s: none" omits H2 QUAIDS 6173 in the failed attempt, which ran about 4,740 s before it was killed. Section 8.3 says "Seeds over 900 s are listed". The run is documented at `RESULTS.md:194-200` and `:284`. Still, the listing line should name it, for example: "none in the analysed runs; 6173 ran about 4,740 s without finishing in the failed attempt and 7.59 s in the rerun". |
| F4 | Low | `MANIFEST.json` (`"files"`, line 3650 onward) | The final manifest does not list `run_d5_resume.ps1`, which produced every analysed H2 and det output and the G6 attempts. It also omits `STOP_NOTE.md` and `.gitignore`. All are tracked, and the README promises "every D5 file and its hash" (`RESULTS.md:292-293`). The resume wrapper is the most material omission. Add these files, or say why they are excluded. |
| F5 | Low | `run_d5_resume.ps1:46-51`; `out/resume_console.txt` (last 3 lines) | The wrapper checks neither the G6 exit code nor whether the outputs exist. It therefore logged `done G6` and `D5 RESUME COMPLETE` at 12:38:08 although G6 had aborted with G0122. The error was caught by hand and recorded correctly, but the machine log contradicts it, and no log line records the G6 rerun (time, command, exit code); only `RESULTS.md:187-189` asserts it. Annotate `resume_console.txt`, or add a one-line rerun record next to `G6_HARNESS_ERROR.md`. |
| F6 | Low (observation) | `out/INTEGRITY_FAILURE_1.md:7-8`; `RESULTS.md:284` | The root cause of the 6173 stall is unknown, and the protocol does not require one. The seed is deterministic and quick (7.59 s in the rerun, 9.9 s in this review, identical output), and the `.log.err` stops after the job header. This points to a process-level stall rather than to the diagnostic. The two documents describe it inconsistently: one says "the GAUSS run itself did not fail", the other says "hung job", and `STOP_NOTE.md` says "hung or only slow is unknown". Consider one consistent phrase, such as "stalled; cause unknown; not reproduced". No action is needed for the gates. |
| F7 | Nit | `RESULTS.md:97-98` | "`NOT-CONVERGED` in the multi-start tier only (nValid < minValid), because the caller's own fit converged" reads as if the caller's convergence caused the status. Suggest: "…in the multi-start tier only (nValid = 1 < minValid = 2); the caller's own fit converged." |
| F8 | Nit | `README.md:15-16` (D5 dir) vs. this task | The D5 README names the review file `INDEPENDENT_REVIEW.md`, and protocol section 12 asks for it in `dev/experiments/pr202_stability_d5/`. This review was written to the reviewer's workspace as `INDEPENDENT_REVIEW_D5.md`, as the task asked. When it is committed, use the protocol's path and name, with the author's responses, as section 12 requires. |
| F9 | Medium (release blocker for 0.6.0, not for merging #13) | `docs/FEATURE_SUPPORT_MATRIX.md:26,54,60-63`; `docs/command-reference/quaidsStabilityMultiStart.md:107-117`; `docs/command-reference/quaidsStabilityDiagnostics.md:92-93`; `README.md:146,166` | The public docs still say "held-out validation pending" and "Until it passes…". After D5, the fail rule requires the diagnostic to ship only with the failure stated: QUAIDS false-alarm rate 13.7% (CP95 7.5-22.3%) against the 10% ceiling, AIDS 1.3%, UO 0/57 detected. The PR body defers docs explicitly, which is acceptable for a dev-results PR, but 0.6.0 must not be released until these pages are updated. Section 12 item 7 also asks for release-gate evidence. G5 has the full source suite but no `run_release_gate.ps1` run, so that evidence is still owed before any release. |

Not independently re-audited here: section 12 item 3 (the implementation
matches sections 2-4 constant by constant). Indirect evidence is strong:
- E reproduced D1 with every difference exactly 0 (`out/equiv_check.txt`);
- `critTol` 0.12, `coefTol` 0.05, `shareTol` 1e-3 and `minValid` 2 appear
  on every output row;
- `src/quaidsstability.src` is byte-identical to `e9dea8f`.

A line-by-line audit was outside this task's scope.

## Merge blockers for PR #13

Only F1 and F2, both small text edits. Nothing in the evidence, the gate
computation or the incident handling blocks the merge. F9 blocks the 0.6.0
release, not this PR.

## Author responses (protocol section 12)

Written by the D5 author session, 2026-12-22. The review text above is
committed unchanged from the reviewer's `INDEPENDENT_REVIEW_D5.md`. The
owner approved applying F1-F8 to PR #13; F9 is a separate release task.

| # | response |
|---|---|
| F1 | Fixed. `CHANGELOG.md` 0.6.0 gains a "D5 evidence records (no package API change)" bullet with the result: QUAIDS G2 FAIL 13/95 = 13.7% (CP95 7.5-22.3%) against the 10% ceiling; AIDS 2/159 = 1.3% PASS; UO 0/57 detected. The 0.6.0 header no longer says the release is held for D5; it now says it is held for the D5 documentation update (F9) and release-gate evidence. `PROJECT_STATUS.md` updated to match. |
| F2 | Fixed. `RESULTS.md` now says the probe found a criterion higher (better) than the caller's by more than critTol. |
| F3 | Fixed. The `RESULTS.md` over-900 s line and the PR body name H2 QUAIDS 6173 (about 4,740 s without finishing in the failed attempt; 7.59 s in the rerun). |
| F4 | Fixed. `MANIFEST.json` reissued by `reissue_manifest.py` (same hash rule and groups, `make_manifest.py` not edited) with a `post_run_records` group: `run_d5_resume.ps1`, `STOP_NOTE.md`, `.gitignore`, this review and the reissue script. `MANIFEST.sha256` reissued; noted in `RESULTS.md` ("Files"). `python -I reissue_manifest.py --verify` gives `MANIFEST OK`. |
| F5 | Fixed. One-line rerun record `out/G6_RERUN.txt` (2026-12-21 16:37:50, `tgauss -b -x d5_g6.e`, exit code 0) next to `out/G6_HARNESS_ERROR.md`; `out/resume_console.txt` carries an appended, marked annotation that its `done G6` / `D5 RESUME COMPLETE` lines are wrong about G6. `run_d5_resume.ps1` itself is left as run. |
| F6 | Fixed. `RESULTS.md`, `out/INTEGRITY_FAILURE_1.md` and `STOP_NOTE.md` now use one phrase for 6173 in the failed attempt: "stalled; cause unknown; not reproduced". No gate is affected. |
| F7 | Fixed. `RESULTS.md` now reads "`NOT-CONVERGED` in the multi-start tier only (nValid = 1 < minValid = 2); the caller's own fit converged" (both seeds checked: nValid 1, minValid 2). |
| F8 | Fixed. This file is committed as `dev/experiments/pr202_stability_d5/INDEPENDENT_REVIEW.md` with these responses. |
| F9 | Not addressed in PR #13 by owner decision: the public-docs update and a `run_release_gate.ps1` run are a separate 0.6.0 release task and block that release. |
