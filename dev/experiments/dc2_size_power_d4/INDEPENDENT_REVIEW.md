# Independent results review (protocol s12): D-C2.4 run of PR #34

- PR: https://github.com/ec78/gauss-aids-model/pull/34, head `33320c2`, branch `dc2-size-power-d4`
- Protocol: `dev/DC2_ENDOGENEITY_SIZE_POWER_PROTOCOL.md` v1, freeze `f0769df`, freeze manifest v1 digest `0017b9c0...d89219`
- Reviewer: a separate session (kraken workspace). It had no role in writing D-C2.2 or D-C2.4, and it did not take part in the harness review rounds 1-3.
- Date: 2026-12-25
- Method: a fresh detached checkout of `33320c2` in a scratch worktree. I wrote my own analysis script that does not use `dc2_analyze.py`, ran the author's analysis again, ran the unit tests, reran 15 replications in GAUSS to check they match bit for bit, and did a trial merge into `origin/master` in a second scratch worktree. Nothing was pushed, commented, labelled or merged. Both scratch worktrees were thrown away.

## Verdict

**MERGE.** I found no blocking finding. The pass candidates for LA-AIDS, iterated AIDS and QUAIDS become final passes under s8.3. Before the merge, the four documentation and merge-method items B1-B4 below need doing. None of them changes a result, a gate or a claim.

## 1. Freeze and G-COMPAT (fresh checkout of 33320c2)

| Check | Result |
| --- | --- |
| `make_freeze_manifest.py --verify` | `MANIFEST OK (42 files)`; the sidecar digest is `0017b9c0a49a...d89219` (v1) |
| `f0769df` is an ancestor of `33320c2` | yes; `f0769df` is also on `master` |
| s8.2 command `git diff --exit-code f0769df <c> -- . ':(exclude)dev/experiments/dc2_size_power_d4/'`, run from the repository root | empty for the run commit `23375c3` and for the head `33320c2` |
| Non-addition changes in `f0769df..33320c2` (`--diff-filter=a`) | none: all 803 files are additions under `dev/experiments/dc2_size_power_d4/` |
| Pre-run manifest committed by itself before any study cell | `3835d8c` (01:45:04) changes only `PRERUN_MANIFEST.json`. After the run-start fix, `23375c3` (01:57:03) also changes only that file. The first study cell finished at 01:57:46. The tree at `23375c3` has no `out/cells/` (only `out/prerun_checks/smoke_rerun/`). |
| `make_prerun_manifest.py --verify` at `33320c2` | `PRERUN MANIFEST OK (12 files, freeze digest 0017b9c0...)` |
| GAUSS harness files across every manifest version (`3835d8c`, `23375c3`, `485ff83`, `33320c2`) | the hashes of `dc2_lib.src`, `dc2_harness.e`, `dc2_includes.inc`, `dc2_prereq.e` and `dc2_guard_check.e` never change. Only `dc2_analyze.py`, `dc2_runner_lib.ps1`, `run_dc2.ps1` and their tests change. |
| Raw outputs on the machine (author workspace `coral`, at `33320c2`) | `git status` is clean. `out/` holds 219 cell files, an empty `out/aborted/`, and only ignored scratch files (`prereq_*.txt`, `__pycache__`). The committed cell files are the raw outputs. |
| `run_source_tests.ps1` | `SOURCE-TESTS PASS` with no skips on `3835d8c` before the run, and on `23375c3` after the study (`out/prerun_checks/source_tests_run_commit.txt` ends `run_source_tests.ps1: PASS`). Outside the experiment directory, `3835d8c` and `23375c3` have identical trees (I checked this). See nit N1. |

The manifest does not hash the outputs (the protocol does not ask for that). I checked them by reproducing them instead, in s3.

## 2. The two harness defects fixed mid-run

### (a) G-COMPAT pathspec, found at study start (`fb375c0`, manifest `23375c3`)

- **Allowed:** yes. The runner's own guard refused the first `-Mode study` start on `3835d8c` (`out/prerun_checks/study_pass1.err`: `DC2 GUARD: G-COMPAT fails`) before any GAUSS job ran. That makes it a failed prerequisite (s9.3 first bullet, s11.3 step 0): "stop before any study seed; fix the implementation or harness". It is not an integrity failure during the run, and it does not count toward the two-failure stop.
- **Procedure:** `out/` was committed as it was (`f4ea9ff`, including the refusal log), then the fix (`fb375c0`), then a new pre-run manifest committed by itself (`23375c3`, `git_head = fb375c0`). The smoke rerun (`smoke_rerun2`, 01:57:14-01:57:24, after `23375c3`), `-GuardCheck`, the `out_smoke` refusal and `dc2_prereq.e` were all redone on it and logged as `PRERUN-CHECKS on 23375c3` before cell 101.
- **Independent diff check:** `fb375c0` changes only `dc2_analyze.py` (`git_compat`), `dc2_runner_lib.ps1` (new `Test-GCompat`), `run_dc2.ps1` (calls it), the two test files and README. The new pathspecs (`':/' ':(exclude,top)dev/experiments/dc2_size_power_d4/'`) are equivalent to the protocol's root-relative command. I confirmed that command myself (s1 table). No GAUSS file, seed, constant or study input changed.
- **Published accurately:** yes, in `run_log.txt` (`PRERUN-DEFECT`), README "Run-start defect" and RESULTS.md defect 2.

### (b) `+DEN` in `pV3`, found at the final analysis (`ee39f6c`, manifest `485ff83`)

- **Facts confirmed:** the only non-numeric tokens in the 258,000 rows are `NA` (`finalErrIV`/`finalErrAux` for LA-AIDS, 86,000 each), `OK` (reason columns) and `+DEN`. `+DEN` appears **only in `pV3`**, in 1,604 rows of exactly the 12 cells the log's CORRECTION line names (c205, 230, 235, 240, 265, 290, 295, 300, 325, 350, 355, 360). No size cell has it, and nor does any `pV1`/`pV2` value.
- **Allowed:** yes. The fix touches only `dc2_analyze.py` and its test, inside the experiment directory, with a new committed manifest (s9.3). The run was already closed (G-DET PASS) when it was found. The failed `--mode final` raised in `load_cells()` before it printed anything (`mode_final` loads every cell before `summarise`/print), so the analysis that produced results ran once (s11.4). No cell needed a rerun: the data are correct and the problem was in parsing. I also reran c235 r = 1-5 in GAUSS, and it printed the same `+DEN` rows (r = 1, 3, 5) bit for bit.
- **Procedure:** `out/` was committed as run (`2604a41`, which already includes the 02:52:36 `ANALYSIS-DEFECT` line). The CORRECTION line was then appended (`fb09d52`, one inserted line, nothing edited). Next came the fix (`ee39f6c`), a new manifest (`485ff83`, `git_head = ee39f6c`), the analysis and RESULTS.md (`16f68a5`), and a final manifest (`33320c2`).
- **Independent diff check:** `ee39f6c` changes `dc2_analyze.py` (a `DEN_TOKENS` map inside `num()`), `test_dc2_analyze.py` (one new test) and README only. `485ff83` changes only the `dc2_analyze.py`/test hashes and `git_head`.
- **Effect beyond parsing:** none on any gated or reported decision. Every true value behind `+DEN` lies in (0, 2.2e-308), so a rejection at 1/5/10% is certain whatever value replaces it. `+DEN` appears only in V3, which is not gated, and only in power cells. The KS distance is computed only for the size table, which has no `+DEN`. Side effect: `num()` is applied to every numeric column, so a `+DEN` in `pV1`/`pV2` would also have been accepted without notice. None is present, so this has no effect here.
- **Published accurately:** yes (run log, README "Final-analysis defect", RESULTS.md defect 3). The first log line misstated the affected models. The appended CORRECTION fixes it, and RESULTS.md has the corrected list. See nit N2 on how the defect is classified.

## 3. Verdict computation, recomputed from the raw cells

**My own analysis** (`kraken_review/indep.py`): it parses the CSVs with `csv` and computes exact Clopper-Pearson intervals with `scipy.stats.beta`, rejecting when `p < a`. It does not use `dc2_analyze.py`. It checked:

- the column header against the s11.1 list for all 219 files;
- the row counts (2,000 or 1,000), `r = 1..R` in order, and `seed = 30,000,000 + 10,000c + r` for every row;
- model, T, IV level, `rhoScale` (0 for size cells, 0.1 for power cells) and `rhoMult` against s4.3 and s5 for every row.

It found 0 problems and got these results:

- **258,000 replications, 0 unavailable** for V1, V2 and V3.
- **G-SIZE:** all 6 gated cells pass for each model and each variant (V1, V2). Each model has 36 gated (cell, variant) pairs in total; **26 are clean and 10 pass without being clean**. The 10 are cells 101, 113, 114, 125 and 129, for both V1 and V2. Their rates and CPs match RESULTS.md digit for digit: 101: 131/2000 = 6.55% [5.51, 7.72]; 113: 6.15% [5.14, 7.29]; 114: 5.95% [4.95, 7.08]; 125: 6.80% [5.74, 7.99]; 129: 6.30% [5.27, 7.46].
- V1 and V2 have identical rejection counts at 1/5/10% in all 39 size cells. max |V1 − V2| is 1.58e-7 in c113 and 1.18e-5 in c115, as stated. The overall maximum, 3.7e-5 in c131, is in `tables.md`.
- **T = 100 (not gated):** 141 8.90% [7.69, 10.23] fail label; 142 8.00% [6.85, 9.28] pass label, not clean; 143 8.95% [7.73, 10.29] fail label. V3 at T = 100 fails all three (9.10, 8.40, 9.25%).
- W/V cells: all have pass labels for V1/V2 and range 3.60%-6.15%. V3 ≥ V1 in every size cell; c114 V3 is 7.15%.
- Power at `rhoMult` 0.2 is at least 0.844 (c214) and 1.000 at T ≥ 1000. At 0.025 it ranges 0.045-0.632.
- First-stage F, runtime (2665.42 s over the logged study cells, 1728.06 s of fit time) and the 2340 smoke values: all match.

**The author's analysis, rerun:** `python -I dc2_analyze.py --mode final` on the fresh checkout rewrote `out/summary.json` and `out/tables.md`, and afterwards `git status` showed no change. **The rerun is byte-identical** to the committed outputs (the figure too).

**G-ID:** 224 `HARNESS` lines (219 study + 5 det), all with `gidViolations=0` and `auxMismatchMax=0`. The `v1HandRelMax` maximum is 3.5e-15. `laV1V2RelMax=0` in all 75 LA-AIDS lines (72 + c141 + det 101/201). Replay differences from `homogV`/`bestV` are 0 everywhere.

**G-DET:** I compared the det rows (r = 1 and R of 101, 136, 143, 201 and 380) with the study rows myself, excluding `sec*`. All are identical.

**GAUSS reproduction:** I reran 15 replications in study mode on the fresh checkout:

- c125 r = 1, 2, 1999, 2000;
- c142 r = 1, 777, 2000;
- c235 r = 1-5;
- c300 r = 1-3.

Every row matched the committed cell in every non-timing column. The HARNESS lines were clean, and the scratch `run_log.txt` was restored afterwards.

**Against the frozen rules:** band overlap with [3%, 7%] (s8.1); CP intervals on the available count; reject iff `p < a`; G-AVAIL 5% (not triggered, since nothing was unavailable); pass and fail per model for both V1 and V2 (s8.3); T = 100 and W/V treated as descriptive (s4.2, s4.5). `summary.json` `verdictInputs` gives `passCandidate: true` for all three models. With this review, s8.3 is met.

## 4. Run order and completeness

- The `CELL-COMPLETE mode=study` lines show exactly 219 cells in the protocol order 101-136, 141-143, 201-380. Each ran once, with no `INTEGRITY`, `INTERRUPTION`, `INTEGRITY-RERUN` or `DECISION` lines, and `out/aborted/` is empty.
- There was one interim look, after cell 101. `study_pass2.txt` stops there, and `out/interim.txt` holds counts, seeds, availability and runtime, with no rate. The rest ran in `study_pass3`.
- R was 2000 (size) and 1000 (power), with no R = 500 trigger. The projection after c101 was 2255 s against a 21,600 s cap.
- G-DET ran once after all cells (02:42:57-02:43:00) on the five s7.2 cells, at r ∈ {1, R}, and passed. No G-DET rerun was needed and none was made.
- Seeds are the frozen block P formula in every row. Blocks X and R are untouched.

## 5. Wording

- **RESULTS.md:** the results are stated as they came out. The verdict table says "pass candidate", and the text says the §2.2 claim may not be used until this review. It allows only the template sentence (with `<x>` = 0) and explicitly forbids "size between 3% and 7%". It states plainly that the 10 pairs are not clean and are "compatible with a size somewhat above 7%", and that T = 100 over-rejects by 8-9% with fail labels. It says the W/V pass labels are "not a claim of size control under weak instruments". I found no overclaim.
- **CHANGELOG:** the branch has no entry, and it cannot have one without breaking G-COMPAT (see B3).
- **PR body:** stale (see B1).

## Findings

### Blocking

None.

### Before merge

- **B1 - The PR title and body describe phase 1 only.** The title still says "phase 1 ... (DO NOT MERGE before the run)". The body says "Not done: the pre-run manifest and any study run", gives the prerequisite counts from before the review (34 prereq checks, 22 analysis tests) and lists "Next: the run". Update the title and body to say:
  - the run happened;
  - each model's status, with the §2.2 claim only in its exact template wording and only once this review is recorded;
  - the 10 pairs that pass without being clean, and the over-rejection at T = 100;
  - the two defects;
  - the manifests.
- **B2 - The README Status line and "Still to do" are stale.** README.md line 16 says "phase 1 ... No study seed ... has been generated ... The pre-run manifest is not written yet". "Still to do" still lists the manifest, the source tests and the run. The "Phase 1 record" section also still says "A full run with no skips is still owed". Change these to a closed-run status that points to RESULTS.md.
- **B3 - The verification commands fail after a merge; merge method and CHANGELOG.** In a trial `--no-ff` merge of `33320c2` into `origin/master` (it merges cleanly), `make_prerun_manifest.py --verify` fails:
  - the freeze manifest on `master` is the additions-only re-issue `7d6ffde6`, not v1 `0017b9c0`;
  - about 150 files outside the directory have changed since the recorded HEAD.

  `dc2_analyze.py`'s "G-COMPAT (git diff, now)" would also report FAIL if rerun on `master`. This is expected, because the gates belong to the run branch, but RESULTS.md and README only warn about a later `INDEPENDENT_REVIEW.md` commit. Before merging:
  - (i) merge with a merge commit, not a squash, so that `f0769df..33320c2` and the cited commits (`3835d8c`, `23375c3`, `fb375c0`, `ee39f6c`, `485ff83`, `16f68a5`) stay reachable from `master`;
  - (ii) add a sentence to RESULTS.md (or README) saying the manifests and G-COMPAT are verified at `33320c2`, or at the review-commit head, not on `master` after the merge;
  - (iii) because CLAUDE.md wants a CHANGELOG entry for every change and the run branch cannot touch `CHANGELOG.md`/`PROJECT_STATUS.md`, put the entry in a follow-up commit on `master` right after the merge, worded like RESULTS.md, and say so in the PR body.
- **B4 - Record this review where s11.1/s12 expect it.** s11.1 lists `INDEPENDENT_REVIEW.md` in the experiment directory. Commit this file (or a copy) there as `INDEPENDENT_REVIEW.md`, and change RESULTS.md's "before the independent review" wording to say the s12 review was done and found no blocking finding. Leave the "pass candidate" table as it is, or relabel it "pass" with a reference to this review. Only after that does the §2.2 sentence become usable, in D-C2.5.

### Nits

- **N1 - The source-test pass on the literal run commit came after the study.** s8.2/s11.3 ask for `run_source_tests.ps1` to pass on the run commit before the run. It passed on `3835d8c` before the run and on `23375c3` after the run. The two trees are identical outside the experiment directory (checked), and the suite does not read that directory, so the evidence is equivalent. RESULTS.md discloses the order correctly. No action needed beyond keeping the disclosure.
- **N2 - How the `+DEN` defect is classified.** RESULTS.md and `summary.json` say "integrity failures logged: 0". A strict reading of s9.2 ("a harness error") could count the `+DEN` failure of the final analysis as one integrity failure. Even so, it would be the only one, since the pathspec defect was a prerequisite failure. That is below the two-failure stop, so nothing changes. Add one sentence to RESULTS.md saying how each defect was classified under s9.2/s9.3 and why no cell rerun was needed: the data are correct and the problem was in parsing, as my GAUSS rerun of c235 confirms.
- **N3 - The diagnosis note does not say which files were opened.** s9.3 asks the diagnosis note to record which files and columns were opened. The `ANALYSIS-DEFECT` line names `pV3`, `statV3` and the cells, but it does not say this was the full list of what was opened. The run was already closed and V3 is not gated, so nothing could have been biased. This is a nit for the record only.
- **N4 - `num()` accepts `+DEN` in every column.** It would also accept the token in `pV1`/`pV2`. That is harmless here (none present) and correct in substance. If the harness is reused, narrowing the substitution to the p-value columns and logging the count found would be stricter.
- **N5 - RESULTS.md overstates the manifest history slightly.** Defect 1 (N3-1) is described as fixed "with ... a new committed pre-run manifest". The N3-1 fix came before the first manifest (`3835d8c`), so "new" applies only to defects 2 and 3. This is wording only.

## Commands run (reproducibility)

```
git worktree add --detach <tmp>/kraken_pr34 33320c2
python -I dev/experiments/dc2_size_power_d2/make_freeze_manifest.py --verify     # MANIFEST OK (42 files)
python -I make_prerun_manifest.py --verify                                       # PRERUN MANIFEST OK (12 files)
git diff --exit-code f0769df {23375c3,33320c2} -- . ':(exclude)dev/experiments/dc2_size_power_d4/'   # empty
python -I <review>/indep.py out                                                   # independent recomputation
python -I dc2_analyze.py --mode final ; git status                                # byte-identical outputs
python -I test_dc2_analyze.py        # 34 OK
python -I test_make_prerun_manifest.py   # OK
powershell -File test_run_dc2.ps1    # ALL 73 CHECKS PASSED
tgauss -b -x dc2_harness.e  (mode 1; c125, c142, c235, c300 subsets)            # 15/15 rows bit-identical
git merge --no-ff 33320c2 on origin/master (scratch) ; make_prerun_manifest.py --verify  # fails, see B3
```

**Verdict: MERGE** (after B1-B4; none of them changes a result).

## Round 2 (PR #34 head `a343c4d`, 2026-12-25)

I checked this on a fresh detached checkout of `a343c4d`, reading only. No GAUSS was run.

**Commits since `33320c2`:** two.
- `0ad330b` changes only four files under `dev/experiments/dc2_size_power_d4/`: it adds `INDEPENDENT_REVIEW.md` and edits `RESULTS.md` and `README.md`.
- `a343c4d` changes only `PRERUN_MANIFEST.json`, and in it only `git_head` (from `16f68a5` to `0ad330b`). The harness hashes are unchanged.

Nothing else changed: no harness, analysis, `out/` or cell file was touched.

**Manifests and G-COMPAT at `a343c4d`:**
- The freeze manifest prints `MANIFEST OK (42 files)` and the pre-run/final manifest prints `PRERUN MANIFEST OK (12 files, freeze digest 0017b9c0...)`.
- The s8.2 command `git diff --exit-code f0769df a343c4d -- . ':(exclude)dev/experiments/dc2_size_power_d4/'` returns an empty diff.
- No change since `f0769df` is anything other than an addition.

**The committed review:** `INDEPENDENT_REVIEW.md` is byte-identical to this file's round-1 text once line endings are normalised (diff after stripping CR is empty).

**The s2.2 wording:** the quoted block in RESULTS.md is identical, character for character, to the protocol's s2.2 template block (907 characters). RESULTS.md fills in `<model>` (one sentence per model), `<x>` = 0 and `<results file>` = `dev/experiments/dc2_size_power_d4/RESULTS.md`, and it repeats both forbidden paraphrases.

| Item | Status |
| --- | --- |
| B1 PR title/body | **Closed.** The title and body now describe the completed run. They give the per-model pass status, the 10 pairs that pass without being clean (rates and CPs as in s3), the over-rejection at T = 100, the two defects, the manifests, where the checks verify, and the merge plan (merge commit, CHANGELOG in a follow-up on `master`). The claim is tied to the exact template and the paraphrase is forbidden. Accurate. |
| B2 README status | **Closed.** The Status line is "closed run". The "full run still owed" remark is resolved, and "Still to do" is replaced by "Run phase: done". Accurate. |
| B3 (ii) where verification holds | **Closed.** "Manifests and commits" says verification happens on the run branch, at `23375c3`, `33320c2` and the head after the review, and not on `master` after the merge. It says why, and sets out the merge-commit and CHANGELOG-follow-up plan. (Items (i) and (iii) are merge-time actions and are recorded in the PR body.) |
| B4 review recorded | **Closed.** The review is committed as `INDEPENDENT_REVIEW.md`. The verdict table reads **pass** with a reference to the review, and the opening text states that the s12 review found no blocking finding. |
| N2 classification | **Closed.** Each defect is classified: defect 1 is not a failure, defect 2 is a failed prerequisite, and defect 3 is an `ANALYSIS-DEFECT` (one integrity failure at most under a strict reading, still below the stop). The text explains why no cell was rerun. Accurate. |
| N3 files opened | **Closed.** The text lists what was opened for each diagnosis, and says that before the fix no rate or p-value summary was tabulated. I cannot check the transcript-based detail independently, but it fits the run log and the commit order. |
| N5 manifest history | **Closed.** Defect 1 now predates the first manifest `3835d8c`; defects 2 and 3 got `23375c3` and `485ff83`. |

N1 and N4 needed no action, and none was taken. No new findings.

**Final verdict: MERGE** (with a merge commit, not a squash; CHANGELOG entry in a follow-up commit on `master`, as the PR body says).
