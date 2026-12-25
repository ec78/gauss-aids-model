# Independent results review: PR 35 (T2 TVP-AIDS speed study)

- PR: https://github.com/ec78/gauss-aids-model/pull/35, head `fb80e50209d71fe6ef6177b8745c909a85228de8` (branch `ec78/tvp-speed-t2-harness`)
- Protocol: `dev/TVP_SPEED_PROTOCOL.md` FROZEN v0.2 (freeze PR 28 / `3631dd6`, freeze manifest `066fabf5...479aeb`)
- Role: this is the section 8 ship-rule independent review of the results. The reviewer had no authoring role in T1 or T2 (design, protocol, harness, calibration, run or write-up).
- Date: 2026-12-25
- Method: a fresh detached worktree of `fb80e50`, plus read-only inspection of the run worktree `numbfish` (raw per-job logs). No GAUSS job was run. The single-cell reproduction was not needed: all 486 `runs.csv` rows match the raw job logs exactly, and E3 shows each arm is deterministic.

## Summary

The reported outcome is correct and is supported by the raw outputs:

- **n1 = 2: GAIN BELOW THRESHOLD.** All 72 cells pass E1-E4. The geometric mean of r is 1.6434 (at least 1.50), but 4 cells have r < 1.00, so the floor rule fails.
- **n1 = 3: NOT EQUIVALENT.** E2 fails in `N3-n13-t200-s7003-Horacle-q1`.
- **n1 = 4: INCOMPLETE (no claim).**

BFGS does not ship. The fail rule was followed. I found no blocking issue and no before-merge issue. The nits below are about documentation.

## 1. Manifests (fresh checkout of `fb80e50`)

| check | result |
|---|---|
| `make_freeze_manifest.py --verify` | `MANIFEST OK`, sidecar `066fabf5d4b92d579e48bca1e9860ef5108fe297a3b5b25a00b9b4c62b479aeb` |
| `PRERUN_MANIFEST.sha256` | `09b9d53087037c6bc492eeb23065b3063bdd14a31df27827973adaedadc39e87`, 20 files, records approved commit `5f5488f` and freeze digest `066fabf5...` |
| pre-run-listed files changed after `079f843` | none. `git diff 079f843 fb80e50` outside `results/` touches only `RESULTS.md` (new) and `PROJECT_STATUS.md` (outside `tvp_speed_t2/`) |
| `--prerun-verify` | exit 1, `RESULTS.md (covered but not listed)`, and nothing else |
| `results/make_final_manifest.py --verify` | `MANIFEST OK (117 files; digest bc50e68238c0aac44ab0087b477cf287cb6c435c344e8a79b30ee3984135587f)`, also passes in `numbfish` |
| PR files vs `numbfish` working copies | all 119 tracked files under `results/` plus `RESULTS.md` match. 7 differ in raw bytes only by CRLF; after normalising line endings they are identical |
| `runs.csv` vs raw per-job logs (`numbfish/.../results/logs`, 81 job logs) | 486 rows, 0 mismatches. I parsed `T2_RUN_A`/`T2_RUN_B`/`T2_REF_SEC` independently and compared rc, iterations, objective calls, cmlmt/mle/chain seconds, Fct, LL and the reference probe |

**`--prerun-verify` flagging RESULTS.md: expected, not a defect.** Section 9 defines the pre-run coverage as "every git-tracked file under `dev/experiments/tvp_speed_t2/` except `results/`" and the manifest files. Section 8's fail rule (and section 10) put `RESULTS.md` in exactly that directory. Once RESULTS.md is published, the covered list therefore necessarily gains one file. `--prerun-verify` is a P0 (pre-stage) check, and no stage can run again: the study is halted for good on a gate stop, which no route resumes. Every file the pre-run manifest lists still hashes correctly. The final manifest covers `RESULTS.md`, so the post-run state is pinned. This is a wrinkle in the protocol's design, not a deviation by the run (see nit N1).

`make_final_manifest.py` is a reasonable addition. It lives under `results/`, so it does not perturb either earlier manifest, and it follows the same hash rule. It records `study_run_commit = 079f843` and both earlier digests (see nit N5).

## 2. Calibration

- **Seeds.** `calibration_runs.csv` contains seeds 7901-7910 only (60 rows = 10 jobs x 6 fits). The `seed_study` and `seed_used` sets are both exactly {7901..7910}. No study seed was used.
- **Harness commit.** Calibration ran from `6481fb8` (`REFERENCE_BASELINE.json` `harness_head`; `calibration_run/run_state.json` `run_head`). `git diff 5f5488f 6481fb8` adds only `reviews/INDEPENDENT_HARNESS_REVIEW_T2.md`, which contains `Approved commit: 5f5488f436c82271b5a30a0980749c9fb3306988`. That is the harness exactly as approved, as section 9 step 4 requires.
- **Baseline.** The median of the 10 reference-probe times is 0.0710 s, which I recomputed. The 1.5x threshold is 0.1065 s.
- **`Get-CalRecordDir` defect (confirmed).** Line 141 assigns `$resultsDir`. Because PowerShell variables are case-insensitive, that overwrites the `-ResultsDir` parameter, so `if ($ResultsDir)` at line 893 is always true after line 141. In calibration the record went to `results/calibration_run/calibration_record/`.
  - **Effect on the stale-baseline guard.** `Assert-NoStaleBaseline` (line 899) checked that same wrong directory. It was ineffective during this calibration, but harmlessly so: `calibration/` did not exist at `6481fb8`, because it was first added in `6a9efd3`. So there was no stale baseline to miss.
  - **Study mode.** Unaffected. The baseline is read from the hard-coded `$here\calibration\REFERENCE_BASELINE.json` (line 124), and `Get-CalRecordDir` is called only on calibration paths.
  - **The copy.** I confirmed with `cmp` that the five files in `calibration/` are byte-identical to `results/calibration_run/calibration_record/`. Section 9 step 5 allows changes under `calibration/` after the approved commit without re-review. The harness was not touched, and `6a9efd3` changes nothing else.
  - **Handling.** Recording the fix as a follow-up that needs its own review is the right call.
- **The study used the calibration baseline.** All 78 `outlier_check` rows in `load.csv` have `baseline_s = 0.071000000000931318` and note `baseline: calibration`. None uses the first-three-jobs fallback. The 81st job (the stop cell) halted at the gate before its outlier check; its probe of 0.080 s would not have been an outlier anyway.

## 3. The gate stop (E2, `N3-n13-t200-s7003-Horacle-q1`)

- **Raw log.** In `logs/N3-n13-t200-s7003-Horacle-q1.a1.log`:
  - SHIP: rc 0, 22 iterations, 1901 objective calls, LL 2153.6752276455409 in all 3 repetitions.
  - BFGS: rc 0, 32 iterations, 994 objective calls, LL 2153.6581917147546 in all 3 repetitions.
  - The fits ran in the order SHIP, BFGS, BFGS, SHIP, SHIP, BFGS, as section 5 requires.
- **E2.** |LL_BFGS - LL_SHIP| = 0.0170359 > tol = 1e-6 x 200 = 2e-4, so E2 fails, which is correct per sections 6 and 7. `gates.csv` has `dll = -0.017035930786278186`, `E2 = False`, `E3 = True` and `E4 = True` (both LLs are above LL(true Q) 2150.0039).
- **E1.** The driver's immediate check logs E1 True with "categories not computed". `analyze_t2.py` recomputes CONV-GLOBAL / CONV-LOCAL, so E1 = False (`cells.csv`). RESULTS.md reports both accurately, and the outcome does not depend on it.
- **No rerun and no setting change.** `run_state.json` has `stop_kind = gate`, `run_index = 1`, `integrity_failures = 0`, `integrity_reruns = []` and `job_in_progress = null`. Every stage ran at run index 1, and all 81 job logs are first attempts except the 2 N2 load-outlier redos (`.a2`). After the halt at 18:28:37 no further job appears in `run_log.txt`. `src/`, the harness and the pre-run-listed files are unchanged after `079f843`.
- **Order of the decision.**
  - `STOP.txt` shows the halt at 18:28:37.
  - `0b5a7b8` (18:33:15) adds only `results/OWNER_DECISION_GATE_STOP.md`: publish as is, no rerun, no setting changed.
  - `9c9c876` (18:35:21) adds `analysis.md`, `cells.csv` and `RESULTS.md`.

  So the decision record precedes the analysis in history. Git cannot prove when the timing columns were *read*; that rests on the record's attestation, which is what section 7 asks for. The interim look (`interim_look.txt` and `run_log.txt`) contains only integrity, budget and projection figures, with no ratio. The driver's `run_log.txt` lines carry rc and E2/E3 booleans only, with no timings.

## 4. The analysis

- **Rerun.** I ran `analyze_t2.py --results <copy of the committed results/>` after deleting `cells.csv` and `analysis.md`. Exit code 0, with output `n1=2: GAIN BELOW THRESHOLD`, `n1=3: NOT EQUIVALENT`, `n1=4: INCOMPLETE (no claim)`. The regenerated `cells.csv` and `analysis.md` are identical to the committed files. It found no disagreement with the driver's gates (no exit 5).
- **Independent recomputation** from `runs.csv`, taking the latest attempt per cell:
  - N2: 72 cells, geometric mean r 1.643388, min 0.731946.
  - Cells below 1.00, with evaluation ratios: t500-s7002-Horacle-q1 0.7319 (0.7240), t200-s7002-Horacle-q0.1 0.8290 (0.8161), t200-s7004-Hstatic-q1 0.9065 (1.0974), t200-s7006-Horacle-q0.1 0.9623 (0.9582).
  - N3 (7 cells, reported only): 2.3434.

  All of these match RESULTS.md and `analysis.md`.
- **Outcome categories (section 8).**
  - **n1 = 2.** Every gate passes and there is no anchor stage. The geometric mean of 1.6434 is at least 1.50, but some DGP cell has r < 1.00, which is GAIN BELOW THRESHOLD by the floor rule (F15: the floor stands). The threshold was not reinterpreted; RESULTS.md's evaluation-ratio remark is the reporting F15 provides for.
  - **n1 = 3.** A gate of that n1 failed, so it is NOT EQUIVALENT. The protocol's "the study has then stopped" holds.
  - **n1 = 4.** INCOMPLETE is the right label, not EXCLUDED. EXCLUDED applies "under the N4 inclusion rule (section 3)", and that rule (the single automatic memory, budget and per-job check after ANCHOR3) was never evaluated, so EXCLUDED has no basis. INCOMPLETE's listed triggers (budget stop, timeout, reserves, or an environmental stop under (a)/(b)) do not literally include a gate stop (nit N2). INCOMPLETE ("no claim") is still the only category that describes unrun, ungated cells. The reviewed and approved harness pre-specified this reading (README harness choice 6, in the pre-run manifest), so it was not chosen after the results were seen. The label does not affect the ship decision: NOT EQUIVALENT at n1 = 3 alone blocks shipping.
- **Load outliers and redos (section 5 item 4).** Two cells were outliers:
  - `t200-s7001-Horacle-q0.1`: probe 0.157 s, against the 0.1065 s threshold.
  - `t200-s7006-Hstatic-q0.1`: probe 0.120 s.

  Both were redone once as whole new jobs (`.a2` logs, `kind = redo` in `load.csv`). Both redos had identical endpoints and probes of 0.076 s and 0.080 s (not outliers), so neither cell is flagged. The redo timing enters r and the first attempt is reported only. Load waits are 0 and environmental stops are 0. Pre-job CPU stayed at or below 16.8% and free memory at or above 3.7 GB in `load.csv`.
- **Pauses for unrelated load.**
  - Load gate: the build overlapped `t200-s7001-Horacle-q10`, `t200-s7001-Horacle-q0.1` (both attempts) and `t200-s7002-Horacle-q1`. Their pre-job CPU readings were 13%, 14.8%/15.2% and 7.4%, all under 50%, so no load condition existed under section 5 item 2.
  - Outlier check: the jobs' probes were 0.077, 0.157 (redone) / 0.076, and 0.075 s, so the only outlier was handled by the outlier rule.
  - The protocol gives no discretionary exclusion of a job whose load gate and outlier check passed. Keeping these timings, which is what the run did, is therefore what the protocol requires. Dropping them would have been a deviation.
  - The outcome does not depend on them. Their r values (3.11, 1.89, 1.57) are all above 1. The floor failure comes from four cells that ran later on a quiet machine (probes 0.070-0.074 s). Removing the four possibly overlapped cells (including `t500-s7001-Horacle-q10`) leaves a geometric mean of 1.6187 over 68 cells and the same four floor failures, so the category does not change.
  - The one-core python process during `t500-s7001-Horacle-q10` is likewise covered: its probe was 0.083 s, not an outlier.
- **Resumption (section 7).**
  - The operator stopped the driver three times: during the first P0 before any job, at 08:44:09 and at 14:07:22. Each stop came between jobs (`job_in_progress = null`, and no started-but-unfinished job appears in `run_log.txt` or `load.csv`).
  - Each resume reran P0 (PASS, HEAD `079f843`) and continued at the next unstarted job; no job was rerun.
  - None of these was an environmental stop as section 7 defines one (no 10-minute persistent load condition). So the mandatory-resumption and (a)/(b) rules were not triggered, and the study was in fact resumed and completed to its gate stop.
  - The protocol neither provides for nor forbids an operator stop between jobs. Applied this way, it is conservative and data-blind (decided from process and CPU observation, not from study data), and RESULTS.md discloses it fully.
  - Budget: 52.1 min is counted from the first aborted launch's P0 (08:40:49), which is conservative. Pause time is not counted. The protocol excludes only waits and environmental-stop time explicitly (nit N3), but at 52.1 of 300 min this is immaterial.

## 5. Wording

- **Fail rule followed.**
  - `src/`, `tests/`, `examples/`, `scripts/`, `docs/` and `README.md` are unchanged in the whole PR. The only files outside `dev/experiments/tvp_speed_t2/` are `CHANGELOG.md`, touched by harness commits only, and `PROJECT_STATUS.md`.
  - No public doc gains a speed claim, so the "no speed claim" position for `quaidsTVPFit()` stands.
  - RESULTS.md states plainly that 1.50 / 1.00 is not reinterpreted, and the n1 = 3 geometric mean of 2.34 is labelled "reported only".
- **RESULTS.md** is accurate on every number I checked. That covers outcomes, geometric means (1.6434, 1.6306 over 70 non-outlier cells, evaluation 1.6489, whole-chain 1.6389), the four below-1 cells, the gate-stop table, the redo table, the run record and timestamps, and the defect description and SHA table.
- **PROJECT_STATUS.md.** The new paragraph is accurate (E2 stop, 0.017 vs 2e-4, the three outcomes, no ship, `src/` unchanged, the line 893 follow-up). The heading it sits under is stale (nit N4).
- **PR title and body.** Accurate. The table, the calibration figures, the manifest digests and counts, the redos, the overlap account, the defect and the `--prerun-verify` statement all match what I verified. "CHANGELOG.md was not touched in the results commits" is true (see nit N6).

## Findings

### Blocking
None.

### Before merge
None.

### Nits
- **N1 (protocol and docs).** By construction, `--prerun-verify` cannot pass after publication, because section 9's coverage includes the section 8 location of `RESULTS.md`. RESULTS.md's "Run record" or "Files" section should state this in one sentence. The statement is currently only in the PR body, and a later reader running `--prerun-verify` will see exit 1. A future protocol should exclude `RESULTS.md` from pre-run coverage.
- **N2 (protocol gap).** Section 8's INCOMPLETE condition does not list "a gate stop in an earlier n1 left this n1 unrun". The README choice 6 reading is the sensible one, and it was pre-approved. A future protocol version should add it explicitly. No action is needed in this PR beyond the existing README and RESULTS.md wording.
- **N3 (wording).** RESULTS.md says total CPU "stayed at about 6-29%". `load.csv` pre-job readings during the overlap are 7.4-15.2% (maximum over the run 16.8%). The 29% figure must come from the external watcher, which is not in the repo. Either say so ("observed by the external watcher") or quote the `load.csv` range.
- **N4 (PROJECT_STATUS.md, pre-existing).** The T2 paragraph sits under the heading "TVP speed stage T1 (design), 2026-12-23, PR open, not merged.", and its earlier sentences still say "draft PR". T1 merged as PR 28. Worth refreshing the heading when touching this entry.
- **N5 (`make_final_manifest.py`).**
  - `--verify` does not check that the recorded `freeze_manifest_digest` and `prerun_manifest_digest` still equal the current sidecars. Also, `--write` hashes the raw JSON bytes while `--verify` uses the CRLF-normalised hash. These are equal because the JSON has no CR, but it is inconsistent.
  - Both are cosmetic, since the files are committed and the digests are recorded in RESULTS.md and the PR.
- **N6 (CHANGELOG).** CLAUDE.md says every change gets a CHANGELOG entry. The results (and `make_final_manifest.py`) have none. This repo's precedent is a separate follow-up commit (master `238bae5` for D-C2.4), so this can follow merge; adding a one-paragraph Development entry here would also be fine.
- **N7 (record keeping).** The first, aborted launch's P0 logs and the earlier resumes' P0 logs were overwritten: `logs/` holds one `P0_N2_*` set and one `P0_N3_*` set. `run_log.txt` records every P0 start and PASS, so nothing is lost for the gate. Per-start P0 log names would make future audits easier.

## Ship-rule statement (section 8)

No n1 is MATERIAL GAIN: n1 = 2 is GAIN BELOW THRESHOLD, n1 = 3 is NOT EQUIVALENT and n1 = 4 is INCOMPLETE. Under section 8, BFGS does not ship whatever this review found. This review finds no unresolved blocking issue in the results or in how they are published. Publishing as is under the fail rule is correct.

**Verdict: MERGE**
