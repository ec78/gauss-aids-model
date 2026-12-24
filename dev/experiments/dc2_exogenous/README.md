# D-C2.3: exogenous-expenditure mode, implementation record

Stage D-C2.3 of `dev/ROADMAP.md`, implementing
`dev/EXOGENOUS_EXPENDITURE_MODE_DESIGN.md` (section 12 decisions binding).
This directory keeps the stage's private evidence: the R7 repros, the G0
golden generator, and the freeze-manifest re-issue tool. Public
integration (docs pages, `docs/public-api.json`, version 0.7.0, example
15, `pubtable`) is D-C2.5. The size/power study is D-C2.4 and was **not**
run here.

## 1. R7 repros (design section 9, risk R7)

Isolated GAUSS 26.1.4 scripts in `repros/`, output kept next to each:

| Script | Question | Result |
| --- | --- | --- |
| `r7_struct_defaults.e` | Value of a never-assigned `matrix` struct field (a hand-built `quaidsControl` without the new field set) | Empty matrix `{}` (0 x 0): `scalmiss()` = 1, `== 0` is 0. It survives a struct copy. So `exogenous` cannot be read as `== 0`. `_quaidsExogMode()` treats `{}` as IV mode (0), as the design requires. |
| `r7_underscore.e` | May a struct field name start with `_`? | Yes (`_exogInner`). |
| `r7_empty.e` | `a ~ {}` and `seqa(1,1,0)` | `a ~ {}` returns `a`, but `seqa(1,1,0)` aborts with G0094 even inside `trap 1`. So `nu = 0` gets explicit branches and never relies on an empty `seqa()`/concatenation. |
| `r7_unresolved.e` | Does GAUSS accept a proc body that references an undefined proc it never calls? | No. G0025 is a compile-time error. Every helper `quaids.src` calls must therefore live in a file that every existing `#include` chain already loads. So the exogenous helpers are in `quaids.src` itself (`_quaidsUWald`, `_quaidsExogWarn`, `_quaidsAuxIVFit`, `_quaidsExogFinish`, `_quaidsPrintExogBanner`) or in `quaidsutil.src` (`_quaidsExogMode`, `_quaidsStockYogo`, `_quaidsWeakIVStats`, ...). `quaidsendog.src` holds only procedures nothing else depends on. |

## 2. Deviation from the design's "core wrapper"

The design (section 4) sketches a `_quaidsFitCore()` wrapper that
`quaidsFit()` calls. Moving the body of `quaidsFit()` into a new procedure
would delete and re-add every line of the frozen file, which the
additions-only rule (Q1) does not allow. Instead:

- The exogenous branch is a set of `if exog; ... else; <original lines> endif;`
  blocks inside `quaidsFit()`. The original lines are kept verbatim, and the
  `git diff` of `src/quaids.src` has zero deleted lines.
- Refitting helpers (robust bootstrap, replicate weights, workflow,
  `quaidsEndogeneityFit`) must not print the warning or run the auxiliary
  test once per replicate. They mark their inner fits with the private
  control field `_exogInner = 1`, which only the package sets. The helper
  prints the warning once per top-level call (Q2: not suppressible by the
  user).

## 3. G0 golden no-regression check of the IV path

`tests/quaidsg0.src` defines 28 IV-mode fits (LA-AIDS, iterated AIDS,
QUAIDS; homogenous 0/1; weighted; demographic shifters; Blanciforti86 and
synthetic data) and stacks every field of every output, 260 958 values in
all. `make_g0_golden.e` ran **once**, on commit `adce0bd` before any
D-C2.3 edit, and wrote:

| File | sha256 |
| --- | --- |
| `tests/fixtures/g0/g0_iv_golden.fmt` (committed, binary) | `747cabbd1c8db6bc36bd04e682ce11c7462c0247c1a78bd185383a5713eca43b` |
| `g0_golden_dump.txt` (console log, every value at `%.17g`; 5.4 MB, **not committed**) | `7125d57a564520915e86b17b3c00e7b664ee83b7af7353cc94d7bbca8714b8dd` |

`tests/quaids_iv_regression_golden_test.e` recomputes the 28 fits on the
current code and requires **bit-identical** results (max abs difference
0, shapes equal, missing-value pattern equal). It passes. The IV path is
unchanged, as Q3 requires. The independent review regenerated the golden
at `adce0bd` separately and got a byte-identical file.

The same test now also has a **print golden**:
`tests/fixtures/g0/g0_print_golden.txt` holds IV-mode `printQuaids()`
output for 5 fits (`tests/quaidsg0print.src`). It was generated at
`adce0bd` in a separate worktree by `make_print_golden.e`; sha256 of the
generated CRLF file is
`a81f52c4fc9c716d0ea927e7170c848682e0caac684bf68e773bdceb6e7b08c5`. The
test compares the current output with it byte for byte, with line endings
normalized.

## 4. External references

- `tests/fixtures/published/generate_r_exogenous_reference.R` (R 4.5.0,
  micEconAids, systemfit, car, sandwich) writes
  `r_exogenous_reference_output.txt`.
- `tests/fixtures/published/python_exogenous_reference_check.py` (numpy,
  statsmodels) writes `python_exogenous_reference_output.txt`. It also
  rebuilds the IV control-function covariance independently, including the
  generated-regressor term, and recomputes the Wald statistic.
- `tests/fixtures/published/generate_weakiv_synthetic.py` writes the
  deterministic L = 3 file `weakiv_synth_L3.csv` (120 rows, 30 clusters,
  weights).

R and Python agree to 1e-10 on every weak-IV number. GAUSS matches both
to 1e-8 (relative) in `quaids_weakiv_test.e` and `quaids_exogenous_published_test.e`.
Notes from building the references:

- micEconAids' Stone index `"Ls"` uses the shares at `pxBase`, which
  defaults to row 1. `pxBase = 1:32` reproduces the sample-mean-share index
  `quaidsFit()` uses.
- The GAUSS minimum-distance symmetric estimate equals systemfit's
  restricted SUR with `residCovRestricted = FALSE` and no degrees-of-freedom
  correction. In IV mode the minimum-distance weight also includes the
  generated-regressor term, so IV `hom = 1` u coefficients differ from a
  plain SUR. The comparison is therefore made at `hom = 0`.

## 5. Findings to carry forward

The independent review of PR #22 (`INDEPENDENT_REVIEW_DC23.md`, kept
outside this repository) found the following. Each item says how this
stage handled it.

1. **The robust endogeneity Wald was wrong, so it is withheld.** An earlier
   version of this README called it "very conservative". That was a
   misdiagnosis. `quaidsRobustFit()`'s covariance `rOut.v` (and
   `quaidsRobustCovariance()`) is **T times too large**. Its bread is
   `inv(X'WX/T)` and its meat `Sum(s s')/T`, so `v` is the variance of
   `sqrt(T)(b-hat - b)`, not of `b-hat`. A robust Wald built on it is
   therefore about T times too small, with size and power near 0. On the
   strongly endogenous case in `quaids_endogeneity_test.e` (T = 400), the
   classical Wald is 119.5. The shipped HC1 value was 0.14; a correctly
   scaled hand HC1 gives 100.7.

   This was a pre-existing bug in `quaidsRobustFit()`. Release 0.6.1
   (`d9461ee`, separately from this PR) fixes it. This branch is rebased onto
   0.6.1, but the robust endogeneity Wald is still **not reported**:
   re-enabling it on the fixed covariance is a separate, pending follow-up
   for D-C2.4, as approved. Until then:
   - `quaidsWorkflowFit` / `quaidsWorkflowScenarioFit`: `endogRobustStat`
     and `endogRobustPval` are always missing, and `endogRobustReason` says
     why.
   - `quaidsEndogeneityFit`: `robustValid = 0`, `robustStat` and
     `robustPval` are missing, and `robustReason` says why.
   - `printQuaidsEndogeneity` prints the reason.

   The reason text is in one place, `_quaidsEndogRobustWithheld()` in
   `src/quaidsrobust.src`. The workflow no longer runs the extra
   `quaidsRobustFit()` call either (review finding 7). D-C2.4 should not
   study the withheld statistic. The follow-up should re-enable it on
   0.6.1's covariance and validate it against an external reference (for
   example `sandwich::vcovHC` per equation).

   **Rebase interaction (fixed here):** 0.6.1's `_quaidsRobustFittedW` adds
   `u*rho` to the fitted shares and takes `rho` from the last row of `b`.
   An exogenous fit has no u row, even when its first stage filled
   `qOut.u` (instruments given). `quaidsRobustFit` therefore passes `u = 0`
   when `qOut.nu == 0`, and the term is skipped.
   `tests/quaids_exogenous_test.e` checks the exogenous HC1 SE against
   per-equation OLS HC1 by hand, with and without instruments.

   The weak-IV robust F (HC1/CR1) is not
   affected: `_quaidsWeakIVStats` builds its own correctly scaled sandwich,
   and its values match R and statsmodels.
2. **Classical test power.** `quaidsExogeneityTest()` uses `bestV`, which
   includes the generated-regressor correction. This is valid under H0 and
   follows design 3.2. Under H1, however, it costs power: on Blanciforti86
   the Wald is 24.9 with `bestV` and 98.4 with the plain SUR covariance.
   The textbook control-function DWH test (Wooldridge 2010, 6.2.1) uses
   the H0 covariance. D-C2.4 should report both; choosing the plain
   covariance as the default would be an owner design decision.
3. **Fixed-point convergence on noiseless data.** The exogenous recovery
   checks in `quaids_exogenous_test.e` use seeds 7 and 14. They were picked
   from a scan of seeds 1 to 25 as seeds where the iterated AIDS and QUAIDS
   fixed point reaches the true point. On several other seeds it stops at or
   converges to a wrong point, even on near-noiseless data. This is the
   known Experimental-tier behaviour of the iteration, and exogenous mode
   does not change it. Because the seeds were selected, these checks are
   **not** convergence evidence and must not be cited as such. With
   `hom = 0`, iterated fits on near-noiseless data never meet the relative
   stopping rule, so those checks test recovery only, not `converged`.
4. **Stock-Yogo table.** It now covers the full published n = 1 range:
   2SLS size for L = 1..30 and relative bias for L = 3..30. All values are
   double-entry checked; see `STOCK_YOGO.md`. Preflight uses the tabulated
   10% size value and falls back to 10 only for L > 30 (review finding 2).
5. **`_exogInner` makes "not suppressible" hold by convention only.** It is
   an ordinary struct field. Setting it to 1 by hand suppresses both the
   warning and the auxiliary test. Output from such a fit carries
   `endogTestReason = "not computed for an internal refit"`, so the
   suppression is visible. A top-level call cannot cheaply be told apart
   from an inner one. D-C2.5 should document the field as private ("never
   set by hand") together with that reason value.
6. **Coverage added after the review:**
   - a G0 **print** golden: IV-mode `printQuaids` output for 5 fits,
     generated at `adce0bd` by `make_print_golden.e`
     (`tests/fixtures/g0/g0_print_golden.txt`), compared byte for byte with
     line endings normalized;
   - a capture showing exactly one exogenous warning per top-level
     `quaidsFit`, `quaidsWorkflowFit`, `quaidsEndogeneityFit` and
     `quaidsRobustBootstrapFit` call;
   - the singular u-block path;
   - `quaidsWorkflowScenarioFit` and `quaidsSlutzky` on exogenous fits;
   - the full Stock-Yogo lookup, and the L = 4 and L = 31 preflight
     thresholds;
   - a numeric `instrVars` column index in `quaidsFull`.

   Still left for D-C2.5: extending the existing per-feature test files
   (workflow, survey, robust, replicate, schema, print format) and the
   installed-API gates.
7. **`quaidsFull` with a numeric `instrVars`.** Only the scalar 0 now
   means "no instruments". Any other value selects columns exactly as it
   did before D-C2.3, so a numeric selector is never silently dropped in
   exogenous mode.
8. **Drift that predates D-C2.3 (review finding 11).** The G0 checks vouch
   for behaviour from `adce0bd` onward only. The additions-only drift that
   the manifest re-issue also accepts (section 6) needs the owner's
   explicit acknowledgement at merge.

## 6. Freeze manifests (owner decision Q1)

Five of the files this stage edits are hashed by freeze manifests:
`src/quaids.sdf`, `src/quaids.src`, `src/quaidsutil.src`,
`src/quaidsstability.src` and `tests/quaidsfixtures.src`, all with
additions only. `src/quaidsiv.src`, `src/quaidselas.src` and
`src/quaidsslutzky.src`, also frozen, are untouched. Six manifests hash at
least one of these files:

| Manifest | Sidecar | Chains to |
| --- | --- | --- |
| `dev/experiments/convergence-anderson/FREEZE_MANIFEST.json` | `.sha256` | - |
| `dev/experiments/pr202_stability_d1/MANIFEST.json` | none | - |
| `dev/prototypes/aids_direct_lm/symmetry/SYM_FREEZE_MANIFEST.json` | `.sha256` | - (A0 already re-issued it once) |
| `dev/experiments/pr202_stability_d2/FREEZE_MANIFEST.json` | `.sha256` | D1 manifest, SYM manifest |
| `dev/experiments/pr202_stability_d5/PRERUN_MANIFEST.json` | none | D2 manifest and sidecar, field `d2_freeze_manifest_digest` |
| `dev/experiments/pr202_stability_d5/MANIFEST.json` | `.sha256` | D2 manifest and sidecar, PRERUN manifest |

`reissue_frozen_manifests.py` generalizes A0's
`sym_reissue_manifest.py` to these six. It uses the same checks (frozen
base blob hashes to the recorded digest, zero deleted lines, lexical
no-shadowing screen), handles chained entries through each manifest's kept
previous copies, and has the same limits. Its `check` output at the D-C2.3
implementation commit and the re-issue record are in section 7.

**Drift that predates D-C2.3.** Before this stage, some manifests were
already stale for additions-only changes made by earlier stages and never
re-issued:

- anderson: `src/quaids.sdf` (base `4129201`) and `tests/quaidsfixtures.src`
  (base `a36c7a6`);
- D1: `src/quaids.sdf` (base `1f9701e`);
- D2: its SYM manifest entry, stale since A0.

The tool found each of these to be additions only from its frozen base
(zero deleted lines). It re-issues them in the same step and records each
base commit and line count separately, so earlier drift is not presented as
D-C2.3's.

## 7. Re-issue record

History before the rebase: the first re-issue (`d223630`, at `d51b384`)
was reverted (`29d64be`) after the independent review, because the review
fixes edit `src/quaids.sdf` and `src/quaidsutil.src` again. It was
re-issued at `29d64be` (`498d895`), and that is the PR #22 head `ed2f09a`,
kept as branch `backup/dc23-pre-rebase-ed2f09a`.

**Rebase onto 0.6.1 (current record).** Master moved by one commit,
`d9461ee` (v0.6.1, the `quaidsRobustFit()` covariance fix). That commit
changes no frozen file and no manifest. The branch was rebuilt on
`d9461ee`:

- one code commit, `699072c`, with the same D-C2.3 content plus the
  rebase fixes in section 5;
- then, on master's original manifests, run at `699072c` and committed
  as `14f5729`:
  `python -I dev/experiments/dc2_exogenous/reissue_frozen_manifests.py reissue --decision "Q1 ..." --date 2026-12-23`.

**No base moved.** `check` passed for every entry: each base hashes to
its recorded digest, there are zero deleted lines, and the no-shadowing
screen found no collisions. The kept previous issues (`*.pre-dc23.json`,
`SYM_FREEZE_MANIFEST.v2.json`) are byte-identical to the pre-rebase ones.
The new frozen-file hashes equal the `498d895` re-issue's. Only `gitHead`
and the chained manifest/sidecar digests that follow from it differ.

The base commits are:

- `quaids.sdf`: `e9dea8f`
- `quaids.src`: `5ca377b`
- `quaidsutil.src`: `eea25bf` (+298 -0)
- `quaidsstability.src`: `b5b7a36`
- `tests/quaidsfixtures.src`: `ccd4066`

The anderson and D1 manifests use the older bases listed in section 6.

| Manifest | Entries re-issued | Digest before -> after | Previous copy kept as |
| --- | --- | --- | --- |
| anderson | 4 (sdf, quaids.src, quaidsutil.src, fixtures) | `ee4e3596` -> `9c8b281b` | `FREEZE_MANIFEST.pre-dc23.json` |
| D1 | 4 (same) | `0c02d897` -> `1cd0bf37` | `MANIFEST.pre-dc23.json` |
| SYM | 4 (same) | `6e4d9b4c` -> `85860db9` | `SYM_FREEZE_MANIFEST.v2.json` (A0's v1 kept) |
| D2 | 6 (4 + D1 and SYM manifests, chained) | `6ca9796f` -> `b8a04adc` | `FREEZE_MANIFEST.pre-dc23.json` |
| PRERUN | 8 (5 incl. quaidsstability.src + D2 manifest, sidecar, `d2_freeze_manifest_digest`) | `106ea616` -> `abcf7651` | `PRERUN_MANIFEST.pre-dc23.json` |
| D5 | 8 (5 + D2 manifest, sidecar, PRERUN manifest) | `3bcb1d32` -> `3e8da47b` | `MANIFEST.pre-dc23.json` |

Each manifest's `reissues` list records every entry it changed: old and
new digest, frozen base, line counts and kind. A0's
`sym_reissue_manifest.py check` reads only the v1 manifest and refuses a
second re-issue, so it was not reused for this one.

Verification at `14f5729`:

- this tool's `verify`: OK for all six manifests;
- `sym_reissue_manifest.py verify`: OK;
- `pr202_stability_d5/reissue_manifest.py --verify`: MANIFEST OK (3,624);
- `pr202_stability_d2/make_freeze_manifest.py --verify`: MANIFEST OK (33).

`convergence-anderson/make_freeze_manifest.py --verify` reports 7
mismatches in this Windows (CRLF) checkout. That tool hashes raw
working-copy bytes. All 7 entries match after CRLF -> LF, so they are
checkout line-ending artefacts that predate this stage: they include
`src/quaidsslutzky.src`, `quaidsiv.src` and `quaidselas.src`, which
D-C2.3 does not touch. They are not drift.

Any later rebase changes every manifest's `gitHead` reference. If it also
edits a frozen file, rerun `check`. If `check` fails because a base moved,
revert the re-issue commit and run `reissue` again on the rebased code, as
was done here.
