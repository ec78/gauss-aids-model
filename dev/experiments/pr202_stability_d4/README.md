# PR-202 stage D4: public integration record

Stage D4 of `dev/PR202_STABILITY_DIAGNOSTIC_DESIGN.md` (section 9):

- workflow integration (owner decision Q4);
- documentation;
- `docs/public-api.json` and its verifier;
- version 0.6.0, CHANGELOG, CITATION and the installed-API test.

No held-out seed (H1 31-200, H2 6001-6200, revision block 6201-6400) was run,
read or scored. No release was tagged or published: the 0.6.0 release
waits for D5 (held-out confirmation and independent review).

## Owner-approved freeze-manifest re-issue (2026-12-18)

`quaidsWorkflowOut`, the struct the three workflow helpers return, is
defined in `src/quaids.sdf`. That file is in the D2 freeze manifest's
`shipped_unchanged` group, so the Q4 fields could not be added without
changing a frozen hash. The worker asked before editing. The owner chose
option A on 2026-12-18:

1. Append the three fields `stabilityStatus`, `stabilityLabel` and
   `stabilityEstablished` at the **end** of `quaidsWorkflowOut` in
   `src/quaids.sdf`. Nothing else in that file changes: `quaidsControl`,
   `quaidsOut` and every other struct are byte-identical.
2. Re-issue `dev/experiments/pr202_stability_d2/FREEZE_MANIFEST.json` with
   **only** the `src/quaids.sdf` hash changed, and its sidecar
   `FREEZE_MANIFEST.sha256` recomputed.

| field | before | after |
|---|---|---|
| `files["src/quaids.sdf"]` | `5ff826a6...e7dd` | `e4a8e9f3...4079` |
| sidecar digest | `f79dbfbd...fb1a` | `6ca9796f...5be2` |

The re-issue was a byte replacement of that one hash string, not
`make_freeze_manifest.py --write`. So `git_head`, the versions, the
constants, the seed sets and every other file hash are unchanged.
`python -I dev/experiments/pr202_stability_d2/make_freeze_manifest.py --verify`
prints `MANIFEST OK (33 files)`.

The protocol text (`dev/PR202_STABILITY_D2_PROTOCOL.md`) and the design
document are unchanged. This is **not** a revision under protocol section 9,
which covers changes to sections 2-7, so H2 stays 6001-6200.

G5 is unaffected:
- `git diff --exit-code 229e10b -- src/quaids.src src/quaidsutil.src` is
  empty;
- `quaidsControlCreate()` defaults are unchanged;
- `src/quaidsstability.src` is unchanged from D3, so the D3 equivalence
  evidence still applies to the shipped code.

## What D4 changed

| area | change |
|---|---|
| `src/quaids.sdf` | 3 fields appended to `quaidsWorkflowOut` (above) |
| `src/quaidsworkflow.src` | `quaidsWorkflowFit()` runs `quaidsStabilityDiagnostics(qOut)` on its core fit and fills the 3 fields. `quaidsWorkflowScenarioFit()` and `quaidsSurveyWorkflowFit()` inherit them because they call `quaidsWorkflowFit()`. No other line changed: `postValid` and every post-estimation branch are as before. |
| `docs/command-reference/` | new pages `quaidsStabilityDiagnostics.md` and `quaidsStabilityMultiStart.md`; the three workflow pages document the new fields |
| `docs/COMMAND_REFERENCE.md` | new "Solution-Stability Diagnostics" section |
| `docs/USAGE_GUIDE.md` | new section "Checking Solution Stability (Iterated AIDS/QUAIDS)" |
| `docs/FEATURE_SUPPORT_MATRIX.md` | tier row, and "What each stability flag proves" |
| `README.md` | tier row and a stability-check note; version 0.6.0 |
| `docs/public-api.json` | both procedures, both structs, and `public_structs.additional_sources` naming `src/quaidsstability.src` for the two structs; version 0.6.0 |
| `scripts/verify_public_api.ps1` | struct check reads `additional_sources`. Each such source must be in `package.json`'s `src` array, and each struct must be defined in exactly the file it is assigned to. Negative controls (assignment removed; assignment to an unlisted file) both fail as intended. |
| `package.json`, `package-lock.json`, `CITATION.cff` | version 0.6.0. `CITATION.cff` has no `date-released` until the release is tagged. |
| `CHANGELOG.md` | `## 0.6.0 - Unreleased (release held for PR-202 stage D5)` |
| `examples/11`, `examples/12` | print the cheap-tier label and "STABILITY NOT ESTABLISHED" |
| tests | `quaids_workflow_test.e` +9 checks, `quaids_survey_workflow_test.e` +2, `package_public_api_core_only.e` +3 installed-package assertions on the new fields. Every test that `#include`s `quaidsworkflow.src` now includes `quaidsstability.src` first. |

## Interpretations the owner should confirm

1. **`stabilityEstablished` is always 0 from the workflow helpers.** Design
   section 6 says "`stabilityEstablished` is 1 only for `NO-CAUTION`" and,
   in the next sentence, "cheap success alone is labelled 'not established
   by multi-start'". Protocol section 3 says cheap success "is never
   evidence of correctness". The workflow runs only the cheap tier, and
   owner Q4 rules out an opt-in multi-start keyword.
   - Reading "only for" as a necessary condition, the field is always 0
     here.
   - Setting it to 1 on `NO-CAUTION` would tell users stability is
     established when D1 shows the cheap tier detects none of the
     structurally wrong AIDS fits.
   - The field is kept, so that a later opt-in path can set it without
     another struct change.
2. **`stabilityLabel` is the frozen cheap-tier label verbatim** (for example
   `NO-CAUTION`). The explanatory text "stability not established" lives in
   the documentation and in the examples' printed lines, not in the field,
   so that machine-readable labels stay the frozen vocabulary.
3. **LA-AIDS workflow calls run the cheap tier too.** It returns
   `NOT-ITERATED` (code 7) at no cost, rather than leaving the fields
   missing. The instruction says "for iterated models". Echoing 7 for
   LA-AIDS gives one rule for every workflow output and changes nothing
   for iterated models.
4. **Release metadata before release.** Version 0.6.0 is set everywhere
   `verify_public_api.ps1` checks, but no tag or GitHub release exists.
   - `CITATION.cff` drops `date-released` until the tag.
   - The CHANGELOG heading says "Unreleased".
   - The release gate may still be run as verification. Its record file is
     not a release.

## Evidence statements in the docs

Every new doc page states the following:
- held-out validation is pending;
- detection numbers are development-seed (1-30) calibration results, not
  detection rates;
- `startStable = 1` is not proof of correctness, uniqueness or global
  optimality;
- the u-row-only limitation;
- `outsideEvidence = 0` is not envelope membership;
- iterated AIDS and QUAIDS stay Experimental.

The figures quoted are those of protocol section 5:
- structurally wrong flagged 6/6 (AIDS 2/2, QUAIDS 4/4);
- u-row-only flagged 1/3;
- clean correct flagged 0/19.
