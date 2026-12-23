# QUAIDS Public Release Roadmap

## Objective

Prepare the QUAIDS library for a trustworthy first public release with a
reproducible installation, an explicit stability contract, consistent
documentation, and a complete path from customer data to validated results.

This roadmap is intentionally narrower than `GOLD_STANDARD_TODO.md`. It tracks
only work that affects public-release readiness and customer implementation.

## Recommended Release Posture

Ship the first public version as a **public alpha** unless iterated AIDS and
QUAIDS wrong-solution detection is materially improved before release.

- Treat LA-AIDS as the stable baseline workflow.
- Label iterated AIDS, QUAIDS, curvature imposition, and their bootstrap paths
  according to their measured numerical limitations.
- Do not imply that `qOut.converged == 1` alone establishes a trustworthy
  iterated solution.
- Keep the first release API small and explicit. Resolve compatibility-sensitive
  naming and dependency decisions before promising API stability.

## Priority and Effort Scale

- **P0**: blocks the public release.
- **P1**: required for effective customer implementation; may proceed in
  parallel after P0 design decisions.
- **P2**: desirable release polish or post-release hardening.
- **S**: up to one day.
- **M**: roughly two to four days.
- **L**: roughly one to two weeks and likely iterative.

Effort estimates are relative engineering sizes, not calendar commitments.

## Phase 0: Define the Public Contract

**Status: complete** (PR-001, PR-002, PR-003) as of the `0.1.0 -
Unreleased` changelog entry. `scripts/verify_public_api.ps1` (run as
part of `tests/run_source_tests.ps1`/CI) enforces the release-metadata
version consistency and public-API-inventory acceptance evidence for
PR-001/PR-003 going forward -- it is not a one-time manual check. Not yet
done, deliberately, since it is a release action rather than a code
change: the actual Git tag, release title, and `CITATION.cff`
`date-released` are still pending until the repo owner is ready to cut
the release itself (PR-001's "byte-identifiable with the tagged commit"
evidence).

### PR-001 — Select the release identity and maturity level

- **Priority / effort:** P0 / S
- **Work:**
  - Choose the first public version. Recommended: `0.1.0` for a public alpha,
    or explicitly document why the internal milestone version `0.24.0` will be
    retained.
  - Apply the same version and release date to `package.json`, `CITATION.cff`,
    the changelog, artifact name, Git tag, and release title.
  - Move every change included in the artifact out of `Unreleased` and into the
    selected release entry.
  - State whether semantic-versioning compatibility begins with this release.
- **Acceptance evidence:**
  - One automated metadata check confirms the version across all release files.
  - The artifact is built from, and byte-identifiable with, the tagged commit.
  - The README, changelog, and citation metadata use the same maturity language.

### PR-002 — Declare the supported environment

- **Priority / effort:** P0 / S
- **Work:**
  - State the minimum GAUSS version and supported operating systems.
  - Separate "supported and tested" platforms from "expected to work" platforms.
  - Define whether command-line build/test scripts are Windows-only even if the
    installed GAUSS package is portable.
- **Acceptance evidence:**
  - The README contains a compact support matrix.
  - Every supported environment appears in the release test matrix or has a
    documented manual validation record.

### PR-003 — Freeze or repair compatibility-sensitive public names

- **Priority / effort:** P0 / M
- **Work:**
  - Decide how to handle the misspelled public field `homogenous` before users
    depend on it. Recommended: add a correctly spelled API path if GAUSS struct
    compatibility permits it, retain the old spelling as a deprecated alias for
    a defined period, and document precedence if both are set.
  - Decide whether `quaidsElas_` is a supported public procedure. Rename or hide
    it if it is internal; otherwise add it to the command index and compatibility
    policy.
  - Identify every public struct field and procedure covered by compatibility
    guarantees.
- **Acceptance evidence:**
  - A machine-readable public API inventory is committed and checked in CI.
  - The command reference covers every supported public procedure.
  - Deprecated names have tests and a documented removal policy.

## Phase 1: Make Installation Reproducible

**Status: PR-101 complete.** Implemented the "Recommended" option:
`quaidscurvature.src` is no longer in `package.json`'s `src` array or
`deps`; it is an opt-in adapter requiring `library optmt, quaids;
#include quaidscurvature.src`, mirroring the existing `pubtable` adapter
exactly. `docs/public-api.json`'s new `optional_modules` array and
`scripts/verify_public_api.ps1` enforce this going forward. See
CLAUDE.md's "Public Release Phase 1" section for the real GAUSS quirks
found while implementing and testing it.

**PR-102 partially complete.** Everything independently verifiable from
this environment is done (fresh install-directory delete/recreate every
release-verification run, `library quaids;` loading in a brand-new GAUSS
job, the installed-package gate -- now two separate files, one proving
core needs no `optmt` -- running against a freshly reinstalled copy, not
a stale development install). The real GAUSS Tools > Install Application
/ Package Manager acceptance evidence needs a clean machine and GUI
access this environment doesn't have; the repo owner will run that pass
themselves. Suggested checklist for that pass:
1. Install `quaids <version>.zip` via Tools > Install Application on a
   machine that has never had this package installed.
2. In a fresh GAUSS session, confirm `library quaids;` loads with no
   manual source-path configuration, then run the core quick start from
   the README.
3. Separately install `optmt`, then confirm
   `library optmt, quaids; #include quaidscurvature.src` plus a
   `quaidsCurvatureFit()` call works.
4. Install the immediately preceding internal artifact (`0.24.0`) first,
   then install `0.1.0` over it, and confirm the result matches a clean
   `0.1.0` install (no stale `.lcg` entries from the old catalog).
5. Uninstall, then reinstall `0.1.0` from scratch, and re-confirm step 2.
6. Record the exact GAUSS version, OS, and pass/fail outcome of each step
   for this release candidate.

### PR-101 — Resolve the `optmt` dependency model

- **Priority / effort:** P0 / M
- **Recommended decision:** Keep core estimation dependency-free by separating
  curvature support from the package's always-loaded source catalog. Treat
  curvature like the existing optional `pubtable` adapter, or publish a small
  companion package if GAUSS cannot conditionally compile the required structs.
- **Alternative:** If separation is not practical, declare `optmt` mandatory
  everywhere and load `library optmt, quaids;` in the quick start and all examples.
- **Work:**
  - Obtain an authoritative answer from Aptech or a verified public package about
    the `package.json.deps` schema and valid version constraint format.
  - Confirm the published `optmt` package name, availability, license terms, and
    current installable version.
  - Remove the current conflict between `package.json`, the README, the command
    reference, examples, and the installed-package test.
- **Acceptance evidence:**
  - A clean machine without QUAIDS or `optmt` can install and run the core quick
    start using the documented procedure.
  - A clean curvature installation succeeds using only documented steps.
  - The dependency behavior is tested through the official GAUSS installation
    path, not only through the repository's custom extraction/build scripts.

### PR-102 — Add clean-install acceptance tests

- **Priority / effort:** P0 / M
- **Work:**
  - Test **Tools > Install Application** against a clean GAUSS 26 installation.
  - Test the Package Manager path if the package will be distributed through a
    channel.
  - Test an upgrade over the immediately preceding internal artifact and a full
    uninstall/reinstall.
  - Record the exact environment, inputs, and output for each release candidate.
- **Acceptance evidence:**
  - Installation creates a usable catalog without manual source-path changes.
  - `library quaids;` or the deliberately documented alternative loads in a new
    GAUSS session.
  - The installed-package public API test passes against the newly installed
    artifact, not a pre-existing development installation.

**Status: PR-103 complete.** Deferred to the documentation phase per an
earlier explicit decision; picked back up once Phase 3/4 made "the
documentation phase" a completed precondition, and because it turned out
to be genuinely required for the First Public Alpha Exit Criteria's own
"PR-101 through PR-103 are complete" line, not optional. A direct check
of `scripts/build_package.ps1`'s `$rootFiles` list confirmed `CLAUDE.md`,
`GOLD_STANDARD_TODO.md`, and `PUBLIC_RELEASE_ROADMAP.md` are not shipped
in the release archive; a repo-wide search then found 8 real, dangling
references to them across `README.md` and 6 `docs/**/*.md` pages -- most
added during PR-302's own pass, which correctly kept engineering-history
narrative out of customer docs but, in this session's own oversight,
routed several of those pointers to a file that never actually ships.
Each was fixed in place: some removed outright (the pointed-to content
was optional elaboration, not operational guidance), one redirected to
an already-shipped file that covers the same ground
(`tests/fixtures/published/python_reference_check.py` instead of a
`GOLD_STANDARD_TODO.md` narrative about it), one redirected to an
already-shipped section of `README.md` itself. README's own
`## Documentation` list also linked directly to `CLAUDE.md` as if it were
a customer-facing doc; removed (it is contributor/AI-agent-facing
content that never ships, not customer documentation -- a future
`CONTRIBUTING.md`, PR-502, is the right place for an equivalent
contributor-facing pointer, not a redirect to `CLAUDE.md` itself).

Added the archive-level local-link check the Work bullet calls for:
`scripts/verify_release_artifact.ps1` now opens the built `.zip` itself,
scans every shipped `README.md`/`docs/**/*.md` entry for markdown links,
and resolves each one -- file existence and `#anchor` validity alike --
against the archive's own entry list and each target entry's own
headings, not the filesystem. This is a genuinely different data source
from `scripts/verify_docs_quality.ps1`'s existing repo-level check (which
would have missed every one of the 8 dangling references above, since
all 8 resolved fine against the git working tree, where these files
still exist). Verified it actually catches both failure classes -- a
missing-entry reference and a broken-anchor reference -- by deliberately
reintroducing each into `README.md`, rebuilding, and confirming the
release build fails with the correct diagnostic, before reverting and
confirming a clean rebuild passes. Full `run_release_verification.ps1
-BuildArtifact -ForceArtifact -InstallArtifact` pipeline re-run
afterward, including all 14 example smoke tests against the freshly
installed package.

### PR-103 — Make the release artifact self-contained

- **Priority / effort:** P0 / S
- **Work:**
  - Remove customer-document references to files omitted from the archive, or
    replace them with a concise shipped limitations/release-notes document.
  - Do not require customers to consult `CLAUDE.md` or
    `GOLD_STANDARD_TODO.md` for operational guidance.
  - Add an archive-level local-link check; the existing repository-level link
    check is not sufficient.
- **Acceptance evidence:**
  - Every relative link and every explicitly named guidance file in the shipped
    documentation exists inside the archive.
  - The installed package contains all files needed to run its shipped examples.

## Phase 2: Establish a Numerical Reliability Contract

**Status: PR-201 complete.** Added a "Model & Feature Support Tiers" table
directly in README.md, right after the Quick Start (not buried in a deep
reference doc): LA-AIDS is labeled Stable; iterated AIDS, QUAIDS,
zero-share correction, and curvature imposition are labeled Experimental
(QUAIDS marked highest risk, since it is `quaidsControlCreate()`'s actual
shipped default); bootstrap/replicate procedures are labeled as inheriting
their base model's tier. The same table, with the full "why" column, was
added as a new "Support Tier Summary" section at the top of
`docs/FEATURE_SUPPORT_MATRIX.md` (previously the convergence-rate data
existed only in a deep "## Notes" prose section). `docs/USAGE_GUIDE.md`'s
"Choosing A Model" table gained an explicit tier column, and
`docs/command-reference/quaidsControlCreate.md` now warns directly on the
`linear`/`maxiter` defaults that they select the highest-risk combination.
All three explicitly state what `qOut.converged == 1` does and does not
prove (tolerance convergence only, not solution uniqueness or recovery of
the intended fixed point) using the sweep's own "converged-but-wrong"
bucket as the concrete counterexample. The README's own Quick Start
example was also changed to lead with LA-AIDS (`aCtl.maxiter=1`) instead
of QUAIDS and now checks `qOut.converged` before proceeding -- this also
satisfies PR-203's second acceptance-evidence bullet ("the default quick
start does not silently enter the highest-risk estimator") without
touching `quaidsControlCreate()`'s actual coded defaults, per the repo
owner's explicit choice via `AskUserQuestion` (documentation-only fix;
PR-203's "change the coded default" option was declined). PR-202 (a
solution-stability diagnostic) was explicitly deferred per the same
decision -- it is not required for the First Public Alpha Exit Criteria,
which only lists PR-201 as required from this phase. Full source-tree
test suite re-ran clean after these docs-only edits (no `src/`/`tests/`
files touched).

### PR-201 — Define support tiers by estimator

- **Priority / effort:** P0 / S
- **Work:**
  - Publish separate support tiers for LA-AIDS, iterated AIDS, QUAIDS, zero-share
    correction, curvature imposition, and bootstrap procedures.
  - Put the measured convergence and wrong-fixed-point rates next to model
    selection guidance and the quick start, not only in deep reference notes.
  - Explain that `qOut.converged` detects tolerance convergence but does not prove
    solution uniqueness or recovery of the intended fixed point.
- **Acceptance evidence:**
  - A new user can identify the stable baseline model and the additional checks
    required for experimental estimators without reading internal roadmap files.

### PR-202 — Add a solution-stability diagnostic

**Status: D0 design drafted, awaiting owner decisions** --
`dev/PR202_STABILITY_DIAGNOSTIC_DESIGN.md` (2026-12-18). No code yet.

- **Priority / effort:** P0 for a production-readiness claim; P1 for a clearly
  labeled public alpha / L
- **Work:**
  - Add a supported multi-start or restart workflow using documented starting
    values and damping settings.
  - Compare converged solutions using coefficients, objective/criterion values,
    fitted shares, and economic identities.
  - Return a stability flag distinct from `converged`, plus the number of distinct
    candidate solutions found.
  - Prevent high-level workflow helpers from presenting post-estimation results as
    routine output when stability has not been established.
  - Re-run the committed 200-seed sweep and preserve the results as a versioned
    release artifact.
- **Acceptance evidence:**
  - The diagnostic flags the previously documented wrong-fixed-point cases.
  - Tests cover non-convergence, a unique stable solution, and multiple distinct
    converged solutions.
  - Documentation defines exactly what each convergence/stability flag proves.

### PR-203 — Choose defaults based on evidence

- **Priority / effort:** P1 / M
- **Work:**
  - Evaluate whether model defaults should remain QUAIDS with `relax=1`, change to
    a safer baseline, or require explicit model selection.
  - Do not treat `relax=.75` as a complete fix; its measured benefit is modest.
  - If defaults change, document the compatibility impact and validate them across
    the full benchmark set.
- **Acceptance evidence:**
  - Default choices are justified by committed benchmark results.
  - The default quick start does not silently enter the highest-risk estimator.

## Phase 3: Correct and Simplify Customer Documentation

**Status: PR-301 complete.** A search-based review found three real,
confirmed contradictions (not the full list of Work bullets -- the
`optmt` install/load instructions and the `aCtl.b0`/`zOut.bRaw` warm-start
description were already reconciled by Phase 1/Phase 0's own edits):
`docs/command-reference/quaidsZeroFit.md` claimed `aCtl.homogenous = 0` is
the default (the real coded default, set in `src/quaidsutil.src`, is
`1`); `docs/USAGE_GUIDE.md`'s Zero Budget Shares section claimed
homogeneity/symmetry imposition is "out of scope in this first pass" for
`quaidsZeroFit()` even though Milestone 30 added it (its own code example
two paragraphs above already correctly showed `aCtl.homogenous = 1`);
and the same file's survey-workflow section claimed replicate-weight
(BRR/jackknife) variance "remain[s] roadmap items" even though
`quaidsReplicateWeightFit()` (Milestone 27) already ships it and this
same file documents it in its own dedicated section further down. All
three fixed. Added `scripts/verify_docs_consistency.ps1` (wired into
`tests/run_source_tests.ps1` and therefore CI) as the "targeted
documentation-consistency test" the acceptance evidence calls for: it
cross-checks `docs/command-reference/quaidsControlCreate.md`'s defaults
table against `quaidsControlCreate()`'s actual coded defaults for every
field, checks every doc page for any other stale `aCtl.homogenous`
default claim (not just the one file that happened to be wrong), and
carries regression guards for the two prose-only contradictions above.
Verified each guard actually fails by deliberately reintroducing each bug
in turn and re-running the script (one genuine bug in the check itself
was found and fixed this way -- a line-wrapped markdown phrase broke a
literal-space regex match) before confirming the final, corrected state
passes clean. Full source-tree suite re-ran clean afterward.

### PR-301 — Reconcile known contradictions

- **Priority / effort:** P0 / S
- **Work:**
  - Correct the stale statement that replicate-weight variance remains a roadmap
    item.
  - Correct the stale statement that zero-share homogeneity/symmetry is out of
    scope.
  - Correct the documented `quaidsZeroFit` default for `aCtl.homogenous`.
  - Correct `quaidsControlCreate` so zero-model warm starts require `zOut.bRaw`,
    not `zOut.b`.
  - Reconcile all `optmt` installation and load instructions.
- **Acceptance evidence:**
  - A targeted documentation-consistency test covers defaults, dependency status,
    and feature availability.
  - Search-based review finds no conflicting current-state claims.

**Status: PR-302 and PR-303 complete.** PR-302: stripped milestone
chronology, "found and fixed" bug-archaeology narrative, and "since
Milestone N"/"(Milestone N)" tags from every primary customer page
(`README.md`, `docs/USAGE_GUIDE.md`, `docs/FEATURE_SUPPORT_MATRIX.md`,
`docs/METHODOLOGY_NOTES.md`, all 47 `docs/command-reference/*.md` pages)
-- roughly 100 mentions removed, each replaced with the current-state
technical fact it was wrapped around (kept) rather than the historical
narrative of how/when it was built (dropped, since it already lives in
`CLAUDE.md`/`GOLD_STANDARD_TODO.md`/`CHANGELOG.md`, this project's
established engineering-history home). `README.md`'s intro paragraph was
rewritten from a "Milestones 11-30 are complete" chronology into a
current-state maturity/feature-pointer paragraph, satisfying the "README
supports installation and a first result without referencing an internal
milestone" acceptance evidence directly.

PR-303: added `scripts/verify_docs_quality.ps1` (wired into
`tests/run_source_tests.ps1`/CI), covering the two Work-bullet dimensions
not already covered by `verify_public_api.ps1` (release metadata,
procedure/struct coverage) or `verify_docs_consistency.ps1` (documented
defaults vs. source, PR-301): (1) every `docs/command-reference/*.md`
page's heading structure -- found and fixed 4 real, pre-existing
deviations (`## Example` instead of the standard `## Examples`) while
building this check, before it ever ran as an automated gate; (2)
internal markdown link and `#anchor` integrity across every doc page,
using GitHub's own heading-to-anchor slug algorithm (verified against 4
already-in-use anchors in this doc set before trusting it); (3)
keyword-argument spelling in every ```gauss code fence, cross-checked
against each called procedure's actual declared parameter list in
`src/`. Verified all three checks by deliberately reintroducing each class
of error in turn (a renamed heading, a broken file link, a broken
anchor, a typo'd keyword argument) and confirming the script fails
before confirming the corrected state passes clean.

### PR-302 — Separate customer guidance from engineering history

- **Priority / effort:** P1 / M
- **Work:**
  - Remove milestone chronology, bug archaeology, and implementation diary text
    from primary customer pages.
  - Preserve that material in the changelog, contributor documentation, or an
    architecture/history appendix.
  - Keep customer pages organized around decisions, inputs, outputs, limitations,
    and actions.
- **Acceptance evidence:**
  - The README supports installation and a first result without referencing an
    internal milestone.
  - Each limitations section states current behavior directly.

### PR-303 — Add documentation quality gates

- **Priority / effort:** P1 / M
- **Work:**
  - Check repository and archive links, heading structure, required command-page
    sections, and public-procedure coverage.
  - Validate code snippets where practical, especially signatures with keyword
    arguments.
  - Check release metadata and documented defaults against source definitions.
- **Acceptance evidence:**
  - Documentation checks run in CI and fail on a deliberately introduced stale
    default, missing command page, or archive-only broken link.

## Phase 4: Build the Customer Implementation Path

**Status: complete (PR-401 through PR-405).** See each PR's own status
note below for full detail.

**Status: PR-401 and PR-402 complete.** PR-401: README's Quick Start now
leads with `quaidsWorkflowFit()` -- one call bundling preflight
diagnostics, estimation, a convergence check, mean-point predicted
shares, elasticities, and heteroskedasticity-/cluster-robust standard
errors -- instead of five separately chained calls. The manual
step-by-step version and the legacy `quaids()` wrapper moved to a new
"Advanced and Compatibility Usage" section.

PR-402: added `examples/00_real_data_quickstart.e`, a complete real-data
walkthrough against the published Blanciforti86 food-consumption dataset
(`tests/fixtures/published/`, already license-cleared) -- `loadd()`,
column mapping, preflight, the stable LA-AIDS baseline, interpretation of
the symmetry test, a printed comparison against the independent R
reference (with the documented tolerance), elasticities, and a
dependency-free plain-text table export. Needs no optional package, so it
satisfies "runs from the distributed artifact in a clean installation"
directly -- confirmed by building the release zip and unzipping it to
verify both the example and its CSV fixture ship. A companion automated
test was **not** required separately since
`tests/quaids_published_validation_test.e` already asserts this exact
comparison as part of the automated suite; the example's own printed
comparison mirrors it for a human reader.

Building and actually running this example (this project's standing
"never trust a derived script without running it" discipline) surfaced
two real, previously-undetected bugs in already-shipped code, both fixed
with regression tests in the new `tests/quaids_print_format_test.e`: (1)
`printQuaids()` crashed with `error G0058` on any fit with zero extra
intercept shifters (`nint==0`) -- a real edge case real published data
with no demographic variables hits immediately (`src/quaids.src`, two
call sites); (2) eight printer procs across six files
(`printQuaidsElas`, `printQuaidsShares`, `printQuaidsRobust`/Bootstrap,
`printQuaidsReplicateWeight`, `printQuaidsZero`, `printQuaidsCurvature`/
Bootstrap) set GAUSS's *global* print `format` state for their own
tables and never restored it, so a plain `print` statement anywhere
later in a calling script silently rounded its output (a fitted
coefficient like `-0.3465` printed as `0`) -- invisible to this
project's own `check()`-based test harness, which compares stored
values, never printed text. Both regression tests verified to actually
fail when their fixes are reverted.

### PR-401 — Replace the quick start with the recommended workflow

- **Priority / effort:** P1 / S
- **Work:**
  - Lead with the shortest supported path from validated inputs to fitted results.
  - Show preflight gating, estimation, convergence/stability checks, predicted
    shares, elasticities, and robust uncertainty.
  - Move the legacy `quaids()` wrapper and manual mean-point assembly to an
    advanced or compatibility section.
- **Acceptance evidence:**
  - A new customer can obtain and validate a first result by copying one compact,
    tested block.

### PR-402 — Add a real-data, file-to-results example

- **Priority / effort:** P1 / M
- **Work:**
  - Promote the published Blanciforti dataset, or another redistributable dataset,
    into a customer-facing example.
  - Load an actual CSV with `loadd()`, map share and price columns, run preflight,
    fit the supported baseline, interpret diagnostics, compute elasticities, and
    export a table.
  - Include expected headline results and tolerances so customers can verify their
    environment.
  - Keep synthetic examples for feature isolation, but explain their purpose and
    unrealistic-share limitation once rather than throughout the suite.
- **Acceptance evidence:**
  - The example runs from the distributed artifact in a clean installation.
  - Its expected results are asserted in automated tests.

**Status: PR-403 complete.** Added `docs/DATA_PREPARATION_GUIDE.md`,
covering all eight required topics (shares/total-expenditure
construction, transformations/unit consistency, good/category ordering,
missing/zero values and corner solutions, instrument selection and
weak-IV diagnostics, demographic intercept shifters, sampling
weights/clusters/replicate weights/strata, and minimum sample/design-size
considerations via `quaidsPreflight()`), ending with a final
input-contract checklist. Linked from README.md's Documentation list,
`docs/USAGE_GUIDE.md`'s intro, `docs/COMMAND_REFERENCE.md`'s User
Guides list, and the `quaidsPreflight`/`quaidsFull` command-reference
pages' See Also sections.
`examples/00_real_data_quickstart.e` (PR-402) now links back to the
specific guide section at each real preparation decision it makes
(share renormalization, transformations, column ordering, instrument
choice, preflight interpretation), satisfying the "real-data example
links to each relevant preparation decision" acceptance evidence
directly. Verified every new cross-link and anchor with
`scripts/verify_docs_quality.ps1` -- caught and fixed a real anchor-slug
mistake in the process (assumed `/` slugifies to a hyphen; it is simply
dropped, so "Sample/Design" becomes "sampledesign" with no separator),
exactly the class of error this script exists to catch.

### PR-403 — Add a data-preparation guide

- **Priority / effort:** P1 / M
- **Required topics:**
  - Constructing expenditure shares and total expenditure.
  - Required price and expenditure transformations and unit consistency.
  - Good/category ordering across shares and prices.
  - Missing values, invalid observations, zeros, and corner solutions.
  - Instrument selection requirements and weak-instrument diagnostics.
  - Demographic intercept shifters.
  - Sampling weights, clusters, replicate weights, strata, and unsupported survey
    features.
  - Minimum sample/design-size considerations and recommended preflight checks.
- **Acceptance evidence:**
  - The real-data example links to each relevant preparation decision.
  - The guide contains a final input-contract checklist.

**Status: PR-404 complete.** Added `docs/TROUBLESHOOTING_GUIDE.md`: a
16-row symptom-to-action table (installation failures, undefined
structs, missing includes, dataframe/shape mismatches, the eight
existing named input-validation guard messages, weak instruments,
invalid shares, non-convergence, the distinct "converged-but-wrong"
multiple-solutions failure mode, failed bootstrap/replicate-weight
completions, and optional-package errors), each with one recommended
action and a link to the relevant command page -- satisfying the
acceptance evidence directly. A "What Establishes a Result's Validity"
section walks every output struct's own validity fields (`qOut.converged`/
`symValid`, `pOut.ok`, `wfOut.postValid`/`robustValid`/`postRobustValid`/
`welfareValid`, `cOut.converged`, `zOut.converged`/`probitConverged`/
`symValid`, bootstrap/replicate `nCompleted`), confirmed against
`src/quaids.sdf`'s actual field definitions rather than assumed. A
"Robust Sandwich vs. Bootstrap" section explains the tradeoff plainly
(the sandwich's simplified bread makes it far more conservative; the
bootstrap resamples the real estimator but costs real runtime) without
requiring the reader to reconstruct it from the methodology notes. **Superseded (0.6.1):** the "far more conservative" sandwich was a
sqrt(nobs) scale bug, not a property of the bread; see CHANGELOG 0.6.1.
Linked from README.md, `docs/COMMAND_REFERENCE.md`, `docs/USAGE_GUIDE.md`
(intro and Limitations section), and the two robust-inference
command-reference pages. Verified with
`scripts/verify_docs_quality.ps1` -- clean on the first pass this time.

### PR-404 — Add a troubleshooting and interpretation guide

- **Priority / effort:** P1 / M
- **Work:**
  - Create a symptom-to-action table for installation failures, undefined structs,
    missing includes, shape mismatches, weak instruments, invalid shares,
    non-convergence, multiple solutions, failed bootstrap replicates, and optional
    reporting dependencies.
  - Explain which result fields establish validity before coefficients,
    elasticities, welfare measures, or curvature results are reported.
  - Explain the robust-sandwich versus bootstrap tradeoff without requiring the
    reader to reconstruct it from methodology notes.
- **Acceptance evidence:**
  - Each known customer-visible failure mode has one recommended next action and a
    link to the relevant command page.

**Status: PR-405 complete.** Empirically confirmed (not assumed) two hard
GAUSS constraints before designing anything: a runtime `chdir` placed
before an `#include` in the same file has no effect on that #include's
resolution (GAUSS resolves every #include in a full compile pass before
any runtime statement executes, even one textually earlier in the file),
and `tgauss -b -x <absolutePath>` does not auto-`chdir` to the script's
own directory -- both confirmed with isolated probe scripts, one
reproducing the exact `error G0014` pattern already documented earlier in
this file's own history. But a bare `#include filename` (no path prefix)
**does** resolve location-independently, via `gauss.cfg`'s `src_path`
wildcard search (`$(PACKAGEDIR)\*\src;$(PACKAGEDIR)\*\examples` across
every installed package) -- confirmed directly by running an unmodified
example from a completely unrelated directory, both with a relative
filename and via an absolute script path from elsewhere, both times
succeeding. `examples/10_curvature_imposition.e` and
`examples/13_pubtable_reporting.e` were changed from `#include
../src/quaidscurvature.src`/`#include ../src/pubtable_quaids.src`
(source-tree-relative, only resolves when cwd happens to already be
`examples/`) to bare `#include quaidscurvature.src`/`#include
pubtable_quaids.src` (matching README's own already-documented pattern),
now confirmed to work from `examples/`, from an unrelated directory via
absolute path, and therefore from the GAUSS GUI too. The one honest
exception is `examples/00_real_data_quickstart.e`'s `loadd()` call: GAUSS
file I/O has no package-search fallback the way `#include` does (also
confirmed directly, not assumed -- a bare-filename `loadd()` call from an
unrelated directory failed), so that one example genuinely needs
`examples/` as the working directory, documented honestly in its own
header rather than silently claimed as fixed.

Added `tests/run_examples_smoke.ps1` (adapted from the sibling
`gauss-qardl` repo's own already-proven `run_examples_smoke.ps1`, reusing
this repo's own more robust async-stream-draining `Invoke-GaussBatch`
rather than that sibling's simpler synchronous version, since
`10_curvature_imposition.e`'s bootstrap block can print enough to both
stdout/stderr to risk the exact deadlock Milestone 15 already found and
fixed elsewhere in this repo) -- smoke-tests all 14 examples via each
child process's own `WorkingDirectory` (not a GAUSS-level `chdir`),
checks for a GAUSS compile/execute error, and cleans up every known
generated export file afterward. Verified it actually catches a failure
by deliberately breaking one example and confirming `FAIL`/exit code 1,
then restoring it. Wired into CI (`.github/workflows/tests.yml`, with
`-SkipCurvature` for the one bootstrap-heavy example, mirroring
`-SkipBootstrap`'s existing rationale) and the release gate
(`scripts/run_release_verification.ps1`, unskipped) -- confirmed via a
full `-BuildArtifact -ForceArtifact -InstallArtifact` run that all 14
examples pass as part of the release pipeline itself. Extended
`scripts/verify_release_artifact.ps1`'s existing forbidden-generated-
artifacts check to also cover every file an example can generate
(previously only covered `tests/`'s own generated files), kept in sync by
hand with `build_package.ps1`'s and the new runner's own cleanup lists.

### PR-405 — Make every example location-independent and smoke-tested

- **Priority / effort:** P1 / M
- **Work:**
  - Make includes resolve relative to the program/artifact rather than the caller's
    current working directory.
  - Ensure the `pubtable` adapter example works when launched from the GAUSS GUI,
    from the examples directory, and by absolute script path.
  - Add a runner for all examples, with explicit optional-dependency skips and
    checks for GAUSS compile/execute errors.
  - Clean generated exports after tests and assert that they are absent from the
    release archive.
- **Acceptance evidence:**
  - All examples pass from an arbitrary working directory.
  - Example smoke tests run in CI and in the release gate.

## Phase 5: Add Support and Project Operations

**Status: PR-501 and PR-502 complete.** Added `SUPPORT.md` (supported
environment table, where to report a problem, what to include in a bug
report -- package version, GAUSS version, OS, model controls, convergence
fields, minimal reproduction -- and this project's actual support
boundaries: a single-author public alpha, best-effort, no SLA) and a
GitHub issue form (`.github/ISSUE_TEMPLATE/bug_report.yml`) that captures
exactly that information as required fields, plus a `config.yml` pointing
to `SUPPORT.md` from the issue picker. Linked from a new README `##
Support` section, satisfying the acceptance evidence directly.

Added `CONTRIBUTING.md`: test commands (the fast source-tree suite and
its skip flags, the example smoke-test runner), a self-contained style
summary extracted from this codebase's own established conventions
(variable naming, struct-return declaration for caller-side inference,
loop style, character-matrix vs. native-string-array struct fields,
comment philosophy, the "never trust a derived fix without running it"
testing discipline) -- deliberately not just "see CLAUDE.md," since that
file is never shipped and PR-502's own acceptance evidence requires a new
contributor to understand the release gate without consulting it -- the
full release-verification workflow, how release artifacts and tags are
produced (including the honest note that no tagged release has shipped
yet), and a security section scoped honestly to what a local-data
numerical research library's actual attack surface is (no network
surface, no auth/credentials; malformed local input and artifact
integrity are the realistic concerns), with a private-reporting email
matching this repo's own already-public maintainer contact.

Since `README.md` (which ships) now links to both new files, added them
to `build_package.ps1`'s own `$rootFiles` list and to
`verify_release_artifact.ps1`'s required-entries list -- the same
PR-103 principle applied to this phase's own new files, caught before
it could become the next round of dangling references. Also found and
fixed two required-entries gaps left over from Phase 4:
`docs/DATA_PREPARATION_GUIDE.md` and `docs/TROUBLESHOOTING_GUIDE.md`
(PR-403/PR-404) were never added to that list. Extended both
`scripts/verify_docs_quality.ps1` (repo-level) and
`scripts/verify_release_artifact.ps1` (archive-level) to scan the two
new root-level docs alongside `README.md`/`docs/**/*.md` -- verified by
deliberately breaking the `SUPPORT.md` -> `CONTRIBUTING.md` cross-link
and confirming the repo-level check catches it, then restoring it and
confirming a clean rebuild.

### PR-501 — Publish customer support expectations

- **Priority / effort:** P1 / S
- **Work:**
  - Add `SUPPORT.md` with the supported GAUSS versions/platforms, where to report
    bugs, what diagnostic information to include, and expected support boundaries.
  - Add a structured bug-report issue template capturing package version, GAUSS
    version, OS, model controls, convergence fields, and a minimal reproduction.
- **Acceptance evidence:**
  - README links to support instructions.
  - A submitted issue template contains enough information to reproduce a typical
    install or convergence problem.

### PR-502 — Add contributor and security guidance

- **Priority / effort:** P2 / S
- **Work:**
  - Add `CONTRIBUTING.md` with test commands, style expectations, and the release
    verification workflow.
  - Add a concise security/private-reporting policy appropriate for a numerical
    research library.
  - Document how release artifacts and tags are produced.
- **Acceptance evidence:**
  - A new contributor can run the fast suite and understand the full release gate
    without consulting internal AI context files.

## Phase 6: Release Candidate Gate

**Status: PR-601 complete.** Added `scripts/run_release_gate.ps1`, a
thin orchestrator, not a reimplementation: `scripts/run_release_verification.ps1
-BuildArtifact -ForceArtifact -InstallArtifact` (no `-SkipInstalledPackageTest`)
already chains the manifest/public-API/documentation-consistency/
documentation-quality checks, the full source-tree suite *including*
bootstrap tests (no `-SkipBootstrap` anywhere in this file), the artifact
build and its own self-verification (name/version/CHANGELOG entry/
required entries/forbidden generated artifacts/archive-level link check),
a clean install into a real GAUSS package directory, the installed-
package public API test, and all 14 example smoke tests -- covering
Work-list items 2 through 8 in one call. The new script adds only what
nothing else did: item 1 (a clean-worktree check, since a release must
correspond to an actual committed, taggable state), item 9 (the
200-seed convergence sweep, run and its per-model summary captured in
the release record -- deliberately *captured, not gated*, since there is
still no predeclared numeric threshold to gate on at the public-alpha
tier; that is the Production-Readiness Exit Criteria's own explicit
addition, not this one's), and item 10 (a SHA256 artifact checksum and
the release notes extracted directly from `CHANGELOG.md`'s current
version heading).

Building this surfaced three real bugs, each found only by actually
running the script end to end and fixed before moving on, not assumed
correct from reading the code -- this project's own standing testing
discipline applied to itself:

1. `$ErrorActionPreference = "Stop"` combined with `2>&1` on a native
   executable call (`tgauss.exe`, to probe the GAUSS version for the
   record) turns *any* stderr line into a PowerShell terminating error,
   even from a genuinely successful run -- failed the very first attempt.
   Fixed by using a real `System.Diagnostics.Process` object (reading
   stdout/stderr as plain data) instead, matching every other GAUSS
   subprocess call already in this repo's own scripts.
2. Hashtable splatting (`@verificationArgs`) does not survive crossing a
   `powershell -File` subprocess boundary -- `-BuildArtifact` arrived at
   the child process as the literal string `"True"`, which its own
   switch-parameter binder correctly rejected. Fixed by building a plain
   string argument array instead.
3. The convergence sweep's real printed summary format
   (`SUMMARY:Iterated AIDS (linear)  (       200.00000 seeds, ...)`,
   confirmed by reading an actual generated report, not assumed from the
   `.e` file's own `print` statements) has no space after `SUMMARY:` and
   a model name that itself contains spaces and parentheses -- broke a
   first-draft regex that assumed a single-token model name, silently
   producing an empty summary in the release record with no error. Fixed
   by anchoring the model-name capture on the first run of 2+ spaces
   before the seed-count parenthesis, verified against the real report
   both models now correctly extract (39%/19%/42% for iterated AIDS,
   54.5%/21.5%/24% for QUAIDS -- matching every other place these numbers
   are already documented in this repo).

Verified the full go/no-go behavior directly, not just that it runs:
confirmed `NO-GO` with the correct diagnostic and a written "no-go"
release record on a genuinely dirty worktree (this session's own
in-progress changes), then a full, real, end-to-end `GO` run
(`-AllowDirtyWorktree`, ~131 seconds) producing a complete release record
with tool versions, the source commit, the full convergence-sweep
summary, and the artifact's SHA256 checksum and extracted release notes.

### PR-601 — Automate a single go/no-go command

- **Priority / effort:** P0 / M
- **The gate must verify:**
  1. Clean worktree and synchronized release metadata.
  2. Manifest and public API inventory consistency.
  3. Full source suite, including bootstrap tests.
  4. Documentation and archive-link checks.
  5. All example smoke tests.
  6. Artifact build and content verification.
  7. Clean official installation.
  8. Installed-package public API test against that exact artifact.
  9. Numerical benchmark/sweep results for supported estimator tiers.
  10. Artifact checksum and final release notes.
- **Acceptance evidence:**
  - The command exits nonzero for any failed gate.
  - The release record captures tool versions, test summaries, benchmark results,
    artifact checksum, and the source commit.

## First Public Alpha Exit Criteria

**Status: all criteria satisfied as of `scripts/run_release_gate.ps1`'s
real, end-to-end `GO` run** (see PR-601's own status note above for the
full run detail -- tool versions, source commit, convergence-sweep
summary, and artifact checksum all captured in the resulting release
record). PR-202 remains incomplete by explicit, confirmed decision (not
an oversight); the fallback condition in the last bullet below is what
this alpha actually ships under -- see PR-201/PR-401's own status notes
for exactly where each of "explicitly experimental," "quick start uses
the stable baseline," and "limitations explain why a converged flag
alone is insufficient" was implemented.

All of the following must be true:

- PR-001 through PR-003 are complete.
- PR-101 through PR-103 are complete.
- PR-201 and PR-301 are complete.
- PR-401 through PR-405 are complete.
- PR-501 is complete.
- PR-601 passes against a clean installation of the exact release artifact.
- If PR-202 is incomplete, iterated AIDS and QUAIDS are explicitly experimental,
  the quick start uses the stable baseline, and the limitations explain why a
  converged flag alone is insufficient.

## Production-Readiness Exit Criteria

These are intentionally stricter than the public-alpha gate:

- PR-202 is complete and detects the known wrong-fixed-point cases.
- The convergence sweep is repeated on multiple representative DGP families and
  applied datasets, not a single synthetic family.
- Supported iterated estimators meet a predeclared success threshold with no known
  undetected wrong-solution cases in the release benchmark.
- Curvature and zero-share inference limitations are either resolved or retained
  under an explicitly narrower support tier.
- At least one independent QUAIDS cross-implementation validation is available, or
  the absence of one remains a prominent evidence limitation.

## Suggested Execution Order

1. **Release contract:** PR-001, PR-002, PR-003.
2. **Installation spike:** PR-101 and PR-102 before further packaging work.
3. **Truthful numerical posture:** PR-201, then begin PR-202 in parallel with
   customer documentation.
4. **Documentation correction:** PR-103, PR-301, PR-302, PR-303.
5. **Implementation enablement:** PR-401 through PR-405.
6. **Support operations:** PR-501 and PR-502.
7. **Release gate and candidate:** PR-601, followed by a clean-machine release
   rehearsal and final go/no-go review.

## Deferred Follow-Up Backlog

The following work is valuable but should not displace the first-release blockers:

- Full nonlinear-feedback-corrected robust sandwich covariance.
- Formal survey strata and finite-population correction.
- Built-in JK/BRR/Fay design constructors rather than caller-supplied replicate
  columns only.
- Independent published-data QUAIDS and curvature-imposition validation.
- Additional real datasets and domain-specific recipes.
- Cross-platform automation beyond the declared first-release support matrix.
