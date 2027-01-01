# CLAUDE.md — GAUSS QUAIDS Library

Durable orientation for Claude Code sessions working on this repository.
This file should stay short and stable. For **current work state**
(what's in progress, recent decisions, open issues), read
`PROJECT_STATUS.md` instead — do not look for it here.

**Context efficiency:** Read or inspect only the files needed for the current task unless broader repository review is necessary. Avoid dumping large file contents, logs, or test output into the conversation when a concise summary or targeted excerpt is sufficient.

## What this project is

A GAUSS application package (`library quaids;`) estimating Almost Ideal
Demand System models (LA-AIDS, iterated AIDS, QUAIDS) with IV-treated
total expenditure, homogeneity/symmetry restrictions, elasticities,
welfare measures, robust/cluster/bootstrap/replicate-weight inference,
and an applied workflow layer. Full feature list, quick start, and model
support tiers: **`README.md`** (the canonical user-facing description —
don't duplicate it here). Methodology: `docs/METHODOLOGY_NOTES.md`.

Package name `quaids` (not `aids`) — decided early to avoid a
too-generic bare identifier; "AIDS"/"Almost Ideal Demand System" is still
the correct term for the model family in prose.

## Repository layout

```
src/                    # Installed package source (see package.json's
                         #   src array for load order). One .src file per
                         #   estimator/feature area:
  quaids.sdf             #   struct definitions (quaidsControl, quaidsOut, ...)
  quaidsutil.src          quaidsControlCreate()
  quaidsiv.src            IV first-stage helper (private)
  quaidszerocorrect.src   quaidsZeroFit() -- Shonkwiler-Yen zero-share correction
  quaidselas.src          quaidsElasFit()/quaidsElas()/printQuaidsElas()
  quaidsshares.src        quaidsSharesFit()/printQuaidsShares()
  quaidsslutzky.src       quaidsSlutzky()
  quaids.src              quaidsFit()/printQuaids()/quaids() -- estimation core
  quaidsformula.src       quaidsFull() -- DEPRECATED dataframe entry point
                         #   (use quaidsFullFit() in quaidsdata.src)
  quaidstests.src         quaidsHomogeneityTest/quaidsJointTest/quaidsQuadraticTest
  quaidswelfare.src       quaidsWelfareFit() -- CV/EV
  quaidsrobust.src        quaidsRobustFit()/quaidsRobustBootstrapFit()
  quaidsdiagnostics.src   quaidsPreflight()
  quaidsworkflow.src      quaidsWorkflowFit()/quaidsWorkflowWelfareFit()
                         #   (quaidsWorkflowScenarioFit() = deprecated alias)
  quaidssurvey.src        quaidsSurveyWorkflowFit()
  quaidsreplicate.src     quaidsReplicateWeightFit()
  quaidstrend.src         quaidsTrendFit() -- TVP screening diagnostic
  quaidspost.src          quaidsEvalPoint/quaidsSetNames/quaidsTier/
                         #   quaidsAddEndogTest/quaidsRobustFullFit/
                         #   printQuaidsWorkflow -- post-fit helpers (stage C)
  quaidsslutzkyfit.src    quaidsSlutzkyFit()/quaidsSlutzkySampleFit() --
                         #   share-form Slutzky matrix with SEs (stage C)
  quaidsdata.src          quaidsFullData()/quaidsFullFit() -- dataframe
                         #   entry point with weight= and names (stage C)
  quaidsstability.src     quaidsStabilityDiagnostics()/quaidsStabilityMultiStart()
                         #   -- PR-202 stability diagnostic; defines its own
                         #   two structs (quaids.sdf is freeze-locked)
  quaidstvp.src           TVP-AIDS state-vector plumbing (private, WIP -- see PROJECT_STATUS.md)
  quaidstvpkalman.src     TVP-AIDS Kalman-filter wiring (private, WIP) --
                         #   OPTIONAL, requires sslib, deliberately NOT in
                         #   package.json's src array (see "Optional
                         #   modules" below) -- see PROJECT_STATUS.md
  quaidscurvature.src     quaidsCurvatureFit() -- OPTIONAL, requires optmt,
                         #   deliberately NOT in package.json's src array
                         #   (see "Optional modules" below)
  pubtable_quaids.src     OPTIONAL pubtable export adapter, also not in src array
  pubtable_quaidsext.src  OPTIONAL pubtable extension (robust-SE tables,
                         #   welfare/incidence tables), not in src array
examples/                # 14-file numbered, read-in-order example suite
                         #   (00_real_data_quickstart.e .. 13_pubtable_reporting.e)
                         #   + example_data.src (shared synthetic-data generator).
                         #   See examples/README.md.
tests/
  quaids*_test.e          # One assertion-based test file per feature area.
  quaidsfixtures.src      #   shared synthetic-data generators (private, not
                         #   part of the installed package)
  guard_error_cases/      #   standalone scripts confirming specific bad-input
                         #   guards fail loudly and clearly
  fixtures/published/     #   real published data (Blanciforti86) + R/Python
                         #   cross-validation reference scripts
  run_source_tests.ps1    #   runs the manifest/API/docs-consistency checks
                         #   plus every tgauss test file
  run_examples_smoke.ps1  #   runs every examples/*.e file for real
  verify_runner_timeouts.ps1 # negative control for every runner's
                         #   per-job timeout/process-tree kill
  verify_package_manifest.ps1
docs/
  COMMAND_REFERENCE.md, USAGE_GUIDE.md, METHODOLOGY_NOTES.md,
  DATA_PREPARATION_GUIDE.md, TROUBLESHOOTING_GUIDE.md,
  FEATURE_SUPPORT_MATRIX.md, public-api.json (machine-checked API contract)
  command-reference/*.md  # one page per public proc (54 pages)
scripts/
  build_lcg.ps1, build_package.ps1, verify_release_artifact.ps1,
  run_release_verification.ps1, run_release_gate.ps1 (single go/no-go
  release command), verify_public_api.ps1, verify_docs_consistency.ps1,
  verify_docs_quality.ps1, sync_sslib.ps1/verify_sslib_pin.ps1 (sslib
  commit-pin sync/check -- see sslib.pin.json below)
.github/workflows/tests.yml   # self-hosted CI, push-to-master only (see below)
dev/
  GOLD_STANDARD_TODO.md   # Living roadmap + full milestone-by-milestone
                         #   engineering history/decision log. Consult this
                         #   for "why was X built this way" on anything
                         #   already shipped -- do NOT duplicate its content
                         #   here or in PROJECT_STATUS.md.
  PUBLIC_RELEASE_ROADMAP.md  # Phased plan for the public release (mostly complete)
package.json             # GAUSS package manifest (src array = installed
                         #   package's load order; deps array = required
                         #   external GAUSS packages)
sslib.pin.json           # sslib (gauss-state-space) commit pin -- see
                         #   scripts/sync_sslib.ps1/verify_sslib_pin.ps1
                         #   and CLAUDE.md's own "sslib" note above
CHANGELOG.md, CITATION.cff, README.md, CONTRIBUTING.md, SUPPORT.md
PROJECT_STATUS.md        # Current work state -- read this, not chat history
```

### Optional modules (not in `package.json`'s `src` array)

`quaidscurvature.src` (needs `optmt`), `pubtable_quaids.src` and
`pubtable_quaidsext.src` (need `pubtable`; the extension is included after
`pubtable_quaids.src`) are real, documented, tested public API, but are excluded
from the installed package's lazy-load catalog so that neither `optmt`
nor `pubtable` becomes a hard dependency for core estimation. A caller
loads them explicitly:
```gauss
library optmt, quaids;
#include quaidscurvature.src
```
All three files are listed in `tests/verify_package_manifest.ps1`'s
`intentionallyUnlisted` allowlist. **Adding any other new required
`.src` file**: add it to `package.json`'s `src` array (respecting load
order — a file that calls procs in another file must load after it),
bump the version, and rebuild/reinstall.

`quaidstvpkalman.src`/`quaidstvpmle.src`/`quaidstvpsmooth.src` (need
`sslib`, via `library cmlmt, tsmt, sslib;`) are the same
excluded-for-a-hard-dependency pattern — real, documented public API as
of TVP-AIDS Stage 6 (`quaidsTVPFit()` in `quaidstvpfit.src`, also
unlisted, orchestrates them internally), not just WIP, but `sslib` stays
an optional adapter dependency exactly like `optmt`/`pubtable`, never a
`package.json` `deps`/`src` entry. Also in the allowlist for that reason.

## Development environment

- **GAUSS 26** at `C:\gauss26` (`tgauss.exe` at `C:\gauss26\tgauss.exe`).
  Installed packages relevant here: `optmt`, `pubtable`, and this
  package itself (`quaids`, at `C:\gauss26\pkgs\quaids`, rebuilt via
  the release scripts below — not by hand-editing that directory).
- **`sslib` (gauss-state-space)** — a separate Aptech-licensed
  state-space/Kalman-filter package this project's TVP-AIDS work builds
  on, installed at `C:\gauss26\pkgs\sslib`. Sourced from a specific
  commit of the separate `gauss-state-space` repo, pinned at
  `sslib.pin.json` (repo root) — the durable record of which commit, plus
  a sha256 of the handful of files that have actually drifted/mattered in
  past incidents. `scripts\sync_sslib.ps1 -SourceRepoPath <a local
  gauss-state-space checkout>` resyncs the shared install to that pin (or
  `-Commit <hash>` to deliberately repin) in one reproducible step,
  replacing any ad hoc `git archive`-by-hand process; `scripts\
  verify_sslib_pin.ps1` checks the current install against the pin
  (advisory by default — pass `-Strict` to hard-fail on a missing
  install, any drift, or an empty `verifiedFiles` pin) and is wired into
  `run_source_tests.ps1`'s `-SkipTVPKalman`-false branch **with
  `-Strict`**, so that test branch (and the release gate through it)
  fails before any GAUSS test runs against an unpinned sslib. Check
  `sslib.pin.json`/rerun `verify_sslib_pin.ps1` for whether the install is
  current before assuming it's available or matches this repo's own
  tests. `sslib` stays out of `package.json`'s `deps` array and every
  TVP-AIDS `.src` file stays out of its `src` array — same optional-
  adapter reasoning as `optmt`/`pubtable` (see "Optional modules" above),
  not a hard dependency of core estimation even though `quaidsTVPFit()` is
  real public API as of Stage 6.
- **`tsmt` package shadowing on this machine**: `gauss.cfg`'s
  `extra_lib_path` resolves `$(PACKAGEDIR)\*\lib` alphabetically, and
  `pkgs\timeseries\lib\tsmt.lcg` (an older/incomplete catalog also named
  `tsmt.lcg`) shadows the real `pkgs\tsmt\lib\tsmt.lcg` — `library tsmt;`
  (directly, or transitively via `library sslib;`) then fails to resolve
  real TSMT procs (`cusum`, `constrain_stationary`, etc.) with plain
  "Undefined symbol" errors that give no hint shadowing is the cause.
  Fix per-invocation without touching the shared `gauss.cfg`: set env
  var `GAUSS26_CFG` to a directory holding a copy of `gauss.cfg` whose
  `extra_lib_path` lists `$(PACKAGEDIR)\tsmt\lib` explicitly before the
  `*` wildcard. A ready-made such copy is checked into this repo at
  `tests/gauss26_cfg_override/` (used by `run_source_tests.ps1` for its
  sslib-dependent test invocations) — reuse it rather than hand-rolling a
  new one in a temp directory.
- **R 4.5.0** (`C:\Program Files\R\R-4.5.0\bin\Rscript.exe`, package
  `micEconAids`) and **Python 3.12** (numpy/pandas/scipy) are installed
  only to regenerate the published-data cross-validation reference
  numbers in `tests/fixtures/published/` — neither is a runtime
  dependency of anything in `src/`.
- This repo is **public** on GitHub. CI runs on a **self-hosted**
  runner (GAUSS is licensed, not available on GitHub-hosted runners),
  triggered on `push` to `master` only — never `pull_request`, since a
  self-hosted runner on a public repo is a real fork/PR code-execution
  risk under that trigger.

## Key commands

```powershell
# Fast source-tree test suite (manifest/API/docs checks + all tgauss tests)
powershell -ExecutionPolicy Bypass -File tests\run_source_tests.ps1
# Add -SkipBootstrap / -SkipCurvature / -SkipPubtable to skip slower or
# optional-package-gated groups. -TestTimeoutSeconds N (default 1800,
# 0 = off) kills and FAILs any single GAUSS test/guard still running at N s.

# Run every examples/*.e file for real (same -TestTimeoutSeconds; also
# accepted, and passed through, by run_release_verification.ps1 and
# run_release_gate.ps1)
powershell -ExecutionPolicy Bypass -File tests\run_examples_smoke.ps1

# Negative control for every runner's timeout/process-tree kill (~4 min;
# run after touching any Invoke-GaussBatch)
powershell -ExecutionPolicy Bypass -File tests\verify_runner_timeouts.ps1

# Rebuild + reinstall the package after any src/ change, then verify
# the installed public API (library quaids; against a real install)
powershell -ExecutionPolicy Bypass -File scripts\run_release_verification.ps1 -BuildArtifact -ForceArtifact -InstallArtifact

# Single release go/no-go gate (full suite incl. bootstrap, build,
# install, installed-API test, all example smoke tests, convergence
# sweep, checksum/record)
powershell -ExecutionPolicy Bypass -File scripts\run_release_gate.ps1
```

A single test file directly: `tgauss -b -x <file>.e` from `tests/` (or
`examples/`) as the working directory.

## Coding conventions

- **Variable naming**: short lowercase names (`w`, `n`, `gg`, `b`, `u`),
  matching the original author's terse econometrics-code style.
- All locals for a proc declared in one `local` statement at the top.
- Struct-returning procs are declared `proc (struct TypeName) = name(...);`
  with no variable name in the return slot, so callers can skip
  pre-declaring the target (`qOut = quaidsFit(...);` works with no prior
  `struct quaidsOut qOut;`) — both via `#include` and via `library
  quaids;`. Do this for every new struct-returning proc. Caveats: a
  variable's inferred type can't be retyped by a later call returning a
  *different* struct type in the same scope (`error G0504`); inference
  does not propagate through a plain struct-to-struct copy (`error
  G0008`); inside a proc body `struct T var;` is never optional
  regardless of inference (it doubles as the local-variable declaration).
- **Symmetric-restriction idiom**: `design(vec(xpnd(seqa(1,1,k*(k+1)/2))))`
  builds the selection matrix `R` such that `vec(G) = R*vech(G)` for
  symmetric `G` — reuse this for any new homogeneity/symmetry-style
  minimum-distance restriction rather than re-deriving it.
- **Relative vs. absolute prices**: `quaidsFit()` converts `prices` to
  relative form internally, then back to absolute before its final
  recovery step. GAUSS passes matrices by value, so this never leaks
  into a caller's own `prices` local.
- **Don't touch already-shipped, tested estimation core without a
  strong reason.** The default pattern for new functionality is a new
  sibling `.src` file/proc (e.g. `quaidsSharesFit()`, `quaidsZeroFit()`),
  not editing `quaids.src` itself — `quaidsFit()`'s iteration/variance/
  restriction machinery shares heavily mutated intermediate state across
  phases, and splitting or editing it is a real risk best taken only
  when unavoidable (e.g. adding sampling weights had to touch it, since
  weighting threads through the whole estimation core).
- **Version bump policy**: bump `package.json`'s version on any real new
  or changed *public* API surface (new/changed proc signature, new
  struct field, a deliberate behavior-changing bugfix to shipped output)
  — not for pure tooling, docs, or example changes. Every change gets a
  `CHANGELOG.md` entry regardless.
- Loop style is `do while ...; ... endo;`, not GAUSS's `for` loop.

### Known GAUSS-26 language gotchas (verified in this codebase)

- `{a, b, c}` matrix literal: commas separate **rows**, not columns.
- `gamma`, `quantile`, `line` and other builtin/function names are reserved —
  can't be reused as local variable names. Confirmed non-obvious case:
  `msym` (any case, e.g. `mSym`) is ALSO reserved -- assigning to it
  produces a generic `error G0008 : Syntax error` pointing at the
  RIGHT-hand side of the assignment (e.g. `mSym = (a + a')/2;` fails with
  `Syntax error '= (a + a')/2'`), not a clear "reserved name" diagnostic,
  and cascades into a second spurious error on the next line. Bisected by
  varying only the assignment target name (confirmed directly, not
  guessed) before assuming the expression itself was at fault.
- `key` and `new` are also unusable as names: a proc parameter named `new`
  is a syntax error, and one named `key` (a builtin) compiles but arrives
  **silently empty** inside the proc -- confirmed in stage E's
  `_quaidsNoticeOnce()` (renamed `noteKey`). Also: `rndus(r, c, seed)`
  needs the seed in a variable, not a literal (`error G0287`).
- Adding a keyword-defaulted parameter to an existing **zero-argument**
  proc breaks every caller that names it without parentheses
  (`aCtl = quaidsControlCreate;`): `error G0159 : Wrong number of
  parameters ... expected 1 argument, received 0`, at compile time, even
  though `quaidsControlCreate()` with parentheses works. Older tests and
  frozen studies use the no-parentheses spelling, so keep such procs
  zero-argument and add a setter instead (stage E: `quaidsSetModel()`).
- `sign()` is not a GAUSS builtin — use `.>` comparisons.
- Legacy `$+` character-matrix concatenation truncates each cell to 8
  characters — use `printQuaidsElas.src`'s pattern (value and `(SE)` on
  separate printed rows) instead.
- GAUSS identifiers are **case-insensitive** — `K` and `k` collide.
- `reshape()` fills **row-major**; `reshape(v, rows(X), cols(X))` does
  **not** invert `vec(X)` in general — use
  `reshape(v, cols(X), rows(X))'` instead.
- `trap 1` does **not** catch every failure mode — a call-arity mismatch
  (e.g. `eighv()` returning fewer values than expected on some degenerate
  inputs) or certain internal engine errors (`glm()`, deep indexing
  errors) abort the whole job even inside a `trap 1` block. Pre-check the
  specific known trigger condition before the call instead of relying on
  `trap`.
- A struct-returning proc call **can** be safely wrapped in
  `trap 1,1; ...; trap oldtrp,1; if scalmiss(x); ...`, but there is no
  way to `scalmiss()` a whole struct directly — check specific fields
  the caller reads afterward.
- `library`-based lazy loading does not activate a `#define` (e.g.
  `quaids.sdf`'s `#ifndef QUAIDS_SDF_INCLUDED` guard) for a file outside
  the package unless that file `#include`s the `.sdf` explicitly —
  struct availability cannot be assumed from load order alone under
  `library`.
- A literal `"` (odd count) or a bare `*` right after `/` inside `/* */`
  comment *text* can break the comment lexer (`error G0097`/`G0562`) —
  even though it's inside a comment, not code.
- Keyword-defaulted parameters and `...` (dynargs) cannot coexist in one
  proc; required parameters must precede any defaulted ones. For a
  `library`-loaded (not `#include`d) proc, `build_lcg.ps1`'s catalog
  needs the `proc (...) = name(a, b=default);` declaration on **one
  line** — a wrapped multi-line signature can silently lose its
  `: keywords` catalog tag and then reject a keyword-omitted call that
  works fine under `#include`.
- A `library`-loaded proc declared with a bare-digit return count,
  `proc 0 = name(a, k=default);`, cannot be called with a keyword
  argument (`name(x, k=1)` fails at compile time with `error G0029 :
  Missing left parenthesis`, even though a positional call works and the
  same keyword call works under `#include`). Declaring it
  `proc (0) = name(a, k=default);` fixes it -- use the parenthesized form
  for every new proc with keyword defaults. Found in
  `printQuaidsWorkflow()` (stage C).
- GAUSS's `run "file.e";` does not return control to the calling script
  — do not chain multiple `run` statements expecting sequential execution.
- `library`-based lazy loading resolves a plain global-variable
  declaration (e.g. `struct ssControl _ssActiveCtl;` or a bare top-level
  assignment) in one file only if *some other symbol from that same
  file* has already been referenced — a hand-built `.lcg` catalog (e.g.
  `build_lcg.ps1`) only catalogs `proc`/`struct`-type-definition entries,
  not plain globals, so a proc in file B that reads a global declared in
  file A fails with "Undefined symbol" if file A was never independently
  triggered to load first. Reference a real proc from the defining file
  before the dependent one, or `#include` both directly, instead of
  relying on `library` lazy-loading order. Confirmed in `sslib`
  (`sstvp.src`'s TVP filters depend on globals declared in `ssmain.src`).
- `sslib`'s `ssFitTVP()`/`ssFit()` take `y` as **nobs x k_endog** (plain
  panel/Txn form) and transpose it internally — the OPPOSITE convention
  from calling `kalmanFilterTVP()`/`kalmanFilterDiffuseTVP()` directly
  (which want `y` as `k_endog x nobs`, already transposed). Passing the
  already-transposed form to `ssFitTVP()` compiles fine and fails deep
  inside the filter with a generic "Matrix dimensions are incompatible"
  (`kalmanFilterDiffuseTVP`'s own diagonal-`H` check), not an
  argument-shape guard at the call boundary — confirmed directly
  (TVP-AIDS Stage 3), not assumed from either proc's own doc comment.
- A `library`-loaded package's installed copy under `C:\gauss26\pkgs\` is
  genuinely **shared, mutable state across concurrent sessions on this
  machine** — not just a slow-changing install. `sslib`'s
  `init_diffTVP()`/`init_stationaryTVP()` gained a required second
  parameter (`stationary_states`, for a new "mixed" init mode) via an
  upstream commit that landed in the installed copy mid-session, breaking
  already-committed, previously-passing caller code with no local change
  on this repo's side at all. If a previously-working `library
  cmlmt, tsmt, sslib;`-dependent test suddenly fails with an arity/
  undefined-symbol error, check `Get-ChildItem` timestamps under
  `C:\gauss26\pkgs\sslib\src` before assuming a local regression, and use
  `ListAgents`/`SendMessage` to check with any concurrent session working
  in `gauss-state-space` before touching or reinstalling the shared
  directory yourself.
- `print` given a single bare expression that evaluates to a `string`
  (type 6 -- e.g. from `ftocv()` or a `$+` concatenation) with no string
  *literal* token in that same `print` statement misformats it as numeric
  garbage (`+DEN`, or a huge/tiny bogus float) instead of the actual text
  -- confirmed directly (`print stringVar;` and
  `print ftocv(x,w,d) $+ "suffix";` both reproduce it). A leading string
  literal fixes it, even an empty one: `print "" $+ ftocv(x,w,d) $+
  "suffix";`. A plain string literal assigned directly (`s = "text";
  print s;`) is unaffected -- GAUSS gives that a different internal type
  (13, not 6). Found via `tests/quaidstvp_smooth_test.e`'s "N CHECKS
  FAILED" summary branch (`print ftocv(nfail,1,0) $+ " CHECKS FAILED";`,
  no leading literal) -- latent across most `tests/quaids*_test.e` files'
  shared PASS/FAIL idiom since no committed test has actually failed in
  practice. Confirmed NOT a `run_source_tests.ps1` false-negative risk:
  its own pass/fail detection keys off the ABSENCE of `"ALL \d+ CHECKS
  PASSED"`, not the fail-count text, so a garbled count still correctly
  fails the test -- cosmetic/readability only.
- A character-matrix value built with `$|` (vertical string
  concatenation, e.g. `"Food" $| "Housing" $| "Other"`, the pattern
  `examples/example_data.src`'s `quaidsExampleGoodNames()` uses) is a
  DIFFERENT GAUSS type from the legacy character matrix `$+`/`ftocv()`
  build (e.g. `0$+"W"$+ftocv(seqa(1,1,n),...)`) — assigning a `$|`-built
  value directly into a struct field declared `matrix` (or `string`)
  fails with `error G0071 : Type mismatch`, confirmed via an isolated
  repro script (a bare struct with one `matrix` field), not assumed from
  the failure site alone. A leading `0$+` coerces it into the accepted
  legacy form: `tvpCtl.othnam = 0$+quaidsExampleGoodNames();` — confirmed
  this recovers correctly. Found via `examples/14_tvp_aids_estimation.e`
  (TVP-AIDS Stage 6) — the first place in this codebase any caller ever
  assigned a real (non-default) value to an `othnam`-style struct field,
  so this had never been exercised before. Every existing in-repo
  character-matrix-into-a-struct-field assignment already uses the
  `$+`/`ftocv()` form, not `$|`, which is presumably why this had never
  surfaced previously. The same incompatibility also breaks
  `print$ someCharMatrix~ftocv(someVec,w,d);` when `someCharMatrix` was
  `$|`-built (`error G0165 : Type mismatch or missing arguments` there,
  a different error code from the struct-field case but the same root
  cause) — the same leading `0$+` fixes it.
- Concatenating a short label string with a MULTI-ELEMENT `ftocv()`
  result via `$+` (e.g. `print "label: " $+ "" $+ ftocv(rowVector,w,d);`)
  does not produce one joined string — it BROADCASTS the label across
  every element instead, garbling the row into repeated
  `"label: v1  label: v2  ..."` text (confirmed via an isolated repro,
  not assumed from the garbled output alone). Switching `$+` to `~`
  (horzcat) avoids the broadcast but then hits the OTHER already-
  documented legacy-character-matrix gotcha above this one (cells
  truncate to 8 characters), garbling a longer label instead. The only
  clean fix confirmed to work: print the label and its row of values as
  TWO separate `print`/`print$` calls, not one combined line — exactly
  why every existing multi-row printer in this codebase already does
  that (see `printQuaidsTrend`/`printQuaidsCurvature`'s own row loops),
  not a style choice. Found in `printQuaidsTVP()` (TVP-AIDS Stage 6) —
  the first printer in this codebase to try combining a label with more
  than one formatted value on the same line.

## Testing expectations

- Every `tests/quaids*_test.e` file prints one `PASS`/`FAIL` line per
  check and a final `ALL N CHECKS PASSED` (or `N CHECKS FAILED`) summary
  line. **Check that line** — `tgauss`'s process exit code is not a
  reliable pass/fail signal for this harness.
- `tests/run_source_tests.ps1` is the standard local gate; it also runs
  `verify_package_manifest.ps1`, `verify_public_api.ps1`,
  `verify_docs_consistency.ps1`, and `verify_docs_quality.ps1` first.
- New estimation logic needs two independent checks, not one: (1) a
  synthetic fixture with a known true answer (exact recovery where the
  math allows it, e.g. noiseless data; documented tolerance otherwise),
  and (2) either a cross-implementation check (R/Python on real
  published data) or an internal-consistency check against an
  already-correct sibling proc. Never trust a single check, and when a
  derived formula/reference disagrees with the code, verify by hand
  before assuming the code is wrong.
- A new test-only fixture belongs in `tests/quaidsfixtures.src`, not
  duplicated per test file, unless it's genuinely one-off.
- `tests/guard_error_cases/*.e` confirm one specific bad-input guard
  fails with a specific, clear diagnostic — add one here for any new
  required-input validation.
- `tests/package_public_api.e` / `package_public_api_core_only.e` are
  release gates, not part of the routine suite — they run `library
  quaids;` against a real *installed* copy, so they only make sense
  after a rebuild/install.

## Project-wide constraints

- **Never commit or push without being explicitly asked.** Exception: the
  GRRL bot and its workers may commit on their own non-master branches.
  Pushing still needs the owner's approval.
- Don't mutate the shared, installed GAUSS package directory
  (`C:\gauss26\pkgs\quaids`) casually — only via the release scripts,
  and only when a rebuild is actually needed for what you're testing.
- If another Claude session might be working in a different GAUSS
  package's repo on this same machine at the same time, be aware shared
  machine state (installed packages, `gauss.cfg`) is a real collision
  risk — see `PROJECT_STATUS.md` if this is currently relevant.
- Keep `CLAUDE.md` and `PROJECT_STATUS.md` in sync with reality as you
  work: update `PROJECT_STATUS.md` at meaningful checkpoints (a
  milestone/stage completed, before ending a session); only add to this
  file when something is genuinely durable across many future sessions
  (a permanent convention, a permanent environment fact, a recurring
  language gotcha) — not project history, which belongs in
  `dev/GOLD_STANDARD_TODO.md`.
