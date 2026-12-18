# Independent review: D5 public TVP diagnostic evidence and 0.5.0 claims

Date: 2026-12-18
Target: `22c03e7` (worktree `ec78/makara`). The evidence under review is in
`d6e0c7b` (freeze), `f595274` (results) and `cdabed7` (time-bound
correction, = tag `v0.5.0`).
Reviewer scope: a fresh, read-only reviewer who did not build D5. Scope covered
the D5 acceptance criteria in `dev/TVP_DIAGNOSTIC_PUBLIC_API_DESIGN.md`
section 7, the frozen D5 protocol, harness and payload, the three D5 commits,
the 0.5.0 release records, and the shipped 0.5.0 public surface: CHANGELOG,
README, usage guide, feature matrix, command reference, `public-api.json`,
source help comments and example 14. I ran only cheap checks. The roughly
40-minute live anchor run was not repeated. No repository files were changed.

## Verdict

**PASS with findings.**

- **Evidence verdict: PASS.** The protocol, probe, runner and include chain
  were committed and hash-frozen in `d6e0c7b` before the results commit
  `f595274`. The probe and runner are byte-unchanged since the freeze. The
  committed payload meets every prespecified acceptance check exactly as
  written. The frozen private P6 payload still hashes to `b3383657...0d4`.
- **Time-bound correction verdict: PASS, but the process was weak.** `cdabed7`
  edited the frozen `PROTOCOL.md` after the results had been seen and after a
  release gate had already run on `f595274`. The edit is factually correct:
  `maxTime` is in minutes. It changes only the description of a cap and no
  executed code. All three arms returned `rc=0`, so no cap was hit, and no
  acceptance check or verdict changes. However, the edit was made in place
  and the file was re-hashed without an amendment record (F2).
- **Overclaim verdict: PASS.** No public document, help comment or example
  claims more than D5 supports. Every surface repeats the no-global-optimum,
  no-identification, no-boundary-test and no-inference disclaimers, and each
  states that `SCALE-CAUTION` can coexist with `startStable == 1`. One minor
  wording issue concerns "bounded" (F4).
- **Optional-dependency verdict: PASS.** `package.json` `deps` is empty. No
  TVP file is in `src`. Both diagnostics appear in `public-api.json` only
  inside the `tvp` optional module, which requires `sslib`. The new structs in
  `quaids.sdf` are plain matrix/string structs with no `sslib` type.
- **Gate-process verdict: ACTION REQUIRED (F1).** 0.5.0 was tagged and
  released before D5's fourth acceptance criterion, an independent review,
  was satisfied. This review satisfies that criterion after the fact, with
  the findings below.

## Findings

### F1 - 0.5.0 shipped before D5's independent-review criterion was met

Severity: process. No numerical impact.

`dev/TVP_DIAGNOSTIC_PUBLIC_API_DESIGN.md:321` makes "an independent review
finds no overclaim or optional-dependency regression" a D5 acceptance item.
`PROJECT_STATUS.md:27-29` acknowledges that no D5 independent review is on
record, yet `v0.5.0` points to `cdabed7` and was published on 2026-10-23
(`PROJECT_STATUS.md:12-17`). The D3 gate did have a recorded review
(`PROJECT_STATUS.md:222`).

Action: commit this review at the intended path. Then close the open item at
`PROJECT_STATUS.md:27-29` and say there that the review was retroactive. For
future gates, the release gate or the tagging step should require every
design-doc acceptance item, including the review.

### F2 - post-results in-place edit of a frozen protocol, with no amendment record

Severity: protocol hygiene. The verdict is unchanged.

Timeline from the commit timestamps and the out-of-repo release records:

- 16:11 freeze (`d6e0c7b`);
- 16:43 results (`f595274`);
- 16:50 GO release gate on `f595274` (`release_records/0.5.0-20261022-165053.json`
  in the sibling `tvp-diagnostics-d5` worktree);
- 16:53 `cdabed7`, which rewrites
  `dev/experiments/tvp_diagnostics_public_d5/PROTOCOL.md:19-21` and replaces
  the `PROTOCOL.md` line in `FREEZE.sha256:1` (`598411b4...` to `d0e34999...`);
- 17:00 a second GO gate on `cdabed7`.

The original text, "`maxTime=600` seconds per arm", was wrong:
`src/quaids.sdf:635` and `docs/command-reference/quaidsTVPControlCreate.md:42-43`
define the field in minutes. The executed probe (`probe_public_p6.e:25`) and
the runner's 2,400 s process timeout (`run_public_p6.ps1:3`) were already in
the frozen harness and are unchanged. The correction therefore describes what
actually ran. As frozen, though, the 600-second per-arm cap described in the
protocol was never enforced. Each arm's true cap was 600 minutes, so only the
2,400 s process limit bound the run.

Two consequences follow:

1. The current `FREEZE.sha256` no longer certifies the text that was frozen
   before measurement. A reader can recover it only through `git show
   d6e0c7b:...`. I confirmed that this original text hashes to the original
   `598411b4...`.
2. The repository's own precedent for a correction is an explicit, labelled
   amendment that states its timing (`dev/experiments/tvp_diagnostics_p6/PROTOCOL.md`,
   "Amendment 1: pre-measurement Q-sum orientation correction"). D5 instead
   edited the protocol silently, after measurement.

Action: append an "Amendment 1 (post-measurement, description-only)" section
to `PROTOCOL.md`. It should quote the original line, give the reason, give
the commit order, and state that no executed file, cap value or acceptance
check changed. Leave the re-hash in place, but name the superseded hash in
the amendment.

### F3 - the recorded payload hash is not portable across a Windows checkout

Severity: reproducibility.

`run_public_p6.ps1:86-89` writes `results/public_p6.txt` with LF line endings
and records a raw-byte `Get-FileHash` value (`results/public_p6.sha256:1`,
`4b175e21...`). The file has `text: auto` and this checkout has
`core.autocrlf=true`, so the working copy has CRLF line endings. Its raw
SHA-256 here is `7964c139...`, which does not match. The LF-normalized hash
does match `4b175e21...`. The private P6 evidence and every D5 freeze check
use normalized "portable" hashes (`run_public_p6.ps1:14-19`), but this file
does not. `RESULTS.md:38` points readers at the hash without saying how to
check it.

Also, rerunning the documented reproduction command (`RESULTS.md:40-44`)
overwrites the tracked `results/` files in place.

Action: record the normalized hash, or state in `RESULTS.md` that the hash
applies to LF-normalized content. Consider having a reproduction run write to
a scratch path and compare there.

### F4 - "bounded" is stronger than the default call guarantees

Severity: minor wording. This is not an evidence overclaim.

`CHANGELOG.md:14` ("an opt-in, bounded three-fit diagnostic") and
`README.md:386` ("three bounded fits") describe the fits as bounded. With
`quaidsTVPControlCreate()` defaults (`maxIters=1e5`, `maxTime=1e8` minutes;
`src/quaidstvpfit.src:104`), the caps are finite but not bounded in any
practical sense. The command page states this accurately ("Set finite caps
before calling it"; `docs/command-reference/quaidsTVPMultiStartDiagnostics.md:61-64`),
and so does the usage guide.

Action: next time these files change, reword to "capped by
`tvpCtl.maxIters`/`maxTime`; set finite caps".

### F5 - the design doc's status line is stale

Severity: documentation.

`dev/TVP_DIAGNOSTIC_PUBLIC_API_DESIGN.md:3` still reads "D4 public
integration complete on an isolated branch; D5 release gate pending." That
was superseded by the 0.5.0 release.

Action: update the line to record D5 evidence passed (`f595274`), the 0.5.0
release at `cdabed7`, and the retroactive independent review (F1).

### F6 - the evidence payload carries no provenance

Severity: reproducibility nit.

`results/public_p6.txt` records configuration and results but not the source
commit, GAUSS version or elapsed time. `RESULTS.md:3` states "GAUSS 26.1.4",
and the 2,400 s bound in the corrected protocol, but neither is in the
payload. These facts are only indirectly checkable: the runner throws on
timeout or on a freeze mismatch, so a recorded payload implies that both
checks passed. That was a deliberate choice for determinism (timing is
excluded), and it is acceptable. A separate untagged provenance line would
make the evidence self-describing without affecting payload comparisons.

### F7 - a second `## 0.5.0` heading in the CHANGELOG

Severity: nit.

`CHANGELOG.md:1537` has an internal-milestone heading "## 0.5.0 - 2026-07-20"
(the pubtable adapter). It collides with the public 0.5.0 at `CHANGELOG.md:7`.
The preamble (`CHANGELOG.md:3-5`) explains that internal milestones are not
compatibility promises, but a reader searching for "0.5.0" finds both. This
sits beside the known release-date mismatch (`PROJECT_STATUS.md:24-26`).
Consider relabelling the internal entry (e.g. "internal milestone 0.5.0").

## Audit results by required area

### 1. Freeze before results - PASS

- `d6e0c7b` adds `PROTOCOL.md`, `FREEZE.sha256`, `probe_public_p6.e`,
  `run_public_p6.ps1` and `tvpdiag_includes.inc`, and nothing else.
  `f595274` adds only `RESULTS.md`, `results/*` and a `PROJECT_STATUS.md`
  update.
- `git diff d6e0c7b HEAD` on the probe, runner and include file is empty.
  `git diff 600ec16 HEAD -- src examples docs package.json README.md CHANGELOG.md`
  is empty, so the evidence ran on the D4 integration source as the protocol
  requires (`PROTOCOL.md:10-11`).
- I recomputed all four `FREEZE.sha256` entries with LF normalization at HEAD,
  and all match. The original `d6e0c7b` `PROTOCOL.md` reproduces the original
  frozen hash `598411b4...`.
- The runner enforces the freeze (`run_public_p6.ps1:21-34`), the private P6
  payload hash and a clean tracked diff of the private evidence, before and
  after the probe. A recorded payload therefore implies that the run used the
  frozen harness.
- Caveat: commit timestamps are author-controlled. The freeze-hash check in
  the runner, not the timestamps, is the binding evidence. The prior LL/Q
  values in the D5 protocol were already known from private P6 by design,
  because D5 is a parity check and not a blind prediction.

### 2. Prespecified acceptance, checked exactly as written - PASS

`PROTOCOL.md:29-42`, compared item by item with `results/public_p6.txt`:

| Prespecified check | Payload | Result |
|---|---|---|
| all three `rc=0` | `RC 0 0 0` (line 5) | pass |
| valid Q and valid LL | `FIT_Q_LL_VALID` all nine fields 1 (line 6) | pass |
| best start index 1 (multiplier 0.1) | `BEST 1 0.1` (line 12) | pass |
| collapse counts 12/12/12 | line 9 | pass |
| max LL gap <= `5e-4` | `9.0097695647e-05` vs `5.0e-04` (line 10) | pass |
| LL within `1e-9` of the frozen private values | identical to all 17 printed digits (line 7 vs private payload line 6) | pass |
| Q sums within `1e-12` | identical to all 17 printed digits (line 8) | pass |
| status 5, `SCALE-CAUTION` | line 11 | pass |
| `startStable=1`, `anyScaleCaution=1` | line 13 | pass |
| private payload `b3383657...0d4` unchanged | recomputed here; matches | pass |

The probe's single `accept` flag (`probe_public_p6.e:36-44`) encodes every
item above. It also adds static-fit convergence and an exact tolerance
identity, which are stricter than the protocol and still pass. The payload's
`H`, multipliers and config lines are identical to the private P6 payload.
`RESULTS.md:9-24` reports these values faithfully and claims nothing beyond
them.

### 3. Time-bound correction (`cdabed7`) - no verdict change

See F2. The diff touches only `PROTOCOL.md` prose, its freeze hash and
`PROJECT_STATUS.md`. No executed file, cap value, threshold or prior value
changed. The corrected text matches the source unit definition. Because every
arm returned `rc=0` (neither cap code 2 nor 11), the time cap played no part
in any outcome.

### 4. Remaining D5 gate items - PASS

- Strict SSLib pin: the runner ran it before and after the probe
  (`run_public_p6.ps1:36-40`). I reran `scripts/verify_sslib_pin.ps1 -Strict`
  for this review, and it reports PASS at `a32885b`, v2.1.2, with 10 files
  verified.
- Full release gate: two out-of-repo records (gitignored `release_records/`,
  in the sibling `tvp-diagnostics-d5` worktree) both report `status: go`,
  `gitWorktreeClean: true`, version 0.5.0. They cover `f595274` (401 s) and
  `cdabed7` (398.5 s). The `cdabed7` artifact SHA-256 `8DB7C7D2...` matches
  the published GitHub asset digest in `PROJECT_STATUS.md:15-16`.
- I reran `scripts/verify_public_api.ps1` (56 procedures and 18 structs,
  PASS) and `tests/verify_package_manifest.ps1` (PASS).
- Not rerun: the live 3-fit anchor, the full source suite and the installed
  API tests. These were out of scope as long or installation-mutating runs.

### 5. Overclaim audit of the public 0.5.0 surface - PASS (F4 is wording only)

I checked the following surfaces: `CHANGELOG.md:7-35`; `README.md:378-391`;
`docs/USAGE_GUIDE.md:573-611`; `docs/FEATURE_SUPPORT_MATRIX.md:26`; the two
command pages; `docs/COMMAND_REFERENCE.md:67-68`; the cross-links in
`quaidsTVPFit.md`, `printQuaidsTVP.md` and `quaidsTVPControlCreate.md`; the
proc help in `src/quaidstvpfit.src:506-512,566-574`; and
`examples/14_tvp_aids_estimation.e:120-133` and `examples/README.md:71`.

- None of these surfaces claims global optimality, identification, a
  boundary test, Q standard errors or confidence intervals. All of them
  disclaim these, consistent with design section 1.
- The coexistence of `SCALE-CAUTION` and `startStable==1`, which is exactly
  what D5 demonstrated, is stated on every surface that describes the
  multi-start tier.
- The "Supported (scoped)" tier in the feature matrix describes the
  diagnostics' reporting semantics. The D3 unit and precedence tests, the D4
  `n1=2` installed reproduction and the D5 P6 anchor support it, and the row
  makes no convergence or performance claim.
- Example 14 runs only the cheap tier and says so. That is consistent with
  design section 6 and with the CHANGELOG.

### 6. Reproducibility from the repo - PASS with F3/F6

Everything needed is committed: the protocol, the probe, the runner, the
include chain using relative `../../../src` paths, the frozen private
payload, the `sslib.pin.json` pin and the `tests/gauss26_cfg_override`
config. Hashes reproduce once line endings are normalized. A reproducer still
needs licensed GAUSS 26 with CMLMT/TSMT and the pinned `sslib`, and about 40
minutes, as the protocol discloses.
