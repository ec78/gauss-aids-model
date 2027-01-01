# Stage A: GAUSS run and S1-S10 check

Branch `ec78/stage-a-docs-correctness`, run at `48aa8a5` (2026-12-31),
GAUSS 26.1.4. This records the GAUSS runs that Stage A (docs correctness)
and owner decision O16 (`"Stone QUAIDS"` label, `dev/ROADMAP.md` O16)
were waiting for, and the check of the statements S1-S10 in
[REPORT.md](REPORT.md) ("Statements to verify with a GAUSS run").

## Setup

GAUSS ran against a private package copy, never `C:\gauss26\pkgs`:

- `C:\gauss26\pkgs` copied to `C:\tmp\o16_gauss\pkgs`. Its `.lcg`
  catalogs were rewritten to the private paths (they hold absolute
  `c:/gauss26/pkgs/...` paths), and the branch's `src/quaids.src` and
  `src/quaidsscenario.src` were copied into the private `quaids/src`, so
  `library quaids;` loads the branch code. These are the only two files
  that differ from the installed 0.7.0.
- `GAUSS26_CFG` pointed at a private `gauss.cfg` (a copy of
  `tests/gauss26_cfg_override/gauss.cfg` with `PACKAGEDIR` set to the
  private copy). GAUSS does not expand the `$(PACKAGEDIR)\*\src` and
  `\*\lib` wildcards for a non-default `PACKAGEDIR`, so the private file
  lists every package directory explicitly (tsmt first, as in the
  override).
- The suites ran in a detached scratch worktree of `48aa8a5` whose
  `tests/gauss26_cfg_override/gauss.cfg` was replaced by the private one,
  so the sslib tests (which set their own `GAUSS26_CFG`) also used the
  private copy. One GAUSS process at a time; the `C:\gauss27` jobs on the
  machine were left alone.

## Results

| Run | Result |
| --- | --- |
| `tests/quaids_model_label_test.e` | ALL 19 CHECKS PASSED |
| `tests/run_source_tests.ps1` (full: manifest, public API, docs checks, sslib pin, every test and guard, G0 IV golden incl. the print golden) | PASS: 153 GAUSS jobs, 2081 PASS lines, 0 FAIL, no timeout; G0 IV GOLDEN TEST: ALL 6 CHECKS PASSED (print golden identical) |
| `tests/run_examples_smoke.ps1` for 14 (the only example changed by Stage A) and 03, 06, 12 (for S3, S6) | PASS (4 examples); 14 prints `Static LA-AIDS fit converged: 1` |
| Example 06 after the S6 wording fix below | PASS (1 example) |

Nothing on the branch broke a test; no `src/` change was needed.

## S1-S10

The scripts are in [stage_a_checks/](stage_a_checks/); run each from that
directory with `tgauss -b -x sN.e` (they use `library quaids;`, so they
need a package that carries the branch's two src files, as above). All use
`quaidsExampleData(3000, 204)` unless noted.

| | Statement | Outcome | Evidence |
| --- | --- | --- | --- |
| S1 | `linear = 0, maxiter = 1` adds a `lambda` row, now labelled `"Stone QUAIDS"` | **Confirmed** | `s1.e`, the USAGE_GUIDE VAT walkthrough as written (`linear = 1, maxiter = 1`): `LA-AIDS`, `rows(bestB) = 9`, incidence `LA-AIDS`/Stable. The 0.7.0 form (`maxiter = 1` only): `Stone QUAIDS`, `rows(bestB) = 10`, incidence `Stone QUAIDS`/Experimental. Side note: on this synthetic dataset 2999 of 3000 households are invalid (reason 3, fitted shares outside [0,1]; see S3), so most incidence cells are missing. The snippet runs; that is a dataset property, not a docs error. |
| S2 | No working way to name goods via `aCtl.othnam` | **Confirmed** | `s2a.e` (`$|` vector), `s2b.e` (`0$+` of it), `s2d.e` (`0$+"Z"$+ftocv(...)`): `G0071 : Type mismatch` on the assignment. `s2c.e` (one string): accepted, then `G0053 : Illegal index` at `quaids.src` line 191. Docs fixed: the `othnam` row in `quaidsControlCreate.md`. |
| S3 | Examples 03 and 12 report negative shares and fail preflight | **Confirmed** | Smoke output: example 03 `negativeShareCount: 7468 of 15000 cells`, `pOut.ok: 0`; example 12 `ok: 0 warnings: 1`. Example 03 already says so; no change. |
| S4 | `ptFromQuaids.md`'s example works under `library` only | **Not confirmed (statement false)** | `s4.e` (the page example as written): `'ptFromQuaids' : QUAIDS not installed.`, then `G0168`. `s4b.e` (with `#include quaids.sdf` after the `library` line, as README, USAGE_GUIDE and `public-api.json`'s `setup` already say): table exported, `ptModelFromQuaids` works. Docs fixed: both page examples and the `ptFromQuaids` Remarks. |
| S5 | `ptFromQuaids` on an exogenous fit fails or mislabels | **Confirmed (fails)** | `s5.e`: exogenous fit has `nu = 0`, `rows(bestB) = 8`, but `qOut.unam` is a one-row blank name, so `ptModelSetNames: termNames must contain 8 labels.` `s5b.e`: the IV fit on the same data exports. Docs fixed: `ptFromQuaids` Remarks say exogenous mode stops with this error. |
| S6 | Example 06's negative CV comes from a negative fitted Housing share, not an NSD failure | **Confirmed, with a qualification** | `s6.e`: CV/EV for +10% and +25% Housing are -5.19/-5.56 and -11.99/-14.20; fitted Housing share at the mean is -0.757 (observed mean -0.252); first-order `x*w*dlnp` gives -5.22 and -12.23, matching the sign and size. The Slutzky matrix at the mean is also not NSD (eigenvalues -2.73, -1.53, 0, 2.19, 27.12), but the sign of CV follows the share. Example 06 text fixed. |
| S7 | Example 14's static fit was iterated AIDS | **Confirmed (on master); fixed on the branch** | `s7.e` on example 14's data: master's settings (`linear = 1`, default `maxiter = 50`) give `AIDS`, 10 iterations; the branch's (`maxiter = 1`) give `LA-AIDS`, 0 iterations. |
| S8 | `quaidsRobustFit` without `weight=` on a weighted fit differs silently | **Confirmed** | `s8.e`: robust SEs differ by up to 12.9% between the weighted and unweighted calls; no message. Docs fixed: `quaidsRobustFit.md` `weight` parameter. |
| S9 | `quaidsFit` with `rows(totexp) /= rows(w)` gives a raw GAUSS error | **Confirmed** | `s9.e`: `G0047 : Rows don't match` in `_quaidsIVFirstStage` (`quaidsiv.src` line 45). The TROUBLESHOOTING row ("raw GAUSS shape error", run `quaidsPreflight`) already matches; no change. |
| S10 | LA-AIDS coefficients change with a per-observation Stone index | **Confirmed** | `s10.e`, exogenous LA-AIDS, `homogenous = 0`: `qOut.b` equals a hand OLS with the mean-share Stone index to 6.8e-14; with the per-observation index the coefficients move by up to 1.60 (beta by up to 122%). The Stage A methodology note (D5) is right. |

## Further changes (docs and example text only)

- `docs/command-reference/ptFromQuaids.md`, `ptModelFromQuaids.md`:
  `#include quaids.sdf` in the examples; Remarks give the order and the
  failure without it, and the exogenous-mode failure (S4, S5).
- `docs/command-reference/quaidsControlCreate.md`: `othnam` is not usable
  yet (S2).
- `docs/command-reference/quaidsRobustFit.md`: `weight` is not checked
  against `qOut.weighted` (S8).
- `examples/06_welfare_analysis.e`: printed explanation of the negative CV
  (S6).
- CHANGELOG "Unreleased" Documentation entry.

None of these files is covered by a freeze manifest. The API fixes the
findings propose (U3, U4, U8, U13) are Stage C/D work and are not made here.
