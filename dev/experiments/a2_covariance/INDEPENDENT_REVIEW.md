# A2 independent review: PR #36 (head `c9f3b63`)

Protocol `dev/AIDS_DIRECT_LM_COVARIANCE_PROTOCOL.md` v2.3 (frozen, `942f774`),
section 9 (PASS needs this review to have no unresolved blocking finding)
and section 13.2 (review checklist). Reviewer: an agent that wrote none of
the harness, the run or the analysis. Date 2026-12-25. Read-only: nothing
pushed, commented, labelled or merged.

**Result: no blocking finding. Two before-merge items and five nits;
nit 7 is from the section 6 addendum. The section 6 addendum checks P2
against sections 3 and 4 formula by formula and finds no deviation. The
analysis verdict PASS stands under section 9.**

## How it was checked

- A fresh detached checkout of `c9f3b63` (a new git worktree, no build
  products, no ignored files).
- The raw outputs in the author's run workspace
  `C:/Users/Owner/orca/workspaces/gauss-aids-model/danio/dev/experiments/a2_covariance/out/`
  (HEAD `c9f3b63`, clean tree). Read only. Nothing in that directory was
  written.
- GAUSS use was kept to one replication of about 1 s plus the 7 s runner
  preflight, because the endogeneity study is running on this machine.

## 1. Freeze integrity

| Check | Result |
| --- | --- |
| `make_freeze_manifest.py --verify` (A1, fresh checkout) | `MANIFEST OK (24 files)` |
| `sym_reissue_manifest.py verify` | OK, sidecar `85860db9...e71aa`, the digest the A1 manifest records |
| `a1_seeds.py --check seeds.csv` | `SEEDS OK (39450 rows)` |
| Pre-run manifest v1: git blob sha256 of `PRERUN_MANIFEST.json` at `748fe21` | `11603051cb8c586ff4ae416876534c5cab3cab57bf94c9b043a99b6e47c32b5c`, as stated. The blob is unchanged at `c9f3b63` (`2342491`). |
| `make_manifest.py --verify-prerun` (fresh checkout) | `PRERUN OK (version 1, 37 files)`; `git_head` recorded = `2cadd42` |
| Each of the 37 listed hashes against `git show 748fe21:` and `git show c9f3b63:` | 37/37 match at both commits |
| Files changed `748fe21..c9f3b63` | Only `CHANGELOG.md`, `MANIFEST.json`/`.sha256`, `RESULTS.md` and the `out/` accounting and analysis files. No hashed harness, analysis or P2 file changed after the pre-run manifest. |
| `MANIFEST.sha256` against `MANIFEST.json` | Matches under the stated rule (CRLF to LF, which is the git blob). A raw Windows-checkout `sha256sum` differs only through CRLF. |
| Final `MANIFEST.json` (1844 files, `source_commit` `748fe21`) against the run workspace | **1844/1844 hashes match, 0 missing.** No file under `out/` on disk is missing from the manifest, so there are no unlisted or dropped outputs. The committed copies in the fresh checkout match too. |

The order is right. `ce8484c` (rule-review record, 08:35) is followed by
the dev run (first job 08:44, last 09:24), then `2cadd42` (dev record,
09:25:12), then `748fe21` (pre-run manifest, 09:25:19), then the first
confirmatory job (09:25:48). The freeze comes before every confirmatory
output, and the pre-run manifest was committed before step 5.

`a2_analyze.py` changed after PR #29 only in `ce8484c`, which comes
**before** the pre-run manifest. The change adds the `INTERIM_RULE_REVIEW`
string and prints it in `results.json`, `interim.json` and `tables.md`.
It changes no computation, threshold or rule. This is allowed by
section 10.1 step 4: the pre-run manifest freezes the analysis "after
A2-dev and every fix it led to".

## 2. Verdict computation

- I reran `python -I a2_analyze.py --mode conf --det` from the fresh
  checkout on the raw outputs, writing to a scratch directory. The new
  `results.json` and `tables.md` are **byte-identical** (after CRLF
  normalization) to the committed `out/conf/analysis/` copies. Verdict
  **PASS**, `integrity_log` empty, determinism `n_reruns` 12 with no
  differences.
- I also recounted the gates independently, with my own script on the
  13.1 CSV export. It does not use `a2_analyze.py`'s coverage code. It
  checks: SW_HC, or SW_CR on k = 8; the interval `est ± 1.959964·SE`; a
  miss when `ok ≠ 1` or the binding flag ≠ 1; a miss for one target when
  that target's SE is not finite or not positive; integer bounds. The
  result for k = 1..8, S/E sums, per-target min/max and unavailability, equals the
  RESULTS.md table exactly, for example k = 8: S 32974, E 51665,
  924/956, 923/959, 0. C1, C2 and C3 hold in both families on every
  binding design. The same script confirmed:
  - r = 1..R_k complete with no duplicates (R = 1000, or 500 on k = 10);
  - every `dataSeed` = 91,000,000 + 10,000k + r and every `wbSeed` =
    92,000,000 + 10,000k + r;
  - truth is constant within each design;
  - `swAvailable` equals `swAvailCR` on k = 8 and `swAvailHC` elsewhere
    (section 3.7);
  - `mode` is conf throughout.
- Code against the protocol (`a2_analyze.py`, `a2_lib.py` constants).
  Everything matches:
  - C1 is [930, 970] permille × K × R, C2 is [900, 990] × R, and C3 is
    at most 20 permille × R, all inclusive and in integers (section 9);
  - families S = targets 1-35 and E = targets 36-90 (sections 7.1-7.2);
  - SW only; the CR form on D22 for both the gate and C3 (sections 3.5
    and 9);
  - miss rules as section 7.3: replication-level misses count in C3;
    target-level SE misses are listed and stay out of C3;
  - binding k = 1..8; k = 9 and 10 are never gated;
  - WB rules as section 5.2: `ok = 0` is a miss with no WB attempt; a
    failed WB fit is dropped from the quantile pool only; numpy linear
    quantiles; UNRELIABLE above 5%;
  - PB rules: ranks `ceil(0.025(B+1))` and `floor(0.975(B+1))`; no
    interval when more than 10 replicates failed;
  - check agreement as section 5.4: SE-ratio band [0.8, 1.25];
  - verdicts from the closed set; PASS only with I1 present and passing
    and the caller RNG unchanged.

  `test_a2_analyze.py`: 48 tests, OK.
- I1 independently. From the fresh checkout, I rendered the frozen
  `a2_block.template.e` for det, k = 2, r = 1, and ran it in a new
  tgauss process (0.43 s). The runner's own det mode correctly refused
  with `A2 ORDER` because the fresh tree has no conf data. The row equals
  the confirmatory k = 2 r = 1 row on every compared field (`bit_identical`:
  no difference), with the caller RNG unchanged and covImpl 1. Only the
  excluded `wallMvp` differs (0.292 s against 0.366 s).

## 3. Run order, interim look, dev record, nothing rerun or dropped

- `out/conf/runlog.csv` has 415 jobs, all `DONE`. The order is k1 main
  b1..b20, PB k1 r1..25, k2 main, PB k2 r1..100, k3 main, PB k3
  r1..100, then k4..k10 main (20 blocks each, 10 on k = 10). Each unit
  appears exactly once, so no job was rerun. There is no SKIP, ABORT or
  TIMEOUT. `aborts.csv` and `integrity.csv` are empty. `partial/` and
  `iso/` are empty, so there was no resume and no isolated rerun.
  `det/runlog.csv` has the 12 section 10.2 reruns (k1 r1, r500, r1000;
  r1 of k2..k10), run after the last conf job.
- Interim look: `interim.json` (09:29:02) was written after k1 b1
  (09:28:56) and before k1 b2 started. It holds availability, integrity
  and runtime only, with no coverage. 41.5 × 3.7424 / 12.3 = 12.63 h,
  against the 72 h cap, so the run was feasible. The threshold works out
  to 72 × 12.3 / 41.5 = 21.34 s. The rule's acceptance (`ce8484c`) comes
  before the pre-run manifest and the run. There was one look only.
- Runtime: `budget.json` gives 16.19 h elapsed and 16.06 h summed. No fit
  was over 900 s. The k9 r497 wrap does not hide one, because its true
  value is about 4.35 s.
- Dev (`A2_DEV_RECORD.md`):
  - `dev/runlog.csv` has 10 blocks and 5 PB jobs, all DONE;
  - `dev/partial/` holds the two stopped b1 files and the stopped
    segment, as the record describes;
  - dev integrity and aborts files are empty;
  - there was no fix, which is consistent with A2-dev being followed
    directly by the pre-run manifest.

  The record matches the artefacts.
- Machine rule 10.4: the run touched no file under `C:\gauss26\pkgs`
  (everything is `#include`d). There was one tgauss process at a time,
  since the jobs are strictly sequential in the runlog.

## 4. Items published as is

- **Bootstrap disagreement on k = 10.** Section 5.4 says agreement "is
  published next to the gate result and never changes it". Section 9
  lists WB coverage and the descriptive designs (k = 9, 10) under
  "reported, never gated", and section 2.2 item 7 says the bootstrap is
  never gated. `check_agrees` feeds nothing into `gates` or `verdict`. I
  confirmed the numbers. WB basic on k = 10 meets C1 in both families.
  It fails C2 on S only: `beta_1` is 447 of 500, against a floor of 450.
  Percentile is `beta_1` 448 of 500. It is correctly descriptive.
- **k9 r497 `wallMvp = -86395.648`.** -86395.648 + 86400 = 4.352 s,
  consistent with a GAUSS `hsec` midnight wrap. k9 b10 is the only block
  that crosses midnight, and r497 is the only negative wall time in any
  design. `wallMvp` is in `a2_lib.EXCLUDED` (it is never in
  `bit_identical`, I1 or resume). It is used only in `runtime()`, which
  is descriptive (the table mean and the over-900 s list), and never in
  `gates`, `verdict`, `interim` (which uses `runlog.csv` seconds) or
  `runtime_cap` (which uses `budget.json` timestamps). So it is excluded
  from every gated quantity.

## 5. CHANGELOG and README wording

The CHANGELOG entry and the README change state the results as they are:
16.2 h, no integrity failure or abort, I1 on 12 reruns, PASS subject to
the review, no `src/` change. RESULTS.md does not write the section 2.1
sentence and makes no claim beyond section 2. The k = 9 and k = 10
results and the bootstrap are labelled descriptive. No overclaim found.

## 6. P2 against protocol sections 3 and 4, formula by formula (addendum)

This addendum was added at the coordinator's request on 2026-12-25. It is
a reading task, with no GAUSS run.

**What was read.** These are the blobs at `c9f3b63`:
- `dev/prototypes/aids_direct_lm/quaidsdirectcov.src` (`d58c7fd`). Its
  only commit is `a0a2797` (PR #30), and the pre-run manifest hashes it.
- The frozen helpers it calls: `_quaidsDirectSymIndex`,
  `_quaidsDirectSymProj` and `_quaidsDirectSymJacobian` in
  `quaidsdirectsym.src`.
- The reviewer's independent replica,
  `cov_reference/independent/p2_independent_replica.py` (`b587ec5`).
- The harness call `_a2Cov` in `a2_interfaces.src`.

The protocol text is v2.3. According to its section 16, v2.2 and v2.3
changed only P2 check tolerances and the Z-check route, never a formula.
So the replica, which was written from v2.1, is still a replica of the
frozen formulas.

| Protocol | `quaidsdirectcov.src` | Replica | Agrees |
| --- | --- | --- | --- |
| 3.1 `θ`: `vec(bRaw) = Tθ`, `T = design(idx)`, `kS = (ng−n1)n1 + n1(n1+1)/2` | `tm = design(_quaidsDirectSymIndex(ng, n1))`. `θ = _quaidsDirectSymProj(vec(bRaw))`, with a hard stop unless `tm·θ == vec(bRaw)` exactly. In `idx`, the free block starts at `m0 = (ng−n1)n1`. | Own `free_index`, then the same identity asserted with `rtol = atol = 0` | yes |
| 3.1 First stage: `z_t = [intcptFull, prices with cols 1..n1 relative to good n, instr]`, `û = mOut.u`, Z check by the same normal-equations route | `_quaidsSymCovFirstStage`: col n is left absolute (as `quaidsiv.src` does); `moment()`; `invpd`. `u = mOut.u`. `uMaxDiff` is returned, and the proc refuses above 1e-8; the test bound of 1e-12 is in the P2 test. | `Z = [C, R, p_n, z]`, `solve`, zcheck (INFO route) | yes |
| 3.1 `e_t = w_t[1:n1] − f_t(θ, π)`, translog index in the same `θ`, `alpha0 = 0`, `u` linear with row `ρ`; `Σ̂ = ê'ê/T`; objective `−ln det Σ̂` | `ehat` from the frozen `_quaidsDirectResid`. `alpha0 = 0` is enforced by a guard. `ρ = bRaw[ng, .]'` (the u row). `Σ̂ = ehat'ehat/T`. `−ln det Σ̂` must reproduce `mOut.crit` to 1e-8, otherwise the proc refuses. | Index `a = p_n + Σ α_i(t) r_i + ½ r'Γr`, `F = α(t) + rΓ + lx β' + u ρ'` | yes |
| 3.2 `g_t = J_t'Σ̂⁻¹e_t`, `h_t = z_t(x_t − z_t'π)`; `Σ̂` held fixed | `gmat` row t = `Σ_i (ê_tΣ̂⁻¹)_i J_{i,t}`; `hmat = z.*u`; `Σ̂` is computed once | `einsum("tik,ij,tj")`, `h = Z·u` | yes |
| 3.3 `A = (1/T)Σ J'Σ̂⁻¹J` (GN), `C = (1/T)Σ J'Σ̂⁻¹ρ̂ z_t'`, `Q = Z'Z/T` | `_quaidsSymCovPieces`: `a = Σ_ij σ^{ij} J_i'J_j / T`, symmetrized `.5(a+a')` (rounding only); `c = (Σ_i (Σ̂⁻¹ρ)_i J_i)'Z / T`; `qzz = Z'Z/T` | The same, analytic `J` | yes |
| 3.4 `ψ_t = A⁻¹(ĝ_t + C Q⁻¹ ĥ_t)`, `V_SW = c_HC (1/T²) Σ ψψ'`, `c_HC = T/(T−ng)` | `psiSW = (gmat + hmat·(Q⁻¹C'))·A⁻¹` (row form of the same, with `A` and `Q` symmetric); `vSW = cHC·ψ'ψ/T²`; `cHC = T/(T−ng)` | Newey-McFadden 6.1 form, cross-checked against the inverse of the block-triangular stacked Jacobian `[[−A, C], [0, −Q]]` (1.4e-12 and 1.4e-15 rel.) | yes |
| 3.5 `V_SW,CR = c_CR (1/T²) Σ_g (Σ_{t∈g}ψ_t)(...)'`, `c_CR = G/(G−1)·(T−1)/(T−ng)` | `_quaidsSymCovMeat` sums by cluster through the indicator matrix; `cCR` as stated; G = `rows(unique(clusterId))` | The same | yes |
| 3.6 `vec(bFull) = M T θ + m0`, `V_full = M T V T' M'`, nothing projected | `mm`, `m0` built by pushing unit `bRaw` vectors through the frozen `_quaidsDirectFull` (`reshape(ev, n1, ng)'`, the CLAUDE.md inverse of `vec`); `fmap = mm·tm`; `vFullSW = fmap·V·fmap'`; `bFullErr` reported | Its own `full_map` (adding-up column, homogeneity row, constant 1 in `m0`) | yes |
| 3.7 `J`: frozen central differences, `h = 1e-6`, in `θ_s = θ./scaleSym`, residual sign, mapped once `J_θ = J_s·diag(1./scaleSym)` | `_quaidsDirectSymJacobian(θ./scaleSym, 1e-6, …)./scaleSym'`. The frozen proc is central (`(resid(+h) − resid(−h))/2h`) and stacks rows by equation (`vec` of T × n1), which is the layout `_quaidsSymCovPieces` reads. Mapped once; no other transform. | Analytic `∂f/∂θ` (fitted sign) | yes |
| 3.7 Sign of the residual Jacobian cancels | With `J_r = −J_f`: `g` and `C` both flip, `A` does not, so `ψ_code = −ψ_f` and every `ψψ'`, cluster meat and `V` is unchanged. I re-derived the expansion `θ̂ − θ ≈ A⁻¹(ḡ + C Q⁻¹ h̄)` from `0 = ḡ − A(θ̂−θ) + C(π̂−π)` and `π̂ − π = Q⁻¹h̄`, and the protocol's sign is correct. | n/a | yes |
| 3.7 `invpd` under `trap 1` for `A` and `Q`; failure, a non-finite `V` or a negative diagonal sets that form's flag to 0; no fallback | `_quaidsSymCovInv` (trap, missing on failure or non-finite inverse) for `A`, `Q` and also `Σ̂`; `_quaidsSymCovValid` (missing, non-finite, `min diag < 0`); `swAvailable = swAvailCR` when clustered, else `swAvailHC` | n/a | yes. Also inverting `Σ̂` under trap is stricter than the protocol, and it never fired in A2 (0 unavailable). |
| 4 NV: `c_HC (1/T²) Σ (A⁻¹ĝ)(A⁻¹ĝ)'`, cluster form on D22 | `psiNV = gmat·A⁻¹`, `cHC` / `cCR` | The same | yes |
| 4 IG: `(1/T)A⁻¹` | `aInvS/nobs` | `Ai/T` | yes |
| 4 H1: per-equation OLS bread `X'X`, `X = [intcptFull, rel. prices, lx(θ̂), û]`, HC1 meat with `k = ng` (CR1 on D22), symmetry not imposed, `P V P'` with `P` the projection of `_quaidsDirectSymProj` | `_quaidsSymCovH1`: `X` as stated, with `lx` from the frozen index form; residuals from the frozen `_quaidsDirectResid` at `bRaw`; `(I ⊗ (X'X)⁻¹)·c·Infl'Infl·(I ⊗ (X'X)⁻¹)`, `c = G/(G−1)(T−1)/(T−k)` (with G = T this is `T/(T−k)`, HC1); `P = tm'./sumc(tm)`, which is exactly `_quaidsDirectSymProj`'s `(T'v)./sumc(T)` | Kronecker bread, `c` as stated, `Pm = Tm'/colsum` | yes |
| 7.2 / 3.7 Elasticities at P0 and delta-method SEs with the analytic gradient (reviewed with section 3, because SE_E is gated) | `w = α + β·lnx0`; `η = 1 + β/w`; `ε_ij = −δ_ij + (γ_ij − β_iα_j)/w_i` (`ga'`, `./wv` by row); `ε^c = ε + η w'`; row-major `tau`. I re-derived the gradient term by term: `∂η_i/∂α_i`, `∂η_i/∂β_i`; `∂ε_ij/∂γ_ij = 1/w_i`, `/∂β_i = −α_j/w_i − N_ij·lnx0/w_i²`, `/∂α_j = −β_i/w_i`, `/∂α_i = −N_ij/w_i²` (accumulated, so `j = i` is correct); `∇ε^c_ij = ∇ε_ij + w_j∇η_i + η_i∇w_j`. `vec(bFull)` positions (`(i−1)·nR + nIntFull + j` for `γ_ij`) match the layout. | Independent analytic gradient, FD-checked (max 9.8e-8 / 1.5e-10) | yes |
| A2 use of P2 output | `_a2Cov` passes `cid` (k = 8 only) and `mu` (lnx0). It stops if P2's `swAvailable` disagrees with the harness-derived binding flag. The 35 S targets are picked from `seFull` at `vec(bFull)` index `(j−1)·9 + r` (rows 1 alpha, 2 d, 3..7 gamma upper triangle, 8 beta, 9 rho; 9 = ng + 1), and the 55 E targets are `seElas` in the same row-major order | n/a | yes |

**Numerical cross-check (Python only).** I reran the reviewer replica on
the committed `cov_input_*` files and `compare_to_gauss.py` against the
committed GAUSS output `independent/gauss_out/`:
- the regenerated `out_*.npz` are identical (max difference 0) to the
  committed ones;
- on Blanciforti86 (T = 32) every V meets the protocol's test (1) bound,
  `‖V_py − V_gauss‖_F ≤ 1e-6·‖V_gauss‖_F` (worst 3.3e-8), and every SE of
  `bFull` and of the elasticities meets `rtol = 1e-6`, `atol = 1e-12`
  (worst/bound 0.035);
- on the D01 draw (T = 3000) the worst V is 1.2e-9 relative, the SE
  worst/bound is 0.000, and elasticity values agree to 1e-16;
- H1 agrees to about 1e-12.

The entrywise mixed ratio for V on Blanciforti86 exceeds 1 (up to 4.97,
on the CR forms). The protocol does not gate this, since it bounds V in
Frobenius norm. It is the expected rounding floor of the frozen
`h = 1e-6` Jacobian at T = 32 (section 3.7, v2.2).

**Conclusion.** P2 implements sections 3 and 4, and the section 7.2
gradient that the E-family SEs use, formula by formula. I found no
deviation in any formula, constant, layout or availability rule.

## Findings

### Blocking

None.

### Before merge

1. **The dev coverage numbers are not published, as section 10.1 step 3
   requires.** Step 3 says A2-dev's "coverage numbers are published in A2
   as development data, labelled as such". RESULTS.md and
   `A2_DEV_RECORD.md` say they are, in `out/dev/analysis/`. But the
   committed `out/dev/analysis/results.json` has
   `"coverage_reported": false`, and `tables.md` says "Coverage
   withheld". I reproduced the committed files byte for byte with
   `--mode dev` *without* `--dev-closed`. With `--dev-closed`,
   `a2_analyze.py` does produce the dev coverage tables, labelled
   `NOT A STUDY RESULT (dev)`; for example k = 1 SW_HC S is 1643/1750.
   Fix this in one of two ways:
   - publish the `--dev-closed` output, for example in a separate
     `out/dev/analysis_closed/` directory so that the hashed files stay
     as they are, and rerun `make_manifest.py --final`;
   - or correct the RESULTS.md and A2_DEV_RECORD wording and record the
     deviation.

   Either way no study input changes. This does not affect the
   confirmatory verdict.
2. **Record the review outcome before merge.** Section 13.2 names the
   review file `INDEPENDENT_REVIEW.md`. Commit this file, or its
   equivalent, and update RESULTS.md, the CHANGELOG and the PR body: they
   currently say "PASS, pending the A2 independent review ... has not
   been held yet". With no blocking finding, the verdict is final PASS
   under section 9. Section 2.1 may then be written, and only in its
   exact wording.

### Nits

3. **The k = 10 wording.** RESULTS.md says WB basic "misses the C1+C2
   bands". It meets C1 in both families and misses C2 on S only
   (`beta_1` 447/500). Say so.
4. **Evidence for the stopped preflight launch.** `run_a2.ps1` overwrites
   `out/conf/logs/preflight.log` on every invocation. The surviving copy
   is from the k = 10 launch at 00:47, so the stopped confirmatory launch
   left no artefact. The runlog shows no extra or duplicate job, which is
   consistent with "no output was affected". The claim rests on the
   operator's note alone. The harness is frozen, so a note in RESULTS is
   enough.
5. **`test_make_manifest.py` now fails, but only because the real
   manifest is committed.** At `c9f3b63`,
   `test_verify_requires_commit_and_current_a1_digest` fails
   (`AssertionError: 0 != 1`). It passes at `2cadd42`. The cause is that
   the test expects `--verify-prerun` to report "not committed", and
   `committed()` now finds the real, committed `PRERUN_MANIFEST.json` at
   the same relative path. The test depends on the environment. The code
   under test is fine. The file is hashed in the pre-run manifest, so
   leave it unchanged. Record this in the README so a later run is not
   read as a regression. It is not in `run_source_tests.ps1` or CI.
6. **The interim rule's acceptance.** The P3 re-review's acceptance
   exists only as the `INTERIM_RULE_REVIEW` string and the commit message
   of `ce8484c`. The re-review itself is not linked from the repository.
   Add a pointer to it (PR, comment or file).

7. **P2 comparison tooling (pre-existing, PR #30, not A2).**
   `cov_reference/independent/compare_to_gauss.py` stops with
   `FileNotFoundError` on its last step for the D01 draw. It reads
   `gauss_out/d01s5_jac.csv`, and that file was never committed. Only
   the Blanciforti Jacobian is in `gauss_out/`. All of its V, SE and
   elasticity comparisons for both datasets print before the error.
   `jac_check.py` takes positional arguments that the README does not
   document. The in-GAUSS test (1), which reads
   `cov_independent_*.csv`, is not affected. These files are hashed in
   the pre-run manifest, so leave them as they are. Fix this only in a
   later P2 revision, if one is ever made.

### Scope note

Section 13.2's check that "P2 matches section 3-section 4 formula by
formula" was first carried over from the P2 review. It has now been done
in this review (section 6 above): no blocking or before-merge finding,
and one pre-existing tooling nit (7).

Round-1 verdict (at `c9f3b63`): NOT READY. Superseded by round 2 below.

## Round 2: head `08008e0`

This round reviews one new commit after `c9f3b63`: `08008e0`, "A2 review
fixes for PR #36 (before-merge item 1, nits 3-6)". I checked it on a
fresh detached checkout of `08008e0`. No GAUSS was run.

**What changed since `c9f3b63`.** Six files changed (`git diff --stat`):
- `A2_DEV_RECORD.md`: +4 lines;
- `RESULTS.md`;
- `MANIFEST.json` and `MANIFEST.sha256`;
- new: `out/dev/analysis_closed/{results.json,tables.md}`.

Nothing else changed. No harness, analysis, P2, protocol or confirmatory
output file changed.

**Manifests.**

| Check | Result |
| --- | --- |
| `make_freeze_manifest.py --verify` (A1) | `MANIFEST OK (24 files)` |
| `make_manifest.py --verify-prerun` | `PRERUN OK (version 1, 37 files)` |
| `sym_reissue_manifest.py verify` | OK, sidecar `85860db9...e71aa` |
| `MANIFEST.sha256` against the git blob of `MANIFEST.json` | `44dcd40e...f6e41a23`, matching |
| New `MANIFEST.json` (1846 files) against the danio raw outputs (danio HEAD `08008e0`, clean tree) | 1846/1846 match, 0 missing. The committed copies in the fresh checkout match too. No file under `out/` on disk is unlisted. |
| New manifest against the round-1 manifest, file by file | None removed. Added: exactly the two `analysis_closed` files. Changed: only `RESULTS.md`. All 1805 round-1 output hashes are unchanged, so no raw output was touched. `source_commit` now records `c9f3b63`, the commit the run's outputs were analysed at, which is correct for a re-issue of `--final`. |

**Before-merge item 1 (dev coverage): closed.**
- I reran `a2_analyze.py --mode dev --dev-closed` from the fresh checkout
  on the danio raw outputs. It reproduces the committed
  `out/dev/analysis_closed/results.json` and `tables.md` byte for byte.
- Both files carry the verdict `NOT A STUDY RESULT (dev)`, as section
  10.1 step 3 requires ("labelled as such").
- `out/dev/analysis/` is kept unchanged and is explained in RESULTS.md
  and A2_DEV_RECORD.md.

Publishing the dev numbers after the confirmatory run is what step 3
asks for ("published in A2"). It does not touch any confirmatory input
or gate.

**Nits.**
- **Nit 3: closed.** RESULTS.md now says that WB basic on k = 10 meets
  C1 in both families and C2 on E, and misses C2 on S at `beta_1`
  447/500 (percentile 448/500). This matches `results.json`.
- **Nit 4: closed.** RESULTS.md states that the stopped launch left no
  artefact because `preflight.log` is overwritten on every invocation.
  It also gives the runlog counts: 190 main jobs (9 x 20 + 10) and 225
  PB jobs, each unit once and all DONE. These match my round-1 count.
- **Nit 5: closed.** The `test_make_manifest.py` note is in RESULTS.md
  ("Notes for later readers"). It is accurate: the test passes at
  `2cadd42`, fails from `748fe21` on, and is not in
  `run_source_tests.ps1` or CI.
- **Nit 6: closed.** RESULTS.md names the P3 re-review of PR #29 at head
  `153d542` as the source of the interim-rule acceptance. `153d542`
  exists and is one of PR #29's commits ("review P3 fixes (findings
  1-18), P2 swapped in"). PR #29 was squash-merged as `544bade`, so the
  commit is in PR #29's history but is not an ancestor of master. That
  is consistent.
- **Nit 7** (P2 tooling, pre-existing): left as is, as recommended,
  because those files are hashed.

**The deviation (nit 5 and 6 notes in RESULTS.md, not the README) is
acceptable.** The harness `README.md` is one of the 37 files in the
pre-run manifest. Under section 10.1 step 4, nothing it lists changes
afterwards except under the section 10.2 integrity-fix rule, and editing
it would break `--verify-prerun`. RESULTS.md is the protocol's results
document (section 13.2) and is hashed by the final manifest, which was
re-issued. It is the right place.

**Remaining.** Before-merge item 2 only:
1. Commit this review (protocol 13.2 names it `INDEPENDENT_REVIEW.md`).
2. Then change the "pending the A2 independent review" wording in
   RESULTS.md, the CHANGELOG and the PR body to a final PASS, citing
   this review.
3. Then rerun `make_manifest.py --final`, because RESULTS.md is hashed.

Section 2.1 may then be written in its exact wording, and in no wider
form. No new finding in round 2.

**Verdict: MERGE**, once before-merge item 2 is done: commit this review
and change the wording to a final PASS. There is no unresolved blocking
finding, so the A2 verdict is PASS under protocol section 9.
