# A2 swap-in record (P2 landed)

The harness calls the prerequisites only through `a2_interfaces.src`
(included by `a2_includes.inc`). P2, the sandwich covariance
`_quaidsSymMvpCov` in `dev/prototypes/aids_direct_lm/quaidsdirectcov.src`,
merged to master as `a0a2797` (PR #30). It was swapped in on the PR #29
branch by the steps below. No stand-in remains: `grep A2_STANDIN` finds
nothing in the harness sources. `_a2CovImpl()` and `_a2DGPImpl()` both
return 1.

## How a stand-in is refused (review P3 finding 3)

A stand-in is refused at four layers. Each layer checks the value of
`_a2CovImpl()`, not only the marker:

- **Job**: both templates call `_a2GuardImpl(mode)` (`a2_lib.src`) first,
  before the seed guard and before any data. Outside smoke, a job with
  `_a2CovImpl() /= 1` or `_a2DGPImpl() /= 1` stops with
  `A2 SEED GUARD: stand-in covariance or DGP ...`, and the runner records
  that as an integrity failure. `test_runner_smoke.ps1` scenario
  `implguard` tests this on the real block template.
- **Runner**: `run_a2.ps1` refuses every study mode (dev, conf, det, rev,
  detrev) while an `A2_STANDIN` marker remains. It also refuses them while
  `a2_lib.py --cov-impl-check` finds that `_a2CovImpl()` does not return 1.
- **Pre-run manifest**: `make_manifest.py --prerun` refuses to write under
  the same two conditions.
- **Analysis**: `a2_analyze.py` refuses `covImpl = 0` or `dgpImpl = 0` rows
  outside smoke.

## DGP catalogue: nothing to swap

`tests/quaidsdgp.src` (PR #21, merged to master as 55dd33e) is the real
catalogue, including D21 HET-AIDS and D22 CLUSTER-AIDS. `a2_preflight.e`
checks all ten designs against it: the `_quaidsDirectFull` layout mapping,
the catalogue elasticities, the elasticity identities and the share bounds.

## P2 sandwich covariance: the steps applied

P2's entry point at `a0a2797`:

    proc (struct _quaidsSymCovOut) = _quaidsSymMvpCov(struct _quaidsSymMvpOut mOut,
        w, intcpt, prices, totexp, instr, struct quaidsControl aCtl, clusterId, lnx0=1);

It returns `swAvailHC`, `swAvailCR` and `swAvailable`. It also returns
`seFull`, a `((ng+1)*n) x 7` matrix of standard errors of `vec(bFull)`,
column-major, with 9 rows by 5 columns here. The last field used is
`seElas`, a `55 x 7` matrix holding eta, then eps row-major, then epsc
row-major. Both matrices use the same column order as the harness: SW_HC,
SW_CR, NV_HC, NV_CR, IG, H1_HC1, H1_CR1.

1. **`a2_includes.inc`**: after `quaids.src` and the direct-LM prototype
   files, it now includes:

       #include ../../../src/quaidsrobust.src;
       #include ../../prototypes/aids_direct_lm/quaidsdirectcov.src;

2. **`a2_interfaces.src`, `_a2CovImpl()`**: `retp(1);`, with no marker.
3. **`a2_interfaces.src`, `_a2Cov()`**: calls
   `cOut = _quaidsSymMvpCov(mOut, w, intcpt, prices, totexp, instr, aCtl, cid, mu)`.
   It then maps the structural targets with
   `idx` = `(j-1)*9 + r` (alpha, d, the gamma upper triangle row-wise, beta,
   rho), and returns `se = cOut.seFull[idx, .] | cOut.seElas`.
   - **Declaration (review nit 17, verified)**: `struct _quaidsSymCovOut cOut;`
     is the declaration, and `cOut` is **not** on the `local` line. Both
     together are a redeclaration error: a probe proc with
     `local c; struct sT c; c.a = x;` fails with
     `error G0008 : Syntax error '.a'`, and the same proc with only
     `struct sT c;` works (GAUSS 26, 2026-12-24).
   - The target point is ln x at P0. The harness passes `mu` as P2's `lnx0`.
   - P2 requires `aCtl.alpha0 = 0`. That is the `quaidsControlCreate()`
     default, and the templates leave it unchanged.
   - **Assertions (review nit 17)**: the harness derives the binding flag
     itself: CR on k = 8 (D22), HC otherwise. `_a2Cov` checks that it
     equals `cOut.swAvailable`, and that `seFull` / `seElas` are 45 x 7 /
     55 x 7. A mismatch prints `A2 HARNESS ERROR` and stops. The runner
     records that as an integrity failure, never as an abort.
4. The `STAND-IN STATUS` paragraph at the top of `a2_interfaces.src` is
   gone.
5. These were rerun, all on the smoke block only (see README.md, test
   evidence):
   - `tgauss -b -x a2_preflight.e`;
   - `python -I test_a2_analyze.py` and `python -I test_make_manifest.py`;
   - `powershell -File test_runner_smoke.ps1`, then
     `python -I check_runner_smoke.py`.

   `check_runner_smoke.py` section 11 checks the real covariance:
   - smoke SEs are finite and positive for all 90 targets on `ok = 1` rows
     (the HC columns on k = 2, all seven columns on k = 8);
   - `se[., 2 4 7]` (the CR columns) is missing on the unclustered design.

## Assumptions checked against the landed P2

- The `seFull` row layout equals `_quaidsDirectFull`'s `bFull`: rows alpha,
  d, gamma (5), beta, rho, with 9 rows by 5 columns. `a2_preflight.e`
  check M confirms this layout for `bFull`, and `_a2Cov` asserts the
  shape.
- `seElas` uses `_a2Targets`'s elasticity order: eta, then `vecr(eu)`, then
  `vecr(ec)`. `_a2Targets` uses `ga'`, which is P2's orientation (review
  nit 15).
- `swAvailHC` and `swAvailCR` are scalars. `swAvailCR = 0` when
  `clusterId` is the scalar 0.
