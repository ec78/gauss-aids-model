# A2 swap-in list (what changes when P2 lands)

The harness calls the prerequisites only through `a2_interfaces.src`
(included by `a2_includes.inc`). Every stand-in carries the marker
`A2_STANDIN`. `make_manifest.py --prerun` refuses to write while any marker
remains, and `run_a2.ps1` refuses every study mode (dev/conf/det/rev) while
one remains or `_a2CovImpl()` returns 0. `a2_analyze.py` refuses
`covImpl = 0` outside smoke mode.

## DGP catalogue: nothing to swap

`tests/quaidsdgp.src` (PR #21, merged to master as 55dd33e) is the real
catalogue, including D21 HET-AIDS and D22 CLUSTER-AIDS. `_a2DGPImpl()`
returns 1. `a2_preflight.e` checks all ten designs against it: the
`_quaidsDirectFull` layout mapping, catalogue elasticities, elasticity
identities and share bounds.

## P2 sandwich covariance: the exact steps

P2's entry point (WIP copy reviewed at the time of writing):

    proc (struct _quaidsSymCovOut) = _quaidsSymMvpCov(struct _quaidsSymMvpOut mOut,
        w, intcpt, prices, totexp, instr, struct quaidsControl aCtl, clusterId, lnx0=1);

It returns `swAvailHC`, `swAvailCR` and `swAvailable`. It also returns
`seFull`, a `((ng+1)*n) x 7` matrix of standard errors of `vec(bFull)`,
column-major, with 9 rows by 5 columns here. The last field is `seElas`, a
`55 x 7` matrix holding eta, then eps row-major, then epsc row-major. Both
matrices use the same column order as the harness: SW_HC, SW_CR, NV_HC,
NV_CR, IG, H1_HC1, H1_CR1.

1. **`a2_includes.inc`**: uncomment the P2 line so that it includes, after
   `quaids.src` and the direct-LM prototype files:

       #include ../../../src/quaidsrobust.src;
       #include ../../prototypes/aids_direct_lm/quaidsdirectcov.src;

   Use the final committed path if P2 lands elsewhere.
2. **`a2_interfaces.src`, `_a2CovImpl()`**: change `retp(0);` to
   `retp(1);` and delete the `A2_STANDIN` comment on that line.
3. **`a2_interfaces.src`, `_a2Cov()`**: replace the whole block between
   `===== A2_STANDIN` and `===== end A2_STANDIN =====` with the following.
   Add `cOut, idx, i, j` to the `local` line and `struct _quaidsSymCovOut cOut;`
   at the top.

       cOut = _quaidsSymMvpCov(mOut, w, intcpt, prices, totexp, instr, aCtl, cid, mu);
       /* structural targets, _a2Targets order: alpha(5), d(5), gamma upper
          triangle row-wise (15), beta(5), rho(5); bFull row r, column j
          -> vec index (j-1)*9 + r */
       idx = {};
       j = 1; do while j <= 5; idx = idx|((j-1)*9 + 1); j = j+1; endo;         /* alpha */
       j = 1; do while j <= 5; idx = idx|((j-1)*9 + 2); j = j+1; endo;         /* d     */
       i = 1;
       do while i <= 5;
           j = i; do while j <= 5; idx = idx|((j-1)*9 + 2 + i); j = j+1; endo; /* gamma */
           i = i+1;
       endo;
       j = 1; do while j <= 5; idx = idx|((j-1)*9 + 8); j = j+1; endo;         /* beta  */
       j = 1; do while j <= 5; idx = idx|((j-1)*9 + 9); j = j+1; endo;         /* rho   */
       se = cOut.seFull[idx, .] | cOut.seElas;
       retp(cOut.swAvailHC, cOut.swAvailCR, se);

   - The target point is ln x at P0. The harness passes `mu` as P2's `lnx0`.
   - P2 requires `aCtl.alpha0 = 0`. That is the `quaidsControlCreate()` default, and the templates leave it unchanged.
   - The harness derives `swAvailable` itself: CR on k = 8 (D22), HC
     otherwise. It must equal `cOut.swAvailable`, and an assertion may be
     added.
4. Remove the `STAND-IN STATUS` paragraph at the top of
   `a2_interfaces.src`, then confirm `grep A2_STANDIN` finds nothing in the
   directory.
5. Rerun these, all on the smoke block only:
   - `tgauss -b -x a2_preflight.e`, expecting `ALL 41 CHECKS PASSED`;
   - `python -I test_a2_analyze.py`;
   - `powershell -File test_runner_smoke.ps1`, then
     `python -I check_runner_smoke.py`, expecting `ALL 42 CHECKS PASSED`.

   With the real covariance, add a check that smoke SEs are finite and
   positive on `ok = 1` replications. Also check that `se[., 2 4 7]` is
   missing on unclustered designs.
6. Then follow the protocol's run order (README.md):
   - A1 `make_freeze_manifest.py --write`;
   - A2-dev;
   - fixes;
   - `make_manifest.py --prerun`;
   - confirmatory.

## Assumptions to re-check against the landed P2

- The `seFull` row layout equals `_quaidsDirectFull`'s `bFull`: rows alpha,
  d, gamma (5), beta, rho, with 9 rows by 5 columns.
  `a2_preflight.e` check M already confirms this layout for `bFull`. If P2
  changes the shape, only the `idx` construction above changes.
- `seElas` uses `_a2Targets`'s elasticity order: eta, then `vecr(eu)`, then
  `vecr(ec)`.
- `swAvailHC` and `swAvailCR` are scalars. `swAvailCR = 0` when
  `clusterId` is the scalar 0.
