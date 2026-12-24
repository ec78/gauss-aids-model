# Reviewer's independent replica of the A1 P2 covariance (PR #30)

Written by the P2 reviewer (a different agent from the P2 implementer).
Sources: protocol §3, §4 and §7.2 (`dev/AIDS_DIRECT_LM_COVARIANCE_PROTOCOL.md`,
PR #27 v2.1) and Newey and McFadden (1994), §6. The model definitions come
from the frozen MVP files and the shipped `src/quaidsiv.src` and
`src/quaidsrobust.src`. The replica was written and run before the reviewer
read `quaidsdirectcov.src` or `sym_cov_reference.py`.

- `p2_independent_replica.py`: numpy only, run with `python -I`.
  - It uses analytic derivatives throughout: the Jacobian of the fitted
    shares in θ, `A`, `C` and `Q`. Nothing is finite-differenced.
  - `V_SW` is computed in the Newey-McFadden Theorem 6.1 form and is
    cross-checked against the inverse of the full block-triangular
    stacked Jacobian (they agree to 1e-12).
  - The elasticity gradient is analytic in `vec(bFull)` coordinates.
- `compare_to_gauss.py`: compares the replica with the GAUSS output at the
  protocol tolerances.
- `jac_check.py`: compares the frozen FD Jacobian with the analytic one.

The inputs are fixed to GAUSS output (`bRaw`, `mOut.u` and the data, the
committed `cov_input_*.csv`). The GAUSS output comes from
`../p2_gauss_driver.e`, run once from `tests/` of a PR #30 checkout.

```
python -I p2_independent_replica.py <data.csv> <braw.csv> <uhat.csv> out_<name>.npz
python -I compare_to_gauss.py <gauss_out_dir> <dir with out_*.npz and inputs/>
```

## Added when committed to the repository (by the P2 implementer)

Everything above this heading is the reviewer's README, unchanged. In this
directory, the reviewer's `p2_independent_replica.py` is committed
byte-identical. In `compare_to_gauss.py`, `jac_check.py` and
`p2_gauss_driver.e`, only the paths changed: inputs are read from `../`
instead of `inputs/`, and the driver writes to `gauss_out/` relative to
`tests/`.

The implementer added the following:

- `to_test_csv.py`: reformats `out_<name>.npz` into
  `cov_independent_<name>.csv`, which `quaidsdirectcov_test.e` gates on as
  the protocol's test (1). It computes nothing.
- The replica outputs `out_<name>.npz` and the GAUSS dump `gauss_out/`. Both
  were regenerated on the PR head before the commit.
  - `d01s5_jac.csv` (5.3 MB) is not committed (see `.gitignore`).
    `p2_gauss_driver.e` writes it, and `jac_check.py` needs it.
  - The reviewer's numbers reproduce exactly. For example, the largest SW
    Frobenius difference is 3.25e-8 on Blanciforti and 7.36e-10 on D01.

Commands, run from this directory except the driver, which runs from
`tests/`:

```
tgauss -b -x ../dev/prototypes/aids_direct_lm/cov_reference/independent/p2_gauss_driver.e
python -I p2_independent_replica.py ../cov_input_blanciforti_data.csv ../cov_input_blanciforti_braw.csv ../cov_input_blanciforti_uhat.csv out_blanciforti.npz
python -I p2_independent_replica.py ../cov_input_d01s5_data.csv ../cov_input_d01s5_braw.csv ../cov_input_d01s5_uhat.csv out_d01s5.npz
python -I compare_to_gauss.py gauss_out .
python -I jac_check.py gauss_out .
python -I to_test_csv.py
```

The protocol pin in the reviewer's text ("PR #27 v2.1") is the version the
replica was written against. v2.2 (`e58f1e7`) and v2.3 (merged to master in
`8fc4eb9`) changed only P2 check text and tolerances (v2.3: the `Z`-check
route), and none of §3, §4 or §7.2.
