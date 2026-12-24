# P2 covariance reference data and replicas

Reference material for `quaidsdirectcov_test.e`, the test of the private
covariance `_quaidsSymMvpCov()` (`../quaidsdirectcov.src`). The protocol is
`dev/AIDS_DIRECT_LM_COVARIANCE_PROTOCOL.md`, draft v2.3 as merged to master
in `8fc4eb9` (PR #27), section 12, stage P2. Nothing here is run at test time: the test
reads the committed CSV files, so it needs no Python.

## The two replicas

| Directory | Written by | Role |
| --- | --- | --- |
| `independent/` | the P2 **reviewer**, a different agent from the implementer | **The protocol's test (1) replica**: "written by a different agent from this protocol's equations (not from the GAUSS code)". It is analytic throughout and uses the Newey-McFadden form. See `independent/README.md`. Committed unchanged apart from paths. |
| `sym_cov_reference.py` | the P2 **implementer**, who also wrote `quaidsdirectcov.src` | A second check only. It was written from the protocol, not from the GAUSS code. It has its own parametrization and analytic Jacobian, and it writes SW in explicit stacked-GMM form with a finite-difference G. It does **not** meet "different agent". |

`quaidsdirectcov_test.e` gates on both replicas. Each `V` must agree within
1e-6 in Frobenius norm, and each SE within rtol 1e-6, atol 1e-12.

## Inputs (shared by both replicas)

Both replicas take the inputs fixed to GAUSS output, as P2 requires:

- `cov_input_<name>_data.csv`: the data.
- `cov_input_<name>_braw.csv`: the MVP's `bRaw`.
- `cov_input_<name>_uhat.csv`: `mOut.u`.

They are written by `export_cov_inputs.e` at `%.17g`. The test checks that a
fresh fit reproduces them bit for bit.

The datasets are defined in `cov_datasets.src`:

- `blanciforti`: Blanciforti86, called exactly as `quaidsdirectmvp_test.e`
  block "real" (n = 4, T = 32, `intcpt = 0`), with clusters `ceil(t/4)`
  (G = 8).
- `d01s5`: catalogue design D01, seed 5 (n = 5, T = 3000, one shifter),
  with clusters `ceil(t/30)` (G = 100).

Seed 5 is the protocol's own timing-probe seed (section 11.1), outside every
A1 block.

## Regenerating

Run the GAUSS steps from `tests/` and the Python steps from the directory
named. Each step overwrites committed files.

```
tgauss -b -x ../dev/prototypes/aids_direct_lm/cov_reference/export_cov_inputs.e
# in cov_reference/
python -I sym_cov_reference.py                  # cov_python_<name>.csv
# in cov_reference/independent/ (see its README)
python -I p2_independent_replica.py ../cov_input_<name>_data.csv ../cov_input_<name>_braw.csv ../cov_input_<name>_uhat.csv out_<name>.npz
python -I to_test_csv.py                        # cov_independent_<name>.csv
```

If an input changes (a different fit), regenerate everything and rerun
`quaidsdirectcov_test.e`.
