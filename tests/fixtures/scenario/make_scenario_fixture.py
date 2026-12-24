"""
make_scenario_fixture.py -- generates the D-C4.3 scenario-engine fixture
(tests/fixtures/scenario/*.csv). Data generation only: no welfare,
aggregation or variance formula is computed here. The contract (column
meanings, definitions every implementation must follow) is README.md in
this directory.

Run from the repository root:
    python -I tests/fixtures/scenario/make_scenario_fixture.py

Deterministic (numpy PCG64, fixed seed). Values are written with repr()
(shortest round-trip form), so every reader parses bit-identical doubles.
"""
import os
import sys

import numpy as np

HERE = os.path.dirname(os.path.abspath(__file__))
SEED = 20261223

N_GOODS = 4
NINT = 2
ALPHA0 = 5.0

# True parameters: adding-up, homogeneity and symmetry hold exactly.
ALPHA = np.array([
    [0.35, 0.25, 0.25, 0.15],      # constant (sums to 1)
    [0.02, -0.01, -0.005, -0.005], # z1 shifter (sums to 0)
    [-0.01, 0.01, 0.0, 0.0],       # z2 shifter (sums to 0)
])
GAMMA = np.array([
    [0.08, -0.03, -0.03, -0.02],
    [-0.03, 0.06, -0.01, -0.02],
    [-0.03, -0.01, 0.07, -0.03],
    [-0.02, -0.02, -0.03, 0.07],
])
BETA = np.array([-0.06, 0.015, 0.025, 0.02])
LAMBDA = np.array([0.01, -0.005, -0.003, -0.002])

N_PSU = [10, 12, 15, 13]        # sampled PSUs per stratum (50 in all)
N_PSU_POP = [40, 60, 30, 130]   # stratum PSU population counts (the fpc)
HH_PER_PSU = 40                 # H = 2000


def fmt(v):
    if isinstance(v, (int, np.integer)):
        return str(int(v))
    return repr(float(v))


def write_csv(path, header, rows):
    with open(path, "w", newline="\n") as f:
        f.write(",".join(header) + "\n")
        for r in rows:
            f.write(",".join(fmt(v) if not isinstance(v, str) else v for v in r) + "\n")


def main():
    rng = np.random.default_rng(SEED)
    region_dp = 0.1 * rng.standard_normal((len(N_PSU), N_GOODS))
    rows = []
    hh = 0
    for s, (n_s, big_n) in enumerate(zip(N_PSU, N_PSU_POP), start=1):
        for c in range(1, n_s + 1):
            psu = 100 * s + c
            psu_lonely = 101 if s == 1 else psu
            psu_effect = 0.15 * rng.standard_normal()
            for _ in range(HH_PER_PSU):
                hh += 1
                z1 = rng.standard_normal()
                z2 = float(rng.uniform() < 0.4)
                lnp = region_dp[s - 1] + 0.05 * rng.standard_normal(N_GOODS)
                lnx = 7.2 + 0.1 * (s - 2.5) + psu_effect + 0.5 * rng.standard_normal()
                weight = (big_n / n_s) * (0.5 + rng.uniform()) * 25.0
                d5 = [0.03 * s, 0.0, -0.02 * (s % 2), 0.0]
                rows.append([hh, s, psu, psu_lonely, big_n, weight, z1, z2]
                            + list(lnp) + [lnx] + d5)
    header = (["hh_id", "stratum", "psu", "psu_lonely", "fpc", "weight", "z1", "z2"]
              + ["lnp%d" % (i + 1) for i in range(N_GOODS)] + ["lnx"]
              + ["d5_%d" % (i + 1) for i in range(N_GOODS)])
    write_csv(os.path.join(HERE, "scenario_households.csv"), header, rows)

    # Coefficient matrices in quaidsFit()'s bestB row layout (no u row).
    labels = ["const", "z1", "z2", "gamma1", "gamma2", "gamma3", "gamma4", "beta", "lambda"]
    prows = []
    for model, lam in (("aids", None), ("quaids", LAMBDA)):
        mat = np.vstack([ALPHA, GAMMA, BETA] + ([lam] if lam is not None else []))
        for r in range(mat.shape[0]):
            prows.append([model, r + 1, labels[r]] + list(mat[r]))
    write_csv(os.path.join(HERE, "scenario_params.csv"),
              ["model", "row", "label"] + ["g%d" % (i + 1) for i in range(N_GOODS)], prows)

    cfg = [["alpha0", ALPHA0], ["n", N_GOODS], ["nint", NINT], ["k_groups", 10],
           ["seed", SEED]]
    write_csv(os.path.join(HERE, "scenario_config.csv"), ["key", "value"], cfg)

    # Scenario specification, long format (one row per scenario x good).
    spec = []
    def add(name, kind, dlnp=None, t0=None, t1=None, tau0=None, tau1=None, rho=1.0):
        for j in range(N_GOODS):
            spec.append([name, kind, j + 1,
                         0.0 if dlnp is None else dlnp[j],
                         0.0 if t0 is None else t0[j],
                         0.0 if t1 is None else t1[j],
                         0.0 if tau0 is None else tau0[j],
                         0.0 if tau1 is None else tau1[j],
                         rho])
    add("S1", "price", dlnp=[0.10, 0.0, 0.0, 0.0])
    add("S2", "price", dlnp=[0.05, -0.03, 0.08, 0.0])
    add("S3", "advalorem", t0=[0.0, 0.2, 0.2, 0.0], t1=[0.2, 0.2, 0.25, 0.0], rho=0.8)
    add("S4", "specific", tau0=[0.0, 0.0, 0.0, 0.0], tau1=[0.05, 0.0, 0.0, 0.1], rho=1.0)
    add("S5", "price_hh")
    write_csv(os.path.join(HERE, "scenario_spec.csv"),
              ["scenario", "kind", "good", "dlnp", "t0", "t1", "tau0", "tau1", "rho"], spec)
    print("wrote %d households" % len(rows))
    return 0


if __name__ == "__main__":
    sys.exit(main())
