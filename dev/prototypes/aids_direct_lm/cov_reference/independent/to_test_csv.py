"""Convert the reviewer replica's output (out_<name>.npz) to the CSV that
quaidsdirectcov_test.e gates on (cov_independent_<name>.csv).

Written by the P2 IMPLEMENTER, not by the reviewer: it only reformats
numbers the reviewer's p2_independent_replica.py computed; it computes
nothing. The reviewer's files in this directory are unchanged apart from
paths (see README.md).

Rows: kind,method,i,j,value
  kind 1: covariance of theta (kS x kS, every entry), in GAUSS's free
          theta order (the replica uses it, README.md)
  kind 2: elasticity vector at P0 (method 0)
  kind 3: elasticity SE
  kind 4: SE of vec(bFull)
Methods: 1 SW_HC, 2 SW_CR, 3 NV_HC, 4 NV_CR, 5 IG, 6 H1_HC1, 7 H1_CR1.

Usage (from this directory): python -I to_test_csv.py
"""
import os

import numpy as np

HERE = os.path.dirname(os.path.abspath(__file__))
ORDER = ("V_SW_HC", "V_SW_CR", "NV_HC", "NV_CR", "IG", "H1_HC", "H1_CR")

for name in ("blanciforti", "d01s5"):
    r = np.load(os.path.join(HERE, "out_%s.npz" % name))
    rows = []
    for m, key in enumerate(ORDER, start=1):
        V = r[key]
        for i in range(V.shape[0]):
            for j in range(V.shape[1]):
                rows.append((1, m, i + 1, j + 1, V[i, j]))
        for i, v in enumerate(r[key + "_seElas"]):
            rows.append((3, m, i + 1, 1, v))
        for i, v in enumerate(r[key + "_seFull"]):
            rows.append((4, m, i + 1, 1, v))
    for i, v in enumerate(r["elas"]):
        rows.append((2, 0, i + 1, 1, v))
    out = os.path.join(HERE, "cov_independent_%s.csv" % name)
    with open(out, "w", newline="") as fh:
        fh.write("kind,method,i,j,value\n")
        for row in rows:
            fh.write("%d,%d,%d,%d,%s\n" % (row[0], row[1], row[2], row[3], repr(float(row[4]))))
    print("wrote %s (%d rows)" % (os.path.basename(out), len(rows)))
