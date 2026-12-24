"""Frozen GAUSS central-difference Jacobian (residual sign, theta) vs the reviewer's analytic Jacobian."""
import sys, os
import numpy as np
sys.path.insert(0, os.path.dirname(os.path.abspath(__file__)))
from p2_independent_replica import read_csv, model

gdir, rdir = sys.argv[1], sys.argv[2]
for name in ("blanciforti", "d01s5"):
    dh, data = read_csv("%s/../cov_input_%s_data.csv" % (rdir, name))
    _, braw = read_csv("%s/../cov_input_%s_braw.csv" % (rdir, name))
    _, uh = read_csv("%s/../cov_input_%s_uhat.csv" % (rdir, name))
    m = model(dh, data, braw, uh[:, 0], "cluster")
    T, n1 = m["T"], m["n1"]
    Ja = -np.transpose(m["J"], (1, 0, 2)).reshape(n1 * T, -1)   # residual sign, rows eq-major
    Jg = np.loadtxt("%s/%s_jac.csv" % (gdir, name), delimiter=",", skiprows=1, ndmin=2)
    d = np.abs(Jg - Ja)
    for rtol, atol in ((1e-6, 1e-9), (1e-6, 1e-8)):
        b = rtol * np.maximum(np.abs(Jg), np.abs(Ja)) + atol
        print("%s: Jacobian max|d|=%.2e  worst/bound (rtol %g, atol %g) = %.2f" % (name, d.max(), rtol, atol, (d / b).max()))
