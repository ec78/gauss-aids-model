"""Compare the reviewer replica (out_<name>.npz) with GAUSS _quaidsSymMvpCov output (gauss_out/)."""
import sys
import numpy as np

def L(p):
    return np.loadtxt(p, delimiter=",", skiprows=1, ndmin=2)

def mixed(a, b, rtol, atol):
    d = np.abs(a - b)
    bound = rtol * np.maximum(np.abs(a), np.abs(b)) + atol
    return np.max(d / bound)

gdir, rdir = sys.argv[1], sys.argv[2]
for name in ("blanciforti", "d01s5"):
    r = np.load("%s/out_%s.npz" % (rdir, name))
    g = lambda f: L("%s/%s_%s.csv" % (gdir, name, f))
    print("=== %s" % name)
    braw_in = L("%s/../cov_input_%s_braw.csv" % (rdir, name))
    u_in = L("%s/../cov_input_%s_uhat.csv" % (rdir, name))
    print("fresh GAUSS fit vs committed inputs: bRaw max|d|=%.1e  u max|d|=%.1e" %
          (np.abs(g("braw") - braw_in).max(), np.abs(g("uhat") - u_in).max()))
    print("theta max|d| = %.1e" % np.abs(g("theta")[:, 0] - r["theta"]).max())
    sc = g("scalars")[:, 0]
    print("GAUSS swAvailHC/CR/avail=%d/%d/%d uMaxDiff=%.1e bFullErr=%.1e G=%d" % (sc[0], sc[1], sc[2], sc[3], sc[4], sc[5]))
    pairs = [("vSW", "V_SW_HC"), ("vSWCR", "V_SW_CR"), ("vNV", "NV_HC"), ("vNVCR", "NV_CR"),
             ("vIG", "IG"), ("vH1", "H1_HC"), ("vH1CR", "H1_CR")]
    worst = 0
    for gk, rk in pairs:
        Vg, Vp = g(gk), r[rk]
        fro = np.linalg.norm(Vp - Vg) / np.linalg.norm(Vg)
        worst = max(worst, fro / 1e-6)
        print("  %-6s rel Frobenius %.2e (bound 1e-6)  entrywise mixed(1e-6,1e-12) worst/bound %.2f" %
              (gk, fro, mixed(Vp, Vg, 1e-6, 1e-12)))
    for gk, rk in (("vFullSW", "V_SW_HC_full"), ("vFullSWCR", "V_SW_CR_full")):
        Vg, Vp = g(gk), r[rk]
        print("  %-9s rel Frobenius %.2e" % (gk, np.linalg.norm(Vp - Vg) / np.linalg.norm(Vg)))
    seF, seE = g("seFull"), g("seElas")
    order = ["V_SW_HC", "V_SW_CR", "NV_HC", "NV_CR", "IG", "H1_HC", "H1_CR"]
    ws = []
    for j, rk in enumerate(order):
        a = mixed(r[rk + "_seFull"], seF[:, j], 1e-6, 1e-12)
        b = mixed(r[rk + "_seElas"], seE[:, j], 1e-6, 1e-12)
        ws.append((rk, a, b))
    print("  SE worst/bound (rtol 1e-6, atol 1e-12), bFull | elasticities:")
    for rk, a, b in ws:
        print("    %-8s %.3f | %.3f" % (rk, a, b))
    print("  elasticity values max|d| = %.1e" % np.abs(g("elasVec")[:, 0] - r["elas"]).max())
    # frozen FD Jacobian (residual sign, theta) vs reviewer analytic (fitted sign)
    Jg = g("jac")
    import importlib.util
    print("  worst V rel-Frobenius / bound: %.3f" % worst)
