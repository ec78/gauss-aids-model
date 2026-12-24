"""D-C2.3: writes weakiv_synth_L3.csv, a deterministic (no RNG) synthetic
first-stage dataset with L = 3 excluded instruments, 3 goods, 1 intercept
shifter and 30 clusters of 4, used by tests/quaids_weakiv_test.e and the
R/Python weak-IV references. Run: python -I generate_weakiv_synthetic.py"""
import math, csv, os

T = 120
rows = []
for t in range(1, T + 1):
    p1 = 0.3 * math.sin(0.7 * t) + 0.05 * math.cos(2.3 * t)
    p2 = 0.25 * math.cos(1.1 * t + 0.4)
    p3 = 0.2 * math.sin(0.37 * t + 1.0) + 0.1 * math.sin(3.1 * t)
    s1 = 1.0 + 0.5 * math.sin(0.13 * t)
    z1 = math.sin(1.9 * t + 0.2)
    z2 = math.cos(0.53 * t) * math.sin(0.29 * t)
    z3 = ((7 * t) % 11) / 11.0 - 0.5
    noise = 0.4 * math.sin(5.3 * t + 0.7) + 0.3 * math.cos(2.9 * t * t % 13)
    lx = 4.0 + 0.3 * p1 - 0.2 * p2 + 0.1 * p3 + 0.2 * s1 + 0.15 * z1 + 0.05 * z2 + 0.02 * z3 + 0.6 * noise * (1 + 0.5 * abs(z1))
    cl = (t - 1) // 4 + 1
    wt = 1.0 + 0.5 * math.sin(0.37 * t)
    rows.append([t, p1, p2, p3, s1, lx, z1, z2, z3, cl, wt])

here = os.path.dirname(os.path.abspath(__file__))
with open(os.path.join(here, "weakiv_synth_L3.csv"), "w", newline="\n") as fh:
    w = csv.writer(fh, lineterminator="\n")
    w.writerow(["t", "lp1", "lp2", "lp3", "s1", "lx", "z1", "z2", "z3", "cl", "wt"])
    for r in rows:
        w.writerow([r[0]] + ["%.17g" % v for v in r[1:9]] + [r[9], "%.17g" % r[10]])
print("wrote weakiv_synth_L3.csv,", T, "rows")
