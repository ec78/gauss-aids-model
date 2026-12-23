"""Self-checks for the B3 design-only analysis (standard library only).

    python -I -B test_b3.py      # prints ALL N CHECKS PASSED or N CHECKS FAILED

Covers: statistical helpers against known values and brute force; the B3
seed rule (range, uniqueness, disjoint from the frozen B2 seed table); the
decision-rule classifier on hand cases; byte-for-byte reproduction of the
committed diag/ and budget files; the frozen B2 freeze check; and that no
tracked file of B0/B1/B2 differs from HEAD.
"""

import csv
import io
import math
import os
import random
import subprocess
import sys
from contextlib import redirect_stdout

sys.dont_write_bytecode = True
HERE = os.path.dirname(os.path.abspath(__file__))
B2DIR = os.path.normpath(os.path.join(HERE, "..", "tvp_boundary_inference_b2"))
sys.path.insert(0, HERE)
import b3_budget as bb  # noqa: E402
import b3_diag as dg  # noqa: E402

sys.path.insert(0, B2DIR)
import b2_budget as b2b  # noqa: E402

results = []


def check(name, cond):
    results.append(bool(cond))
    print("%s %s" % ("PASS" if cond else "FAIL", name))


def quiet(f, *a):
    with redirect_stdout(io.StringIO()):
        return f(*a)


# ---- statistical helpers
check("fisher two-sided known value", abs(dg.fisher_two_sided(1, 9, 11, 3) - 0.0027594) < 1e-6)
check("fisher symmetric table p = 1", abs(dg.fisher_two_sided(5, 5, 5, 5) - 1.0) < 1e-12)
check("ks identical samples = 0", dg.ks([1, 2, 3], [3, 2, 1]) == 0.0)
check("ks disjoint samples = 1", dg.ks([1, 2], [3, 4]) == 1.0)
check("ks p-value monotone", dg.ks_pvalue(0.3, 100, 100) < dg.ks_pvalue(0.1, 100, 100))
check("quantile order-statistic rule", dg.quantile([5, 1, 4, 2, 3], 0.5) == 3 and dg.quantile(list(range(1, 101)), 0.95) == 95)
check("spearman perfect monotone", abs(dg.spearman([1, 2, 3, 4], [10, 20, 30, 45]) - 1) < 1e-12)
cp_ok = all(max(abs(a - b) for a, b in zip(dg.clopper_pearson(x, n), b2b.clopper_pearson(x, n))) < 1e-9
            for x, n in ((0, 50), (10, 398), (26, 398), (50, 50)))
check("clopper-pearson equals frozen b2_budget", cp_ok)

rng = random.Random(1)
ok = True
for _ in range(200):
    o = [rng.choice([0.0, rng.random()]) for _ in range(rng.randint(1, 30))]
    w = [rng.choice([0.0, rng.random()]) for _ in range(rng.randint(1, 30))]
    for a in (0.05, 0.10, 0.5):
        brute = sum((1 + sum(x >= v for x in w)) / (len(w) + 1) <= a for v in o)
        ok &= brute == dg.warp_reject_count(o, w, a)
check("warp_reject_count equals brute force (B2 p-value rule)", ok)

ok = True
for _ in range(200):
    u = [rng.random() for _ in range(rng.randint(1, 30))]
    w = [rng.random() for _ in range(rng.randint(1, 30))]
    brute = sum((1 + sum(x <= v for x in w)) / (len(w) + 1) <= 0.05 for v in u)
    ok &= brute == bb._reject_count(u, w, 0.05)
check("OC rank-level reject count equals brute force", ok)

# exchangeability: oracle pool expected size = floor(alpha (n+1)) / (n+1)
r2 = random.Random(7)
so = [bb.simulate_study(r2, 100, 1.0, 0.0)[1] for _ in range(400)]
check("oracle S_O mean ~ floor(alpha(n+1))/(n+1)", abs(sum(so) / len(so) - 5 / 101) < 0.004)

# ---- seed rule
seeds = [bb.seed(s, st, r) for s in range(1, 5) for st in range(1, 5) for r in range(1, 201)]
check("B3 seeds unique", len(set(seeds)) == len(seeds))
check("B3 seeds < 2^31 - 1", max(seeds) < 2 ** 31 - 1)
with open(os.path.join(B2DIR, "seeds.csv"), newline="") as fh:
    rows = list(csv.reader(fh))
b2_seeds = {int(v) for row in rows[1:] for v in row if v.isdigit() and int(v) > 100000}
check("B2 seed table parsed", len(b2_seeds) > 1000)
check("B3 seeds disjoint from B2 seeds", not (set(seeds) & b2_seeds))
check("B3 seeds above every earlier study range", min(seeds) > max(b2_seeds) and min(seeds) > 100000)
try:
    bb.seed(1, 1, 1000)
    check("seed index guard", False)
except ValueError:
    check("seed index guard", True)

# ---- classifier hand cases (sd 0.01, NC range [0.02, 0.08])
nc = (0.02, 0.08)
check("classify NC fail", bb.classify(0.05, 0.10, 0.0, 0.01, 0.01, nc) == "NC_FAIL")
check("classify nominal", bb.classify(0.05, 0.05, 0.0, 0.01, 0.01, nc) == "NOMINAL")
check("classify anti (lower bound above alpha)", bb.classify(0.08, 0.05, 0.03, 0.01, 0.01, nc) == "ANTI")
check("classify anti (upper bound above 2 alpha)", bb.classify(0.06, 0.05, 0.01, 0.025, 0.01, nc) == "ANTI")
check("classify conservative attributed", bb.classify(0.02, 0.05, -0.03, 0.01, 0.01, nc) == "CONSERVATIVE")
check("classify conservative unattributed -> inconclusive", bb.classify(0.02, 0.03, -0.01, 0.01, 0.01, nc) == "INCONCLUSIVE")

# ---- budget arithmetic
c = bb.b2_costs()
p = bb.plan_cost(c, 200)
check("fit ceiling formula R=200 (14,625)", p["fit_ceiling"] == 800 * 18 + 4 * 10 * 3 + 5 * 21 == 14625)
check("wall ceiling is a multiple of 15 and >= 1.25 x mean", p["wall_ceiling_min"] % 15 == 0
      and p["wall_ceiling_min"] >= 1.25 * p["wall_mean_min"])
check("B2 job log: one timeout in 1230 jobs", c["timeouts"] == 1 and c["n_jobs"] == 1230)

# ---- deterministic reproduction of committed outputs
check("b3_diag --check reproduces diag/", quiet(dg.main, ["--check"]) == 0)
check("b3_budget --check reproduces budget.json/md", quiet(bb.main, ["--check"]) == 0)

# ---- frozen B2 integrity and protected history
out = subprocess.run([sys.executable, "-I", "-B", "verify_b2_freeze.py"], cwd=B2DIR, capture_output=True, text=True)
check("B2 freeze verifies (B2_FREEZE_OK)", "B2_FREEZE_OK" in out.stdout)
root = subprocess.run(["git", "rev-parse", "--show-toplevel"], cwd=HERE, capture_output=True, text=True).stdout.strip()
prot = ["dev/experiments/tvp_boundary_inference_b0", "dev/experiments/tvp_boundary_inference_b1",
        "dev/experiments/tvp_boundary_inference_b2"]
d = subprocess.run(["git", "status", "--porcelain", "--"] + prot, cwd=root, capture_output=True, text=True)
check("B0/B1/B2 tracked files unchanged vs HEAD", d.returncode == 0 and d.stdout.strip() == "")

n = len(results)
nf = results.count(False)
print("ALL %d CHECKS PASSED" % n if nf == 0 else "%d CHECKS FAILED" % nf)
sys.exit(0 if nf == 0 else 1)
