"""B3 design arithmetic (DESIGN ONLY): costs, ceilings, seed rule and the
operating characteristics (OC) of the proposed B3-W/O decision rule.

Inputs are read-only: the committed B2 job log
(../tvp_boundary_inference_b2/results/jobs.csv). No GAUSS, no fit, no TVP
simulation. The OC section is a stylized rank-level Monte Carlo (fixed seed)
that needs no model fits, because the warp-size estimator depends on the LR
values only through ranks (see DECISION.md section 6).

    python -I b3_budget.py --json budget.json --markdown budget.md
    python -I b3_budget.py --check      # recompute and compare with the committed files
"""

import argparse
import csv
import json
import math
import os
import random
import statistics
import sys
from datetime import datetime

HERE = os.path.dirname(os.path.abspath(__file__))
B2JOBS = os.path.normpath(os.path.join(HERE, "..", "tvp_boundary_inference_b2", "results", "jobs.csv"))

ALPHA = 0.05
D = 4
R_PLANS = (100, 150, 200)
R_REC = 200
FLOOR_R = 10                 # gamma floor reopt on r = 1..10 per design
GATE_UNITS = 5               # harness-equivalence gate: B2 slot-1 r = 1..5 rerun as
                             # mout (9 fits, incl. floor arm) + mwarp (6) + moracle in theta_hat mode (6)
FITS_PER_ARM = 3
TIMEOUT_KILL_S = 2719.55     # worst observed B2 timeout-kill return (mwarp-s4-r61)
TIMEOUT_ALLOW = 2            # timeout allowances inside the wall ceiling
SESSION_CAP_MIN = 240        # per-session wall cap (S2 reaper incident)
SEED_BASE = 80_000_000
OC_SEED = 20261027
OC_SIMS = 1000
NC_SIMS = 4000               # sims for the distribution-free NC gate range
OC_SIZES = (0.020, 0.025, 0.035, 0.050, 0.065, 0.075, 0.100)
OC_RHOS = (0.0, 0.5, 0.9)
V_UPPER = 0.10               # precision/validity bound: 2 * alpha (B2 D6 upper end)


# ---------------------------------------------------------------- B2 unit costs
def b2_costs():
    with open(B2JOBS, newline="") as fh:
        jobs = list(csv.DictReader(fh))
    e = [j for j in jobs if j["cell"] == "1"]
    out = {}
    for jt, sel in (("mout_plain", lambda j: j["jtype"] == "mout" and int(j["r"]) > 25),
                    ("mout_floor", lambda j: j["jtype"] == "mout" and int(j["r"]) <= 25),
                    ("mwarp", lambda j: j["jtype"] == "mwarp")):
        w = sorted(float(j["wall_s"]) for j in e if sel(j) and j["timed_out"] == "False")
        out[jt] = {"n": len(w), "mean": statistics.mean(w), "p95": w[int(0.95 * len(w)) - 1], "max": w[-1]}
    rows = sorted(jobs, key=lambda j: j["started"])
    gaps = []
    for a, b in zip(rows, rows[1:]):
        g = (datetime.fromisoformat(b["started"]) - datetime.fromisoformat(a["started"])).total_seconds() \
            - float(a["wall_s"])
        if g < 600:          # longer gaps are session breaks, not driver overhead
            gaps.append(g)
    out["overhead_s"] = statistics.mean(gaps)
    out["n_gaps"] = len(gaps)
    out["inve_s"] = sum(float(j["wall_s"]) for j in e if j["jtype"] == "inve")
    out["timeouts"] = sum(j["timed_out"] == "True" for j in jobs)
    out["n_jobs"] = len(jobs)
    return out


def plan_cost(c, r):
    units = D * r
    gate_jobs = 3 * GATE_UNITS + 1               # G-EQ jobs plus one INV-E-lite evaluation job (0 fits)
    jobs = 3 * units + gate_jobs                 # mout, mwarp, moracle per unit
    fits = (units * 3 * 2 * FITS_PER_ARM + D * FLOOR_R * FITS_PER_ARM
            + GATE_UNITS * (3 + 2 + 2) * FITS_PER_ARM)
    floor_extra = {k: c["mout_floor"][k] - c["mout_plain"][k] for k in ("mean", "p95")}
    proj = {}
    for k in ("mean", "p95"):
        per_unit = c["mout_plain"][k] + 2 * c["mwarp"][k]
        gate = GATE_UNITS * (c["mout_floor"][k] + 2 * c["mwarp"][k]) + c["inve_s"]
        s = units * per_unit + D * FLOOR_R * floor_extra[k] + gate + jobs * c["overhead_s"]
        proj[k] = s / 60.0
    ceil_min = 15 * math.ceil((1.25 * proj["mean"] + TIMEOUT_ALLOW * TIMEOUT_KILL_S / 60.0) / 15)
    return {"R": r, "units": units, "jobs": jobs, "fit_ceiling": fits, "wall_mean_min": proj["mean"],
            "wall_p95_min": proj["p95"], "wall_ceiling_min": ceil_min,
            "min_sessions": math.ceil(ceil_min / SESSION_CAP_MIN)}


def option_costs(c):
    """Comparison costs for options B and C (fits; hours at the B2 mean warp-job cost)."""
    job_s = c["mwarp"]["mean"] + c["overhead_s"]       # one 6-fit (two-arm) job
    out = {}
    # C: small double bootstrap, one design, R outer, B inner draws each (6 fits per draw)
    for r, b in ((50, 39), (100, 39), (100, 99)):
        jobs = r * (1 + b)
        out["C_double_R%d_B%d" % (r, b)] = {"fits": 6 * jobs, "hours": jobs * job_s / 3600}
    # B: MMC over a G-point nuisance grid, B draws per point, one observed dataset per p-value;
    # size validation needs R outer datasets per design
    for g, b, r in ((9, 19, 100), (9, 19, 25), (4, 19, 25)):
        jobs = r * (1 + g * b)
        out["B_mmc_G%d_B%d_R%d" % (g, b, r)] = {"fits": 6 * jobs, "hours": jobs * job_s / 3600}
    return out


# ---------------------------------------------------------------- seed rule
def seed(slot, stream, r, cell=1, hyp=2):
    """B3 seed: 80,000,000 + cell*1,000,000 + slot*100,000 + hyp*10,000 +
    stream*1,000 + r. Streams 1 outer_state, 2 outer_obs, 3 boot_state,
    4 boot_obs. The warp draw and the oracle draw of unit r share streams 3
    and 4 (common random numbers)."""
    if not (1 <= slot <= 9 and 1 <= stream <= 9 and 1 <= r <= 999):
        raise ValueError("seed index out of range")
    return SEED_BASE + cell * 1_000_000 + slot * 100_000 + hyp * 10_000 + stream * 1_000 + r


# ---------------------------------------------------------------- OC
def _reject_count(u, w, alpha):
    """Rank-level warp test: unit r rejects iff (1 + #{w_s <= u_r}) / (n + 1) <= alpha,
    where u = 1 - F(LR_outer) and w = 1 - F(LR_pool) on the outer law's p-scale."""
    ws = sorted(w)
    n = len(ws)
    x = 0
    for v in u:
        lo, hi = 0, n
        while lo < hi:
            m = (lo + hi) // 2
            if ws[m] <= v:
                lo = m + 1
            else:
                hi = m
        if (1 + lo) / (n + 1) <= alpha:
            x += 1
    return x


def simulate_study(rng, r, kappa, rho):
    """One B3 study under the stylized model: outer u ~ U(0,1); oracle pool
    w_o ~ U(0,1) (exactly the outer law); estimated-nuisance pool
    w_w = T(w_o) with prob rho else T(fresh U), T(t) = t**kappa, so the
    warp-size estimand is alpha**kappa (approximately, B -> infinity)."""
    xw = xo = 0
    for _ in range(D):
        u = [rng.random() for _ in range(r)]
        wo = [rng.random() for _ in range(r)]
        ww = [(wo[i] if rng.random() < rho else rng.random()) ** kappa for i in range(r)]
        xw += _reject_count(u, ww, ALPHA)
        xo += _reject_count(u, wo, ALPHA)
    n = D * r
    return xw / n, xo / n


def oc_table():
    rng = random.Random(OC_SEED)
    rows = []
    null_o = {}
    for r in R_PLANS:
        # S_O under exact exchangeability is distribution-free: its 99% central range is the NC gate
        so = sorted(simulate_study(rng, r, 1.0, 0.0)[1] for _ in range(NC_SIMS))
        null_o[r] = (so[int(0.005 * NC_SIMS)], so[int(0.995 * NC_SIMS) - 1])
    for r in R_PLANS:
        rhos = OC_RHOS if r == R_REC else (0.5,)
        for rho in rhos:
            for s in OC_SIZES:
                kappa = math.log(s) / math.log(ALPHA)
                sims = [simulate_study(rng, r, kappa, rho) for _ in range(OC_SIMS)]
                sw = [a for a, _ in sims]
                dl = [a - b for a, b in sims]
                sd_w, sd_d = statistics.pstdev(sw), statistics.pstdev(dl)
                cnt = {k: 0 for k in ("NOMINAL", "CONSERVATIVE", "ANTI", "INCONCLUSIVE", "NC_FAIL")}
                for (a, b), d in zip(sims, dl):
                    cnt[classify(a, b, d, sd_w, sd_d, null_o[r])] += 1
                rows.append({"R": r, "rho": rho, "true_size": s, "kappa": kappa, "mean_SW": statistics.mean(sw),
                             "sd_SW": sd_w, "sd_Delta": sd_d,
                             **{"P_" + k: v / OC_SIMS for k, v in cnt.items()}})
    return rows, null_o


def classify(sw, so, delta, sd_w, sd_d, nc_range):
    """Frozen-to-be B3 decision rule (normal-theory stand-in for the run's
    paired-unit bootstrap intervals; z = 1.96 two-sided 95%)."""
    if not (nc_range[0] <= so <= nc_range[1]):
        return "NC_FAIL"
    lo_w, hi_w = sw - 1.96 * sd_w, sw + 1.96 * sd_w
    hi_d = delta + 1.96 * sd_d
    if lo_w > ALPHA or hi_w > V_UPPER:
        return "ANTI"
    if hi_w < ALPHA and hi_d < 0:
        return "CONSERVATIVE"
    if lo_w <= ALPHA <= hi_w:
        return "NOMINAL"
    return "INCONCLUSIVE"


# ---------------------------------------------------------------- output
def build():
    c = b2_costs()
    plans = [plan_cost(c, r) for r in R_PLANS]
    oc, null_o = oc_table()
    seeds = {"min": seed(1, 1, 1), "max": seed(D, 4, max(R_PLANS)), "rule": "80,000,000 + cell*1,000,000 + slot*100,000 + hyp*10,000 + stream*1,000 + r; cell 1, hyp 2"}
    return {"label": "DESIGN ARITHMETIC ONLY; costs are this machine's B2 S1/S2 job walls; no speed claim",
            "b2_unit_costs": c, "plans": plans, "options": option_costs(c), "seeds": seeds,
            "nc_gate_range": {str(k): list(v) for k, v in null_o.items()}, "oc": oc,
            "constants": {"alpha": ALPHA, "D": D, "R_rec": R_REC, "floor_r": FLOOR_R, "gate_units": GATE_UNITS,
                          "timeout_kill_s": TIMEOUT_KILL_S, "timeout_allow": TIMEOUT_ALLOW,
                          "session_cap_min": SESSION_CAP_MIN, "oc_seed": OC_SEED, "oc_sims": OC_SIMS, "nc_sims": NC_SIMS,
                          "v_upper": V_UPPER}}


def r6(x):
    return float("%.6g" % x) if isinstance(x, float) else x


def to_json(b):
    def walk(o):
        if isinstance(o, dict):
            return {k: walk(v) for k, v in o.items()}
        if isinstance(o, (list, tuple)):
            return [walk(v) for v in o]
        return r6(o)
    return json.dumps(walk(b), indent=2, sort_keys=True) + "\n"


def to_md(b):
    c = b["b2_unit_costs"]
    L = ["# B3 design arithmetic (generated by `b3_budget.py`; do not edit)", "",
         "Design-only. Unit costs: B2 S1/S2 cell-E job walls on this machine (timeouts excluded).", "",
         "| job type | n | mean s | p95 s | max s |", "|---|---:|---:|---:|---:|"]
    for k in ("mout_plain", "mout_floor", "mwarp"):
        L.append("| %s | %d | %.2f | %.2f | %.2f |" % (k, c[k]["n"], c[k]["mean"], c[k]["p95"], c[k]["max"]))
    L += ["", "Driver overhead %.3f s/job (mean of %d inter-job gaps < 600 s); %d timeout(s) in %d B2 jobs." % (
        c["overhead_s"], c["n_gaps"], c["timeouts"], c["n_jobs"]), "",
        "| R/design | units | jobs | fit ceiling | wall mean min | wall p95 min | wall ceiling min | sessions (<= %d min) |" %
        SESSION_CAP_MIN, "|---:|---:|---:|---:|---:|---:|---:|---:|"]
    for p in b["plans"]:
        L.append("| %d | %d | %d | %d | %.1f | %.1f | %d | %d |" % (p["R"], p["units"], p["jobs"], p["fit_ceiling"],
                 p["wall_mean_min"], p["wall_p95_min"], p["wall_ceiling_min"], p["min_sessions"]))
    L += ["", "Wall ceiling = 15 * ceil((1.25 * mean projection + %d * %.2f s / 60) / 15)." % (TIMEOUT_ALLOW, TIMEOUT_KILL_S),
          "", "| comparison option | fits | hours (mean) |", "|---|---:|---:|"]
    for k, v in b["options"].items():
        L.append("| %s | %d | %.1f |" % (k, v["fits"], v["hours"]))
    L += ["", "Seeds: %d .. %d (%s)." % (b["seeds"]["min"], b["seeds"]["max"], b["seeds"]["rule"]), "",
          "Negative-control (NC) gate, central 99% range of S_O under exchangeability: " +
          "; ".join("R %s: [%.4f, %.4f]" % (k, v[0], v[1]) for k, v in b["nc_gate_range"].items()), "",
          "| R | rho | true S_W | sd S_W | sd Delta | P NOMINAL | P CONSERVATIVE | P ANTI | P INCONCLUSIVE | P NC_FAIL |",
          "|---:|---:|---:|---:|---:|---:|---:|---:|---:|---:|"]
    for o in b["oc"]:
        L.append("| %d | %.1f | %.3f | %.4f | %.4f | %.3f | %.3f | %.3f | %.3f | %.3f |" % (
            o["R"], o["rho"], o["true_size"], o["sd_SW"], o["sd_Delta"], o["P_NOMINAL"], o["P_CONSERVATIVE"],
            o["P_ANTI"], o["P_INCONCLUSIVE"], o["P_NC_FAIL"]))
    return "\n".join(L) + "\n"


def main(argv=None):
    ap = argparse.ArgumentParser()
    ap.add_argument("--json", default=os.path.join(HERE, "budget.json"))
    ap.add_argument("--markdown", default=os.path.join(HERE, "budget.md"))
    ap.add_argument("--check", action="store_true")
    a = ap.parse_args(argv)
    b = build()
    js, md = to_json(b), to_md(b)
    if a.check:
        bad = [p for p, s in ((a.json, js), (a.markdown, md))
               if not os.path.exists(p) or open(p, encoding="utf-8").read().replace("\r", "") != s]
        print("B3_BUDGET_FAIL differs: %s" % ", ".join(bad) if bad else "B3_BUDGET_OK reproduced")
        return 1 if bad else 0
    for p, s in ((a.json, js), (a.markdown, md)):
        with open(p, "w", encoding="utf-8", newline="\n") as fh:
            fh.write(s)
    print("B3_BUDGET_OK wrote %s, %s" % (a.json, a.markdown))
    return 0


if __name__ == "__main__":
    sys.exit(main())
