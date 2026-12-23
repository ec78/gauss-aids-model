"""B2 design budget: fit counts, runtime projections, seed rule and Monte
Carlo resolution for the TVP-AIDS boundary-inference calibration design.

Deterministic design arithmetic only. It reads the frozen B1 and Q0 result
CSVs read-only, reconciles B1's own B = 199 projection exactly, and turns
the measured B1/Q0 costs into transparent fit-count and wall-clock
projections for the B2 options in DESIGN.md. It runs no GAUSS job and
makes no measurement. Python standard library only.

    python -I b2_budget.py                      # markdown report to stdout
    python -I b2_budget.py --json budget.json   # also write the JSON
    python -I b2_budget.py --write-seeds seeds.csv --plan B   # seed table
"""

import argparse
import csv
import datetime
import json
import math
import os
import sys

HERE = os.path.dirname(os.path.abspath(__file__))
B1_RES = os.path.join(HERE, "..", "tvp_boundary_inference_b1", "results")
Q0_RES = os.path.join(HERE, "..", "tvp_q_identification", "results")

# ---------------------------------------------------------------- B1/Q0 costs

def _rows(path):
    with open(path, newline="", encoding="utf-8-sig") as fh:
        return list(csv.DictReader(fh))


def _ts(s):
    return datetime.datetime.strptime(s[:19], "%Y-%m-%dT%H:%M:%S")


def b1_costs(res=B1_RES):
    """Unit costs measured by B1 (seconds). Every value is a plain mean or
    max over B1's committed CSV rows; nothing is fitted or smoothed."""
    jobs = _rows(os.path.join(res, "jobs.csv"))
    fits = _rows(os.path.join(res, "fits.csv"))
    rep = {1: [], 2: []}
    for j in jobs:
        if j["kind"] == "rep":
            rep[int(j["hyp"])].append(j)
    fsec = {}
    for f in fits:
        key = (int(round(float(f["hyp"]))), int(round(float(f["b"]))))
        fsec.setdefault(key, []).append(f)
    # process overhead c0 = replicate job wall minus its fit seconds
    over = []
    for h in (1, 2):
        for j in rep[h]:
            s = sum(float(f["sec"]) for f in fsec[(h, int(j["b"]))])
            over.append(float(j["wall_s"]) - s)
    obs = [j for j in jobs if j["kind"] == "obs"][0]
    obs_fit = sum(float(f["sec"]) for k, v in fsec.items() if k[1] == 0 for f in v)
    replay = [j for j in jobs if j["kind"] == "replay"][0]
    nsim = len(_rows(os.path.join(res, "sims.csv")))
    # gamma-null arm (arm 1) fits inside gamma replicates: the refit unit
    # for the reoptimized floor check
    gnull = [float(f["sec"]) for f in fits
             if round(float(f["hyp"])) == 2 and round(float(f["arm"])) == 1 and round(float(f["b"])) > 0]
    # driver overhead per job from run_log.txt timestamps (1 s resolution)
    t0 = t1 = None
    with open(os.path.join(res, "run_log.txt"), encoding="utf-8-sig") as fh:
        for line in fh:
            if " measurement start" in line:
                t0 = _ts(line)
            elif " final analysis" in line:
                t1 = _ts(line)
    elapsed = (t1 - t0).total_seconds()
    wall_sum = sum(float(j["wall_s"]) for j in jobs)
    w1 = [float(j["wall_s"]) for j in rep[1]]
    w2 = [float(j["wall_s"]) for j in rep[2]]
    return {
        "G_mean": sum(w1) / len(w1), "G_max": max(w1),          # sim + eval + 3 unrestricted fits
        "Gam_mean": sum(w2) / len(w2), "Gam_max": max(w2),      # sim + 3 gamma-null + 3 unrestricted fits
        "Nfit_mean": sum(gnull) / len(gnull), "Nfit_max": max(gnull),
        "c0_mean": sum(over) / len(over),
        "setup_s": float(obs["wall_s"]) - obs_fit,              # non-fit part of the observed job
        "obs_wall_s": float(obs["wall_s"]),
        "replay_per_dataset_s": float(replay["wall_s"]) / nsim,
        "driver_per_job_s": (elapsed - wall_sum) / len(jobs),
        "measurement_elapsed_s": elapsed, "job_wall_sum_s": wall_sum, "n_jobs": len(jobs),
        "n_fits": len(fits),
    }


def b1_reconcile(res=B1_RES, B=199):
    """Recompute B1's own B = 199 projection from jobs.csv exactly as
    analyze_b1.py does and compare it with the committed summary.json."""
    c = b1_costs(res)
    with open(os.path.join(res, "summary.json"), encoding="utf-8") as fh:
        s = json.load(fh)["projection_B199"]
    mine = {
        "1_mean_min": B * c["G_mean"] / 60, "1_max_min": B * c["G_max"] / 60,
        "2_mean_min": B * c["Gam_mean"] / 60, "2_max_min": B * c["Gam_max"] / 60,
        "optimized_fits": 6 + B * (3 + 6),
    }
    mine["total_mean_min"] = c["obs_wall_s"] / 60 + mine["1_mean_min"] + mine["2_mean_min"]
    mine["total_max_min"] = c["obs_wall_s"] / 60 + mine["1_max_min"] + mine["2_max_min"]
    theirs = {
        "1_mean_min": s["1"]["mean_min"], "1_max_min": s["1"]["max_min"],
        "2_mean_min": s["2"]["mean_min"], "2_max_min": s["2"]["max_min"],
        "optimized_fits": s["optimized_fits"],
        "total_mean_min": s["total_mean_min"], "total_max_min": s["total_max_min"],
    }
    diff = max(abs(mine[k] - theirs[k]) for k in mine)
    return {"mine": mine, "summary": theirs, "max_abs_diff": diff, "exact": diff <= 1e-9}


def q0_anchor_costs(res=Q0_RES):
    """Per-start wall of the three P6-anchor unrestricted fits (one fit per
    Q0 job, so each wall includes one process start)."""
    w = [float(j["wall_s"]) for j in _rows(os.path.join(res, "jobs.csv"))
         if j["stage"] == "ANCHOR" and j["kind"] == "fit"]
    return {"K_fit_mean": sum(w) / len(w), "K_fit_max": max(w), "n": len(w)}


# ---------------------------------------------------------------- plans

# D designs (E-cell design seeds, by position), R outer null datasets per
# (design, hypothesis, nuisance level), S1 stage-1 size (also the number of
# outer gamma datasets per design that get the reoptimized floor check),
# NCRN invariance pairs per hypothesis (design slot 1 only), L gamma
# nuisance levels, WG warp-speed draws for the global null too, KR K-cell
# null replicates per hypothesis, M replicates per GAUSS process.
PLANS = {
    "A": dict(label="minimal", D=2, R=50, S1=25, NCRN=10, L=1, WG=0, KR=1, M=1),
    "B": dict(label="recommended", D=4, R=100, S1=25, NCRN=10, L=1, WG=0, KR=1, M=1),
    "B10": dict(label="recommended + batching (gated)", D=4, R=100, S1=25, NCRN=10, L=1, WG=0, KR=1, M=10),
    "C": dict(label="extended", D=4, R=200, S1=25, NCRN=10, L=2, WG=1, KR=2, M=1),
}
E_DESIGN_SEEDS = (1001, 1002, 1003, 1004)   # Phase C n1=2 study seeds, by position
K_DESIGN_SEED = 204                         # P6 anchor quaidsExampleData(500, 204)
N_EQ = 5                                    # batching equivalence replicates per job type
K_CAP_MIN = 15.0                            # proposed per-start CMLMT maxTime in K


def fit_counts(p):
    """Optimized-fit formula for one plan (no retries, no replacements)."""
    D, R, S1, L = p["D"], p["R"], p["S1"], p["L"]
    e = {
        "global_outer": D * R * 3,                  # unrestricted arm; null is an evaluation
        "global_warp": p["WG"] * D * R * 3,
        "gamma_outer": L * D * R * 6,               # gamma-null arm + unrestricted arm
        "gamma_warp": L * D * R * 6,
        "floor_reopt": L * D * S1 * 3,              # gamma-null arm refit at the 1e-10 floor
        "crn_pairs": p["NCRN"] * (3 + 6),           # I2 copy of a global (3) and a gamma (6) pair
        "batch_eq": (N_EQ * (3 + 6) if p["M"] > 1 else 0),
    }
    e["E_total"] = sum(e.values())
    k = {"K_observed": 6, "K_floor_reopt": 3, "K_reps": p["KR"] * (3 + 6)}
    k["K_total"] = sum(k.values())
    return {**e, **k, "total": e["E_total"] + k["K_total"]}


def projection(p, c=None, a=None):
    """Wall-clock projection (seconds) from measured B1/Q0 unit costs."""
    c = c or b1_costs()
    a = a or q0_anchor_costs()
    D, R, S1, L, M = p["D"], p["R"], p["S1"], p["L"], p["M"]
    nG = D * R * (1 + p["WG"]) + (p["NCRN"])          # G-type replicate units
    nGam = 2 * L * D * R + p["NCRN"]                    # Gamma-type units (outer + warp + CRN)
    nfloor = L * D * S1
    neq = N_EQ * 2 if M > 1 else 0                      # unbatched reruns for the gate
    datasets = D * R * (1 + p["WG"]) + 2 * L * D * R + 2 * p["NCRN"]
    out = {}
    for tag in ("mean", "max"):
        g, gm = c["G_" + tag], c["Gam_" + tag]
        # batching removes the per-process overhead c0 for all but 1 in M units
        save = c["c0_mean"] * (1 - 1.0 / M)
        rep = nG * (g - save) + nGam * (gm - save)
        rep += nfloor * 3 * c["Nfit_" + tag]
        rep += (neq // 2) * (g + gm)
        setup = D * c["setup_s"]
        replay = datasets * c["replay_per_dataset_s"]
        jobs = math.ceil(nG / M) + math.ceil(nGam / M) + D + 2 + (neq if M > 1 else 0)
        driver = jobs * c["driver_per_job_s"]
        e_wall = rep + setup + replay
        kf = fit_counts(p)["K_total"]
        k_wall = kf * a["K_fit_" + tag]
        out[tag] = {"E_job_wall_s": e_wall, "E_driver_s": driver, "E_total_s": e_wall + driver,
                    "E_jobs": jobs, "K_wall_s": k_wall, "total_s": e_wall + driver + k_wall}
    # K worst case: every start runs to the proposed per-start time cap
    out["K_cap_worst_s"] = fit_counts(p)["K_total"] * K_CAP_MIN * 60
    # E stop ceiling: 1.25 x the driver-inclusive max projection, up to 15 min
    out["E_ceiling_min"] = 15 * math.ceil(1.25 * out["max"]["E_total_s"] / 60 / 15)
    out["K_ceiling_min"] = 15 * math.ceil((out["K_cap_worst_s"] / 60 + 30) / 15)
    return out


# ---------------------------------------------------------------- seed rule

STREAMS = {1: "outer_state", 2: "outer_obs", 3: "boot_state", 4: "boot_obs", 5: "init_draw"}
SEED_BASE = 70_000_000


def seed(cell, slot, hyp, stream, r):
    """seed = 70,000,000 + cell*1e6 + slot*1e5 + hyp*1e4 + stream*1e3 + r.
    cell 1 = E, 2 = K; slot 1..9 design position; hyp 1 global, 2 gamma;
    stream 1..5 (STREAMS); r 1..999 replicate index. Unique by construction
    and disjoint from every earlier study seed (all < 100,000)."""
    for v, lo, hi in ((cell, 1, 2), (slot, 1, 9), (hyp, 1, 2), (stream, 1, 5), (r, 1, 999)):
        if not (lo <= v <= hi) or int(v) != v:
            raise ValueError("seed component out of range")
    return SEED_BASE + cell * 1_000_000 + slot * 100_000 + hyp * 10_000 + stream * 1_000 + r


def decode(s):
    s -= SEED_BASE
    return (s // 1_000_000, s // 100_000 % 10, s // 10_000 % 10, s // 1_000 % 10, s % 1_000)


def seed_table(p):
    """Every seed a plan can consume, one row per (cell, slot, hyp, r)."""
    rows = []
    for cell, slots, R in ((1, range(1, p["D"] + 1), p["R"]), (2, (1,), p["KR"])):
        for slot in slots:
            design = E_DESIGN_SEEDS[slot - 1] if cell == 1 else K_DESIGN_SEED
            for hyp in (1, 2):
                for r in range(1, R + 1):
                    rows.append({"cell": "E" if cell == 1 else "K", "design_seed": design, "slot": slot,
                                 "hyp": hyp, "r": r,
                                 **{STREAMS[s]: seed(cell, slot, hyp, s, r) for s in STREAMS}})
    return rows


# ---------------------------------------------------------------- MC resolution

def _binom_pmf(n, p):
    """Binomial(n, p) pmf for x = 0..n, computed in log space."""
    if p <= 0.0:
        return [1.0] + [0.0] * n
    if p >= 1.0:
        return [0.0] * n + [1.0]
    lp, lq = math.log(p), math.log1p(-p)
    return [math.exp(math.lgamma(n + 1) - math.lgamma(x + 1) - math.lgamma(n - x + 1) + x * lp + (n - x) * lq)
            for x in range(n + 1)]


def _binom_cdf(x, n, p):
    if x < 0:
        return 0.0
    if x >= n:
        return 1.0
    return min(1.0, sum(_binom_pmf(n, p)[:x + 1]))


def _bisect(f, lo=0.0, hi=1.0):
    """Smallest p in [lo, hi] with f(p) true, f monotone; 1e-12 resolution."""
    for _ in range(45):
        mid = 0.5 * (lo + hi)
        if f(mid):
            hi = mid
        else:
            lo = mid
    return 0.5 * (lo + hi)


def clopper_pearson(x, n, conf=0.95):
    a = (1 - conf) / 2
    lo = 0.0 if x == 0 else _bisect(lambda p: 1 - _binom_cdf(x - 1, n, p) >= a)
    hi = 1.0 if x == n else _bisect(lambda p: _binom_cdf(x, n, p) <= a)
    return lo, hi


def advance_oc(n, alpha, true_sizes, band=None):
    """Operating characteristic of the pooled size criterion: pass iff the
    Clopper-Pearson 95% upper bound for the rejection rate lies in band
    (default [alpha, 2*alpha]): size 2*alpha or more is excluded, and the
    estimate is not so low that nominal alpha is itself excluded. Returns
    P(pass) for each true rate s, treating rejections as independent
    Bernoulli draws (an approximation for warp-speed rejections, which
    share one bootstrap quantile)."""
    band = band or (alpha, 2 * alpha)
    passx = []
    for x in range(int(math.floor(band[1] * n)) + 1):
        hi = clopper_pearson(x, n)[1]
        if band[0] <= hi <= band[1]:
            passx.append(x)
    out = {}
    for s in true_sizes:
        pmf = _binom_pmf(n, s)
        out[s] = sum(pmf[x] for x in passx)
    return {"band": band, "pass_x": (min(passx), max(passx)) if passx else None, "p_pass": out}


def mc_resolution(R_pool, alpha):
    x = round(alpha * R_pool)
    lo, hi = clopper_pearson(x, R_pool)
    return {"R": R_pool, "alpha": alpha, "x": x, "cp_lo": lo, "cp_hi": hi,
            "se": math.sqrt(alpha * (1 - alpha) / R_pool), "quantile_step": 1.0 / R_pool}


# ---------------------------------------------------------------- report

def report():
    c, a, rec = b1_costs(), q0_anchor_costs(), b1_reconcile()
    out = {"b1_costs": c, "q0_anchor": a, "b1_reconcile": rec, "plans": {}}
    for k, p in PLANS.items():
        pools = {"global": p["D"] * p["R"], "gamma": p["D"] * p["R"]}
        out["plans"][k] = {"params": p, "fits": fit_counts(p), "projection": projection(p, c, a),
                           "mc": {h: [mc_resolution(n, al) for al in (0.05, 0.10)] for h, n in pools.items()},
                           "oc_gamma_05": advance_oc(pools["gamma"], 0.05, (0.01, 0.025, 0.05, 0.075, 0.10))}
    return out


def markdown(o):
    c, a, rec = o["b1_costs"], o["q0_anchor"], o["b1_reconcile"]
    L = ["# B2 budget report (generated by b2_budget.py; design arithmetic, not a measurement)", ""]
    L.append(f"B1 reconciliation: recomputed B = 199 projection equals summary.json: **{rec['exact']}** "
             f"(max |diff| {rec['max_abs_diff']:.3g}; total {rec['mine']['total_mean_min']:.4f} / "
             f"{rec['mine']['total_max_min']:.4f} min mean/max; {rec['mine']['optimized_fits']} fits).")
    L.append("")
    L.append("| unit cost (s) | mean | max |")
    L.append("|---|---|---|")
    L.append(f"| G job (sim + eval + 3 unrestricted fits; B1 global replicate) | {c['G_mean']:.4f} | {c['G_max']:.2f} |")
    L.append(f"| Gamma job (sim + 3 gamma-null + 3 unrestricted fits; B1 gamma replicate) | {c['Gam_mean']:.4f} | {c['Gam_max']:.2f} |")
    L.append(f"| one gamma-null refit start (B1 replicate arm 1) | {c['Nfit_mean']:.4f} | {c['Nfit_max']:.3f} |")
    L.append(f"| per-process non-fit overhead c0 (replicate jobs) | {c['c0_mean']:.4f} | |")
    L.append(f"| setup job (observed job minus its fit seconds) | {c['setup_s']:.3f} | |")
    L.append(f"| replay per dataset | {c['replay_per_dataset_s']:.4f} | |")
    L.append(f"| driver overhead per job ({c['measurement_elapsed_s']:.0f} s elapsed - {c['job_wall_sum_s']:.2f} s job walls) / {c['n_jobs']} | {c['driver_per_job_s']:.4f} | |")
    L.append(f"| K start (Q0 P6-anchor unrestricted fit job, n={a['n']}) | {a['K_fit_mean']:.2f} | {a['K_fit_max']:.2f} |")
    L.append("")
    L.append("| plan | D | R | fits E | fits K | E mean / max (h) | K mean / max (h) | K cap worst (h) | E ceiling (min) | K ceiling (min) |")
    L.append("|---|---|---|---|---|---|---|---|---|---|")
    for k, v in o["plans"].items():
        p, f, pr = v["params"], v["fits"], v["projection"]
        L.append(f"| {k} ({p['label']}) | {p['D']} | {p['R']} | {f['E_total']} | {f['K_total']} | "
                 f"{pr['mean']['E_total_s']/3600:.2f} / {pr['max']['E_total_s']/3600:.2f} | "
                 f"{pr['mean']['K_wall_s']/3600:.2f} / {pr['max']['K_wall_s']/3600:.2f} | "
                 f"{pr['K_cap_worst_s']/3600:.2f} | {pr['E_ceiling_min']} | {pr['K_ceiling_min']} |")
    L.append("")
    for k, v in o["plans"].items():
        f = v["fits"]
        L.append(f"- plan {k} fit terms: " + ", ".join(f"{t} {f[t]}" for t in f if t not in ("E_total", "K_total", "total")))
    L.append("")
    L.append("| plan | pooled R per hyp | alpha | expected x | CP 95% CI | pass x range; P(pass) at s = .01/.025/.05/.075/.10 |")
    L.append("|---|---|---|---|---|---|")
    for k, v in o["plans"].items():
        for m in v["mc"]["gamma"]:
            oc = ""
            if m["alpha"] == 0.05:
                oc = (f"x in {v['oc_gamma_05']['pass_x']}; "
                      + " / ".join(f"{x:.3f}" for x in v["oc_gamma_05"]["p_pass"].values()))
            L.append(f"| {k} | {m['R']} | {m['alpha']} | {m['x']} | [{m['cp_lo']:.4f}, {m['cp_hi']:.4f}] | {oc} |")
    return "\n".join(L) + "\n"


def main(argv=None):
    ap = argparse.ArgumentParser()
    ap.add_argument("--json")
    ap.add_argument("--markdown")
    ap.add_argument("--write-seeds")
    ap.add_argument("--plan", default="B", choices=sorted(PLANS))
    args = ap.parse_args(argv)
    o = report()
    if not o["b1_reconcile"]["exact"]:
        print("B2_BUDGET_ERROR B1 projection does not reconcile", file=sys.stderr)
        return 2
    md = markdown(o)
    sys.stdout.write(md)
    if args.markdown:
        with open(args.markdown, "w", newline="\n", encoding="utf-8") as fh:
            fh.write(md)
    if args.json:
        with open(args.json, "w", newline="\n", encoding="utf-8") as fh:
            json.dump(o, fh, indent=2, sort_keys=True, default=str)
            fh.write("\n")
    if args.write_seeds:
        rows = seed_table(PLANS[args.plan])
        with open(args.write_seeds, "w", newline="", encoding="utf-8") as fh:
            w = csv.DictWriter(fh, fieldnames=list(rows[0]), lineterminator="\n")
            w.writeheader()
            w.writerows(rows)
    return 0


if __name__ == "__main__":
    sys.exit(main())
