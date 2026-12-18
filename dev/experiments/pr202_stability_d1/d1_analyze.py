"""PR-202 D1 analysis (dev seeds 1-30). Reads out/seeds_m*.csv,
out/arms_m*.csv, out/probe_m*.csv; writes out/d1_tables.md and
out/d1_summary.json. Definitions: README.md (prespecified).
Usage (from this directory): python -I d1_analyze.py  [model ...] (default both)"""
import json
import math
import os
import sys

import numpy as np
from scipy.stats import beta

HERE = os.path.dirname(os.path.abspath(__file__))
OUT = os.path.join(HERE, "out")
MODELS = {0: "AIDS", 1: "QUAIDS"}
TOLS = [0.0, 1e-6, 1e-4, 1e-3, 1e-2, 0.1, 1.0]
COEF_TOL, SHARE_TOL = 0.05, 1e-3
R8 = [1, 2, 3, 6, 10, 12, 14, 15]
R17 = list(range(1, 18))
SEED_COLS = ("model,seed,converged,iterations,maxiter,finalErr,symValid,finiteB,bsErr,pfErr,critUser,"
             "homogCrit,critStone,critTrue,tailUp,tailRho,allUp,sameFirstStage,probeRun,probeCritL,"
             "probeCritC,probePfL,probePfC,probeDistL,probeDistC,tUser,tStone,tCrit,tArms,tProbeL,"
             "tProbeC").split(",")
ARM_COLS = ("model,seed,arm,converged,iterations,symValid,finite,valid,crit,critGap,coefDist,shareDist,"
            "bsErr,pfErr,wall").split(",")
PROBE_COLS = "model,seed,method,start,retcode,eligible,crit,critGap,pfErr,coefDist,wall".split(",")


def read(path):
    rows = []
    with open(path) as fh:
        for t in fh:
            rows.append([float("nan") if x == "." else float(x) for x in t.strip().split(",")])
    return rows


def cp(k, n):
    if n == 0:
        return (float("nan"), float("nan"))
    lo = 0.0 if k == 0 else beta.ppf(0.025, k, n - k + 1)
    hi = 1.0 if k == n else beta.ppf(0.975, k + 1, n - k)
    return (lo, hi)


def nclusters(arms):
    """single linkage on 'not distinct' among valid arms"""
    k = len(arms)
    if k == 0:
        return 0
    parent = list(range(k))

    def find(i):
        while parent[i] != i:
            parent[i] = parent[parent[i]]
            i = parent[i]
        return i
    for i in range(k):
        for j in range(i + 1, k):
            dc = np.max(np.abs(arms[i]["vec"] - arms[j]["vec"]))
            ds = np.max(np.abs(arms[i]["shr"] - arms[j]["shr"]))
            if not (dc > COEF_TOL or ds > SHARE_TOL):
                parent[find(i)] = find(j)
    return len({find(i) for i in range(k)})


def load(m):
    seeds = [dict(zip(SEED_COLS, r)) for r in read(os.path.join(OUT, f"seeds_m{m}.csv"))]
    arms = {}
    n1 = 4
    for r in read(os.path.join(OUT, f"arms_m{m}.csv")):
        d = dict(zip(ARM_COLS, r[:15]))
        d["shr"] = np.array(r[15:15 + n1])
        d["vec"] = np.array(r[15 + n1:])
        arms.setdefault(int(d["seed"]), {})[int(d["arm"])] = d
    probe = {}
    p = os.path.join(OUT, f"probe_m{m}.csv")
    if os.path.exists(p):
        for r in read(p):
            d = dict(zip(PROBE_COLS, r))
            probe.setdefault(int(d["seed"]), []).append(d)
    for s in seeds:
        s["seed"] = int(s["seed"])
        s["conv"] = s["converged"] == 1
        s["wrong"] = s["conv"] and s["bsErr"] > 1.0
        s["correct"] = s["conv"] and s["bsErr"] <= 1.0
        s["pfWrong"] = s["conv"] and s["pfErr"] > 1.0
        a = arms[s["seed"]]
        for name, cfg in (("R8", R8), ("R17", R17)):
            valid = [a[i] for i in cfg if a[i]["valid"] == 1]
            s[f"{name}_nValid"] = len(valid)
            s[f"{name}_nConv"] = sum(a[i]["converged"] == 1 for i in cfg)
            s[f"{name}_nClusters"] = nclusters(valid)
            others = [v["crit"] for v in valid]
            s[f"{name}_gap"] = (max(others) - s["critUser"]) if others else float("nan")
            s[f"{name}_anyCorrectArm"] = any(v["bsErr"] <= 1.0 for v in valid)
            s[f"{name}_wall"] = sum(a[i]["wall"] for i in cfg)
            best = max(valid, key=lambda v: (v["crit"], -v["arm"])) if valid else None
            s[f"{name}_bestArmBsErr"] = best["bsErr"] if best else float("nan")
        s["stoneGap"] = s["critStone"] - s["critUser"]
        pl = s["probeCritL"]
        pc = s["probeCritC"]
        if m == 0:
            s["probeCrit"] = pl
            s["probePf"] = s["probePfL"]
        else:
            cands = [(c, pf) for c, pf in ((pl, s["probePfL"]), (pc, s["probePfC"])) if not math.isnan(c)]
            s["probeCrit"] = max(cands)[0] if cands else float("nan")
            s["probePf"] = max(cands)[1] if cands else float("nan")
        s["probeGap"] = s["probeCrit"] - s["critUser"]
        s["probeGapL"] = pl - s["critUser"]
        s["probeTime"] = s["tProbeL"] + s["tProbeC"]
        s["truthGap"] = s["critTrue"] - s["critUser"]
    return seeds, arms, probe


def gt(x, tol):
    """dominance test with inclusive tolerance: flagged iff gap > tol; NaN never flags"""
    return (not math.isnan(x)) and x > tol


def rate(seeds, flag):
    w = [s for s in seeds if s["wrong"]]
    c = [s for s in seeds if s["correct"]]
    kw = sum(bool(flag(s)) for s in w)
    kc = sum(bool(flag(s)) for s in c)
    return kw, len(w), kc, len(c)


def fmt_rate(k, n):
    if n == 0:
        return "-"
    lo, hi = cp(k, n)
    return f"{k}/{n} [{lo:.2f}, {hi:.2f}]"


def md(header, rows):
    out = ["| " + " | ".join(header) + " |", "|" + "---|" * len(header)]
    out += ["| " + " | ".join(str(x) for x in r) + " |" for r in rows]
    return "\n".join(out)


def g(x, d=4):
    if isinstance(x, float) and math.isnan(x):
        return "."
    if isinstance(x, float):
        if x != 0 and (abs(x) < 1e-3 or abs(x) >= 1e4):
            return f"{x:.2e}"
        return f"{x:.{d}f}"
    return str(x)


def main():
    L = ["# PR-202 D1 tables (generated by d1_analyze.py; dev seeds 1-30 only)", ""]
    summary = {}
    models = [int(x) for x in sys.argv[1:]] or [0, 1]
    for m in models:
        seeds, arms, probe = load(m)
        name = MODELS[m]
        conv = [s for s in seeds if s["conv"]]
        S = summary[name] = {}
        S["nSeeds"] = len(seeds)
        S["nConverged"] = len(conv)
        S["nWrong"] = sum(s["wrong"] for s in seeds)
        S["nCorrect"] = sum(s["correct"] for s in seeds)
        S["wrongSeeds"] = [s["seed"] for s in seeds if s["wrong"]]
        S["sameFirstStageAll"] = all(s["sameFirstStage"] == 1 for s in seeds)
        S["maxAbsHomogCritMinusCritUser"] = max(abs(s["homogCrit"] - s["critUser"]) for s in conv)
        L += [f"## {name}", "",
              f"Seeds {len(seeds)}; caller converged {len(conv)} (wrong {S['nWrong']}, correct "
              f"{S['nCorrect']}); never converged {len(seeds) - len(conv)}. First stage identical "
              f"across caller/Stone/probe on every seed: {S['sameFirstStageAll']}. "
              f"max |homogCrit - critUser| at converged fits: {g(S['maxAbsHomogCritMinusCritUser'])}.", ""]

        # ---- per-seed table ----
        rows = []
        for s in conv:
            rows.append([s["seed"], "WRONG" if s["wrong"] else "correct", g(s["bsErr"], 3), g(s["pfErr"], 3),
                         int(s["iterations"]), int(s["tailUp"]) if not math.isnan(s["tailUp"]) else ".",
                         g(s["tailRho"], 3), g(s["stoneGap"]), s["R8_nClusters"], s["R17_nClusters"],
                         f"{s['R17_nValid']}/17", g(s["R8_gap"]), g(s["R17_gap"]),
                         g(s["probeGapL"]), g(s["probeGap"]), g(s["probePf"], 3), g(s["truthGap"])])
        L += ["### Per-seed (caller-converged fits)", "",
              md(["seed", "label", "bsErr", "pfErr", "iter", "tailUp", "tailRho", "Stone gap",
                  "R8 clus", "R17 clus", "R17 valid", "R8 dom gap", "R17 dom gap", "probe L16 gap",
                  "probe gap" + (" (L16+C16)" if m else " (L16)"), "probe pfErr", "truth gap"], rows), ""]

        # ---- label disagreements ----
        dis = [s for s in conv if s["wrong"] != s["pfWrong"]]
        S["labelDisagreements"] = [{"seed": s["seed"], "bsErr": s["bsErr"], "pfErr": s["pfErr"]} for s in dis]
        L += ["### Primary (bS, incl. u) vs secondary (E0 pfErr, excl. u) label disagreements", ""]
        if dis:
            L += [md(["seed", "bsErr", "pfErr", "primary", "secondary"],
                     [[s["seed"], g(s["bsErr"], 3), g(s["pfErr"], 3), "wrong" if s["wrong"] else "correct",
                       "wrong" if s["pfWrong"] else "correct"] for s in dis]), ""]
        else:
            L += ["None among caller-converged fits.", ""]

        # ---- per-signal rates ----
        sig = [
            ("C1 (iterations == maxiter)", lambda s: s["iterations"] >= s["maxiter"]),
            ("C2 (invalid result / criterion)", lambda s: s["finiteB"] != 1 or s["symValid"] != 1 or math.isnan(s["critUser"])),
            ("C3a (tail increase)", lambda s: (not math.isnan(s["tailUp"])) and s["tailUp"] > 0),
            ("C3b (tail ratio > 0.9)", lambda s: (not math.isnan(s["tailRho"])) and s["tailRho"] > 0.9),
            ("C4 (iterations > 80)", lambda s: s["iterations"] > 80),
            ("R8 clustering (nClusters > 1)", lambda s: s["R8_nClusters"] > 1),
            ("R17 clustering (nClusters > 1)", lambda s: s["R17_nClusters"] > 1),
            ("R8 arm failure (nValid < 8; design status 6)", lambda s: s["R8_nValid"] < 8),
            ("R17 arm failure (nValid < 17; design status 6)", lambda s: s["R17_nValid"] < 17),
        ]
        rows = []
        S["signals"] = {}
        for lab, f in sig:
            kw, nw, kc, nc = rate(seeds, f)
            S["signals"][lab] = [kw, nw, kc, nc]
            rows.append([lab, fmt_rate(kw, nw), fmt_rate(kc, nc)])
        L += ["### Per-signal detection / false alarm (tolerance-free signals)", "",
              md(["signal", "detected wrong [95% CP]", "false alarm on correct [95% CP]"], rows), ""]

        doms = [("C5 Stone dominance", "stoneGap"), ("R8 restart dominance", "R8_gap"),
                ("R17 restart dominance", "R17_gap")]
        if m == 1:
            doms += [("probe dominance L16", "probeGapL")]
        doms += [("probe dominance " + ("L16+C16" if m else "L16"), "probeGap")]
        rows = []
        S["dominance"] = {}
        for lab, key in doms:
            for tol in TOLS:
                kw, nw, kc, nc = rate(seeds, lambda s: gt(s[key], tol))
                S["dominance"].setdefault(lab, {})[str(tol)] = [kw, nw, kc, nc]
                rows.append([lab, g(tol), fmt_rate(kw, nw), fmt_rate(kc, nc)])
        L += ["### Dominance signals by critTol (flag iff gap > critTol)", "",
              md(["signal", "critTol", "detected wrong", "false alarm on correct"], rows), ""]

        # combined startStable = 0
        combos = [
            ("R8 (cluster or dominance)", lambda s, t: s["R8_nClusters"] > 1 or gt(s["R8_gap"], t)),
            ("R17 (cluster or dominance)", lambda s, t: s["R17_nClusters"] > 1 or gt(s["R17_gap"], t)),
            ("R8 + probe", lambda s, t: s["R8_nClusters"] > 1 or gt(s["R8_gap"], t) or gt(s["probeGap"], t)),
            ("R17 + probe", lambda s, t: s["R17_nClusters"] > 1 or gt(s["R17_gap"], t) or gt(s["probeGap"], t)),
            ("probe only", lambda s, t: gt(s["probeGap"], t)),
        ]
        rows = []
        S["startStable0"] = {}
        for lab, f in combos:
            for tol in TOLS:
                kw, nw, kc, nc = rate(seeds, lambda s: f(s, tol))
                S["startStable0"].setdefault(lab, {})[str(tol)] = [kw, nw, kc, nc]
                rows.append([lab, g(tol), fmt_rate(kw, nw), fmt_rate(kc, nc)])
        L += ["### Combined multi-start rule (startStable = 0), by critTol", "",
              md(["configuration", "critTol", "detected wrong", "false alarm on correct"], rows), ""]

        # critGap distribution at correct fits
        rows = []
        S["gapAtCorrect"] = {}
        S["gapAtWrong"] = {}
        for lab, key in doms:
            gc = sorted(s[key] for s in seeds if s["correct"] and not math.isnan(s[key]))
            gw = sorted(s[key] for s in seeds if s["wrong"] and not math.isnan(s[key]))
            S["gapAtCorrect"][lab] = gc
            S["gapAtWrong"][lab] = gw
            rows.append([lab, len(gc), g(gc[0]) if gc else ".", g(float(np.median(gc))) if gc else ".",
                         g(gc[-1]) if gc else ".", len(gw), g(gw[0]) if gw else ".", g(gw[-1]) if gw else "."])
        L += ["### critGap distribution (candidate crit - critUser)", "",
              md(["source", "n correct", "min", "median", "max", "n wrong", "min", "max"], rows), ""]

        # Q3: wrong cases where all restarts agree
        rows = []
        for s in seeds:
            if not s["wrong"]:
                continue
            rows.append([s["seed"], f"{s['R8_nValid']}/8", s["R8_nClusters"], f"{s['R17_nValid']}/17",
                         s["R17_nClusters"], "yes" if s["R17_anyCorrectArm"] else "no", g(s["R8_gap"]),
                         g(s["R17_gap"]), g(s["R17_bestArmBsErr"], 3), g(s["probeGap"]), g(s["probePf"], 3)])
        L += ["### Wrong cases: do restarts agree, and does anything dominate?", "",
              md(["seed", "R8 valid", "R8 clusters", "R17 valid", "R17 clusters", "some valid R17 arm correct",
                  "R8 dom gap", "R17 dom gap", "R17 best-crit arm bsErr", "probe gap", "probe best pfErr"], rows), ""]
        S["wrongAllRestartsAgreeR17"] = [s["seed"] for s in seeds if s["wrong"] and s["R17_nClusters"] == 1]
        # probe eligibility
        rows = []
        for s in conv:
            pr = probe.get(s["seed"], [])
            el = {meth: sum(1 for d in pr if d["method"] == meth and d["eligible"] == 1) for meth in (2, 3)}
            cbeatl = (not math.isnan(s["probeCritC"])) and (math.isnan(s["probeCritL"]) or s["probeCritC"] > s["probeCritL"])
            rows.append([s["seed"], el[2], el[3] if m == 1 else "-", ("yes" if cbeatl else "no") if m == 1 else "-",
                         g(s["probePf"], 3)])
        L += ["### Probe eligibility (eligible starts of 16) and whether C16 improved on L16", "",
              md(["seed", "L16 eligible", "C16 eligible", "C16 best > L16 best", "probe best pfErr"], rows), ""]
        S["wrongAllRestartsAgreeR8"] = [s["seed"] for s in seeds if s["wrong"] and s["R8_nClusters"] == 1]

        # cost
        def med(key, pool):
            v = [s[key] for s in pool if not math.isnan(s[key])]
            return (float(np.median(v)), float(np.max(v))) if v else (float("nan"), float("nan"))
        rows = []
        S["cost"] = {}
        for lab, key, pool in (("caller fit", "tUser", seeds), ("Stone fit (C5)", "tStone", seeds),
                               ("criterion evaluation", "tCrit", seeds),
                               ("R8 arms (incl. caller)", "R8_wall", seeds), ("R17 arms (incl. caller)", "R17_wall", seeds),
                               ("probe L16", "tProbeL", conv), ("probe C16", "tProbeC", conv),
                               ("probe total", "probeTime", conv)):
            if m == 0 and key == "tProbeC":
                continue
            md_, mx = med(key, pool)
            S["cost"][lab] = {"median": md_, "max": mx, "n": len(pool)}
            rows.append([lab, len(pool), g(md_, 3), g(mx, 3)])
        L += ["### Cost per seed (wall seconds, single process, descriptive)", "",
              md(["component", "n seeds", "median", "max"], rows), ""]

    with open(os.path.join(OUT, "d1_tables.md"), "w", encoding="utf-8") as fh:
        fh.write("\n".join(L) + "\n")
    with open(os.path.join(OUT, "d1_summary.json"), "w", encoding="utf-8") as fh:
        json.dump(summary, fh, indent=1, sort_keys=True)
    print("\n".join(L))


if __name__ == "__main__":
    main()
