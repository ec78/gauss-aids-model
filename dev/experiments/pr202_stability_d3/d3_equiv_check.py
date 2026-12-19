"""PR-202 D3: compare the implemented diagnostic's dev-seed outputs
(out/*.csv from d3_equiv_run.e) with the frozen D1 outputs, by the
equivalence criteria of dev/PR202_STABILITY_D2_PROTOCOL.md section 8.2
item 4. Dev seeds 1-30 only; refuses any other seed.

    python -I d3_equiv_check.py   (from this directory)

Exit 0 and "EQUIVALENCE OK" only if every check passes.
"""
import csv
import math
import os
import sys

HERE = os.path.dirname(os.path.abspath(__file__))
D1 = os.path.join(HERE, "..", "pr202_stability_d1", "out")
D3 = os.path.join(HERE, "out")
R8 = [1, 2, 3, 6, 10, 12, 14, 15]     # D1 arm index of each D3 arm 1..8
CRIT_TOL = 0.12

SEED_COLS = ("model,seed,converged,iterations,maxiter,finalErr,symValid,finiteB,bsErr,pfErr,critUser,"
             "homogCrit,critStone,critTrue,tailUp,tailRho,allUp,sameFirstStage,probeRun,probeCritL,"
             "probeCritC,probePfL,probePfC,probeDistL,probeDistC,tUser,tStone,tCrit,tArms,tProbeL,"
             "tProbeC").split(",")
ARM_COLS = "model,seed,arm,converged,iterations,symValid,finite,valid,crit,critGap,coefDist,shareDist".split(",")
D3_SEED_COLS = ("model,seed,status,startStable,applicable,outsideEvidence,nArms,nConverged,nValid,nClusters,"
                "dominated,critUser,critBest,critGap,bestSource,probeRun,probeValid,probeNEligible,probeCrit,"
                "probeGap,cStatus,cConverged,cAtIterCap,cResultValid,cCritValid,cHistoryCaution,cTailRatio,"
                "cIterFracCaution,cIterFrac,tMulti").split(",")
D3_ARM_COLS = "model,seed,arm,converged,valid,iterations,crit,cluster,coefDist,shareDist".split(",")


def num(x):
    x = x.strip()
    return None if x in (".", "") else float(x)


def read(path, cols):
    out = []
    with open(path, newline="") as fh:
        for row in csv.reader(fh):
            if not row:
                continue
            d = {c: num(v) for c, v in zip(cols, row)}
            if not 1 <= d["seed"] <= 30:
                sys.exit(f"seed {d['seed']} in {path} is not a development seed -- STOP")
            out.append(d)
    return out


fails = []


def check(cond, msg):
    if not cond:
        fails.append(msg)


def close(a, b, tol):
    if a is None or b is None:
        return a is None and b is None
    return abs(a - b) <= tol


maxd = {"critUser": 0.0, "armCrit": 0.0, "probeCrit": 0.0, "tailRatio": 0.0}
table = {}
for q in (0, 1):
    s1 = {int(r["seed"]): r for r in read(os.path.join(D1, f"seeds_m{q}.csv"), SEED_COLS)}
    a1 = {(int(r["seed"]), int(r["arm"])): r for r in read(os.path.join(D1, f"arms_m{q}.csv"), ARM_COLS)}
    s3 = {int(r["seed"]): r for r in read(os.path.join(D3, f"seeds_m{q}.csv"), D3_SEED_COLS)}
    a3 = {(int(r["seed"]), int(r["arm"])): r for r in read(os.path.join(D3, f"arms_m{q}.csv"), D3_ARM_COLS)}
    check(sorted(s1) == list(range(1, 31)) and sorted(s3) == list(range(1, 31)), f"m{q}: seed sets differ")
    pops = {"SW": [], "UO": [], "CC": [], "NC": []}
    for seed in range(1, 31):
        d1, d3 = s1[seed], s3[seed]
        tag = f"m{q} seed {seed}"
        # critUser within 1e-10 (all seeds, converged or not)
        check(close(d3["critUser"], d1["critUser"], 1e-10), f"{tag}: critUser {d3['critUser']} vs D1 {d1['critUser']}")
        if d3["critUser"] is not None and d1["critUser"] is not None:
            maxd["critUser"] = max(maxd["critUser"], abs(d3["critUser"] - d1["critUser"]))
        # arm 1 = the caller's fit
        a = a3[(seed, 1)]
        check(a["converged"] == d1["converged"] and a["iterations"] == d1["iterations"], f"{tag}: arm 1 conv/iter")
        # cheap tier tailRatio = D1 tailRho
        check(close(d3["cTailRatio"], d1["tailRho"], 1e-12), f"{tag}: tailRatio {d3['cTailRatio']} vs {d1['tailRho']}")
        if d3["cTailRatio"] is not None and d1["tailRho"] is not None:
            maxd["tailRatio"] = max(maxd["tailRatio"], abs(d3["cTailRatio"] - d1["tailRho"]))
        conv = d1["converged"] == 1
        if not conv:
            check(d3["status"] == 1 and d3["startStable"] == 0 and d3["cStatus"] == 1 and d3["probeRun"] == 0,
                  f"{tag}: non-converged seed must be status 1 in both tiers, probe not run")
            pops["NC"].append(seed)
            continue
        # R8 arms: converged/iterations identical, critExact within 1e-10
        for arm in range(1, 9):
            x3, x1 = a3[(seed, arm)], a1[(seed, R8[arm - 1])]
            check(x3["converged"] == x1["converged"] and x3["iterations"] == x1["iterations"],
                  f"{tag} arm {arm}: conv/iter {x3['converged']}/{x3['iterations']} vs D1 arm {R8[arm-1]} {x1['converged']}/{x1['iterations']}")
            check(x3["valid"] == x1["valid"], f"{tag} arm {arm}: valid {x3['valid']} vs {x1['valid']}")
            check(close(x3["crit"], x1["crit"], 1e-10), f"{tag} arm {arm}: crit {x3['crit']} vs {x1['crit']}")
            if x3["crit"] is not None and x1["crit"] is not None:
                maxd["armCrit"] = max(maxd["armCrit"], abs(x3["crit"] - x1["crit"]))
        # probe: probeCrit within 1e-8 of D1 probeCritL
        check(close(d3["probeCrit"], d1["probeCritL"], 1e-8), f"{tag}: probeCrit {d3['probeCrit']} vs {d1['probeCritL']}")
        if d3["probeCrit"] is not None and d1["probeCritL"] is not None:
            maxd["probeCrit"] = max(maxd["probeCrit"], abs(d3["probeCrit"] - d1["probeCritL"]))
        bs, pf = d1["bsErr"], d1["pfErr"]
        pop = "SW" if pf > 1 else ("UO" if bs > 1 else "CC")
        pops[pop].append((seed, int(d3["startStable"]), d3["probeGap"]))
    table[q] = pops

# Dev classification table of protocol section 5
expect = {
    0: {"SW": {15: 0, 18: 0}, "UO": {22: 1}},
    1: {"SW": {3: 0, 5: 0, 10: 0, 23: 0}, "UO": {8: 0, 22: 1}},
}
print("Dev classification at critTol = 0.12 (startStable = 0 means flagged)")
for q in (0, 1):
    name = "AIDS" if q == 0 else "QUAIDS"
    pops = table[q]
    sw = {s: st for s, st, _ in pops["SW"]}
    uo = {s: st for s, st, _ in pops["UO"]}
    cc = [(s, st, g) for s, st, g in pops["CC"]]
    check(sw == expect[q]["SW"], f"{name}: SW set/flags {sw} vs {expect[q]['SW']}")
    check(uo == expect[q]["UO"], f"{name}: UO set/flags {uo} vs {expect[q]['UO']}")
    ccFlag = sum(1 for _, st, _ in cc if st == 0)
    check(ccFlag == 0, f"{name}: {ccFlag} clean-correct seeds flagged")
    print(f"  {name}: SW detected {sum(1 for v in sw.values() if v == 0)}/{len(sw)} {sorted(sw)}; "
          f"UO detected {sum(1 for v in uo.values() if v == 0)}/{len(uo)} {sorted(uo)}; "
          f"CC flagged {ccFlag}/{len(cc)} (max probeGap {max(g for _, _, g in cc):.4f}); NC {len(pops['NC'])}")
check(len(table[0]["CC"]) == 13 and len(table[1]["CC"]) == 6, "clean-correct counts differ from D1 (13 / 6)")

print("max |D3 - D1|: " + ", ".join(f"{k} {v:.3e}" for k, v in maxd.items()))
if fails:
    print(f"EQUIVALENCE FAILED ({len(fails)} problems)")
    for f in fails:
        print("  " + f)
    sys.exit(1)
print("EQUIVALENCE OK")
