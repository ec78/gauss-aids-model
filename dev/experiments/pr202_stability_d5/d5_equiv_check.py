"""PR-202 D5 prerequisite 4, equivalence check E (protocol section 8.2):
the shipped quaidsStabilityMultiStart() on dev seeds 1-30, both models
(out/dev/, from run_d5.ps1 -Mode dev), against the frozen D1 outputs:

- critUser within 1e-10 of seeds_m*.csv;
- R8 arms' converged/iterations identical to arms_m*.csv arms
  1, 2, 3, 6, 10, 12, 14, 15, and their critExact within 1e-10;
- probeCrit within 1e-8 of probeCritL;
- the dev classification table of protocol section 5 exactly.

Also checked (integrity, not part of E's definition): the harness labels
bsErr/pfErr equal D1's within 1e-12, cheap-tier tailRatio equals D1's
tailRho, and every non-converged seed is status 1 in both tiers.

    python -I d5_equiv_check.py      (from this directory)

Exit 0 and "EQUIVALENCE OK" only if every check passes.
"""
import csv
import os
import sys

sys.path.insert(0, os.path.dirname(os.path.abspath(__file__)))  # -I omits the script directory
from d5_lib import load_set, num, population, check_constants

HERE = os.path.dirname(os.path.abspath(__file__))
D1 = os.path.join(HERE, "..", "pr202_stability_d1", "out")
R8 = [1, 2, 3, 6, 10, 12, 14, 15]
D1_SEED_COLS = ("model,seed,converged,iterations,maxiter,finalErr,symValid,finiteB,bsErr,pfErr,critUser,"
                "homogCrit,critStone,critTrue,tailUp,tailRho,allUp,sameFirstStage,probeRun,probeCritL,"
                "probeCritC,probePfL,probePfC,probeDistL,probeDistC,tUser,tStone,tCrit,tArms,tProbeL,"
                "tProbeC").split(",")
D1_ARM_COLS = "model,seed,arm,converged,iterations,symValid,finite,valid,crit,critGap,coefDist,shareDist".split(",")

# protocol section 5 dev classification: seed -> startStable expected
EXPECT = {
    0: {"SW": {15: 0, 18: 0}, "UO": {22: 1}, "CC_n": 13},
    1: {"SW": {3: 0, 5: 0, 10: 0, 23: 0}, "UO": {8: 0, 22: 1}, "CC_n": 6},
}


def read_d1(path, cols):
    out = []
    with open(path, newline="") as fh:
        for row in csv.reader(fh):
            if row:
                d = {c: num(v) for c, v in zip(cols, row)}
                if not 1 <= d["seed"] <= 30:
                    sys.exit(f"seed {d['seed']} in {path} is not a development seed -- STOP")
                out.append(d)
    return out


def close(a, b, tol):
    if a is None or b is None:
        return a is None and b is None
    return abs(a - b) <= tol


def main():
    fails = []

    def check(cond, msg):
        if not cond:
            fails.append(msg)

    recs = load_set(os.path.join(HERE, "out"), "dev")
    maxd = {"critUser": 0.0, "armCrit": 0.0, "probeCrit": 0.0, "labels": 0.0}
    print("Dev classification at critTol = 0.12 (startStable = 0 means flagged)")
    for q in (0, 1):
        name = "AIDS" if q == 0 else "QUAIDS"
        s1 = {int(r["seed"]): r for r in read_d1(os.path.join(D1, f"seeds_m{q}.csv"), D1_SEED_COLS)}
        a1 = {(int(r["seed"]), int(r["arm"])): r for r in read_d1(os.path.join(D1, f"arms_m{q}.csv"), D1_ARM_COLS)}
        pops = {"SW": {}, "UO": {}, "CC": [], "NC": [], "LM": []}
        for seed in range(1, 31):
            r, d1 = recs[(q, seed)], s1[seed]
            tag = f"m{q} seed {seed}"
            check(check_constants(r), f"{tag}: constants differ from protocol section 4.5")
            check(close(r["critUser"], d1["critUser"], 1e-10), f"{tag}: critUser {r['critUser']} vs D1 {d1['critUser']}")
            if r["critUser"] is not None and d1["critUser"] is not None:
                maxd["critUser"] = max(maxd["critUser"], abs(r["critUser"] - d1["critUser"]))
            for k in ("bsErr", "pfErr"):
                check(close(r[k], d1[k], 1e-12), f"{tag}: label {k} {r[k]} vs D1 {d1[k]}")
                if r[k] is not None and d1[k] is not None:
                    maxd["labels"] = max(maxd["labels"], abs(r[k] - d1[k]))
            check(r["converged"] == d1["converged"] and r["iterations"] == d1["iterations"], f"{tag}: caller conv/iter")
            check(close(r["cTailRatio"], d1["tailRho"], 1e-12), f"{tag}: tailRatio {r['cTailRatio']} vs {d1['tailRho']}")
            arm1 = r["arms"][0]
            check(arm1["converged"] == d1["converged"] and arm1["iterations"] == d1["iterations"], f"{tag}: arm 1 conv/iter")
            if d1["converged"] != 1:
                check(r["status"] == 1 and r["startStable"] == 0 and r["cStatus"] == 1 and r["probeRun"] == 0,
                      f"{tag}: non-converged seed must be status 1 in both tiers, probe not run")
                pops["NC"].append(seed)
                continue
            for arm in range(1, 9):
                x5, x1 = r["arms"][arm - 1], a1[(seed, R8[arm - 1])]
                check(x5["converged"] == x1["converged"] and x5["iterations"] == x1["iterations"],
                      f"{tag} arm {arm}: conv/iter {x5['converged']}/{x5['iterations']} vs D1 arm {R8[arm-1]} "
                      f"{x1['converged']}/{x1['iterations']}")
                check(x5["valid"] == x1["valid"], f"{tag} arm {arm}: valid {x5['valid']} vs {x1['valid']}")
                check(close(x5["crit"], x1["crit"], 1e-10), f"{tag} arm {arm}: crit {x5['crit']} vs {x1['crit']}")
                if x5["crit"] is not None and x1["crit"] is not None:
                    maxd["armCrit"] = max(maxd["armCrit"], abs(x5["crit"] - x1["crit"]))
            check(close(r["probeCrit"], d1["probeCritL"], 1e-8), f"{tag}: probeCrit {r['probeCrit']} vs {d1['probeCritL']}")
            if r["probeCrit"] is not None and d1["probeCritL"] is not None:
                maxd["probeCrit"] = max(maxd["probeCrit"], abs(r["probeCrit"] - d1["probeCritL"]))
            pop = population(r)
            if pop in ("SW", "UO"):
                pops[pop][seed] = int(r["startStable"])
            else:
                pops[pop].append((seed, int(r["startStable"]), r["probeGap"]))
        ex = EXPECT[q]
        check(pops["SW"] == ex["SW"], f"{name}: SW set/flags {pops['SW']} vs {ex['SW']}")
        check(pops["UO"] == ex["UO"], f"{name}: UO set/flags {pops['UO']} vs {ex['UO']}")
        check(len(pops["CC"]) == ex["CC_n"], f"{name}: {len(pops['CC'])} clean-correct seeds, expected {ex['CC_n']}")
        check(not pops["LM"], f"{name}: label-missing seeds {pops['LM']}")
        cc_flag = sum(1 for _, st, _ in pops["CC"] if st == 0)
        check(cc_flag == 0, f"{name}: {cc_flag} clean-correct seeds flagged")
        print(f"  {name}: SW detected {sum(1 for v in pops['SW'].values() if v == 0)}/{len(pops['SW'])} "
              f"{sorted(pops['SW'])}; UO detected {sum(1 for v in pops['UO'].values() if v == 0)}/{len(pops['UO'])} "
              f"{sorted(pops['UO'])}; CC flagged {cc_flag}/{len(pops['CC'])} "
              f"(max probeGap {max(g for _, _, g in pops['CC']):.4f}); NC {len(pops['NC'])}")
    print("max |D5 - D1|: " + ", ".join(f"{k} {v:.3e}" for k, v in maxd.items()))
    if fails:
        print(f"EQUIVALENCE FAILED ({len(fails)} problems)")
        for f in fails:
            print("  " + f)
        return 1
    print("EQUIVALENCE OK")
    return 0


if __name__ == "__main__":
    sys.exit(main())
