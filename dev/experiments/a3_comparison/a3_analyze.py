"""a3_analyze.py -- descriptive tables for the A3 comparison (README.md).

Usage (from this directory):
    python -I a3_analyze.py [--out out] [--pilot out_pilot]
Reads every REP row of <out>/c*.txt (partial copies included, duplicates
must agree), writes <out>/analysis/tables.md and summary.json. With
--pilot, also compares the pilot rows (same seeds) with the study rows,
excluding the wall-time columns (determinism check).

Exploratory: the tables describe what happened on these seeds. No
threshold here is a gate and nothing is a claim.
"""
import argparse, glob, json, math, os, statistics, sys

BLK = ["all", "int", "gam", "bet", "u"]
REP_COLS = (
    ["c", "r", "seed", "catId", "T", "N", "L",
     "qConv", "qIter", "qFinalErr", "qHomogCritRep", "qSymcCritRep", "qSymValid", "wallQ",
     "lConv", "lIter", "lFinalErr", "wallL",
     "mOk", "mStatus", "mSelStart", "mNEligible", "mIter", "mGnorm", "mMargin", "mNearTie", "mExactTies", "mCritRep",
     "hOk", "hStatus", "hSelStart", "hNEligible", "hIter", "hGnorm", "hMargin", "hNearTie", "hCritRep", "wallM",
     "uSame", "uMax",
     "critMS", "critMH", "critQS", "critQH", "critLS", "critLH"]
    + ["dS_" + b for b in BLK] + ["dH_" + b for b in BLK] + ["dSL_" + b for b in BLK]
    + ["dHL_" + b for b in BLK] + ["dQL_" + b for b in BLK]
    + ["pfMS", "pfMH", "pfQS", "pfQH", "pfLS", "pfLH", "asymMS", "asymQS", "asymLS",
       "gMS", "gQS", "gLS", "gMH", "gQH", "gLH", "rtMax"]
)
WALL = {"wallQ", "wallL", "wallM"}
CELLS = {  # c: (label, catalogue id, T)
    1: ("D01 BASE-AIDS", 1, 3000), 2: ("D01, T = 1000", 1, 1000), 3: ("D01, T = 250", 1, 250),
    4: ("D06 SMALL-T100", 6, 100), 5: ("D03 N3", 3, 3000), 6: ("D04 N10", 4, 3000),
    7: ("D08 PRICE-LOW", 8, 3000), 8: ("D09 PRICE-HIGH", 9, 3000), 9: ("D10 IV-MODERATE", 10, 3000),
    10: ("D11 IV-WEAK", 11, 3000), 11: ("D12 IV-VERYWEAK", 12, 3000), 12: ("D13 EXOG-NULL", 13, 3000),
    13: ("D15 CURV-INTERIOR", 15, 3000), 14: ("D16 CURV-BOUNDARY", 16, 3000),
    15: ("D17 SHARE-BOUNDARY", 17, 3000), 16: ("D18 MISSPEC-QUAIDS (AIDS fit)", 18, 3000),
    17: ("D21 HET", 21, 3000), 18: ("D22 CLUSTER", 22, 3000), 19: ("D23 IV-L3", 23, 3000),
    20: ("D24 CURV-VIOLATED", 24, 3000),
}
# descriptive bands used only to count rows in the tables (not gates)
CRIT_TIE = 1e-8      # |criterion difference| at or below this: "same objective value"
COEF_SAME = 1e-6     # max |coefficient difference| at or below this: "same point"
H_OUTLIER = 1e-3     # Table 7 lists H differences above this (set after study cell 1; see README.md section 4)


def num(s):
    s = s.strip()
    if s in (".", ""):
        return None
    v = float(s)
    return None if math.isnan(v) else v


def read_dir(d):
    reps, raw = {}, {}
    files = sorted(glob.glob(os.path.join(d, "c*.txt")) + glob.glob(os.path.join(d, "c*.txt.partial*")))
    for f in files:
        with open(f, encoding="ascii") as fh:
            for line in fh:
                if not line.startswith("REP,"):
                    continue
                parts = line.rstrip("\n").split(",")[1:]
                if len(parts) != len(REP_COLS):
                    sys.exit("A3 ANALYZE: %s has a REP row with %d fields, expected %d" % (f, len(parts), len(REP_COLS)))
                row = dict(zip(REP_COLS, map(num, parts)))
                key = (int(row["c"]), int(row["r"]))
                if key in raw and raw[key] != parts:
                    sys.exit("A3 ANALYZE: replication %s appears twice with different content" % (key,))
                raw[key] = parts
                reps[key] = row
    return reps, raw


def med(xs):
    xs = [x for x in xs if x is not None]
    return statistics.median(xs) if xs else None


def mx(xs):
    xs = [x for x in xs if x is not None]
    return max(xs) if xs else None


def mn(xs):
    xs = [x for x in xs if x is not None]
    return min(xs) if xs else None


def f(x, fmt="%.2e"):
    if x is None:
        return "."
    if isinstance(x, int):
        return str(x)
    return fmt % x


def sub(a, b):
    return None if a is None or b is None else a - b


def main():
    ap = argparse.ArgumentParser()
    ap.add_argument("--out", default="out")
    ap.add_argument("--pilot", default=None)
    a = ap.parse_args()
    here = os.path.dirname(os.path.abspath(__file__))
    out = os.path.join(here, a.out)
    reps, raw = read_dir(out)
    if not reps:
        sys.exit("A3 ANALYZE: no REP rows under %s" % out)
    failed = []
    rl = os.path.join(out, "runlog.csv")
    if os.path.exists(rl):
        with open(rl) as fh:
            next(fh)
            for line in fh:
                p = line.strip().split(",")
                if len(p) > 4 and p[4] == "FAILED_REP":
                    failed.append((int(p[0]), int(p[1])))
    for (c, r), row in reps.items():
        if row["seed"] != 61000000 + 10000 * c + r:
            sys.exit("A3 ANALYZE: seed of (%d, %d) is not the A3 rule" % (c, r))

    cells = sorted({c for c, _ in reps})
    by = {c: [reps[k] for k in sorted(reps) if k[0] == c] for c in cells}
    S = {"cells": {}, "failedReplications": failed, "nReplications": len(reps),
         "bands": {"CRIT_TIE": CRIT_TIE, "COEF_SAME": COEF_SAME, "H_OUTLIER": H_OUTLIER}}
    L = []
    L.append("# A3 tables (generated by a3_analyze.py; descriptive only)\n")
    L.append("Replications read: %d; failed (aborted/timed-out, not retried): %d %s.\n"
             % (len(reps), len(failed), failed if failed else ""))
    L.append("Bands used only for counting: criterion tie |d| <= %.0e; same point max |coef diff| <= %.0e.\n"
             % (CRIT_TIE, COEF_SAME))

    # ---- Table 1: outcomes and iterations
    L.append("\n## Table 1. Outcomes and iteration counts per cell\n")
    L.append("`MVP S ok` / `MVP H ok`: the MVP returned a symmetric / homogeneity-only estimate. "
             "`ship conv`: shipped quaidsFit() defaults (maxiter 50, err 1e-4) reported converged; "
             "`long conv`: maxiter 1000, err 1e-10. Iterations: median [max]. "
             "MVP iterations are the LM iterations of the selected start. "
             "`nearTie`: MVP S marginOtherBasin < 0.01. `u same`: the MVP's first-stage residual and "
             "intercept matrix equal the shipped fit's bitwise.\n")
    L.append("| c | design | T | N | reps | MVP S ok | MVP H ok | ship conv | long conv | ship iter | long iter | MVP S iter | MVP H iter | S nEligible min | S nearTie | u same |")
    L.append("|---|---|---|---|---|---|---|---|---|---|---|---|---|---|---|---|")
    for c in cells:
        R = by[c]
        n = len(R)
        cnt = lambda k, v=1: sum(1 for x in R if x[k] == v)
        L.append("| %d | %s | %d | %d | %d | %d | %d | %d | %d | %s [%s] | %s [%s] | %s [%s] | %s [%s] | %s | %d | %d |" % (
            c, CELLS[c][0], int(R[0]["T"]), int(R[0]["N"]), n, cnt("mOk"), cnt("hOk"), cnt("qConv"), cnt("lConv"),
            f(med([x["qIter"] for x in R]), "%g"), f(mx([x["qIter"] for x in R]), "%g"),
            f(med([x["lIter"] for x in R]), "%g"), f(mx([x["lIter"] for x in R]), "%g"),
            f(med([x["mIter"] for x in R]), "%g"), f(mx([x["mIter"] for x in R]), "%g"),
            f(med([x["hIter"] for x in R]), "%g"), f(mx([x["hIter"] for x in R]), "%g"),
            f(mn([x["mNEligible"] for x in R]), "%g"), cnt("mNearTie"), cnt("uSame")))
        S["cells"][c] = {"label": CELLS[c][0], "reps": n, "mvpSOk": cnt("mOk"), "mvpHOk": cnt("hOk"),
                         "shipConv": cnt("qConv"), "longConv": cnt("lConv"), "uSame": cnt("uSame"),
                         "mvpNearTie": cnt("mNearTie")}

    # ---- Tables 2 and 3: S and H comparisons
    for arm, title, dk, ck in (("S", "symmetric estimates: MVP S vs shipped bS", "dS_", ("critMS", "critQS")),
                               ("H", "homogeneity-only estimates: MVP H endpoint vs shipped b", "dH_", ("critMH", "critQH"))):
        L.append("\n## Table %d. %s\n" % (2 if arm == "S" else 3, title))
        L.append("Coefficient differences are max |MVP - shipped| over the block, per replication; the table "
                 "gives the median and max over replications. `dCrit` = exact criterion -ln det(Sigma) at the MVP "
                 "estimate minus at the shipped estimate (both recomputed by `_a3Crit` with their own price index); "
                 "positive = the MVP estimate has the higher objective. Counts: MVP higher (> %.0e), tie, shipped higher.\n" % CRIT_TIE)
        L.append("| c | design | n | all med | all max | gamma med | gamma max | beta med | beta max | int max | u max | dCrit med | dCrit min | dCrit max | MVP higher | tie | shipped higher | same point |")
        L.append("|---|---|---|---|---|---|---|---|---|---|---|---|---|---|---|---|---|---|")
        for c in cells:
            R = [x for x in by[c] if x[dk + "all"] is not None]
            dc = [sub(x[ck[0]], x[ck[1]]) for x in R]
            dc = [d for d in dc if d is not None]
            hi = sum(1 for d in dc if d > CRIT_TIE)
            lo = sum(1 for d in dc if d < -CRIT_TIE)
            same = sum(1 for x in R if x[dk + "all"] <= COEF_SAME)
            L.append("| %d | %s | %d | %s | %s | %s | %s | %s | %s | %s | %s | %s | %s | %s | %d | %d | %d | %d |" % (
                c, CELLS[c][0], len(R),
                f(med([x[dk + "all"] for x in R])), f(mx([x[dk + "all"] for x in R])),
                f(med([x[dk + "gam"] for x in R])), f(mx([x[dk + "gam"] for x in R])),
                f(med([x[dk + "bet"] for x in R])), f(mx([x[dk + "bet"] for x in R])),
                f(mx([x[dk + "int"] for x in R])), f(mx([x[dk + "u"] for x in R])),
                f(med(dc)), f(mn(dc)), f(mx(dc)), hi, len(dc) - hi - lo, lo, same))
            S["cells"][c][arm] = {"n": len(R), "allMed": med([x[dk + "all"] for x in R]),
                                  "allMax": mx([x[dk + "all"] for x in R]), "dCritMed": med(dc),
                                  "dCritMin": mn(dc), "dCritMax": mx(dc), "mvpHigher": hi, "tie": len(dc) - hi - lo,
                                  "shippedHigher": lo, "samePoint": same}

    # ---- Table 4: tolerance / long iteration
    L.append("\n## Table 4. Is the S/H gap a stopping-tolerance effect? Shipped default vs long-iteration fixed point\n")
    L.append("`QS-LS`: max |shipped default bS - long bS|. `MS-LS`, `MH-LH`: MVP vs the long-iteration shipped fit. "
             "`dCrit S long` = crit(MVP S) - crit(long bS); `dCrit H long` = crit(MVP H) - crit(long b). Median [max].\n")
    L.append("| c | design | QS-LS | MS-LS | MH-LH | dCrit S long | dCrit H long |")
    L.append("|---|---|---|---|---|---|---|")
    for c in cells:
        R = by[c]
        dsl = [sub(x["critMS"], x["critLS"]) for x in R]
        dhl = [sub(x["critMH"], x["critLH"]) for x in R]
        L.append("| %d | %s | %s [%s] | %s [%s] | %s [%s] | %s [%s] | %s [%s] |" % (
            c, CELLS[c][0],
            f(med([x["dQL_all"] for x in R])), f(mx([x["dQL_all"] for x in R])),
            f(med([x["dSL_all"] for x in R])), f(mx([x["dSL_all"] for x in R])),
            f(med([x["dHL_all"] for x in R])), f(mx([x["dHL_all"] for x in R])),
            f(med(dsl)), f(mx(dsl)), f(med(dhl)), f(mx(dhl))))

    # ---- Table 5: distance to truth
    L.append("\n## Table 5. Distance to the truth (context only)\n")
    L.append("pfErr = max |estimate - truth| over every row except the u row (as in A2); truth is the catalogue "
             "trueParams, for D18 the IV-mode pseudo-true value. Median over replications; `MVP S closer` counts "
             "replications with pfErr(MVP S) < pfErr(shipped bS).\n")
    L.append("| c | design | MVP S | shipped bS | MVP H | shipped b | MVP S closer | of |")
    L.append("|---|---|---|---|---|---|---|---|")
    for c in cells:
        R = [x for x in by[c] if x["pfMS"] is not None and x["pfQS"] is not None]
        L.append("| %d | %s | %s | %s | %s | %s | %d | %d |" % (
            c, CELLS[c][0], f(med([x["pfMS"] for x in by[c]]), "%.4f"), f(med([x["pfQS"] for x in by[c]]), "%.4f"),
            f(med([x["pfMH"] for x in by[c]]), "%.4f"), f(med([x["pfQH"] for x in by[c]]), "%.4f"),
            sum(1 for x in R if x["pfMS"] < x["pfQS"]), len(R)))

    # ---- Table 6: runtime (context only)
    L.append("\n## Table 6. Wall time per replication, seconds (context only; not a speed claim)\n")
    L.append("One process at a time on a shared machine; `hsec` wall clock. The MVP time covers both of its "
             "16-start LM runs (H and S) and their first stages. Median [max].\n")
    L.append("| c | design | shipped default | shipped long | MVP | MVP / shipped default |")
    L.append("|---|---|---|---|---|---|")
    for c in cells:
        R = by[c]
        q, l, m = med([x["wallQ"] for x in R]), med([x["wallL"] for x in R]), med([x["wallM"] for x in R])
        L.append("| %d | %s | %s [%s] | %s [%s] | %s [%s] | %s |" % (
            c, CELLS[c][0], f(q, "%.3f"), f(mx([x["wallQ"] for x in R]), "%.3f"), f(l, "%.3f"),
            f(mx([x["wallL"] for x in R]), "%.3f"), f(m, "%.2f"), f(mx([x["wallM"] for x in R]), "%.2f"),
            f(m / q, "%.0f") if q and m else "."))
        S["cells"][c]["wallMedian"] = {"shipped": q, "long": l, "mvp": m}

    # ---- Table 6b: stationarity of the exact criterion
    G = []
    G.append("\n## Table 6b. Stationarity: gradient of the exact criterion at each estimate\n")
    G.append("Inf-norm of the central-difference gradient (step 1e-5, unscaled) of `_a3Crit` with respect to the "
             "free coordinates of the model each estimate belongs to: the homogeneity-only coordinates for MH/QH/LH, "
             "the symmetric coordinates for MS/QS/LS (`_a3Grad`). At an interior maximiser it is zero up to "
             "finite-difference error (about 1e-8 here). Median [max] over replications.\n")
    G.append("| c | design | MVP H | shipped b | long b | MVP S | shipped bS | long bS |")
    G.append("|---|---|---|---|---|---|---|---|")
    for c in cells:
        R = by[c]
        cellg = []
        for k in ("gMH", "gQH", "gLH", "gMS", "gQS", "gLS"):
            cellg.append("%s [%s]" % (f(med([x[k] for x in R])), f(mx([x[k] for x in R]))))
            S["cells"][c].setdefault("gradMedian", {})[k] = med([x[k] for x in R])
        G.append("| %d | %s | %s |" % (c, CELLS[c][0], " | ".join(cellg)))
    L.extend(G)

    # ---- Table 7: replications where the H endpoints disagree
    L.append("\n## Table 7. Outlying replications (H endpoints far apart, shipped higher, or a missing result)\n")
    L.append("Rows with max |MVP H - shipped b| > %.0e, or crit(MVP H) < crit(shipped b) - 1e-8, or no MVP S/H "
             "result, or a shipped fit (default or long) not converged. The systematic small H gap of Table 3 is "
             "not listed. Context columns: shipped converged/iterations, long-iteration converged, MVP H nearTie and "
             "selected start.\n" % H_OUTLIER)
    L.append("| c | r | dH all | dCrit H | dCrit H long | ship conv | ship iter | long conv | long iter | MVP H ok | H nearTie | H selStart | H margin |")
    L.append("|---|---|---|---|---|---|---|---|---|---|---|---|---|")
    nrow = 0
    for (c, r) in sorted(reps):
        x = reps[(c, r)]
        dch = sub(x["critMH"], x["critQH"])
        if (x["dH_all"] is None or x["dH_all"] > H_OUTLIER or x["qConv"] != 1 or x["lConv"] != 1
                or x["hOk"] != 1 or x["mOk"] != 1 or dch is None or dch < -CRIT_TIE):
            nrow += 1
            L.append("| %d | %d | %s | %s | %s | %s | %s | %s | %s | %s | %s | %s | %s |" % (
                c, r, f(x["dH_all"]), f(sub(x["critMH"], x["critQH"])), f(sub(x["critMH"], x["critLH"])),
                f(x["qConv"], "%g"), f(x["qIter"], "%g"), f(x["lConv"], "%g"), f(x["lIter"], "%g"),
                f(x["hOk"], "%g"), f(x["hNearTie"], "%g"), f(x["hSelStart"], "%g"), f(x["hMargin"])))
    if nrow == 0:
        L.append("| (none) | | | | | | | | | | | | |")
    S["hDisagreeRows"] = nrow

    # ---- Table 8: checks of the harness itself
    L.append("\n## Table 8. Harness consistency checks\n")
    errS = mx([abs(x["mCritRep"] - x["critMS"]) for x in reps.values() if x["mCritRep"] is not None and x["critMS"] is not None])
    errH = mx([abs(x["hCritRep"] - x["critMH"]) for x in reps.values() if x["hCritRep"] is not None and x["critMH"] is not None])
    errQ = mx([abs(x["qHomogCritRep"] - x["critQH"]) for x in reps.values() if x["qHomogCritRep"] is not None and x["critQH"] is not None])
    errQS = mx([abs(x["qSymcCritRep"] - x["critQS"]) for x in reps.values() if x["qSymcCritRep"] is not None and x["critQS"] is not None])
    asq = mx([x["asymQS"] for x in reps.values()])
    asm = mx([x["asymMS"] for x in reps.values()])
    L.append("| check | value |")
    L.append("|---|---|")
    L.append("| max abs(MVP reported S crit - `_a3Crit` at MVP S) | %s |" % f(errS))
    L.append("| max abs(MVP reported H crit - `_a3Crit` at MVP H) | %s |" % f(errH))
    L.append("| max abs(shipped homogCrit - `_a3Crit` at shipped b) | %s |" % f(errQ))
    L.append("| max abs(shipped symcCrit - `_a3Crit` at shipped bS) | %s |" % f(errQS))
    L.append("| max gamma asymmetry, MVP S / shipped bS | %s / %s |" % (f(asm), f(asq)))
    L.append("| max round-trip error full -> raw -> full (adding-up and homogeneity hold), all arms | %s |"
             % f(mx([x["rtMax"] for x in reps.values()])))
    L.append("| replications with u and intercepts bitwise equal (MVP vs shipped) | %d of %d |"
             % (sum(1 for x in reps.values() if x["uSame"] == 1), len(reps)))
    S["checks"] = {"mvpCritErr": errS, "mvpHCritErr": errH, "shipHomogCritErr": errQ, "shipSymcCritErr": errQS,
                   "asymMS": asm, "asymQS": asq}

    if a.pilot:
        preps, praw = read_dir(os.path.join(here, a.pilot))
        idx = [i for i, k in enumerate(REP_COLS) if k not in WALL]
        same = diff = missing = 0
        for k, p in praw.items():
            if k not in raw:
                missing += 1
            elif [p[i] for i in idx] == [raw[k][i] for i in idx]:
                same += 1
            else:
                diff += 1
        L.append("| determinism: pilot rows equal to study rows (wall times excluded) | %d equal, %d differ, %d not in study |"
                 % (same, diff, missing))
        S["determinism"] = {"equal": same, "differ": diff, "notInStudy": missing}

    os.makedirs(os.path.join(out, "analysis"), exist_ok=True)
    with open(os.path.join(out, "analysis", "tables.md"), "w", encoding="utf-8", newline="\n") as fh:
        fh.write("\n".join(L) + "\n")
    with open(os.path.join(out, "analysis", "summary.json"), "w", encoding="utf-8", newline="\n") as fh:
        json.dump(S, fh, indent=1, sort_keys=True)
    print("\n".join(L))


if __name__ == "__main__":
    main()
