"""B2 analyzer: arm endpoints, LR statistics, replicate statuses, the S0
invariance gates (INV-E, INV-F), floor checks, failure budgets, the frozen
stop rules and (after S2 only) the warp-speed size and null-law tables for
the TVP-AIDS boundary-inference calibration study (plan B).

This file is the single source of the classification and stop logic.
run_b2.ps1 calls it after every job (``--mode check``), at the end of a
stage's replay (``--mode gate`` for S0, ``--mode check --replay`` for the
others) and once per session (``--mode final``). It reads only the CSVs the
driver extracts from tagged GAUSS rows plus the frozen seed table. See
PROTOCOL.md. Python standard library only (plus the frozen b2_budget.py in
this directory, for the fit formula and Clopper-Pearson intervals).

Exit codes for ``--mode check``/``--mode gate``: 0 continue, 2 stop (reason
on stdout as ``B2_STOP <reason>``), 3 malformed input.

Row tags are (cell, slot, hyp, r, kind): cell 1 = E, 2 = K; hyp 1 global,
2 gamma (0 = the shared K observed unrestricted arm); kind 1 outer, 2 warp,
3 INV-F I2 member, 4 K observed. Arms: 1 gamma-null at 1e-12 x qsc, 2
unrestricted, 3 gamma-null reoptimized at 1e-10 x qsc.
"""

import argparse
import csv
import json
import math
import os
import sys

HERE = os.path.dirname(os.path.abspath(__file__))
sys.path.insert(0, HERE)
import b2_budget as bb  # noqa: E402

# ---------------------------------------------------------------- frozen constants
def _cell(name, tobs, k, n_gamma):
    return {"name": name, "tobs": tobs, "k": k, "n_gamma": n_gamma,
            "tol": 1e-6 * tobs,            # total-LL units
            "tol_lr": 2e-6 * tobs}         # floor / INV-F materiality, LR units


CELL_E = _cell("E", 200, 7, 3)
CELL_K = _cell("K", 500, 12, 6)
# The pre-freeze smoke plan runs the K job templates on the reserve E design.
CELLS_BY_PLAN = {"B": {1: CELL_E, 2: CELL_K}, "smoke": {1: CELL_E, 2: CELL_E}}
CELLS = CELLS_BY_PLAN["B"]


def use_plan(plan):
    global CELLS
    CELLS = CELLS_BY_PLAN[plan]
INV_E_TOL = 1e-7                           # |dLL| per INV-E evaluation
INV_E_NQ = 3                               # fixed Q per INV-E dataset
CAP_RCS = (2, 11)                          # CMLMT max iterations / max time
STARTS = (1, 2, 3)
HYP_NAME = {0: "shared", 1: "global", 2: "gamma"}
STATUSES = ("COMPLETE", "INVALID", "CAPPED", "TIMEOUT", "LR_VIOLATION", "REPLAY_MISMATCH", "NOT_RUN")
MAX_BAD_S1 = 1          # per (design, hypothesis), outer and warp separately, r <= S1
MAX_BAD_TOTAL = 8       # per hypothesis over S1 + S2 (a 9th stops: > 2% of 400)
MAX_GAMMA_FLOOR_MATERIAL = 2
ALPHAS = (0.05, 0.10)
LAW_Q = (0.50, 0.90, 0.95, 0.99)
ZERO_D = 2e-12

PLANS = {
    "B": dict(slots=(1, 2, 3, 4), R=100, S1=25, NCRN=10, NINV=10, KR=1, kslot=1, budget="B",
              e_wall_min=360.0, k_wall_min=300.0),
    "smoke": dict(slots=(9,), R=3, S1=2, NCRN=2, NINV=2, KR=1, kslot=9, budget=None,
                  e_wall_min=60.0, k_wall_min=60.0),
}
SMOKE_BUDGET = dict(D=1, R=3, S1=2, NCRN=2, L=1, WG=0, KR=1, M=1)


def plan_ceilings(plan):
    p = PLANS[plan]
    f = bb.fit_counts(bb.PLANS[p["budget"]] if p["budget"] else SMOKE_BUDGET)
    return {"E": f["E_total"], "K": f["K_total"]}


class Stop(Exception):
    pass


class Malformed(Exception):
    pass


# ---------------------------------------------------------------- io
def num(x):
    try:
        return float(x)
    except (TypeError, ValueError):
        return float("nan")


def finite(x):
    return x is not None and not math.isnan(x) and not math.isinf(x)


def ival(x):
    v = num(x)
    if not finite(v):
        raise Malformed("non-numeric key value %r" % (x,))
    return int(round(v))


def truthy(x):
    return str(x).strip().lower() in ("true", "1")


def read_csv(d, name):
    p = os.path.join(d, name)
    if not os.path.exists(p):
        return []
    with open(p, newline="", encoding="utf-8-sig") as fh:
        return list(csv.DictReader(fh))


TABLES = ("fits", "fitstarts", "evals", "sims", "init", "nullq", "draws", "invsim", "invdraw", "inve",
          "replay", "design", "jobs")


def load(d):
    return {n: read_csv(d, n + ".csv") for n in TABLES}


def tag(r):
    return tuple(ival(r[c]) for c in ("cell", "slot", "hyp", "r", "kind"))


def load_seeds(path):
    out = {}
    with open(path, newline="", encoding="utf-8-sig") as fh:
        for row in csv.DictReader(fh):
            cell = 1 if row["cell"] == "E" else 2
            out[(cell, int(row["slot"]), int(row["hyp"]), int(row["r"]))] = {
                k: int(row[k]) for k in bb.STREAMS.values()}
    return out


def expected_seeds(seeds, t):
    """(sseed, oseed, iseed) the frozen rule assigns to a dataset tag."""
    cell, slot, hyp, r, kind = t
    s = seeds.get((cell, slot, hyp, r))
    if s is None:
        return None
    if kind == 1:
        return s["outer_state"], s["outer_obs"], s["init_draw"]
    if kind == 2 or (kind == 3 and hyp == 2):
        return s["boot_state"], s["boot_obs"], s["init_draw"]
    return s["outer_state"], s["outer_obs"], s["init_draw"]


# ---------------------------------------------------------------- job ids
def job_id(t, arm=None):
    cell, slot, hyp, r, kind = t
    if cell == 1:
        base = {(1, 1): "gout", (2, 1): "mout", (2, 2): "mwarp", (1, 3): "gcrn", (2, 3): "mcrn"}[(hyp, kind)]
        return "%s-s%d-r%d" % (base, slot, r)
    if kind == 4:
        return "k-obs" if arm is None else "k-obs-h%d-a%d" % (hyp, arm)
    return "k-rep-h%d-r%d-a%d" % (hyp, r, arm)


def jobs_by_id(data):
    out = {}
    for j in data["jobs"]:
        if j["job_id"] in out:
            raise Stop("job %s appears twice in jobs.csv (no job may be rerun)" % j["job_id"])
        out[j["job_id"]] = j
    return out


# ---------------------------------------------------------------- arms
def expected_nfree(cell, arm):
    c = CELLS[cell]
    return c["k"] - c["n_gamma"] if arm in (1, 3) else c["k"]


def start_valid(r, cell, arm):
    """Analyzer's own copy of the frozen validity rule (must agree with
    GAUSS's _b2FitValid flag)."""
    rc, ll, nfree, mfq, mfd = (num(r[c]) for c in ("rc", "llfit", "nfree", "minfreeq", "maxfixdiff"))
    return (rc == 0 and finite(ll) and nfree == expected_nfree(cell, arm)
            and finite(mfq) and mfq > 0 and mfd == 0)


def index_fits(data):
    idx = {}
    for r in data["fits"]:
        idx.setdefault(tag(r) + (ival(r["arm"]),), []).append(r)
    return idx


def arm_endpoint(fidx, t, arm):
    rows = sorted(fidx.get(t + (arm,), []), key=lambda r: num(r["start"]))
    tol = CELLS[t[0]]["tol"]
    out = {"n_rows": len(rows), "n_valid": 0, "n_capped": 0, "best_start": 0, "best_ll": float("nan"),
           "gap": float("nan"), "flag_mismatch": 0, "iters": 0.0, "sec": 0.0}
    valid_ll = []
    for r in rows:
        v = start_valid(r, t[0], arm)
        if int(num(r["valid"])) != int(v):
            out["flag_mismatch"] += 1
        rc = num(r["rc"])
        if finite(rc) and int(rc) in CAP_RCS:
            out["n_capped"] += 1
        out["iters"] += num(r["iters"]) if finite(num(r["iters"])) else 0.0
        out["sec"] += num(r["sec"]) if finite(num(r["sec"])) else 0.0
        if v:
            ll = num(r["llfit"])
            valid_ll.append(ll)
            if out["best_start"] == 0 or ll > out["best_ll"]:
                out["best_start"] = int(num(r["start"]))
                out["best_ll"] = ll
    out["n_valid"] = len(valid_ll)
    if valid_ll:
        out["gap"] = out["best_ll"] - min(valid_ll)
    out["tol"] = tol
    return out


def lr_from(ll_alt, ll_null, tol):
    """d = LL_H1 - LL_H0: d >= 0 -> 2d; -tol <= d < 0 -> clipped 0; d < -tol -> violation."""
    d = ll_alt - ll_null
    raw = 2 * d
    if d < -tol:
        return raw, float("nan"), "violation"
    if d < 0:
        return raw, 0.0, "clipped"
    return raw, raw, "ok"


def eval_ll(data, t, floorexp):
    for r in data["evals"]:
        if tag(r) == t and ival(r["floorexp"]) == floorexp:
            return num(r["ll"])
    return float("nan")


# ---------------------------------------------------------------- replay / sims
def sims_by_tag(data):
    out = {}
    for s in data["sims"]:
        t = tag(s)
        if t in out:
            raise Stop("dataset %s simulated twice" % (t,))
        out[t] = s
    return out


def replay_by_tag(data):
    out = {}
    for s in data["replay"]:
        out.setdefault(tag(s), []).append(num(s["maxdiff"]))
    return out


# ---------------------------------------------------------------- replicate status
def blank_rep(t):
    return {"cell": t[0], "slot": t[1], "hyp": t[2], "r": t[3], "kind": t[4], "status": "NOT_RUN", "detail": "",
            "raw_lr": float("nan"), "lr": float("nan"), "clipped": False, "null_gap": float("nan"),
            "alt_gap": float("nan"), "capped_starts": 0, "iters": 0.0, "wall_s": float("nan"),
            "ll_null": float("nan"), "ll_alt": float("nan"), "ll_null10": float("nan")}


def job_status(j):
    if truthy(j["timed_out"]) or truthy(j["budget_killed"]):
        return "TIMEOUT", "job outer timeout/budget kill"
    if truthy(j["mem_killed"]):
        return "INVALID", "memory cap kill"
    if truthy(j["gauss_error"]) or not truthy(j["done"]):
        return "INVALID", "GAUSS error or incomplete job"
    return None, ""


def e_replicate(data, fidx, jobs, rep, t):
    """Status of one cell-E outer, warp or INV-F I2 replicate (B1 rules plus
    REPLAY_MISMATCH and the 'no outer endpoint' warp case)."""
    x = blank_rep(t)
    cell, slot, hyp, r, kind = t
    j = jobs.get(job_id(t))
    if j is None:
        src = (cell, slot, hyp, r, 1)
        if kind in (2, 3) and jobs.get(job_id(src)) is not None:
            need = "nullq" if hyp == 2 else "init"
            if not any(tag(q) == src for q in data[need]):
                x["status"], x["detail"] = "INVALID", "outer replicate saved no %s input (job not run)" % need
        return x
    x["wall_s"] = num(j["wall_s"])
    st, det = job_status(j)
    if st:
        x["status"], x["detail"] = st, det
        return x
    tol = CELLS[cell]["tol"]
    if kind == 3:
        dr = [d for d in data["draws"] if tag(d) == t]
        if not dr or ival(dr[0]["ok"]) != 1:
            x["status"], x["detail"] = "INVALID", "I2 draw unavailable (P1 not finite or max eigenvalue <= 0)"
            return x
    alt = arm_endpoint(fidx, t, 2)
    arms = [("alt", alt)]
    if hyp == 1:
        ll0 = eval_ll(data, t, -12)
        x["ll_null10"] = eval_ll(data, t, -10)
        if not finite(ll0):
            x["status"], x["detail"] = "INVALID", "null evaluation not finite"
            return x
    else:
        nul = arm_endpoint(fidx, t, 1)
        arms.insert(0, ("null", nul))
        ll0 = nul["best_ll"]
        x["null_gap"] = nul["gap"]
    x["alt_gap"] = alt["gap"]
    for nm, a in arms:
        x["capped_starts"] += a["n_capped"]
        x["iters"] += a["iters"]
    for nm, a in arms:
        if a["flag_mismatch"]:
            x["status"], x["detail"] = "INVALID", "%s validity flag mismatch" % nm
            return x
        if a["n_rows"] != len(STARTS):
            x["status"], x["detail"] = "INVALID", "%s arm has %d start rows" % (nm, a["n_rows"])
            return x
        if a["n_valid"] == 0:
            x["status"] = "CAPPED" if a["n_capped"] > 0 else "INVALID"
            x["detail"] = "%s arm has no valid start" % nm
            return x
    x["ll_null"], x["ll_alt"] = ll0, alt["best_ll"]
    raw, lr, s = lr_from(alt["best_ll"], ll0, tol)
    x["raw_lr"], x["lr"], x["clipped"] = raw, lr, s == "clipped"
    if s == "violation":
        x["status"], x["detail"] = "LR_VIOLATION", "null LL exceeds alternative LL by more than tol"
        return x
    rp = rep.get(t, [])
    if any(v != 0 for v in rp):
        x["status"], x["detail"] = "REPLAY_MISMATCH", "regenerated dataset differs (max %.3e)" % max(abs(v) for v in rp)
        return x
    x["status"] = "COMPLETE"
    return x


# ---------------------------------------------------------------- plan sets
def stage_r(plan, stage):
    p = PLANS[plan]
    if stage == "S0":
        return range(1, p["NCRN"] + 1)
    if stage == "S1":
        return range(1, p["S1"] + 1)
    return range(1, p["R"] + 1)


def planned_tags(plan, stage):
    """Outer/warp/I2 tags planned through the end of `stage` (S0, S1, S2)."""
    p = PLANS[plan]
    out = []
    slots = (p["slots"][0],) if stage == "S0" else p["slots"]
    for slot in slots:
        for r in stage_r(plan, stage):
            out += [(1, slot, 1, r, 1), (1, slot, 2, r, 1), (1, slot, 2, r, 2)]
    c = p["slots"][0]
    for r in range(1, p["NCRN"] + 1):
        out += [(1, c, 1, r, 3), (1, c, 2, r, 3)]
    return out


def all_replicates(data, plan, stage):
    fidx, jobs, rep = index_fits(data), jobs_by_id(data), replay_by_tag(data)
    return {t: e_replicate(data, fidx, jobs, rep, t) for t in planned_tags(plan, stage)}


# ---------------------------------------------------------------- floor checks
def floor_checks(data, plan, reps):
    """Global: LR at the 1e-10 floor by evaluation for every COMPLETE global
    outer replicate. Gamma: reoptimized arm 3 for every COMPLETE gamma outer
    replicate with r <= S1 (a missing/invalid arm 3 is not evaluable and
    counts as material)."""
    fidx = index_fits(data)
    p = PLANS[plan]
    rows = []
    for t, x in sorted(reps.items()):
        if t[4] != 1 or x["status"] != "COMPLETE":
            continue
        tol, tol_lr = CELLS[t[0]]["tol"], CELLS[t[0]]["tol_lr"]
        row = {"cell": t[0], "slot": t[1], "hyp": t[2], "r": t[3], "kind": "eval" if t[2] == 1 else "reopt",
               "lr12": x["lr"], "lr10": float("nan"), "dlr": float("nan"), "material": 0, "detail": ""}
        if t[2] == 1:
            ll10 = x["ll_null10"]
        else:
            if t[3] > p["S1"]:
                continue
            a3 = arm_endpoint(fidx, t, 3)
            if a3["n_rows"] != len(STARTS) or a3["flag_mismatch"] or a3["n_valid"] == 0:
                row["material"], row["detail"] = 1, "reoptimized floor arm not evaluable (%d rows, %d valid)" % (a3["n_rows"], a3["n_valid"])
                rows.append(row)
                continue
            ll10 = a3["best_ll"]
        if not finite(ll10):
            row["material"], row["detail"] = 1, "1e-10 floor null LL not finite"
            rows.append(row)
            continue
        raw10, lr10, s10 = lr_from(x["ll_alt"], ll10, tol)
        if s10 == "violation":
            row["material"], row["detail"] = 1, "1e-10 floor null LL exceeds alternative by more than tol"
            rows.append(row)
            continue
        row["lr10"], row["dlr"] = lr10, abs(lr10 - x["lr"])
        row["material"] = int(row["dlr"] > tol_lr)
        rows.append(row)
    return rows


# ---------------------------------------------------------------- consistency
def consistency(data, seeds):
    """Implementation stops: every job of a (cell, slot) rebuilt the same
    design; every simulated dataset and draw used the frozen seeds."""
    ref = {}
    for r in data["design"]:
        k = (ival(r["cell"]), ival(r["slot"]))
        if (ival(r["tobs"]), ival(r["k"])) != (CELLS[k[0]]["tobs"], CELLS[k[0]]["k"]):
            raise Stop("design rows for cell %d slot %d have tobs/k %s/%s, frozen %d/%d"
                       % (k + (r["tobs"], r["k"], CELLS[k[0]]["tobs"], CELLS[k[0]]["k"])))
        v = tuple(r[c] for c in ("dataseed", "tobs", "k", "sumy", "sumlx", "sumh", "qsc"))
        if ref.setdefault(k, v) != v:
            raise Stop("design rows for cell %d slot %d differ between jobs" % k)
    for s in data["sims"]:
        t = tag(s)
        e = expected_seeds(seeds, t)
        if e is None or (ival(s["sseed"]), ival(s["oseed"])) != e[:2]:
            raise Stop("dataset %s used seeds (%s, %s), frozen rule gives %s" % (t, s["sseed"], s["oseed"], e))
    for d in data["draws"]:
        t = tag(d)
        e = expected_seeds(seeds, t)
        if e is None or ival(d["iseed"]) != e[2]:
            raise Stop("I2 draw %s used init seed %s, frozen rule gives %s" % (t, d["iseed"], e))
    for d in data["invsim"]:
        t = (ival(d["cell"]), ival(d["slot"]), ival(d["hyp"]), ival(d["r"]), 1)
        e = expected_seeds(seeds, t)
        if e is None or (ival(d["sseed"]), ival(d["oseed"])) != e[:2]:
            raise Stop("INV-E dataset %s used seeds (%s, %s), frozen rule gives %s" % (t, d["sseed"], d["oseed"], e))


def fit_counts_by_cell(data):
    n = {1: 0, 2: 0}
    for r in data["fitstarts"]:
        n[ival(r["cell"])] = n.get(ival(r["cell"]), 0) + 1
    return n


def check_ceilings(data, plan):
    c = plan_ceilings(plan)
    n = fit_counts_by_cell(data)
    if n[1] > c["E"]:
        raise Stop("E optimized-fit ceiling: %d > %d" % (n[1], c["E"]))
    if n[2] > c["K"]:
        raise Stop("K optimized-fit ceiling: %d > %d" % (n[2], c["K"]))
    return n


def check_replay(data, stage_tags, require_all):
    sims, rep = sims_by_tag(data), replay_by_tag(data)
    for t, v in rep.items():
        if len(v) > 1:
            raise Stop("dataset %s replayed %d times" % (t, len(v)))
        if v[0] != 0:
            raise Stop("dataset %s replay mismatch %.3e" % (t, v[0]))
        if t not in sims:
            raise Stop("replay row %s has no simulated dataset" % (t,))
    if require_all:
        for t in sims:
            if t in stage_tags and t not in rep:
                raise Stop("dataset %s simulated but not replayed" % (t,))


# ---------------------------------------------------------------- failure budgets
def failure_budget(reps, plan):
    """Stop rules on non-COMPLETE outer (both hypotheses) and warp (gamma)
    replicates of the S1/S2 grid. I2 members are gate rows, not counted."""
    p = PLANS[plan]
    for slot in p["slots"]:
        for hyp in (1, 2):
            for kind, nm in ((1, "outer"), (2, "warp")):
                if kind == 2 and hyp == 1:
                    continue
                bad = [x for t, x in reps.items() if t[1] == slot and t[2] == hyp and t[4] == kind
                       and t[3] <= p["S1"] and x["status"] not in ("COMPLETE", "NOT_RUN")]
                if len(bad) > MAX_BAD_S1:
                    raise Stop("slot %d %s %s: %d of the first %d replicates non-COMPLETE (> %d)"
                               % (slot, HYP_NAME[hyp], nm, len(bad), p["S1"], MAX_BAD_S1))
    for hyp in (1, 2):
        for kind, nm in ((1, "outer"), (2, "warp")):
            if kind == 2 and hyp == 1:
                continue
            bad = [x for t, x in reps.items() if t[2] == hyp and t[4] == kind and x["status"] not in ("COMPLETE", "NOT_RUN")]
            if len(bad) > MAX_BAD_TOTAL:
                raise Stop("%s %s: %d non-COMPLETE replicates (> %d, size estimate not interpretable)"
                           % (HYP_NAME[hyp], nm, len(bad), MAX_BAD_TOTAL))


def floor_stops(frows):
    g = [f for f in frows if f["hyp"] == 1 and f["material"]]
    if g:
        raise Stop("global floor check material for slot %d r %d (|dLR| %s)" % (g[0]["slot"], g[0]["r"], g[0]["dlr"]))
    m = [f for f in frows if f["hyp"] == 2 and f["material"]]
    if len(m) > MAX_GAMMA_FLOOR_MATERIAL:
        raise Stop("gamma floor checks material: %d (> %d)" % (len(m), MAX_GAMMA_FLOOR_MATERIAL))


# ---------------------------------------------------------------- INV gates
def inv_e(data, plan):
    """INV-E: every |dLL| <= 1e-7, complete row set, draws ok, and every
    INV-E dataset equal (sums) to the outer job's dataset when present."""
    p = PLANS[plan]
    slot = p["slots"][0]
    k = CELLS[1]["k"]
    rows = [r for r in data["inve"] if ival(r["slot"]) == slot]
    out = {"n_rows": len(rows), "expected_rows": 2 * p["NINV"] * INV_E_NQ * (2 + k), "max_abs_dll": 0.0,
           "n_fail": 0, "draws_ok": 0, "sim_match": 0, "sim_compared": 0, "pass": False, "detail": ""}
    seen = set()
    for r in rows:
        key = (ival(r["hyp"]), ival(r["r"]), ival(r["qid"]), ival(r["cid"]))
        if key in seen:
            out["detail"] = "duplicate INV-E row %s" % (key,)
            return out
        seen.add(key)
        dll = num(r["dll"])
        if not (finite(dll) and finite(num(r["ll0"])) and finite(num(r["ll1"]))):
            out["n_fail"] += 1
            out["max_abs_dll"] = float("inf")
            continue
        out["max_abs_dll"] = max(out["max_abs_dll"], abs(dll))
        if abs(dll) > INV_E_TOL:
            out["n_fail"] += 1
    want = {(h, r, q, c) for h in (1, 2) for r in range(1, p["NINV"] + 1)
            for q in range(1, INV_E_NQ + 1) for c in range(1, k + 3)}
    sims = sims_by_tag(data)
    for d in data["invdraw"]:
        out["draws_ok"] += int(ival(d["ok"]) == 1)
    for s in data["invsim"]:
        t = (ival(s["cell"]), ival(s["slot"]), ival(s["hyp"]), ival(s["r"]), 1)
        if t in sims:
            out["sim_compared"] += 1
            same = all(num(sims[t][c]) == num(s[c]) for c in ("sumy", "sumabsy", "sumstates"))
            out["sim_match"] += int(same)
    if seen != want:
        out["detail"] = "INV-E rows incomplete (%d of %d)" % (len(seen & want), len(want))
    elif out["n_fail"]:
        out["detail"] = "%d INV-E evaluations with |dLL| > %.0e or non-finite" % (out["n_fail"], INV_E_TOL)
    elif out["draws_ok"] != 2 * p["NINV"]:
        out["detail"] = "INV-E I2 draws ok %d of %d" % (out["draws_ok"], 2 * p["NINV"])
    elif out["sim_match"] != out["sim_compared"]:
        out["detail"] = "INV-E dataset differs from the outer job's dataset"
    else:
        out["pass"] = True
    return out


def inv_f(reps, plan):
    """INV-F: for r = 1..NCRN in the first slot, the I2 member (kind 3) and
    its I1 member (hyp 1: global outer; hyp 2: gamma warp) have the same
    status and, when both COMPLETE, |LR_I2 - LR_I1| <= 4e-4."""
    p = PLANS[plan]
    slot = p["slots"][0]
    tol_lr = CELLS[1]["tol_lr"]
    pairs = []
    for hyp, k1 in ((1, 1), (2, 2)):
        for r in range(1, p["NCRN"] + 1):
            a, b = reps[(1, slot, hyp, r, k1)], reps[(1, slot, hyp, r, 3)]
            row = {"slot": slot, "hyp": hyp, "r": r, "status_i1": a["status"], "status_i2": b["status"],
                   "abs_dlr": float("nan"), "pass": 0}
            if "NOT_RUN" in (a["status"], b["status"]):
                row["detail"] = "member not run"
            elif a["status"] != b["status"]:
                row["detail"] = "status differs"
            elif a["status"] == "COMPLETE":
                row["abs_dlr"] = abs(b["lr"] - a["lr"])
                row["pass"] = int(row["abs_dlr"] <= tol_lr)
                row["detail"] = "" if row["pass"] else "|dLR| > %.0e" % tol_lr
            else:
                row["pass"], row["detail"] = 1, "same non-COMPLETE status (counted in the S1 failure budget)"
            pairs.append(row)
    ok = bool(pairs) and all(x["pass"] for x in pairs)
    return {"pairs": pairs, "pass": ok, "max_abs_dlr": max([x["abs_dlr"] for x in pairs if finite(x["abs_dlr"])] or [float("nan")]),
            "n_pass": sum(x["pass"] for x in pairs), "n": len(pairs)}


# ---------------------------------------------------------------- K
def k_observed(data, plan):
    """K stop rules on the observed arms and floor check (stop K only)."""
    p = PLANS[plan]
    fidx, jobs = index_fits(data), jobs_by_id(data)
    slot = p["kslot"]
    out = {}
    for jid in ("k-obs",):
        if jid not in jobs:
            raise Stop("K observed evaluation job missing")
        st, det = job_status(jobs[jid])
        if st:
            raise Stop("K observed evaluation job: %s" % det)
    ll12 = eval_ll(data, (2, slot, 1, 0, 4), -12)
    ll10 = eval_ll(data, (2, slot, 1, 0, 4), -10)
    if not (finite(ll12) and finite(ll10)):
        raise Stop("K observed global-null evaluation not finite")
    arms = {}
    for hyp, arm, nm in ((2, 1, "gamma-null"), (0, 2, "unrestricted"), (2, 3, "floor-reopt")):
        jid = job_id((2, slot, hyp, 0, 4), arm)
        if jid not in jobs:
            continue
        st, det = job_status(jobs[jid])
        if st:
            raise Stop("K observed %s arm job: %s" % (nm, det))
        a = arm_endpoint(fidx, (2, slot, hyp, 0, 4), arm)
        if a["n_rows"] != len(STARTS) or a["flag_mismatch"]:
            raise Stop("K observed %s arm: %d start rows, %d flag mismatches" % (nm, a["n_rows"], a["flag_mismatch"]))
        if a["n_valid"] == 0:
            raise Stop("K observed %s arm has no valid start" % nm)
        if arm != 3 and a["gap"] > CELLS[2]["tol"]:
            raise Stop("K observed %s arm valid-start gap %.3e > tol %.1e" % (nm, a["gap"], CELLS[2]["tol"]))
        arms[arm] = a
    out["arms"] = arms
    if 1 in arms and 2 in arms and 3 in arms:
        tol, tol_lr = CELLS[2]["tol"], CELLS[2]["tol_lr"]
        _, lr12, s12 = lr_from(arms[2]["best_ll"], arms[1]["best_ll"], tol)
        _, lr10, s10 = lr_from(arms[2]["best_ll"], arms[3]["best_ll"], tol)
        if "violation" in (s12, s10):
            raise Stop("K observed gamma: null LL exceeds alternative LL by more than tol")
        out["floor_dlr"] = abs(lr10 - lr12)
        if out["floor_dlr"] > tol_lr:
            raise Stop("K floor check material: |dLR| %.3e > %.0e" % (out["floor_dlr"], tol_lr))
    if 2 in arms:
        _, lrg, sg = lr_from(arms[2]["best_ll"], ll12, CELLS[2]["tol"])
        if sg == "violation":
            raise Stop("K observed global: null LL exceeds alternative LL by more than tol")
        _, lrg10, sg10 = lr_from(arms[2]["best_ll"], ll10, CELLS[2]["tol"])
        if sg10 == "violation" or abs(lrg10 - lrg) > CELLS[2]["tol_lr"]:
            raise Stop("K global floor check material")
    return out


def k_replicates(data, plan):
    p = PLANS[plan]
    fidx, jobs, rep = index_fits(data), jobs_by_id(data), replay_by_tag(data)
    slot = p["kslot"]
    out = []
    for hyp in (1, 2):
        for r in range(1, p["KR"] + 1):
            t = (2, slot, hyp, r, 1)
            x = blank_rep(t)
            arms = [2] if hyp == 1 else [1, 2]
            js = [jobs.get(job_id(t, a)) for a in arms]
            if all(j is None for j in js) and jobs.get("k-sim-h%d-r%d" % (hyp, r)) is None:
                out.append(x)
                continue
            for j in [jobs.get("k-sim-h%d-r%d" % (hyp, r))] + js:
                if j is None:
                    x["status"], x["detail"] = "NOT_RUN", "arm job not reached"
                    break
                st, det = job_status(j)
                if st:
                    x["status"], x["detail"] = st, det
                    break
            else:
                x["wall_s"] = sum(num(j["wall_s"]) for j in js)
                ll0 = eval_ll(data, t, -12) if hyp == 1 else float("nan")
                bad = None
                ends = {}
                for a in arms:
                    e = arm_endpoint(fidx, t, a)
                    ends[a] = e
                    x["capped_starts"] += e["n_capped"]
                    if e["flag_mismatch"] or e["n_rows"] != len(STARTS):
                        bad = ("INVALID", "arm %d rows/flags" % a)
                    elif e["n_valid"] == 0:
                        bad = ("CAPPED" if e["n_capped"] else "INVALID", "arm %d has no valid start" % a)
                    if bad:
                        break
                if bad:
                    x["status"], x["detail"] = bad
                else:
                    if hyp == 2:
                        ll0 = ends[1]["best_ll"]
                        x["null_gap"] = ends[1]["gap"]
                    x["alt_gap"] = ends[2]["gap"]
                    raw, lr, s = lr_from(ends[2]["best_ll"], ll0, CELLS[2]["tol"])
                    x["raw_lr"], x["lr"], x["clipped"] = raw, lr, s == "clipped"
                    if not finite(ll0):
                        x["status"], x["detail"] = "INVALID", "null evaluation not finite"
                    elif s == "violation":
                        x["status"], x["detail"] = "LR_VIOLATION", "null LL exceeds alternative LL by more than tol"
                    elif any(v != 0 for v in rep.get(t, [])):
                        x["status"], x["detail"] = "REPLAY_MISMATCH", "regenerated dataset differs"
                    else:
                        x["status"] = "COMPLETE"
            out.append(x)
    return out


# ---------------------------------------------------------------- check / gate
def check(data, plan, stage, seeds, replay_done=False):
    """Raise Stop on any frozen stop rule reachable now. Returns the
    replicate map (E stages) or the K observed summary (stage K)."""
    n = check_ceilings(data, plan)
    consistency(data, seeds)
    if stage == "K":
        k = k_observed(data, plan)
        kr = k_replicates(data, plan)
        if replay_done:
            check_replay(data, {(2, PLANS[plan]["kslot"], h, r, 1) for h in (1, 2) for r in range(1, PLANS[plan]["KR"] + 1)}, True)
        else:
            check_replay(data, set(), False)
        bad = [x for x in kr if x["status"] not in ("COMPLETE", "NOT_RUN")]
        if bad:
            raise Stop("K replicate %s %s" % (HYP_NAME[bad[0]["hyp"]], bad[0]["status"]))
        return {"fits": n, "k": k, "k_reps": kr}
    reps = all_replicates(data, plan, stage)
    check_replay(data, set(reps), replay_done)
    viol_free = reps  # LR violations are counted in the failure budget, not a stop by themselves
    failure_budget(viol_free, plan)
    floor_stops(floor_checks(data, plan, reps))
    return {"fits": n, "reps": reps}


def gate_s0(data, plan, seeds):
    """S0 gate evaluation after the S0 replay: stop rules, complete replay,
    every S0 replicate run, INV-E and INV-F."""
    res = check(data, plan, "S0", seeds, replay_done=True)
    reps = res["reps"]
    nr = [t for t, x in reps.items() if x["status"] == "NOT_RUN"]
    if nr:
        raise Stop("S0 replicate %s not run" % (nr[0],))
    ie = inv_e(data, plan)
    if not ie["pass"]:
        raise Stop("INV-E failed: %s" % ie["detail"])
    iff = inv_f(reps, plan)
    if not iff["pass"]:
        bad = [x for x in iff["pairs"] if not x["pass"]][0]
        raise Stop("INV-F failed: hyp %d r %d %s" % (bad["hyp"], bad["r"], bad.get("detail", "")))
    return {"inv_e": ie, "inv_f": iff, "reps": reps}


# ---------------------------------------------------------------- S1 checkpoint
def checkpoint(data, plan, remaining_min, overhead_s):
    """Re-project S2 from measured S0+S1 job walls (operational only: no LR,
    p value or rejection rate is read). Mean wall per job type (gout, mout,
    mwarp; mout walls include the S1 floor arm, so the S2 mout cost is
    overstated), replay seconds per replayed dataset, plus the measured
    per-job driver overhead. Stop iff the projection exceeds the remaining
    E wall ceiling; R is never reduced."""
    p = PLANS[plan]
    walls = {}
    for j in data["jobs"]:
        if j["stage"] in ("S0", "S1") and ival(j["cell"]) == 1:
            walls.setdefault(j["jtype"], []).append(num(j["wall_s"]))
    for t in ("gout", "mout", "mwarp", "replay"):
        if not walls.get(t):
            raise Stop("checkpoint: no measured %s jobs" % t)
    nrep = sum(1 for _ in data["replay"])
    per_ds = sum(walls["replay"]) / nrep if nrep else float("nan")
    n2 = len(p["slots"]) * (p["R"] - p["S1"])
    mean = lambda t: sum(walls[t]) / len(walls[t])
    mx = lambda t: max(walls[t])
    njobs = 3 * n2 + len(p["slots"])
    proj = {}
    for nm, f in (("mean", mean), ("max", mx)):
        s = n2 * (f("gout") + f("mout") + f("mwarp")) + 3 * n2 * per_ds + njobs * overhead_s
        proj[nm + "_min"] = s / 60
    out = {"s2_outer_per_hyp": n2, "s2_jobs": njobs, "replay_s_per_dataset": per_ds, "driver_overhead_s_per_job": overhead_s,
           "mean_wall_s": {t: mean(t) for t in ("gout", "mout", "mwarp")}, "projection": proj,
           "remaining_min": remaining_min, "binding": "mean", "pass": proj["mean_min"] <= remaining_min}
    return out


# ---------------------------------------------------------------- size / law (S2 final only)
def warp_pvalues(reps, slot):
    outer = [x for t, x in reps.items() if t[1] == slot and t[2] == 2 and t[4] == 1]
    warp = [x["lr"] for t, x in reps.items() if t[1] == slot and t[2] == 2 and t[4] == 2 and x["status"] == "COMPLETE"]
    ns = len(warp)
    out = []
    for x in sorted(outer, key=lambda z: z["r"]):
        if x["status"] != "COMPLETE":
            out.append((x["r"], float("nan")))
            continue
        out.append((x["r"], (1 + sum(1 for w in warp if w >= x["lr"])) / (ns + 1)))
    return out, ns


def size_table(reps, plan):
    p = PLANS[plan]
    rows = []
    for alpha in ALPHAS:
        tx = tn = tbad = 0
        sizes = []
        for slot in p["slots"]:
            pv, ns = warp_pvalues(reps, slot)
            ok = [v for _, v in pv if finite(v)]
            bad = len(pv) - len(ok)
            x = sum(1 for v in ok if v <= alpha)
            n = len(ok)
            sizes.append(x / n if n else float("nan"))
            lo, hi = bb.clopper_pearson(x, n) if n else (float("nan"), float("nan"))
            rows.append({"design": slot, "alpha": alpha, "n": n, "n_warp": ns, "rejections": x,
                         "warpSizeEstimate": x / n if n else float("nan"), "cp_lo": lo, "cp_hi": hi,
                         "n_noncomplete": bad, "fb_lo": x / (n + bad) if n + bad else float("nan"),
                         "fb_hi": (x + bad) / (n + bad) if n + bad else float("nan")})
            tx, tn, tbad = tx + x, tn + n, tbad + bad
        lo, hi = bb.clopper_pearson(tx, tn) if tn else (float("nan"), float("nan"))
        flo = bb.clopper_pearson(tx, tn + tbad)[1] if tn + tbad else float("nan")
        fhi = bb.clopper_pearson(tx + tbad, tn + tbad)[1] if tn + tbad else float("nan")
        rows.append({"design": "pool", "alpha": alpha, "n": tn, "n_warp": "", "rejections": tx,
                     "warpSizeEstimate": (sum(sizes) / len(sizes)) if all(finite(s) for s in sizes) else float("nan"),
                     "cp_lo": lo, "cp_hi": hi, "n_noncomplete": tbad,
                     "fb_lo": flo, "fb_hi": fhi})
    return rows


def size_criterion(srows):
    """D6 plus the section-13 size conditions: pooled CP upper bound at 0.05
    in [0.05, 0.10]; no design point estimate at 0.05 above 0.10; the verdict
    unchanged under both failure bounds (CP upper bound with non-COMPLETE
    outer replicates counted as non-reject / reject)."""
    pool = [r for r in srows if r["design"] == "pool" and r["alpha"] == 0.05][0]
    inband = lambda u: finite(u) and 0.05 <= u <= 0.10
    base = inband(pool["cp_hi"])
    fb = inband(pool["fb_lo"]) == base and inband(pool["fb_hi"]) == base
    designs_ok = all(r["warpSizeEstimate"] <= 0.10 for r in srows if r["design"] != "pool" and r["alpha"] == 0.05)
    return {"pooled_cp_hi_in_band": base, "no_design_above_0.10": designs_ok, "failure_bounds_same_verdict": fb,
            "size_criterion_pass": base and designs_ok and fb}


def quantile_ci(xs, q, conf=0.95):
    xs = sorted(xs)
    n = len(xs)
    if n == 0:
        return float("nan"), float("nan"), float("nan")
    est = xs[max(0, math.ceil(n * q) - 1)]
    a = (1 - conf) / 2
    cdf = lambda j: bb._binom_cdf(j, n, q)
    js = [j for j in range(1, n + 1) if cdf(j - 1) <= a]
    ks = [k for k in range(1, n + 1) if cdf(k - 1) >= 1 - a]
    lo = xs[max(js) - 1] if js else float("nan")
    hi = xs[min(ks) - 1] if ks else float("nan")
    return est, lo, hi


def ks_distance(a, b):
    if not a or not b:
        return float("nan")
    pts = sorted(set(a) | set(b))
    fa = lambda v: sum(1 for x in a if x <= v) / len(a)
    fb = lambda v: sum(1 for x in b if x <= v) / len(b)
    return max(abs(fa(v) - fb(v)) for v in pts)


def law_table(reps, plan):
    p = PLANS[plan]
    rows = []
    groups = [(s,) for s in p["slots"]] + [tuple(p["slots"])]
    for g in groups:
        name = g[0] if len(g) == 1 else "pool"
        sets = {
            ("global", "outer"): [x for t, x in reps.items() if t[1] in g and t[2] == 1 and t[4] == 1 and x["status"] == "COMPLETE"],
            ("gamma", "outer"): [x for t, x in reps.items() if t[1] in g and t[2] == 2 and t[4] == 1 and x["status"] == "COMPLETE"],
            ("gamma", "warp"): [x for t, x in reps.items() if t[1] in g and t[2] == 2 and t[4] == 2 and x["status"] == "COMPLETE"],
        }
        for (hyp, kind), xs in sets.items():
            lrs = [x["lr"] for x in xs]
            zero = sum(1 for x in xs if x["lr"] == 0 or x["raw_lr"] / 2 < ZERO_D)
            for q in LAW_Q:
                est, lo, hi = quantile_ci(lrs, q)
                rows.append({"design": name, "hyp": hyp, "set": kind, "n": len(lrs), "q": q, "nullLawQuantile": est,
                             "ci_lo": lo, "ci_hi": hi, "zero_mass": zero / len(lrs) if lrs else float("nan"),
                             "q_diff_outer_minus_warp": "", "ks_outer_warp": ""})
        o = [x["lr"] for x in sets[("gamma", "outer")]]
        w = [x["lr"] for x in sets[("gamma", "warp")]]
        ks = ks_distance(o, w)
        for q in LAW_Q:
            qo, qw = quantile_ci(o, q)[0], quantile_ci(w, q)[0]
            rows.append({"design": name, "hyp": "gamma", "set": "outer-vs-warp", "n": "%d/%d" % (len(o), len(w)), "q": q,
                         "nullLawQuantile": "", "ci_lo": "", "ci_hi": "", "zero_mass": "",
                         "q_diff_outer_minus_warp": qo - qw if finite(qo) and finite(qw) else float("nan"),
                         "ks_outer_warp": ks})
    return rows


# ---------------------------------------------------------------- output
def fmt(x, p=17):
    if isinstance(x, bool):
        return str(x)
    if isinstance(x, str):
        return x
    if isinstance(x, int):
        return str(x)
    if x is None or (isinstance(x, float) and (math.isnan(x) or math.isinf(x))):
        return "n/a"
    return ("%." + str(p) + "g") % x


def write_rows(d, name, rows, cols):
    with open(os.path.join(d, name), "w", newline="", encoding="utf-8") as fh:
        w = csv.writer(fh, lineterminator="\n")
        w.writerow(cols)
        for r in rows:
            w.writerow([fmt(r.get(c, "")) for c in cols])


REP_COLS_S0 = ["cell", "slot", "hyp", "r", "kind", "status", "detail", "clipped", "null_gap", "alt_gap",
               "capped_starts", "iters", "wall_s"]
REP_COLS = REP_COLS_S0[:7] + ["raw_lr", "lr"] + REP_COLS_S0[7:]


def counts(xs):
    return {s: sum(1 for x in xs if x["status"] == s) for s in STATUSES}


def final(d, data, plan, stage, seeds, stop_reason=""):
    """Write the per-stage outputs. S0/S1 never write LR levels, p values,
    sizes or quantiles (S0: LR differences only, for INV-F). Only stage S2
    (after a completed or stopped S2) writes size.csv and law.csv."""
    out = {"plan": plan, "stage": stage, "stop_reason": stop_reason, "ceilings": plan_ceilings(plan),
           "fits_attempted_by_cell": fit_counts_by_cell(data), "fits_completed": len(data["fits"])}
    if stage == "K":
        try:
            out["k_observed"] = {str(k): {kk: v[kk] for kk in ("best_start", "best_ll", "gap", "n_valid", "n_capped", "iters", "sec")}
                                 for k, v in k_observed(data, plan)["arms"].items()}
        except Stop as e:
            out["k_stop"] = str(e)
        kr = k_replicates(data, plan)
        out["k_replicates"] = counts(kr)
        write_rows(d, "k_reps.csv", kr, REP_COLS_S0)
    else:
        reps = all_replicates(data, plan, stage)
        lr_ok = stage == "S2"
        cols = REP_COLS if lr_ok else REP_COLS_S0
        write_rows(d, "outer.csv", [x for t, x in sorted(reps.items()) if t[4] == 1], cols)
        write_rows(d, "warp.csv", [x for t, x in sorted(reps.items()) if t[4] == 2], cols)
        write_rows(d, "crn.csv", [x for t, x in sorted(reps.items()) if t[4] == 3], REP_COLS_S0)
        out["counts"] = {}
        for hyp in (1, 2):
            for kind, nm in ((1, "outer"), (2, "warp"), (3, "i2")):
                xs = [x for t, x in reps.items() if t[2] == hyp and t[4] == kind]
                if xs:
                    out["counts"]["%s_%s" % (HYP_NAME[hyp], nm)] = dict(counts(xs), planned=len(xs))
        fr = floor_checks(data, plan, reps)
        fcols = ["cell", "slot", "hyp", "r", "kind", "dlr", "material", "detail"] + (["lr12", "lr10"] if lr_ok else [])
        write_rows(d, "floor.csv", fr, fcols)
        out["floor"] = {"global_checked": sum(1 for f in fr if f["hyp"] == 1),
                        "global_material": sum(f["material"] for f in fr if f["hyp"] == 1),
                        "gamma_checked": sum(1 for f in fr if f["hyp"] == 2),
                        "gamma_material": sum(f["material"] for f in fr if f["hyp"] == 2),
                        "max_dlr": max([f["dlr"] for f in fr if finite(f["dlr"])] or [float("nan")])}
        ie = inv_e(data, plan)
        iff = inv_f(reps, plan)
        out["inv_e"] = {k: ie[k] for k in ie}
        out["inv_f"] = {k: iff[k] for k in iff if k != "pairs"}
        write_rows(d, "inv.csv", [dict(x, gate="INV-F") for x in iff["pairs"]],
                   ["gate", "slot", "hyp", "r", "status_i1", "status_i2", "abs_dlr", "pass", "detail"])
        walls = {}
        for j in data["jobs"]:
            walls.setdefault(j["jtype"], []).append(num(j["wall_s"]))
        out["job_walls_s"] = {k: {"n": len(v), "sum": sum(v), "mean": sum(v) / len(v), "max": max(v)} for k, v in walls.items()}
        caps = [x for x in reps.values() if x["capped_starts"]]
        out["replicates_with_capped_starts"] = len(caps)
        gaps = [x[g] for x in reps.values() for g in ("null_gap", "alt_gap") if finite(x[g])]
        out["max_valid_start_gap"] = max(gaps) if gaps else float("nan")
        out["clipped"] = sum(1 for x in reps.values() if x["clipped"])
        if lr_ok:
            srows = size_table(reps, plan)
            write_rows(d, "size.csv", srows, ["design", "alpha", "n", "n_warp", "rejections", "warpSizeEstimate",
                                              "cp_lo", "cp_hi", "n_noncomplete", "fb_lo", "fb_hi"])
            out["size_criterion"] = size_criterion(srows)
            write_rows(d, "law.csv", law_table(reps, plan), ["design", "hyp", "set", "n", "q", "nullLawQuantile",
                                                             "ci_lo", "ci_hi", "zero_mass", "q_diff_outer_minus_warp", "ks_outer_warp"])
    sims, rep = sims_by_tag(data), replay_by_tag(data)
    out["replay"] = {"simulated": len(sims), "replayed": sum(1 for t in sims if t in rep),
                     "exact": sum(1 for t in sims if rep.get(t) == [0.0])}
    with open(os.path.join(d, "summary_%s.json" % stage), "w", encoding="utf-8") as fh:
        json.dump(out, fh, indent=2, default=lambda o: None, allow_nan=True)
    return out


def main(argv=None):
    ap = argparse.ArgumentParser()
    ap.add_argument("--results", required=True)
    ap.add_argument("--mode", choices=("check", "gate", "checkpoint", "final"), required=True)
    ap.add_argument("--remaining-min", type=float, default=float("nan"))
    ap.add_argument("--overhead-s", type=float, default=float("nan"))
    ap.add_argument("--stage", choices=("S0", "S1", "S2", "K"), required=True)
    ap.add_argument("--plan", choices=sorted(PLANS), default="B")
    ap.add_argument("--seeds", default=os.path.join(HERE, "seeds.csv"))
    ap.add_argument("--replay-done", action="store_true")
    ap.add_argument("--stop-reason", default="")
    a = ap.parse_args(argv)
    use_plan(a.plan)
    try:
        data = load(a.results)
        seeds = load_seeds(a.seeds)
        if a.mode == "final":
            o = final(a.results, data, a.plan, a.stage, seeds, a.stop_reason)
            print("B2_FINAL stage=%s replay=%s" % (a.stage, o["replay"]))
            return 0
        if a.mode == "checkpoint":
            c = checkpoint(data, a.plan, a.remaining_min, a.overhead_s)
            with open(os.path.join(a.results, "checkpoint_S1.json"), "w", encoding="utf-8") as fh:
                json.dump(c, fh, indent=2, allow_nan=True)
            if not c["pass"]:
                raise Stop("S1 checkpoint: S2 projection %.1f min > remaining E ceiling %.1f min"
                           % (c["projection"]["mean_min"], a.remaining_min))
            print("B2_CHECKPOINT_PASS projection_mean_min=%.1f remaining_min=%.1f" % (c["projection"]["mean_min"], a.remaining_min))
            return 0
        if a.mode == "gate":
            if a.stage != "S0":
                print("B2_MALFORMED gate mode is S0 only")
                return 3
            g = gate_s0(data, a.plan, seeds)
            print("B2_S0_GATES_PASS inv_e_max_abs_dll=%.3e inv_f_max_abs_dlr=%.3e inv_f=%d/%d"
                  % (g["inv_e"]["max_abs_dll"], g["inv_f"]["max_abs_dlr"], g["inv_f"]["n_pass"], g["inv_f"]["n"]))
            return 0
        r = check(data, a.plan, a.stage, seeds, a.replay_done)
        print("B2_CONTINUE fits=%s" % r["fits"])
        return 0
    except Stop as e:
        print("B2_STOP %s" % e)
        return 2
    except (Malformed, KeyError, ValueError) as e:
        print("B2_MALFORMED %s" % e)
        return 3


if __name__ == "__main__":
    sys.exit(main())
