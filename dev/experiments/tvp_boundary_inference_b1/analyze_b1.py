"""B1 analyzer: arm endpoints, LR statistics, replicate accounting and the
frozen stop rules for the TVP-AIDS boundary-inference feasibility pilot.

This file is the single source of the classification and stop logic.
run_b1.ps1 calls it after every job (``--mode check``) and once at the end
(``--mode final``). It reads only the CSVs the driver extracts from tagged
GAUSS rows. See PROTOCOL.md. Python standard library only.

Exit codes for ``--mode check``: 0 continue, 2 stop (reason on stdout as
``B1_STOP <reason>``), 3 malformed input.
"""

import argparse
import csv
import json
import math
import os
import sys

TOBS = 200
K_STATES = 7
N_GAMMA = 3
TOL = 1e-6 * TOBS              # total-LL units (Phase C / D3 / D5 tolerance)
FLOOR_TOL_LR = 2 * TOL         # material floor-sensitivity change, LR units
B_PER_HYP = 7
MAX_BAD_PER_HYP = 1
MAX_OPT_FITS = 69
BUDGET_MIN = 45.0
CAP_RCS = (2, 11)              # CMLMT max iterations / max time
STARTS = (1, 2, 3)
HYPS = (1, 2)
HYP_NAME = {1: "global", 2: "gamma"}
PROJ_B = 199


class Stop(Exception):
    pass


def num(x):
    try:
        return float(x)
    except (TypeError, ValueError):
        return float("nan")


def finite(x):
    return x is not None and not math.isnan(x) and not math.isinf(x)


def read_csv(d, name):
    p = os.path.join(d, name)
    if not os.path.exists(p):
        return []
    with open(p, newline="", encoding="utf-8-sig") as fh:
        return list(csv.DictReader(fh))


def ikey(r, *cols):
    return tuple(int(round(num(r[c]))) for c in cols)


def load(d):
    data = {n: read_csv(d, n + ".csv") for n in
            ("fits", "fitstarts", "evals", "floor", "init", "sims", "replay", "jobs")}
    return data


# ---------------------------------------------------------------- arms
def expected_nfree(arm):
    return K_STATES - N_GAMMA if arm == 1 else K_STATES


def start_valid(r, arm):
    """Analyzer's own copy of the frozen validity rule (must agree with
    GAUSS's _b1FitValid flag)."""
    rc = num(r["rc"])
    ll = num(r["llfit"])
    nfree = num(r["nfree"])
    mfq = num(r["minfreeq"])
    mfd = num(r["maxfixdiff"])
    return (rc == 0 and finite(ll) and nfree == expected_nfree(arm)
            and finite(mfq) and mfq > 0 and mfd == 0)


def arm_endpoint(fits, hyp, b, arm):
    rows = [r for r in fits if ikey(r, "hyp", "b", "arm") == (hyp, b, arm)]
    rows.sort(key=lambda r: num(r["start"]))
    out = {"n_rows": len(rows), "n_valid": 0, "n_capped": 0, "best_start": 0,
           "best_ll": float("nan"), "gap": float("nan"), "flag_mismatch": 0,
           "capped_above_best": 0, "starts": []}
    valid_ll = []
    for r in rows:
        v = start_valid(r, arm)
        if int(num(r["valid"])) != int(v):
            out["flag_mismatch"] += 1
        rc = int(num(r["rc"])) if finite(num(r["rc"])) else -1
        if rc in CAP_RCS:
            out["n_capped"] += 1
        out["starts"].append({"start": int(num(r["start"])), "rc": rc, "ll": num(r["llfit"]),
                              "valid": int(v), "iters": num(r["iters"]), "sec": num(r["sec"])})
        if v:
            ll = num(r["llfit"])
            valid_ll.append(ll)
            if out["best_start"] == 0 or ll > out["best_ll"]:
                out["best_start"] = int(num(r["start"]))
                out["best_ll"] = ll
    out["n_valid"] = len(valid_ll)
    if valid_ll:
        out["gap"] = out["best_ll"] - min(valid_ll)
        for s in out["starts"]:
            if not s["valid"] and finite(s["ll"]) and s["ll"] > out["best_ll"] + TOL:
                out["capped_above_best"] += 1
    return out


def lr_from(ll_alt, ll_null):
    d = ll_alt - ll_null
    raw = 2 * d
    if d < -TOL:
        return raw, float("nan"), "violation"
    if d < 0:
        return raw, 0.0, "clipped"
    return raw, raw, "ok"


def eval_ll(evals, hyp, b):
    rows = [r for r in evals if ikey(r, "hyp", "b") == (hyp, b) and int(round(num(r["floorexp"]))) == -12]
    return num(rows[0]["ll"]) if rows else float("nan")


def job_row(jobs, kind, hyp=0, b=0):
    for r in jobs:
        if r["kind"] == kind and ikey(r, "hyp", "b") == (hyp, b):
            return r
    return None


def truthy(x):
    return str(x).strip().lower() in ("true", "1")


# ---------------------------------------------------------------- observed
def observed(data):
    jobs, fits, floor, init = data["jobs"], data["fits"], data["floor"], data["init"]
    j = job_row(jobs, "obs")
    if j is None:
        raise Stop("observed job missing")
    if truthy(j["timed_out"]) or truthy(j["budget_killed"]) or truthy(j["mem_killed"]):
        raise Stop("observed job killed (timeout/budget/memory)")
    if truthy(j["gauss_error"]) or not truthy(j["done"]):
        raise Stop("observed job GAUSS error or incomplete")
    res = {}
    ll0g = eval_ll(data["evals"], 1, 0)
    if not finite(ll0g):
        raise Stop("observed global-null evaluation not finite")
    nullg = arm_endpoint(fits, 2, 0, 1)
    alt = arm_endpoint(fits, 0, 0, 2)
    for nm, a in (("gamma-null", nullg), ("unrestricted", alt)):
        if a["n_rows"] != len(STARTS):
            raise Stop("observed %s arm has %d start rows, expected 3" % (nm, a["n_rows"]))
        if a["flag_mismatch"]:
            raise Stop("observed %s arm validity flag disagrees with analyzer" % nm)
        if a["n_valid"] == 0:
            raise Stop("observed %s arm has no valid converged start" % nm)
        if a["gap"] > TOL:
            raise Stop("observed %s arm valid-start LL gap %.3e > tol %.1e (operationally unresolved)" % (nm, a["gap"], TOL))
    fl = {int(round(num(r["hyp"]))): r for r in floor}
    if 2 not in fl or int(round(num(fl[2]["bestidx"]))) != nullg["best_start"]:
        raise Stop("GAUSS best gamma-null start disagrees with analyzer")
    if 1 not in fl:
        raise Stop("global floor row missing")
    for h, ll0 in ((1, ll0g), (2, nullg["best_ll"])):
        raw, lr, st = lr_from(alt["best_ll"], ll0)
        if st == "violation":
            raise Stop("observed %s: null LL exceeds alternative LL by more than tol (raw LR %.3e)" % (HYP_NAME[h], raw))
        ll12, ll10 = num(fl[h]["ll12"]), num(fl[h]["ll10"])
        if h == 1 and ll12 != ll0g:
            raise Stop("global floor row LL differs from global evaluation")
        if not (finite(ll12) and finite(ll10)):
            raise Stop("observed %s floor evaluation not finite" % HYP_NAME[h])
        lr10 = 2 * max(0.0, alt["best_ll"] - ll10)
        dlr = abs(lr10 - lr)
        res[h] = {"ll_null": ll0, "ll_alt": alt["best_ll"], "raw_lr": raw, "lr": lr,
                  "clipped": st == "clipped", "lr_floor10": lr10, "floor_dlr": dlr}
        if dlr > FLOOR_TOL_LR:
            raise Stop("floor sensitivity (%s): |LR(1e-10) - LR(1e-12)| = %.3e > %.1e" % (HYP_NAME[h], dlr, FLOOR_TOL_LR))
    ini = {int(round(num(r["hyp"]))): r for r in init}
    for h in HYPS:
        if h not in ini:
            raise Stop("smoothed initial state missing for %s" % HYP_NAME[h])
        if num(ini[h]["rtsdiff"]) != 0:
            raise Stop("smoother period-T smoothed != filtered for %s" % HYP_NAME[h])
    res["arms"] = {"gamma_null": nullg, "unrestricted": alt}
    return res


# ---------------------------------------------------------------- replicates
def replicate(data, hyp, b, obs_lr):
    j = job_row(data["jobs"], "rep", hyp, b)
    r = {"hyp": hyp, "b": b, "status": "NOT_RUN", "detail": "", "raw_lr": float("nan"),
         "lr": float("nan"), "clipped": False, "ge_obs": "", "null_gap": float("nan"),
         "alt_gap": float("nan"), "capped_starts": 0, "wall_s": float("nan")}
    if j is None:
        return r
    r["wall_s"] = num(j["wall_s"])
    if truthy(j["timed_out"]) or truthy(j["budget_killed"]):
        r["status"], r["detail"] = "TIMEOUT", "job outer timeout/budget kill"
        return r
    if truthy(j["mem_killed"]):
        r["status"], r["detail"] = "INVALID", "memory cap kill"
        return r
    if truthy(j["gauss_error"]) or not truthy(j["done"]):
        r["status"], r["detail"] = "INVALID", "GAUSS error or incomplete job"
        return r
    alt = arm_endpoint(data["fits"], hyp, b, 2)
    arms = [("alt", alt)]
    if hyp == 1:
        ll0 = eval_ll(data["evals"], 1, b)
        if not finite(ll0):
            r["status"], r["detail"] = "INVALID", "null evaluation not finite"
            return r
    else:
        nul = arm_endpoint(data["fits"], 2, b, 1)
        arms.insert(0, ("null", nul))
        ll0 = nul["best_ll"]
        r["null_gap"] = nul["gap"]
    r["alt_gap"] = alt["gap"]
    for nm, a in arms:
        r["capped_starts"] += a["n_capped"]
        if a["flag_mismatch"]:
            r["status"], r["detail"] = "INVALID", "%s validity flag mismatch" % nm
            return r
        if a["n_rows"] != len(STARTS):
            r["status"], r["detail"] = "INVALID", "%s arm has %d start rows" % (nm, a["n_rows"])
            return r
        if a["n_valid"] == 0:
            r["status"] = "CAPPED" if a["n_capped"] > 0 else "INVALID"
            r["detail"] = "%s arm has no valid start" % nm
            return r
    raw, lr, st = lr_from(alt["best_ll"], ll0)
    r["raw_lr"], r["lr"], r["clipped"] = raw, lr, st == "clipped"
    if st == "violation":
        r["status"], r["detail"] = "LR_VIOLATION", "null LL exceeds alternative LL by more than tol"
        return r
    r["status"] = "COMPLETE"
    if finite(obs_lr):
        r["ge_obs"] = int(lr >= obs_lr)
    return r


def replay_status(data):
    sims = {ikey(s, "hyp", "b"): s for s in data["sims"]}
    rep = {ikey(s, "hyp", "b"): num(s["maxdiff"]) for s in data["replay"]}
    return sims, rep


def fit_count(data):
    return len(data["fitstarts"])


def check(data, stage):
    """Raise Stop on any frozen stop rule reachable at this stage."""
    if fit_count(data) > MAX_OPT_FITS:
        raise Stop("optimized-fit ceiling: %d > %d" % (fit_count(data), MAX_OPT_FITS))
    obs = observed(data)
    if stage == "obs":
        return obs
    for h in HYPS:
        reps = [replicate(data, h, b, obs[h]["lr"]) for b in range(1, B_PER_HYP + 1)]
        bad = [x for x in reps if x["status"] in ("INVALID", "CAPPED", "TIMEOUT", "LR_VIOLATION")]
        viol = [x for x in reps if x["status"] == "LR_VIOLATION"]
        if viol:
            raise Stop("%s replicate %d: null LL exceeds alternative LL by more than tol" % (HYP_NAME[h], viol[0]["b"]))
        if len(bad) > MAX_BAD_PER_HYP:
            raise Stop("%s: %d of %d replicates invalid/capped/timed out (> %d)" % (HYP_NAME[h], len(bad), B_PER_HYP, MAX_BAD_PER_HYP))
    if stage == "replay":
        sims, rep = replay_status(data)
        for k in sims:
            if k not in rep:
                raise Stop("replicate %s simulated but not replayed" % (k,))
            if rep[k] != 0:
                raise Stop("replicate %s replay mismatch %.3e" % (k, rep[k]))
    return obs


# ---------------------------------------------------------------- final
def fmt(x, p=6):
    if isinstance(x, str):
        return x
    if x is None or (isinstance(x, float) and (math.isnan(x) or math.isinf(x))):
        return "n/a"
    if isinstance(x, bool):
        return str(x)
    if isinstance(x, int):
        return str(x)
    return ("%." + str(p) + "g") % x


def final(d, data, stop_reason):
    out = {"stop_reason": stop_reason, "tol": TOL, "floor_tol_lr": FLOOR_TOL_LR}
    try:
        obs = observed(data)
    except Stop as e:
        obs = None
        out["observed_stop"] = str(e)
    out["optimized_fits_attempted"] = fit_count(data)
    out["optimized_fits_completed"] = len(data["fits"])
    reps_all = []
    hyp_sum = {}
    for h in HYPS:
        reps = [replicate(data, h, b, obs[h]["lr"] if obs else float("nan")) for b in range(1, B_PER_HYP + 1)]
        reps_all += reps
        comp = [x for x in reps if x["status"] == "COMPLETE"]
        run = [x for x in reps if x["status"] != "NOT_RUN"]
        cnt = {s: sum(1 for x in reps if x["status"] == s) for s in
               ("COMPLETE", "INVALID", "CAPPED", "TIMEOUT", "LR_VIOLATION", "NOT_RUN")}
        ge = sum(1 for x in comp if x["ge_obs"] == 1)
        walls = [x["wall_s"] for x in run if finite(x["wall_s"])]
        hyp_sum[h] = {"counts": cnt, "attempted": len(run), "completed": len(comp),
                      "clipped": sum(1 for x in comp if x["clipped"]),
                      "count_ge_obs": ge,
                      "pilotTailFraction": (1 + ge) / (len(comp) + 1) if comp and obs else float("nan"),
                      "lr_reps": [x["lr"] for x in comp],
                      "rep_wall_mean_s": sum(walls) / len(walls) if walls else float("nan"),
                      "rep_wall_max_s": max(walls) if walls else float("nan")}
    out["hypotheses"] = hyp_sum
    sims, rep = replay_status(data)
    out["replay"] = {"simulated": len(sims), "replayed": len(rep),
                     "exact": sum(1 for k in sims if rep.get(k) == 0)}
    jobs = data["jobs"]
    jw = lambda kind: [num(r["wall_s"]) for r in jobs if r["kind"] == kind]
    obs_wall = sum(jw("obs"))
    out["walls"] = {"obs_s": obs_wall, "rep_total_s": sum(jw("rep")), "replay_s": sum(jw("replay"))}
    fsec = [num(r["sec"]) for r in data["fits"] if finite(num(r["sec"]))]
    out["fit_sec"] = {"n": len(fsec), "mean": sum(fsec) / len(fsec) if fsec else float("nan"),
                      "max": max(fsec) if fsec else float("nan")}
    proj = {}
    for h in HYPS:
        proj[h] = {"mean_min": PROJ_B * hyp_sum[h]["rep_wall_mean_s"] / 60,
                   "max_min": PROJ_B * hyp_sum[h]["rep_wall_max_s"] / 60}
    proj["total_mean_min"] = obs_wall / 60 + proj[1]["mean_min"] + proj[2]["mean_min"]
    proj["total_max_min"] = obs_wall / 60 + proj[1]["max_min"] + proj[2]["max_min"]
    proj["optimized_fits"] = 6 + PROJ_B * (3 + 6)
    out["projection_B199"] = proj
    out["observed"] = None if obs is None else {
        HYP_NAME[h]: {k: obs[h][k] for k in ("ll_null", "ll_alt", "raw_lr", "lr", "clipped", "lr_floor10", "floor_dlr")}
        for h in HYPS}
    if obs:
        out["observed_arms"] = {k: {kk: v[kk] for kk in ("best_start", "best_ll", "gap", "n_valid", "n_capped")}
                                for k, v in obs["arms"].items()}
    succeeded = (stop_reason == "" and obs is not None
                 and all(hyp_sum[h]["completed"] >= B_PER_HYP - MAX_BAD_PER_HYP for h in HYPS)
                 and out["replay"]["exact"] == out["replay"]["simulated"] == sum(hyp_sum[h]["attempted"] for h in HYPS))
    out["feasibility_succeeded"] = succeeded

    with open(os.path.join(d, "replicates.csv"), "w", newline="", encoding="utf-8") as fh:
        cols = ["hyp", "b", "status", "detail", "raw_lr", "lr", "clipped", "ge_obs", "null_gap", "alt_gap", "capped_starts", "wall_s"]
        w = csv.writer(fh)
        w.writerow(cols)
        for x in reps_all:
            w.writerow([fmt(x[c], 17) if not isinstance(x[c], str) else x[c] for c in cols])
    with open(os.path.join(d, "summary.json"), "w", encoding="utf-8") as fh:
        json.dump(out, fh, indent=2, default=lambda o: None, allow_nan=True)
    return out


def main(argv=None):
    ap = argparse.ArgumentParser()
    ap.add_argument("--results", required=True)
    ap.add_argument("--mode", choices=("check", "final"), required=True)
    ap.add_argument("--stage", choices=("obs", "rep", "replay"), default="rep")
    ap.add_argument("--stop-reason", default="")
    a = ap.parse_args(argv)
    try:
        data = load(a.results)
    except (KeyError, ValueError) as e:
        print("B1_MALFORMED %s" % e)
        return 3
    if a.mode == "check":
        try:
            check(data, a.stage)
        except Stop as e:
            print("B1_STOP %s" % e)
            return 2
        except KeyError as e:
            print("B1_MALFORMED missing column %s" % e)
            return 3
        print("B1_CONTINUE fits=%d" % fit_count(data))
        return 0
    out = final(a.results, data, a.stop_reason)
    print("B1_FINAL feasibility_succeeded=%s" % out["feasibility_succeeded"])
    return 0


if __name__ == "__main__":
    sys.exit(main())
