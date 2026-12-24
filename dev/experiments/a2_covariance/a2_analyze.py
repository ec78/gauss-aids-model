"""A2 covariance study: analysis (protocol dev/AIDS_DIRECT_LM_COVARIANCE_PROTOCOL.md
v2.3, sections 5.2-5.4, 7.3, 9, 10 and 13.2). Run once over all
outputs. Modelled on dev/experiments/pr202_stability_d5/d5_analyze.py.

    python -I a2_analyze.py --mode conf --det [--review-blocking "<finding>"]
    python -I a2_analyze.py --mode rev --det     (I1 from the detrev reruns, 10.3)
    python -I a2_analyze.py --mode conf --interim --write-interim   (10.2 interim look:
                                          integrity and runtime only, no coverage)
    python -I a2_analyze.py --mode dev --dev-closed   (dev coverage, only after A2-dev
                                          is closed; without the flag it is withheld)
    python -I a2_analyze.py --mode smoke [--out DIR] [--rmax N] [--designs 2,8]
    python -I a2_analyze.py --mode conf --det --export-csv
                                         (also writes the 13.1 CSVs: csv/k<k>_reps.csv,
                                          csv/k<k>_pb.csv next to results.json)

--designs and --rmax are harness-test options (smoke only): a study verdict
is computed over every design or not at all (9: no design dropped).

Rules, exactly as the protocol states them:
  * an interval is est +- 1.959964 SE; it covers when it contains the truth;
  * 7.3: a replication with ok = 0 (including a reproduced ABORT/TIMEOUT,
    status 91/92) or with the binding SW form unavailable (swAvailable = 0:
    HC on k /= 8, CR on D22) is a miss for every target and counts in C3;
    a target whose SE is missing, non-finite or not positive while the form
    is available is a miss for that target only, counted and listed, and
    not in C3. The comparators follow the same rules per method (SW_HC uses
    swAvailHC, SW_CR swAvailCR; NV, IG, H1 need ok = 1 and a valid SE);
  * 9: gates on point coverage, in integer counts (per 1000 replications),
    all bounds inclusive: C1 1000 sum_t covered_t in [930 K R, 970 K R];
    C2 1000 covered_t in [900 R, 990 R]; C3 1000 unavailable <= 20 R. With
    R = 1000: C1 S [32550, 33950], E [51150, 53350]; C2 [900, 990]; C3 <= 20.
    Wilson and Clopper-Pearson intervals are descriptive only;
  * 5.2 WB: a replication with ok = 0 is a WB miss and has no WB fit; the
    quantile pool is the replications with both fits ok; q_a = numpy
    quantile (method "linear") of theta*_r - theta_r; basic [est - q.975,
    est - q.025], percentile [est + q.025, est + q.975]; a failed WB fit
    only leaves the pool; failure rate = failed WB fits / replications with
    ok = 1; more than 5% labels WB UNRELIABLE;
  * 5.2-5.3 PB: B_eff = eligible replicates (ok = 1); SE_boot = SD (n - 1),
    robust SE = IQR / 1.349 (descriptive); percentile interval from the order
    statistics at ranks ceil(0.025 (B_eff + 1)) and floor(0.975 (B_eff + 1));
    more than 10 failed replicates, or an original fit with ok = 0, gives
    no PB interval (a PB miss); SE ratio SE_boot / SE_SW (gate form);
  * 5.4 the check agrees when WB basic meets C1 and C2 (integer forms, both
    families), WB is not UNRELIABLE, and the median PB SE ratio (where PB
    ran) is in [0.8, 1.25]. Never changes the verdict;
  * 9 verdicts (closed set): PASS, FAIL, STOPPED-FEASIBILITY,
    STOPPED-INTEGRITY, WITHHELD-REVIEW; other modes are labelled
    NOT A STUDY RESULT.

Outputs (--outdir, default <out>/<mode>/analysis/): results.json, tables.md
(and csv/ with --export-csv). An I1 failure or a changed caller rndseed state
is recorded in the run's integrity.csv (an integrity failure, 10.2) before
the analysis stops. The 72 h cap (11.2) is reported from budget.json:
cumulative wall time from the start of the first job of the run to the end
of its last job (det / detrev reruns included), next to the summed job
seconds; an overrun is reported and never changes the verdict.
Stand-in covariance or DGP rows (covImpl / dgpImpl = 0) are refused in every
mode except smoke.
"""
import argparse
import json
import math
import os
import statistics
import sys

sys.path.insert(0, os.path.dirname(os.path.abspath(__file__)))  # -I omits the script directory
import a2_lib as L  # noqa: E402

HERE = os.path.dirname(os.path.abspath(__file__))
BAND_C1 = L.C1_PERMILLE
BAND_C2 = L.C2_PERMILLE


# ------------------------------------------------------------------ helpers --
def _clean(xs):
    return [x for x in xs if x is not None]


def _mean(xs):
    xs = _clean(xs)
    return sum(xs) / len(xs) if xs else None


def _median(xs):
    xs = _clean(xs)
    return statistics.median(xs) if xs else None


def _sd(xs):
    xs = _clean(xs)
    return statistics.stdev(xs) if len(xs) > 1 else None


def quantile(xs, p):
    """numpy.quantile, default method "linear" (protocol 5.2)."""
    import numpy as np
    return float(np.quantile(np.asarray(xs, dtype=float), p)) if len(xs) else None


def c1_ok(sum_cov, K, R):
    return BAND_C1[0] * K * R <= 1000 * sum_cov <= BAND_C1[1] * K * R


def c2_ok(cov, R):
    return BAND_C2[0] * R <= 1000 * cov <= BAND_C2[1] * R


def c3_ok(n_unavail, R):
    return 1000 * n_unavail <= L.C3_PERMILLE * R


def gate_method(k):
    return "SW_CR" if k in L.CLUSTERED else "SW_HC"


def available(rep):
    """Protocol 7.3 / C3: a result and the binding SW form."""
    return rep["ok"] == 1 and rep["swAvailable"] == 1


def valid_se(se):
    return se is not None and math.isfinite(se) and se > 0


def interval(rep, tgt, method):
    """(lo, hi), or a reason string: "rep" (replication-level miss) or "se"
    (target-level SE miss)."""
    if rep["ok"] != 1:
        return "rep"
    if method == "SW_HC" and rep["swAvailHC"] != 1:
        return "rep"
    if method == "SW_CR" and rep["swAvailCR"] != 1:
        return "rep"
    se = tgt[L.METHODS[method]]
    est = tgt["est"]
    if est is None or not valid_se(se):
        return "se"
    return (est - L.Z975 * se, est + L.Z975 * se)


def coverage_table(reps, ivfun):
    """ivfun(x, j) -> (lo, hi) or a miss reason. Per-target integer counts."""
    R = len(reps)
    cov, low, up, rep_miss, se_miss = ([0] * L.NT for _ in range(5))
    se_miss_list = []
    per_rep = {f: [] for f in L.FAMILIES}
    for x in reps:
        hit = [0] * L.NT
        for j in range(L.NT):
            iv = ivfun(x, j)
            if iv == "rep":
                rep_miss[j] += 1
                continue
            if iv == "se":
                se_miss[j] += 1
                se_miss_list.append((int(x["rep"]["r"]), j + 1))
                continue
            truth = x["tgt"][j]["truth"]
            if truth < iv[0]:
                low[j] += 1
            elif truth > iv[1]:
                up[j] += 1
            else:
                cov[j] += 1
                hit[j] = 1
        for f, rng in L.FAMILIES.items():
            per_rep[f].append(sum(hit[j - 1] for j in rng) / len(rng))
    return {"R": R, "cov": cov, "low": low, "up": up, "rep_miss": rep_miss, "se_miss": se_miss,
            "se_miss_list": se_miss_list, "per_rep": per_rep}


def family_summary(ct, fam):
    R = ct["R"]
    idx = [j - 1 for j in L.FAMILIES[fam]]
    K = len(idx)
    s = sum(ct["cov"][j] for j in idx)
    pr = ct["per_rep"][fam]
    sd = _sd(pr)
    lo_j = min(idx, key=lambda j: ct["cov"][j])
    hi_j = max(idx, key=lambda j: ct["cov"][j])
    return {
        "K": K, "sum_covered": s, "mean": s / (K * R) if R else None,
        "mean_mc_se": (sd / math.sqrt(R)) if (sd is not None and R > 1) else None,
        "min": ct["cov"][lo_j] / R if R else None, "min_covered": ct["cov"][lo_j], "min_target": L.target_names()[lo_j],
        "max": ct["cov"][hi_j] / R if R else None, "max_covered": ct["cov"][hi_j], "max_target": L.target_names()[hi_j],
        "lower_miss_rate": sum(ct["low"][j] for j in idx) / (R * K) if R else None,
        "upper_miss_rate": sum(ct["up"][j] for j in idx) / (R * K) if R else None,
        "se_misses": sum(ct["se_miss"][j] for j in idx),
        "c1": c1_ok(s, K, R), "c2": all(c2_ok(ct["cov"][j], R) for j in idx),
    }


def gates(ct, n_unavail):
    out = {}
    for fam in L.FAMILIES:
        fs = family_summary(ct, fam)
        out[f"C1_{fam}"] = fs["c1"]
        out[f"C2_{fam}"] = fs["c2"]
    out["C3"] = c3_ok(n_unavail, ct["R"])
    out["n_unavailable"] = n_unavail
    out["pass"] = all(v for key, v in out.items() if key.startswith("C"))
    return out


def per_target(reps, ct, method):
    names = L.target_names()
    R = ct["R"]
    rows = []
    for j in range(L.NT):
        ests = [x["tgt"][j]["est"] for x in reps if x["rep"]["ok"] == 1]
        truth = reps[0]["tgt"][j]["truth"] if reps else None
        ses = []
        for x in reps:
            iv = interval(x["rep"], x["tgt"][j], method)
            if not isinstance(iv, str):
                ses.append(x["tgt"][j][L.METHODS[method]])
        sd = _sd(ests)
        mse = _mean(ses)
        c = ct["cov"][j]
        n_iv = R - ct["rep_miss"][j] - ct["se_miss"][j]
        rows.append({
            "j": j + 1, "target": names[j], "truth": truth, "covered": c, "coverage": c / R if R else None,
            "mc_se": math.sqrt((c / R) * (1 - c / R) / R) if R else None,
            "wilson": L.wilson(c, R), "clopper_pearson": L.clopper_pearson(c, R),
            "conditional": (c / n_iv) if n_iv else None, "n_interval": n_iv, "se_misses": ct["se_miss"][j],
            "lower_miss": ct["low"][j] / R if R else None, "upper_miss": ct["up"][j] / R if R else None,
            "bias": (_mean(ests) - truth) if ests else None, "mc_sd": sd, "mean_se": mse, "median_se": _median(ses),
            "se_sd_ratio": (mse / sd) if (mse is not None and sd) else None,
            "median_width": (2 * L.Z975 * _median(ses)) if ses else None,
        })
    return rows


# --------------------------------------------------------------- one design --
def methods_for(k):
    if k in L.CLUSTERED:
        return list(L.METHODS)
    return [m for m in L.METHODS if not m.endswith(("CR", "CR1"))]


def analyze_design(k, reps, pb=None, with_coverage=True):
    R = len(reps)
    gm = gate_method(k)
    ro = [x["rep"] for x in reps]
    n_unavail = sum(1 for x in ro if not available(x))
    res = {
        "k": k, "design": L.DESIGNS[k][0], "role": L.DESIGNS[k][3], "R": R, "gate_method": gm,
        "availability": {
            "n_ok0": sum(1 for x in ro if x["ok"] != 1),
            "n_abort": sum(1 for x in ro if x["status"] == L.ST_ABORT),
            "n_timeout": sum(1 for x in ro if x["status"] == L.ST_TIMEOUT),
            "n_sw_unavailable": sum(1 for x in ro if x["ok"] == 1 and x["swAvailable"] != 1),
            "n_unavailable": n_unavail,
            "ok0_r": [int(x["r"]) for x in ro if x["ok"] != 1],
            "n_wrong_basin": sum(1 for x in ro if x["pfErr"] is not None and x["pfErr"] > L.WRONG_BASIN),
            "n_near_tie": sum(1 for x in ro if x["nearTie"] == 1),
            "n_h_ok0": sum(1 for x in ro if x["ok"] == 1 and x["hOk"] != 1),
        },
        "integrity": {
            "rng_all_unchanged": all(x["rngMvp"] == 1 and x["rngCov"] == 1 and x["rngWb"] == 1 for x in ro),
            "cov_impl": sorted({int(x["covImpl"]) for x in ro}),
            "dgp_impl": sorted({int(x["dgpImpl"]) for x in ro}),
        },
        "runtime": runtime(ro, pb),
    }
    if not with_coverage:
        return res
    cts = {m: coverage_table(reps, lambda x, j, m=m: interval(x["rep"], x["tgt"][j], m)) for m in methods_for(k)}
    res["methods"] = {m: {f: family_summary(ct, f) for f in L.FAMILIES} for m, ct in cts.items()}
    res["targets"] = per_target(reps, cts[gm], gm)
    res["se_miss_list"] = cts[gm]["se_miss_list"]
    if k in L.BINDING:
        res["gates"] = gates(cts[gm], n_unavail)
    # conditional coverage (available replications only), gate method
    avail = [x for x in reps if available(x["rep"])]
    if avail:
        cta = coverage_table(avail, lambda x, j: interval(x["rep"], x["tgt"][j], gm))
        res["conditional"] = {f: family_summary(cta, f)["mean"] for f in L.FAMILIES}
    ratios = [t["seSwHc"] / t["seNvHc"] for x in reps if x["rep"]["ok"] == 1 and x["rep"]["swAvailHC"] == 1
              for t in x["tgt"] if valid_se(t["seSwHc"]) and valid_se(t["seNvHc"])]
    res["two_step_median_ratio_HC"] = _median(ratios)
    wb_idx = [x for x in reps if x["rep"]["pfErr"] is not None and x["rep"]["pfErr"] > L.WRONG_BASIN]
    if wb_idx:
        ctw = coverage_table(wb_idx, lambda x, j: interval(x["rep"], x["tgt"][j], gm))
        res["wrong_basin_coverage"] = {f: family_summary(ctw, f)["mean"] for f in L.FAMILIES}
    res["wb"] = warp_speed(reps)
    if pb:
        res["pb"] = per_rep_boot(k, reps, pb)
    res["check_agrees"] = check_agrees(res)
    return res


def runtime(ro, pb):
    out = {}
    for c in ("wallData", "wallMvp", "wallCov", "wallWb"):
        v = _clean(x[c] for x in ro)
        out[c] = {"mean": _mean(v), "median": _median(v), "max": max(v) if v else None}
    out["fits_over_900s"] = [int(x["r"]) for x in ro if (x["wallMvp"] or 0) > L.SLOW_FIT or (x["wallWb"] or 0) > L.SLOW_FIT]
    if pb:
        v = _clean(row["wallPb"] for e in pb.values() for row in e["rows"])
        out["wallPb"] = {"mean": _mean(v), "median": _median(v), "max": max(v) if v else None}
    return out


def warp_speed(reps):
    attempted = [x for x in reps if x["rep"]["ok"] == 1]
    pool = [x for x in attempted if x["rep"]["wbOk"] == 1]
    n_fail = len(attempted) - len(pool)
    q = []
    for j in range(L.NT):
        d = [x["tgt"][j]["wb"] - x["tgt"][j]["est"] for x in pool]
        q.append((quantile(d, 0.025), quantile(d, 0.975)) if d else (None, None))

    def basic(x, j):
        if x["rep"]["ok"] != 1 or q[j][0] is None:
            return "rep"
        e = x["tgt"][j]["est"]
        return (e - q[j][1], e - q[j][0])

    def pct(x, j):
        if x["rep"]["ok"] != 1 or q[j][0] is None:
            return "rep"
        e = x["tgt"][j]["est"]
        return (e + q[j][0], e + q[j][1])

    out = {"n_attempted": len(attempted), "n_fail": n_fail, "n_pool": len(pool),
           "fail_rate": n_fail / len(attempted) if attempted else None,
           "unreliable": (1000 * n_fail > L.WB_UNRELIABLE_PERMILLE * len(attempted)) if attempted else True}
    for name, fn in (("basic", basic), ("percentile", pct)):
        ct = coverage_table(reps, fn)
        fam = {f: family_summary(ct, f) for f in L.FAMILIES}
        out[name] = fam
        out[name + "_meets_C1_C2"] = all(fam[f]["c1"] and fam[f]["c2"] for f in L.FAMILIES)
    out["quantiles"] = [{"target": L.target_names()[j], "q025": q[j][0], "q975": q[j][1]} for j in range(L.NT)]
    return out


def per_rep_boot(k, reps, pb):
    gm = gate_method(k)
    byr = {int(x["rep"]["r"]): x for x in reps}
    n_reps, no_iv, ratios, rob_ratios = 0, [], [], []
    cov = [0] * L.NT
    rng_ok = True
    for (kk, r), e in sorted(pb.items()):
        if kk != k:
            continue
        n_reps += 1
        x = byr.get(r)
        if e["skipped"] or x is None or x["rep"]["ok"] != 1:
            no_iv.append({"r": r, "reason": "original fit ok = 0"})
            continue
        rng_ok = rng_ok and e["rng"] == 1 and all(row.get("rngPb") == 1 for row in e["rows"])
        elig = [row for row in e["rows"] if row["ok"] == 1]
        nf = len(e["rows"]) - len(elig)
        if nf > L.PB_MAX_FAIL:
            no_iv.append({"r": r, "reason": f"{nf} failed replicates"})
            continue
        n = len(elig)
        lo_rank = math.ceil(0.025 * (n + 1))
        hi_rank = math.floor(0.975 * (n + 1))
        for j in range(L.NT):
            v = sorted(row["v"][j] for row in elig)
            t = x["tgt"][j]
            if 1 <= lo_rank <= hi_rank <= n and v[lo_rank - 1] <= t["truth"] <= v[hi_rank - 1]:
                cov[j] += 1
            se_sw = t[L.METHODS[gm]]
            if n > 1 and not isinstance(interval(x["rep"], t, gm), str):
                ratios.append(statistics.stdev(v) / se_sw)
                rob_ratios.append((quantile(v, 0.75) - quantile(v, 0.25)) / 1.349 / se_sw)
    out = {"n_reps": n_reps, "no_interval": no_iv, "median_se_ratio": _median(ratios),
           "median_robust_se_ratio": _median(rob_ratios), "rng_all_unchanged": rng_ok}
    if n_reps:
        out["coverage"] = {f: sum(cov[j - 1] for j in L.FAMILIES[f]) / (n_reps * len(L.FAMILIES[f])) for f in L.FAMILIES}
    return out


def check_agrees(res):
    w = res["wb"]
    ok = w["basic_meets_C1_C2"] and not w["unreliable"]
    if "pb" in res and res["pb"].get("median_se_ratio") is not None:
        lo, hi = L.SE_RATIO_BAND
        ok = ok and lo <= res["pb"]["median_se_ratio"] <= hi
    return ok


# --------------------------------------------------------------- determinism --
def determinism(out_dir, mode="conf"):
    """I1 (10.2): the det reruns (detrev for a revision run, 10.3) reproduce
    the analysed run's rows on the compared fields, and the caller's rndseed
    state was unchanged."""
    det = L.load_main(out_dir, L.DET_OF[mode])
    conf = L.load_main(out_dir, mode)
    diffs = []
    for k, reps in det.items():
        cby = {x["rep"]["r"]: x for x in conf[k]}
        for x in reps:
            y = cby[x["rep"]["r"]]
            d = [s for s in L.bit_identical(x, y) if not s.startswith("mode:")]   # det 3 / detrev 5 vs 2 / 4 by construction
            if not (x["rep"]["rngMvp"] == 1 and x["rep"]["rngCov"] == 1 and x["rep"]["rngWb"] == 1):
                d.append("caller rndseed state changed")
            diffs += [f"k {k} r {int(x['rep']['r'])} {s}" for s in d]
    return {"n_reruns": sum(len(v) for v in det.values()), "differences": diffs, "pass": not diffs}


# ---------------------------------------------------------------- top level --
read_integrity = L.read_integrity


def runtime_cap(out_dir, mode, cap_hours=72.0):
    """11.2: cumulative wall time from the start of the first job of the run
    (det / detrev reruns share the run's budget.json) to the end of its last
    job, against the 72 h cap; reported, never a verdict input."""
    from datetime import datetime
    p = os.path.join(out_dir, L.STUDY_OF.get(mode, mode), "budget.json")
    if not os.path.exists(p):
        return None
    with open(p, encoding="utf-8-sig") as fh:
        b = json.load(fh)
    el = None
    if b.get("firstJob") and b.get("lastJobEnd"):
        def ts(s):
            return datetime.fromisoformat(s[:26] + s[27:] if len(s) > 32 else s).timestamp()
        try:
            el = ts(b["lastJobEnd"]) - ts(b["firstJob"])
        except ValueError:
            el = None
    out = {"first_job": b.get("firstJob"), "last_job_end": b.get("lastJobEnd"),
           "elapsed_wall_hours": el / 3600 if el is not None else None,
           "summed_job_hours": float(b.get("cumulativeSeconds", 0)) / 3600, "cap_hours": cap_hours}
    out["over_cap"] = (out["elapsed_wall_hours"] > cap_hours) if el is not None else None
    out["note"] = "the cap is enforced at the interim look only; an overrun after it is reported and does not change the verdict (11.2)"
    return out


def read_interim(out_dir, mode):
    p = os.path.join(out_dir, mode, "interim.json")
    if not os.path.exists(p):
        return None
    with open(p, encoding="utf-8") as fh:
        return json.load(fh)


def analyze(out_dir, mode, designs=None, rmax=None, with_coverage=True, det=False, review_blocking=None):
    if rmax is not None:
        if mode != "smoke":
            raise L.IntegrityError("--rmax is for the smoke (harness-test) block only")
        L.r_max_override = rmax
    if designs is not None and mode != "smoke":
        # review P3 finding 1: a partial analysis must not be able to emit a
        # closed-set label (9: no design dropped)
        raise L.IntegrityError("--designs is for the smoke (harness-test) block only; a study analysis covers every design")
    study = mode in ("conf", "rev")
    integ = read_integrity(out_dir, mode)
    interim = read_interim(out_dir, mode)
    res = {"mode": mode, "protocol": "dev/AIDS_DIRECT_LM_COVARIANCE_PROTOCOL.md v2.3",
           "coverage_reported": with_coverage, "integrity_log": integ, "interim": interim, "designs": {}}
    stopped_integrity = len(integ) >= 2
    stopped_feasibility = study and interim is not None and not interim.get("feasible", False)
    if stopped_feasibility:
        with_coverage = False      # 9: no coverage statistic for the confirmatory blocks
        res["coverage_reported"] = False
    if (not stopped_integrity) and any(r["state"] == "open" for r in integ):
        raise L.IntegrityError(f"{mode}: an open integrity failure -- fix, retire and rerun before analysis")
    main = L.load_main(out_dir, mode, designs=designs,
                       require_complete=not (stopped_integrity or stopped_feasibility))
    pb_all = L.load_pb(out_dir, mode, require_complete=(mode not in ("smoke",) and not (stopped_integrity or stopped_feasibility))) \
        if mode not in L.DET_MODES else {}
    for k, reps in main.items():
        if mode != "smoke":
            if any(int(x["rep"]["covImpl"]) == 0 for x in reps):
                raise L.IntegrityError(f"{mode} k {k}: stand-in covariance rows (covImpl = 0) -- refused")
            if any(int(x["rep"]["dgpImpl"]) == 0 for x in reps):
                raise L.IntegrityError(f"{mode} k {k}: stand-in DGP rows -- refused")
    for k in sorted(main):
        pb = {key: v for key, v in pb_all.items() if key[0] == k}
        res["designs"][k] = analyze_design(k, main[k], pb, with_coverage)
    res["stand_in_covariance"] = any(0 in d["integrity"]["cov_impl"] for d in res["designs"].values())
    if det:
        res["determinism"] = determinism(out_dir, mode)
    res["runtime_cap"] = runtime_cap(out_dir, mode)
    res["interim_projection_rule"] = INTERIM_RULE
    res["interim_projection_rule_review"] = INTERIM_RULE_REVIEW
    if mode in ("conf", "rev") and not (stopped_integrity or stopped_feasibility):
        why = integrity_problems(res)
        if why:
            n = L.record_integrity(out_dir, mode, "analysis", why[0][0], "I1", "; ".join(w for _, w in why)[:500])
            raise L.IntegrityError(f"integrity failure {n} recorded in {mode}/integrity.csv: {why[0][1]}")
    if with_coverage:
        binding = [k for k in L.BINDING if k in res["designs"]]
        res["all_binding_pass"] = len(binding) == len(L.BINDING) and all(res["designs"][k]["gates"]["pass"] for k in binding)
    res["verdict"] = verdict(res, mode, stopped_integrity, stopped_feasibility, review_blocking)
    return res


def integrity_problems(res):
    """10.2 I1 and the caller-RNG checks (main, covariance, WB and every PB
    replicate, review P3 finding 10). [(k, reason)]; empty = held. A missing
    determinism section is not listed here (the analysis is then simply not
    final; verdict() refuses)."""
    out = []
    for k, d in res["designs"].items():
        if not d["integrity"]["rng_all_unchanged"]:
            out.append((k, f"k {k}: a main/covariance/WB fit changed the caller's rndseed state"))
        if "pb" in d and not d["pb"]["rng_all_unchanged"]:
            out.append((k, f"k {k}: a PB replicate changed the caller's rndseed state"))
    det = res.get("determinism")
    if det is not None and not det["pass"]:
        k = int(det["differences"][0].split()[1]) if det["differences"] else 0
        out.append((k, f"I1: {len(det['differences'])} differences, first: {det['differences'][0] if det['differences'] else ''}"))
    return out


def verdict(res, mode, stopped_integrity, stopped_feasibility, review_blocking):
    """Protocol 9, closed set."""
    if mode not in ("conf", "rev"):
        v = f"NOT A STUDY RESULT ({mode})"
        if res.get("stand_in_covariance"):
            v += " -- STAND-IN COVARIANCE, coverage numbers are meaningless"
        return v
    if stopped_integrity:
        return "STOPPED-INTEGRITY"
    if stopped_feasibility:
        return "STOPPED-FEASIBILITY"
    rng_ok = all(d["integrity"]["rng_all_unchanged"] and d.get("pb", {}).get("rng_all_unchanged", True)
                 for d in res["designs"].values())
    det = res.get("determinism")
    if det is None or not det["pass"] or not rng_ok:
        raise L.IntegrityError("the integrity requirements of 10.2 are not met (determinism I1 missing or failed, "
                               "or a caller rndseed change): an integrity failure, not a verdict")
    if review_blocking:
        res["review_blocking"] = review_blocking
        return "WITHHELD-REVIEW"
    return "PASS" if res["all_binding_pass"] else "FAIL"


INTERIM_RULE = ("projected total hours = 41.5 h x (observed wall seconds per replication of the k = 1 block-1 job, "
                "from runlog.csv, harness overhead included) / 12.3 s; 41.5 h = protocol 11.2's 43 h total minus "
                "1.5 h of A2-dev, 12.3 s = 11.2's per-replication estimate at T = 3000. A harness reading of 11.2 "
                "(the protocol states no formula); the projection is compared with the 72 h cap.")
INTERIM_RULE_REVIEW = ("Accepted by the independent P3 re-review as a faithful reading of protocol 11.2, without a "
                       "protocol revision: projected hours = 41.5 h x observed s per replication of k = 1 / 12.3 s, "
                       "against the 72 h cap; feasible iff the observed time is at most 21.3 s per replication.")


def interim(out_dir, mode="conf", cap_hours=72.0):
    """10.2 interim look after block 1 of k = 1: integrity and runtime only
    (no coverage; no estimator-accuracy counts such as wrong-basin or
    near-tie, review P3 nit 16). Projection: INTERIM_RULE."""
    reps = L.parse_block(os.path.join(out_dir, mode, "k1_b1.txt"), mode)[1]
    d = analyze_design(1, reps, None, with_coverage=False)
    import csv
    with open(os.path.join(out_dir, mode, "runlog.csv"), encoding="utf-8-sig") as fh:
        rl = [r for r in csv.DictReader(fh) if r["part"] == "main" and r["k"] == "1" and r["unit"] == "b1"]
    secs = sum(float(r["seconds"]) for r in rl)
    per = secs / len(reps) if reps else None
    proj = 41.5 * per / 12.3 if per else None
    bud = os.path.join(out_dir, mode, "budget.json")
    cum = None
    if os.path.exists(bud):
        with open(bud, encoding="utf-8-sig") as fh:
            cum = json.load(fh).get("cumulativeSeconds")
    av = d["availability"]
    return {"design": 1, "R_seen": len(reps), "projection_rule": INTERIM_RULE,
            "projection_rule_review": INTERIM_RULE_REVIEW,
            "availability_counts": {a: av[a] for a in ("n_unavailable", "n_abort", "n_timeout")},
            "integrity": d["integrity"], "observed_seconds_per_replication": per,
            "projected_total_hours": proj, "cap_hours": cap_hours, "cumulative_seconds_so_far": cum,
            "feasible": bool(proj is not None and proj <= cap_hours)}


# ------------------------------------------------------------------- report --
def fmt(x, d=3):
    if x is None:
        return "."
    if isinstance(x, bool):
        return str(x)
    return f"{x:.{d}f}" if isinstance(x, float) else str(x)


def tables_md(res):
    out = [f"# A2 analysis tables ({res['mode']})", "", f"Verdict: **{res['verdict']}**", ""]
    if res.get("stand_in_covariance"):
        out += ["> STAND-IN covariance (a2_interfaces.src): every coverage number below is a harness test, not a statistic.", ""]
    if res["verdict"] == "STOPPED-INTEGRITY":
        out += ["> STOPPED-INTEGRITY: coverage numbers below are not interpretable.", ""]
    if not res["coverage_reported"]:
        out += ["Coverage withheld (protocol 10.1 step 3 / 10.2 interim look / STOPPED-FEASIBILITY).", ""]
    else:
        out += ["## Gates (protocol 9; SW, HC or CR on D22; integer counts)", "",
                "| k | design | R | method | S covered (mean) | E covered (mean) | S min/max | E min/max | unavail | C1 | C2 | C3 | pass |",
                "| --: | --- | --: | --- | --: | --: | --- | --- | --: | --- | --- | --- | --- |"]
        for k, d in res["designs"].items():
            if "gates" not in d:
                continue
            g = d["gates"]
            s, e = d["methods"][d["gate_method"]]["S"], d["methods"][d["gate_method"]]["E"]
            out.append(f"| {k} | {d['design']} | {d['R']} | {d['gate_method']} | {s['sum_covered']} ({fmt(s['mean'], 4)}) | "
                       f"{e['sum_covered']} ({fmt(e['mean'], 4)}) | {s['min_covered']}/{s['max_covered']} | "
                       f"{e['min_covered']}/{e['max_covered']} | {g['n_unavailable']} | {g['C1_S'] and g['C1_E']} | "
                       f"{g['C2_S'] and g['C2_E']} | {g['C3']} | **{g['pass']}** |")
        out += ["", "## Every method, family mean coverage (descriptive except the gate form)", "",
                "| k | method | S mean (MC SE) | E mean (MC SE) | S tails lo/hi | E tails lo/hi | SE misses S/E |",
                "| --: | --- | --- | --- | --- | --- | --- |"]
        for k, d in res["designs"].items():
            for m, f in d["methods"].items():
                out.append(f"| {k} | {m} | {fmt(f['S']['mean'], 4)} ({fmt(f['S']['mean_mc_se'], 4)}) | "
                           f"{fmt(f['E']['mean'], 4)} ({fmt(f['E']['mean_mc_se'], 4)}) | "
                           f"{fmt(f['S']['lower_miss_rate'])}/{fmt(f['S']['upper_miss_rate'])} | "
                           f"{fmt(f['E']['lower_miss_rate'])}/{fmt(f['E']['upper_miss_rate'])} | "
                           f"{f['S']['se_misses']}/{f['E']['se_misses']} |")
        out += ["", "## Bootstrap check (protocol 5.4)", "",
                "| k | WB attempted | WB fail | unreliable | WB basic S/E | WB pct S/E | basic meets C1+C2 | PB reps | PB median SE ratio | agrees |",
                "| --: | --: | --: | --- | --- | --- | --- | --: | --: | --- |"]
        for k, d in res["designs"].items():
            w = d["wb"]
            pbr = d.get("pb", {})
            out.append(f"| {k} | {w['n_attempted']} | {w['n_fail']} | {w['unreliable']} | "
                       f"{fmt(w['basic']['S']['mean'], 4)}/{fmt(w['basic']['E']['mean'], 4)} | "
                       f"{fmt(w['percentile']['S']['mean'], 4)}/{fmt(w['percentile']['E']['mean'], 4)} | "
                       f"{w['basic_meets_C1_C2']} | {pbr.get('n_reps', 0)} | {fmt(pbr.get('median_se_ratio'))} | {d['check_agrees']} |")
    out += ["", "## Availability, integrity, runtime", "",
            "| k | R | ok=0 | ABORT | TIMEOUT | SW unavail | wrong basin | near tie | RNG unchanged | covImpl | wallMvp mean | wallWb mean | wallCov mean | >900 s |",
            "| --: | --: | --: | --: | --: | --: | --: | --: | --- | --- | --: | --: | --: | --- |"]
    for k, d in res["designs"].items():
        a, rt = d["availability"], d["runtime"]
        out.append(f"| {k} | {d['R']} | {a['n_ok0']} | {a['n_abort']} | {a['n_timeout']} | {a['n_sw_unavailable']} | "
                   f"{a['n_wrong_basin']} | {a['n_near_tie']} | {d['integrity']['rng_all_unchanged']} | {d['integrity']['cov_impl']} | "
                   f"{fmt(rt['wallMvp']['mean'], 2)} | {fmt(rt['wallWb']['mean'], 2)} | {fmt(rt['wallCov']['mean'], 2)} | {rt['fits_over_900s']} |")
    if "determinism" in res:
        dd = res["determinism"]
        out += ["", f"Determinism I1: {dd['n_reruns']} reruns, pass = {dd['pass']}"]
    rc = res.get("runtime_cap")
    if rc:
        out += ["", "## Runtime against the 72 h cap (protocol 11.2)", "",
                f"Elapsed wall time from the first job to the end of the last: {fmt(rc['elapsed_wall_hours'], 2)} h "
                f"(summed job time {fmt(rc['summed_job_hours'], 2)} h); cap {rc['cap_hours']} h; over the cap: {rc['over_cap']}. "
                f"{rc['note']}."]
    out += ["", f"Interim projection rule: {res.get('interim_projection_rule', INTERIM_RULE)}"]
    out += ["", f"Interim projection rule review: {res.get('interim_projection_rule_review', INTERIM_RULE_REVIEW)}"]
    out += ["", f"Integrity log entries: {len(res['integrity_log'])}"]
    return "\n".join(out) + "\n"


def export_csv(out_dir, mode, dest):
    """Protocol 13.1 CSVs (review P3 nit 14), next to results.json:
    csv/k<k>_reps.csv, one row per replication: every MAIN and WB column,
    then per target j the estimate, truth, the 7 SEs and the WB value
    (columns <field>_<j>); csv/k<k>_pb.csv, one row per PB replicate: every
    PB column (SKIP records as one row with status SKIP). Values are the
    %.17g text of the run files. The tagged block files stay the primary
    record; these are derived from them."""
    import csv
    os.makedirs(dest, exist_ok=True)
    main = L.load_main(out_dir, mode, require_complete=False)
    tf = [c for c in L.TGT_COLS if c not in ("k", "r", "j")]
    for k, reps in sorted(main.items()):
        cols = list(L.MAIN_COLS) + [c for c in L.WB_COLS if c not in ("k", "r")]
        cols += [f"{c}_{j}" for j in range(1, L.NT + 1) for c in tf + ["wb"]]
        with open(os.path.join(dest, f"k{k}_reps.csv"), "w", encoding="utf-8", newline="") as fh:
            w = csv.writer(fh)
            w.writerow(cols)
            for x in reps:
                tk = x["_tokens"]
                row = list(tk["MAIN"]) + list(tk["WB"][2:])
                for j in range(L.NT):
                    tt = tk["TGT"][j]
                    row += [tt[L.TGT_COLS.index(c)] for c in tf] + [tk["WBV"][2 + j]]
                w.writerow(row)
    d = os.path.join(out_dir, mode, "pb")
    if os.path.isdir(d):
        byk = {}
        for name in sorted(os.listdir(d)):
            if L.PB_RE.match(name):
                hdr, _, _, toks, skipped = L.parse_pb(os.path.join(d, name), mode)
                k, r = int(hdr["k"]), int(hdr["r"])
                rows = [[str(k), str(r), ".", ".", "SKIP"] + ["."] * (len(L.PB_COLS) - 5)] if skipped else toks
                byk.setdefault(k, []).extend(sorted(rows, key=lambda t: (int(float(t[1])), 0 if t[2] == "." else int(float(t[2])))))
        for k, rows in byk.items():
            with open(os.path.join(dest, f"k{k}_pb.csv"), "w", encoding="utf-8", newline="") as fh:
                w = csv.writer(fh)
                w.writerow(L.PB_COLS)
                w.writerows(sorted(rows, key=lambda t: (int(float(t[1])), 0 if t[2] == "." else int(float(t[2])))))


def _jsonable(o):
    if isinstance(o, dict):
        return {str(a): _jsonable(b) for a, b in o.items()}
    if isinstance(o, (list, tuple)):
        return [_jsonable(x) for x in o]
    return o


def main(argv=None):
    ap = argparse.ArgumentParser(description=__doc__, formatter_class=argparse.RawDescriptionHelpFormatter)
    ap.add_argument("--mode", required=True, choices=list(L.MODES))
    ap.add_argument("--out", default=os.path.join(HERE, "out"))
    ap.add_argument("--outdir")
    ap.add_argument("--designs")
    ap.add_argument("--rmax", type=int)
    ap.add_argument("--det", action="store_true")
    ap.add_argument("--dev-closed", action="store_true")
    ap.add_argument("--interim", action="store_true")
    ap.add_argument("--write-interim", action="store_true")
    ap.add_argument("--review-blocking")
    ap.add_argument("--export-csv", action="store_true")
    a = ap.parse_args(argv)
    try:
        if a.interim:
            r = interim(a.out, a.mode)
            print(json.dumps(_jsonable(r), indent=1))
            if a.write_interim:
                p = os.path.join(a.out, a.mode, "interim.json")
                if os.path.exists(p):
                    print("interim.json exists -- the interim look is taken once. STOP.")
                    return 1
                with open(p, "w", newline="\n") as fh:
                    json.dump(_jsonable(r), fh, indent=1)
                    fh.write("\n")
            return 0
        designs = [int(x) for x in a.designs.split(",")] if a.designs else None
        with_cov = not (a.mode == "dev" and not a.dev_closed)
        res = analyze(a.out, a.mode, designs, a.rmax, with_cov, a.det, a.review_blocking)
    except L.IntegrityError as e:
        print(f"A2 ANALYSIS INTEGRITY ERROR: {e}")
        return 2
    od = a.outdir or os.path.join(a.out, a.mode, "analysis")
    os.makedirs(od, exist_ok=True)
    with open(os.path.join(od, "results.json"), "w", newline="\n") as fh:
        json.dump(_jsonable(res), fh, indent=1)
        fh.write("\n")
    with open(os.path.join(od, "tables.md"), "w", newline="\n") as fh:
        fh.write(tables_md(res))
    if a.export_csv:
        export_csv(a.out, a.mode, os.path.join(od, "csv"))
    print(f"A2 analysis ({a.mode}): {len(res['designs'])} designs; verdict: {res['verdict']}; wrote {od}")
    return 0


if __name__ == "__main__":
    sys.exit(main())
