"""B3 offline diagnostic of the committed B2 Stage S2 evidence (DIAGNOSTIC ONLY).

Reads the frozen B2 S2 outputs read-only from ../tvp_boundary_inference_b2/
results/ (outer.csv, warp.csv, fits.csv, fitq.csv, size.csv, law.csv,
floor.csv, summary_S2.json) and writes descriptive tables to ./diag/. It runs
no GAUSS, no fit and no simulation of the TVP model; the only randomness is a
fixed-seed resampling of committed replicate units (section D3), so every
output is byte-deterministic.

Nothing computed here is a p-value, test size, coverage or calibration claim,
and nothing here may be used to re-score B2: the frozen B2 verdict (REDESIGN)
stands. Every quantity is S2-diagnostic input to the B3 design decision.

Sections:
  D1  reproduction: recompute B2's warp p-values, rejections and law
      quantiles from outer/warp rows and require equality with size.csv and
      law.csv (the diagnostic sees exactly the frozen analyzer's numbers);
  D2  outer-versus-warp law comparison by design and quantile;
  D3  Monte Carlo uncertainty of the warp-size estimate, including the
      shared-pool variability the B2 Clopper-Pearson interval ignores;
  D4  nuisance mechanism: theta_hat (fitted alpha/beta Q under the gamma
      null) against the known truth, and warp tail exceedance by whether
      theta_hat had an element on the boundary;
  D5  numerical/failure/floor/initial-state screens.

    python -I b3_diag.py            # writes diag/*.csv, diag/diag_summary.json
    python -I b3_diag.py --check    # recompute and compare with committed diag/
"""

import argparse
import csv
import json
import math
import os
import random
import sys

HERE = os.path.dirname(os.path.abspath(__file__))
B2 = os.path.normpath(os.path.join(HERE, "..", "tvp_boundary_inference_b2", "results"))
OUT = os.path.join(HERE, "diag")

SLOTS = (1, 2, 3, 4)
ALPHAS = (0.05, 0.10)
LAW_Q = (0.5, 0.9, 0.95, 0.99)          # B2 law.csv quantiles (D1 reproduction)
DIAG_Q = (0.5, 0.75, 0.9, 0.95, 0.99)    # D2 comparison quantiles
QSC = 0.1 * 2.5e-5                       # cell E q_scale (B2 PROTOCOL.md)
TRUTH = {"q1": 1e-7, "q2": 1e-7, "q6": 1e-6, "q7": 1e-6}   # Ngamma alpha/beta truth
NUIS = ("q1", "q2", "q6", "q7")          # alpha (q1,q2) | gamma (q3..q5) | beta (q6,q7)
ZERO_Q = 1e-9 * QSC                      # "numerically on the boundary" (diagnostic screen)
TOL_LL = 2e-4                            # B2 cell E start-gap tolerance (total LL)
NEAR0_LR = 4e-4                          # B2 floor tolerance on LR (near-zero LR mass)
BOOT_B = 4000
BOOT_SEED = 20261026


# ---------------------------------------------------------------- io helpers
def read(name):
    with open(os.path.join(B2, name), newline="") as fh:
        return list(csv.DictReader(fh))


def num(x):
    try:
        return float(x)
    except (TypeError, ValueError):
        return float("nan")


def finite(x):
    return isinstance(x, float) and math.isfinite(x)


def fmt(x):
    if isinstance(x, bool):
        return "true" if x else "false"
    if isinstance(x, int):
        return str(x)
    if isinstance(x, float):
        if math.isnan(x):
            return "nan"
        if math.isinf(x):
            return "inf" if x > 0 else "-inf"
        return "%.10g" % x
    return str(x)


def tag(r):
    return tuple(int(num(r[c])) for c in ("cell", "slot", "hyp", "r", "kind"))


# ---------------------------------------------------------------- statistics
def quantile(xs, q):
    """B2 law.csv order-statistic rule: x_(ceil(n q))."""
    xs = sorted(xs)
    return xs[max(0, math.ceil(len(xs) * q) - 1)] if xs else float("nan")


def ks(a, b):
    pts = sorted(set(a) | set(b))
    sa, sb = sorted(a), sorted(b)
    i = j = 0
    d = 0.0
    for v in pts:
        while i < len(sa) and sa[i] <= v:
            i += 1
        while j < len(sb) and sb[j] <= v:
            j += 1
        d = max(d, abs(i / len(sa) - j / len(sb)))
    return d


def ks_pvalue(d, n, m):
    """Asymptotic two-sample Kolmogorov p-value (descriptive)."""
    en = math.sqrt(n * m / (n + m))
    lam = (en + 0.12 + 0.11 / en) * d
    if lam < 1e-3:
        return 1.0
    s = sum(2 * (-1) ** (k - 1) * math.exp(-2 * k * k * lam * lam) for k in range(1, 101))
    return min(1.0, max(0.0, s))


def fisher_two_sided(a, b, c, d):
    """Two-sided Fisher exact p for [[a, b], [c, d]] (sum of tables as or less likely)."""
    r1, c1, n = a + b, a + c, a + b + c + d
    lo, hi = max(0, r1 + c1 - n), min(r1, c1)
    pmf = lambda x: math.comb(c1, x) * math.comb(n - c1, r1 - x) / math.comb(n, r1)
    p0 = pmf(a)
    return min(1.0, sum(pmf(x) for x in range(lo, hi + 1) if pmf(x) <= p0 * (1 + 1e-9)))


def binom_cdf(k, n, p):
    if k < 0:
        return 0.0
    if k >= n:
        return 1.0
    return sum(math.comb(n, i) * p ** i * (1 - p) ** (n - i) for i in range(k + 1))


def _bisect(pred):
    """Smallest p in [0, 1] with pred(p) true, pred monotone false -> true."""
    lo, hi = 0.0, 1.0
    for _ in range(200):
        mid = (lo + hi) / 2
        if pred(mid):
            hi = mid
        else:
            lo = mid
    return (lo + hi) / 2


def clopper_pearson(x, n, conf=0.95):
    """Same construction as b2_budget.clopper_pearson."""
    a = (1 - conf) / 2
    lo = 0.0 if x == 0 else _bisect(lambda p: 1 - binom_cdf(x - 1, n, p) >= a)
    hi = 1.0 if x == n else _bisect(lambda p: binom_cdf(x, n, p) <= a)
    return lo, hi


def ranks(xs):
    order = sorted(range(len(xs)), key=lambda i: xs[i])
    rk = [0.0] * len(xs)
    i = 0
    while i < len(order):
        j = i
        while j + 1 < len(order) and xs[order[j + 1]] == xs[order[i]]:
            j += 1
        for k in range(i, j + 1):
            rk[order[k]] = (i + j) / 2 + 1
        i = j + 1
    return rk


def spearman(a, b):
    ra, rb = ranks(a), ranks(b)
    n = len(a)
    ma, mb = sum(ra) / n, sum(rb) / n
    sab = sum((x - ma) * (y - mb) for x, y in zip(ra, rb))
    saa = sum((x - ma) ** 2 for x in ra)
    sbb = sum((y - mb) ** 2 for y in rb)
    return sab / math.sqrt(saa * sbb) if saa > 0 and sbb > 0 else float("nan")


def warp_reject_count(outer, pool, alpha):
    """B2 warp p-value (1 + #{pool >= LR}) / (n* + 1); count p <= alpha."""
    ps = sorted(pool)
    n = len(ps)
    x = 0
    for v in outer:
        # number of pool values >= v
        lo, hi = 0, n
        while lo < hi:
            mid = (lo + hi) // 2
            if ps[mid] < v:
                lo = mid + 1
            else:
                hi = mid
        if (1 + n - lo) / (n + 1) <= alpha:
            x += 1
    return x


# ---------------------------------------------------------------- loading
def load_units():
    """Per (slot, r): gamma outer LR/status, warp LR/status, gaps."""
    units = {s: {} for s in SLOTS}
    for name, kind in (("outer.csv", 1), ("warp.csv", 2)):
        for row in read(name):
            t = tag(row)
            if t[0] != 1 or t[2] != 2 or t[4] != kind:
                continue
            u = units[t[1]].setdefault(t[3], {})
            k = "o" if kind == 1 else "w"
            u[k + "_status"] = row["status"]
            u[k + "_lr"] = num(row["lr"])
            u[k + "_ngap"] = num(row["null_gap"])
            u[k + "_agap"] = num(row["alt_gap"])
            u[k + "_clip"] = row["clipped"] == "True"
            u[k + "_capped"] = int(num(row["capped_starts"])) if finite(num(row["capped_starts"])) else 0
    return units


def best_null_q():
    """Best-valid gamma-null (arm 1) Q per (slot, r, kind) by the B2 rule:
    valid start with greatest LL, ties to the earliest start."""
    q = {}
    for row in read("fitq.csv"):
        t = tag(row)
        q[t + (int(num(row["arm"])), int(num(row["start"])))] = {c: num(row[c]) for c in NUIS}
    best = {}
    for row in read("fits.csv"):
        t = tag(row)
        arm, st = int(num(row["arm"])), int(num(row["start"]))
        if t[0] != 1 or t[2] != 2 or arm != 1 or t[4] not in (1, 2) or int(num(row["valid"])) != 1:
            continue
        ll = num(row["llfit"])
        k = (t[1], t[3], t[4])
        if k not in best or ll > best[k][0] or (ll == best[k][0] and st < best[k][1]):
            best[k] = (ll, st, q[t + (arm, st)])
    return {k: v[2] for k, v in best.items()}


def complete(units, slot, k):
    return [u[k + "_lr"] for r, u in sorted(units[slot].items()) if u.get(k + "_status") == "COMPLETE"]


# ---------------------------------------------------------------- D1
def d1_reproduce(units):
    size = read("size.csv")
    law = read("law.csv")
    rows, ok = [], True
    for alpha in ALPHAS:
        tx = tn = 0
        for s in SLOTS:
            o, w = complete(units, s, "o"), complete(units, s, "w")
            x = warp_reject_count(o, w, alpha)
            ref = [r for r in size if r["design"] == str(s) and abs(num(r["alpha"]) - alpha) < 1e-12][0]
            m = (x == int(num(ref["rejections"])) and len(o) == int(num(ref["n"]))
                 and len(w) == int(num(ref["n_warp"])))
            ok &= m
            rows.append({"check": "size", "design": s, "alpha": alpha, "value": "%d/%d" % (x, len(o)), "match": m})
            tx, tn = tx + x, tn + len(o)
        ref = [r for r in size if r["design"] == "pool" and abs(num(r["alpha"]) - alpha) < 1e-12][0]
        m = tx == int(num(ref["rejections"])) and tn == int(num(ref["n"]))
        ok &= m
        rows.append({"check": "size", "design": "pool", "alpha": alpha, "value": "%d/%d" % (tx, tn), "match": m})
    for s in list(SLOTS) + ["pool"]:
        ss = SLOTS if s == "pool" else (s,)
        for setn, k in (("outer", "o"), ("warp", "w")):
            xs = [v for z in ss for v in complete(units, z, k)]
            for q in LAW_Q:
                ref = [r for r in law if r["design"] == str(s) and r["hyp"] == "gamma" and r["set"] == setn
                       and abs(num(r["q"]) - q) < 1e-12][0]
                v = quantile(xs, q)
                m = v == num(ref["nullLawQuantile"])
                ok &= m
                rows.append({"check": "law_" + setn, "design": s, "alpha": q, "value": v, "match": m})
        o = [v for z in ss for v in complete(units, z, "o")]
        w = [v for z in ss for v in complete(units, z, "w")]
        ref = [r for r in law if r["design"] == str(s) and r["set"] == "outer-vs-warp"][0]
        d = ks(o, w)
        m = abs(d - num(ref["ks_outer_warp"])) < 1e-12
        ok &= m
        rows.append({"check": "ks", "design": s, "alpha": "", "value": d, "match": m})
    return rows, ok


# ---------------------------------------------------------------- D2
def d2_law(units):
    rows = []
    for s in list(SLOTS) + ["pool"]:
        ss = SLOTS if s == "pool" else (s,)
        o = [v for z in ss for v in complete(units, z, "o")]
        w = [v for z in ss for v in complete(units, z, "w")]
        base = {"design": s, "n_outer": len(o), "n_warp": len(w)}
        for q in DIAG_Q:
            qo, qw = quantile(o, q), quantile(w, q)
            rows.append(dict(base, stat="quantile", q=q, outer=qo, warp=qw, warp_minus_outer=qw - qo, p=""))
        rows.append(dict(base, stat="near_zero_mass(LR<4e-4)", q="",
                         outer=sum(v < NEAR0_LR for v in o) / len(o), warp=sum(v < NEAR0_LR for v in w) / len(w),
                         warp_minus_outer=sum(v < NEAR0_LR for v in w) / len(w) - sum(v < NEAR0_LR for v in o) / len(o),
                         p=fisher_two_sided(sum(v < NEAR0_LR for v in o), sum(v >= NEAR0_LR for v in o),
                                            sum(v < NEAR0_LR for v in w), sum(v >= NEAR0_LR for v in w))))
        for q in (0.90, 0.95):
            c = quantile(o + w, q)        # symmetric (combined-sample) threshold
            eo, ew = sum(v > c for v in o), sum(v > c for v in w)
            rows.append(dict(base, stat="exceed_combined_q", q=q, outer=eo / len(o), warp=ew / len(w),
                             warp_minus_outer=ew / len(w) - eo / len(o),
                             p=fisher_two_sided(eo, len(o) - eo, ew, len(w) - ew)))
        d = ks(o, w)
        rows.append(dict(base, stat="ks", q="", outer="", warp="", warp_minus_outer=d, p=ks_pvalue(d, len(o), len(w))))
        gt = sum((x > y) + 0.5 * (x == y) for x in w for y in o) / (len(o) * len(w))
        rows.append(dict(base, stat="P(warp>outer)", q="", outer="", warp="", warp_minus_outer=gt - 0.5, p=""))
    return rows


# ---------------------------------------------------------------- D3
def warp_size_from_units(unit_lists, alpha):
    sizes, tx, tn = [], 0, 0
    for us in unit_lists:
        o = [u["o_lr"] for u in us if u.get("o_status") == "COMPLETE"]
        w = [u["w_lr"] for u in us if u.get("w_status") == "COMPLETE"]
        x = warp_reject_count(o, w, alpha)
        sizes.append(x / len(o))
        tx, tn = tx + x, tn + len(o)
    return sum(sizes) / len(sizes), tx / tn


def d3_uncertainty(units):
    """Unit (outer dataset r, its warp draw) is the iid sampling unit within a
    design. Paired-unit bootstrap: resample r within each design with
    replacement, recompute pool, p-values and pooled size. Also an analytic
    variance: binomial part alpha(1-alpha)/n plus the pool-quantile part
    alpha(1-alpha)/(n*+2), per design, equal-weight pooled."""
    rng = random.Random(BOOT_SEED)
    lists = [[u for _, u in sorted(units[s].items())] for s in SLOTS]
    rows, out = [], {}
    for alpha in ALPHAS:
        est_mean, est_ratio = warp_size_from_units(lists, alpha)
        bs = []
        for _ in range(BOOT_B):
            res = [[us[rng.randrange(len(us))] for _ in range(len(us))] for us in lists]
            bs.append(warp_size_from_units(res, alpha)[1])
        bs.sort()
        lo, hi = bs[int(0.025 * BOOT_B)], bs[int(0.975 * BOOT_B) - 1]
        hi1 = bs[int(0.95 * BOOT_B) - 1]
        sd_boot = math.sqrt(sum((b - sum(bs) / BOOT_B) ** 2 for b in bs) / (BOOT_B - 1))
        n_o = [sum(u.get("o_status") == "COMPLETE" for u in us) for us in lists]
        n_w = [sum(u.get("w_status") == "COMPLETE" for u in us) for us in lists]
        a = alpha * (1 - alpha)
        var_bin = sum(a / n for n in n_o) / len(SLOTS) ** 2
        var_pool = sum(a / (n + 2) for n in n_w) / len(SLOTS) ** 2
        z_bin = (est_ratio - alpha) / math.sqrt(var_bin)
        z_tot = (est_ratio - alpha) / math.sqrt(var_bin + var_pool)
        tx = round(est_ratio * sum(n_o))
        cp = clopper_pearson(tx, sum(n_o))
        r = {"alpha": alpha, "estimate_pooled_ratio": est_ratio, "estimate_design_mean": est_mean,
             "cp_lo": cp[0], "cp_hi": cp[1], "boot_lo95": lo, "boot_hi95": hi, "boot_hi_one_sided95": hi1,
             "boot_sd": sd_boot, "boot_frac_ge_alpha": sum(b >= alpha for b in bs) / BOOT_B,
             "sd_binomial_only": math.sqrt(var_bin), "sd_binomial_plus_pool": math.sqrt(var_bin + var_pool),
             "z_binomial_only": z_bin, "z_binomial_plus_pool": z_tot,
             "p_one_sided_binomial_only": 0.5 * math.erfc(-z_bin / math.sqrt(2)),
             "p_one_sided_binomial_plus_pool": 0.5 * math.erfc(-z_tot / math.sqrt(2))}
        rows.append(r)
        out[str(alpha)] = r
    return rows, out


# ---------------------------------------------------------------- D4
def d4_nuisance(units, bq):
    rows = []
    summ = {}
    for kind, lab in ((1, "outer_theta_hat"), (2, "warp_theta_starstar")):
        qs = [v for k, v in sorted(bq.items()) if k[2] == kind]
        for e in NUIS:
            vals = sorted(q[e] for q in qs)
            ratio = [v / TRUTH[e] for v in vals]
            rows.append({"set": lab, "element": e, "n": len(vals), "truth": TRUTH[e],
                         "median_ratio_to_truth": quantile(ratio, 0.5), "mean_ratio_to_truth": sum(ratio) / len(ratio),
                         "q10_ratio": quantile(ratio, 0.10), "q90_ratio": quantile(ratio, 0.90),
                         "frac_on_boundary": sum(v < ZERO_Q for v in vals) / len(vals)})
        nb = [sum(q[e] < ZERO_Q for e in NUIS) for q in qs]
        summ[lab + "_frac_any_boundary"] = sum(x > 0 for x in nb) / len(nb)
    # warp draw r is generated at theta_hat_r: does its LR* tail depend on
    # theta_hat having an element on the boundary? Threshold = each design's
    # outer empirical 95% quantile (the quantity the size estimate compares).
    strat = {True: [0, 0], False: [0, 0]}
    sp_x, sp_y = [], []
    for s in SLOTS:
        c = quantile(complete(units, s, "o"), 0.95)
        for r, u in sorted(units[s].items()):
            if u.get("w_status") != "COMPLETE" or (s, r, 1) not in bq:
                continue
            th = bq[(s, r, 1)]
            on_b = any(th[e] < ZERO_Q for e in NUIS)
            strat[on_b][0] += u["w_lr"] > c
            strat[on_b][1] += 1
            sp_x.append(sum(math.log10(max(th[e], ZERO_Q) / TRUTH[e]) for e in NUIS))
            sp_y.append(u["w_lr"])
    for k in (False, True):
        e, n = strat[k]
        rows.append({"set": "warp_exceed_outer_q95", "element": "theta_hat_any_boundary=%s" % fmt(k), "n": n,
                     "truth": "", "median_ratio_to_truth": "", "mean_ratio_to_truth": e / n if n else float("nan"),
                     "q10_ratio": "", "q90_ratio": "", "frac_on_boundary": ""})
    summ["warp_exceed_q95_no_boundary"] = strat[False][0] / strat[False][1]
    summ["warp_exceed_q95_any_boundary"] = strat[True][0] / strat[True][1]
    summ["warp_exceed_fisher_p"] = fisher_two_sided(strat[True][0], strat[True][1] - strat[True][0],
                                                    strat[False][0], strat[False][1] - strat[False][0])
    summ["spearman_warpLR_vs_sum_log_ratio"] = spearman(sp_x, sp_y)
    # outer LR versus its own theta_hat (same data), for contrast
    ox, oy = [], []
    for s in SLOTS:
        for r, u in sorted(units[s].items()):
            if u.get("o_status") == "COMPLETE" and (s, r, 1) in bq:
                th = bq[(s, r, 1)]
                ox.append(sum(math.log10(max(th[e], ZERO_Q) / TRUTH[e]) for e in NUIS))
                oy.append(u["o_lr"])
    summ["spearman_outerLR_vs_sum_log_ratio"] = spearman(ox, oy)
    return rows, summ


# ---------------------------------------------------------------- D5
def d5_numerics(units):
    summ = {}
    for k, lab in (("o", "outer"), ("w", "warp")):
        us = [u for s in SLOTS for u in units[s].values() if k + "_status" in u]
        st = {}
        for u in us:
            st[u[k + "_status"]] = st.get(u[k + "_status"], 0) + 1
        summ[lab + "_status"] = st
        summ[lab + "_null_gap_gt_tol"] = sum(finite(u[k + "_ngap"]) and u[k + "_ngap"] > TOL_LL for u in us)
        summ[lab + "_alt_gap_gt_tol"] = sum(finite(u[k + "_agap"]) and u[k + "_agap"] > TOL_LL for u in us)
        summ[lab + "_clipped"] = sum(u[k + "_clip"] for u in us)
        summ[lab + "_capped_units"] = sum(u[k + "_capped"] > 0 for u in us)
        summ[lab + "_n"] = len(us)
    # sensitivity: drop every unit with a start gap > tol in either member
    clean = [[u for _, u in sorted(units[s].items())
              if not any(finite(u.get(k + g, float("nan"))) and u[k + g] > TOL_LL
                         for k in ("o", "w") for g in ("_ngap", "_agap"))] for s in SLOTS]
    for alpha in ALPHAS:
        summ["size_excluding_gap_units_%g" % alpha] = warp_size_from_units(clean, alpha)[1]
    summ["n_units_excluding_gap"] = sum(len(c) for c in clean)
    fl = read("floor.csv")
    summ["floor_max_abs_dlr"] = max(abs(num(r["dlr"])) for r in fl if finite(num(r["dlr"])))
    summ["floor_material"] = sum(int(num(r["material"])) for r in fl)
    with open(os.path.join(B2, "summary_S2.json")) as fh:
        s2 = json.load(fh)
    summ["inv_e_pass"], summ["inv_f_pass"] = s2["inv_e"]["pass"], s2["inv_f"]["pass"]
    summ["inv_f_max_abs_dlr"] = s2["inv_f"]["max_abs_dlr"]
    summ["replay_exact"] = "%d/%d" % (s2["replay"]["exact"], s2["replay"]["simulated"])
    return summ


# ---------------------------------------------------------------- main
def write_csv(path, rows):
    cols = list(rows[0].keys())
    for r in rows:
        for c in r:
            if c not in cols:
                cols.append(c)
    with open(path, "w", newline="") as fh:
        w = csv.writer(fh, lineterminator="\n")
        w.writerow(cols)
        for r in rows:
            w.writerow([fmt(r.get(c, "")) for c in cols])


def build():
    units = load_units()
    bq = best_null_q()
    d1, ok = d1_reproduce(units)
    if not ok:
        raise SystemExit("B3_DIAG_FAIL D1 reproduction of B2 size/law outputs failed")
    d2 = d2_law(units)
    d3, d3s = d3_uncertainty(units)
    d4, d4s = d4_nuisance(units, bq)
    d5 = d5_numerics(units)
    summary = {"label": "S2-DIAGNOSTIC ONLY; not a p-value, size, coverage or calibration claim; "
                        "the frozen B2 REDESIGN verdict stands",
               "source": "dev/experiments/tvp_boundary_inference_b2/results (read-only)",
               "d1_reproduction_ok": ok, "d3": d3s, "d4": d4s, "d5": d5,
               "boot": {"B": BOOT_B, "seed": BOOT_SEED, "unit": "(outer dataset r, its warp draw) within design"}}
    return {"d1_reproduction.csv": d1, "d2_law.csv": d2, "d3_uncertainty.csv": d3, "d4_nuisance.csv": d4}, summary


def render(tables, summary, d):
    os.makedirs(d, exist_ok=True)
    for name, rows in tables.items():
        write_csv(os.path.join(d, name), rows)
    with open(os.path.join(d, "diag_summary.json"), "w", newline="\n") as fh:
        json.dump(json.loads(json.dumps(summary), parse_float=lambda s: float("%.10g" % float(s))),
                  fh, indent=2, sort_keys=True)
        fh.write("\n")


def main(argv=None):
    ap = argparse.ArgumentParser()
    ap.add_argument("--check", action="store_true", help="recompute into a temp dir and compare with diag/")
    ap.add_argument("--out", default=OUT)
    a = ap.parse_args(argv)
    tables, summary = build()
    if not a.check:
        render(tables, summary, a.out)
        print("B3_DIAG_OK wrote %s" % a.out)
        return 0
    import tempfile
    with tempfile.TemporaryDirectory() as td:
        render(tables, summary, td)
        bad = []
        for name in sorted(os.listdir(td)):
            with open(os.path.join(td, name), "rb") as f1:
                new = f1.read()
            p = os.path.join(a.out, name)
            old = open(p, "rb").read().replace(b"\r", b"") if os.path.exists(p) else None
            if old != new:
                bad.append(name)
    if bad:
        print("B3_DIAG_FAIL differs: %s" % ", ".join(bad))
        return 1
    print("B3_DIAG_OK reproduced %s" % a.out)
    return 0


if __name__ == "__main__":
    sys.exit(main())
