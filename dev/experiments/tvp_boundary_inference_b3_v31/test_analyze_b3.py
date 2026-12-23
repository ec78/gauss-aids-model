"""Analyzer fixtures for analyze_b3.py (synthetic rows plus the committed B2
S0 rows read-only; no GAUSS).

B2's fixture set carried over to the B3 unit (complete, invalid, capped,
timeout, clipped LR, LR violation, validity-flag mismatch, missing start
rows, warp without an outer endpoint, replay mismatch and missing replay,
seed/design consistency, fit ceiling, no reruns, floor checks, failure
budgets) plus the B3 paths: the oracle family (independent of the outer
job, counted separately), CRN invariance, G-EQ bitwise comparison and the
moracle theta_hat-mode equivalence (on the committed B2 rows), INV-E-lite,
the S0 gate, the non-claim before S4 (no LR level, p value, S_W, S_O or
Delta written), the S4 estimands against a brute-force p-value rule, the
NC range and the decision rule, the paired-unit bootstrap (determinism,
pairing), the verdict withheld on a stop or an incomplete replay, the A2
holdout, and the scope constants (fit ceiling = the frozen formula).

Protocol v2, amendment A1: a planned job that is not run counts. Recorded
skips (skipped.csv) are SKIPPED, never both run and skipped or skipped
twice; the v1 S1 incident replayed through the CLI the driver calls stops
at the 5th skipped study moracle; unrecorded gaps before the last recorded
job are SKIPPED (the v1 defect stops even without a skip record);
--stage-complete counts the unrecorded tail of a finished stage; any S0
skip stops.

    python -I -B test_analyze_b3.py      # ALL N CHECKS PASSED / N CHECKS FAILED
"""

import contextlib
import copy
import io
import json
import os
import random
import shutil
import sys
import tempfile

sys.dont_write_bytecode = True
HERE = os.path.dirname(os.path.abspath(__file__))
sys.path.insert(0, HERE)
import analyze_b3 as A  # noqa: E402
import b3_budget as bb  # noqa: E402

A2 = A.A2
results = []


def check(name, cond):
    results.append(bool(cond))
    print("%s %s" % ("PASS" if cond else "FAIL", name))


def stops(f, *a, **k):
    try:
        f(*a, **k)
        return ""
    except (A.Stop, A2.Stop) as e:
        return str(e) or "stop"


SEEDS = A.load_seeds(os.path.join(HERE, "seeds.csv"))
B2SEEDS = A.load_b2_seeds()
B2 = A.load(A.B2_RESULTS)


def empty():
    return {n: [] for n in A.TABLES}


def s(x):
    return repr(float(x))


def job(jid, jtype, stage, t, **kw):
    r = {"job_id": jid, "jtype": jtype, "stage": stage, "cell": "1", "slot": str(t[1]), "hyp": "2", "r": str(t[3]),
         "started": "t", "wall_s": "10", "outer_timeout_s": "900", "timed_out": "False", "budget_killed": "False",
         "mem_killed": "False", "peak_ws_mb": "100", "free_gb": "2", "gauss_error": "False", "done": "True", "log": "x"}
    r.update(kw)
    return r


def arm(data, t, a, lls, rcs=(0, 0, 0), nfree=None, valid=None):
    nfree = nfree if nfree is not None else A2.expected_nfree(1, a)
    for i, (ll, rc) in enumerate(zip(lls, rcs), 1):
        base = {"cell": "1", "slot": str(t[1]), "hyp": "2", "r": str(t[3]), "kind": str(t[4]), "arm": str(a),
                "start": str(i), "qmult": "1"}
        data["fitstarts"].append(dict(base))
        v = int(rc == 0 and ll is not None) if valid is None else valid
        data["fits"].append(dict(base, rc=str(rc), iters="5", fct=s(ll if ll is not None else 0), llfit=s(ll) if ll is not None else "nan",
                                 valid=str(v), nfree=str(nfree), minfreeq="1e-8", maxfixdiff="0", sec="0.5"))


def unit(data, slot, r, kind, lnull=1000.0, lalt=1001.0, stage=None, jobkw=None, floor=None, nullq=True, sims=True):
    """One COMPLETE-by-default unit member with frozen seeds."""
    t = (1, slot, 2, r, kind)
    stage = stage or A.stage_of(r)
    data["jobs"].append(job(A.job_id(t), A.JOB_BASE[kind], stage, t, **(jobkw or {})))
    arm(data, t, 1, [lnull, lnull - 1e-9, lnull - 1e-8])
    arm(data, t, 2, [lalt, lalt - 1e-9, lalt - 1e-8])
    if floor is not None:
        arm(data, t, 3, floor)
    if sims:
        e = A.expected_seeds(SEEDS, t)
        data["sims"].append({"cell": "1", "slot": str(slot), "hyp": "2", "r": str(r), "kind": str(kind),
                             "sseed": str(e[0]), "oseed": str(e[1]), "sumy": "1", "sumabsy": "2", "sumstates": "3"})
    if kind == 1 and nullq:
        data["nullq"].append({"cell": "1", "slot": str(slot), "hyp": "2", "r": str(r), "kind": "1",
                              "q1": "1e-7", "q2": "1e-7", "q3": "2.5e-18", "q4": "2.5e-18", "q5": "2.5e-18", "q6": "1e-6", "q7": "1e-6"})
    return t


def full_unit(data, slot, r, lr=(2.0, 2.0, 2.0), **kw):
    for k in (1, 2, 3):
        unit(data, slot, r, k, lnull=1000.0, lalt=1000.0 + lr[k - 1] / 2,
             floor=([1000.0, 1000.0, 1000.0] if (k == 1 and r <= A.FLOOR_R) else None), **kw)


def stage_data(stage="S1", lr=None):
    d = empty()
    last = A.STAGE_R[stage][1]
    for slot in A.SLOTS:
        for r in range(1, last + 1):
            full_unit(d, slot, r, lr=lr(slot, r) if lr else (2.0, 2.0, 2.0))
    return d


def status(d, t):
    return A.all_units(d, "S1")[t]["status"]


# ---------------------------------------------------------------- unit statuses (B2 rules)
d = empty()
t = unit(d, 1, 1, 1)
check("complete outer unit", status(d, t) == "COMPLETE")
d = empty()
t = unit(d, 1, 1, 2, jobkw={"gauss_error": "True"})
check("GAUSS error -> INVALID", status(d, t) == "INVALID")
d = empty()
t = unit(d, 1, 1, 3, jobkw={"timed_out": "True"})
check("oracle timeout -> TIMEOUT", status(d, t) == "TIMEOUT")
d = empty()
t = (1, 1, 2, 1, 1)
d["jobs"].append(job("mout-s1-r1", "mout", "S1", t))
arm(d, t, 1, [None, None, None], rcs=(2, 11, 3))
arm(d, t, 2, [1001.0, 1001.0, 1001.0])
check("no valid null start with caps -> CAPPED", status(d, t) == "CAPPED")
d = empty()
t = unit(d, 1, 1, 1, lnull=1000.0, lalt=1000.0 - 1e-4)
x = A.all_units(d, "S1")[t]
check("clipped LR -> COMPLETE with LR 0", x["status"] == "COMPLETE" and x["lr"] == 0.0 and x["clipped"])
d = empty()
t = unit(d, 1, 1, 1, lnull=1000.0, lalt=1000.0 - 1e-3)
check("LR violation -> LR_VIOLATION", status(d, t) == "LR_VIOLATION")
d = empty()
t = (1, 1, 2, 1, 2)
d["jobs"].append(job("mwarp-s1-r1", "mwarp", "S1", t))
arm(d, t, 1, [1000.0] * 3, valid=0)
arm(d, t, 2, [1001.0] * 3)
check("validity flag mismatch -> INVALID", status(d, t) == "INVALID")
d = empty()
t = (1, 1, 2, 1, 1)
d["jobs"].append(job("mout-s1-r1", "mout", "S1", t))
arm(d, t, 1, [1000.0, 1000.0])
arm(d, t, 2, [1001.0] * 3)
check("arm with 2 start rows -> INVALID", status(d, t) == "INVALID")
d = empty()
unit(d, 1, 1, 1, nullq=False)
u = A.all_units(d, "S1")
check("warp whose outer saved no theta_hat -> INVALID (not NOT_RUN)", u[(1, 1, 2, 1, 2)]["status"] == "INVALID"
      and "nullq" in u[(1, 1, 2, 1, 2)]["detail"])
check("oracle not run is NOT_RUN (no outer dependency)", u[(1, 1, 2, 1, 3)]["status"] == "NOT_RUN")
d = empty()
unit(d, 1, 1, 1, jobkw={"gauss_error": "True"}, nullq=False)
unit(d, 1, 1, 3)
u = A.all_units(d, "S1")
check("oracle runs and completes although the outer job failed", u[(1, 1, 2, 1, 3)]["status"] == "COMPLETE"
      and u[(1, 1, 2, 1, 1)]["status"] == "INVALID")
d = empty()
t = unit(d, 1, 1, 3)
d["replay"].append({"cell": "1", "slot": "1", "hyp": "2", "r": "1", "kind": "3", "maxdiff": "1e-15"})
check("replay mismatch -> REPLAY_MISMATCH", status(d, t) == "REPLAY_MISMATCH")

# ---------------------------------------------------------------- consistency, CRN, ceilings, reruns
d = empty()
unit(d, 1, 1, 2)
d["sims"][0]["sseed"] = str(A.expected_seeds(SEEDS, (1, 1, 2, 1, 1))[0])
check("warp draw with outer seeds -> stop", "seeds" in stops(A.consistency, d, SEEDS))
d = empty()
unit(d, 1, 1, 3)
d["sims"][0]["oseed"] = "81122001"
check("oracle draw off the boot streams -> stop", "seeds" in stops(A.consistency, d, SEEDS))
d = empty()
unit(d, 2, 7, 2)
unit(d, 2, 7, 3)
check("CRN: oracle carries its warp draw's boot seeds", A.crn_check(d) == 1 and stops(A.consistency, d, SEEDS) == "")
d2 = copy.deepcopy(d)
d2["sims"][1]["sseed"] = "1"
check("CRN violation detected", "CRN violated" in stops(A.crn_check, d2))
d = empty()
for k in ("a", "b"):
    d["design"].append({"cell": "1", "slot": "1", "dataseed": "1001", "tobs": "200", "k": "7", "sumy": "1" if k == "a" else "2",
                        "sumlx": "1", "sumh": "1", "qsc": "1"})
check("design rows differing between jobs -> stop", "differ" in stops(A.consistency, d, SEEDS))
d = empty()
d["fitstarts"] = [{"cell": "1"}] * (A.FIT_CEIL + 1)
check("fit ceiling 14,625 enforced", "ceiling" in stops(A.check_ceiling, d))
g = empty()
g["fitstarts"] = [{"cell": "1"}] * 105
d["fitstarts"] = [{"cell": "1"}] * (A.FIT_CEIL - 104)
check("G-EQ fits count toward the ceiling", "ceiling" in stops(A.check_ceiling, d, g))
d = empty()
unit(d, 1, 1, 1)
d["jobs"].append(dict(d["jobs"][0]))
check("job id twice -> stop (no rerun)", "twice" in stops(A.jobs_by_id, d))
d = empty()
unit(d, 1, 1, 1)
check("simulated but not replayed -> stop only when replay required",
      stops(A.check_replay, d, False) == "" and "not replayed" in stops(A.check_replay, d, True))

# ---------------------------------------------------------------- failure budget, floor
d = empty()
for r in range(1, 51):
    unit(d, 1 + (r - 1) // 13, r, 3, jobkw={"timed_out": "True"} if r <= 4 else None)
check("4 non-COMPLETE oracle units in a stage pass", stops(A.failure_budget, A.all_units(d, "S1")) == "")
d["jobs"][4]["timed_out"] = "True"
check("5 non-COMPLETE oracle units in a stage stop", "stage S1" in stops(A.failure_budget, A.all_units(d, "S1")))
d = empty()
for i, r in enumerate([1, 2, 3, 4, 51, 52, 53, 54, 101, 102, 103, 104, 151, 152, 153, 154, 155]):
    unit(d, 1 + i % 4, r, 1, lnull=1000.0, lalt=990.0)
units = A.all_units(d, "S4")
check("17th non-COMPLETE outer unit stops (LR violations count)", "outer family: 17" in stops(A.failure_budget, units))
del units[[t for t in units if t[3] == 155 and t[4] == 1][0]]
check("16 non-COMPLETE outer units pass", stops(A.failure_budget, units) == "")
check("families counted separately", all(x["status"] == "NOT_RUN" for t, x in units.items() if t[4] != 1))
d = empty()
for r in (1, 2, 3):
    unit(d, 1, r, 1, lnull=1000.0, lalt=1001.0, floor=[1000.0 - 0.01] * 3)
fr = A.floor_checks(d, A.all_units(d, "S1"))
check("floor: 3 material checks stop", len(fr) == 3 and "material" in stops(A.floor_stops, fr))
d = empty()
unit(d, 1, 1, 1, floor=[1000.0 - 0.01] * 3)
unit(d, 1, 2, 1, floor=[None, None, None])
unit(d, 1, 3, 1, floor=[1000.0] * 3)
unit(d, 1, 11, 1)
fr = A.floor_checks(d, A.all_units(d, "S1"))
check("floor: unevaluable arm 3 is material; r > 10 not checked; 2 material pass",
      len(fr) == 3 and sum(f["material"] for f in fr) == 2 and stops(A.floor_stops, fr) == "")

# ---------------------------------------------------------------- INV-E-lite
def inve_data(dll=1e-12):
    d = empty()
    for r in range(1, A.NINV + 1):
        e = A.expected_seeds(SEEDS, (1, 1, 2, r, 1))
        d["invsim"].append({"cell": "1", "slot": "1", "hyp": "2", "r": str(r), "sseed": str(e[0]), "oseed": str(e[1]),
                            "sumy": "1", "sumabsy": "2", "sumstates": "3"})
        for q in A.INV_E_QIDS:
            for c in A.INV_E_CIDS:
                d["inve"].append({"cell": "1", "slot": "1", "hyp": "2", "r": str(r), "qid": str(q), "cid": str(c),
                                  "ll0": "1000", "ll1": "1000", "dll": s(dll)})
    return d


ie = A.inv_e_lite(inve_data())
check("INV-E-lite passes with 240 rows", ie["pass"] and ie["n_rows"] == 240 == ie["expected_rows"])
d = inve_data()
d["inve"][17]["dll"] = "2e-7"
check("INV-E-lite fails on |dLL| > 1e-7", not A.inv_e_lite(d)["pass"])
d = inve_data()
d["inve"][5]["dll"] = "nan"
check("INV-E-lite fails on a non-finite dLL", not A.inv_e_lite(d)["pass"])
d = inve_data()
d["inve"].pop()
check("INV-E-lite fails on a missing row", not A.inv_e_lite(d)["pass"])
d = inve_data()
unit(d, 1, 3, 1)
d["sims"][0]["sumy"] = "9"
check("INV-E-lite fails if its dataset differs from the study outer dataset", not A.inv_e_lite(d)["pass"])
d = inve_data()
d["invsim"][0]["sseed"] = "1"
check("INV-E-lite dataset seeds checked", "INV-E-lite" in stops(A.consistency, d, SEEDS))


# ---------------------------------------------------------------- G-EQ (committed B2 rows, read-only)
def geq_data():
    g = empty()
    for r in range(1, A.GEQ_R + 1):
        for kind in (1, 2):
            t = (1, 1, 2, r, kind)
            for tbl in ("fits", "fitq", "sims", "fitstarts", "nullq", "design"):
                if tbl == "design":
                    continue
                rows = [dict(x) for x in B2[tbl] if A.tag(x) == t]
                g[tbl] += rows
                if kind == 2:
                    for x in rows:
                        y = dict(x)
                        y["kind"] = "3.0000000000000000e+00"
                        g[tbl].append(y)
    g["design"] = [dict(x) for x in B2["design"] if A.ival(x["slot"]) == 1 and A.ival(x["cell"]) == 1][:1]
    return g


g = geq_data()
gr = A.geq_gate(g, B2)
check("G-EQ: committed B2 rows reproduce themselves (45 comparisons equal)", len(gr) == 45 and all(x["equal"] for x in gr))
check("G-EQ: 105 fits in the five units", len(g["fits"]) == 105 and len(g["fitstarts"]) == 105)
g2 = copy.deepcopy(g)
for x in g2["fits"]:
    x["sec"] = "99"
check("G-EQ ignores seconds only", all(x["equal"] for x in A.geq_gate(g2, B2)))
g2 = copy.deepcopy(g)
x = [y for y in g2["fits"] if A.tag(y) == (1, 1, 2, 3, 1)][4]
x["llfit"] = x["llfit"][:-3] + ("000" if not x["llfit"].endswith("000") else "001")
bad = [y for y in A.geq_gate(g2, B2) if not y["equal"]]
check("G-EQ detects a last-digit llfit change", len(bad) == 1 and bad[0]["check"] == "b3_vs_b2" and bad[0]["table"] == "fits")
g2 = copy.deepcopy(g)
x = [y for y in g2["fitq"] if A.tag(y) == (1, 1, 2, 2, 3)][0]
x["q1"] = "1.0"
bad = [y for y in A.geq_gate(g2, B2) if not y["equal"]]
check("G-EQ detects theta_hat-mode oracle differing from warp", len(bad) == 1 and bad[0]["check"] == "oracle_thetahat_vs_warp")
g2 = copy.deepcopy(g)
g2["sims"] = [y for y in g2["sims"] if A.tag(y) != (1, 1, 2, 5, 3)]
check("G-EQ fails on a missing oracle row", any(not y["equal"] for y in A.geq_gate(g2, B2)))
g2 = copy.deepcopy(g)
g2["fits"] = [y for y in g2["fits"] if not (A.tag(y) == (1, 1, 2, 1, 1) and A.ival(y["arm"]) == 3)]
check("G-EQ fails without the floor arm rows", any(not y["equal"] for y in A.geq_gate(g2, B2)))
check("G-EQ sims carry B2 seeds (consistency, CRN)", stops(A.consistency, empty(), SEEDS, g, B2SEEDS) == "" and A.crn_check(g) == 5)


def s0_data():
    d = inve_data()
    d["design"] = [dict(x) for x in g["design"]]
    for jid in A.S0_JOBS:
        jt = "inve" if jid == "inve-s1" else jid.rsplit("-", 2)[0]
        rr = 0 if jid == "inve-s1" else int(jid.rsplit("-r", 1)[1])
        d["jobs"].append(job(jid, jt, "S0", (1, 1, 2, rr, 1)))
    return d


check("S0 gate passes on the fixture", stops(A.gate_s0, s0_data(), g, B2, SEEDS, B2SEEDS) == "")
d = s0_data()
d["jobs"].pop()
check("S0 gate requires exactly the 16 S0 jobs", "job set" in stops(A.gate_s0, d, g, B2, SEEDS, B2SEEDS))
d = s0_data()
unit(d, 2, 1, 1)
d["jobs"].pop()
check("S0 gate refuses study units in S0", "study units" in stops(A.gate_s0, d, g, B2, SEEDS, B2SEEDS))
d = s0_data()
d["jobs"][3]["timed_out"] = "True"
check("S0 gate stops on a G-EQ job timeout", "S0 job" in stops(A.gate_s0, d, g, B2, SEEDS, B2SEEDS))

# ---------------------------------------------------------------- non-claim before S4, S4 analysis
tmp = tempfile.mkdtemp(prefix="b3fx_")
try:
    d = stage_data("S1")
    o = A.final(tmp, d, "S1", SEEDS)
    hdr = open(os.path.join(tmp, "outer.csv")).readline()
    check("S1 final writes no LR level, p value or estimand",
          "lr" not in hdr.split(",") and not os.path.exists(os.path.join(tmp, "estimands.csv"))
          and not os.path.exists(os.path.join(tmp, "verdict.json")) and "final_analysis" not in o
          and o["counts"]["oracle"]["COMPLETE"] == 200 and o["floor"]["checked"] == 40)
    check("S1 fixture: 3,720 fits (200 units x 18 + 40 floor arms x 3)", A.fit_count(d) == 3720)
finally:
    shutil.rmtree(tmp, ignore_errors=True)


def brute(trip, alpha):
    n = xw = xo = 0
    for us in trip.values():
        pw = [u[1] for u in us if u[1] is not None]
        po = [u[2] for u in us if u[2] is not None]
        for u in us:
            if u[0] is None:
                continue
            n += 1
            xw += (1 + sum(w >= u[0] for w in pw)) / (len(pw) + 1) <= alpha
            xo += (1 + sum(w >= u[0] for w in po)) / (len(po) + 1) <= alpha
    return n, xw, xo


rng = random.Random(5)
ok = True
for _ in range(60):
    trip = {sl: [tuple(rng.choice([None, 0.0, round(rng.expovariate(1), 2)]) for _ in range(3))
                 for _ in range(rng.randint(1, 25))] for sl in A.SLOTS}
    for a in A.ALPHAS:
        e = A.estimands(trip, a)
        ok &= (e["n"], e["rej_w"], e["rej_o"]) == brute(trip, a)
check("S_W/S_O counts equal the brute-force B2 p-value rule (ties, zeros, failures)", ok)

r2 = random.Random(11)
so = []
for _ in range(300):
    trip = {sl: [(r2.random(), r2.random(), r2.random()) for _ in range(50)] for sl in A.SLOTS}
    so.append(A.estimands(trip, 0.05)["S_O"])
check("exchangeable oracle: mean S_O ~ floor(0.05 x 51) / 51", abs(sum(so) / len(so) - 2 / 51) < 0.004)

check("verdict NC_FAIL outside [0.0250, 0.0813]", A.verdict(0.0249, (0.04, 0.06), (-0.01, 0.01)) == "NC_FAIL"
      and A.verdict(0.0814, (0.04, 0.06), (-0.01, 0.01)) == "NC_FAIL" and A.verdict(0.0813, (0.04, 0.06), (-0.01, 0.01)) == "NOMINAL")
check("verdict ANTI (lower bound > 0.05)", A.verdict(0.05, (0.051, 0.09), (0.0, 0.02)) == "ANTI")
check("verdict ANTI (upper bound > 0.10)", A.verdict(0.05, (0.03, 0.101), (0.0, 0.02)) == "ANTI")
check("verdict CONSERVATIVE", A.verdict(0.05, (0.01, 0.049), (-0.05, -0.001)) == "CONSERVATIVE")
check("verdict INCONCLUSIVE (conservative, Delta interval contains 0)", A.verdict(0.05, (0.01, 0.049), (-0.05, 0.01)) == "INCONCLUSIVE")
check("verdict NOMINAL", A.verdict(0.05, (0.03, 0.07), (-0.02, 0.02)) == "NOMINAL")

trip = {sl: [(random.Random(sl * 1000 + i).random(),) * 1 + (random.Random(i).random(),) * 2 for i in range(30)] for sl in A.SLOTS}
b1 = A.bootstrap(trip, random.Random(A.BOOT_SEED), nboot=200)
b2 = A.bootstrap(trip, random.Random(A.BOOT_SEED), nboot=200)
check("bootstrap deterministic for a fixed seed", b1[0.05]["S_W"] == b2[0.05]["S_W"] and b1[0.10]["Delta"] == b2[0.10]["Delta"])
check("bootstrap keeps units paired (W pool == O pool unit by unit -> Delta 0 in every resample)",
      all(v == 0 for a in A.ALPHAS for v in b1[a]["Delta"]))
check("percentile interval indices (B = 4000: 101st and 3900th order statistics)",
      A.pct(list(range(4000))) == (100, 3899))

tmp = tempfile.mkdtemp(prefix="b3fx_")
try:
    d = stage_data("S4", lr=lambda sl, r: (((r * 37) % 200) / 20.0, ((r * 53 + sl) % 200) / 20.0, ((r * 71 + 3 * sl) % 200) / 20.0))
    for t in A.sims_by_tag(d):
        d["replay"].append({"cell": "1", "slot": str(t[1]), "hyp": "2", "r": str(t[3]), "kind": str(t[4]), "maxdiff": "0"})
    for slot in A.SLOTS:
        d["design"].append({"cell": "1", "slot": str(slot), "dataseed": str(1000 + slot), "tobs": "200", "k": "7", "sumy": "1",
                            "sumlx": "1", "sumh": "1", "qsc": "2.5e-6"})
    check("S4 fixture: 14,520 study fits (+105 G-EQ = 14,625)", A.fit_count(d) + 105 == A.FIT_CEIL)
    check("S4 check with replay done passes", stops(A.check, d, "S4", SEEDS, True) == "")
    o = A.final(tmp, d, "S4", SEEDS)
    v = json.load(open(os.path.join(tmp, "verdict.json")))
    trip = A.unit_triples(A.all_units(d, "S4"))
    n, xw, xo = brute(trip, 0.05)
    check("S4 final: estimands equal brute force and verdict given",
          abs(v["estimands"]["0.05"]["S_W"] - xw / n) < 1e-15 and abs(v["estimands"]["0.05"]["S_O"] - xo / n) < 1e-15
          and v["verdict"] in ("NOMINAL", "CONSERVATIVE", "ANTI", "INCONCLUSIVE", "NC_FAIL") and n == 800)
    est = open(os.path.join(tmp, "estimands.csv")).read()
    check("S4 labels: warpSizeEstimate / oracleWarpSizeEstimate / nuisanceEffect; no pValue/size/coverage label",
          all(k in est for k in ("warpSizeEstimate", "oracleWarpSizeEstimate", "nuisanceEffect"))
          and not any(k in est for k in ("pValue", "size of the test", "coverage")))
    lo, hi = v["estimands"]["0.05"]["ci"]["S_W"]
    check("bootstrap interval brackets the point estimate", lo <= v["estimands"]["0.05"]["S_W"] <= hi)
    ho = v["holdout_A2_exploratory"]
    tr = {a: A.estimands({sl: [u for i, u in enumerate(us) if i % 2 == 0] for sl, us in trip.items()}, a)["S_W"]
          for a in A.HOLDOUT_ALPHAS}
    want = max([a for a, x in tr.items() if x <= 0.05], default=None)
    check("A2 holdout alpha' = largest training alpha with S_W <= 0.05 (odd r train)", ho["alpha_prime"] == want)
    check("secondary files written (per_design, law, boundary)", all(os.path.exists(os.path.join(tmp, f))
                                                                    for f in ("per_design.csv", "law.csv", "boundary.csv")))
    d2 = copy.deepcopy(d)
    d2["replay"].pop()
    o2 = A.final(tmp, d2, "S4", SEEDS)
    o3 = A.final(tmp, d, "S4", SEEDS, stop_reason="x")
    check("verdict withheld on an incomplete replay or a stop", o2["final_analysis"]["verdict"] is None
          and o3["final_analysis"]["verdict"] is None and o["final_analysis"]["verdict"] is not None)
finally:
    shutil.rmtree(tmp, ignore_errors=True)

# ---------------------------------------------------------------- A1 (v2): skipped planned jobs count
def dump(data, d):
    """Write a fixture's tables as the driver/analyzer CSVs (study rows only)."""
    for nm, rows in data.items():
        if rows:
            A2.write_rows(d, nm + ".csv", rows, list(rows[0].keys()))


def cli(d, *a):
    out = io.StringIO()
    with contextlib.redirect_stdout(out):
        rc = A.main(["--results", d] + list(a))
    return rc, out.getvalue()


def skip(d, jid, stage="S1"):
    return cli(d, "--mode", "skip", "--stage", stage, "--job", jid, "--reason", "input nq_x was not saved")


check("SKIPPED is a status of its own, NOT_RUN unchanged", A.STATUSES[-1] == "SKIPPED" and "NOT_RUN" in A.STATUSES
      and A.STATUSES[:-1] == A2.STATUSES)
d = empty()
d["skipped"].append({"job_id": "moracle-s1-r1", "stage": "S1", "reason": "x"})
check("recorded oracle skip -> SKIPPED (counts as non-COMPLETE)", status(d, (1, 1, 2, 1, 3)) == "SKIPPED")
unit(d, 1, 1, 1)
d["skipped"].append({"job_id": "mwarp-s1-r1", "stage": "S1", "reason": "x"})
check("recorded warp skip -> SKIPPED once (not also INVALID)", status(d, (1, 1, 2, 1, 2)) == "SKIPPED")
d2 = copy.deepcopy(d)
d2["skipped"].append({"job_id": "mout-s1-r1", "stage": "S1", "reason": "x"})
check("a job both run and skipped -> stop", "both run" in stops(A.all_units, d2, "S1"))
d2 = copy.deepcopy(d)
d2["skipped"].append({"job_id": "moracle-s1-r1", "stage": "S1", "reason": "y"})
check("a job skipped twice -> stop", "skipped twice" in stops(A.all_units, d2, "S1"))

# The v1 S1 incident, replayed in driver order through the CLI the driver calls:
# mout/mwarp COMPLETE, every study moracle skipped. v1 kept returning B3_CONTINUE.
tmp = tempfile.mkdtemp(prefix="b3fx_a1_")
try:
    d = empty()
    codes = []
    for r in range(1, 9):
        unit(d, 1, r, 1, floor=[1000.0, 1000.0, 1000.0])
        unit(d, 1, r, 2)
        dump(d, tmp)
        rc, txt = cli(tmp, "--mode", "check", "--stage", "S1")
        if rc != 0:
            codes.append(("check", r, rc, txt))
            break
        rc, txt = skip(tmp, "moracle-s1-r%d" % r)
        codes.append(("skip", r, rc, txt))
        if rc != 0:
            break
    check("v1 incident: oracle skips r1..r4 continue (4 of 200 allowed)",
          [c[2] for c in codes[:4]] == [0, 0, 0, 0] and all("B3_SKIP_RECORDED" in c[3] for c in codes[:4]))
    check("v1 incident: the 5th skipped study moracle stops (oracle family, stage S1, > 4)",
          len(codes) == 5 and codes[4][:3] == ("skip", 5, 2) and "oracle family: 5 non-COMPLETE units in stage S1" in codes[4][3])
    sk = A.load(tmp)["skipped"]
    check("skipped.csv holds the 5 skips with stage and reason", [s["job_id"] for s in sk] == ["moracle-s1-r%d" % r for r in range(1, 6)]
          and all(s["stage"] == "S1" and s["reason"] for s in sk))
    rc, txt = skip(tmp, "moracle-s1-r5")
    check("skipping a job twice via the CLI stops", rc == 2 and "already skipped" in txt)
    rc, txt = skip(tmp, "mout-s1-r1")
    check("skipping a job that ran stops", rc == 2 and "already has a jobs.csv row" in txt)
    rc, txt = skip(tmp, "moracle-s9-r1")
    check("skipping an unplanned job id is malformed", rc == 3 and "not a planned S1 job" in txt)
    rc, txt = skip(tmp, "moracle-s1-r51")
    check("skipping a job of another stage is malformed", rc == 3)
    o = A.final(tmp, A.load(tmp), "S1", SEEDS, stop_reason="x")
    check("final summary counts SKIPPED per family and stage", o["counts"]["oracle"]["SKIPPED"] == 5
          and o["counts_by_stage"]["S1"]["oracle"] == 5 and o["skipped_jobs"] == 5 and o["counts"]["oracle"]["planned"] == 200)
finally:
    shutil.rmtree(tmp, ignore_errors=True)

# Unrecorded skips (no skipped.csv row): inferred from driver order.
d = empty()
for r in range(1, 6):
    unit(d, 1, r, 1, floor=[1000.0, 1000.0, 1000.0])
    unit(d, 1, r, 2)
u = A.gap_skips(d, A.all_units(d, "S1"), "S1")
check("unrecorded oracle gaps before the last recorded job are SKIPPED (r1..r4), the tail is NOT_RUN",
      [u[(1, 1, 2, r, 3)]["status"] for r in range(1, 6)] == ["SKIPPED"] * 4 + ["NOT_RUN"])
check("4 unrecorded oracle gaps pass the check", stops(A.check, d, "S1", SEEDS) == "")
unit(d, 1, 6, 1, floor=[1000.0, 1000.0, 1000.0])
check("5 unrecorded oracle gaps stop the check (the v1 defect without any skip record)",
      "oracle family: 5 non-COMPLETE units in stage S1" in stops(A.check, d, "S1", SEEDS))
d = empty()
unit(d, 1, 1, 1, floor=[1000.0, 1000.0, 1000.0])
unit(d, 1, 1, 3)
u = A.gap_skips(d, A.all_units(d, "S1"), "S1")
check("an unrecorded warp between a run outer and a run oracle is not NOT_RUN",
      u[(1, 1, 2, 1, 2)]["status"] not in ("NOT_RUN", "COMPLETE"))

# Stage completion: every planned job of the finished stage must be recorded.
d = stage_data("S1")
drop = [j for j in d["jobs"] if j["job_id"] in ("moracle-s4-r50",)]
d["jobs"] = [j for j in d["jobs"] if j not in drop]
check("open stage: the unrecorded last job stays NOT_RUN", A.gap_skips(d, A.all_units(d, "S1"), "S1")[(1, 4, 2, 50, 3)]["status"] == "NOT_RUN")
uc = A.gap_skips(d, A.all_units(d, "S1"), "S1", stage_complete=True)
check("--stage-complete: the unrecorded last job is SKIPPED; 1 of 200 passes",
      uc[(1, 4, 2, 50, 3)]["status"] == "SKIPPED" and stops(A.check, d, "S1", SEEDS, stage_complete=True) == "")
d = stage_data("S1")
gone = {"moracle-s4-r%d" % r for r in range(46, 51)}
d["jobs"] = [j for j in d["jobs"] if j["job_id"] not in gone]
check("--stage-complete: 5 unrecorded oracle jobs (4 inferred + the tail) stop",
      "oracle family: 5 non-COMPLETE units in stage S1" in stops(A.check, d, "S1", SEEDS, stage_complete=True))
s1 = stage_data("S1")
u2 = A.gap_skips(s1, A.all_units(s1, "S2"), "S2", stage_complete=True)
check("S2 --stage-complete counts exactly the 600 unrecorded S2 units; S1 units untouched",
      sum(1 for t, x in u2.items() if x["status"] == "SKIPPED") == 600
      and all(x["status"] == "COMPLETE" for t, x in u2.items() if A.stage_of(t[3]) == "S1")
      and A.stage_job_ids("S2")[0] == "mout-s1-r51" and len(A.stage_job_ids("S2")) == 600)

# S0: every gate job is required, so any skip is a stop.
tmp = tempfile.mkdtemp(prefix="b3fx_a1s0_")
try:
    rc, txt = skip(tmp, "geq-moracle-s1-r1", "S0")
    check("S0: a skipped G-EQ job stops", rc == 2 and "S0 job geq-moracle-s1-r1 was not run" in txt)
    check("S0 planned ids: inve + 15 G-EQ jobs", len(A.stage_job_ids("S0")) == 16 and "inve-s1" in A.stage_job_ids("S0"))
finally:
    shutil.rmtree(tmp, ignore_errors=True)

# ---------------------------------------------------------------- scope constants
p = bb.plan_cost(bb.b2_costs(), 200)
check("fit ceiling equals the frozen DECISION formula (14,625)", A.FIT_CEIL == p["fit_ceiling"] == 14625)
check("wall ceiling 795 min, session cap 240 min", A.WALL_CEIL_MIN == p["wall_ceiling_min"] == 795 and A.SESSION_CAP_MIN == 240)
check("NC range as approved, alpha 0.05 primary, B 4000, seed 20261103",
      A.NC_RANGE == (0.0250, 0.0813) and A.ALPHAS == (0.05, 0.10) and A.BOOT_B == 4000 and A.BOOT_SEED == 20261103)
check("stage fits: S0 105, S1 3,720, S2-S4 3,600 each",
      A.GEQ_FITS == 5 * 21 and 4 * 50 * 18 + 4 * 10 * 3 == 3720 and 105 + 3720 + 3 * 3600 == A.FIT_CEIL)

n = len(results)
nf = results.count(False)
print("ALL %d CHECKS PASSED" % n if nf == 0 else "%d CHECKS FAILED" % nf)
sys.exit(0 if nf == 0 else 1)
