"""B3 analyzer, protocol v2 (B3-W/O): replicate statuses, the S0 gates (G-EQ, INV-E-lite),
CRN invariance, floor checks, failure budgets, the frozen stop rules and
(after S4 only) the single final analysis: warp-size estimate S_W, oracle
warp-size estimate S_O, nuisance effect Delta, paired-unit bootstrap
intervals, the prespecified verdict and the exploratory secondaries.

This file is the single source of B3's classification and stop logic.
run_b3.ps1 calls it after every job (``--mode check``), after S0 (``--mode
gate``) and once per session (``--mode final``). See PROTOCOL.md.

The per-start validity rule, the best-valid arm endpoint, the LR
clipping/violation rule and the job-status rule are NOT re-implemented:
they are imported unchanged from the frozen B2 analyzer
(../tvp_boundary_inference_b2/analyze_b2.py, hash-checked by the
preflight), so B3 applies exactly B2's rules. Python standard library only.

Exit codes for check/gate/skip: 0 continue, 2 stop (``B3_STOP <reason>``),
3 malformed input.

Amendment A1 (v2, 2026-10-27; PROTOCOL.md). A planned study job that is not
run is never silently NOT_RUN: (a) ``--mode skip --job <id> --reason <why>``
(called by run_b3.ps1 when a job's inputs are missing) appends the job to
results/skipped.csv and then runs the check, so the unit is SKIPPED and
counts against its family's failure budget like any other non-COMPLETE
unit; (b) a planned unit with no job row and no skip record while a later
planned job (driver order: slot, r, mout/mwarp/moracle) has a row is
SKIPPED (an unrecorded skip, the v1 S1 defect); (c) ``--stage-complete``
(called once a stage's job loop ends) counts every still-unrecorded unit of
that stage as SKIPPED. A job may not be both run and skipped, or skipped
twice. In S0 any skip is a stop. Thresholds are unchanged.

Row tags are (cell, slot, hyp, r, kind) with cell 1 (E) and hyp 2 (gamma
null) only; kind 1 outer (mout), 2 warp at theta_hat (mwarp), 3 oracle at
the true nuisance (moracle). Arms: 1 gamma-null at 1e-12 x qsc, 2
unrestricted, 3 gamma-null reoptimized at 1e-10 x qsc (outer r <= 10).
G-EQ rows (S0) live in results/geq/ and carry B2's seeds and tags.
"""

import argparse
import csv
import json
import math
import os
import random
import sys

sys.dont_write_bytecode = True
HERE = os.path.dirname(os.path.abspath(__file__))
B2DIR = os.path.normpath(os.path.join(HERE, "..", "tvp_boundary_inference_b2"))
sys.path.insert(0, HERE)
sys.path.insert(1, B2DIR)
import analyze_b2 as A2  # noqa: E402  (frozen B2 rules, imported unchanged)
import b3_diag as dg     # noqa: E402  (fisher_two_sided, ks_pvalue)

A2.use_plan("B")

# ---------------------------------------------------------------- frozen constants (PROTOCOL.md)
SLOTS = (1, 2, 3, 4)
R = 200
STAGES = ("S0", "S1", "S2", "S3", "S4")
STAGE_R = {"S1": (1, 50), "S2": (51, 100), "S3": (101, 150), "S4": (151, 200)}
FLOOR_R = 10
GEQ_R = 5
NINV = 10
INV_E_TOL = 1e-7
INV_E_QIDS = (1, 2, 3)
INV_E_CIDS = tuple(range(2, 10))       # cid 2 (aStar - a1) and 3..9 (unit shifts); no cid 1 (no I2 draw)
FIT_CEIL = 14625
GEQ_FITS = 105
WALL_CEIL_MIN = 795.0
SESSION_CAP_MIN = 240.0
MAX_BAD_TOTAL = 16                     # per family: the 17th non-COMPLETE unit stops (> 2% of 800)
MAX_BAD_STAGE = 4                      # per family and stage: > 4 of 200 stops
MAX_FLOOR_MATERIAL = 2
ALPHAS = (0.05, 0.10)
ALPHA = 0.05
NC_RANGE = (0.0250, 0.0813)            # O4 as approved (DECISION.md 6.2/6.3)
V_UPPER = 0.10
BOOT_B = 4000
BOOT_SEED = 20261103
HOLDOUT_ALPHAS = tuple(round(0.05 + 0.01 * i, 2) for i in range(6))
LAW_Q = (0.50, 0.90, 0.95, 0.99)
BOUNDARY_REL = 1e-9                    # theta_hat element < 1e-9 x qsc counts as on the boundary
NUIS_COLS = ("q1", "q2", "q6", "q7")   # alpha (q1, q2) | gamma (q3..q5) | beta (q6, q7)
FAMILIES = {1: "outer", 2: "warp", 3: "oracle"}
JOB_BASE = {1: "mout", 2: "mwarp", 3: "moracle"}
STATUSES = A2.STATUSES + ("SKIPPED",)   # A1: a planned job not run (recorded or inferred)
B2_RESULTS = os.path.join(B2DIR, "results")

num, finite, ival, truthy = A2.num, A2.finite, A2.ival, A2.truthy


class Stop(Exception):
    pass


class Malformed(Exception):
    pass


# ---------------------------------------------------------------- io
TABLES = ("fits", "fitstarts", "fitq", "sims", "init", "nullq", "invsim", "inve", "replay", "design", "jobs", "skipped")
SKIP_COLS = ["job_id", "stage", "reason"]


def load(d):
    return {n: A2.read_csv(d, n + ".csv") for n in TABLES}


def tag(r):
    return tuple(ival(r[c]) for c in ("cell", "slot", "hyp", "r", "kind"))


def load_seeds(path):
    out = {}
    with open(path, newline="", encoding="utf-8-sig") as fh:
        for row in csv.DictReader(fh):
            out[(1, int(row["slot"]), int(row["hyp"]), int(row["r"]))] = {
                k: int(row[k]) for k in ("outer_state", "outer_obs", "boot_state", "boot_obs")}
    return out


def load_b2_seeds():
    out = {}
    with open(os.path.join(B2DIR, "seeds.csv"), newline="", encoding="utf-8-sig") as fh:
        for row in csv.DictReader(fh):
            if row["cell"] == "E":
                out[(1, int(row["slot"]), int(row["hyp"]), int(row["r"]))] = {
                    k: int(row[k]) for k in ("outer_state", "outer_obs", "boot_state", "boot_obs")}
    return out


def expected_seeds(seeds, t):
    """(sseed, oseed) the frozen rule assigns: outer streams for kind 1, the
    boot streams for both kind 2 (warp) and kind 3 (oracle) -- the CRN."""
    s = seeds.get(t[:4])
    if s is None:
        return None
    if t[4] == 1:
        return s["outer_state"], s["outer_obs"]
    return s["boot_state"], s["boot_obs"]


def job_id(t):
    return "%s-s%d-r%d" % (JOB_BASE[t[4]], t[1], t[3])


def jobs_by_id(data):
    out = {}
    for j in data["jobs"]:
        if j["job_id"] in out:
            raise Stop("job %s appears twice in jobs.csv (no job may be rerun)" % j["job_id"])
        out[j["job_id"]] = j
    return out


def skips_by_id(data, jobs=None):
    """A1: recorded skips; a job may not be skipped twice or both run and skipped."""
    out = {}
    jobs = jobs_by_id(data) if jobs is None else jobs
    for s in data.get("skipped", []):
        if s["job_id"] in out:
            raise Stop("job %s skipped twice (skipped.csv)" % s["job_id"])
        if s["job_id"] in jobs:
            raise Stop("job %s is both run (jobs.csv) and skipped (skipped.csv)" % s["job_id"])
        out[s["job_id"]] = s
    return out


def index_fits(data):
    idx = {}
    for r in data["fits"]:
        idx.setdefault(tag(r) + (ival(r["arm"]),), []).append(r)
    return idx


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


# ---------------------------------------------------------------- replicate status (B2 rules)
def unit_status(data, fidx, jobs, rep, t, skips=None):
    """Status of one outer, warp or oracle replicate: B2's e_replicate rules
    (job status, 3 start rows per arm, validity-flag agreement, no valid
    start -> CAPPED/INVALID, LR violation, replay mismatch), with kind 3 the
    oracle draw. A warp job whose outer job saved no theta_hat is INVALID;
    the oracle job has no input dependency."""
    x = A2.blank_rep(t)
    cell, slot, hyp, r, kind = t
    j = jobs.get(job_id(t))
    if j is None and skips and job_id(t) in skips:
        x["status"], x["detail"] = "SKIPPED", "planned job not run: %s" % skips[job_id(t)].get("reason", "")
        return x
    if j is None:
        src = (cell, slot, hyp, r, 1)
        if kind == 2 and jobs.get(job_id(src)) is not None:
            if not any(tag(q) == src for q in data["nullq"]):
                x["status"], x["detail"] = "INVALID", "outer replicate saved no nullq input (job not run)"
        return x
    x["wall_s"] = num(j["wall_s"])
    st, det = A2.job_status(j)
    if st:
        x["status"], x["detail"] = st, det
        return x
    tol = A2.CELLS[1]["tol"]
    nul, alt = A2.arm_endpoint(fidx, t, 1), A2.arm_endpoint(fidx, t, 2)
    x["null_gap"], x["alt_gap"] = nul["gap"], alt["gap"]
    for a in (nul, alt):
        x["capped_starts"] += a["n_capped"]
        x["iters"] += a["iters"]
    for nm, a in (("null", nul), ("alt", alt)):
        if a["flag_mismatch"]:
            x["status"], x["detail"] = "INVALID", "%s validity flag mismatch" % nm
            return x
        if a["n_rows"] != len(A2.STARTS):
            x["status"], x["detail"] = "INVALID", "%s arm has %d start rows" % (nm, a["n_rows"])
            return x
        if a["n_valid"] == 0:
            x["status"] = "CAPPED" if a["n_capped"] > 0 else "INVALID"
            x["detail"] = "%s arm has no valid start" % nm
            return x
    x["ll_null"], x["ll_alt"] = nul["best_ll"], alt["best_ll"]
    raw, lr, s = A2.lr_from(alt["best_ll"], nul["best_ll"], tol)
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


def stage_of(r):
    for s, (a, b) in STAGE_R.items():
        if a <= r <= b:
            return s
    return None


def planned_tags(stage):
    """Study units planned through the end of `stage` (none in S0)."""
    if stage == "S0":
        return []
    last = STAGE_R[stage][1]
    return [(1, slot, 2, r, k) for slot in SLOTS for r in range(1, last + 1) for k in (1, 2, 3)]


def plan_order(t):
    """Driver order of a study unit's job: stage, slot, r, then mout/mwarp/moracle."""
    return (STAGES.index(stage_of(t[3])), t[1], t[3], t[4])


def all_units(data, stage):
    fidx, jobs, rep = index_fits(data), jobs_by_id(data), replay_by_tag(data)
    skips = skips_by_id(data, jobs)
    return {t: unit_status(data, fidx, jobs, rep, t, skips) for t in planned_tags(stage)}


def gap_skips(data, units, stage, stage_complete=False):
    """A1 (b), (c), applied by check() and final(): an unrecorded gap before
    the last recorded planned job is a skip, and so is every unrecorded unit
    of a stage whose job loop has ended."""
    jobs = jobs_by_id(data)
    skips = skips_by_id(data, jobs)
    seen = [plan_order(t) for t in units if job_id(t) in jobs or job_id(t) in skips]
    last = max(seen) if seen else None
    for t, x in units.items():
        if x["status"] != "NOT_RUN":
            continue
        if last is not None and plan_order(t) < last:
            x["status"], x["detail"] = "SKIPPED", "planned job has no record although a later planned job ran"
        elif stage_complete and stage_of(t[3]) == stage:
            x["status"], x["detail"] = "SKIPPED", "stage %s ended without a record of this planned job" % stage
    return units


# ---------------------------------------------------------------- floor checks
def floor_checks(data, units):
    """Reoptimized gamma floor arm (arm 3) for every COMPLETE outer unit with
    r <= 10; a missing/invalid arm 3 is not evaluable and counts as material."""
    fidx = index_fits(data)
    tol, tol_lr = A2.CELLS[1]["tol"], A2.CELLS[1]["tol_lr"]
    rows = []
    for t, x in sorted(units.items()):
        if t[4] != 1 or t[3] > FLOOR_R or x["status"] != "COMPLETE":
            continue
        row = {"cell": t[0], "slot": t[1], "hyp": t[2], "r": t[3], "kind": "reopt", "lr12": x["lr"],
               "lr10": float("nan"), "dlr": float("nan"), "material": 0, "detail": ""}
        a3 = A2.arm_endpoint(fidx, t, 3)
        if a3["n_rows"] != len(A2.STARTS) or a3["flag_mismatch"] or a3["n_valid"] == 0:
            row["material"], row["detail"] = 1, "reoptimized floor arm not evaluable (%d rows, %d valid)" % (a3["n_rows"], a3["n_valid"])
            rows.append(row)
            continue
        raw10, lr10, s10 = A2.lr_from(x["ll_alt"], a3["best_ll"], tol)
        if s10 == "violation":
            row["material"], row["detail"] = 1, "1e-10 floor null LL exceeds alternative by more than tol"
            rows.append(row)
            continue
        row["lr10"], row["dlr"] = lr10, abs(lr10 - x["lr"])
        row["material"] = int(row["dlr"] > tol_lr)
        rows.append(row)
    return rows


def floor_stops(frows):
    m = [f for f in frows if f["material"]]
    if len(m) > MAX_FLOOR_MATERIAL:
        raise Stop("floor checks material: %d (> %d)" % (len(m), MAX_FLOOR_MATERIAL))


# ---------------------------------------------------------------- consistency / CRN
def consistency(data, seeds, geq=None, b2seeds=None):
    """Every job of a slot rebuilt the same design (study and G-EQ rows
    together); every dataset used its frozen seeds (B3 rule for the study
    and INV-E-lite, B2 rule for G-EQ)."""
    ref = {}
    for src in (data, geq or {"design": []}):
        for r in src["design"]:
            k = (ival(r["cell"]), ival(r["slot"]))
            if k[0] != 1 or (ival(r["tobs"]), ival(r["k"])) != (A2.CELL_E["tobs"], A2.CELL_E["k"]):
                raise Stop("design row for cell %s slot %s has tobs/k %s/%s" % (r["cell"], r["slot"], r["tobs"], r["k"]))
            v = tuple(r[c] for c in ("dataseed", "tobs", "k", "sumy", "sumlx", "sumh", "qsc"))
            if ref.setdefault(k, v) != v:
                raise Stop("design rows for cell %d slot %d differ between jobs" % k)
    for src, sd, nm in ((data, seeds, "B3"), (geq, b2seeds, "B2 (G-EQ)")):
        if src is None:
            continue
        for s in src["sims"]:
            t = tag(s)
            e = expected_seeds(sd, t)
            if t[0] != 1 or t[2] != 2 or t[4] not in (1, 2, 3) or e is None or (ival(s["sseed"]), ival(s["oseed"])) != e:
                raise Stop("dataset %s used seeds (%s, %s), frozen %s rule gives %s" % (t, s["sseed"], s["oseed"], nm, e))
    for d in data["invsim"]:
        t = (ival(d["cell"]), ival(d["slot"]), ival(d["hyp"]), ival(d["r"]), 1)
        e = expected_seeds(seeds, t)
        if e is None or (ival(d["sseed"]), ival(d["oseed"])) != e:
            raise Stop("INV-E-lite dataset %s used seeds (%s, %s), frozen rule gives %s" % (t, d["sseed"], d["oseed"], e))


def crn_check(data):
    """Every oracle sims row carries exactly the boot seeds of its unit's
    warp sims row (when the warp draw exists)."""
    sims = sims_by_tag(data)
    n = 0
    for t, s in sims.items():
        if t[4] != 3:
            continue
        w = sims.get(t[:4] + (2,))
        if w is None:
            continue
        if (ival(s["sseed"]), ival(s["oseed"])) != (ival(w["sseed"]), ival(w["oseed"])):
            raise Stop("CRN violated: oracle %s seeds (%s, %s) differ from its warp draw (%s, %s)"
                       % (t, s["sseed"], s["oseed"], w["sseed"], w["oseed"]))
        n += 1
    return n


def fit_count(data, geq=None):
    return len(data["fitstarts"]) + (len(geq["fitstarts"]) if geq else 0)


def check_ceiling(data, geq=None):
    n = fit_count(data, geq)
    if n > FIT_CEIL:
        raise Stop("optimized-fit ceiling: %d > %d" % (n, FIT_CEIL))
    return n


def check_replay(data, require_all):
    sims, rep = sims_by_tag(data), replay_by_tag(data)
    for t, v in rep.items():
        if len(v) > 1:
            raise Stop("dataset %s replayed %d times" % (t, len(v)))
        if v[0] != 0:
            raise Stop("dataset %s replay mismatch %.3e" % (t, v[0]))
        if t not in sims:
            raise Stop("replay row %s has no simulated dataset" % (t,))
    if require_all:
        miss = [t for t in sims if t not in rep]
        if miss:
            raise Stop("dataset %s simulated but not replayed" % (sorted(miss)[0],))


# ---------------------------------------------------------------- failure budget
def failure_budget(units):
    """Per family (outer, warp, oracle): stop at the 17th non-COMPLETE unit
    overall, or at more than 4 of 200 in one stage. LR violations count."""
    for kind, nm in FAMILIES.items():
        bad = [t for t, x in units.items() if t[4] == kind and x["status"] not in ("COMPLETE", "NOT_RUN")]
        if len(bad) > MAX_BAD_TOTAL:
            raise Stop("%s family: %d non-COMPLETE units (> %d)" % (nm, len(bad), MAX_BAD_TOTAL))
        for stg in STAGE_R:
            n = sum(1 for t in bad if stage_of(t[3]) == stg)
            if n > MAX_BAD_STAGE:
                raise Stop("%s family: %d non-COMPLETE units in stage %s (> %d of 200)" % (nm, n, stg, MAX_BAD_STAGE))


# ---------------------------------------------------------------- S0 gates
GEQ_SKIP = {"fits": ("sec",), "fitq": (), "sims": ()}


def _rows_for(rows, t):
    return [r for r in rows if tag(r) == t]


def _order(rows):
    return sorted(rows, key=lambda r: (num(r.get("arm", 0)), num(r.get("start", 0))))


def _same(a_rows, b_rows, skip):
    """Field-by-field string equality (GAUSS prints 17 significant digits,
    so equal text is equal doubles) of two row lists, skipping columns."""
    a_rows, b_rows = _order(a_rows), _order(b_rows)
    if len(a_rows) != len(b_rows) or not a_rows:
        return False, "row count %d vs %d" % (len(a_rows), len(b_rows))
    for x, y in zip(a_rows, b_rows):
        for c in x:
            if c in skip:
                continue
            if c not in y or x[c] != y[c]:
                return False, "column %s: %s vs %s" % (c, x.get(c), y.get(c))
    return True, ""


def geq_gate(geq, b2):
    """G-EQ: rerun B2 slot-1 r = 1..5 mout and mwarp with the B2 seeds; every
    committed fits/fitq/sims value equal except seconds. moracle in
    theta_hat mode equals the mwarp rows (all columns but kind/seconds)."""
    rows = []
    for r in range(1, GEQ_R + 1):
        for kind in (1, 2):
            t = (1, 1, 2, r, kind)
            for tbl, skip in GEQ_SKIP.items():
                ok, why = _same(_rows_for(geq[tbl], t), _rows_for(b2[tbl], t), skip)
                rows.append({"check": "b3_vs_b2", "r": r, "kind": kind, "table": tbl,
                             "rows": len(_rows_for(geq[tbl], t)), "equal": int(ok), "detail": why})
        for tbl, skip in GEQ_SKIP.items():
            ok, why = _same(_rows_for(geq[tbl], (1, 1, 2, r, 3)), _rows_for(geq[tbl], (1, 1, 2, r, 2)), skip + ("kind",))
            rows.append({"check": "oracle_thetahat_vs_warp", "r": r, "kind": 3, "table": tbl,
                         "rows": len(_rows_for(geq[tbl], (1, 1, 2, r, 3))), "equal": int(ok), "detail": why})
    return rows


def inv_e_lite(data):
    """INV-E-lite: 10 fresh slot-1 outer datasets x 3 fixed Q x 8 shifts,
    every |dLL| <= 1e-7 (finite), complete row set, each dataset equal
    (sums) to the study outer job's dataset when that exists."""
    rows = [r for r in data["inve"] if ival(r["slot"]) == 1]
    want = {(2, r, q, c) for r in range(1, NINV + 1) for q in INV_E_QIDS for c in INV_E_CIDS}
    out = {"n_rows": len(rows), "expected_rows": len(want), "max_abs_dll": 0.0, "n_fail": 0,
           "n_datasets": len(data["invsim"]), "sim_compared": 0, "sim_match": 0, "pass": False, "detail": ""}
    seen = set()
    for r in rows:
        key = (ival(r["hyp"]), ival(r["r"]), ival(r["qid"]), ival(r["cid"]))
        if key in seen:
            out["detail"] = "duplicate INV-E-lite row %s" % (key,)
            return out
        seen.add(key)
        dll = num(r["dll"])
        if not (finite(dll) and finite(num(r["ll0"])) and finite(num(r["ll1"]))):
            out["n_fail"] += 1
            out["max_abs_dll"] = float("inf")
            continue
        out["max_abs_dll"] = max(out["max_abs_dll"], abs(dll))
        out["n_fail"] += int(abs(dll) > INV_E_TOL)
    sims = sims_by_tag(data)
    for s in data["invsim"]:
        t = (ival(s["cell"]), ival(s["slot"]), ival(s["hyp"]), ival(s["r"]), 1)
        if t in sims:
            out["sim_compared"] += 1
            out["sim_match"] += int(all(sims[t][c] == s[c] for c in ("sumy", "sumabsy", "sumstates")))
    if seen != want:
        out["detail"] = "INV-E-lite rows incomplete (%d of %d)" % (len(seen & want), len(want))
    elif out["n_fail"]:
        out["detail"] = "%d INV-E-lite evaluations with |dLL| > %.0e or non-finite" % (out["n_fail"], INV_E_TOL)
    elif out["n_datasets"] != NINV:
        out["detail"] = "INV-E-lite datasets %d of %d" % (out["n_datasets"], NINV)
    elif out["sim_match"] != out["sim_compared"]:
        out["detail"] = "INV-E-lite dataset differs from the outer job's dataset"
    else:
        out["pass"] = True
    return out


S0_JOBS = ["inve-s1"] + ["geq-%s-s1-r%d" % (b, r) for r in range(1, GEQ_R + 1) for b in ("mout", "mwarp", "moracle")]


def geq_units(geq, jobs):
    """Statuses of the G-EQ units (reported; the gate is bitwise equality)."""
    fidx, rep = index_fits(geq), {}
    out = {}
    gj = {k[4:]: v for k, v in jobs.items() if k.startswith("geq-")}
    for r in range(1, GEQ_R + 1):
        for kind in (1, 2, 3):
            t = (1, 1, 2, r, kind)
            out[t] = unit_status(geq, fidx, gj, rep, t)
    return out


def gate_s0(data, geq, b2, seeds, b2seeds):
    n = check_ceiling(data, geq)
    consistency(data, seeds, geq, b2seeds)
    jobs = jobs_by_id(data)
    if sorted(jobs) != sorted(S0_JOBS):
        raise Stop("S0 job set differs from the frozen 16 S0 jobs: %s" % sorted(set(jobs) ^ set(S0_JOBS)))
    for jid in S0_JOBS:
        st, det = A2.job_status(jobs[jid])
        if st:
            raise Stop("S0 job %s: %s" % (jid, det))
    if data["fits"] or data["sims"]:
        raise Stop("S0 ran study units (%d fit rows, %d datasets in results/)" % (len(data["fits"]), len(data["sims"])))
    if fit_count(geq) != GEQ_FITS or len(geq["fits"]) != GEQ_FITS:
        raise Stop("G-EQ fits: %d started, %d completed, frozen %d" % (fit_count(geq), len(geq["fits"]), GEQ_FITS))
    ie = inv_e_lite(data)
    if not ie["pass"]:
        raise Stop("INV-E-lite failed: %s" % ie["detail"])
    g = geq_gate(geq, b2)
    bad = [x for x in g if not x["equal"]]
    if bad:
        b = bad[0]
        raise Stop("G-EQ failed: %s r %d kind %d %s: %s" % (b["check"], b["r"], b["kind"], b["table"], b["detail"]))
    ncrn = crn_check(geq)
    return {"fits": n, "inv_e": ie, "geq": g, "geq_crn_pairs": ncrn, "geq_units": geq_units(geq, jobs)}


# ---------------------------------------------------------------- check (S1..S4)
def check(data, stage, seeds, replay_done=False, geq=None, b2seeds=None, stage_complete=False):
    n = check_ceiling(data, geq)
    consistency(data, seeds, geq, b2seeds)
    crn_check(data)
    units = gap_skips(data, all_units(data, stage), stage, stage_complete)
    check_replay(data, replay_done)
    failure_budget(units)
    floor_stops(floor_checks(data, units))
    return {"fits": n, "units": units}


# ---------------------------------------------------------------- final analysis (S4 only)
def pvalue(lr, pool):
    return (1 + sum(1 for w in pool if w >= lr)) / (len(pool) + 1)


def design_counts(units_d, alpha):
    """units_d: list of (lr_outer, lr_warp, lr_oracle) with None for a
    non-COMPLETE member. Returns (n outer, #p^W <= alpha, #p^O <= alpha)."""
    pw = sorted(u[1] for u in units_d if u[1] is not None)
    po = sorted(u[2] for u in units_d if u[2] is not None)
    outer = [u[0] for u in units_d if u[0] is not None]

    def rej(pool):
        m = len(pool)
        x = 0
        for v in outer:
            lo, hi = 0, m           # first index with pool[i] >= v
            while lo < hi:
                mid = (lo + hi) // 2
                if pool[mid] < v:
                    lo = mid + 1
                else:
                    hi = mid
            if (1 + (m - lo)) / (m + 1) <= alpha:
                x += 1
        return x

    return len(outer), rej(pw), rej(po)


def estimands(by_design, alpha):
    n = xw = xo = 0
    per = {}
    for d, us in by_design.items():
        a, b, c = design_counts(us, alpha)
        per[d] = (a, b, c)
        n, xw, xo = n + a, xw + b, xo + c
    sw = xw / n if n else float("nan")
    so = xo / n if n else float("nan")
    return {"n": n, "rej_w": xw, "rej_o": xo, "S_W": sw, "S_O": so, "Delta": sw - so, "per_design": per}


def unit_triples(units):
    out = {}
    for slot in SLOTS:
        rs = sorted({t[3] for t in units if t[1] == slot})
        out[slot] = []
        for r in rs:
            trip = []
            for k in (1, 2, 3):
                x = units.get((1, slot, 2, r, k))
                trip.append(x["lr"] if x is not None and x["status"] == "COMPLETE" else None)
            out[slot].append(tuple(trip))
    return out


def pct(vals, lo_q=0.025, hi_q=0.975):
    v = sorted(x for x in vals if finite(x))
    if not v:
        return float("nan"), float("nan")
    b = len(v)
    return v[int(math.floor(lo_q * b))], v[int(math.ceil(hi_q * b)) - 1]


def bootstrap(by_design, rng, nboot=BOOT_B):
    """Paired-unit percentile bootstrap: resample units within design with
    replacement, keeping (LR, LR*, LR_o, statuses) together; recompute pools,
    p-values, S_W, S_O, Delta (pooled and per design) at each alpha."""
    reps = {a: {"S_W": [], "S_O": [], "Delta": [], "per": {d: {"S_W": [], "S_O": [], "Delta": []} for d in by_design}}
            for a in ALPHAS}
    designs = sorted(by_design)
    for _ in range(nboot):
        bd = {}
        for d in designs:
            us = by_design[d]
            bd[d] = [us[rng.randrange(len(us))] for _ in range(len(us))]
        for a in ALPHAS:
            e = estimands(bd, a)
            for k in ("S_W", "S_O", "Delta"):
                reps[a][k].append(e[k])
            for d in designs:
                n, xw, xo = e["per_design"][d]
                sw, so = (xw / n, xo / n) if n else (float("nan"), float("nan"))
                reps[a]["per"][d]["S_W"].append(sw)
                reps[a]["per"][d]["S_O"].append(so)
                reps[a]["per"][d]["Delta"].append(sw - so)
    return reps


def verdict(so_point, sw_ci, d_ci):
    """DECISION.md 6.3 / PROTOCOL.md decision rule (alpha 0.05)."""
    if not (finite(so_point) and NC_RANGE[0] <= so_point <= NC_RANGE[1]):
        return "NC_FAIL"
    lo_w, hi_w = sw_ci
    if lo_w > ALPHA or hi_w > V_UPPER:
        return "ANTI"
    if hi_w < ALPHA and d_ci[1] < 0:
        return "CONSERVATIVE"
    if lo_w <= ALPHA <= hi_w:
        return "NOMINAL"
    return "INCONCLUSIVE"


def law_rows(units):
    rows = []
    for g in [(s,) for s in SLOTS] + [SLOTS]:
        name = g[0] if len(g) == 1 else "pool"
        sets = {nm: [x["lr"] for t, x in units.items() if t[1] in g and t[4] == k and x["status"] == "COMPLETE"]
                for k, nm in FAMILIES.items()}
        for nm, lrs in sets.items():
            for q in LAW_Q:
                est, lo, hi = A2.quantile_ci(lrs, q)
                rows.append({"design": name, "set": nm, "n": len(lrs), "q": q, "nullLawQuantile": est, "ci_lo": lo, "ci_hi": hi,
                             "ks": "", "ks_p": ""})
        for a, b in (("outer", "warp"), ("outer", "oracle"), ("warp", "oracle")):
            ks = A2.ks_distance(sets[a], sets[b])
            rows.append({"design": name, "set": "%s-vs-%s" % (a, b), "n": "%d/%d" % (len(sets[a]), len(sets[b])), "q": "",
                         "nullLawQuantile": "", "ci_lo": "", "ci_hi": "", "ks": ks,
                         "ks_p": dg.ks_pvalue(ks, len(sets[a]), len(sets[b])) if finite(ks) else float("nan")})
    return rows


def boundary_rows(data, units):
    """Section 3.2 stratification on fresh data: COMPLETE warp draws whose
    theta_hat had an alpha/beta element < 1e-9 x qsc versus the others,
    exceedance of the design's outer q95 (exploratory)."""
    qsc = {ival(r["slot"]): num(r["qsc"]) for r in data["design"]}
    nq = {tag(r): r for r in data["nullq"]}
    cnt = {True: [0, 0], False: [0, 0]}
    rows = []
    for slot in SLOTS:
        outer = [x["lr"] for t, x in units.items() if t[1] == slot and t[4] == 1 and x["status"] == "COMPLETE"]
        q95 = A2.quantile_ci(outer, 0.95)[0]
        for t, x in units.items():
            if t[1] != slot or t[4] != 2 or x["status"] != "COMPLETE" or not finite(q95):
                continue
            q = nq.get(t[:4] + (1,))
            if q is None:
                continue
            bnd = any(num(q[c]) < BOUNDARY_REL * qsc[slot] for c in NUIS_COLS)
            cnt[bnd][0] += 1
            cnt[bnd][1] += int(x["lr"] > q95)
    for b in (True, False):
        n, e = cnt[b]
        rows.append({"stratum": "boundary" if b else "interior", "n": n, "exceed_outer_q95": e,
                     "rate": e / n if n else float("nan")})
    a, b = cnt[True][1], cnt[True][0] - cnt[True][1]
    c, d = cnt[False][1], cnt[False][0] - cnt[False][1]
    p = dg.fisher_two_sided(a, b, c, d) if cnt[True][0] and cnt[False][0] else float("nan")
    rows.append({"stratum": "fisher_two_sided_p", "n": cnt[True][0] + cnt[False][0], "exceed_outer_q95": a + c, "rate": p})
    return rows


def holdout(units, rng):
    """A2 exploratory holdout: odd r train, even r validate, pools within each
    split; alpha' = largest of 0.05..0.10 with training S_W(alpha') <= 0.05;
    validation S_W(alpha') with a paired-unit bootstrap interval."""
    trip = unit_triples(units)
    split = {nm: {d: [u for i, u in enumerate(us) if (i % 2 == 0) == (nm == "train")] for d, us in trip.items()}
             for nm in ("train", "valid")}
    tr = [(a, estimands(split["train"], a)["S_W"]) for a in HOLDOUT_ALPHAS]
    ok = [a for a, s in tr if finite(s) and s <= ALPHA]
    out = {"train": {str(a): s for a, s in tr}, "alpha_prime": max(ok) if ok else None}
    if out["alpha_prime"] is None:
        return out
    ap = out["alpha_prime"]
    out["valid_S_W"] = estimands(split["valid"], ap)["S_W"]
    vals = []
    for _ in range(BOOT_B):
        bd = {d: [us[rng.randrange(len(us))] for _ in range(len(us))] for d, us in split["valid"].items()}
        vals.append(estimands(bd, ap)["S_W"])
    out["valid_ci"] = pct(vals)
    return out


def full_analysis(d, data, units, verdict_ok):
    trip = unit_triples(units)
    rng = random.Random(BOOT_SEED)
    boot = bootstrap(trip, rng)
    est_rows, per_rows, out = [], [], {}
    for a in ALPHAS:
        e = estimands(trip, a)
        ci = {k: pct(boot[a][k]) for k in ("S_W", "S_O", "Delta")}
        for k, lab in (("S_W", "warpSizeEstimate"), ("S_O", "oracleWarpSizeEstimate"), ("Delta", "nuisanceEffect")):
            est_rows.append({"alpha": a, "label": lab, "estimate": e[k], "ci_lo": ci[k][0], "ci_hi": ci[k][1],
                             "n_outer": e["n"], "rejections": e["rej_w"] if k == "S_W" else (e["rej_o"] if k == "S_O" else "")})
        for slot in SLOTS:
            n, xw, xo = e["per_design"][slot]
            nw = sum(1 for u in trip[slot] if u[1] is not None)
            no = sum(1 for u in trip[slot] if u[2] is not None)
            for k, v in (("S_W", xw / n if n else float("nan")), ("S_O", xo / n if n else float("nan"))):
                lo, hi = pct(boot[a]["per"][slot][k])
                per_rows.append({"alpha": a, "design": slot, "estimand": k, "estimate": v, "ci_lo": lo, "ci_hi": hi,
                                 "n_outer": n, "n_warp": nw, "n_oracle": no})
            lo, hi = pct(boot[a]["per"][slot]["Delta"])
            per_rows.append({"alpha": a, "design": slot, "estimand": "Delta",
                             "estimate": (xw - xo) / n if n else float("nan"), "ci_lo": lo, "ci_hi": hi,
                             "n_outer": n, "n_warp": nw, "n_oracle": no})
        out[str(a)] = {"S_W": e["S_W"], "S_O": e["S_O"], "Delta": e["Delta"], "ci": ci, "n_outer": e["n"]}
    A2.write_rows(d, "estimands.csv", est_rows, ["alpha", "label", "estimate", "ci_lo", "ci_hi", "n_outer", "rejections"])
    A2.write_rows(d, "per_design.csv", per_rows, ["alpha", "design", "estimand", "estimate", "ci_lo", "ci_hi",
                                                  "n_outer", "n_warp", "n_oracle"])
    A2.write_rows(d, "law.csv", law_rows(units), ["design", "set", "n", "q", "nullLawQuantile", "ci_lo", "ci_hi", "ks", "ks_p"])
    A2.write_rows(d, "boundary.csv", boundary_rows(data, units), ["stratum", "n", "exceed_outer_q95", "rate"])
    ho = holdout(units, rng)
    p = out["0.05"]
    v = verdict(p["S_O"], p["ci"]["S_W"], p["ci"]["Delta"]) if verdict_ok else None
    res = {"estimands": out, "verdict": v, "verdict_rule": "DECISION.md 6.3 / PROTOCOL.md (alpha 0.05)",
           "nc_range": NC_RANGE, "bootstrap": {"B": BOOT_B, "seed": BOOT_SEED, "interval": "percentile 95%"},
           "holdout_A2_exploratory": ho}
    with open(os.path.join(d, "verdict.json"), "w", encoding="utf-8") as fh:
        json.dump(res, fh, indent=2, allow_nan=True)
    return res


# ---------------------------------------------------------------- final (every session)
REP_COLS_OP = ["cell", "slot", "hyp", "r", "kind", "status", "detail", "clipped", "null_gap", "alt_gap",
               "capped_starts", "iters", "wall_s"]
REP_COLS_LR = REP_COLS_OP[:7] + ["raw_lr", "lr"] + REP_COLS_OP[7:]


def counts(xs):
    return {s: sum(1 for x in xs if x["status"] == s) for s in STATUSES}


def final(d, data, stage, seeds, stop_reason="", geq=None, b2=None, b2seeds=None):
    """Per-session outputs. Before S4 only operational quantities are written
    (statuses, fit counts, walls, memory, replay, floor |dLR|); no LR level,
    p value, S_W, S_O or Delta. The full analysis runs only for stage S4,
    and a verdict only if S4 finished with every dataset replayed and no stop."""
    out = {"stage": stage, "stop_reason": stop_reason, "fit_ceiling": FIT_CEIL,
           "fits_attempted": fit_count(data, geq), "fits_completed": len(data["fits"]) + (len(geq["fits"]) if geq else 0)}
    walls, peak = {}, 0.0
    for j in data["jobs"]:
        walls.setdefault(j["jtype"], []).append(num(j["wall_s"]))
        peak = max(peak, num(j["peak_ws_mb"]) if finite(num(j["peak_ws_mb"])) else 0.0)
    out["job_walls_s"] = {k: {"n": len(v), "sum": sum(v), "mean": sum(v) / len(v), "max": max(v)} for k, v in walls.items()}
    out["jobs"] = len(data["jobs"])
    out["skipped_jobs"] = len(data.get("skipped", []))
    out["peak_ws_mb_max"] = peak
    out["min_free_gb_at_start"] = min([num(j["free_gb"]) for j in data["jobs"]] or [float("nan")])
    if stage == "S0":
        out["inv_e_lite"] = inv_e_lite(data)
        if geq is not None and b2 is not None:
            g = geq_gate(geq, b2)
            A2.write_rows(d, "geq.csv", g, ["check", "r", "kind", "table", "rows", "equal", "detail"])
            out["geq"] = {"comparisons": len(g), "equal": sum(x["equal"] for x in g),
                          "b3_vs_b2_equal": sum(x["equal"] for x in g if x["check"] == "b3_vs_b2"),
                          "b3_vs_b2_n": sum(1 for x in g if x["check"] == "b3_vs_b2"),
                          "oracle_thetahat_equal": sum(x["equal"] for x in g if x["check"] != "b3_vs_b2"),
                          "oracle_thetahat_n": sum(1 for x in g if x["check"] != "b3_vs_b2"),
                          "geq_fits_attempted": fit_count(geq), "geq_fits_completed": len(geq["fits"]),
                          "crn_pairs": crn_check(geq)}
            gu = geq_units(geq, jobs_by_id(data))
            out["geq"]["unit_statuses"] = {FAMILIES[k]: counts([x for t, x in gu.items() if t[4] == k]) for k in FAMILIES}
            A2.write_rows(d, "geq_units.csv", [gu[t] for t in sorted(gu)], REP_COLS_OP)
    else:
        units = gap_skips(data, all_units(data, stage), stage)
        full = stage == "S4"
        cols = REP_COLS_LR if full else REP_COLS_OP
        for k, nm in FAMILIES.items():
            A2.write_rows(d, "%s.csv" % nm, [x for t, x in sorted(units.items()) if t[4] == k], cols)
        out["counts"] = {nm: dict(counts([x for t, x in units.items() if t[4] == k]), planned=sum(1 for t in units if t[4] == k))
                         for k, nm in FAMILIES.items()}
        out["counts_by_stage"] = {stg: {nm: sum(1 for t, x in units.items() if t[4] == k and stage_of(t[3]) == stg
                                                and x["status"] not in ("COMPLETE", "NOT_RUN"))
                                        for k, nm in FAMILIES.items()} for stg in STAGE_R}
        fr = floor_checks(data, units)
        A2.write_rows(d, "floor.csv", fr, ["cell", "slot", "hyp", "r", "kind", "dlr", "material", "detail"] + (["lr12", "lr10"] if full else []))
        out["floor"] = {"checked": len(fr), "material": sum(f["material"] for f in fr),
                        "max_dlr": max([f["dlr"] for f in fr if finite(f["dlr"])] or [float("nan")])}
        out["crn_pairs"] = crn_check(data)
        out["inv_e_lite"] = inv_e_lite(data)
        caps = [x for x in units.values() if x["capped_starts"]]
        out["units_with_capped_starts"] = len(caps)
        gaps = [x[g] for x in units.values() for g in ("null_gap", "alt_gap") if finite(x[g])]
        out["max_valid_start_gap"] = max(gaps) if gaps else float("nan")
        out["clipped"] = sum(1 for x in units.values() if x["clipped"])
        if full:
            sims, rep = sims_by_tag(data), replay_by_tag(data)
            all_replayed = bool(sims) and all(rep.get(t) == [0.0] for t in sims)
            ok = not stop_reason and all_replayed and all(x["status"] != "NOT_RUN" for x in units.values())
            res = full_analysis(d, data, units, ok)
            out["final_analysis"] = {"verdict": res["verdict"], "verdict_withheld": not ok,
                                     "estimands_0.05": res["estimands"]["0.05"]}
    sims, rep = sims_by_tag(data), replay_by_tag(data)
    out["replay"] = {"simulated": len(sims), "replayed": sum(1 for t in sims if t in rep),
                     "exact": sum(1 for t in sims if rep.get(t) == [0.0])}
    with open(os.path.join(d, "summary_%s.json" % stage), "w", encoding="utf-8") as fh:
        json.dump(out, fh, indent=2, default=lambda o: None, allow_nan=True)
    return out


def stage_job_ids(stage):
    """Job ids the driver plans for `stage` (S0: INV-E-lite and the G-EQ jobs)."""
    if stage == "S0":
        return ["inve-s1"] + ["geq-%s-s1-r%d" % (JOB_BASE[k], r) for r in range(1, GEQ_R + 1) for k in (1, 2, 3)]
    a, b = STAGE_R[stage]
    return [job_id((1, slot, 2, r, k)) for slot in SLOTS for r in range(a, b + 1) for k in (1, 2, 3)]


def record_skip(d, stage, jid, reason):
    """A1 (a): append one planned-but-not-run job to results/skipped.csv."""
    if jid not in stage_job_ids(stage):
        raise Malformed("skip: %s is not a planned %s job" % (jid, stage))
    data = load(d)
    if any(j["job_id"] == jid for j in data["jobs"]):
        raise Stop("skip: job %s already has a jobs.csv row" % jid)
    if any(s["job_id"] == jid for s in data["skipped"]):
        raise Stop("skip: job %s already skipped" % jid)
    p = os.path.join(d, "skipped.csv")
    new = not os.path.exists(p)
    with open(p, "a", newline="", encoding="utf-8") as fh:
        w = csv.writer(fh)
        if new:
            w.writerow(SKIP_COLS)
        w.writerow([jid, stage, reason or "inputs missing"])
    print("B3_SKIP_RECORDED %s" % jid)


def main(argv=None):
    ap = argparse.ArgumentParser()
    ap.add_argument("--results", required=True)
    ap.add_argument("--mode", choices=("check", "gate", "final", "skip"), required=True)
    ap.add_argument("--stage", choices=STAGES, required=True)
    ap.add_argument("--seeds", default=os.path.join(HERE, "seeds.csv"))
    ap.add_argument("--b2-results", default=B2_RESULTS)
    ap.add_argument("--replay-done", action="store_true")
    ap.add_argument("--stop-reason", default="")
    ap.add_argument("--job", default="")
    ap.add_argument("--reason", default="")
    ap.add_argument("--stage-complete", action="store_true")
    a = ap.parse_args(argv)
    try:
        if a.mode == "skip":
            record_skip(a.results, a.stage, a.job, a.reason)
        data = load(a.results)
        gdir = os.path.join(a.results, "geq")
        geq = load(gdir) if os.path.isdir(gdir) else None
        seeds, b2seeds = load_seeds(a.seeds), load_b2_seeds()
        if a.mode == "final":
            b2 = load(a.b2_results) if a.stage == "S0" else None
            o = final(a.results, data, a.stage, seeds, a.stop_reason, geq, b2, b2seeds)
            v = o.get("final_analysis", {}).get("verdict")
            print("B3_FINAL stage=%s fits=%d replay=%s%s" % (a.stage, o["fits_attempted"], o["replay"],
                                                            (" verdict=%s" % v) if a.stage == "S4" else ""))
            return 0
        if a.mode == "gate":
            if a.stage != "S0":
                print("B3_MALFORMED gate mode is S0 only")
                return 3
            if geq is None:
                raise Stop("S0 gate: results/geq missing")
            g = gate_s0(data, geq, load(a.b2_results), seeds, b2seeds)
            print("B3_S0_GATES_PASS inv_e_lite_max_abs_dll=%.3e inv_e_lite_rows=%d geq_equal=%d/%d geq_fits=%d crn_pairs=%d"
                  % (g["inv_e"]["max_abs_dll"], g["inv_e"]["n_rows"], sum(x["equal"] for x in g["geq"]), len(g["geq"]),
                     fit_count(geq), g["geq_crn_pairs"]))
            return 0
        if a.stage == "S0":
            if data["skipped"]:
                raise Stop("S0 job %s was not run (every S0 gate job is required)" % data["skipped"][0]["job_id"])
            n = check_ceiling(data, geq)
            consistency(data, seeds, geq, b2seeds)
            if geq is not None:
                crn_check(geq)
            print("B3_CONTINUE fits=%d" % n)
            return 0
        r = check(data, a.stage, seeds, a.replay_done, geq, b2seeds, a.stage_complete)
        nsk = sum(1 for x in r["units"].values() if x["status"] == "SKIPPED")
        print("B3_CONTINUE fits=%d skipped=%d" % (r["fits"], nsk))
        return 0
    except (Stop, A2.Stop) as e:
        print("B3_STOP %s" % e)
        return 2
    except (Malformed, A2.Malformed, KeyError, ValueError) as e:
        print("B3_MALFORMED %s" % e)
        return 3


if __name__ == "__main__":
    sys.exit(main())
