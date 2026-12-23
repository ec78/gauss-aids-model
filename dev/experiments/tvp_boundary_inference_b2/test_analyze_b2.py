"""Analyzer fixtures for analyze_b2.py (synthetic rows only, no GAUSS).

B1's fixture set (success, invalid, capped, partial cap, timeout, clipped
LR, LR violation, floor sensitivity, K observed start gap / no valid start,
replay mismatch and missing replay, fit ceiling, validity-flag mismatch,
incomplete job) plus the B2 paths: REPLAY_MISMATCH and NOT_RUN statuses,
S1 and overall failure budgets, LR violations counted inside the budget,
global and reoptimized gamma floor checks, INV-E and INV-F, seed and
design consistency, no reruns, warp with no outer endpoint, the S1
checkpoint, the S0 non-claim (no LR levels written before S2), the S2-only
size/law arithmetic, and the scope guards (plan ceilings equal the frozen
fit formula; M = 1, no batching path). Run: python -I test_analyze_b2.py
"""

import csv
import json
import os
import shutil
import sys
import tempfile
import unittest

HERE = os.path.dirname(os.path.abspath(__file__))
sys.path.insert(0, HERE)
import analyze_b2 as A  # noqa: E402
import b2_budget as bb  # noqa: E402

COLS = {
    "fits": ["cell", "slot", "hyp", "r", "kind", "arm", "start", "qmult", "rc", "iters", "fct", "llfit", "valid", "nfree",
             "minfreeq", "maxfixdiff", "sec"],
    "fitstarts": ["cell", "slot", "hyp", "r", "kind", "arm", "start", "qmult"],
    "evals": ["cell", "slot", "hyp", "r", "kind", "floorexp", "ll"],
    "sims": ["cell", "slot", "hyp", "r", "kind", "sseed", "oseed", "sumy", "sumabsy", "sumstates"],
    "init": ["cell", "slot", "hyp", "r", "kind", "bestidx", "llsmooth", "rtsdiff"],
    "nullq": ["cell", "slot", "hyp", "r", "kind", "q1"],
    "draws": ["cell", "slot", "hyp", "r", "kind", "iseed", "ok", "evmin", "evmax", "evrank"],
    "invsim": ["cell", "slot", "hyp", "r", "sseed", "oseed", "sumy", "sumabsy", "sumstates"],
    "invdraw": ["cell", "slot", "hyp", "r", "iseed", "ok", "evmin", "evmax", "evrank"],
    "inve": ["cell", "slot", "hyp", "r", "qid", "cid", "ll0", "ll1", "dll"],
    "replay": ["cell", "slot", "hyp", "r", "kind", "maxdiff"],
    "design": ["cell", "slot", "dataseed", "tobs", "k", "sumy", "sumlx", "sumh", "qsc"],
    "jobs": ["job_id", "jtype", "stage", "cell", "slot", "hyp", "r", "started", "wall_s", "outer_timeout_s", "timed_out",
             "budget_killed", "mem_killed", "peak_ws_mb", "free_gb", "gauss_error", "done", "log"],
}
SEEDS = {"B": os.path.join(HERE, "seeds.csv"), "smoke": os.path.join(HERE, "seeds_smoke.csv")}


def job(jid, jtype, stage, t, **kw):
    r = {"job_id": jid, "jtype": jtype, "stage": stage, "cell": t[0], "slot": t[1], "hyp": t[2], "r": t[3],
         "started": "t", "wall_s": 10, "outer_timeout_s": 900, "timed_out": "False", "budget_killed": "False",
         "mem_killed": "False", "peak_ws_mb": 100, "free_gb": 2, "gauss_error": "False", "done": "True", "log": "x"}
    r.update(kw)
    return r


def arm_rows(t, arm, lls, rcs=(0, 0, 0), nfree=None):
    nfree = nfree if nfree is not None else A.expected_nfree(t[0], arm)
    fits, starts = [], []
    for s, (ll, rc) in enumerate(zip(lls, rcs), 1):
        base = dict(zip(("cell", "slot", "hyp", "r", "kind"), t), arm=arm, start=s, qmult=[0.1, 1, 10][s - 1])
        fits.append(dict(base, rc=rc, iters=20, fct=ll, llfit=ll, valid=int(rc == 0), nfree=nfree, minfreeq=1e-8,
                         maxfixdiff=0, sec=2.0))
        starts.append(base)
    return fits, starts


class Data:
    """A complete, successful synthetic run for plan/stage, mutable."""

    def __init__(self, plan, stage, lr_outer=1.0, lr_warp=1.0):
        A.use_plan(plan)
        self.plan = plan
        self.d = {k: [] for k in COLS}
        self.seeds = A.load_seeds(SEEDS[plan])
        p = A.PLANS[plan]
        tags = A.planned_tags(plan, stage) if stage != "K" else []
        for slot in sorted({t[1] for t in tags}):
            self.d["design"].append({"cell": 1, "slot": slot, "dataseed": 1000 + slot, "tobs": 200, "k": 7, "sumy": 1,
                                     "sumlx": 2, "sumh": 3, "qsc": 4})
        for t in tags:
            self.add_rep(t, lr_outer if t[4] == 1 else lr_warp, stage)
        if stage in ("S0",):
            self.add_inve()
        if stage == "K":
            self.add_k()

    def add_arm(self, t, arm, lls, rcs=(0, 0, 0)):
        f, s = arm_rows(t, arm, lls, rcs)
        self.d["fits"] += f
        self.d["fitstarts"] += s

    def set_arm(self, t, arm, lls, rcs=(0, 0, 0), nfree=None):
        key = lambda r: (int(r["cell"]), int(r["slot"]), int(r["hyp"]), int(r["r"]), int(r["kind"]), int(r["arm"]))
        self.d["fits"] = [r for r in self.d["fits"] if key(r) != t + (arm,)]
        f, _ = arm_rows(t, arm, lls, rcs, nfree)
        self.d["fits"] += f

    def add_rep(self, t, lr, stage):
        cell, slot, hyp, r, kind = t
        p = A.PLANS[self.plan]
        jt = {(1, 1): "gout", (2, 1): "mout", (2, 2): "mwarp", (1, 3): "gcrn", (2, 3): "mcrn"}[(hyp, kind)]
        self.d["jobs"].append(job(A.job_id(t), jt, stage, t))
        e = A.expected_seeds(self.seeds, t)
        self.d["sims"].append(dict(zip(("cell", "slot", "hyp", "r", "kind"), t), sseed=e[0], oseed=e[1], sumy=r, sumabsy=r,
                                   sumstates=kind))
        self.d["replay"].append(dict(zip(("cell", "slot", "hyp", "r", "kind"), t), maxdiff=0))
        if kind == 3:
            self.d["draws"].append(dict(zip(("cell", "slot", "hyp", "r", "kind"), t), iseed=e[2], ok=1, evmin=-1e-21,
                                        evmax=1e-5, evrank=2))
        if hyp == 1:
            self.d["evals"].append(dict(zip(("cell", "slot", "hyp", "r", "kind"), t), floorexp=-12, ll=500 - lr / 2))
            self.d["evals"].append(dict(zip(("cell", "slot", "hyp", "r", "kind"), t), floorexp=-10, ll=500 - lr / 2 + 1e-9))
            if kind == 1 and r <= p["NCRN"] and slot == p["slots"][0]:
                self.d["init"].append(dict(zip(("cell", "slot", "hyp", "r", "kind"), t), bestidx=0, llsmooth=1, rtsdiff=0))
        else:
            self.add_arm(t, 1, [500 - lr / 2] * 3)
            if kind == 1:
                self.d["nullq"].append(dict(zip(("cell", "slot", "hyp", "r", "kind"), t), q1=1e-7))
                self.d["init"].append(dict(zip(("cell", "slot", "hyp", "r", "kind"), t), bestidx=1, llsmooth=1, rtsdiff=0))
                if r <= p["S1"]:
                    self.add_arm(t, 3, [500 - lr / 2] * 3)
        self.add_arm(t, 2, [500.0, 500.0 - 1e-6, 500.0])

    def add_inve(self):
        p = A.PLANS[self.plan]
        slot = p["slots"][0]
        for h in (1, 2):
            for r in range(1, p["NINV"] + 1):
                e = A.expected_seeds(self.seeds, (1, slot, h, r, 1))
                self.d["invsim"].append({"cell": 1, "slot": slot, "hyp": h, "r": r, "sseed": e[0], "oseed": e[1],
                                         "sumy": r, "sumabsy": r, "sumstates": 1})
                self.d["invdraw"].append({"cell": 1, "slot": slot, "hyp": h, "r": r, "iseed": e[2], "ok": 1, "evmin": 0,
                                          "evmax": 1, "evrank": 2})
                for q in (1, 2, 3):
                    for c in range(1, 10):
                        self.d["inve"].append({"cell": 1, "slot": slot, "hyp": h, "r": r, "qid": q, "cid": c,
                                               "ll0": 1500.0, "ll1": 1500.0 + 1e-10, "dll": 1e-10})
        self.d["jobs"].append(job("inve-s%d" % slot, "inve", "S0", (1, slot, 0, 0, 0)))

    def add_k(self, lr=1.0):
        p = A.PLANS[self.plan]
        s = p["kslot"]
        self.d["design"].append({"cell": 2, "slot": s, "dataseed": 204, "tobs": A.CELLS[2]["tobs"], "k": A.CELLS[2]["k"],
                                 "sumy": 1, "sumlx": 2, "sumh": 3, "qsc": 4})
        self.d["jobs"].append(job("k-obs", "kobs", "K", (2, s, 0, 0, 4)))
        self.d["evals"].append({"cell": 2, "slot": s, "hyp": 1, "r": 0, "kind": 4, "floorexp": -12, "ll": 900.0})
        self.d["evals"].append({"cell": 2, "slot": s, "hyp": 1, "r": 0, "kind": 4, "floorexp": -10, "ll": 900.0 + 1e-8})
        for hyp, arm, ll in ((2, 1, 990.0), (0, 2, 1000.0), (2, 3, 990.0)):
            t = (2, s, hyp, 0, 4)
            self.d["jobs"].append(job(A.job_id(t, arm), "karm", "K", t))
            self.add_arm(t, arm, [ll] * 3)
        for hyp in (1, 2):
            t = (2, s, hyp, 1, 1)
            self.d["jobs"].append(job("k-sim-h%d-r1" % hyp, "ksim", "K", t))
            e = A.expected_seeds(self.seeds, t)
            self.d["sims"].append(dict(zip(("cell", "slot", "hyp", "r", "kind"), t), sseed=e[0], oseed=e[1], sumy=1,
                                       sumabsy=1, sumstates=1))
            self.d["replay"].append(dict(zip(("cell", "slot", "hyp", "r", "kind"), t), maxdiff=0))
            arms = [2] if hyp == 1 else [1, 2]
            for a in arms:
                self.d["jobs"].append(job(A.job_id(t, a), "karm", "K", t))
                self.add_arm(t, a, [800.0 - lr / 2 if a == 1 else 800.0] * 3)
            if hyp == 1:
                self.d["evals"].append(dict(zip(("cell", "slot", "hyp", "r", "kind"), t), floorexp=-12, ll=800.0 - lr / 2))

    def jobrow(self, jid):
        return [j for j in self.d["jobs"] if j["job_id"] == jid][0]

    def drop(self, table, pred):
        self.d[table] = [r for r in self.d[table] if not pred(r)]


def tg(r, t):
    return tuple(int(r[c]) for c in ("cell", "slot", "hyp", "r", "kind")) == t


class Base(unittest.TestCase):
    def setUp(self):
        self.dir = tempfile.mkdtemp(prefix="b2fx_")

    def tearDown(self):
        shutil.rmtree(self.dir, ignore_errors=True)
        A.use_plan("B")

    def write(self, D):
        for k, cols in COLS.items():
            with open(os.path.join(self.dir, k + ".csv"), "w", newline="", encoding="utf-8") as fh:
                w = csv.DictWriter(fh, fieldnames=cols, extrasaction="ignore")
                w.writeheader()
                for r in D.d[k]:
                    w.writerow(r)

    def stop(self, D, stage, replay_done=True, gate=False):
        self.write(D)
        A.use_plan(D.plan)
        try:
            data = A.load(self.dir)
            if gate:
                A.gate_s0(data, D.plan, D.seeds)
            else:
                A.check(data, D.plan, stage, D.seeds, replay_done)
        except A.Stop as e:
            return str(e)
        return ""

    def reps(self, D, stage):
        self.write(D)
        A.use_plan(D.plan)
        return A.all_replicates(A.load(self.dir), D.plan, stage)


class S0Gates(Base):
    def test_s0_success_and_no_lr_levels(self):
        D = Data("B", "S0")
        self.assertEqual(self.stop(D, "S0", gate=True), "")
        self.assertEqual(A.main(["--results", self.dir, "--mode", "gate", "--stage", "S0", "--plan", "B"]), 0)
        A.final(self.dir, A.load(self.dir), "B", "S0", D.seeds)
        with open(os.path.join(self.dir, "outer.csv"), encoding="utf-8") as fh:
            hdr = fh.readline().strip().split(",")
        self.assertNotIn("lr", hdr)
        self.assertNotIn("raw_lr", hdr)
        with open(os.path.join(self.dir, "floor.csv"), encoding="utf-8") as fh:
            self.assertNotIn("lr12", fh.readline())
        self.assertFalse(os.path.exists(os.path.join(self.dir, "size.csv")))
        self.assertFalse(os.path.exists(os.path.join(self.dir, "law.csv")))
        with open(os.path.join(self.dir, "summary_S0.json"), encoding="utf-8") as fh:
            s = json.load(fh)
        self.assertTrue(s["inv_e"]["pass"])
        self.assertTrue(s["inv_f"]["pass"])
        self.assertEqual(s["inv_f"]["n"], 20)
        self.assertEqual(s["counts"]["global_outer"]["COMPLETE"], 10)
        self.assertEqual(s["fits_attempted_by_cell"]["1"], 270)

    def test_inv_e_tolerance_rows_and_draws(self):
        D = Data("B", "S0")
        D.d["inve"][5]["dll"] = 2e-7
        self.assertIn("INV-E failed", self.stop(D, "S0", gate=True))
        D = Data("B", "S0")
        D.d["inve"][5]["dll"] = 0.9e-7
        self.assertEqual(self.stop(D, "S0", gate=True), "")
        D = Data("B", "S0")
        D.d["inve"].pop()
        self.assertIn("incomplete", self.stop(D, "S0", gate=True))
        D = Data("B", "S0")
        D.d["inve"][0]["ll1"] = "nan"
        self.assertIn("INV-E failed", self.stop(D, "S0", gate=True))
        D = Data("B", "S0")
        D.d["invdraw"][0]["ok"] = 0
        self.assertIn("draws ok", self.stop(D, "S0", gate=True))
        D = Data("B", "S0")
        D.d["invsim"][0]["sumy"] = 99
        self.assertIn("differs from the outer", self.stop(D, "S0", gate=True))

    def test_inv_f_difference_and_status(self):
        D = Data("B", "S0")
        D.drop("evals", lambda r: tg(r, (1, 1, 1, 3, 3)))
        D.d["evals"].append({"cell": 1, "slot": 1, "hyp": 1, "r": 3, "kind": 3, "floorexp": -12, "ll": 500 - 1.0 / 2 - 2.5e-4})
        D.d["evals"].append({"cell": 1, "slot": 1, "hyp": 1, "r": 3, "kind": 3, "floorexp": -10, "ll": 500 - 1.0 / 2 - 2.5e-4})
        self.assertIn("INV-F failed: hyp 1 r 3", self.stop(D, "S0", gate=True))
        D = Data("B", "S0")
        D.set_arm((1, 1, 2, 4, 3), 1, [499.5 - 1.5e-4] * 3)
        self.assertEqual(self.stop(D, "S0", gate=True), "")       # |dLR| 3e-4 <= 4e-4
        D = Data("B", "S0")
        D.set_arm((1, 1, 2, 4, 3), 2, [500.0] * 3, rcs=(2, 2, 11))
        self.assertIn("status differs", self.stop(D, "S0", gate=True))
        D = Data("B", "S0")
        D.set_arm((1, 1, 2, 4, 3), 2, [500.0] * 3, rcs=(2, 2, 11))
        D.set_arm((1, 1, 2, 4, 2), 2, [500.0] * 3, rcs=(2, 2, 2))
        self.assertEqual(self.stop(D, "S0", gate=True), "")       # same CAPPED status, 1 of S1 tolerated
        iff = A.inv_f(self.reps(D, "S0"), "B")
        self.assertTrue(iff["pass"])

    def test_not_run_and_skipped_inputs(self):
        D = Data("B", "S0")
        D.drop("jobs", lambda j: j["job_id"] == "gcrn-s1-r7")
        reps = self.reps(D, "S0")
        self.assertEqual(reps[(1, 1, 1, 7, 3)]["status"], "NOT_RUN")
        self.assertIn("not run", self.stop(D, "S0", gate=True))
        D = Data("B", "S0")
        D.drop("jobs", lambda j: j["job_id"] in ("mwarp-s1-r2", "mcrn-s1-r2"))
        D.drop("nullq", lambda r: tg(r, (1, 1, 2, 2, 1)))
        D.set_arm((1, 1, 2, 2, 1), 1, [499.5] * 3, rcs=(6, 6, 6))
        reps = self.reps(D, "S0")
        self.assertEqual(reps[(1, 1, 2, 2, 1)]["status"], "INVALID")
        self.assertEqual(reps[(1, 1, 2, 2, 2)]["status"], "INVALID")
        self.assertIn("saved no nullq", reps[(1, 1, 2, 2, 2)]["detail"])

    def test_replay_mismatch_and_missing(self):
        D = Data("B", "S0")
        D.d["replay"][3]["maxdiff"] = 1e-17
        self.assertIn("replay mismatch", self.stop(D, "S0"))
        t = A.tag(D.d["replay"][3])
        self.assertEqual(self.reps(D, "S0")[t]["status"], "REPLAY_MISMATCH")
        D = Data("B", "S0")
        D.d["replay"].pop()
        self.assertIn("not replayed", self.stop(D, "S0"))
        self.assertEqual(self.stop(D, "S0", replay_done=False), "")

    def test_seed_and_design_consistency(self):
        D = Data("B", "S0")
        D.d["sims"][0]["oseed"] = 123
        self.assertIn("frozen rule", self.stop(D, "S0"))
        D = Data("B", "S0")
        D.d["draws"][0]["iseed"] = 5
        self.assertIn("init seed", self.stop(D, "S0"))
        D = Data("B", "S0")
        D.d["design"].append(dict(D.d["design"][0], sumy=9))
        self.assertIn("differ between jobs", self.stop(D, "S0"))
        D = Data("B", "S0")
        D.d["design"][0]["k"] = 12
        self.assertIn("tobs/k", self.stop(D, "S0"))

    def test_no_rerun(self):
        D = Data("B", "S0")
        D.d["jobs"].append(dict(D.d["jobs"][0]))
        self.assertIn("appears twice", self.stop(D, "S0"))


class Statuses(Base):
    def test_invalid_capped_partial_timeout_flag(self):
        D = Data("smoke", "S1")
        D.set_arm((1, 9, 1, 1, 1), 2, [500.0] * 3, rcs=(6, 6, 6))
        D.set_arm((1, 9, 2, 1, 2), 1, [499.0] * 3, rcs=(2, 11, 2))
        D.set_arm((1, 9, 2, 2, 1), 2, [500.0, 499.0, 500.5], rcs=(0, 2, 2))
        j = D.jobrow("gout-s9-r2")
        j.update(timed_out="True", done="False")
        reps = self.reps(D, "S1")
        self.assertEqual(reps[(1, 9, 1, 1, 1)]["status"], "INVALID")
        self.assertEqual(reps[(1, 9, 2, 1, 2)]["status"], "CAPPED")
        self.assertEqual(reps[(1, 9, 2, 2, 1)]["status"], "COMPLETE")
        self.assertEqual(reps[(1, 9, 2, 2, 1)]["capped_starts"], 2)
        self.assertAlmostEqual(reps[(1, 9, 2, 2, 1)]["lr"], 1.0)
        self.assertEqual(reps[(1, 9, 1, 2, 1)]["status"], "TIMEOUT")
        D = Data("smoke", "S1")
        for r in D.d["fits"]:
            if (int(r["hyp"]), int(r["r"]), int(r["kind"]), int(r["arm"]), int(r["start"])) == (2, 1, 1, 1, 1):
                r["maxfixdiff"] = 1e-30
        x = self.reps(D, "S1")[(1, 9, 2, 1, 1)]
        self.assertEqual((x["status"], x["detail"]), ("INVALID", "null validity flag mismatch"))
        D = Data("smoke", "S1")
        D.jobrow("mout-s9-r1").update(mem_killed="True", done="False")
        self.assertEqual(self.reps(D, "S1")[(1, 9, 2, 1, 1)]["status"], "INVALID")
        D = Data("smoke", "S1")
        D.jobrow("mout-s9-r1").update(gauss_error="True")
        self.assertEqual(self.reps(D, "S1")[(1, 9, 2, 1, 1)]["status"], "INVALID")

    def test_clipped_and_violation_counted_not_stopped(self):
        D = Data("smoke", "S1")
        D.drop("evals", lambda r: tg(r, (1, 9, 1, 2, 1)))
        D.d["evals"] += [{"cell": 1, "slot": 9, "hyp": 1, "r": 2, "kind": 1, "floorexp": e, "ll": 500.0 + 0.5 * A.CELL_E["tol"]}
                         for e in (-12, -10)]
        x = self.reps(D, "S1")[(1, 9, 1, 2, 1)]
        self.assertTrue(x["clipped"])
        self.assertEqual(x["lr"], 0.0)
        self.assertLess(x["raw_lr"], 0)
        D = Data("smoke", "S1")
        D.drop("evals", lambda r: tg(r, (1, 9, 1, 2, 1)))
        D.d["evals"] += [{"cell": 1, "slot": 9, "hyp": 1, "r": 2, "kind": 1, "floorexp": e, "ll": 500.0 + 2 * A.CELL_E["tol"]}
                         for e in (-12, -10)]
        self.assertEqual(self.reps(D, "S1")[(1, 9, 1, 2, 1)]["status"], "LR_VIOLATION")
        self.assertEqual(self.stop(D, "S1"), "")     # one violation: inside the 1-of-S1 budget, not a stop

    def test_s1_failure_budget(self):
        D = Data("B", "S1")
        D.set_arm((1, 3, 1, 5, 1), 2, [500.0] * 3, rcs=(6, 6, 6))
        self.assertEqual(self.stop(D, "S1"), "")
        D.set_arm((1, 3, 1, 9, 1), 2, [500.0] * 3, rcs=(2, 2, 2))
        self.assertIn("slot 3 global outer: 2 of the first 25", self.stop(D, "S1"))
        D = Data("B", "S1")
        D.set_arm((1, 2, 2, 5, 2), 1, [499.0] * 3, rcs=(6, 6, 6))
        D.set_arm((1, 2, 2, 6, 2), 1, [499.0] * 3, rcs=(6, 6, 6))
        self.assertIn("slot 2 gamma warp", self.stop(D, "S1"))

    def test_overall_failure_budget(self):
        D = Data("B", "S2")
        bad = [(1, 1, 2, 30, 2), (1, 1, 2, 40, 2), (1, 2, 2, 30, 2), (1, 2, 2, 40, 2), (1, 3, 2, 30, 2), (1, 3, 2, 40, 2),
               (1, 4, 2, 30, 2), (1, 4, 2, 40, 2)]
        for t in bad:
            D.set_arm(t, 2, [500.0] * 3, rcs=(6, 6, 6))
        self.assertEqual(self.stop(D, "S2"), "")     # 8 = 2% of 400
        D.set_arm((1, 4, 2, 50, 2), 2, [500.0] * 3, rcs=(6, 6, 6))
        self.assertIn("gamma warp: 9 non-COMPLETE", self.stop(D, "S2"))


class Floors(Base):
    def test_global_floor_material(self):
        D = Data("smoke", "S1")
        for r in D.d["evals"]:
            if tg(r, (1, 9, 1, 2, 1)) and int(r["floorexp"]) == -10:
                r["ll"] = 500 - 0.5 - 3e-4
        self.assertIn("global floor check material", self.stop(D, "S1"))
        D = Data("smoke", "S1")
        for r in D.d["evals"]:
            if tg(r, (1, 9, 1, 2, 1)) and int(r["floorexp"]) == -10:
                r["ll"] = 500 - 0.5 - 1.5e-4
        self.assertEqual(self.stop(D, "S1"), "")

    def test_gamma_reopt_floor(self):
        D = Data("B", "S1")
        for slot, r in ((1, 3), (2, 4)):
            D.set_arm((1, slot, 2, r, 1), 3, [499.5 - 3e-4] * 3)
        self.assertEqual(self.stop(D, "S1"), "")
        D.drop("fits", lambda f: tg(f, (1, 3, 2, 5, 1)) and int(f["arm"]) == 3)
        self.assertIn("gamma floor checks material: 3", self.stop(D, "S1"))
        self.write(D)
        fr = A.floor_checks(A.load(self.dir), "B", self.reps(D, "S1"))
        self.assertEqual(sum(f["material"] for f in fr), 3)
        self.assertEqual(sum(1 for f in fr if f["hyp"] == 2), 100)
        self.assertEqual(sum(1 for f in fr if f["hyp"] == 1), 100)
        self.assertIn("not evaluable", [f for f in fr if f["slot"] == 3 and f["r"] == 5 and f["hyp"] == 2][0]["detail"])


class Ceilings(Base):
    def test_fit_ceiling(self):
        D = Data("smoke", "S2")
        self.assertEqual(len(D.d["fitstarts"]), A.plan_ceilings("smoke")["E"])
        self.assertEqual(self.stop(D, "S2"), "")
        D.d["fitstarts"].append(dict(D.d["fitstarts"][0], start=4))
        self.assertIn("E optimized-fit ceiling", self.stop(D, "S2"))

    def test_plan_ceilings_are_the_frozen_formula_and_no_batching(self):
        self.assertEqual(A.plan_ceilings("B"), {"E": 6390, "K": 18})
        self.assertEqual(bb.PLANS["B"]["M"], 1)
        self.assertEqual((bb.PLANS["B"]["D"], bb.PLANS["B"]["R"], bb.PLANS["B"]["S1"], bb.PLANS["B"]["KR"]), (4, 100, 25, 1))
        self.assertEqual(bb.projection(bb.PLANS["B"])["E_ceiling_min"], 360)
        self.assertEqual(bb.projection(bb.PLANS["B"])["K_ceiling_min"], 300)
        self.assertEqual(A.PLANS["B"]["e_wall_min"], 360.0)
        self.assertEqual(A.PLANS["B"]["k_wall_min"], 300.0)
        # every planned tag of the full plan, 3 fits per arm, reproduces 6390
        tags = A.planned_tags("B", "S2")
        fits = 0
        for t in tags:
            fits += {(1, 1): 3, (2, 1): 6, (2, 2): 6, (1, 3): 3, (2, 3): 6}[(t[2], t[4])]
            if t[2] == 2 and t[4] == 1 and t[3] <= 25:
                fits += 3
        self.assertEqual(fits, 6390)


class Checkpoint(Base):
    def test_checkpoint_pass_and_stop(self):
        D = Data("B", "S1")
        for slot in (1, 2, 3, 4):
            D.d["jobs"].append(job("replay-S1-c1-s%d" % slot, "replay", "S1", (1, slot, 0, 0, 0), wall_s=7.5))
        self.write(D)
        c = A.checkpoint(A.load(self.dir), "B", 300.0, 3.4)
        # 300 S2 replicates per hyp; 10 s per job; 900 datasets; replay 30 s / 300 replay rows
        exp = (300 * 30 + 900 * (30.0 / len(D.d["replay"])) + (900 + 4) * 3.4) / 60
        self.assertAlmostEqual(c["projection"]["mean_min"], exp, places=9)
        self.assertTrue(c["pass"])
        self.assertEqual(A.main(["--results", self.dir, "--mode", "checkpoint", "--stage", "S1", "--plan", "B",
                                 "--remaining-min", "100", "--overhead-s", "3.4"]), 2)
        self.assertEqual(A.main(["--results", self.dir, "--mode", "checkpoint", "--stage", "S1", "--plan", "B",
                                 "--remaining-min", "300", "--overhead-s", "3.4"]), 0)


class SizeLaw(Base):
    def rep(self, slot, hyp, r, kind, lr, status="COMPLETE"):
        x = A.blank_rep((1, slot, hyp, r, kind))
        x.update(status=status, lr=lr, raw_lr=lr)
        return x

    def test_warp_pvalue_hand_example(self):
        reps = {}
        for r, lr in enumerate([0.5, 2.0, 5.0], 1):
            reps[(1, 1, 2, r, 1)] = self.rep(1, 2, r, 1, lr)
        for r, lr in enumerate([1.0, 3.0, 4.0, 0.2], 1):
            reps[(1, 1, 2, r, 2)] = self.rep(1, 2, r, 2, lr)
        reps[(1, 1, 2, 4, 2)]["status"] = "INVALID"
        pv, ns = A.warp_pvalues(reps, 1)
        self.assertEqual(ns, 3)
        self.assertEqual([round(v, 12) for _, v in pv], [1.0, 0.75, 0.25])

    def test_size_table_pool_and_failure_bounds(self):
        A.use_plan("B")
        reps = {}
        for slot in (1, 2, 3, 4):
            for r in range(1, 101):
                reps[(1, slot, 2, r, 2)] = self.rep(slot, 2, r, 2, float(r))         # warp LR* = 1..100
                lr = 100.5 if r <= 5 else 0.0                                       # 5 of 100 above every warp draw
                reps[(1, slot, 2, r, 1)] = self.rep(slot, 2, r, 1, lr)
        reps[(1, 4, 2, 100, 1)]["status"] = "TIMEOUT"
        rows = A.size_table(reps, "B")
        pool05 = [x for x in rows if x["design"] == "pool" and x["alpha"] == 0.05][0]
        self.assertEqual((pool05["rejections"], pool05["n"], pool05["n_noncomplete"]), (20, 399, 1))
        lo, hi = bb.clopper_pearson(20, 399)
        self.assertAlmostEqual(pool05["cp_hi"], hi)
        self.assertAlmostEqual(pool05["fb_hi"], bb.clopper_pearson(21, 400)[1])
        self.assertAlmostEqual(pool05["fb_lo"], bb.clopper_pearson(20, 400)[1])
        d4 = [x for x in rows if x["design"] == 4 and x["alpha"] == 0.05][0]
        self.assertAlmostEqual(d4["warpSizeEstimate"], 5 / 99)
        crit = A.size_criterion(rows)
        self.assertTrue(crit["size_criterion_pass"])
        for slot in (1, 2, 3, 4):
            for r in range(6, 13):
                reps[(1, slot, 2, r, 1)]["lr"] = 100.5
        self.assertFalse(A.size_criterion(A.size_table(reps, "B"))["size_criterion_pass"])

    def test_quantile_ci_and_ks(self):
        xs = [float(i) for i in range(1, 101)]
        est, lo, hi = A.quantile_ci(xs, 0.5)
        self.assertEqual(est, 50.0)
        self.assertEqual((lo, hi), (40.0, 61.0))
        self.assertTrue(lo <= est <= hi)
        self.assertEqual(A.ks_distance([1.0, 2.0], [1.0, 2.0]), 0.0)
        self.assertEqual(A.ks_distance([1.0, 2.0], [3.0, 4.0]), 1.0)

    def test_final_s2_writes_size_and_law(self):
        D = Data("smoke", "S2")
        self.write(D)
        out = A.final(self.dir, A.load(self.dir), "smoke", "S2", D.seeds)
        self.assertTrue(os.path.exists(os.path.join(self.dir, "size.csv")))
        self.assertTrue(os.path.exists(os.path.join(self.dir, "law.csv")))
        with open(os.path.join(self.dir, "outer.csv"), encoding="utf-8") as fh:
            self.assertIn("lr", fh.readline().strip().split(","))
        self.assertIn("size_criterion", out)


class KCell(Base):
    def test_k_success_and_stops(self):
        D = Data("B", "K")
        self.assertEqual(self.stop(D, "K"), "")
        self.write(D)
        kr = A.k_replicates(A.load(self.dir), "B")
        self.assertEqual([x["status"] for x in kr], ["COMPLETE", "COMPLETE"])
        D = Data("B", "K")
        D.set_arm((2, 1, 0, 0, 4), 2, [1000.0, 1000.0 - 2 * A.CELL_K["tol"], 1000.0])
        self.assertIn("valid-start gap", self.stop(D, "K"))
        D = Data("B", "K")
        D.set_arm((2, 1, 2, 0, 4), 1, [990.0] * 3, rcs=(2, 11, 2))
        self.assertIn("no valid start", self.stop(D, "K"))
        D = Data("B", "K")
        D.set_arm((2, 1, 2, 0, 4), 3, [990.0 - 1e-3] * 3)
        self.assertIn("K floor check material", self.stop(D, "K"))
        D = Data("B", "K")
        D.set_arm((2, 1, 2, 1, 1), 1, [800.0] * 3, rcs=(6, 6, 6))
        self.assertIn("K replicate gamma INVALID", self.stop(D, "K"))
        D = Data("B", "K")
        D.d["fitstarts"].append(dict(D.d["fitstarts"][0], start=4))
        self.assertIn("K optimized-fit ceiling", self.stop(D, "K"))
        D = Data("B", "K")
        D.jobrow("k-obs").update(gauss_error="True")
        self.assertIn("K observed evaluation job", self.stop(D, "K"))


if __name__ == "__main__":
    res = unittest.main(exit=False, verbosity=1).result
    n = res.testsRun
    if res.wasSuccessful():
        print("ALL %d CHECKS PASSED" % n)
        sys.exit(0)
    print("%d CHECKS FAILED" % (len(res.failures) + len(res.errors)))
    sys.exit(1)
