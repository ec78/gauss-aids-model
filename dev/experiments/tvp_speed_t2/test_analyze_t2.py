"""Unit tests for analyze_t2.py on synthetic results directories (no GAUSS,
no study data). Run: python -B -I test_analyze_t2.py  (from this directory,
or with its path)."""
import csv
import json
import math
import os
import shutil
import sys
import tempfile
import unittest

sys.path.insert(0, os.path.dirname(os.path.abspath(__file__)))
import analyze_t2 as A  # noqa: E402

RUNS_HEADER = ("run_index,cell_id,stage,n1,tobs,harm,seed_study,seed_used,qmult,attempt,kind,arm,rep,rc,iters,n_obj_eval,"
               "cmlmt_s,mle_s,chain_s,fct,llfit,maxgrad,qfit_sum,ll_true,tol,ref_s,job_wall_s,log").split(",")
GATES_HEADER = ("run_index,cell_id,stage,n1,tobs,harm,seed_study,seed_used,qmult,group,rc_SHIP,rc_BFGS,iters_SHIP,iters_BFGS,"
                "nobj_SHIP,nobj_BFGS,ll_SHIP,ll_BFGS,dll,ll_true,tol,best_ll,cat_SHIP,cat_BFGS,E1,E2,E3,E4,E4_note,Q_agree,"
                "B_agree,dq_rel,db_abs,outlier_first,redone,outlier_redo,flagged,attempt_used").split(",")
QM = ["1", "10", "0.1"]
GRID = {"N2": (2, [(200, 1), (200, 2), (500, 1)], range(7001, 7009)), "N3": (3, [(200, 1), (200, 2)], range(7001, 7007)),
        "N4": (4, [(200, 1)], range(7001, 7005))}


def cell_id(stage, n1, tobs, seed, harm, q):
    return f"{stage}-n1{n1}-t{tobs}-s{seed}-{'Horacle' if harm == 1 else 'Hstatic'}-q{q}"


class Synth:
    """Builds runs.csv / gates.csv / run_state.json for a synthetic study."""

    def __init__(self):
        self.runs, self.gates = [], []
        self.state = {"mode": "study", "stopped": False, "budget_used_s": 100.0, "env_stop": None, "env_stops": []}

    def cell(self, stage, n1, tobs, harm, seed, q, *, ship_s=2.0, bfgs_s=1.0, ll=1000.0, ll_b=None, ll_true=None, rc_s=0, rc_b=0,
             attempt=1, run_index=1, kind="dgp", reps=3, det=True, cats=("CONV-GLOBAL", "CONV-GLOBAL"), gates=True,
             outlier_first=False, redone=False, outlier_redo=None, extra_attempt=None, nobj=(100, 60)):
        cid = cell_id(stage, n1, tobs, seed, harm, q)
        ll_b = ll if ll_b is None else ll_b
        ll_true = (ll - 1.0) if (ll_true is None and kind == "dgp") else ll_true
        tol = 1e-6 * tobs

        def rows(att, s_s, b_s):
            order = [("SHIP", 1), ("BFGS", 1), ("BFGS", 2), ("SHIP", 2), ("SHIP", 3), ("BFGS", 3)] if reps == 3 else [("SHIP", 1), ("BFGS", 1)]
            for arm, rep in order:
                sec = (s_s if arm == "SHIP" else b_s)
                sec = sec[rep - 1] if isinstance(sec, (list, tuple)) else sec
                self.runs.append({"run_index": run_index, "cell_id": cid, "stage": stage, "n1": n1, "tobs": tobs, "harm": harm,
                                  "seed_study": seed, "seed_used": seed, "qmult": q, "attempt": att, "kind": "first" if att == 1 else "redo",
                                  "arm": arm, "rep": rep, "rc": rc_s if arm == "SHIP" else rc_b, "iters": 20 if arm == "SHIP" else 30,
                                  "n_obj_eval": nobj[0] if arm == "SHIP" else nobj[1], "cmlmt_s": sec, "mle_s": sec, "chain_s": sec + 0.01,
                                  "fct": ll if arm == "SHIP" else ll_b, "llfit": (ll if arm == "SHIP" else ll_b) + (0 if det or rep == 1 else 1e-9),
                                  "maxgrad": 1e-3, "qfit_sum": 1e-4, "ll_true": "" if kind == "anchor" else repr(ll_true), "tol": repr(tol),
                                  "ref_s": 1.0, "job_wall_s": 10, "log": "x"})
        rows(attempt, ship_s, bfgs_s)
        if extra_attempt:
            rows(extra_attempt["attempt"], extra_attempt["ship_s"], extra_attempt["bfgs_s"])
        if gates:
            e1 = rc_s == rc_b and cats[0] == cats[1]
            self.gates.append({"run_index": run_index, "cell_id": cid, "stage": stage, "n1": n1, "tobs": tobs, "harm": harm, "seed_study": seed,
                               "seed_used": seed, "qmult": q, "group": "", "rc_SHIP": rc_s, "rc_BFGS": rc_b, "iters_SHIP": 20, "iters_BFGS": 30,
                               "nobj_SHIP": nobj[0], "nobj_BFGS": nobj[1], "ll_SHIP": ll, "ll_BFGS": ll_b, "dll": ll_b - ll,
                               "ll_true": "" if kind == "anchor" else ll_true, "tol": tol, "best_ll": "", "cat_SHIP": cats[0], "cat_BFGS": cats[1],
                               "E1": e1, "E2": abs(ll_b - ll) <= tol, "E3": "n/a" if kind == "anchor" else det,
                               "E4": "n/a" if kind == "anchor" else True, "E4_note": "", "Q_agree": True, "B_agree": True,
                               "dq_rel": 1e-6, "db_abs": 1e-8, "outlier_first": outlier_first, "redone": redone,
                               "outlier_redo": "" if outlier_redo is None else outlier_redo, "flagged": bool(outlier_redo),
                               "attempt_used": extra_attempt["attempt"] if extra_attempt else attempt})
        return cid

    def stage(self, stage, **kw):
        n1, cfgs, seeds = GRID[stage]
        for tobs, harm in cfgs:
            for sd in seeds:
                for q in QM:
                    self.cell(stage, n1, tobs, harm, sd, q, ll=1000.0 + sd, **kw)

    def anchor(self, stage, n1, **kw):
        best = A.PHASEC_ANCHOR_BEST[n1]
        for q in QM:
            self.cell(stage, n1, 500, 2, 204, q, ll=best, kind="anchor", reps=1, **kw)

    def full(self, n4=True, **kw):
        self.stage("N2", **kw)
        self.stage("N3", **kw)
        self.anchor("ANCHOR3", 3)
        self.state["n4_decision"] = {"included": n4, "free_gb": 8 if n4 else 2, "reasons": "" if n4 else "free memory 2 GB < 4 GB"}
        self.state["stages_done"] = ["N2", "N3", "ANCHOR3"]
        if n4:
            self.stage("N4", **kw)
            self.anchor("ANCHOR4", 4)
            self.state["stages_done"] += ["N4", "ANCHOR4"]

    def write(self, d):
        for name, header, rows in (("runs.csv", RUNS_HEADER, self.runs), ("gates.csv", GATES_HEADER, self.gates)):
            with open(os.path.join(d, name), "w", newline="", encoding="ascii") as fh:
                w = csv.DictWriter(fh, fieldnames=header)
                w.writeheader()
                for r in rows:
                    w.writerow({k: (repr(v) if isinstance(v, float) else v) for k, v in r.items()})
        with open(os.path.join(d, "run_state.json"), "w", encoding="utf-8-sig") as fh:
            json.dump(self.state, fh)


class AnalyzeTests(unittest.TestCase):
    def setUp(self):
        self.d = tempfile.mkdtemp(prefix="t2_analyze_test_")

    def tearDown(self):
        shutil.rmtree(self.d, ignore_errors=True)

    def run_on(self, s, smoke=False):
        s.write(self.d)
        rc = A.analyse(self.d, smoke)
        with open(os.path.join(self.d, "analysis.md"), encoding="utf-8") as fh:
            md = fh.read()
        return rc, md

    def outcome(self, md, n1):
        for line in md.splitlines():
            if line.startswith(f"| {n1} | **"):
                return line.split("**")[1]
        return None

    def cells(self):
        with open(os.path.join(self.d, "cells.csv"), newline="") as fh:
            return {r["cell_id"]: r for r in csv.DictReader(fh)}

    # ---- helpers
    def test_median_and_gmean(self):
        self.assertEqual(A.median([3, 1, 2]), 2)
        self.assertEqual(A.median([4, 1, 2, 3]), 2.5)
        self.assertAlmostEqual(A.gmean([1.0, 4.0]), 2.0)

    def test_category_rules(self):
        self.assertEqual(A.category(0, 9.0, 10.0, 12.0, 0.5), "CONV-FAILC3")
        self.assertEqual(A.category(0, 11.0, 10.0, 12.0, 0.5), "CONV-LOCAL")
        self.assertEqual(A.category(0, 11.6, 10.0, 12.0, 0.5), "CONV-GLOBAL")
        self.assertEqual(A.category(0, 11.6, None, 12.0, 0.5), "CONV-GLOBAL")
        self.assertEqual(A.category(2, 11.6, 10.0, 12.0, 0.5), "CAPPED")
        self.assertEqual(A.category(3, 11.6, 10.0, 12.0, 0.5), "OTHER-RC(3)")

    # ---- outcomes
    def test_material_gain_all_n1(self):
        s = Synth()
        s.full()
        rc, md = self.run_on(s)
        self.assertEqual(rc, 0, md)
        for n1 in (2, 3, 4):
            self.assertEqual(self.outcome(md, n1), A.OUT_MATERIAL, md)
        self.assertEqual(len(self.cells()), 72 + 36 + 3 + 12 + 3)

    def test_gm_exactly_threshold_is_material(self):
        s = Synth()
        s.full(n4=False, ship_s=1.5, bfgs_s=1.0)
        rc, md = self.run_on(s)
        self.assertEqual(self.outcome(md, 2), A.OUT_MATERIAL)

    def test_gm_below_threshold(self):
        s = Synth()
        s.full(n4=False, ship_s=1.49, bfgs_s=1.0)
        rc, md = self.run_on(s)
        self.assertEqual(self.outcome(md, 2), A.OUT_BELOW)

    def test_one_slow_cell_gives_below_threshold(self):
        s = Synth()
        s.full(n4=False)
        cid = cell_id("N2", 2, 500, 7005, 1, "10")
        for r in s.runs:
            if r["cell_id"] == cid and r["arm"] == "SHIP":
                r["cmlmt_s"] = 0.99
        rc, md = self.run_on(s)
        self.assertEqual(self.outcome(md, 2), A.OUT_BELOW)
        self.assertEqual(self.outcome(md, 3), A.OUT_MATERIAL)
        self.assertAlmostEqual(float(self.cells()[cid]["r"]), 0.99)

    def test_median_of_three_repetitions(self):
        s = Synth()
        s.full(n4=False, ship_s=[9.0, 2.0, 3.0], bfgs_s=[1.0, 1.0, 100.0])
        self.run_on(s)
        c = self.cells()[cell_id("N2", 2, 200, 7001, 1, "1")]
        self.assertAlmostEqual(float(c["r"]), 3.0 / 1.0)     # median(9, 2, 3) / median(1, 1, 100)

    def test_n4_excluded(self):
        s = Synth()
        s.full(n4=False)
        rc, md = self.run_on(s)
        self.assertEqual(self.outcome(md, 4), A.OUT_EXCLUDED)

    def test_e2_failure_is_not_equivalent(self):
        s = Synth()
        s.full(n4=False)
        cid = cell_id("N3", 3, 200, 7002, 2, "1")
        for r in s.runs:
            if r["cell_id"] == cid and r["arm"] == "BFGS":
                r["llfit"] = r["llfit"] + 1e-3
        for g in s.gates:
            if g["cell_id"] == cid:
                g["E2"] = False
        rc, md = self.run_on(s)
        self.assertEqual(self.outcome(md, 3), A.OUT_NOTEQ)
        self.assertEqual(self.outcome(md, 2), A.OUT_MATERIAL)

    def test_e2_two_sided(self):
        """P5: BFGS better by more than tol also fails E2."""
        s = Synth()
        s.full(n4=False)
        cid = cell_id("N2", 2, 200, 7001, 1, "1")
        for r in s.runs:
            if r["cell_id"] == cid and r["arm"] == "BFGS":
                r["llfit"] = r["llfit"] + 3e-4      # tol at t200 is 2e-4
        for g in s.gates:
            if g["cell_id"] == cid:
                g["E2"] = False; g["cat_SHIP"] = "CONV-LOCAL"; g["E1"] = False
        rc, md = self.run_on(s)
        self.assertEqual(self.outcome(md, 2), A.OUT_NOTEQ)

    def test_e3_nondeterminism_fails(self):
        s = Synth()
        s.full(n4=False)
        cid = cell_id("N2", 2, 200, 7003, 1, "0.1")
        for r in s.runs:
            if r["cell_id"] == cid and r["arm"] == "SHIP" and r["rep"] == 3:
                r["iters"] = 21
        for g in s.gates:
            if g["cell_id"] == cid:
                g["E3"] = False
        rc, md = self.run_on(s)
        self.assertEqual(self.outcome(md, 2), A.OUT_NOTEQ)

    def test_e4_truth_failure(self):
        s = Synth()
        s.full(n4=False)
        cid = cell_id("N2", 2, 200, 7004, 1, "1")
        for r in s.runs:
            if r["cell_id"] == cid:
                r["ll_true"] = repr(1000.0 + 7004 + 1.0)   # both arms below truth by 1 > tol: SHIP FAILC3, E1 governs
        rc, md = self.run_on(s)
        c = self.cells()[cid]
        self.assertEqual(c["cat_S"], "CONV-FAILC3")
        self.assertEqual(c["E4"], "True")       # same category, same rc: E1 governs, passes
        self.assertIn("DRIVER / ANALYSIS GATE MISMATCH", md)   # synthetic gates.csv still says CONV-GLOBAL
        self.assertEqual(rc, 5)

    def test_e4_bfgs_below_truth_when_ship_fine(self):
        s = Synth()
        s.full(n4=False)
        cid = cell_id("N2", 2, 200, 7006, 2, "10")
        for r in s.runs:
            if r["cell_id"] == cid and r["arm"] == "BFGS":
                r["llfit"] = r["llfit"] - 2.0
        rc, md = self.run_on(s)
        c = self.cells()[cid]
        self.assertEqual(c["E4"], "False")
        self.assertEqual(self.outcome(md, 2), A.OUT_NOTEQ)

    def test_capped_both_arms_passes_e1(self):
        s = Synth()
        s.full(n4=False)
        cid = cell_id("N3", 3, 200, 7001, 1, "10")
        for r in s.runs:
            if r["cell_id"] == cid:
                r["rc"] = 2
        for g in s.gates:
            if g["cell_id"] == cid:
                g["rc_SHIP"] = g["rc_BFGS"] = 2; g["cat_SHIP"] = g["cat_BFGS"] = "CAPPED"
        rc, md = self.run_on(s)
        self.assertEqual(rc, 0, md)
        self.assertEqual(self.outcome(md, 3), A.OUT_MATERIAL)
        self.assertIn("SHIP CAPPED", md)

    def test_ea_failure(self):
        s = Synth()
        s.full(n4=False)
        cid = cell_id("ANCHOR3", 3, 500, 204, 2, "10")
        for r in s.runs:
            if r["cell_id"] == cid:
                r["rc"] = 2
        for g in s.gates:
            if g["cell_id"] == cid:
                g["rc_SHIP"] = g["rc_BFGS"] = 2; g["cat_SHIP"] = g["cat_BFGS"] = "CAPPED"
        rc, md = self.run_on(s)
        self.assertEqual(self.outcome(md, 3), A.OUT_NOTEQ)
        self.assertIn("EA ANCHOR3", md)

    def test_anchor_best_uses_phasec(self):
        s = Synth()
        s.full(n4=False)
        # Every anchor fit 1e-3 below Phase C's best: CONV-LOCAL against the Phase C best (tol 5e-4).
        for r in s.runs:
            if r["stage"] == "ANCHOR3":
                r["llfit"] = A.PHASEC_ANCHOR_BEST[3] - 1e-3
        rc, md = self.run_on(s)
        self.assertEqual(self.cells()[cell_id("ANCHOR3", 3, 500, 204, 2, "1")]["cat_B"], "CONV-LOCAL")
        self.assertEqual(self.outcome(md, 3), A.OUT_NOTEQ)   # EA fails
        rc, md = self.run_on(s, smoke=False)
        s2 = Synth(); s2.anchor("ANCHOR3", 3); s2.state["mode"] = "smoke"
        for r in s2.runs:
            r["llfit"] = A.PHASEC_ANCHOR_BEST[3] - 1e-3
        s2.write(self.d)
        A.analyse(self.d, smoke=True)      # smoke: no Phase C best, so the group's own best
        self.assertEqual(self.cells()[cell_id("ANCHOR3", 3, 500, 204, 2, "1")]["cat_B"], "CONV-GLOBAL")

    # ---- incompleteness, stops
    def test_budget_stop_incomplete(self):
        s = Synth()
        s.stage("N2")
        n1, cfgs, seeds = GRID["N3"]
        for sd in list(seeds)[:3]:
            for q in QM:
                s.cell("N3", 3, 200, 1, sd, q, ll=1000.0 + sd)
        s.state.update(stopped=True, stop_kind="budget", stop_reason="budget stop: next job ...")
        rc, md = self.run_on(s)
        self.assertEqual(self.outcome(md, 2), A.OUT_MATERIAL)
        self.assertEqual(self.outcome(md, 3), A.OUT_INCOMPLETE)
        self.assertEqual(self.outcome(md, 4), A.OUT_INCOMPLETE)
        self.assertIn("budget", md)

    def test_partial_group_is_not_gated(self):
        s = Synth()
        s.full(n4=False)
        drop = cell_id("N2", 2, 500, 7008, 1, "0.1")
        s.runs = [r for r in s.runs if r["cell_id"] != drop]
        s.gates = [g for g in s.gates if not g["cell_id"].startswith("N2-n12-t500-s7008")]
        rc, md = self.run_on(s)
        self.assertEqual(self.outcome(md, 2), A.OUT_INCOMPLETE)

    def test_env_stop_pending_reads_nothing(self):
        s = Synth()
        s.full(n4=False)
        s.state["env_stop"] = {"started": "2026-12-30T10:00:00", "job_id": "N3-x", "condition": "cpu>50%", "attempts": []}
        s.write(self.d)
        os.remove(os.path.join(self.d, "runs.csv"))
        os.mkdir(os.path.join(self.d, "runs.csv"))     # any attempt to read it would raise
        rc = A.analyse(self.d)
        self.assertEqual(rc, 4)
        with open(os.path.join(self.d, "analysis.md"), encoding="utf-8") as fh:
            self.assertIn("ENVIRONMENTAL STOP PENDING", fh.read())
        self.assertFalse(os.path.exists(os.path.join(self.d, "cells.csv")))

    def test_env_stop_route_a_after_14_days(self):
        s = Synth()
        s.stage("N2")
        s.state["env_stop"] = {"started": "2026-12-30T10:00:00", "job_id": "N3-x", "condition": "cpu>50%",
                               "attempts": [{"time": "2027-01-05T10:00:00", "condition": "cpu>50%"}]}
        s.write(self.d)
        self.assertEqual(A.analyse(self.d), 4)            # 6 days: still pending
        s.state["env_stop"]["attempts"].append({"time": "2027-01-13T10:00:01", "condition": "cpu>50%"})
        rc, md = self.run_on(s)
        self.assertEqual(rc, 0)
        self.assertEqual(self.outcome(md, 3), A.OUT_INCOMPLETE)
        self.assertIn("route (a)", md)

    def test_env_stop_route_b_owner_decision(self):
        A_git = A.git_committed
        A.git_committed = lambda p: True       # the record is committed (tested separately below)
        try:
            self._route_b()
        finally:
            A.git_committed = A_git

    def test_route_b_requires_committed_record(self):
        """Review nit 5: an uncommitted OWNER_NO_RESUME.md does not open route (b)."""
        s = Synth()
        s.stage("N2")
        s.state["env_stop"] = {"started": "2026-12-30T10:00:00", "job_id": "N3-x", "condition": "free<1GB", "attempts": []}
        with open(os.path.join(self.d, "OWNER_NO_RESUME.md"), "w") as fh:
            fh.write("Decision date: 2026-12-31" + chr(10))
        s.write(self.d)
        self.assertEqual(A.analyse(self.d), 4)     # temp dir: not a git work tree, so not committed
        self.assertFalse(os.path.exists(os.path.join(self.d, "cells.csv")))

    def _route_b(self):
        s = Synth()
        s.stage("N2")
        s.state["env_stop"] = {"started": "2026-12-30T10:00:00", "job_id": "N3-x", "condition": "free<1GB", "attempts": []}
        with open(os.path.join(self.d, "OWNER_NO_RESUME.md"), "w") as fh:
            fh.write("Owner decision: do not resume.\nDecision date: 2026-12-31\n")
        rc, md = self.run_on(s)
        self.assertEqual(rc, 0)
        self.assertIn("route (b)", md)
        self.assertEqual(self.outcome(md, 2), A.OUT_MATERIAL)
        self.assertEqual(self.outcome(md, 3), A.OUT_INCOMPLETE)

    def test_redo_timing_enters_r(self):
        s = Synth()
        s.full(n4=False)
        cid = cell_id("N2", 2, 200, 7002, 2, "1")
        s.runs = [r for r in s.runs if r["cell_id"] != cid]
        s.gates = [g for g in s.gates if g["cell_id"] != cid]
        s.cell("N2", 2, 200, 2, 7002, "1", ll=1000.0 + 7002, ship_s=5.0, bfgs_s=1.0, outlier_first=True, redone=True, outlier_redo=False,
               extra_attempt={"attempt": 2, "ship_s": 2.4, "bfgs_s": 1.2})
        rc, md = self.run_on(s)
        self.assertEqual(rc, 0, md)
        c = self.cells()[cid]
        self.assertEqual(c["attempt"], "2")
        self.assertAlmostEqual(float(c["r"]), 2.0)
        self.assertAlmostEqual(float(c["r_first_attempt"]), 5.0)     # review nit 3: reported only
        self.assertIn("First-attempt timing of redone cells", md)
        self.assertEqual(c["flagged"], "False")
        self.assertIn("Load-outlier redos: 1", md)

    def test_redo_outlier_is_flagged(self):
        s = Synth()
        s.full(n4=False)
        cid = cell_id("N2", 2, 200, 7002, 2, "1")
        for g in s.gates:
            if g["cell_id"] == cid:
                g.update(outlier_first=True, redone=True, outlier_redo=True, attempt_used=2)
        for r in [r for r in s.runs if r["cell_id"] == cid]:
            r2 = dict(r); r2["attempt"] = 2; s.runs.append(r2)
        rc, md = self.run_on(s)
        self.assertEqual(self.cells()[cid]["flagged"], "True")
        self.assertIn("flagged cells (redo also an outlier): 1", md)

    def test_integrity_rerun_uses_latest_run_index(self):
        s = Synth()
        s.full(n4=False)
        # A failed first run of N3 (run index 1, nonsense timings) superseded by run index 2.
        old = [dict(r, run_index=1, cmlmt_s=100.0) for r in s.runs if r["stage"] == "N3"]
        for r in s.runs:
            if r["stage"] == "N3":
                r["run_index"] = 2
        for g in s.gates:
            if g["stage"] == "N3":
                g["run_index"] = 2
        s.runs = old + s.runs
        rc, md = self.run_on(s)
        self.assertEqual(rc, 0, md)
        self.assertEqual(self.outcome(md, 3), A.OUT_MATERIAL)
        self.assertIn("N3 2", md)

    # ---- review C2: the analysis step only
    def test_running_study_refuses(self):
        s = Synth()
        s.full(n4=False)
        s.state["stages_done"] = ["N2", "N3"]        # ANCHOR3 not done: still running
        s.write(self.d)
        self.assertEqual(A.analyse(self.d), 6)
        self.assertFalse(os.path.exists(os.path.join(self.d, "cells.csv")))
        with open(os.path.join(self.d, "analysis.md"), encoding="utf-8") as fh:
            md = fh.read()
        self.assertIn("STUDY STILL RUNNING", md)
        self.assertNotIn("geometric mean", md)

    def test_running_study_after_n2_refuses_even_with_runs(self):
        s = Synth()
        s.stage("N2")
        s.state["stages_done"] = ["N2"]
        s.write(self.d)
        self.assertEqual(A.analyse(self.d), 6)

    def test_n4_included_but_not_run_is_running(self):
        s = Synth()
        s.full(n4=True)
        s.state["stages_done"] = ["N2", "N3", "ANCHOR3", "N4"]
        s.write(self.d)
        self.assertEqual(A.analyse(self.d), 6)

    def test_halted_study_is_analysed(self):
        s = Synth()
        s.stage("N2")
        s.state.update(stopped=True, stop_kind="gate", stop_reason="x", stages_done=["N2"])
        rc, md = self.run_on(s)
        self.assertEqual(rc, 0)

    def test_smoke_state_is_unrestricted(self):
        s = Synth()
        s.stage("N2")
        s.state["mode"] = "smoke"
        s.write(self.d)
        self.assertEqual(A.analyse(self.d, smoke=True), 0)

    # ---- re-check R2: the flag never bypasses the guard on a study state
    def test_smoke_flag_on_study_state_refused(self):
        s = Synth()
        s.stage("N2")
        s.write(self.d)
        self.assertEqual(A.analyse(self.d, smoke=True), 6)
        self.assertFalse(os.path.exists(os.path.join(self.d, "cells.csv")))
        with open(os.path.join(self.d, "analysis.md"), encoding="utf-8") as fh:
            self.assertNotIn("geometric mean", fh.read())

    def test_smoke_flag_on_finished_study_refused(self):
        s = Synth()
        s.full(n4=False)
        s.write(self.d)
        self.assertEqual(A.analyse(self.d, smoke=True), 6)

    # ---- re-check R1: an integrity stop is not terminal
    def test_integrity_stop_refuses(self):
        s = Synth()
        s.stage("N2")
        s.state.update(stopped=True, stop_kind="integrity", integrity_stage="N3",
                       stop_reason="[N3] job ... was started and did not finish", stages_done=["N2"])
        s.write(self.d)
        self.assertEqual(A.analyse(self.d), 6)
        self.assertFalse(os.path.exists(os.path.join(self.d, "cells.csv")))
        with open(os.path.join(self.d, "analysis.md"), encoding="utf-8") as fh:
            md = fh.read()
        self.assertIn("integrity stop is pending", md)
        self.assertNotIn("geometric mean", md)

    def test_integrity_limit_stop_is_analysed(self):
        s = Synth()
        s.stage("N2")
        s.state.update(stopped=True, stop_kind="integrity-limit", stop_reason="second integrity failure", stages_done=["N2"])
        rc, md = self.run_on(s)
        self.assertEqual(rc, 0)

    # ---- review nit 7
    def test_zero_bfgs_median_is_a_clear_error(self):
        s = Synth()
        s.full(n4=False)
        cid = cell_id("N2", 2, 200, 7001, 1, "1")
        for r in s.runs:
            if r["cell_id"] == cid and r["arm"] == "BFGS":
                r["cmlmt_s"] = 0.0
        s.write(self.d)
        self.assertEqual(A.analyse(self.d), 7)

    def test_gate_mismatch_detected(self):
        s = Synth()
        s.full(n4=False)
        s.gates[5]["cat_BFGS"] = "CONV-LOCAL"
        rc, md = self.run_on(s)
        self.assertEqual(rc, 5)
        self.assertIn("cat_BFGS driver CONV-LOCAL", md)

    def test_no_timing_printed_by_driver_side_inputs(self):
        """analysis.md reports the threshold rule; the speed ratios appear only here."""
        s = Synth()
        s.full(n4=False)
        rc, md = self.run_on(s)
        self.assertIn("geometric mean r", md)
        self.assertTrue(math.isclose(float(self.cells()[cell_id("N2", 2, 200, 7001, 1, "1")]["r_eval"]), 100 / 60))


if __name__ == "__main__":
    unittest.main(verbosity=1)
