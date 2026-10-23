"""Analyzer fixtures for analyze_b1.py (synthetic rows only, no GAUSS).

Covers the success path and every failure path the protocol names:
invalid fit, capped fit, timeout, clipped LR, LR violation, floor
sensitivity, observed start gap, replay mismatch, fit ceiling. Run:
python -I test_analyze_b1.py
"""

import csv
import os
import shutil
import sys
import tempfile
import unittest

sys.path.insert(0, os.path.dirname(os.path.abspath(__file__)))
import analyze_b1 as A  # noqa: E402

COLS = {
    "fits": ["hyp", "b", "arm", "start", "qmult", "rc", "iters", "fct", "llfit", "valid", "nfree", "minfreeq", "maxfixdiff", "sec"],
    "fitstarts": ["hyp", "b", "arm", "start", "qmult"],
    "evals": ["hyp", "b", "floorexp", "ll"],
    "floor": ["hyp", "ll12", "ll10", "bestidx"],
    "init": ["hyp", "bestidx", "llsmooth", "rtsdiff"],
    "sims": ["hyp", "b", "sseed", "oseed", "sumy", "sumabsy", "sumstates"],
    "replay": ["hyp", "b", "maxdiff"],
    "jobs": ["job_id", "kind", "hyp", "b", "started", "wall_s", "outer_timeout_s", "timed_out", "budget_killed",
             "mem_killed", "peak_ws_mb", "free_gb", "gauss_error", "done", "log"],
}


def job(kind, hyp=0, b=0, **kw):
    r = {"job_id": "%s-%d-%d" % (kind, hyp, b), "kind": kind, "hyp": hyp, "b": b, "started": "t", "wall_s": 10,
         "outer_timeout_s": 900, "timed_out": "False", "budget_killed": "False", "mem_killed": "False",
         "peak_ws_mb": 100, "free_gb": 2, "gauss_error": "False", "done": "True", "log": "x"}
    r.update(kw)
    return r


def arm(hyp, b, arm_, lls, rcs=(0, 0, 0)):
    nfree = 4 if arm_ == 1 else 7
    fits, starts = [], []
    for s, (ll, rc) in enumerate(zip(lls, rcs), 1):
        ok = int(rc == 0)
        fits.append({"hyp": hyp, "b": b, "arm": arm_, "start": s, "qmult": [0.1, 1, 10][s - 1], "rc": rc, "iters": 20,
                     "fct": ll, "llfit": ll, "valid": ok, "nfree": nfree, "minfreeq": 1e-8, "maxfixdiff": 0, "sec": 2.0})
        starts.append({"hyp": hyp, "b": b, "arm": arm_, "start": s, "qmult": [0.1, 1, 10][s - 1]})
    return fits, starts


def base(lr_obs_g=10.0, lr_obs_m=5.0, rep_lrs=1.0):
    """A complete successful run. Observed: alt LL 1000, global null
    1000 - lr_obs_g/2, gamma null 1000 - lr_obs_m/2. Replicates: alt LL 500,
    null 500 - rep_lrs/2."""
    d = {k: [] for k in COLS}
    d["jobs"].append(job("obs"))
    d["evals"].append({"hyp": 1, "b": 0, "floorexp": -12, "ll": 1000 - lr_obs_g / 2})
    f, s = arm(2, 0, 1, [1000 - lr_obs_m / 2] * 3)
    d["fits"] += f
    d["fitstarts"] += s
    f, s = arm(0, 0, 2, [1000.0, 1000.0 - 1e-6, 1000.0])
    d["fits"] += f
    d["fitstarts"] += s
    d["floor"] += [{"hyp": 1, "ll12": 1000 - lr_obs_g / 2, "ll10": 1000 - lr_obs_g / 2 + 1e-9, "bestidx": 0},
                   {"hyp": 2, "ll12": 1000 - lr_obs_m / 2, "ll10": 1000 - lr_obs_m / 2, "bestidx": 1}]
    d["init"] += [{"hyp": 1, "bestidx": 0, "llsmooth": 1, "rtsdiff": 0}, {"hyp": 2, "bestidx": 1, "llsmooth": 1, "rtsdiff": 0}]
    for h in (1, 2):
        for b in range(1, 8):
            d["jobs"].append(job("rep", h, b))
            d["sims"].append({"hyp": h, "b": b, "sseed": 1, "oseed": 2, "sumy": 0, "sumabsy": 0, "sumstates": 0})
            d["replay"].append({"hyp": h, "b": b, "maxdiff": 0})
            if h == 1:
                d["evals"].append({"hyp": 1, "b": b, "floorexp": -12, "ll": 500 - rep_lrs / 2})
            else:
                f, s = arm(2, b, 1, [500 - rep_lrs / 2] * 3)
                d["fits"] += f
                d["fitstarts"] += s
            f, s = arm(h, b, 2, [500.0] * 3)
            d["fits"] += f
            d["fitstarts"] += s
    d["jobs"].append(job("replay"))
    return d


def set_arm(d, hyp, b, arm_, lls, rcs=(0, 0, 0)):
    d["fits"] = [r for r in d["fits"] if (r["hyp"], r["b"], r["arm"]) != (hyp, b, arm_)]
    f, _ = arm(hyp, b, arm_, lls, rcs)
    d["fits"] += f


class B1AnalyzerTests(unittest.TestCase):
    def setUp(self):
        self.dir = tempfile.mkdtemp(prefix="b1fx_")

    def tearDown(self):
        shutil.rmtree(self.dir, ignore_errors=True)

    def write(self, d):
        for k, cols in COLS.items():
            with open(os.path.join(self.dir, k + ".csv"), "w", newline="", encoding="utf-8") as fh:
                w = csv.DictWriter(fh, fieldnames=cols)
                w.writeheader()
                for r in d[k]:
                    w.writerow(r)

    def run_check(self, d, stage="replay"):
        self.write(d)
        return A.main(["--results", self.dir, "--mode", "check", "--stage", stage])

    def stop_reason(self, d, stage="replay"):
        self.write(d)
        try:
            A.check(A.load(self.dir), stage)
        except A.Stop as e:
            return str(e)
        return ""

    def test_success(self):
        d = base()
        self.assertEqual(self.run_check(d), 0)
        out = A.final(self.dir, A.load(self.dir), "")
        self.assertTrue(out["feasibility_succeeded"])
        g = out["hypotheses"][1]
        self.assertEqual(g["completed"], 7)
        self.assertEqual(g["count_ge_obs"], 0)
        self.assertAlmostEqual(g["pilotTailFraction"], 1 / 8)
        self.assertEqual(out["optimized_fits_attempted"], 69)
        self.assertAlmostEqual(out["observed"]["global"]["lr"], 10.0)
        self.assertTrue(os.path.exists(os.path.join(self.dir, "replicates.csv")))

    def test_invalid_fit_one_tolerated_two_stop(self):
        d = base()
        set_arm(d, 1, 3, 2, [500.0] * 3, rcs=(6, 6, 6))
        self.assertEqual(self.run_check(d), 0)
        r = A.replicate(A.load(self.dir), 1, 3, 10.0)
        self.assertEqual(r["status"], "INVALID")
        set_arm(d, 1, 5, 2, [float("nan")] * 3)
        self.assertIn("2 of 7", self.stop_reason(d))
        out = A.final(self.dir, A.load(self.dir), "x")
        self.assertFalse(out["feasibility_succeeded"])
        self.assertEqual(out["hypotheses"][1]["counts"]["INVALID"], 2)

    def test_capped(self):
        d = base()
        set_arm(d, 2, 4, 1, [499.0] * 3, rcs=(2, 11, 2))
        self.write(d)
        r = A.replicate(A.load(self.dir), 2, 4, 5.0)
        self.assertEqual(r["status"], "CAPPED")
        set_arm(d, 2, 6, 2, [499.0] * 3, rcs=(2, 2, 2))
        self.assertIn("gamma: 2 of 7", self.stop_reason(d))

    def test_partial_cap_keeps_best_valid(self):
        d = base()
        set_arm(d, 2, 2, 2, [500.0, 499.0, 500.5], rcs=(0, 2, 2))
        self.write(d)
        r = A.replicate(A.load(self.dir), 2, 2, 5.0)
        self.assertEqual(r["status"], "COMPLETE")
        self.assertEqual(r["capped_starts"], 2)
        self.assertAlmostEqual(r["lr"], 1.0)

    def test_timeout(self):
        d = base()
        d["jobs"] = [j if (j["kind"], j["hyp"], j["b"]) != ("rep", 1, 7) else job("rep", 1, 7, timed_out="True", done="False") for j in d["jobs"]]
        self.write(d)
        self.assertEqual(A.replicate(A.load(self.dir), 1, 7, 10.0)["status"], "TIMEOUT")
        self.assertEqual(self.run_check(d), 0)
        d["jobs"] = [j if (j["kind"], j["hyp"], j["b"]) != ("rep", 1, 6) else job("rep", 1, 6, timed_out="True", done="False") for j in d["jobs"]]
        self.assertIn("global: 2 of 7", self.stop_reason(d))

    def test_clipped_lr(self):
        d = base()
        d["evals"] = [e for e in d["evals"] if (e["hyp"], e["b"]) != (1, 2)]
        d["evals"].append({"hyp": 1, "b": 2, "floorexp": -12, "ll": 500.0 + 0.5 * A.TOL})
        self.assertEqual(self.run_check(d), 0)
        r = A.replicate(A.load(self.dir), 1, 2, 10.0)
        self.assertTrue(r["clipped"])
        self.assertEqual(r["lr"], 0.0)
        self.assertLess(r["raw_lr"], 0)
        out = A.final(self.dir, A.load(self.dir), "")
        self.assertEqual(out["hypotheses"][1]["clipped"], 1)

    def test_lr_violation_stops(self):
        d = base()
        d["evals"] = [e for e in d["evals"] if (e["hyp"], e["b"]) != (1, 2)]
        d["evals"].append({"hyp": 1, "b": 2, "floorexp": -12, "ll": 500.0 + 2 * A.TOL})
        self.assertIn("exceeds alternative", self.stop_reason(d))
        d = base()
        d["evals"][0]["ll"] = 1000.0 + 1.0
        d["floor"][0]["ll12"] = d["floor"][0]["ll10"] = 1001.0
        self.assertIn("observed global", self.stop_reason(d, "obs"))

    def test_floor_sensitivity_stop(self):
        d = base()
        d["floor"][1]["ll10"] = 1000 - 5.0 / 2 - 1e-3
        self.assertEqual(self.run_check(d, "obs"), 2)
        self.assertIn("floor sensitivity (gamma)", self.stop_reason(d, "obs"))
        d = base()
        d["floor"][1]["ll10"] = 1000 - 5.0 / 2 - 0.5 * A.TOL
        self.assertEqual(self.stop_reason(d, "obs"), "")

    def test_observed_start_gap_and_no_valid(self):
        d = base()
        set_arm(d, 0, 0, 2, [1000.0, 1000.0 - 2 * A.TOL, 1000.0])
        self.assertIn("operationally unresolved", self.stop_reason(d, "obs"))
        d = base()
        set_arm(d, 2, 0, 1, [997.5] * 3, rcs=(2, 2, 2))
        self.assertIn("no valid converged start", self.stop_reason(d, "obs"))
        d = base()
        d["floor"][1]["bestidx"] = 2
        self.assertIn("disagrees", self.stop_reason(d, "obs"))

    def test_replay_mismatch_and_missing(self):
        d = base()
        d["replay"][3]["maxdiff"] = 1e-17
        self.assertIn("replay mismatch", self.stop_reason(d))
        d = base()
        d["replay"].pop()
        self.assertIn("not replayed", self.stop_reason(d))

    def test_fit_ceiling(self):
        d = base()
        d["fitstarts"].append({"hyp": 2, "b": 7, "arm": 2, "start": 4, "qmult": 1})
        self.assertIn("ceiling", self.stop_reason(d))

    def test_validity_flag_mismatch(self):
        d = base()
        for r in d["fits"]:
            if (r["hyp"], r["b"], r["arm"], r["start"]) == (2, 1, 1, 1):
                r["maxfixdiff"] = 1e-30
        self.write(d)
        self.assertEqual(A.replicate(A.load(self.dir), 2, 1, 5.0)["status"], "INVALID")

    def test_observed_incomplete_job(self):
        d = base()
        d["jobs"][0] = job("obs", gauss_error="True")
        self.assertIn("observed job", self.stop_reason(d, "obs"))


if __name__ == "__main__":
    res = unittest.main(exit=False, verbosity=1).result
    n = res.testsRun
    if res.wasSuccessful():
        print("ALL %d CHECKS PASSED" % n)
        sys.exit(0)
    print("%d CHECKS FAILED" % (len(res.failures) + len(res.errors)))
    sys.exit(1)
