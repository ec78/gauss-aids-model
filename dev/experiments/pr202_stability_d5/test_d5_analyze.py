"""Unit tests for the PR-202 D5 analysis (d5_lib.py, d5_analyze.py), on
synthetic output files only (no GAUSS output is read).

    python -I test_d5_analyze.py -v      (from this directory)
"""
import os
import shutil
import tempfile
import unittest

import sys
sys.path.insert(0, os.path.dirname(os.path.abspath(__file__)))  # -I omits the script directory
import d5_analyze
from d5_lib import (SEED_COLS, SETS, IntegrityError, parse_file, population, signals, clopper_pearson,
                    guard_seed, bit_identical, load_set)


def make_rec(model, seed, **kw):
    """A converged clean-correct START-STABLE-OBSERVED record by default."""
    r = {c: 0 for c in SEED_COLS}
    r.update(model=model, seed=seed, converged=1, iterations=20, maxiter=100, finalErr=1e-5, symValid=1,
             homogCrit=-5.0, bsErr=0.2, pfErr=0.2, bucket=2, status=0, startStable=1, applicable=1,
             outsideEvidence=0, nArms=8, nConverged=8, nValid=8, nClusters=1, dominated=0, critUser=-5.5,
             critBest=-5.49, critGap=0.01, bestSource=9, probeRun=1, probeValid=1, probeNEligible=16,
             probeCrit=-5.49, probeGap=0.01, coefTol=0.05, shareTol=0.001, critTol=0.12, minValid=2,
             cStatus=0, cApplicable=1, cOutsideEvidence=0, cConverged=1, cAtIterCap=0, cResultValid=1,
             cCritValid=1, cHistoryCaution=0, cTailRatio=0.5, cIterFracCaution=0, cIterFrac=0.2, rngCd=1,
             rngMs=1, tData=0.1, tFit=0.2, tLabels=0.0, tCheap=0.0, tMulti=2.0)
    r.update(kw)
    return r


def text(rec, arms=None, ms="START-STABLE-OBSERVED", cd="NO-CAUTION", done=True):
    def f(v):
        return "." if v is None else repr(float(v))
    lines = ["SEED," + ",".join(f(rec[c]) for c in SEED_COLS)]
    for a in range(1, 9):
        arm = (arms or {}).get(a, {})
        vals = [rec["model"], rec["seed"], a, arm.get("converged", rec["converged"]), arm.get("valid", 1),
                arm.get("iterations", rec["iterations"]), arm.get("crit", rec["critUser"]), arm.get("cluster", 1),
                0, 0]
        lines.append("ARM," + ",".join(f(v) for v in vals))
    lines += [f"MSLABEL,{ms}", f"CDLABEL,{cd}"]
    if done:
        lines.append("DONE")
    return "\n".join(lines) + "\n"


class FakeOut:
    """A complete fake out/ tree (every set, both models) with overrides."""

    def __init__(self, overrides=None, det_overrides=None):
        self.dir = tempfile.mkdtemp()
        overrides = overrides or {}
        det_overrides = det_overrides or {}
        a1 = []
        for mode in ("dev", "H1", "H2", "det"):
            os.makedirs(os.path.join(self.dir, mode))
            for q in (0, 1):
                for s in SETS[mode]:
                    key = (q, s)
                    ov = (det_overrides if mode == "det" else overrides).get(key, {})
                    if mode == "det" and key not in det_overrides:
                        ov = overrides.get(key, {})
                    rec = make_rec(q, s, **{k: v for k, v in ov.items() if not k.startswith("_")})
                    with open(os.path.join(self.dir, mode, f"m{q}_s{s}.txt"), "w") as fh:
                        fh.write(text(rec, arms=ov.get("_arms"), ms=ov.get("_ms", "START-STABLE-OBSERVED")))
                    if mode == "H1":
                        a1.append(f"A1ROW,{q},{s},{int(rec['converged'])},{int(rec['iterations'])},{int(rec['bucket'])}")
        with open(os.path.join(self.dir, "a1_console.txt"), "w") as fh:
            fh.write("\n".join(a1) + "\n")

    def run(self):
        return d5_analyze.analyze(self.dir, os.path.join(self.dir, "a1_console.txt"))[0]

    def close(self):
        shutil.rmtree(self.dir)


class TestLib(unittest.TestCase):
    def test_population(self):
        self.assertEqual(population(make_rec(0, 31, converged=0)), "NC")
        self.assertEqual(population(make_rec(0, 31, pfErr=1.5, bsErr=0.3)), "SW")   # SW whatever bsErr
        self.assertEqual(population(make_rec(0, 31, pfErr=1.5, bsErr=2.0)), "SW")
        self.assertEqual(population(make_rec(0, 31, pfErr=0.5, bsErr=2.0)), "UO")
        self.assertEqual(population(make_rec(0, 31, pfErr=1.0, bsErr=1.0)), "CC")   # thresholds are strict
        self.assertEqual(population(make_rec(0, 31, pfErr=None)), "LM")

    def test_clopper_pearson(self):
        lo, hi = clopper_pearson(0, 10)
        self.assertEqual(lo, 0.0)
        self.assertAlmostEqual(hi, 0.3084971, places=6)
        lo, hi = clopper_pearson(5, 10)
        self.assertAlmostEqual(lo, 0.1870860, places=6)
        self.assertAlmostEqual(hi, 0.8129140, places=6)
        self.assertEqual(clopper_pearson(10, 10)[1], 1.0)

    def test_guard(self):
        guard_seed("H1", 31)
        guard_seed("H2", 6200)
        for mode, s in (("H1", 30), ("H1", 201), ("H2", 6201), ("H2", 6250), ("dev", 31), ("det", 32)):
            with self.assertRaises(IntegrityError):
                guard_seed(mode, s)

    def test_signals_strict_edge(self):
        r = make_rec(0, 40, probeGap=0.12)
        r["arms"] = [{"valid": 1, "crit": -5.5}] * 8
        self.assertEqual(signals(r), [])
        r["probeGap"] = 0.1200001
        self.assertEqual(signals(r), ["dominance-probe"])
        r["arms"] = [{"valid": 1, "crit": -5.5}] + [{"valid": 0, "crit": None}] * 6 + [{"valid": 1, "crit": -5.3}]
        self.assertIn("dominance-arm", signals(r))
        r["arms"][7] = {"valid": 0, "crit": -5.3}    # invalid arm is never compared
        self.assertNotIn("dominance-arm", signals(r))
        self.assertIn("probe-failed", signals(make_rec(0, 40, status=8, probeValid=0, probeGap=None) | {"arms": r["arms"]}))


class TestParse(unittest.TestCase):
    def setUp(self):
        self.d = tempfile.mkdtemp()

    def tearDown(self):
        shutil.rmtree(self.d)

    def write(self, body):
        p = os.path.join(self.d, "m0_s31.txt")
        with open(p, "w") as fh:
            fh.write(body)
        return p

    def test_incomplete_rejected(self):
        p = self.write(text(make_rec(0, 31), done=False))
        with self.assertRaises(IntegrityError):
            parse_file(p, "H1", 0, 31)

    def test_wrong_seed_rejected(self):
        p = self.write(text(make_rec(0, 32)))
        with self.assertRaises(IntegrityError):
            parse_file(p, "H1", 0, 31)

    def test_bit_identity_ignores_time_only(self):
        a = parse_file(self.write(text(make_rec(0, 31))), "H1", 0, 31)
        b = parse_file(self.write(text(make_rec(0, 31, tMulti=9.0, tFit=3.0))), "H1", 0, 31)
        self.assertEqual(bit_identical(a, b), [])
        c = parse_file(self.write(text(make_rec(0, 31, critUser=-5.5000000000000009))), "H1", 0, 31)
        self.assertTrue(bit_identical(a, c))
        e = parse_file(self.write(text(make_rec(0, 31), ms="DOMINATED")), "H1", 0, 31)
        self.assertTrue(bit_identical(a, e))

    def test_load_set_guard_on_file_names(self):
        os.makedirs(os.path.join(self.d, "H2"))
        with open(os.path.join(self.d, "H2", "m0_s6300.txt"), "w") as fh:
            fh.write(text(make_rec(0, 6300)))
        with self.assertRaises(IntegrityError):
            load_set(self.d, "H2")


class TestGates(unittest.TestCase):
    def test_all_pass(self):
        f = FakeOut()
        try:
            res = f.run()
        finally:
            f.close()
        self.assertEqual(res["integrity_problems"], [])
        for g in ("G1", "G2", "G3", "G4"):
            self.assertTrue(res["gates"][g]["pass"], g)
        self.assertEqual(res["gates"]["G2"]["models"]["AIDS"]["pooled"]["n"], 370)

    def test_g1_fails_on_one_undetected_sw(self):
        ov = {(1, 6050): dict(pfErr=3.0, bsErr=3.0, bucket=1),                      # undetected
              (1, 6051): dict(pfErr=3.0, bsErr=3.0, bucket=1, startStable=0, status=4, dominated=1,
                              probeGap=2.0, _ms="DOMINATED"),
              (0, 40): dict(pfErr=0.5, bsErr=2.0, bucket=1)}                          # UO, not gated
        f = FakeOut(ov)
        try:
            res = f.run()
        finally:
            f.close()
        g1 = res["gates"]["G1"]
        self.assertFalse(g1["pass"])
        self.assertEqual(g1["blocks"]["H2 QUAIDS"]["SW_undetected_seeds"], [6050])
        self.assertEqual(g1["blocks"]["H2 QUAIDS"]["SW_detected"]["x"], 1)
        self.assertEqual(g1["blocks"]["H2 QUAIDS"]["SW_signal_counts"], {"dominance-probe": 1})
        self.assertTrue(g1["blocks"]["H1 AIDS"]["pass"])
        self.assertEqual(g1["blocks"]["H1 AIDS"]["UO_detected"]["n"], 1)
        self.assertEqual(g1["blocks"]["H1 AIDS"]["bucket_wrong_flagged"], d5_analyze.rate(0, 1))
        self.assertTrue(res["gates"]["G2"]["pass"])      # UO is not in G2

    def test_g2_ceiling_is_inclusive_point_estimate(self):
        # 370 CC AIDS seeds: 37 flagged = 10.0% passes; 38 fails
        flag = dict(startStable=0, status=4, dominated=1, probeGap=0.5, _ms="DOMINATED")
        seeds = list(range(31, 68))                         # 37 H1 seeds
        f = FakeOut({(0, s): flag for s in seeds})
        try:
            res = f.run()
        finally:
            f.close()
        self.assertEqual(res["gates"]["G2"]["models"]["AIDS"]["pooled"]["x"], 37)
        self.assertTrue(res["gates"]["G2"]["models"]["AIDS"]["pass"])
        f = FakeOut({(0, s): flag for s in seeds + [6001]})
        try:
            res = f.run()
        finally:
            f.close()
        self.assertFalse(res["gates"]["G2"]["models"]["AIDS"]["pass"])
        self.assertEqual(res["gates"]["G2"]["models"]["AIDS"]["per_set"]["H2"]["x"], 1)

    def test_g3_and_g4(self):
        nc_ok = dict(converged=0, iterations=100, bucket=0, status=1, cStatus=1, startStable=0, _ms="NOT-CONVERGED")
        nc_bad = dict(converged=0, iterations=100, bucket=0, status=1, cStatus=0, startStable=0, _ms="NOT-CONVERGED")
        f = FakeOut({(0, 33): nc_ok, (1, 34): nc_bad}, det_overrides={(1, 6100): dict(critUser=-5.6)})
        try:
            res = f.run()
        finally:
            f.close()
        self.assertFalse(res["gates"]["G3"]["pass"])
        self.assertEqual(res["gates"]["G3"]["models"]["QUAIDS"]["failures"], [("H1", 34)])
        self.assertEqual(res["gates"]["G3"]["models"]["AIDS"]["n"], 1)
        self.assertFalse(res["gates"]["G4"]["pass"])
        bad = [x for x in res["gates"]["G4"]["reruns"] if not x["identical"]]
        self.assertEqual([(x["model"], x["seed"]) for x in bad], [("QUAIDS", 6100)])

    def test_a1_mismatch_is_integrity(self):
        f = FakeOut()
        try:
            with open(os.path.join(f.dir, "a1_console.txt"), "a") as fh:
                fh.write("A1ROW,0,31,1,21,2\n")                # overrides the iteration count of seed 31
            res = f.run()
        finally:
            f.close()
        self.assertTrue(any("differs from A1" in p for p in res["integrity_problems"]))


if __name__ == "__main__":
    unittest.main()
