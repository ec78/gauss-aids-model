"""Fixtures for b2_budget.py (design arithmetic only; no GAUSS).

    python -I test_b2_budget.py
"""

import csv
import math
import os
import sys
import unittest

sys.path.insert(0, os.path.dirname(os.path.abspath(__file__)))
import b2_budget as bb  # noqa: E402

B1 = os.path.join(bb.HERE, "..", "tvp_boundary_inference_b1")


class Reconcile(unittest.TestCase):
    def test_b1_projection_reconciles_exactly(self):
        r = bb.b1_reconcile()
        self.assertTrue(r["exact"], r)
        self.assertEqual(r["mine"]["optimized_fits"], 1797)
        self.assertAlmostEqual(r["mine"]["total_mean_min"], 57.647928571428565, places=12)

    def test_unit_costs_match_hand_sums(self):
        c = bb.b1_costs()
        # jobs.csv replicate walls, summed by hand
        self.assertAlmostEqual(c["G_mean"], (7.11 + 7.21 + 7.17 + 7.31 + 8.66 + 8.54 + 7.12) / 7, places=12)
        self.assertAlmostEqual(c["Gam_mean"], (10.55 + 8.52 + 10.44 + 11.04 + 10.26 + 8.39 + 8.98) / 7, places=12)
        self.assertEqual(c["G_max"], 8.66)
        self.assertEqual(c["Gam_max"], 11.04)
        self.assertEqual(c["n_fits"], 69)
        self.assertEqual(c["n_jobs"], 16)
        # 07:38:45 -> 07:41:52 in run_log.txt
        self.assertEqual(c["measurement_elapsed_s"], 187.0)
        self.assertAlmostEqual(c["driver_per_job_s"], (187.0 - c["job_wall_sum_s"]) / 16, places=12)
        self.assertAlmostEqual(c["replay_per_dataset_s"], 1.29 / 14, places=12)

    def test_anchor_costs(self):
        a = bb.q0_anchor_costs()
        self.assertEqual(a["n"], 3)
        self.assertAlmostEqual(a["K_fit_mean"], (514.21 + 643.27 + 491.04) / 3, places=9)
        self.assertEqual(a["K_fit_max"], 643.27)


class FitFormula(unittest.TestCase):
    def enumerate_fits(self, p):
        """Independent count: build every arm explicitly, 3 starts each."""
        arms = []
        for d in range(p["D"]):
            for r in range(1, p["R"] + 1):
                arms.append("G-outer-U")
                if p["WG"]:
                    arms.append("G-warp-U")
                for lvl in range(p["L"]):
                    arms += ["Gam-outer-N", "Gam-outer-U", "Gam-warp-N", "Gam-warp-U"]
                    if r <= p["S1"]:
                        arms.append("Gam-floor-N")
        for i in range(p["NCRN"]):
            arms += ["crn-G-U", "crn-Gam-N", "crn-Gam-U"]
        if p["M"] > 1:
            for i in range(bb.N_EQ):
                arms += ["eq-G-U", "eq-Gam-N", "eq-Gam-U"]
        arms += ["K-obs-N", "K-obs-U", "K-floor-N"]
        for i in range(p["KR"]):
            arms += ["K-G-U", "K-Gam-N", "K-Gam-U"]
        return 3 * len(arms)

    def test_every_plan(self):
        for k, p in bb.PLANS.items():
            with self.subTest(plan=k):
                self.assertEqual(bb.fit_counts(p)["total"], self.enumerate_fits(p))

    def test_recommended_numbers(self):
        f = bb.fit_counts(bb.PLANS["B"])
        self.assertEqual((f["E_total"], f["K_total"], f["total"]), (6390, 18, 6408))

    def test_projection_hand_formula_plan_b(self):
        c, a, p = bb.b1_costs(), bb.q0_anchor_costs(), bb.PLANS["B"]
        pr = bb.projection(p, c, a)
        rep = (400 + 10) * c["G_mean"] + (800 + 10) * c["Gam_mean"] + 100 * 3 * c["Nfit_mean"]
        e = rep + 4 * c["setup_s"] + (400 + 800 + 20) * c["replay_per_dataset_s"]
        jobs = 410 + 810 + 4 + 2
        self.assertAlmostEqual(pr["mean"]["E_job_wall_s"], e, places=6)
        self.assertEqual(pr["mean"]["E_jobs"], jobs)
        self.assertAlmostEqual(pr["mean"]["E_driver_s"], jobs * c["driver_per_job_s"], places=6)
        self.assertAlmostEqual(pr["mean"]["K_wall_s"], 18 * a["K_fit_mean"], places=6)
        self.assertEqual(pr["K_cap_worst_s"], 18 * 15 * 60)

    def test_batching_only_removes_overhead(self):
        b, b10 = bb.projection(bb.PLANS["B"]), bb.projection(bb.PLANS["B10"])
        self.assertLess(b10["mean"]["E_total_s"], b["mean"]["E_total_s"])
        self.assertEqual(b10["mean"]["K_wall_s"], b["mean"]["K_wall_s"])


class Seeds(unittest.TestCase):
    def prior_seeds(self):
        s = set()
        for name in ("seeds.csv", "seeds_smoke.csv"):
            with open(os.path.join(B1, name), newline="", encoding="utf-8-sig") as fh:
                for r in csv.DictReader(fh):
                    s.add(int(r["state_seed"]))
                    s.add(int(r["obs_seed"]))
        return s

    def test_unique_decodable_disjoint(self):
        rows = bb.seed_table(bb.PLANS["C"])
        seen = []
        for r in rows:
            for code, name in bb.STREAMS.items():
                v = r[name]
                cell = 1 if r["cell"] == "E" else 2
                self.assertEqual(bb.decode(v), (cell, r["slot"], r["hyp"], code, r["r"]))
                seen.append(v)
        self.assertEqual(len(seen), len(set(seen)))
        self.assertTrue(all(v < 2 ** 31 - 1 for v in seen))
        self.assertFalse(set(seen) & self.prior_seeds())
        self.assertTrue(min(seen) > 100_000)  # Phase C/Q0/B1/example seeds are all below this

    def test_stream_separation(self):
        r = bb.seed_table(bb.PLANS["B"])[0]
        self.assertEqual(len({r[n] for n in bb.STREAMS.values()}), len(bb.STREAMS))

    def test_out_of_range(self):
        for args in ((0, 1, 1, 1, 1), (1, 1, 3, 1, 1), (1, 1, 1, 6, 1), (1, 1, 1, 1, 1000), (1, 10, 1, 1, 1)):
            with self.assertRaises(ValueError):
                bb.seed(*args)

    def test_plan_table_size(self):
        p = bb.PLANS["B"]
        self.assertEqual(len(bb.seed_table(p)), p["D"] * 2 * p["R"] + 2 * p["KR"])


class MonteCarlo(unittest.TestCase):
    def test_clopper_pearson_known_values(self):
        lo, hi = bb.clopper_pearson(0, 10)
        self.assertEqual(lo, 0.0)
        self.assertAlmostEqual(hi, 1 - 0.025 ** (1 / 10), places=9)
        lo, hi = bb.clopper_pearson(10, 10)
        self.assertAlmostEqual(lo, 0.025 ** (1 / 10), places=9)
        lo, hi = bb.clopper_pearson(5, 10)
        self.assertAlmostEqual(lo, 0.187086, places=5)
        self.assertAlmostEqual(hi, 0.812914, places=5)

    def test_recommended_oc(self):
        oc = bb.advance_oc(400, 0.05, (0.05, 0.10))["p_pass"]
        self.assertGreaterEqual(oc[0.05], 0.90)
        self.assertLessEqual(oc[0.10], 0.05)

    def test_minimal_plan_cannot_discriminate(self):
        # R_pool = 100 passes a size of 0.01 more often than nominal 0.05
        oc = bb.advance_oc(100, 0.05, (0.01, 0.05))["p_pass"]
        self.assertGreater(oc[0.01], oc[0.05])

    def test_pmf_sums_to_one(self):
        self.assertAlmostEqual(sum(bb._binom_pmf(400, 0.05)), 1.0, places=12)


if __name__ == "__main__":
    res = unittest.main(exit=False, verbosity=1).result
    n = res.testsRun
    bad = len(res.failures) + len(res.errors)
    print(f"ALL {n} CHECKS PASSED" if bad == 0 else f"{bad} CHECKS FAILED")
    sys.exit(0 if bad == 0 else 1)
