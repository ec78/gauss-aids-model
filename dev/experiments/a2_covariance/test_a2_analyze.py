"""Unit tests for the A2 analysis (a2_lib.py, a2_analyze.py) on synthetic
results only (no GAUSS output is read). Protocol v2.3, sections 5, 7.3,
9 and 10.2.

    python -I test_a2_analyze.py -v      (from this directory)

Synthetic replications are built with EXACTLY known coverage: target j of
replication r is covered iff r <= covered_j (the estimate sits at the truth),
otherwise the estimate is 3 SE away (above or below, to test the tails).
"""
import json
import os
import random
import shutil
import sys
import tempfile
import unittest

sys.path.insert(0, os.path.dirname(os.path.abspath(__file__)))  # -I omits the script directory
import a2_analyze as A  # noqa: E402
import a2_lib as L  # noqa: E402

SE = 0.05


def truth(j):
    return 0.01 * j + 0.1


def make_rep(k, r, covered, ok=1, swHC=1, swCR=None, se=SE, wb_ok=1, wb_delta=0.0, below=False, mode="smoke",
             se_override=None, pf=0.01):
    """covered: callable j -> bool (j 1-based). se_override: {j: value}."""
    if swCR is None:
        swCR = 1 if k in L.CLUSTERED else None
    swAvail = swCR if k in L.CLUSTERED else swHC
    rep = {c: 0.0 for c in L.MAIN_COLS}
    rep.update(k=k, r=r, mode=L.MODES[mode], dataSeed=L.seed(mode, 1, k, r), wbSeed=L.seed(mode, 2, k, r),
               catalogueId=L.DESIGNS[k][1], dgpImpl=1, covImpl=1, tobs=L.DESIGNS[k][2], nClust=100 if k == 8 else 0,
               mu=1, ok=ok, status=0 if ok == 1 else 1, selStart=1, nEligible=16, crit=1.0, marginOtherBasin=None,
               nearTie=0, iterations=5, hOk=1, hCrit=1.0, pfErr=pf if ok == 1 else None,
               swAvailHC=swHC if ok == 1 else 0, swAvailCR=(swCR if ok == 1 else 0) if k in L.CLUSTERED else None,
               swAvailable=swAvail if ok == 1 else 0, rngMvp=1, rngCov=1, forcedMvp=0,
               wallData=0.1, wallMvp=1.0, wallCov=0.1)
    rep.update(wbOk=(wb_ok if ok == 1 else None), wbStatus=(0 if wb_ok == 1 else 1) if ok == 1 else 99,
               wbPfErr=0.01, wbRows=rep["tobs"], rngWb=1, forcedWb=0, wallWb=0.5 if ok == 1 else 0)
    tg = []
    for j in range(1, L.NT + 1):
        t = truth(j)
        if ok == 1:
            est = t if covered(j) else (t - 3 * se if below else t + 3 * se)
        else:
            est = None
        s = se if ok == 1 else None
        if se_override and j in se_override and ok == 1:
            s = se_override[j]
        row = {"k": k, "r": r, "j": j, "est": est, "truth": t, "seSwHc": s, "seSwCr": s if k in L.CLUSTERED else None,
               "seNvHc": s, "seNvCr": s if k in L.CLUSTERED else None, "seIg": s, "seH1Hc": s,
               "seH1Cr": s if k in L.CLUSTERED else None,
               "wb": (est + wb_delta) if (ok == 1 and wb_ok == 1) else None}
        tg.append(row)
    return {"rep": rep, "tgt": tg}


def design(k, R, cov_counts, n_ok0=0, n_swoff=0, **kw):
    """cov_counts: list of 90 covered counts (over the available
    replications, which come first); the last n_ok0 replications have ok = 0
    and the n_swoff before them have the binding SW form unavailable."""
    out = []
    n_av = R - n_ok0 - n_swoff
    for r in range(1, R + 1):
        if r > R - n_ok0:
            out.append(make_rep(k, r, lambda j: False, ok=0, **kw))
        elif r > n_av:
            if k in L.CLUSTERED:
                out.append(make_rep(k, r, lambda j: True, swCR=0, **kw))
            else:
                out.append(make_rep(k, r, lambda j: True, swHC=0, **kw))
        else:
            out.append(make_rep(k, r, lambda j, r=r: r <= cov_counts[j - 1], below=(r % 2 == 0), **kw))
    return out


def counts(S, E):
    return [S] * 35 + [E] * 55


class Gates(unittest.TestCase):
    """Protocol 9 in integer counts at R = 1000, all bounds inclusive."""

    def run_k1(self, cov, **kw):
        return A.analyze_design(1, design(1, 1000, cov, **kw))

    def test_exact_known_coverage(self):
        d = self.run_k1(counts(950, 940))
        g = d["gates"]
        self.assertEqual(d["methods"]["SW_HC"]["S"]["sum_covered"], 950 * 35)
        self.assertAlmostEqual(d["methods"]["SW_HC"]["S"]["mean"], 0.95)
        self.assertAlmostEqual(d["methods"]["SW_HC"]["E"]["mean"], 0.94)
        self.assertTrue(g["pass"])
        # tails: half below, half above
        self.assertAlmostEqual(d["methods"]["SW_HC"]["S"]["lower_miss_rate"] + d["methods"]["SW_HC"]["S"]["upper_miss_rate"], 0.05)

    def test_c1_S_boundaries(self):
        # 32550 = 930 * 35 passes, 32549 fails; 33950 passes, 33951 fails
        self.assertTrue(self.run_k1(counts(930, 950))["gates"]["C1_S"])
        c = counts(930, 950); c[0] = 929
        self.assertFalse(self.run_k1(c)["gates"]["C1_S"])
        self.assertTrue(self.run_k1(counts(970, 950))["gates"]["C1_S"])
        c = counts(970, 950); c[0] = 971
        self.assertFalse(self.run_k1(c)["gates"]["C1_S"])

    def test_c1_E_boundaries(self):
        self.assertTrue(self.run_k1(counts(950, 930))["gates"]["C1_E"])       # 51150
        c = counts(950, 930); c[40] = 929
        self.assertFalse(self.run_k1(c)["gates"]["C1_E"])                     # 51149
        self.assertTrue(self.run_k1(counts(950, 970))["gates"]["C1_E"])       # 53350
        c = counts(950, 970); c[40] = 971
        self.assertFalse(self.run_k1(c)["gates"]["C1_E"])                     # 53351

    def test_c2_boundaries(self):
        for val, ok in ((900, True), (899, False), (990, True), (991, False)):
            c = counts(950, 950); c[5] = val
            g = self.run_k1(c)["gates"]
            self.assertEqual(g["C2_S"], ok, val)
            self.assertTrue(g["C1_S"])
            c = counts(950, 950); c[60] = val
            self.assertEqual(self.run_k1(c)["gates"]["C2_E"], ok, val)

    def test_c3_boundaries_20_21(self):
        # 20 unavailable (10 ok = 0, 10 SW off) passes, 21 fails; coverage counted over all R
        d = self.run_k1(counts(950, 950), n_ok0=10, n_swoff=10)
        self.assertEqual(d["gates"]["n_unavailable"], 20)
        self.assertTrue(d["gates"]["C3"])
        d = self.run_k1(counts(950, 950), n_ok0=11, n_swoff=10)
        self.assertEqual(d["gates"]["n_unavailable"], 21)
        self.assertFalse(d["gates"]["C3"])
        self.assertFalse(d["gates"]["pass"])

    def test_missing_is_a_miss(self):
        # 980 available reps cover everything; 20 ok = 0 -> coverage 0.98 exactly
        d = self.run_k1(counts(980, 980), n_ok0=20)
        self.assertEqual(d["methods"]["SW_HC"]["S"]["sum_covered"], 980 * 35)
        self.assertAlmostEqual(d["methods"]["SW_HC"]["S"]["mean"], 0.98)
        self.assertAlmostEqual(d["conditional"]["S"], 1.0)

    def test_target_level_se_miss(self):
        reps = design(1, 1000, counts(950, 950))
        # replication 1 covers everything; its SE of target 3 is 0, of target 40 non-finite
        reps[0] = make_rep(1, 1, lambda j: True, se_override={3: 0.0, 40: float("inf")})
        d = A.analyze_design(1, reps)
        self.assertEqual(d["gates"]["n_unavailable"], 0)          # not in C3
        self.assertEqual(sorted(d["se_miss_list"]), [(1, 3), (1, 40)])
        self.assertEqual(d["targets"][2]["covered"], 949)         # a miss for target 3 only
        self.assertEqual(d["targets"][3]["covered"], 950)

    def test_d22_gates_on_cr(self):
        reps = design(8, 1000, counts(950, 950))
        # 21 replications with HC available but CR not: unavailable for the gate
        for i in range(21):
            reps[i] = make_rep(8, i + 1, lambda j: True, swHC=1, swCR=0)
        d = A.analyze_design(8, reps)
        self.assertEqual(d["gate_method"], "SW_CR")
        self.assertEqual(d["gates"]["n_unavailable"], 21)
        self.assertFalse(d["gates"]["C3"])
        self.assertIn("SW_HC", d["methods"])                      # HC form reported on D22 too

    def test_descriptive_designs_not_gated(self):
        d = A.analyze_design(9, design(9, 50, counts(40, 40)))
        self.assertNotIn("gates", d)

    def test_statistical_known_coverage(self):
        """est = truth + N(0, sd) with SE = sd: coverage ~ 0.95; SE = 0.8 sd:
        coverage ~ 2 Phi(1.568) - 1 = 0.883 and the design fails C1."""
        rnd = random.Random(20261223)
        for scale, lo, hi, passes in ((1.0, 0.94, 0.96, True), (0.8, 0.873, 0.893, False)):
            reps = []
            for r in range(1, 1001):
                x = make_rep(1, r, lambda j: True)
                for t in x["tgt"]:
                    t["est"] = t["truth"] + rnd.gauss(0, SE)
                    for c in ("seSwHc", "seNvHc", "seIg", "seH1Hc"):
                        t[c] = SE * scale
                    t["wb"] = t["est"] + rnd.gauss(0, SE)
                reps.append(x)
            d = A.analyze_design(1, reps)
            m = (d["methods"]["SW_HC"]["S"]["mean"] * 35 + d["methods"]["SW_HC"]["E"]["mean"] * 55) / 90
            self.assertTrue(lo <= m <= hi, (scale, m))
            self.assertEqual(d["gates"]["pass"], passes)
            # WB basic with a correctly scaled bootstrap: close to 0.95
            wbm = d["wb"]["basic"]["S"]["mean"]
            self.assertTrue(0.92 <= wbm <= 0.98, wbm)


class WarpSpeed(unittest.TestCase):
    def test_bookkeeping(self):
        reps = design(1, 1000, counts(950, 950), n_ok0=10)
        for i in range(30):                      # 30 failed WB fits among the ok reps
            reps[i] = make_rep(1, i + 1, lambda j: True, wb_ok=0)
        w = A.warp_speed(reps)
        self.assertEqual(w["n_attempted"], 990)  # ok = 0 replications have no WB fit
        self.assertEqual(w["n_fail"], 30)
        self.assertEqual(w["n_pool"], 960)
        self.assertFalse(w["unreliable"])
        # every WB delta is 0, so the WB intervals have zero width and cover exactly
        # where est == truth (r <= 950); the 30 replications with a failed WB fit
        # (r 1..30, covered) still get intervals from the pooled quantiles
        self.assertEqual(w["basic"]["S"]["sum_covered"], 950 * 35)
        self.assertEqual(w["basic"]["S"]["min_covered"], 950)

    def test_unreliable_boundary(self):
        for nf, unrel in ((50, False), (51, True)):
            reps = design(1, 1000, counts(950, 950))
            for i in range(nf):
                reps[i] = make_rep(1, i + 1, lambda j: True, wb_ok=0)
            self.assertEqual(A.warp_speed(reps)["unreliable"], unrel, nf)

    def test_quantiles_numpy_linear(self):
        import numpy as np
        reps = [make_rep(1, r, lambda j: True, wb_delta=0.001 * r) for r in range(1, 101)]
        w = A.warp_speed(reps)
        d = [0.001 * r for r in range(1, 101)]
        self.assertAlmostEqual(w["quantiles"][0]["q025"], float(np.quantile(d, 0.025)), places=12)
        self.assertAlmostEqual(w["quantiles"][0]["q975"], float(np.quantile(d, 0.975)), places=12)


def pb_entry(k, r, n_ok, B=199, spread=None, skipped=False):
    rows = []
    for b in range(1, B + 1):
        ok = 1 if b <= n_ok else 0
        rows.append({"k": k, "r": r, "b": b, "ok": ok, "status": 0 if ok else 1, "pfErr": 0.01, "nRows": 100,
                     "forced": 0, "rngPb": 1, "wallPb": 0.1,
                     "v": [(truth(j) + (spread(b) if spread else 0.0)) if ok else None for j in range(1, L.NT + 1)]})
    return {"hdr": {}, "rows": rows, "rng": 1, "skipped": skipped}


class PerRepBoot(unittest.TestCase):
    def test_rank_rule(self):
        # B_eff = 199: ranks 5 and 195; B_eff = 190: ceil(4.775) = 5, floor(186.225) = 186
        import math
        self.assertEqual((math.ceil(0.025 * 200), math.floor(0.975 * 200)), (5, 195))
        self.assertEqual((math.ceil(0.025 * 191), math.floor(0.975 * 191)), (5, 186))
        reps = [make_rep(2, 1, lambda j: True)]
        # replicate values truth + (b - 100) * 1e-3: the truth is covered
        e = pb_entry(2, 1, 199, spread=lambda b: (b - 100) * 1e-3)
        out = A.per_rep_boot(2, reps, {(2, 1): e})
        self.assertAlmostEqual(out["coverage"]["S"], 1.0)
        # shift so that the truth is just above rank 195's value: not covered
        e = pb_entry(2, 1, 199, spread=lambda b: (b - 196) * 1e-3 - 1e-9)
        out = A.per_rep_boot(2, reps, {(2, 1): e})
        self.assertAlmostEqual(out["coverage"]["S"], 0.0)

    def test_failures_and_skips(self):
        reps = [make_rep(2, 1, lambda j: True), make_rep(2, 2, lambda j: True), make_rep(2, 3, lambda j: False, ok=0)]
        pb = {(2, 1): pb_entry(2, 1, 189, spread=lambda b: (b - 95) * 1e-3),       # 10 failed: interval
              (2, 2): pb_entry(2, 2, 188, spread=lambda b: (b - 95) * 1e-3),       # 11 failed: no interval
              (2, 3): pb_entry(2, 3, 0, skipped=True)}                             # original ok = 0
        out = A.per_rep_boot(2, reps, pb)
        self.assertEqual(out["n_reps"], 3)
        self.assertEqual(sorted(x["r"] for x in out["no_interval"]), [2, 3])
        self.assertAlmostEqual(out["coverage"]["S"], 1 / 3)
        self.assertIsNotNone(out["median_se_ratio"])
        self.assertIsNotNone(out["median_robust_se_ratio"])


class Verdicts(unittest.TestCase):
    def base(self, all_pass=True, det_ok=True):
        return {"designs": {1: {"integrity": {"rng_all_unchanged": True}}}, "all_binding_pass": all_pass,
                "determinism": {"pass": det_ok}}

    def test_closed_set(self):
        self.assertEqual(A.verdict(self.base(), "conf", False, False, None), "PASS")
        self.assertEqual(A.verdict(self.base(False), "conf", False, False, None), "FAIL")
        self.assertEqual(A.verdict(self.base(), "conf", True, False, None), "STOPPED-INTEGRITY")
        self.assertEqual(A.verdict(self.base(), "conf", False, True, None), "STOPPED-FEASIBILITY")
        self.assertEqual(A.verdict(self.base(), "conf", False, False, "F1 blocking"), "WITHHELD-REVIEW")
        self.assertEqual(A.verdict(self.base(False), "rev", False, False, "x"), "WITHHELD-REVIEW")
        self.assertTrue(A.verdict(self.base(), "dev", False, False, None).startswith("NOT A STUDY RESULT"))
        with self.assertRaises(L.IntegrityError):
            A.verdict(self.base(det_ok=False), "conf", False, False, None)


def block_text(reps, k, r0, r1, mode="smoke"):
    def f(v):
        return "." if v is None else repr(float(v))
    lines = ["HDR," + ",".join(f(v) for v in (L.MODES[mode], k, r0, r1, L.DESIGNS[k][1], 1, 1, 0, 0))]
    for x in reps:
        rp = x["rep"]
        lines.append(f"START,{k},{rp['r']},1")
        lines.append("MAIN," + ",".join(f(rp[c]) for c in L.MAIN_COLS))
        for t in x["tgt"]:
            lines.append("TGT," + ",".join(f(t[c]) for c in L.TGT_COLS))
        lines.append("WB," + ",".join(f(rp[c]) for c in L.WB_COLS))
        lines.append("WBV," + ",".join(f(v) for v in [k, rp["r"]] + [t["wb"] for t in x["tgt"]]))
        lines.append(f"ENDREP,{f(k)},{f(rp['r'])}")
    lines.append("DONE")
    return "\n".join(lines) + "\n"


class FilePipeline(unittest.TestCase):
    """Synthetic smoke-layout files with known coverage through the parser
    and a2_analyze.main (all ten designs, R = 60 via --rmax)."""

    def setUp(self):
        self.d = tempfile.mkdtemp()
        os.makedirs(os.path.join(self.d, "smoke"))
        self.R = 60
        for k in L.DESIGNS:
            reps = design(k, self.R, counts(57, 54), n_ok0=1 if k == 2 else 0)
            for b in range(0, self.R, 50):
                chunk = reps[b:b + 50]
                with open(os.path.join(self.d, "smoke", f"k{k}_b{b // 50 + 1}.txt"), "w", newline="\n") as fh:
                    fh.write(block_text(chunk, k, b + 1, b + len(chunk)))

    def tearDown(self):
        shutil.rmtree(self.d)
        L.r_max_override = None

    def test_end_to_end(self):
        rc = A.main(["--mode", "smoke", "--out", self.d, "--rmax", str(self.R)])
        self.assertEqual(rc, 0)
        with open(os.path.join(self.d, "smoke", "analysis", "results.json")) as fh:
            res = json.load(fh)
        d1 = res["designs"]["1"]
        self.assertEqual(d1["methods"]["SW_HC"]["S"]["sum_covered"], 57 * 35)
        self.assertEqual(d1["methods"]["SW_HC"]["E"]["sum_covered"], 54 * 55)
        self.assertEqual(res["designs"]["2"]["availability"]["n_ok0"], 1)
        # design 2: the ok = 0 replication is a miss for every target (it is r = 60 > 57: covered counts unchanged)
        self.assertEqual(res["designs"]["2"]["methods"]["SW_HC"]["S"]["sum_covered"], 57 * 35)
        self.assertEqual(res["designs"]["8"]["gate_method"], "SW_CR")
        self.assertTrue(res["verdict"].startswith("NOT A STUDY RESULT (smoke)"))
        with open(os.path.join(self.d, "smoke", "analysis", "tables.md")) as fh:
            self.assertIn("## Gates", fh.read())

    def test_incomplete_and_guard(self):
        os.remove(os.path.join(self.d, "smoke", "k3_b2.txt"))
        self.assertEqual(A.main(["--mode", "smoke", "--out", self.d, "--rmax", str(self.R)]), 2)

    def test_bad_seed_refused(self):
        p = os.path.join(self.d, "smoke", "k1_b1.txt")
        with open(p) as fh:
            t = fh.read()
        with open(p, "w", newline="\n") as fh:
            fh.write(t.replace(repr(float(L.seed("smoke", 1, 1, 1))), repr(float(L.seed("smoke", 1, 1, 1) + 1)), 1))
        with self.assertRaises(L.IntegrityError):
            A.analyze(self.d, "smoke", rmax=self.R)

    def test_rmax_refused_outside_smoke(self):
        with self.assertRaises(L.IntegrityError):
            A.analyze(self.d, "conf", rmax=10)

    def test_interim_withholds_coverage(self):
        # dev without --dev-closed writes no coverage
        res = A.analyze(self.d, "smoke", rmax=self.R, with_coverage=False)
        self.assertNotIn("methods", res["designs"][1])
        self.assertNotIn("gates", res["designs"][1])


class Resume(unittest.TestCase):
    """Compared fields (10.2): wall times excluded by name; any other
    difference is reported; the earlier copy is kept."""

    def setUp(self):
        self.d = tempfile.mkdtemp()

    def tearDown(self):
        shutil.rmtree(self.d)

    def test_compare_and_merge(self):
        reps = design(2, 5, counts(5, 5))
        new = os.path.join(self.d, "new.txt")
        with open(new, "w", newline="\n") as fh:
            fh.write(block_text(reps, 2, 1, 5))
        part = os.path.join(self.d, "k2_main_b1.1.txt")
        old = [dict(x, rep=dict(x["rep"], wallMvp=9.5)) for x in reps[:2]]
        t = block_text(old, 2, 1, 5).replace("DONE\n", "")
        with open(part, "w", newline="\n") as fh:
            fh.write(t + "MAIN,partial-unit\n")
        n, diffs = L.compare_partial(part, new)
        self.assertEqual((n, diffs), (2, []))
        L.merge_resume(part, new)
        _, merged = L.parse_block(new, "smoke")
        self.assertEqual([x["rep"]["wallMvp"] for x in merged], [9.5, 9.5, 1.0, 1.0, 1.0])
        # a real difference is caught
        bad = [dict(x, rep=dict(x["rep"], crit=2.0)) for x in reps[:1]]
        with open(part, "w", newline="\n") as fh:
            fh.write(block_text(bad, 2, 1, 5).replace("DONE\n", ""))
        n, diffs = L.compare_partial(part, new)
        self.assertTrue(any(d.startswith("r 1 crit") for d in diffs))

    def test_excluded_columns(self):
        for c in ("wallMvp", "wallWb", "wallCov", "wallPb", "wallData", "hostName", "pid", "timestamp"):
            self.assertTrue(L.excluded(c), c)
        for c in ("ok", "crit", "est", "wbOk", "status"):
            self.assertFalse(L.excluded(c), c)


class SeedRule(unittest.TestCase):
    def test_matches_frozen_table(self):
        """a2_lib.py's seed rule and PB subset equal the frozen seeds.csv."""
        tab = L.seed_table()
        for (blk, k, r, s) in tab:
            mode, kind = {"dev_data": ("dev", 1), "dev_boot": ("dev", 2), "conf_data": ("conf", 1),
                          "conf_wb": ("conf", 2), "conf_pb": ("conf", 3), "rev_data": ("rev", 1),
                          "rev_wb": ("rev", 2), "rev_pb": ("rev", 3)}[blk]
            self.assertEqual(L.seed(mode, kind, k, r), s)
            if kind == 3:
                self.assertTrue(L.pb_allowed(mode, k, r))
        n_pb = sum(1 for k in L.DESIGNS for r in range(1, 1001) if L.pb_allowed("conf", k, r))
        self.assertEqual(n_pb, sum(1 for t in tab if t[0] == "conf_pb"))

    def test_smoke_block_outside_reserved(self):
        for k in L.DESIGNS:
            for kind in (1, 2, 3):
                s = L.seed("smoke", kind, k, 5)
                self.assertTrue(97_000_000 <= s < 98_000_000)
                self.assertNotIn(s, L.RESERVED)


# ------------------------------------------------------------------------------
# Review fixes (INDEPENDENT_REVIEW_P3.md, findings 1-18). Each test was written
# against the reported behaviour first (it failed on cd0c11d) and passes after
# the fix.
# ------------------------------------------------------------------------------
def all_designs_in_memory(mode, R=None):
    """Every design, available replications only, for patched loaders."""
    return {k: design(k, R or L.r_max(mode, k) if mode != "smoke" else 5, counts(1, 1), mode=mode) for k in L.DESIGNS}


class Patched(unittest.TestCase):
    """Patch the loaders so that a study-mode analysis can be run on small
    in-memory data (no GAUSS output, no study seed)."""

    def setUp(self):
        self.d = tempfile.mkdtemp()
        self.saved = (L.load_main, L.load_pb, A.determinism)

    def tearDown(self):
        L.load_main, L.load_pb, A.determinism = self.saved
        shutil.rmtree(self.d)
        L.r_max_override = None

    def patch(self, mode, det_pass=True, pb=None):
        data = {k: design(k, 3, counts(1, 1), mode=mode) for k in L.DESIGNS}
        L.load_main = lambda out, m, designs=None, require_complete=True: data
        L.load_pb = lambda out, m, require_complete=False: (pb or {})
        A.determinism = lambda out, m="conf": {"n_reruns": 12, "pass": det_pass,
                                               "differences": [] if det_pass else ["k 4 r 1 crit: 1 vs 2"]}
        return data


class Finding01DesignsSmokeOnly(Patched):
    def test_designs_refused_outside_smoke(self):
        # complete, passing-integrity study data are present; a subset must
        # still be refused rather than labelled (cd0c11d returned FAIL)
        for mode in ("dev", "conf", "rev"):
            self.patch(mode)
            with self.assertRaises(L.IntegrityError, msg=mode):
                A.analyze(self.d, mode, designs=[1], det=(mode != "dev"))
        self.assertEqual(A.main(["--mode", "conf", "--out", self.d, "--designs", "1", "--det"]), 2)
        self.patch("smoke")
        self.assertIn(1, A.analyze(self.d, "smoke", designs=[1], with_coverage=False)["designs"])


class Finding05IntegrityRecorded(Patched):
    def test_i1_failure_recorded_once_then_blocks(self):
        self.patch("conf", det_pass=False)
        with self.assertRaises(L.IntegrityError) as cm:
            A.analyze(self.d, "conf", with_coverage=False, det=True)
        self.assertIn("integrity failure 1 recorded", str(cm.exception))
        rows = L.read_integrity(self.d, "conf")
        self.assertEqual([(r["n"], r["state"], r["part"], r["k"], r["unit"]) for r in rows], [("1", "open", "analysis", "4", "I1")])
        # a second analysis meets the open entry and adds nothing
        with self.assertRaises(L.IntegrityError) as cm:
            A.analyze(self.d, "conf", with_coverage=False, det=True)
        self.assertIn("open integrity failure", str(cm.exception))
        self.assertEqual(len(L.read_integrity(self.d, "conf")), 1)

    def test_det_failures_count_in_the_run(self):
        n = L.record_integrity(self.d, "det", "main", 1, "r1", "seed guard")
        self.assertEqual(n, 1)
        self.assertEqual(L.record_integrity(self.d, "detrev", "main", 1, "r1", "x"), 1)
        self.assertEqual(len(L.read_integrity(self.d, "conf")), 1)     # det -> conf
        self.assertEqual(len(L.read_integrity(self.d, "det")), 1)      # read through the same file
        self.assertEqual(len(L.read_integrity(self.d, "rev")), 1)      # detrev -> rev
        self.assertTrue(L.read_integrity(self.d, "conf")[0]["reason"].startswith("[det] "))

    def test_two_failures_give_stopped_integrity(self):
        self.patch("conf")
        L.record_integrity(self.d, "conf", "manifest", 0, "-", "pre-run manifest mismatch")
        rows = L.read_integrity(self.d, "conf")
        rows[0]["state"] = "retired"
        import csv
        with open(os.path.join(self.d, "conf", "integrity.csv"), "w", newline="") as fh:
            w = csv.DictWriter(fh, fieldnames=list(rows[0]))
            w.writeheader()
            w.writerows(rows)
        L.record_integrity(self.d, "det", "main", 1, "r500", "seed guard")
        res = A.analyze(self.d, "conf", with_coverage=False, det=True)
        self.assertEqual(res["verdict"], "STOPPED-INTEGRITY")


class Finding06DetRev(unittest.TestCase):
    def test_detrev_seeds_are_the_revision_seeds(self):
        tab = L.seed_table()
        for k in L.DESIGNS:
            for r in L.det_reps(k):
                for kind in (1, 2):
                    self.assertEqual(L.seed("detrev", kind, k, r), L.seed("rev", kind, k, r))
                self.assertTrue(L.rep_allowed("detrev", k, r))
                L.check_seeds_in_table("x", "detrev", k, r, data=L.seed("detrev", 1, k, r), wb=L.seed("detrev", 2, k, r))
                self.assertIn(("rev_data", k, r, L.seed("detrev", 1, k, r)), tab)
        self.assertFalse(L.rep_allowed("detrev", 1, 2))
        self.assertEqual(L.DET_OF, {"conf": "det", "rev": "detrev"})

    def test_determinism_compares_against_the_analysed_mode(self):
        d = tempfile.mkdtemp()
        saved = L.load_main
        try:
            files = {}
            for mode in ("rev", "detrev", "conf", "det"):
                x = make_rep(1, 1, lambda j: True, mode=mode)
                p = os.path.join(d, f"{mode}.txt")
                with open(p, "w", newline="\n") as fh:
                    fh.write(block_text([x], 1, 1, 1, mode=mode))
                files[mode] = {1: L.parse_block(p, mode)[1]}
            L.load_main = lambda out, mode, **kw: files[mode]
            self.assertTrue(A.determinism(d, "rev")["pass"])
            x = make_rep(1, 1, lambda j: True, mode="detrev")
            x["rep"]["crit"] = 7.0
            p = os.path.join(d, "detrev_bad.txt")
            with open(p, "w", newline="\n") as fh:
                fh.write(block_text([x], 1, 1, 1, mode="detrev"))
            files["detrev"] = {1: L.parse_block(p, "detrev")[1]}
            r = A.determinism(d, "rev")
            self.assertFalse(r["pass"])
            self.assertTrue(any("crit" in s for s in r["differences"]))
            self.assertTrue(A.determinism(d, "conf")["pass"])     # conf is checked against det, not detrev
        finally:
            L.load_main = saved
            shutil.rmtree(d)


class Finding07RunOrder(unittest.TestCase):
    def setUp(self):
        self.d = tempfile.mkdtemp()
        os.makedirs(os.path.join(self.d, "conf", "pb"))

    def tearDown(self):
        shutil.rmtree(self.d)

    def done(self, *parts):
        with open(os.path.join(self.d, "conf", *parts), "w") as fh:
            fh.write("HDR,x\nDONE\n")

    def test_order(self):
        oc = L.order_check
        self.assertIsNone(oc("conf", self.d, "main", 1, "b1"))
        self.assertIn("before blocks [1]", oc("conf", self.d, "main", 1, "b2"))
        self.assertIn("design 2 before designs [1]", oc("conf", self.d, "main", 2, "b1"))
        self.assertIn("before its main loop", oc("conf", self.d, "pb", 1, "r1"))
        for b in range(1, 21):
            self.done(f"k1_b{b}.txt")
        self.assertIsNone(oc("conf", self.d, "pb", 1, "r1"))
        self.assertIn("before PB r [1]", oc("conf", self.d, "pb", 1, "r2"))
        # main of k 2 needs k 1's PB (r 1..25) too
        self.assertIn("design 2 before designs [1]", oc("conf", self.d, "main", 2, "b1"))
        for r in range(1, 26):
            self.done("pb", f"k1_r{r}.txt")
        self.assertIsNone(oc("conf", self.d, "main", 2, "b1"))
        self.assertIn("I1 reruns come after the whole conf run", oc("det", self.d, "main", 1, "r1"))
        self.assertIsNone(oc("smoke", self.d, "main", 5, "b1"))
        self.assertIsNone(oc("dev", self.d, "pb", 2, "r3"))


class Finding08RuntimeCap(unittest.TestCase):
    def test_elapsed_wall_and_cap(self):
        d = tempfile.mkdtemp()
        try:
            os.makedirs(os.path.join(d, "conf"))
            with open(os.path.join(d, "conf", "budget.json"), "w") as fh:
                json.dump({"cumulativeSeconds": 3600.0, "firstJob": "2027-01-02T08:00:00.1234567-05:00",
                           "lastJobEnd": "2027-01-05T10:30:00.7654321-05:00"}, fh)
            rc = A.runtime_cap(d, "conf")
            self.assertAlmostEqual(rc["elapsed_wall_hours"], 74.5, places=3)
            self.assertAlmostEqual(rc["summed_job_hours"], 1.0)
            self.assertTrue(rc["over_cap"])
            self.assertEqual(A.runtime_cap(d, "det")["elapsed_wall_hours"], rc["elapsed_wall_hours"])  # det shares the run's budget
            md = A.tables_md({"mode": "conf", "verdict": "FAIL", "coverage_reported": False, "designs": {},
                              "integrity_log": [], "runtime_cap": rc, "interim_projection_rule": A.INTERIM_RULE})
            self.assertIn("over the cap: True", md)
            self.assertIn("41.5 h", md)
        finally:
            shutil.rmtree(d)


class Finding09MissingPB(unittest.TestCase):
    def test_every_pb_replication_needs_a_file(self):
        d = tempfile.mkdtemp()
        try:
            os.makedirs(os.path.join(d, "conf", "pb"))
            sub = L.pb_subset("conf")
            self.assertEqual(len(sub), 225)
            for k, r in sub[:-1]:
                L.write_pb_skip(os.path.join(d, "conf", "pb", f"k{k}_r{r}.txt"), "conf", k, r, 199)
            self.assertEqual(len(L.load_pb(d, "conf")), 224)                # unchecked read
            with self.assertRaises(L.IntegrityError):
                L.load_pb(d, "conf", require_complete=True)
            k, r = sub[-1]
            L.write_pb_skip(os.path.join(d, "conf", "pb", f"k{k}_r{r}.txt"), "conf", k, r, 199)
            self.assertEqual(len(L.load_pb(d, "conf", require_complete=True)), 225)
        finally:
            shutil.rmtree(d)

    def test_analysis_requires_complete_pb_in_study_modes(self):
        seen = {}
        saved = (L.load_main, L.load_pb, A.determinism)
        d = tempfile.mkdtemp()
        try:
            L.load_main = lambda out, m, designs=None, require_complete=True: {}

            def lp(out, m, require_complete=False):
                seen[m] = require_complete
                return {}
            L.load_pb = lp
            A.determinism = lambda out, m="conf": {"n_reruns": 0, "pass": True, "differences": []}
            for m in ("dev", "conf", "rev"):
                A.analyze(d, m, with_coverage=(m != "dev"), det=(m != "dev"))
            self.assertEqual(seen, {"dev": True, "conf": True, "rev": True})
        finally:
            L.load_main, L.load_pb, A.determinism = saved
            shutil.rmtree(d)


class Finding10PBRng(unittest.TestCase):
    def test_pb_rng_enters_the_integrity_gate(self):
        base = {"designs": {2: {"integrity": {"rng_all_unchanged": True}, "pb": {"rng_all_unchanged": False}}},
                "all_binding_pass": True, "determinism": {"pass": True}}
        with self.assertRaises(L.IntegrityError):
            A.verdict(base, "conf", False, False, None)
        self.assertEqual(A.integrity_problems(base)[0][0], 2)
        base["designs"][2]["pb"]["rng_all_unchanged"] = True
        self.assertEqual(A.verdict(base, "conf", False, False, None), "PASS")

    def test_per_replicate_rng_flag(self):
        reps = [make_rep(2, 1, lambda j: True)]
        e = pb_entry(2, 1, 199, spread=lambda b: (b - 100) * 1e-3)
        self.assertTrue(A.per_rep_boot(2, reps, {(2, 1): e})["rng_all_unchanged"])
        e["rows"][3]["rngPb"] = 0          # an earlier process of a continued job
        self.assertFalse(A.per_rep_boot(2, reps, {(2, 1): e})["rng_all_unchanged"])

    def test_merge_ands_every_segment_rng_line(self):
        d = tempfile.mkdtemp()
        try:
            hdr = "HDR," + ",".join(str(v) for v in (0, 2, 1, 3, L.seed("smoke", 3, 2, 1), 6, 1, 1, 0))

            def pb(b):
                return "PB," + ",".join(["2", "1", str(b), "1", "0", "0.01", "100", "0", "1", "0.1"] + ["0.5"] * 90)
            s0 = os.path.join(d, "k2_pb_r1.s0.txt")
            s1 = os.path.join(d, "k2_pb_r1.s1.txt")
            s2 = os.path.join(d, "k2_pb_r1.s2.txt")
            with open(s0, "w") as fh:
                fh.write(hdr + "\n" + pb(1) + "\nRNG,0\nDONE\n")       # (an RNG line from a finished process)
            with open(s1, "w") as fh:
                fh.write(hdr.replace(",1,0", ",2,0") + "\n" + pb(2) + "\nRNG,1\nDONE\n")
            with open(s2, "w") as fh:
                fh.write(hdr.replace(",1,0", ",3,0") + "\n" + pb(3) + "\nRNG,1\nDONE\n")
            out = os.path.join(d, "k2_r1.txt")
            L.merge_segments(out, [s0, s1, s2])
            _, rows, rng, _, _ = L.parse_pb(out, "smoke")
            self.assertEqual((len(rows), rng), (3, 0))
        finally:
            shutil.rmtree(d)


class Finding03CovImpl(unittest.TestCase):
    def test_cov_impl_check(self):
        d = tempfile.mkdtemp()
        try:
            with open(os.path.join(os.path.dirname(os.path.abspath(__file__)), "a2_interfaces.src"), encoding="utf-8") as fh:
                src = fh.read()
            real = "proc (1) = _a2CovImpl();\n    retp(1);"
            self.assertIn(real, src)      # P2 is swapped in (SWAP_IN.md)
            cases = {"standin": (src.replace(real, "proc (1) = _a2CovImpl();\n    retp(0);    /* A2_STANDIN */"), "markers"),
                     "half": (src.replace(real, "proc (1) = _a2CovImpl();\n    retp(0);"), "returns 0"),
                     "done": (src, None)}
            for name, (text, want) in cases.items():
                p = os.path.join(d, name + ".src")
                with open(p, "w", encoding="utf-8") as fh:
                    fh.write(text)
                why = L.cov_impl_check(p)
                if want is None:
                    self.assertIsNone(why, name)
                else:
                    self.assertIn(want, why, name)
        finally:
            shutil.rmtree(d)


class Finding11DevClosed(unittest.TestCase):
    def test_dev_closed(self):
        d = tempfile.mkdtemp()
        try:
            os.makedirs(os.path.join(d, "dev", "pb"))
            self.assertEqual(len(L.dev_closed(d)), 11)          # 10 main loops + PB k 2
            for k in L.DESIGNS:
                with open(os.path.join(d, "dev", f"k{k}_b1.txt"), "w") as fh:
                    fh.write("HDR\nDONE\n")
            for r in range(1, 6):
                with open(os.path.join(d, "dev", "pb", f"k2_r{r}.txt"), "w") as fh:
                    fh.write("HDR\nDONE\n")
            self.assertEqual(L.dev_closed(d), [])
            L.record_integrity(d, "dev", "main", 3, "b1", "x")
            self.assertEqual(L.dev_closed(d), ["dev integrity failure 1 is open"])
        finally:
            shutil.rmtree(d)


class Nit14CsvExport(FilePipeline):
    def test_export(self):
        L.r_max_override = self.R
        dest = os.path.join(self.d, "csv")
        A.export_csv(self.d, "smoke", dest)
        import csv
        with open(os.path.join(dest, "k1_reps.csv"), encoding="utf-8") as fh:
            rows = list(csv.reader(fh))
        self.assertEqual(len(rows), 1 + self.R)
        hdr = rows[0]
        self.assertEqual(len(hdr), len(L.MAIN_COLS) + len(L.WB_COLS) - 2 + 90 * 10)
        self.assertEqual(hdr[:2], ["k", "r"])
        self.assertIn("seSwHc_90", hdr)
        self.assertIn("wb_1", hdr)
        self.assertEqual(float(rows[3][hdr.index("truth_7")]), truth(7))


class Nit16Interim(unittest.TestCase):
    def test_interim_prints_availability_and_runtime_only(self):
        d = tempfile.mkdtemp()
        try:
            os.makedirs(os.path.join(d, "conf"))
            reps = design(1, 50, counts(1, 1), mode="conf")
            with open(os.path.join(d, "conf", "k1_b1.txt"), "w", newline="\n") as fh:
                fh.write(block_text(reps, 1, 1, 50, mode="conf"))
            with open(os.path.join(d, "conf", "runlog.csv"), "w") as fh:
                fh.write("part,k,unit,segment,kind,result,seconds\nmain,1,b1,0,job,DONE,615\n")
            r = A.interim(d, "conf")
            self.assertEqual(sorted(r["availability_counts"]), ["n_abort", "n_timeout", "n_unavailable"])
            self.assertAlmostEqual(r["projected_total_hours"], 41.5)
            self.assertTrue(r["feasible"])
            self.assertNotIn("coverage", json.dumps(r).replace("no coverage", ""))
            self.assertNotIn("wrong_basin", json.dumps(r))
        finally:
            shutil.rmtree(d)


class Nit18StopDetail(unittest.TestCase):
    def test_detail(self):
        d = tempfile.mkdtemp()
        try:
            x = make_rep(2, 1, lambda j: True)
            full = block_text([x], 2, 1, 5).replace("DONE\n", "")
            cases = {"mvp": full + "START,2,2,1\n",
                     "cov": full + "START,2,2,1\nMARK,2,2,3\n",
                     "wb": full + "START,2,2,1\nMARK,2,2,3\n" + block_text([make_rep(2, 2, lambda j: True)], 2, 1, 5)
                     .split("\n", 1)[1].split("WB,")[0].replace("START,2,2,1\n", "") + "START,2,2,2\n"}
            for want, text in cases.items():
                p = os.path.join(d, want + ".txt")
                with open(p, "w", newline="\n") as fh:
                    fh.write(text)
                self.assertEqual(L.stop_detail(p), want)
                self.assertEqual(L.stop_point(p)[2], 1)
            # MARK lines are dropped by the parser (whole units unaffected)
            p = os.path.join(d, "blk.txt")
            with open(p, "w", newline="\n") as fh:
                fh.write(block_text([x], 2, 1, 1).replace("START,2,1,1\n", "START,2,1,1\nMARK,2,1,3\n"))
            self.assertEqual(len(L.parse_block(p, "smoke")[1]), 1)
        finally:
            shutil.rmtree(d)


if __name__ == "__main__":
    unittest.main()
