"""Unit tests for dc2_analyze.py on synthetic cell CSVs with known rates
(protocol section 11.3 step 4).

    python -I test_dc2_analyze.py
"""

import io
import os
import shutil
import sys
import tempfile
import unittest
from contextlib import redirect_stdout

sys.path.insert(0, os.path.dirname(os.path.abspath(__file__)))
import dc2_analyze as A  # noqa: E402
import pandas as pd  # noqa: E402

from scipy import stats  # noqa: E402


def make_rows(c, n_rej=None, n_unav=0, reasons=("NC-IV",), r_count=None, seed_fn=None, p_rej=0.001, p_acc=0.5,
              v2_same=True, sec=0.01):
    """Rows for cell c: the first n_unav replications unavailable (all
    variants), then n_rej rejections at every level, the rest p_acc."""
    blk, m, ti, il, k = A.cell_info(c)
    R = r_count if r_count is not None else A.cell_r(c)
    T = 100 if blk == 2 else (250, 1000, 3000)[ti - 1]
    rows = []
    for r in range(1, R + 1):
        seed = seed_fn(c, r) if seed_fn else A.SEED_BASE + 10_000 * c + r
        un = r <= n_unav
        rej = (not un) and (r - n_unav) <= (n_rej or 0)
        p = "NA" if un else (repr(p_rej) if rej else repr(p_acc))
        st = "NA" if un else ("20.5" if rej else "3.1")
        av = "0" if un else "1"
        rs = reasons[(r - 1) % len(reasons)] if un else "OK"
        v2st = st if v2_same or un else "3.2"
        rows.append([str(c), str(seed), str(r), str(m), str(T), str(il), "2250", "0" if blk != 3 else "0.1",
                     "1" if blk != 3 else str(A.RHO_MULT[k - 1]), "1", "3", "1e-05", "1",
                     st, p, av, rs, st, p, av, rs, "1", "3", "1", av, "1", "3", "1e-05", "1",
                     v2st, p, av, rs.replace("NC-IV", "NC-AUX"), "2000.5", "1900.2", "0.4", str(sec), str(sec), str(sec)])
    return rows


def write_cell(out, c, rows, sub="cells"):
    d = os.path.join(out, sub)
    os.makedirs(d, exist_ok=True)
    with open(os.path.join(d, f"c{c:03d}.csv"), "w", newline="") as fh:
        fh.write(",".join(A.COLUMNS) + "\n")
        for row in rows:
            fh.write(",".join(row) + "\n")


def harness_line(c, rows, viol=0, v1rel="1e-15", aux="0", la="NA"):
    return (f"HARNESS mode=1 cell={c} rows={rows} gidViolations={viol} v1HandRelMax={v1rel} auxMismatchMax={aux} "
            f"laV1V2RelMax={la} replayHomogVMaxAbs=0 replayBestVMaxAbs=0 sec=1 DONE\n")


class Base(unittest.TestCase):
    def setUp(self):
        self.tmp = tempfile.mkdtemp()
        self.out = os.path.join(self.tmp, "out")
        os.makedirs(self.out)

    def tearDown(self):
        shutil.rmtree(self.tmp, ignore_errors=True)

    def log(self, text):
        with open(os.path.join(self.out, "run_log.txt"), "a") as fh:
            fh.write(text)


class TestCP(unittest.TestCase):
    def test_edge_zero(self):
        lo, hi = A.cp_interval(0, 2000)
        self.assertEqual(lo, 0.0)
        self.assertAlmostEqual(hi, 1 - 0.025 ** (1 / 2000), places=12)

    def test_edge_all(self):
        lo, hi = A.cp_interval(2000, 2000)
        self.assertEqual(hi, 1.0)
        self.assertAlmostEqual(lo, 0.025 ** (1 / 2000), places=12)

    def test_interior_matches_beta(self):
        lo, hi = A.cp_interval(100, 2000)
        self.assertAlmostEqual(lo, stats.beta.ppf(.025, 100, 1901), places=14)
        self.assertAlmostEqual(hi, stats.beta.ppf(.975, 101, 1900), places=14)
        self.assertLess(lo, .05)
        self.assertGreater(hi, .05)

    def test_n_zero(self):
        lo, hi = A.cp_interval(0, 0)
        self.assertTrue(lo != lo and hi != hi)

    def test_band_thresholds_section_8_1(self):
        # a cell fails only with a point estimate >= 164/2000 or <= 45/2000
        def label(x):
            lo, hi = A.cp_interval(x, 2000)
            return A.band_label(lo, hi, True)[0]
        self.assertEqual(label(163), "pass")
        self.assertEqual(label(164), "fail")
        self.assertEqual(label(46), "pass")
        self.assertEqual(label(45), "fail")
        self.assertEqual(A.band_label(.04, .06, True), ("pass", True))
        self.assertEqual(A.band_label(.02, .06, True), ("pass", False))
        self.assertEqual(A.band_label(.04, .06, False), ("not assessable", False))


class TestCells(unittest.TestCase):
    def test_layout(self):
        cells = A.all_cells()
        self.assertEqual(len(cells), 219)
        self.assertEqual(sum(A.cell_r(c) for c in cells), 258000)
        self.assertEqual(A.cell_info(101), (1, 1, 1, 1, 0))
        self.assertEqual(A.cell_info(136), (1, 3, 3, 4, 0))
        self.assertEqual(A.cell_info(143), (2, 3, 0, 1, 0))
        self.assertEqual(A.cell_info(380), (3, 3, 3, 4, 5))
        for c in cells:
            blk, m, ti, il, k = A.cell_info(c)
            if blk == 1:
                self.assertEqual(A.size_cell(m, ti, il), c)
            if blk == 3:
                self.assertEqual(A.power_cell(m, ti, il, k), c)
        self.assertEqual(sum(A.gated(c) for c in cells), 18)


class TestRates(Base):
    def test_known_rates_and_bounds(self):
        # 2000 reps: 40 unavailable, 98 rejections among 1960 available
        write_cell(self.out, 101, make_rows(101, n_rej=98, n_unav=40, reasons=("NC-IV", "NO-SYM")))
        self.log(harness_line(101, 2000))
        cells = A.load_cells(self.out)
        per, gsize = A.summarise(cells, A.parse_run_log(os.path.join(self.out, "run_log.txt")))
        s = per[101]["V1"]
        self.assertEqual(s["available"], 1960)
        self.assertEqual(s["unavailable"], 40)
        self.assertEqual(s["reasons"]["NC-IV"], 20)
        self.assertEqual(s["reasons"]["NO-SYM"], 20)
        for lev in ("1", "5", "10"):
            self.assertEqual(s["rej" + lev], 98)
            self.assertAlmostEqual(s["rate" + lev], 98 / 1960)
            self.assertAlmostEqual(s["boundLo" + lev], 98 / 2000)
            self.assertAlmostEqual(s["boundHi" + lev], 138 / 2000)
        self.assertEqual(s["cp5"], list(A.cp_interval(98, 1960)))
        self.assertEqual(s["label"], "pass")
        self.assertTrue(s["assessable"])
        self.assertTrue(per[101]["gidOk"])
        self.assertEqual(per[101]["V2"]["reasons"]["NC-AUX"], 20)

    def test_gauss_denormal_token_is_a_tiny_positive_p(self):
        # GAUSS prints a denormal p (0 < p < 2.2e-308) as "+DEN" (found in
        # pV3 at the final analysis): read as a rejection at every level,
        # never as missing or an error
        rows = make_rows(205, n_rej=40)
        for r in rows[:40]:
            r[A.COLUMNS.index("pV3")] = "+DEN"
        write_cell(self.out, 205, rows)
        per, _ = A.summarise(A.load_cells(self.out), A.parse_run_log("nofile"))
        v3 = per[205]["V3"]
        self.assertEqual((v3["rej1"], v3["rej5"], v3["rej10"]), (40, 40, 40))
        self.assertEqual(v3["available"], 1000)
        self.assertEqual(list(A.num(pd.Series(["+DEN", "-DEN", "NA", "0.5"]))[:2]), [5e-324, -5e-324])

    def test_reject_iff_p_below_level(self):
        # p exactly 0.05 is not a rejection at 5% (section 8.1)
        write_cell(self.out, 101, make_rows(101, n_rej=100, p_rej=0.05))
        per, _ = A.summarise(A.load_cells(self.out), A.parse_run_log("nofile"))
        self.assertEqual(per[101]["V1"]["rej5"], 0)
        self.assertEqual(per[101]["V1"]["rej10"], 100)

    def test_not_assessable_over_5pct(self):
        write_cell(self.out, 101, make_rows(101, n_rej=95, n_unav=101))
        per, _ = A.summarise(A.load_cells(self.out), A.parse_run_log("nofile"))
        self.assertEqual(per[101]["V1"]["label"], "not assessable")
        write_cell(self.out, 101, make_rows(101, n_rej=95, n_unav=100))
        per, _ = A.summarise(A.load_cells(self.out), A.parse_run_log("nofile"))
        self.assertEqual(per[101]["V1"]["label"], "pass")

    def test_zero_and_all_rejections(self):
        write_cell(self.out, 101, make_rows(101, n_rej=0))
        write_cell(self.out, 102, make_rows(102, n_rej=2000))
        per, _ = A.summarise(A.load_cells(self.out), A.parse_run_log("nofile"))
        self.assertEqual(per[101]["V1"]["rate5"], 0.0)
        self.assertEqual(per[101]["V1"]["cp5"][0], 0.0)
        self.assertEqual(per[101]["V1"]["label"], "fail")
        self.assertEqual(per[102]["V1"]["rate5"], 1.0)
        self.assertEqual(per[102]["V1"]["cp5"][1], 1.0)
        self.assertEqual(per[102]["V1"]["label"], "fail")

    def test_gsize_per_model(self):
        for ti in (1, 2, 3):
            for il in (1, 2):
                write_cell(self.out, A.size_cell(1, ti, il), make_rows(A.size_cell(1, ti, il), n_rej=100))
        per, gs = A.summarise(A.load_cells(self.out), A.parse_run_log("nofile"))
        self.assertTrue(gs[1]["holds"])
        self.assertFalse(gs[2]["holds"])  # model 2 cells not run: not assessable
        # one V2 failure fails the model as a whole
        c = A.size_cell(1, 2, 2)
        rows = make_rows(c, n_rej=100)
        for row in rows[:200]:
            row[A.COLUMNS.index("pV2")] = "0.001"
        write_cell(self.out, c, rows)
        per, gs = A.summarise(A.load_cells(self.out), A.parse_run_log("nofile"))
        self.assertFalse(gs[1]["holds"])
        self.assertEqual([(f["variant"], f["cell"]) for f in gs[1]["failingPairs"]], [("V2", c)])
        # descriptive (W/V) cells do not enter G-SIZE
        write_cell(self.out, c, make_rows(c, n_rej=100))
        write_cell(self.out, 103, make_rows(103, n_rej=1000))
        per, gs = A.summarise(A.load_cells(self.out), A.parse_run_log("nofile"))
        self.assertTrue(gs[1]["holds"])
        self.assertEqual(per[103]["V1"]["label"], "fail")

    def test_paired_and_flag(self):
        write_cell(self.out, 201, make_rows(201, n_rej=300))
        write_cell(self.out, 101, make_rows(101, n_rej=100))
        per, _ = A.summarise(A.load_cells(self.out), A.parse_run_log("nofile"))
        pv = per[201]["pairedV1V3"]
        self.assertEqual((pv["both"], pv["onlyV1"], pv["onlyV3"], pv["neither"]), (300, 0, 0, 700))
        self.assertFalse(pv["noInterpretation"])
        write_cell(self.out, 101, make_rows(101, n_rej=400))
        per, _ = A.summarise(A.load_cells(self.out), A.parse_run_log("nofile"))
        self.assertTrue(per[201]["pairedV1V3"]["noInterpretation"])

    def test_v1_minus_v2(self):
        write_cell(self.out, 113, make_rows(113, n_rej=0, v2_same=False))
        per, _ = A.summarise(A.load_cells(self.out), A.parse_run_log("nofile"))
        self.assertAlmostEqual(per[113]["V1minusV2"]["mean"], 3.1 - 3.2)
        self.assertEqual(per[113]["V1minusV2"]["n"], 2000)

    def test_slow_replications(self):
        rows = make_rows(101, n_rej=0)
        rows[6][A.COLUMNS.index("secEX")] = "59.0"
        rows[6][A.COLUMNS.index("secIV")] = "2"
        write_cell(self.out, 101, rows)
        per, _ = A.summarise(A.load_cells(self.out), A.parse_run_log("nofile"))
        self.assertEqual(per[101]["slowReplications"], [7])

    def test_gid_from_log(self):
        write_cell(self.out, 101, make_rows(101, n_rej=100))
        self.log(harness_line(101, 2000, v1rel="2e-10"))
        per, _ = A.summarise(A.load_cells(self.out), A.parse_run_log(os.path.join(self.out, "run_log.txt")))
        self.assertFalse(per[101]["gidOk"])

    def test_final_mode_writes_outputs(self):
        write_cell(self.out, 101, make_rows(101, n_rej=100))
        self.log(harness_line(101, 2000))
        self.log("G-DET PASS cells=101,136,143,201,380\n")
        with redirect_stdout(io.StringIO()):
            s = A.mode_final(self.out)
        self.assertTrue(os.path.exists(os.path.join(self.out, "summary.json")))
        self.assertTrue(os.path.exists(os.path.join(self.out, "tables.md")))
        self.assertEqual(len(s["gates"]["cells not run"]), 218)

    def test_final_refused_mid_study(self):
        # review item 7: no final (efficacy) analysis before the run is closed
        write_cell(self.out, 101, make_rows(101, n_rej=100))
        self.log(harness_line(101, 2000))
        self.log("2026-12-25T10:00:00 CELL-COMPLETE c=101 sec=30.000 rows=2000 mode=study\n")
        self.log("2026-12-25T10:00:00 PAUSE 6 h of cell time reached after c=101\n")
        with redirect_stdout(io.StringIO()) as f:
            rc = A.main(["--mode", "final", "--out", self.out])
        self.assertEqual(rc, 2)
        self.assertIn("after the run is closed", f.getvalue())
        self.assertFalse(os.path.exists(os.path.join(self.out, "summary.json")))

    def test_final_allowed_after_remainder_decision_or_revision_stop(self):
        write_cell(self.out, 101, make_rows(101, n_rej=100))
        for line in ("2026-12-25T10:00:00 DECISION remaining cells never run (owner, section 9.3 N1)\n",
                     "2026-12-25T10:00:00 STOPPED-REVISION two integrity failures logged (section 9.3)\n"):
            open(os.path.join(self.out, "run_log.txt"), "w").close()
            self.log(line)
            with redirect_stdout(io.StringIO()):
                self.assertEqual(A.main(["--mode", "final", "--out", self.out]), 0)

    def test_final_refused_after_first_gdet_fail(self):
        # review R2-2: a first G-DET FAIL is an integrity failure whose cells
        # are still owed a rerun; it does not close the run
        write_cell(self.out, 101, make_rows(101, n_rej=100))
        self.log("G-DET FAIL c=136: r=1 ivPartialF: 1 != 2\n")
        self.assertEqual(A.parse_run_log(os.path.join(self.out, "run_log.txt"))["closed"], [])
        with redirect_stdout(io.StringIO()) as f:
            rc = A.main(["--mode", "final", "--out", self.out])
        self.assertEqual(rc, 2)
        self.assertIn("latest G-DET line that is PASS", f.getvalue())
        # still refused while the rerun is in progress
        self.log("2026-12-25T10:00:00 INTEGRITY-RERUN c=136 mode=study manifest=a (gdet-rerun after the last "
                 "G-DET FAIL: diagnosis); moved x\n")
        with redirect_stdout(io.StringIO()):
            self.assertEqual(A.main(["--mode", "final", "--out", self.out]), 2)

    def test_final_allowed_after_gdet_rerun_passes_or_second_failure(self):
        write_cell(self.out, 101, make_rows(101, n_rej=100))
        self.log("G-DET FAIL c=136: r=1 ivPartialF: 1 != 2\n")
        self.log("2026-12-25T10:00:00 INTEGRITY-RERUN c=136 mode=study manifest=a (gdet-rerun after the last "
                 "G-DET FAIL: diagnosis); moved x\n")
        self.log("G-DET PASS cells=101,136,143,201,380\n")
        log = A.parse_run_log(os.path.join(self.out, "run_log.txt"))
        self.assertEqual(log["gdet"], "PASS")
        self.assertEqual(len(log["integrity"]), 1)   # the rerun line's text is not a second G-DET FAIL
        with redirect_stdout(io.StringIO()):
            self.assertEqual(A.main(["--mode", "final", "--out", self.out]), 0)
        # FAIL, rerun, FAIL again: the two-failure stop closes the run
        open(os.path.join(self.out, "run_log.txt"), "w").close()
        self.log("G-DET FAIL c=136: r=1 ivPartialF: 1 != 2\n")
        self.log("G-DET FAIL c=136: r=1 ivPartialF: 1 != 3\n")
        with redirect_stdout(io.StringIO()):
            self.assertEqual(A.main(["--mode", "final", "--out", self.out]), 2)
        self.log("2026-12-25T10:00:00 STOPPED-REVISION two integrity failures logged (section 9.3)\n")
        with redirect_stdout(io.StringIO()):
            self.assertEqual(A.main(["--mode", "final", "--out", self.out]), 0)

    def test_closing_words_inside_a_reason_do_not_close(self):
        self.log("2026-12-25T10:00:00 INTEGRITY-RERUN c=110 mode=study manifest=b (-AfterIntegrityFix: "
                 "not a STOPPED-REVISION, no DECISION remaining cells never run; G-DET PASS)\n")
        log = A.parse_run_log(os.path.join(self.out, "run_log.txt"))
        self.assertEqual(log["closed"], [])
        self.assertIsNone(log["gdet"])

    def test_strict_json_and_verdict_inputs(self):
        # review nits 16 and 17: a cell with 0 available gives NaN rates
        write_cell(self.out, 101, make_rows(101, n_rej=0, n_unav=2000))
        for ti in (1, 2, 3):
            for il in (1, 2):
                c = A.size_cell(2, ti, il)
                write_cell(self.out, c, make_rows(c, n_rej=100))
                self.log(harness_line(c, 2000))
        self.log(harness_line(101, 2000))
        self.log("G-DET PASS cells=101,136,143,201,380\n")
        self.log("2026-12-25T10:00:00 SOURCE-TESTS PASS run_source_tests.ps1 (no skips) on the run commit\n")
        with redirect_stdout(io.StringIO()):
            A.mode_final(self.out)
        with open(os.path.join(self.out, "summary.json")) as fh:
            txt = fh.read()
        self.assertNotIn("NaN", txt)
        self.assertNotIn("Infinity", txt)
        import json
        s = json.loads(txt)
        self.assertIsNone(s["cells"]["101"]["V1"]["rate5"])
        vi = s["verdictInputs"]
        self.assertFalse(vi["LA-AIDS"]["passCandidate"])
        self.assertFalse(vi["LA-AIDS"]["G-SIZE"])
        self.assertTrue(vi["iterated AIDS"]["G-SIZE"])
        self.assertTrue(vi["iterated AIDS"]["G-DET"])
        self.assertTrue(vi["iterated AIDS"]["source tests recorded PASS"])
        self.assertIn("independent review", vi["iterated AIDS"]["note"])

    def test_integrity_events_counted_once(self):
        self.log("2026-12-25T10:00:00 INTEGRITY G-ID cell=110 r=5 seed=31100005 v1HandRel=1\n")
        self.log("2026-12-25T10:00:00 INTEGRITY c=110 mode=study sec=1.000 manifest=a G-ID violation\n")
        self.log("2026-12-25T10:00:00 INTEGRITY-RERUN c=110 mode=study manifest=b (new pre-run manifest)\n")
        log = A.parse_run_log(os.path.join(self.out, "run_log.txt"))
        self.assertEqual(len(log["integrity"]), 1)
        self.assertEqual(len(log["gidEvents"]), 1)
        self.assertEqual(log["closed"], [])


class TestGCompat(unittest.TestCase):
    def test_git_compat_from_this_directory(self):
        # run-start defect: a cwd-relative "." pathspec compared this
        # directory only; G-COMPAT must hold for this branch and detect a
        # difference outside the directory
        self.assertEqual(A.git_compat("HEAD"), "PASS")
        self.assertEqual(A.git_compat(A.FREEZE_COMMIT + "~1"), "FAIL")


class TestRefusals(Base):
    def test_smoke_output_refused(self):
        smoke = os.path.join(self.tmp, "out_smoke")
        os.makedirs(os.path.join(smoke, "cells"))
        write_cell(smoke, 101, make_rows(101, n_rej=1, r_count=5, seed_fn=lambda c, r: r))
        with redirect_stdout(io.StringIO()) as f:
            rc = A.main(["--mode", "final", "--out", smoke])
        self.assertEqual(rc, 2)
        self.assertIn("REFUSED", f.getvalue())
        with self.assertRaises(A.Refused):
            A.read_cell(os.path.join(smoke, "cells", "c101.csv"), 101)

    def test_non_block_p_seed_refused(self):
        self.log("G-DET PASS cells=101,136,143,201,380\n")
        write_cell(self.out, 101, make_rows(101, n_rej=1, r_count=5, seed_fn=lambda c, r: r))
        with redirect_stdout(io.StringIO()) as f:
            rc = A.main(["--mode", "final", "--out", self.out])
        self.assertEqual(rc, 2)
        self.assertIn("outside block P", f.getvalue())
        # revision block X and another cell's seeds are refused too
        write_cell(self.out, 101, make_rows(101, n_rej=1, r_count=5, seed_fn=lambda c, r: 40_000_000 + 10_000 * c + r))
        with self.assertRaises(A.Refused):
            A.load_cells(self.out)
        write_cell(self.out, 101, make_rows(101, n_rej=1, r_count=5, seed_fn=lambda c, r: A.SEED_BASE + 10_000 * 102 + r))
        with self.assertRaises(A.Refused):
            A.load_cells(self.out)

    def test_duplicate_or_gap_in_r_refused(self):
        # review nit 15
        rows = make_rows(101, n_rej=1, r_count=5)
        write_cell(self.out, 101, rows[:2] + [rows[1]] + rows[3:])
        with self.assertRaises(A.Refused):
            A.load_cells(self.out)
        write_cell(self.out, 101, rows[:2] + rows[3:])
        with self.assertRaises(A.Refused) as cm:
            A.load_cells(self.out)
        self.assertIn("not r = 1..", str(cm.exception))
        write_cell(self.out, 101, [rows[1], rows[0]] + rows[2:])
        with self.assertRaises(A.Refused):
            A.load_cells(self.out)
        write_cell(self.out, 101, rows)
        self.assertEqual(len(A.load_cells(self.out)[101]), 5)

    def test_r_beyond_rc_refused(self):
        write_cell(self.out, 201, make_rows(201, n_rej=1, r_count=1001))
        with self.assertRaises(A.Refused):
            A.load_cells(self.out)


class TestInterim(Base):
    def test_interim_prints_no_rates_and_reads_no_pvalues(self):
        rows = make_rows(101, n_rej=100)
        for row in rows:  # poison the statistic and p columns: interim must not read them
            for col in ("statV1", "pV1", "statV2", "pV2", "statV3", "pV3"):
                row[A.COLUMNS.index(col)] = "POISON"
        write_cell(self.out, 101, rows)
        self.log(harness_line(101, 2000))
        with redirect_stdout(io.StringIO()):
            txt = A.mode_interim(self.out)
        self.assertNotIn("rate", txt.replace("no rejection rate", ""))
        self.assertNotIn("0.05", txt)
        self.assertIn("rows 2000 of 2000", txt)
        self.assertTrue(os.path.exists(os.path.join(self.out, "interim.txt")))


class TestDet(Base):
    def setUp(self):
        super().setUp()
        for c in A.DET_CELLS:
            rows = make_rows(c, n_rej=10)
            write_cell(self.out, c, rows)
            det = [rows[0], rows[-1]]
            det = [list(r) for r in det]
            for r in det:  # timing columns may differ
                for col in A.TIMING_COLS:
                    r[A.COLUMNS.index(col)] = "9.99"
            write_cell(self.out, c, det, sub="determinism")

    def test_pass_ignoring_timing(self):
        with redirect_stdout(io.StringIO()):
            msg, bad = A.mode_det_check(self.out)
        self.assertEqual(bad, {})
        self.assertTrue(msg.startswith("G-DET PASS"))
        self.assertEqual(A.parse_run_log(os.path.join(self.out, "run_log.txt"))["gdet"], "PASS")

    def test_fail_on_any_other_column(self):
        p = os.path.join(self.out, "determinism", "c136.csv")
        with open(p) as fh:
            txt = fh.read().splitlines()
        parts = txt[2].split(",")
        parts[A.COLUMNS.index("ivPartialF")] = "2000.50000000001"
        txt[2] = ",".join(parts)
        with open(p, "w") as fh:
            fh.write("\n".join(txt) + "\n")
        with redirect_stdout(io.StringIO()):
            msg, bad = A.mode_det_check(self.out)
        self.assertEqual(list(bad), [136])
        self.assertTrue(msg.startswith("G-DET FAIL"))
        # review R2-2: a second det-check before the failed cell is rerun is refused
        with redirect_stdout(io.StringIO()):
            self.assertEqual(A.main(["--mode", "det-check", "--out", self.out]), 2)
        with open(os.path.join(self.out, "run_log.txt")) as fh:
            self.assertEqual(sum(ln.startswith("G-DET") for ln in fh), 1)

    def test_det_check_refused_on_closed_run(self):
        self.log("G-DET PASS cells=101,136,143,201,380\n")
        with redirect_stdout(io.StringIO()):
            self.assertEqual(A.main(["--mode", "det-check", "--out", self.out]), 2)

    def test_det_check_after_gdet_rerun(self):
        self.log("G-DET FAIL c=136: r=1 ivPartialF: 1 != 2\n")
        self.log("2026-12-25T10:00:00 INTEGRITY-RERUN c=136 mode=study manifest=a (gdet-rerun after the last "
                 "G-DET FAIL: diagnosis); moved x\n")
        with redirect_stdout(io.StringIO()):
            msg, bad = A.mode_det_check(self.out)
        self.assertTrue(msg.startswith("G-DET PASS"))
        self.assertTrue(A.parse_run_log(os.path.join(self.out, "run_log.txt"))["closed"])


if __name__ == "__main__":
    unittest.main(verbosity=1)
