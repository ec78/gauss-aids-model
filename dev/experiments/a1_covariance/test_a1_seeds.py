"""Unit tests of a1_seeds.py (P3 freeze-time item, protocol draft v2 section 12)
and of make_freeze_manifest.py's write/verify logic.

    python -I test_a1_seeds.py -v      (from this directory)

The --check tests run the script as a subprocess, exactly as the freeze and
the A2 run invoke it.
"""
import os
import shutil
import subprocess
import sys
import tempfile
import unittest

HERE = os.path.dirname(os.path.abspath(__file__))
sys.path.insert(0, HERE)  # -I omits the script directory
import a1_seeds  # noqa: E402
import make_freeze_manifest as mfm  # noqa: E402

SCRIPT = os.path.join(HERE, "a1_seeds.py")


def run(*args):
    p = subprocess.run([sys.executable, "-I", SCRIPT, *args], capture_output=True, text=True)
    return p.returncode, p.stdout.strip()


class SeedRule(unittest.TestCase):
    def test_spot_values(self):
        # protocol 8.2, by hand
        self.assertEqual(a1_seeds.seed("conf_data", 1, 1), 91_010_001)
        self.assertEqual(a1_seeds.seed("conf_data", 10, 500), 91_100_500)
        self.assertEqual(a1_seeds.seed("conf_wb", 8, 1000), 92_081_000)
        self.assertEqual(a1_seeds.seed("conf_pb", 2, 100), 93_020_100)
        self.assertEqual(a1_seeds.seed("dev_data", 3, 50), 90_030_050)
        self.assertEqual(a1_seeds.seed("dev_boot", 2, 5), 90_520_005)
        self.assertEqual(a1_seeds.seed("rev_pb", 1, 25), 96_010_025)

    def test_counts(self):
        rs = a1_seeds.rows()
        by = {}
        for b, k, r, s in rs:
            by[b] = by.get(b, 0) + 1
        self.assertEqual(by["dev_data"], 500)
        self.assertEqual(by["dev_boot"], 500)
        self.assertEqual(by["conf_data"], 9 * 1000 + 500)
        self.assertEqual(by["conf_wb"], 9500)
        self.assertEqual(by["conf_pb"], 100 + 100 + 25)
        self.assertEqual(by["rev_data"], 9500)
        self.assertEqual(by["rev_wb"], 9500)
        self.assertEqual(by["rev_pb"], 225)
        self.assertEqual(a1_seeds.sanity(), len(rs))

    def test_pb_subset(self):
        pb = {(k, r) for b, k, r, _ in a1_seeds.rows() if b == "conf_pb"}
        self.assertIn((1, 25), pb)
        self.assertNotIn((1, 26), pb)
        self.assertIn((3, 100), pb)
        self.assertNotIn((3, 101), pb)
        self.assertFalse(any(k not in (1, 2, 3) for k, _ in pb))

    def test_no_smoke_block_and_disjoint(self):
        seeds = [s for *_, s in a1_seeds.rows()]
        self.assertFalse(any(97_000_000 <= s < 98_000_000 for s in seeds))
        self.assertEqual(len(set(seeds)), len(seeds))


class CheckCommand(unittest.TestCase):
    def setUp(self):
        self.d = tempfile.mkdtemp()
        self.p = os.path.join(self.d, "seeds.csv")

    def tearDown(self):
        shutil.rmtree(self.d)

    def test_write_then_check_ok(self):
        self.assertEqual(run("--write", self.p)[0], 0)
        rc, out = run("--check", self.p)
        self.assertEqual(rc, 0)
        self.assertTrue(out.startswith("SEEDS OK"))

    def test_write_refuses_overwrite(self):
        run("--write", self.p)
        rc, out = run("--write", self.p)
        self.assertEqual(rc, 1)
        self.assertIn("written once", out)

    def test_crlf_accepted(self):
        with open(self.p, "wb") as fh:
            fh.write(a1_seeds.text().replace("\n", "\r\n").encode())
        self.assertEqual(run("--check", self.p)[0], 0)

    def _mutate(self, fn):
        with open(self.p, "w", newline="\n") as fh:
            fh.write(fn(a1_seeds.text()))
        return run("--check", self.p)

    def test_changed_seed_fails(self):
        rc, out = self._mutate(lambda t: t.replace("conf_data,1,1,91010001", "conf_data,1,1,91010002"))
        self.assertEqual(rc, 1)
        self.assertIn("SEEDS FAILED: line", out)

    def test_dropped_row_fails(self):
        rc, out = self._mutate(lambda t: t.replace("conf_wb,8,1000,92081000\n", ""))
        self.assertEqual(rc, 1)

    def test_extra_row_fails(self):
        rc, out = self._mutate(lambda t: t + "conf_data,1,1001,91011001\n")
        self.assertEqual(rc, 1)
        self.assertIn("SEEDS FAILED", out)

    def test_smoke_row_fails(self):
        rc, _ = self._mutate(lambda t: t + "smoke_data,2,1,97020001\n")
        self.assertEqual(rc, 1)

    def test_header_change_fails(self):
        rc, _ = self._mutate(lambda t: t.replace("block,k,r,seed", "block,k,r,s", 1))
        self.assertEqual(rc, 1)

    def test_invalid_utf8_fails_cleanly(self):
        with open(self.p, "wb") as fh:
            fh.write(b"block,k,r,seed\n\xff\xfe\n")
        rc, out = run("--check", self.p)
        self.assertEqual(rc, 1)
        self.assertIn("not valid UTF-8", out)

    def test_missing_file_fails(self):
        rc, out = run("--check", os.path.join(self.d, "nope.csv"))
        self.assertEqual(rc, 1)
        self.assertIn("cannot read", out)

    def test_committed_table_checks(self):
        """The committed seeds.csv next to this file is the rule's table."""
        rc, out = run("--check", os.path.join(HERE, "seeds.csv"))
        self.assertEqual(rc, 0, out)


class FreezeManifest(unittest.TestCase):
    """make_freeze_manifest.py write/verify on a throw-away tree (git
    requirement off; the real --write also requires committed files)."""

    def setUp(self):
        self.root = tempfile.mkdtemp()
        self.here = os.path.join(self.root, "m")
        os.makedirs(self.here)
        self.groups = {"g": ["a.txt", "sub/b.src"]}
        os.makedirs(os.path.join(self.root, "sub"))
        with open(os.path.join(self.root, "a.txt"), "wb") as fh:
            fh.write(b"one\r\ntwo\r\n")
        with open(os.path.join(self.root, "sub", "b.src"), "wb") as fh:
            fh.write(b"proc x;\n")

    def tearDown(self):
        shutil.rmtree(self.root)

    def test_write_verify_tamper(self):
        n = mfm.write(self.here, self.root, self.groups, require_git=False)
        self.assertEqual(n, 2)
        self.assertEqual(mfm.verify(self.here, self.root, self.groups), [])
        # CRLF -> LF normalization: same hash as the LF file
        with open(os.path.join(self.root, "a.txt"), "wb") as fh:
            fh.write(b"one\ntwo\n")
        self.assertEqual(mfm.verify(self.here, self.root, self.groups), [])
        with open(os.path.join(self.root, "sub", "b.src"), "ab") as fh:
            fh.write(b"x")
        self.assertEqual(mfm.verify(self.here, self.root, self.groups), ["sub/b.src"])

    def test_write_once(self):
        mfm.write(self.here, self.root, self.groups, require_git=False)
        with self.assertRaises(SystemExit):
            mfm.write(self.here, self.root, self.groups, require_git=False)

    def test_sidecar_tamper(self):
        mfm.write(self.here, self.root, self.groups, require_git=False)
        with open(os.path.join(self.here, mfm.MANIFEST_NAME), "ab") as fh:
            fh.write(b" ")
        self.assertIn("FREEZE_MANIFEST.json (sidecar digest)", mfm.verify(self.here, self.root, self.groups))

    def test_forged_list_with_recomputed_sidecar_fails(self):
        """S4: a manifest with a covered file dropped and the sidecar recomputed
        by hand must not verify."""
        import hashlib
        import json
        mfm.write(self.here, self.root, self.groups, require_git=False)
        mp = os.path.join(self.here, mfm.MANIFEST_NAME)
        with open(mp, encoding="utf-8") as fh:
            man = json.load(fh)
        del man["files"]["sub/b.src"]
        data = mfm.dump(man)
        with open(mp, "wb") as fh:
            fh.write(data)
        with open(os.path.join(self.here, mfm.SIDECAR_NAME), "w", newline="\n") as fh:
            fh.write(f"{hashlib.sha256(data).hexdigest()}  {mfm.MANIFEST_NAME}\n")
        self.assertEqual(mfm.verify(self.here, self.root, self.groups), ["sub/b.src (covered but not listed)"])
        # and an extra, uncovered file is refused too
        man["files"]["sub/b.src"] = "0" * 64
        man["files"]["extra.txt"] = "0" * 64
        data = mfm.dump(man)
        with open(mp, "wb") as fh:
            fh.write(data)
        with open(os.path.join(self.here, mfm.SIDECAR_NAME), "w", newline="\n") as fh:
            fh.write(f"{hashlib.sha256(data).hexdigest()}  {mfm.MANIFEST_NAME}\n")
        bad = mfm.verify(self.here, self.root, self.groups)
        self.assertIn("extra.txt (listed but not covered)", bad)

    def test_missing_file_refused(self):
        with self.assertRaises(SystemExit):
            mfm.write(self.here, self.root, {"g": ["a.txt", "nope.txt"]}, require_git=False)

    def test_not_frozen_yet(self):
        self.assertTrue(mfm.verify(self.here, self.root, self.groups))

    def test_real_list_covers_section_14(self):
        files = mfm.covered()
        for f in ("dev/AIDS_DIRECT_LM_COVARIANCE_PROTOCOL.md", "tests/quaidsdgp.src", "src/quaidsrobust.src",
                  "dev/prototypes/aids_direct_lm/symmetry/SYM_FREEZE_MANIFEST.sha256",
                  "dev/experiments/a1_covariance/seeds.csv", "dev/experiments/a1_covariance/test_a1_seeds.py",
                  "dev/experiments/a1_covariance/make_freeze_manifest.py", "dev/dgp_catalogue_calibrate.e"):
            self.assertIn(f, files)
        # the freeze-time items depend on nothing outside a1_covariance/ and the covered list
        self.assertFalse(any(f.startswith("dev/experiments/a2_covariance/") for f in files))


if __name__ == "__main__":
    unittest.main()
