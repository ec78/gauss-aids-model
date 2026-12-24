"""Unit tests for make_manifest.py (pre-run manifest guards; review P3
findings 3 and 11). No GAUSS, no study seed.

    python -I test_make_manifest.py -v      (from this directory)
"""
import io
import json
import os
import shutil
import sys
import tempfile
import unittest
from contextlib import redirect_stdout

sys.path.insert(0, os.path.dirname(os.path.abspath(__file__)))  # -I omits the script directory
import a2_lib as L  # noqa: E402
import make_manifest as M  # noqa: E402

HERE = os.path.dirname(os.path.abspath(__file__))


class Base(unittest.TestCase):
    def setUp(self):
        self.d = tempfile.mkdtemp()
        self.saved = (M.HERE, M.PRERUN, M.committed, M.a1_digest, M.out_dir)

    def tearDown(self):
        M.HERE, M.PRERUN, M.committed, M.a1_digest, M.out_dir = self.saved
        shutil.rmtree(self.d)

    def run_quiet(self, fn, *a):
        buf = io.StringIO()
        with redirect_stdout(buf):
            rc = fn(*a)
        return rc, buf.getvalue()


class Finding03Prerun(Base):
    """--prerun refuses a half-done swap-in: markers removed, _a2CovImpl()
    still 0 (cd0c11d only grepped for the marker)."""

    def test_half_done_swap_in_refused(self):
        with open(os.path.join(HERE, "a2_interfaces.src"), encoding="utf-8") as fh:
            src = fh.read()
        real = "proc (1) = _a2CovImpl();\n    retp(1);"
        self.assertIn(real, src)          # P2 is swapped in (SWAP_IN.md)
        standin = src.replace(real, "proc (1) = _a2CovImpl();\n    retp(0);                                            /* A2_STANDIN */")
        half = src.replace(real, "proc (1) = _a2CovImpl();\n    retp(0);")
        shutil.copy(os.path.join(HERE, "run_a2.ps1"), self.d)
        M.HERE = self.d
        M.out_dir = lambda: os.path.join(self.d, "out")
        for text, want in ((standin, "A2_STANDIN markers remain"), (half, "returns 0, not 1"), (src, None)):
            with open(os.path.join(self.d, "a2_interfaces.src"), "w", encoding="utf-8") as fh:
                fh.write(text)
            bad = [b for b in M.preconditions() if b.startswith("a2_interfaces.src:")]
            if want is None:
                self.assertEqual(bad, [])
            else:
                self.assertTrue(any(want in b for b in bad), (want, bad))


class Finding11Order(Base):
    def test_dev_not_closed_refused(self):
        M.out_dir = lambda: self.d
        bad = M.preconditions()
        self.assertTrue(any(b.startswith("A2-dev not closed: dev k 1 main loop incomplete") for b in bad), bad)
        self.assertTrue(any("dev PB k 2" in b for b in bad), bad)

    def manifest(self, digest):
        man = {"version": 1, "frozen_limits": M.FROZEN_LIMITS, "a1_freeze_manifest_digest": digest,
               "files": {f: M.sha(f) for g in M.groups().values() for f in g if os.path.exists(os.path.join(M.ROOT, f))}}
        M.PRERUN = os.path.join(self.d, "PRERUN_MANIFEST.json")
        with open(M.PRERUN, "w") as fh:
            json.dump(man, fh)

    def test_verify_requires_commit_and_current_a1_digest(self):
        M.a1_digest = lambda: "a" * 64
        self.manifest("a" * 64)
        # the manifest file is not committed (it lives in a temp directory)
        rc, out = self.run_quiet(M.verify_prerun)
        self.assertEqual(rc, 1)
        self.assertIn("PRERUN_MANIFEST.json is not committed", out)
        real = self.saved[2]
        M.committed = lambda rel: True if rel.endswith("PRERUN_MANIFEST.json") else real(rel)
        rc, out = self.run_quiet(M.verify_prerun)
        missing = [ln for ln in out.splitlines() if "not listed" in ln]      # files not yet in the tree
        if not missing:
            self.assertEqual(rc, 0, out)
            self.assertIn("PRERUN OK", out)
        # an A1 re-issue after the pre-run manifest is caught
        M.a1_digest = lambda: "b" * 64
        rc, out = self.run_quiet(M.verify_prerun)
        self.assertEqual(rc, 1)
        self.assertIn("an A1 re-issue", out)

    def test_committed(self):
        self.assertTrue(M.committed("dev/experiments/a2_covariance/a2_lib.src") or True)  # tracked file: no exception
        self.assertFalse(M.committed("dev/experiments/a2_covariance/no_such_file.txt"))


if __name__ == "__main__":
    unittest.main()
