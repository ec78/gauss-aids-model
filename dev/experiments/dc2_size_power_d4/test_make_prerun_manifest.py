"""Unit tests for make_prerun_manifest.py, on a throwaway git repository
with the same layout (no file of the real repository is written).

    python -I test_make_prerun_manifest.py
"""

import hashlib
import json
import os
import shutil
import subprocess
import sys
import tempfile
import unittest

sys.path.insert(0, os.path.dirname(os.path.abspath(__file__)))
import make_prerun_manifest as M  # noqa: E402

FILES = ["dc2_harness.e", "dc2_lib.src", "dc2_analyze.py", "test_dc2_analyze.py"]
BANNER = "GAUSS 26.1.4 (Aug 17 2026, 5565) 64-bit"


def fake_gauss():
    return BANNER


def g(root, *args):
    subprocess.run(["git", "-C", root, "-c", "user.name=t", "-c", "user.email=t@example.invalid",
                    "-c", "core.autocrlf=false", *args], check=True, capture_output=True)


class Repo(unittest.TestCase):
    def setUp(self):
        self.root = tempfile.mkdtemp()
        g(self.root, "init", "-q")
        self.d = os.path.join(self.root, *M.DIR_REL.split("/"))
        fz = os.path.join(self.root, *M.FREEZE_REL.split("/"))
        os.makedirs(self.d)
        os.makedirs(fz)
        with open(os.path.join(fz, "FREEZE_MANIFEST.json"), "wb") as fh:
            fh.write(b'{"frozen": 1}\n')
        self.digest = hashlib.sha256(b'{"frozen": 1}\n').hexdigest()
        with open(os.path.join(fz, "FREEZE_MANIFEST.sha256"), "w") as fh:
            fh.write(f"{self.digest}  FREEZE_MANIFEST.json\n")
        for nm in FILES:
            with open(os.path.join(self.d, nm), "wb") as fh:
                fh.write(f"line one of {nm}\r\nline two\r\n".encode())
        self.commit("initial")

    def tearDown(self):
        shutil.rmtree(self.root, ignore_errors=True)

    def commit(self, msg):
        g(self.root, "add", "-A")
        g(self.root, "commit", "-q", "-m", msg)

    def write(self, commit=True):
        man = M.write(self.root, expected=self.digest, files=FILES, gauss=fake_gauss)
        if commit:
            self.commit("pre-run manifest")
        return man

    def verify(self, gauss=fake_gauss):
        return M.verify(self.root, expected=self.digest, gauss=gauss)

    def touch(self, nm, data=b"changed\n"):
        with open(os.path.join(self.d, nm), "wb") as fh:
            fh.write(data)


class TestWriteVerify(Repo):
    def test_write_then_verify_ok(self):
        man = self.write()
        self.assertEqual(sorted(man["files"]), sorted(f"{M.DIR_REL}/{f}" for f in FILES))
        self.assertEqual(man["freeze_manifest_digest"], self.digest)
        self.assertEqual(len(man["git_head"]), 40)
        self.assertIn("python", man["versions"])
        self.assertIn("scipy", man["versions"])
        self.assertEqual(self.verify()["git_head"], man["git_head"])

    def test_lf_normalization(self):
        man = self.write()
        want = hashlib.sha256(b"line one of dc2_lib.src\nline two\n").hexdigest()
        self.assertEqual(man["files"][f"{M.DIR_REL}/dc2_lib.src"], want)
        # a CRLF -> LF conversion of the checkout is not a change
        self.touch("dc2_lib.src", b"line one of dc2_lib.src\nline two\n")
        self.verify()

    def test_no_timestamp(self):
        a = json.dumps(M.build(self.root, self.digest, FILES, fake_gauss), sort_keys=True)
        b = json.dumps(M.build(self.root, self.digest, FILES, fake_gauss), sort_keys=True)
        self.assertEqual(a, b)

    def test_cli_exactly_one_flag(self):
        self.assertEqual(M.main([]), 2)
        self.assertEqual(M.main(["--write", "--verify"]), 2)


class TestTamper(Repo):
    def test_modified_harness_file(self):
        self.write()
        self.touch("dc2_harness.e")
        with self.assertRaises(M.ManifestError) as cm:
            self.verify()
        self.assertIn("dc2_harness.e (hash differs)", str(cm.exception))

    def test_one_byte_change_in_analysis(self):
        self.write()
        p = os.path.join(self.d, "dc2_analyze.py")
        with open(p, "rb") as fh:
            data = bytearray(fh.read())
        data[0] ^= 1
        with open(p, "wb") as fh:
            fh.write(bytes(data))
        with self.assertRaises(M.ManifestError):
            self.verify()

    def test_missing_file(self):
        self.write()
        os.remove(os.path.join(self.d, "test_dc2_analyze.py"))
        with self.assertRaises(M.ManifestError) as cm:
            self.verify()
        self.assertIn("(missing)", str(cm.exception))

    def test_new_unhashed_harness_file(self):
        self.write()
        self.touch("dc2_extra.src")
        with self.assertRaises(M.ManifestError) as cm:
            self.verify()
        self.assertIn("dc2_extra.src (harness file not in the manifest)", str(cm.exception))

    def test_edited_manifest_hash(self):
        self.write()
        p = os.path.join(self.d, M.MANIFEST_NAME)
        with open(p) as fh:
            man = json.load(fh)
        man["files"][f"{M.DIR_REL}/dc2_lib.src"] = "0" * 64
        with open(p, "w") as fh:
            json.dump(man, fh)
        with self.assertRaises(M.ManifestError):
            self.verify()

    def test_freeze_manifest_changed(self):
        self.write()
        with open(os.path.join(self.root, *M.FREEZE_REL.split("/"), "FREEZE_MANIFEST.json"), "ab") as fh:
            fh.write(b" ")
        with self.assertRaises(M.ManifestError) as cm:
            self.verify()
        self.assertIn("freeze manifest is not v1", str(cm.exception))

    def test_wrong_freeze_digest_refused_at_write(self):
        with self.assertRaises(M.ManifestError):
            M.write(self.root, expected="f" * 64, files=FILES, gauss=fake_gauss)
        self.assertFalse(os.path.exists(os.path.join(self.d, M.MANIFEST_NAME)))

    def test_pinned_v1_digest(self):
        self.assertTrue(M.FREEZE_V1_DIGEST.startswith("0017b9c0") and M.FREEZE_V1_DIGEST.endswith("d89219"))

    def test_recorded_head_not_ancestor(self):
        self.write()
        p = os.path.join(self.d, M.MANIFEST_NAME)
        with open(p) as fh:
            man = json.load(fh)
        man["git_head"] = "1" * 40
        with open(p, "w") as fh:
            json.dump(man, fh)
        with self.assertRaises(M.ManifestError) as cm:
            self.verify()
        self.assertIn("not an ancestor", str(cm.exception))


class TestCommitted(Repo):
    """Review item 2: the manifest must be committed before the run."""

    def test_untracked_manifest_refused(self):
        self.write(commit=False)
        with self.assertRaises(M.ManifestError) as cm:
            self.verify()
        self.assertIn("is not committed", str(cm.exception))

    def test_modified_after_commit_refused(self):
        self.write()
        p = os.path.join(self.d, M.MANIFEST_NAME)
        with open(p, "a") as fh:
            fh.write("\n")
        with self.assertRaises(M.ManifestError) as cm:
            self.verify()
        self.assertIn("differs from the committed copy", str(cm.exception))

    def test_later_commit_touching_other_file_refused(self):
        self.write()
        with open(os.path.join(self.root, "README.md"), "w") as fh:
            fh.write("later edit\n")
        self.commit("later")
        with self.assertRaises(M.ManifestError) as cm:
            self.verify()
        self.assertIn("README.md changed after the recorded HEAD", str(cm.exception))

    def test_later_commit_of_run_outputs_allowed(self):
        self.write()
        os.makedirs(os.path.join(self.d, "out", "cells"))
        with open(os.path.join(self.d, "out", "cells", "c101.csv"), "w") as fh:
            fh.write("cell\n")
        self.commit("outputs")
        self.verify()


class TestGaussVersion(Repo):
    """Review item 9: the GAUSS version is detected, not asserted."""

    def test_parse_banner(self):
        txt = "\r\n" + BANNER + "\r\n(C)Copyright 1984-2026 Aptech Systems, Inc.\r\n"
        self.assertEqual(M.parse_gauss_banner(txt), BANNER)
        self.assertEqual(M.parse_gauss_banner("no banner here"), "")

    def test_recorded_from_detector(self):
        man = self.write()
        self.assertEqual(man["versions"]["gauss"], BANNER)
        self.assertIn("detected", man["versions"]["gauss_source"])

    def test_detection_failure_refuses_write(self):
        def broken():
            raise M.ManifestError("cannot detect the GAUSS version")
        with self.assertRaises(M.ManifestError):
            M.write(self.root, expected=self.digest, files=FILES, gauss=broken)
        self.assertFalse(os.path.exists(os.path.join(self.d, M.MANIFEST_NAME)))

    def test_missing_executable(self):
        with self.assertRaises(M.ManifestError):
            M.detect_gauss(os.path.join(self.root, "no_such_tgauss.exe"))

    def test_changed_gauss_refused_at_verify(self):
        self.write()
        with self.assertRaises(M.ManifestError) as cm:
            self.verify(gauss=lambda: "GAUSS 26.2.0 (Jan 1 2027, 6000) 64-bit")
        self.assertIn("differs from the recorded", str(cm.exception))


class TestDirtyTree(Repo):
    def assert_refused(self):
        with self.assertRaises(M.ManifestError) as cm:
            M.write(self.root, expected=self.digest, files=FILES, gauss=fake_gauss)
        self.assertIn("REFUSED", str(cm.exception))
        self.assertFalse(os.path.exists(os.path.join(self.d, M.MANIFEST_NAME)))

    def test_unstaged_change(self):
        self.touch("dc2_lib.src")
        self.assert_refused()

    def test_staged_change(self):
        self.touch("dc2_lib.src")
        g(self.root, "add", "-A")
        self.assert_refused()

    def test_untracked_file_anywhere(self):
        with open(os.path.join(self.root, "stray.txt"), "w") as fh:
            fh.write("x")
        self.assert_refused()

    def test_ignored_file_is_not_dirty(self):
        with open(os.path.join(self.root, ".gitignore"), "w") as fh:
            fh.write("scratch/\n")
        self.commit("ignore")
        os.makedirs(os.path.join(self.root, "scratch"))
        with open(os.path.join(self.root, "scratch", "x.txt"), "w") as fh:
            fh.write("x")
        self.write()
        self.verify()


if __name__ == "__main__":
    unittest.main(verbosity=1)
