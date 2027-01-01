"""Negative tests for the O17 (stage C) fourth re-issue of the D-C2.2 freeze
manifest, dc2_reissue_manifest.py (no GAUSS).

  python -I dev/experiments/dc2_size_power_d2/test_dc2_reissue_o17.py

Each test reads the committed blobs at REV (177816f, the last O17-current
commit) and
replaces one blob IN MEMORY (a patched blob()), so no file or commit is
touched. A tampered manifest always gets a sidecar that matches it. The
baseline (no tampering) must pass `verify`; every tampered case must fail
with the expected problem.
"""
import json
import os
import sys
import unittest

sys.path.insert(0, os.path.dirname(os.path.abspath(__file__)))  # -I omits the script directory
import dc2_reissue_manifest as t  # noqa: E402

# The last commit where the O17 issue is the current one (O18 re-issued
# these manifests after it; dev/experiments/o18_stage_d_behaviour/
# reissue_o18.py verifies the O17 state here and chains O18 to it).
REV = os.environ.get("O17_TEST_REV", "177816f52dbf339fb98c05af09dd4ada04ea0c2d")
MAN = f"{t.REL_DIR}/FREEZE_MANIFEST.json"
SIDE = f"{t.REL_DIR}/FREEZE_MANIFEST.sha256"
R3 = f"{t.REL_DIR}/FREEZE_MANIFEST.r3.json"
_real_blob = t.blob
_real_tree = t.src_tree_at


class O17Tests(unittest.TestCase):
    def setUp(self):
        self.over = {}
        t.blob = lambda rev, rel: self.over[rel] if rel in self.over else _real_blob(rev, rel)
        t.src_tree_at = _real_tree

    def tearDown(self):
        t.blob = _real_blob
        t.src_tree_at = _real_tree

    def man(self):
        return json.loads(_real_blob(REV, MAN))

    def put_manifest(self, man):
        data = t.dump(man)
        self.over[MAN] = data
        self.over[SIDE] = f"{t.sha(data)}  FREEZE_MANIFEST.json\n".encode()

    def problems(self):
        return t.check(REV, verbose=False)[0]

    def test_baseline_ok(self):
        self.assertEqual(t.verify(REV), [])
        self.assertEqual(self.problems(), [])

    def test_four_records(self):
        recs = self.man()["reissues"]
        self.assertEqual(len(recs), 4)
        self.assertEqual(recs[3]["previousManifestSha256"], t.R3_DIGEST)
        self.assertEqual(sorted(recs[3]["added"]), sorted(t.ADDED_O17))

    def test_changed_added_file(self):
        rel = "src/quaidspost.src"
        self.over[rel] = _real_blob(REV, rel) + b"\n// tamper\n"
        self.assertTrue(any(p.startswith(rel + ": O17 added file") for p in self.problems()))

    def test_extra_src_file(self):
        t.src_tree_at = lambda rev: sorted(_real_tree(rev) + ["src/quaidsunapproved.src"])
        self.assertTrue(any("quaidsunapproved.src: new file under src/" in p for p in self.problems()))

    def test_frozen_file_names_added_proc(self):
        # a frozen src file that names a new proc: shadowing / reach
        rel = "src/quaidsutil.src"
        self.over[rel] = _real_blob(REV, rel) + b"\n// quaidsEvalPoint\n"
        self.assertTrue(any("occur in the frozen set" in p and "quaidsEvalPoint" in p for p in self.problems()))

    def test_harness_driver_names_added_file(self):
        drivers = [p for p in t.git("ls-tree", "--name-only", REV, "--", t.HARNESS_DIR + "/").splitlines()
                   if p.lower().endswith(t.HARNESS_EXT)]
        rel = drivers[0]
        self.over[rel] = _real_blob(REV, rel) + b"\n// quaidsslutzkyfit\n"
        self.assertTrue(any(p.startswith("O17 harness screen:") for p in self.problems()))

    def test_dropped_added_entry(self):
        man = self.man()
        del man["files"]["src/quaidsdata.src"]
        del man["reissues"][3]["added"]["src/quaidsdata.src"]
        self.put_manifest(man)
        self.assertNotEqual(t.verify(REV), [])

    def test_changed_earlier_entry(self):
        man = self.man()
        man["files"]["src/quaids.src"] = "0" * 64
        self.put_manifest(man)
        self.assertTrue(any("third-issue entry src/quaids.src" in b for b in t.verify(REV)))

    def test_deleted_older_entry(self):
        # an entry of the third issue (here a v1 entry) removed from the
        # current manifest, sidecar recomputed, O17 record and kept r3 intact
        man = self.man()
        del man["files"]["src/quaidsutil.src"]
        self.put_manifest(man)
        bad = t.verify(REV)
        self.assertTrue(any("third-issue entry src/quaidsutil.src changed or removed" in b for b in bad), bad)

    def test_deleted_older_added_entry(self):
        # the first re-issue's addition (src/quaidsscenario.src) removed
        man = self.man()
        del man["files"]["src/quaidsscenario.src"]
        self.put_manifest(man)
        bad = t.verify(REV)
        self.assertTrue(any("third-issue entry src/quaidsscenario.src changed or removed" in b for b in bad), bad)

    def test_unapproved_addition(self):
        man = self.man()
        man["files"]["src/quaidsother.src"] = "1" * 64
        man["reissues"][3]["added"]["src/quaidsother.src"] = {"sha256": "1" * 64}
        self.put_manifest(man)
        self.assertTrue(any("O17 additions" in b for b in t.verify(REV)))

    def test_tampered_r3_copy(self):
        r3 = json.loads(_real_blob(REV, R3))
        r3["files"]["src/quaids.src"] = "2" * 64
        self.over[R3] = t.dump(r3)
        self.assertTrue(any("kept r3 copy" in b for b in t.verify(REV)))

    def test_sidecar_mismatch(self):
        self.over[SIDE] = ("3" * 64 + "  FREEZE_MANIFEST.json\n").encode()
        self.assertTrue(any("sidecar" in b for b in t.verify(REV)))

    def test_issue3_state_rejects_new_files(self):
        # the O16 state (issue 3) does not know the four files: the src/ tree check fails
        probs = t.check(REV, verbose=False, o16=True, o17=False)[0]
        self.assertTrue(any("new file under src/" in p for p in probs))


if __name__ == "__main__":
    unittest.main(verbosity=2)
