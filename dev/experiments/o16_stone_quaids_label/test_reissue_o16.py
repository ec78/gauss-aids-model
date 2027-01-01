"""Negative tests for reissue_o16.py verify_rebuild (no GAUSS).

  python -I dev/experiments/o16_stone_quaids_label/test_reissue_o16.py

Each test reads the committed blobs at REV (177816f, the last O16-current
commit), then
replaces a manifest and its sidecar IN MEMORY (the tool's blob cache), so
the sidecar always matches the tampered manifest, and expects
verify_rebuild to fail. The baseline (no tampering) must pass. Uses
verify_rebuild only: the full verify also re-hashes every entry (slow) and
is run separately.
"""
import json
import os
import sys
import unittest

sys.path.insert(0, os.path.dirname(os.path.abspath(__file__)))  # -I omits the script directory
import reissue_o16 as t  # noqa: E402

# The last commit where the O16 issue is the current one (O18 re-issued
# these manifests after it; dev/experiments/o18_stage_d_behaviour/
# reissue_o18.py verifies the O16 state here and chains O18 to it).
REV = os.environ.get("O16_TEST_REV", "177816f52dbf339fb98c05af09dd4ada04ea0c2d")


def load(name):
    c = t.m.cfgs()[name]
    return c, json.loads(t.m.lf(t.m.blob(REV, c["path"])))


def put(name, man):
    """store a tampered manifest and a sidecar that matches it"""
    c = t.m.cfgs()[name]
    data = t.m.dump(man, c["sort"])
    t.m._blob_cache[(REV, c["path"])] = data
    if c["sidecar"]:
        t.m._blob_cache[(REV, c["sidecar"])] = t.m.sidecar_text(t.m.sha(data), c["path"])


class RebuildTests(unittest.TestCase):
    def setUp(self):
        t.install()

    def test_baseline_ok(self):
        self.assertEqual(t.verify_rebuild(REV), [])

    def test_removed_entry(self):
        # the reviewer's case: drop src/quaids.src from A1, recompute the sidecar,
        # keep the O16 record and the kept copy
        c, man = load("a1")
        del man["files"]["src/quaids.src"]
        put("a1", man)
        bad = t.verify_rebuild(REV)
        self.assertTrue(any(b.startswith("a1:") for b in bad), bad)

    def test_removed_entry_and_record_entry(self):
        c, man = load("a1")
        del man["files"]["src/quaids.src"]
        del man["reissues"][-1]["entries"]["src/quaids.src"]
        put("a1", man)
        self.assertTrue(any(b.startswith("a1:") for b in t.verify_rebuild(REV)))

    def test_unrelated_rehash(self):
        # another frozen entry rehashed, with a matching (forged) record entry
        c, man = load("a1")
        rel = "tests/quaidsdgp.src"
        old = man["files"][rel]
        man["files"][rel] = "0" * 64
        man["reissues"][-1]["entries"][rel] = dict(kind="pinned-modification", old=old, new="0" * 64)
        put("a1", man)
        self.assertTrue(any(b.startswith("a1:") for b in t.verify_rebuild(REV)))

    def test_unrelated_rehash_without_record(self):
        c, man = load("d2")
        rel = next(r for r in man["files"] if r not in t.PINNED and not r.endswith((".json", ".sha256")))
        man["files"][rel] = "f" * 64
        put("d2", man)
        self.assertTrue(any(b.startswith("d2:") for b in t.verify_rebuild(REV)))

    def test_omitted_pin_record_entry(self):
        # the source digest is substituted, but the record omits the pinned entry
        c, man = load("t2")
        del man["reissues"][-1]["entries"]["src/quaids.src"]
        put("t2", man)
        self.assertTrue(any(b.startswith("t2:") for b in t.verify_rebuild(REV)))

    def test_omitted_o16_record(self):
        c, man = load("sym")
        man["reissues"] = man["reissues"][:-1]
        put("sym", man)
        self.assertTrue(any(b.startswith("sym:") for b in t.verify_rebuild(REV)))

    def test_history_rewritten(self):
        c, man = load("d5")
        man["reissues"][0]["date"] = "1999-01-01"
        put("d5", man)
        self.assertTrue(any(b.startswith("d5:") for b in t.verify_rebuild(REV)))

    def test_extra_top_level_key(self):
        c, man = load("anderson")
        man["extra"] = 1
        put("anderson", man)
        self.assertTrue(any(b.startswith("anderson:") for b in t.verify_rebuild(REV)))

    def test_chain_member_tampered(self):
        # a tampered d1 fails the rebuild itself. The rebuild chains d2 off
        # d1's EXPECTED digest, so d2 is not flagged again here; the full
        # verify's re-hash of d2's d1 entry (D-C2.3 verify) catches that too.
        c, man = load("d1")
        man["sourceBaseCommit"] = "tampered"
        put("d1", man)
        bad = t.verify_rebuild(REV)
        self.assertTrue(any(b.startswith("d1:") for b in bad), bad)
        self.assertTrue(any("d2: hash mismatch dev/experiments/pr202_stability_d1/MANIFEST.json" in b
                            for b in t.m.verify(REV)))

    def test_wrong_source_blob(self):
        saved = t.PINNED["src/quaids.src"]["blob"]
        try:
            t.PINNED["src/quaids.src"]["blob"] = "0" * 40
            self.assertTrue(any("not the pinned O16 blob" in b for b in t.verify_rebuild(REV)))
        finally:
            t.PINNED["src/quaids.src"]["blob"] = saved


if __name__ == "__main__":
    unittest.main(verbosity=2)
