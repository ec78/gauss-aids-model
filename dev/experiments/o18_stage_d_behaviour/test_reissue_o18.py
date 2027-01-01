"""Negative tests for reissue_o18.py (no GAUSS).

  python -I dev/experiments/o18_stage_d_behaviour/test_reissue_o18.py

Each test reads the committed blobs at HEAD (after the O18 re-issue) and
replaces one blob IN MEMORY (the D-C2.3 tool's blob cache for the chain and
the golden, a patched blob() for D-C2.2), so no file or commit is touched.
A tampered manifest gets a matching sidecar unless the test is about the
sidecar. Each baseline (no tampering) must pass; every tampered case must
fail. The full `verify` (which also re-hashes every entry and verifies the
O16 and O17 issues at BASE) is run separately.
"""
import json
import os
import sys
import unittest

sys.path.insert(0, os.path.dirname(os.path.abspath(__file__)))  # -I omits the script directory
import reissue_o18 as o  # noqa: E402

REV = "HEAD"
m, t = o.m, o.t
DMAN = f"{o.DC22}/FREEZE_MANIFEST.json"
DSIDE = f"{o.DC22}/FREEZE_MANIFEST.sha256"
_real_tblob = t.blob
_real_tree = t.src_tree_at


def cload(name):
    c = m.cfgs()[name]
    return c, json.loads(m.lf(m.blob(REV, c["path"])))


def cput(name, man, sidecar=True):
    c = m.cfgs()[name]
    data = m.dump(man, c["sort"])
    m._blob_cache[(REV, c["path"])] = data
    if c["sidecar"] and sidecar:
        m._blob_cache[(REV, c["sidecar"])] = m.sidecar_text(m.sha(data), c["path"])


def failed(bad, prefix):
    return any(b.startswith(prefix) for b in bad)


class ChainTests(unittest.TestCase):
    def setUp(self):
        o.install()

    def tearDown(self):
        m._blob_cache.clear()

    def test_baseline_ok(self):
        self.assertEqual(o.chain_verify_rebuild(REV), [])

    def test_removed_pinned_entry(self):
        c, man = cload("a1")
        del man["files"]["src/quaidsrobust.src"]
        cput("a1", man)
        self.assertTrue(failed(o.chain_verify_rebuild(REV), "a1:"))

    def test_unrelated_rehash(self):
        c, man = cload("d2")
        rel = next(r for r in man["files"] if r not in o.PINNED and not r.endswith((".json", ".sha256")))
        man["files"][rel] = "f" * 64
        man["reissues"][-1]["entries"][rel] = dict(kind="pinned-modification", old="x", new="f" * 64)
        cput("d2", man)
        self.assertTrue(failed(o.chain_verify_rebuild(REV), "d2:"))

    def test_pinned_entry_wrong_digest(self):
        c, man = cload("d5")
        man["files"]["src/quaids.sdf"] = "0" * 64
        cput("d5", man)
        self.assertTrue(failed(o.chain_verify_rebuild(REV), "d5:"))

    def test_omitted_o18_record(self):
        c, man = cload("sym")
        man["reissues"] = man["reissues"][:-1]
        cput("sym", man)
        self.assertTrue(failed(o.chain_verify_rebuild(REV), "sym:"))

    def test_extra_record(self):
        c, man = cload("t2")
        man["reissues"].append(dict(man["reissues"][-1]))
        cput("t2", man)
        self.assertTrue(failed(o.chain_verify_rebuild(REV), "t2:"))

    def test_kept_copy_tampered(self):
        c = m.cfgs()["anderson"]
        kept = json.loads(m.lf(m.blob(REV, o.copy_path(c))))
        kept["tampered"] = 1
        m._blob_cache[(REV, o.copy_path(c))] = m.dump(kept, c["sort"])
        self.assertTrue(failed(o.chain_verify_rebuild(REV), "anderson:"))

    def test_sidecar_mismatch(self):
        c, man = cload("a1")
        man["reissues"][-1]["date"] = "1999-01-01"
        cput("a1", man, sidecar=False)
        self.assertTrue(failed(o.chain_verify_rebuild(REV), "a1:"))

    def test_record_entry_deletions_forged(self):
        c, man = cload("d1")
        man["reissues"][-1]["entries"]["src/quaids.src"]["blob"] = "0" * 40
        cput("d1", man)
        self.assertTrue(failed(o.chain_verify_rebuild(REV), "d1:"))

    def test_wrong_source_blob(self):
        saved = o.PINNED["src/quaidsslutzky.src"]["blob"]
        try:
            o.PINNED["src/quaidsslutzky.src"]["blob"] = "0" * 40
            self.assertTrue(any("not the pinned O18 blob" in b for b in o.chain_verify_rebuild(REV)))
        finally:
            o.PINNED["src/quaidsslutzky.src"]["blob"] = saved


class DC22Tests(unittest.TestCase):
    def setUp(self):
        self.over = {}
        t.blob = lambda rev, rel: self.over[rel] if (rev == REV and rel in self.over) else _real_tblob(rev, rel)
        t.src_tree_at = _real_tree

    def tearDown(self):
        t.blob = _real_tblob
        t.src_tree_at = _real_tree

    def man(self):
        return json.loads(_real_tblob(REV, DMAN))

    def put(self, man, sidecar=True):
        data = t.dump(man)
        self.over[DMAN] = data
        if sidecar:
            self.over[DSIDE] = f"{t.sha(data)}  FREEZE_MANIFEST.json\n".encode()

    def test_baseline_ok(self):
        self.assertEqual(o.dc22_verify(REV), [])

    def test_changed_unpinned_entry(self):
        man = self.man()
        rel = next(r for r in man["files"] if r not in o.PINNED)
        man["files"][rel] = "0" * 64
        self.put(man)
        self.assertTrue(o.dc22_verify(REV))

    def test_dropped_pinned_entry(self):
        man = self.man()
        del man["files"]["src/quaidstests.src"]
        self.put(man)
        self.assertTrue(o.dc22_verify(REV))

    def test_record_modification_tampered(self):
        man = self.man()
        man["reissues"][-1]["modified"]["src/quaids.src"]["sha256"] = "0" * 64
        self.put(man)
        self.assertTrue(o.dc22_verify(REV))

    def test_extra_src_file(self):
        t.src_tree_at = lambda rev: sorted(_real_tree(rev) + (["src/quaidsunapproved.src"] if rev == REV else []))
        self.assertTrue(any("src/ tree" in b for b in o.dc22_verify(REV)))

    def test_tampered_r4_copy(self):
        r4 = json.loads(_real_tblob(REV, o.R4_COPY))
        r4["tampered"] = 1
        self.over[o.R4_COPY] = t.dump(r4)
        self.assertTrue(any("kept r4" in b for b in o.dc22_verify(REV)))

    def test_two_o18_records(self):
        man = self.man()
        man["reissues"].append(man["reissues"][-1])
        self.put(man)
        self.assertTrue(o.dc22_verify(REV))

    def test_sidecar_mismatch(self):
        man = self.man()
        man["reissues"][-1]["date"] = "1999-01-01"
        self.put(man, sidecar=False)
        self.assertTrue(any("sidecar" in b for b in o.dc22_verify(REV)))

    def test_harness_driver_calls_changed_proc(self):
        drv = f"{t.HARNESS_DIR}/dc2_harness.e"
        base = _real_tblob(REV, drv)
        self.assertIsNotNone(base, drv)
        self.over[drv] = base + b"\ncall quaidsSlutzky(b, i, p, x, c);\n"
        self.assertTrue(any("calls quaidsSlutzky" in b for b in o.dc22_verify(REV)))


class GoldenTests(unittest.TestCase):
    def tearDown(self):
        m._blob_cache.clear()

    def lines(self, rel):
        return m.lf(m.blob(REV, rel)).decode().split("\n")

    def put(self, rel, lines):
        m._blob_cache[(REV, rel)] = "\n".join(lines).encode()

    def test_baseline_ok(self):
        self.assertEqual(o.golden_verify(REV), [])

    def test_changed_line(self):
        g = self.lines(o.GOLDEN)
        g[10] = g[10] + " "
        self.put(o.GOLDEN, g)
        self.assertTrue(any("two warning blocks" in b for b in o.golden_verify(REV)))

    def test_block_moved(self):
        g = self.lines(o.GOLDEN)
        blk = g[347:351]
        g = g[:347] + g[351:352] + blk + g[352:]
        self.put(o.GOLDEN, g)
        self.assertTrue(any("two warning blocks" in b for b in o.golden_verify(REV)))

    def test_kept_copy_tampered(self):
        g = self.lines(o.GOLDEN_KEPT)
        g[5] = "tampered"
        self.put(o.GOLDEN_KEPT, g)
        self.assertTrue(any("kept pre-O18 copy" in b for b in o.golden_verify(REV)))


if __name__ == "__main__":
    unittest.main(verbosity=2)
