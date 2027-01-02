"""Negative tests for reissue_o18.py (no GAUSS).

  python -I dev/experiments/o18_stage_d_behaviour/test_reissue_o18.py

Each test reads the committed blobs at HEAD (after the O18 re-issue) and
replaces one blob IN MEMORY (the D-C2.3 tool's blob cache for the chain and
the golden, a patched blob() for D-C2.2), so no file or commit is touched.
A tampered manifest gets a matching sidecar unless the test is about the
sidecar. Forged record fields are tested on terminal manifests (A1, the T2
pre-run manifest, D-C2.2), which no later digest covers, so only the
complete rebuilt record can catch them. Each baseline (no tampering) must pass; every tampered case must
fail. The full `verify` (which also re-hashes every entry and verifies the
O16 and O17 issues at BASE) is run separately.

StockToolTests: the stock dc2_reissue_manifest.py defers its verify and
check to this tool for the O18 fifth issue, and still fails a tampered one.
AuthorizedStateTests (post-merge fix): the rebuild reads only BASE plus the
pinned blobs, never the recorded branch revision (which a squash merge
drops), and the cat-file transport returns the same bytes as `git show`.
"""
import json
import os
import sys
import unittest

sys.path.insert(0, os.path.dirname(os.path.abspath(__file__)))  # -I omits the script directory
import reissue_o18 as o  # noqa: E402

# the O18 issues are current at master 67f4808 (PR #56); stage E (O19) re-issues the
# manifests at HEAD, so these tests read that reachable master commit
REV = os.environ.get("O18_TEST_REV", "67f48088914b027bdc98b60e23d00a60135812b2")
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


def clear_rev():
    # drop only the substituted (REV, path) blobs; blobs at other revisions
    # (the authorized revision, BASE) are real and stay cached
    for k in [k for k in m._blob_cache if k[0] == REV]:
        del m._blob_cache[k]


def failed(bad, prefix):
    return any(b.startswith(prefix) for b in bad)


class ChainTests(unittest.TestCase):
    def setUp(self):
        o.install()

    def tearDown(self):
        clear_rev()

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

    def test_record_entry_blob_forged(self):
        c, man = cload("d1")
        man["reissues"][-1]["entries"]["src/quaids.src"]["blob"] = "0" * 40
        cput("d1", man)
        self.assertTrue(failed(o.chain_verify_rebuild(REV), "d1:"))

    # forged record fields on terminal manifests (A1, T2 pre-run): no later
    # manifest hashes them, so only the complete rebuilt record can catch these
    def forge(self, name, edit):
        c, man = cload(name)
        edit(man["reissues"][-1])
        cput(name, man)
        return failed(o.chain_verify_rebuild(REV), name + ":")

    def test_a1_lines_deleted_forged(self):
        self.assertTrue(self.forge("a1", lambda r: r["entries"]["src/quaids.src"].update(linesDeleted=9999)))

    def test_a1_frozen_base_forged(self):
        self.assertTrue(self.forge("a1", lambda r: r["entries"]["src/quaids.src"].update(frozenBase="0" * 40)))

    def test_a1_hash_form_forged(self):
        self.assertTrue(self.forge("a1", lambda r: r["entries"]["src/quaids.src"].update(hashForm="forged")))

    def test_a1_provenance_forged(self):
        self.assertTrue(self.forge("a1", lambda r: r["entries"]["src/quaidsrobust.src"].update(provenance="x")))

    def test_t2prerun_decision_forged(self):
        self.assertTrue(self.forge("t2prerun", lambda r: r.update(decision="forged decision")))

    def test_t2prerun_git_head_forged(self):
        self.assertTrue(self.forge("t2prerun", lambda r: r.update(gitHead="0" * 40)))

    def test_t2prerun_reach_forged(self):
        self.assertTrue(self.forge("t2prerun", lambda r: r.update(reach="forged reach")))

    def test_t2prerun_extra_field(self):
        self.assertTrue(self.forge("t2prerun", lambda r: r.update(note="added")))

    def test_sidecar_wrong_name(self):
        c = m.cfgs()["a1"]
        side = m.lf(m.blob(REV, c["sidecar"]))
        m._blob_cache[(REV, c["sidecar"])] = side.split(b" ")[0] + b"  wrong.json\n"
        self.assertTrue(failed(o.chain_verify_rebuild(REV), "a1:"))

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

    def forge(self, edit):
        man = self.man()
        edit(man["reissues"][-1])
        self.put(man)
        return o.dc22_verify(REV)

    def test_decision_forged(self):
        self.assertTrue(any("complete expected fifth issue" in b
                            for b in self.forge(lambda r: r.update(decision="forged"))))

    def test_checked_revision_forged(self):
        self.assertTrue(any("complete expected fifth issue" in b
                            for b in self.forge(lambda r: r.update(checkedRevision="0" * 40))))

    def test_reach_forged(self):
        self.assertTrue(any("complete expected fifth issue" in b
                            for b in self.forge(lambda r: r.update(reach="forged"))))

    def test_provenance_forged(self):
        self.assertTrue(any("complete expected fifth issue" in b for b in self.forge(
            lambda r: r["modified"]["src/quaids.src"].update(provenance="forged"))))

    def test_sidecar_digest_then_wrong_name(self):
        data = _real_tblob(REV, DMAN)
        self.over[DSIDE] = f"{t.sha(data)}  wrong.json\n".encode()
        self.assertTrue(any("sidecar" in b for b in o.dc22_verify(REV)))

    def driver(self, name, extra):
        drv = f"{t.HARNESS_DIR}/{name}"
        base = _real_tblob(REV, drv)
        self.assertIsNotNone(base, drv)
        self.over[drv] = base + extra
        return o.dc22_reach(REV)

    def test_harness_driver_calls_changed_proc(self):
        bad = self.driver("dc2_harness.e", b"\ncall quaidsSlutzky(b, i, p, x, c);\n")
        self.assertTrue(any("calls quaidsSlutzky" in b for b in bad))

    def test_harness_driver_calls_changed_proc_uppercase(self):
        bad = self.driver("dc2_harness.e", b"\ncall QUAIDSSLUTZKY(b, i, p, x, c);\n")
        self.assertTrue(any("calls quaidsSlutzky" in b for b in bad))

    def test_harness_driver_calls_legacy_wrapper(self):
        bad = self.driver("dc2_harness.e", b"\ncall quaids(w, d, p, x, z, c);\n")
        self.assertTrue(any(" calls quaids (" in b for b in bad))

    def test_harness_driver_calls_indirect_entry_point(self):
        bad = self.driver("dc2_harness.e", b"\nr = quaidsRobustFullFit(q, w, p, x, c);\n")
        self.assertTrue(any("calls quaidsrobustfullfit" in b.lower() for b in bad))

    def test_extra_allow_listed_call(self):
        bad = self.driver("dc2_lib.src", b"\nq2 = quaidsFit(w, d, lnp, totexp, z, aCtl);\n")
        self.assertTrue(any("calls quaidsFit (3 call(s)" in b for b in bad))

    def test_same_count_argument_substitution(self):
        drv = f"{t.HARNESS_DIR}/dc2_lib.src"
        base = _real_tblob(REV, drv)
        old = b"_quaidsNormalizeWeight(0, nobs,"
        self.assertEqual(base.count(old), 1)
        self.over[drv] = base.replace(old, b"_quaidsNormalizeWeight(seqa(1, 1, nobs), nobs,")
        bad = o.dc22_reach(REV)
        self.assertTrue(any("allow-listed _quaidsnormalizeweight calls differ from BASE" in b for b in bad), bad)
        self.assertTrue(any("differs from BASE" in b for b in bad))
        self.assertTrue(o.dc22_verify(REV))

    def test_allow_listed_driver_other_change(self):
        drv = f"{t.HARNESS_DIR}/dc2_prereq.e"
        self.over[drv] = _real_tblob(REV, drv) + b"\nd = 5;\n"
        self.assertTrue(any("dc2_prereq.e differs from BASE" in b for b in o.dc22_reach(REV)))

    def test_name_in_string_is_not_a_call(self):
        self.assertEqual(self.driver("dc2_harness.e", b'\nprint "see quaidsSlutzky(...)";\n'), [])

    def test_allow_list_has_reasons(self):
        self.assertTrue(o.REACH_ALLOWED)
        for (f, k), (n, why) in o.REACH_ALLOWED.items():
            self.assertTrue(n >= 1 and len(why) > 40, (f, k))


class StockToolTests(DC22Tests.__base__):
    """the stock dc2_reissue_manifest.py defers the fifth issue to this tool
    (keyed on the fifth record's stage and tool) and still fails a tampered one"""

    setUp, tearDown, man, put = DC22Tests.setUp, DC22Tests.tearDown, DC22Tests.man, DC22Tests.put

    def test_stock_verify_defers_ok(self):
        self.assertIs(t._o18(), o)
        self.assertEqual(t.verify(REV), [])

    def test_stock_check_defers_ok(self):
        self.assertEqual(t.check_issue(REV), [])

    def test_stock_verify_forged_fifth_record(self):
        man = self.man()
        man["reissues"][-1]["checkedRevision"] = "0" * 40
        self.put(man)
        self.assertTrue(any("complete expected fifth issue" in b for b in t.verify(REV)))

    def test_stock_check_changed_entry(self):
        man = self.man()
        rel = next(r for r in man["files"] if r not in o.PINNED)
        self.over[rel] = b"tampered\n"
        self.assertTrue(any(rel in b for b in t.check_issue(REV)))

    def test_stock_no_deferral_without_o18_record(self):
        man = self.man()
        man["reissues"][-1]["tool"] = "somewhere/else.py"
        self.assertFalse(t._o18_issue(man))
        self.put(man)
        self.assertTrue(t.verify(REV))


    # review of 7a3dbd0, finding 1: a forged O18 record must not trigger or
    # satisfy a weaker check; the file map comes from BASE plus the pins
    def test_stock_check_fake_o18_record_empty_files(self):
        man = self.man()
        man["files"] = {}
        man["reissues"][-1] = {"stage": "O18", "tool": t.O18_TOOL}
        self.put(man)
        self.assertTrue(t._o18_issue(man))
        self.assertTrue(t.check_issue(REV))
        self.assertTrue(t.check_issue(REV, 5))
        self.assertTrue(any("missing from the committed manifest" in b for b in o.dc22_state(REV)))
        self.assertTrue(t.verify(REV))

    def test_state_dropped_entry(self):
        man = self.man()
        del man["files"]["src/quaidsdata.src"]
        self.put(man)
        self.assertTrue(any("src/quaidsdata.src missing" in b for b in o.dc22_state(REV)))
        self.assertTrue(t.check_issue(REV))

    def test_state_extra_entry(self):
        man = self.man()
        man["files"]["dev/extra.txt"] = "0" * 64
        self.put(man)
        self.assertTrue(any("extra entry dev/extra.txt" in b for b in o.dc22_state(REV)))

    def test_state_unpinned_change_with_updated_digest(self):
        rel = "src/quaidsdata.src"
        self.assertNotIn(rel, o.PINNED)
        self.over[rel] = _real_tblob(REV, rel) + b"\n// changed\n"
        man = self.man()
        man["files"][rel] = t.sha(self.over[rel])
        self.put(man)
        bad = o.dc22_state(REV)
        self.assertTrue(any(f"entry {rel} is not the expected digest" in b for b in bad), bad)
        self.assertTrue(any(f"hash mismatch {rel}" in b for b in bad), bad)
        self.assertTrue(t.check_issue(REV))
        self.assertTrue(t.check_issue(REV, 5))

    # finding 2: the retained v1-r3 copies must be the BASE copies
    def test_stock_verify_r3_deleted(self):
        self.over[f"{o.DC22}/FREEZE_MANIFEST.r3.json"] = None
        bad = t.verify(REV)
        self.assertTrue(any("FREEZE_MANIFEST.r3.json missing" in b for b in bad), bad)
        self.assertTrue(t.check_issue(REV))

    def test_stock_verify_all_retained_hidden(self):
        for rel in o.DC22_RETAINED:
            self.over[rel] = None
        bad = t.verify(REV)
        for rel in o.DC22_RETAINED:
            self.assertTrue(any(f"{rel} missing" in b for b in bad), rel)

    def test_stock_verify_r1_altered(self):
        rel = f"{o.DC22}/FREEZE_MANIFEST.r1.json"
        self.over[rel] = _real_tblob(REV, rel).replace(b"{", b"{ ", 1)
        self.assertTrue(any(f"r1.json at {REV} differs from BASE" in b for b in t.verify(REV)))

    def test_retained_copies_ok(self):
        self.assertEqual(o.dc22_retained(REV), [])


class AuthorizedStateTests(unittest.TestCase):
    """the rebuild needs only BASE and the pinned blobs, never a branch commit"""

    def test_state_is_base_plus_pins(self):
        head, probs = o.authorized_state()
        self.assertEqual(probs, [])
        self.assertEqual(o.GIT("rev-parse", head + "^").strip(), o.BASE)
        self.assertEqual(sorted(o.GIT("diff", "--name-only", o.BASE, head).split()), sorted(o.PINNED))
        for rel, pin in o.PINNED.items():
            self.assertEqual(o.GIT("rev-parse", f"{head}:{rel}").strip(), pin["blob"])

    def test_no_recorded_or_branch_revision_read(self):
        seen = []
        real = {mod: mod.git for mod in (m, t, o.o16.m)}

        def spy(*a, **k):
            seen.append(a)
            return o.GIT(*a, **k)
        try:
            for mod in real:
                mod.git = spy
            o.GIT._memo.clear()
            o.GIT._cat.clear()
            m._blob_cache.clear()
            o.install()
            self.assertEqual(o.chain_verify_rebuild(REV), [])
            self.assertEqual(o.dc22_verify(REV), [])
        finally:
            for mod, g in real.items():
                mod.git = g
        self.assertTrue(seen)
        for a in seen:
            self.assertFalse(any(o.RECORDED_REVISION[:7] in x for x in a), a)

    def test_missing_pinned_blob_is_reported(self):
        saved, state = o.PINNED["src/quaidstrend.src"]["blob"], o.GIT.state
        try:
            o.PINNED["src/quaidstrend.src"]["blob"] = "0" * 40
            o.GIT.state = None
            head, probs = o.authorized_state()
            self.assertIsNone(head)
            self.assertTrue(any("src/quaidstrend.src" in p for p in probs))
            self.assertTrue(any("authorized state" in b for b in o.chain_verify_rebuild(REV)))
        finally:
            o.PINNED["src/quaidstrend.src"]["blob"] = saved
            o.GIT.state = state

    def test_fast_git_matches_subprocess(self):
        import subprocess

        def plain(*a):
            r = subprocess.run(["git", *a], cwd=o.ROOT, capture_output=True)
            return r.stdout if r.returncode == 0 else None

        specs = [f"{o.BASE}:{r}" for r in ("src/quaids.src", "tests/fixtures/g0/g0_print_golden.txt",
                                            "dev/experiments/dc2_size_power_d2/FREEZE_MANIFEST.json",
                                            "src/no_such_file.src")]
        specs += [f"{REV}:{r}" for r in ("src/quaidsrobust.src", o.R4_COPY)]
        specs += [f"{REV}:{r}" for r in o.GIT("ls-tree", "-r", "--name-only", REV, "--", "tests/fixtures/g0/").split()]
        for s in specs:
            want = plain("show", s)
            try:
                got = o.GIT("show", s, binary=True)
            except subprocess.CalledProcessError:
                got = None
            self.assertEqual(got, want, s)
            want = plain("rev-parse", s)
            try:
                got = o.GIT("rev-parse", s).encode()
            except subprocess.CalledProcessError:
                got = None
            self.assertEqual(got, want, s)
        self.assertEqual(o.GIT("rev-parse", REV).strip(), plain("rev-parse", REV).decode().strip())


class GoldenTests(unittest.TestCase):
    def tearDown(self):
        clear_rev()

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
