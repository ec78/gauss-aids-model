"""Negative tests for reissue_o19.py (no GAUSS).

  python -I dev/experiments/o18_stage_d_behaviour/test_reissue_o19.py

Each test reads the committed blobs at HEAD (after the O19 re-issue) and
replaces one blob IN MEMORY (the D-C2.3 tool's blob cache for the chain and
the golden, a patched blob() for D-C2.2), so no file or commit is touched.
A tampered manifest gets a matching sidecar unless the test is about the
sidecar. Forged record fields are tested on terminal manifests (A1, the T2
pre-run manifest, D-C2.2), which no later digest covers, so only the
complete rebuilt record can catch them. Each baseline (no tampering) must pass; every tampered case must
fail. The full `verify` (which also re-hashes every entry and verifies the
O18 issues at BASE) is run separately.
"""
import json
import os
import sys
import unittest

sys.path.insert(0, os.path.dirname(os.path.abspath(__file__)))  # -I omits the script directory
import reissue_o19 as o  # noqa: E402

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
        del man["files"]["src/quaidselas.src"]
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
        self.assertTrue(self.forge("a1", lambda r: r["entries"]["src/quaidselas.src"].update(provenance="x")))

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
        saved = o.PINNED["src/quaidselas.src"]["blob"]
        try:
            o.PINNED["src/quaidselas.src"]["blob"] = "0" * 40
            self.assertTrue(any("not the pinned O19 blob" in b for b in o.chain_verify_rebuild(REV)))
        finally:
            o.PINNED["src/quaidselas.src"]["blob"] = saved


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

    def test_tampered_r5_copy(self):
        r5 = json.loads(_real_tblob(REV, o.R5_COPY))
        r5["tampered"] = 1
        self.over[o.R5_COPY] = t.dump(r5)
        self.assertTrue(any("kept r5" in b for b in o.dc22_verify(REV)))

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
        self.assertTrue(any("complete expected sixth issue" in b
                            for b in self.forge(lambda r: r.update(decision="forged"))))

    def test_checked_revision_forged(self):
        self.assertTrue(any("complete expected sixth issue" in b
                            for b in self.forge(lambda r: r.update(checkedRevision="0" * 40))))

    def test_reach_forged(self):
        self.assertTrue(any("complete expected sixth issue" in b
                            for b in self.forge(lambda r: r.update(reach="forged"))))

    def test_provenance_forged(self):
        self.assertTrue(any("complete expected sixth issue" in b for b in self.forge(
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
        bad = self.driver("dc2_harness.e", b"\nq = quaidsFullFit(d, s, e, p, x, z, c);\n")
        self.assertTrue(any("calls quaidsFullFit" in b for b in bad))

    def test_harness_driver_calls_changed_proc_uppercase(self):
        bad = self.driver("dc2_harness.e", b"\nq = QUAIDSFULLFIT(d, s, e, p, x, z, c);\n")
        self.assertTrue(any("calls quaidsFullFit" in b for b in bad))

    def test_harness_driver_calls_legacy_wrapper(self):
        bad = self.driver("dc2_harness.e", b"\ncall quaids(w, d, p, x, z, c);\n")
        self.assertTrue(any(" calls quaids (" in b for b in bad))

    def test_harness_driver_calls_indirect_entry_point(self):
        bad = self.driver("dc2_harness.e", b"\nr = quaidsWorkflowFit(w, d, p, x, z, c);\n")
        self.assertTrue(any("calls quaidsworkflowfit" in b.lower() for b in bad))

    def test_extra_allow_listed_call(self):
        bad = self.driver("dc2_lib.src", b"\nq2 = quaidsFit(w, d, lnp, totexp, z, aCtl);\n")
        self.assertTrue(any("calls quaidsFit (3 call(s)" in b for b in bad))

    def test_same_count_argument_substitution(self):
        drv = f"{t.HARNESS_DIR}/dc2_prereq.e"
        base = _real_tblob(REV, drv)
        old = b"quaidsControlCreate()"
        self.assertEqual(base.count(old), 1)
        self.over[drv] = base.replace(old, b'quaidsControlCreate(model="aids")')
        bad = o.dc22_reach(REV)
        self.assertTrue(any("allow-listed quaidscontrolcreate calls differ from BASE" in b for b in bad), bad)
        self.assertTrue(any("differs from BASE" in b for b in bad))
        self.assertTrue(o.dc22_verify(REV))

    def test_allow_listed_driver_other_change(self):
        drv = f"{t.HARNESS_DIR}/dc2_prereq.e"
        self.over[drv] = _real_tblob(REV, drv) + b"\nd = 5;\n"
        self.assertTrue(any("dc2_prereq.e differs from BASE" in b for b in o.dc22_reach(REV)))

    def test_name_in_string_is_not_a_call(self):
        self.assertEqual(self.driver("dc2_harness.e", b'\nprint "see quaidsFullFit(...)";\n'), [])

    def test_allow_list_has_reasons(self):
        self.assertTrue(o.REACH_ALLOWED)
        for (f, k), (n, why) in o.REACH_ALLOWED.items():
            self.assertTrue(n >= 1 and len(why) > 40, (f, k))

    def test_harness_driver_bare_deprecated_name(self):
        # a zero-argument procedure named without parentheses is still a call
        bad = self.driver("dc2_harness.e", b"\naCtl = getDefaultQuaidsControl;\n")
        self.assertTrue(any("getdefaultquaidscontrol" in b.lower() for b in bad), bad)
        bad = self.driver("dc2_harness.e", b"\naCtl = GETDEFAULTQUAIDSCONTROL;\n")
        self.assertTrue(any("getdefaultquaidscontrol" in b.lower() for b in bad), bad)


class DriverPresenceTests(unittest.TestCase):
    """a deleted or renamed allow-listed D-C2.4 driver must fail the O19
    reach screen, dc22_verify, the stock check (default and --issue 6),
    the stock verify and the full O19 verify"""
    _real_drivers = staticmethod(o.harness_drivers)

    def setUp(self):
        self.over = {}
        t.blob = lambda rev, rel: self.over[rel] if (rev == REV and rel in self.over) else _real_tblob(rev, rel)
        t.src_tree_at = _real_tree
        self.paths = None
        o.harness_drivers = lambda rev: (self.paths if (rev == REV and self.paths is not None)
                                         else self._real_drivers(rev))

    def tearDown(self):
        o.harness_drivers = self._real_drivers
        t.blob = _real_tblob
        t.src_tree_at = _real_tree

    def test_baseline_ok(self):
        self.assertEqual(o.dc22_reach(REV), [])

    def _remove(self, name, rename_to=None):
        drv = f"{t.HARNESS_DIR}/{name}"
        paths = [q for q in self._real_drivers(REV) if q != drv]
        self.assertEqual(len(paths) + 1, len(self._real_drivers(REV)), drv)
        self.over[drv] = None
        if rename_to:
            new = f"{t.HARNESS_DIR}/{rename_to}"
            self.over[new] = _real_tblob(REV, drv)
            paths.append(new)
        self.paths = paths
        return drv

    def _all_fail(self, drv, full=False):
        msg = f"D-C2.4 harness driver {drv} (present at BASE) is missing at {REV}"
        self.assertIn(msg, o.dc22_reach(REV))
        self.assertIn(msg, o.dc22_verify(REV))
        self.assertTrue(any("not present" in b for b in o.dc22_reach(REV)))
        self.assertIn(msg, t.check_issue(REV))
        self.assertIn(msg, t.check_issue(REV, 6))
        self.assertIn(msg, t.verify(REV))
        if full:
            self.assertIn(msg, o.verify(REV))

    def test_dc2_lib_deleted(self):
        self._all_fail(self._remove("dc2_lib.src"), full=True)

    def test_dc2_prereq_deleted(self):
        self._all_fail(self._remove("dc2_prereq.e"), full=True)

    def test_dc2_lib_renamed(self):
        drv = self._remove("dc2_lib.src", rename_to="dc2_lib_v2.src")
        self._all_fail(drv, full=True)
        # the renamed copy's calls are not allow-listed under the new name
        self.assertTrue(any("dc2_lib_v2.src calls quaidsFit" in b for b in o.dc22_reach(REV)))

    def test_dc2_prereq_renamed(self):
        drv = self._remove("dc2_prereq.e", rename_to="dc2_prereq_v2.e")
        self._all_fail(drv, full=True)
        self.assertTrue(any("dc2_prereq_v2.e calls quaidsFit" in b for b in o.dc22_reach(REV)))

    def test_allow_listed_calls_removed_from_driver(self):
        # the driver stays, its allow-listed calls are edited out: the after-loop comparison sees it
        drv = f"{t.HARNESS_DIR}/dc2_prereq.e"
        self.over[drv] = _real_tblob(REV, drv).replace(b"quaidsFit(", b"quaidsFitX(")
        self.assertTrue(any("dc2_prereq.e: quaidsfit x2 not present" in b for b in o.dc22_reach(REV)))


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
        self.assertTrue(any("differs from BASE" in b for b in o.golden_verify(REV)))

    def test_notice_added(self):
        g = self.lines(o.GOLDEN)
        g.insert(3, "NOTE: getDefaultQuaidsControl() is deprecated and will be removed in 1.0.0; use "
                    "quaidsControlCreate() instead (shown once per session).")
        self.put(o.GOLDEN, g)
        self.assertTrue(any("differs from BASE" in b for b in o.golden_verify(REV)))

    def test_kept_copy_tampered(self):
        g = self.lines(o.GOLDEN_KEPT)
        g[5] = "tampered"
        self.put(o.GOLDEN_KEPT, g)
        self.assertTrue(any("pre-O18" in b or "differs from BASE" in b for b in o.golden_verify(REV)))


class StateTests(unittest.TestCase):
    """the authorized state is BASE plus exactly the pins: no branch commit"""
    def test_state_is_base_plus_pins(self):
        st, probs = o.authorized_state()
        self.assertEqual(probs, [])
        self.assertEqual(o.GIT("rev-parse", st + "^").strip(), o.BASE)
        diff = [x for x in o.GIT("diff", "--name-only", o.BASE, st).splitlines() if x]
        self.assertEqual(sorted(diff), sorted(o.PINNED))
        for rel, pin in o.PINNED.items():
            self.assertEqual(o.blob_id(st, rel), pin["blob"])

    def test_head_matches_state(self):
        # REV is after the re-issue commit: everything but the re-issue outputs
        self.assertEqual(o.state_matches(REV, reissued=True), [])

    def test_reissue_outputs_differ_from_state(self):
        # the strict pre-re-issue form does see the re-issued manifests
        bad = o.state_matches(REV)
        self.assertTrue(bad)
        self.assertTrue(all(b.split(" at ")[0] in o.reissue_outputs() for b in bad))

    def test_base_on_master_history(self):
        o.GIT("merge-base", "--is-ancestor", o.BASE, REV)

    def test_recorded_revision_forged(self):
        saved = o.RECORDED_REVISION
        try:
            o.RECORDED_REVISION = "0" * 40
            self.assertTrue(any("complete expected sixth issue" in b for b in o.dc22_verify(REV)))
        finally:
            o.RECORDED_REVISION = saved


class FrozenScanTests(unittest.TestCase):
    """frozen_scan on one file with its blob substituted in memory"""
    def setUp(self):
        self.over = {}
        t.blob = lambda rev, rel: self.over[rel] if (rev == REV and rel in self.over) else _real_tblob(rev, rel)

    def tearDown(self):
        t.blob = _real_tblob

    def scan(self, rel, extra):
        base = _real_tblob(REV, rel)
        self.assertIsNotNone(base, rel)
        self.over[rel] = base + extra
        return o.frozen_scan(REV, files=[rel])

    F = "dev/experiments/convergence-anderson/slutzky_eig_check.e"
    T = "dev/experiments/dc4_4_validation/timing_h10000.e"

    def test_baseline_ok(self):
        self.assertEqual(o.frozen_scan(REV, files=[self.F, self.T, "tests/quaids_exogenous_test.e"]), [])

    def test_deprecated_call(self):
        self.assertTrue(any("calls getDefaultQuaidsControl" in b
                            for b in self.scan(self.F, b"\nc = getDefaultQuaidsControl();\n")))

    def test_deprecated_call_mixed_case(self):
        self.assertTrue(any("calls quaidsSetHomogeneity" in b
                            for b in self.scan(self.F, b"\nc = QuaidsSETHomogeneity(c, 0);\n")))

    def test_reordered_call(self):
        self.assertTrue(any("calls quaidsFullFit" in b
                            for b in self.scan(self.F, b"\nq = quaidsFullFit(d, s, p, x, z, e, c);\n")))

    def test_model_keyword(self):
        self.assertTrue(any("quaidsControlCreate(model=" in b
                            for b in self.scan(self.F, b'\nc = quaidsControlCreate(model="la-aids");\n')))

    def test_othnam_nonempty(self):
        self.assertTrue(any("othnam" in b for b in self.scan(self.F, b'\naCtl.othnam = "Food";\n')))

    def test_othnam_empty_ok(self):
        self.assertEqual(self.scan(self.F, b'\naCtl.othnam = "";\n'), [])

    def test_new_field(self):
        self.assertTrue(any("goodNames" in b for b in self.scan(self.F, b"\naCtl.goodNames = 0;\n")))

    def test_bare_deprecated_constructor(self):
        # `aCtl = getDefaultQuaidsControl;` runs the procedure (and its notice) without parentheses
        self.assertTrue(any("getDefaultQuaidsControl" in b
                            for b in self.scan(self.F, b"\naCtl = getDefaultQuaidsControl;\n")))

    def test_bare_deprecated_constructor_mixed_case(self):
        self.assertTrue(any("getDefaultQuaidsControl" in b
                            for b in self.scan(self.F, b"\naCtl = GetDefaultQUAIDSControl;\n")))

    def test_bare_quaids_control_create_ok(self):
        # the bare zero-argument constructor is permitted (unchanged, silent)
        self.assertEqual(self.scan(self.F, b"\naCtl = quaidsControlCreate;\n"), [])

    def test_bare_next_to_permitted_constructor(self):
        bad = self.scan(self.F, b"\naCtl = quaidsControlCreate;\nbCtl = getDefaultQuaidsControl;\n")
        self.assertEqual(len([b for b in bad if "getDefaultQuaidsControl" in b]), 1, bad)
        self.assertFalse(any("quaidsControlCreate" in b for b in bad), bad)

    def test_bare_name_in_comment_or_string_ignored(self):
        self.assertEqual(self.scan(self.F, b'\n// aCtl = getDefaultQuaidsControl;\n'
                                           b'print "getDefaultQuaidsControl";\n'), [])

    def test_bare_name_in_definition_ignored(self):
        self.assertEqual(self.scan(self.F, b"\nproc (1) = getDefaultQuaidsControl;\nretp(0);\nendp;\n"), [])

    def test_comment_and_string_ignored(self):
        self.assertEqual(self.scan(self.F, b'\n// quaidsFull(d)\nprint "quaidsSetHomogeneity(a, 0)";\n'), [])

    def test_extra_allow_listed_call(self):
        bad = self.scan(self.T, b"\nr = quaidsScenarioReplicateFit(a, b);\n")
        self.assertTrue(any("allow-listed for 1" in b for b in bad))
        self.assertTrue(any("differs from BASE" in b for b in bad))

    def test_allow_listed_file_other_change(self):
        self.assertTrue(any("differs from BASE" in b for b in self.scan(self.T, b"\nd = 5;\n")))

    def test_allow_list_has_reasons(self):
        for (p, k), (n, why) in o.SCAN_ALLOWED.items():
            self.assertTrue(n >= 1 and len(why) > 40, (p, k))


if __name__ == "__main__":
    unittest.main(verbosity=2)
