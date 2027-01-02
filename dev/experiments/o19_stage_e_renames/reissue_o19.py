"""Pinned re-issue of every freeze manifest that hashes a file changed by
stage E of the fresh-user audit (renames and signature changes with a
deprecation path; owner decision O19, 2027-01-01).

EXPERIMENT ONLY. Stage E edits fifteen src/ files. Every old name, control
member and signature keeps working, with the same results, until 1.0.0.
The O18 pattern is kept: each changed file is pinned by content on both
sides (git blob id and LF SHA-256, before at BASE and after at REV), every
previous manifest is kept, and `verify` rebuilds each re-issued manifest
from its kept copy with only the permitted substitutions and one O19
record and requires byte equality. A pinned file may delete lines (a
renamed proc keeps its old name as a wrapper); a drift in any file that is
not pinned still fails. No src/ file is added (D-C2.2 requires the src/
tree membership of BASE).

Two manifest families, as under O18:

  * the D-C2.3 chain plus A1 and TVP T2, through the frozen D-C2.3 tool
    dev/experiments/dc2_exogenous/reissue_frozen_manifests.py, imported
    unchanged. The pinned files they hash: src/quaids.sdf, src/quaids.src,
    src/quaidselas.src and src/quaidsutil.src. Kept copies:
    <stem>.pre-o19.json next to the manifest; symmetry
    SYM_FREEZE_MANIFEST.v5.json; the T2 pair in kept/ here;
  * D-C2.2 (dev/experiments/dc2_size_power_d2/FREEZE_MANIFEST.json, which
    hashes the whole src/ tree): a sixth issue with all fifteen pins,
    through dc2_reissue_manifest.py, imported unchanged. The fifth issue
    (O18) is kept as FREEZE_MANIFEST.r5.json.

The authorized state (squash-safe, as O18 after PR #56). The re-issue
ran at the clean branch commit RECORDED_REVISION and every O19 record names
it (`gitHead`, D-C2.2 `checkedRevision`), but the verifier never reads it
(a squash merge drops it). Every rebuild reads AUTHORIZED STATE = BASE's
tree with exactly the PINNED blobs substituted: a commit object made in the
O18 transport's private temporary object directory, parent BASE, nothing
written to the repository. The re-issue builds from that same state (after
checking at HEAD that no hashed file differs from it), so the records are a
function of BASE (on master) and the pinned blobs only. The D-C2.2 file map
is derived from BASE's fifth issue plus the pins, never from the candidate,
and the retained v1-r4 copies must be the BASE copies byte for byte.

The earlier issues are verified at BASE (master 67f4808, where the O18
issues are current): `verify` runs the O18 verify at BASE (which itself
runs the O16, D-C2.3 and D-C2.2 verifies at O18's base 177816f), then
checks that each kept pre-O19 copy is that BASE manifest byte for byte.
All git reads go through O18's cat-file transport (reissue_o18.GIT).

G0 print golden: stage E does not change it. The bare quaidsControlCreate()
call that tests/quaidsg0print.src makes inside its output capture prints
nothing (the notices are on the deprecated names only), so
tests/fixtures/g0/g0_print_golden.txt must stay the O18 golden, blob for
blob; `verify` checks that.

Frozen callers (frozen_scan): every .e/.src/.inc file under dev/experiments
and dev/prototypes, and every tests/ or examples/ file a manifest hashes,
is screened case-insensitively (comments and string contents stripped) for
calls of a renamed or re-signed public name; only the allow-listed calls
(exact count, file unchanged from BASE) pass. Every frozen
quaidsControlCreate call must have no arguments, no frozen file may assign
a non-empty quaidsControl othnam, and none may name the new control fields.

Usage (git on PATH; hashes committed blobs, never the working tree):
  python -I dev/experiments/o19_stage_e_renames/reissue_o19.py check   [--rev REV]
  python -I dev/experiments/o19_stage_e_renames/reissue_o19.py reissue --decision TEXT --date YYYY-MM-DD
  python -I dev/experiments/o19_stage_e_renames/reissue_o19.py verify  [--rev REV]
  python -I dev/experiments/o19_stage_e_renames/reissue_o19.py pins    [--rev REV]   (prints the PINNED block)
Negative tests: test_reissue_o19.py (no GAUSS).
"""
import argparse
import importlib.util
import json
import os
import re
import subprocess
import sys

HERE = os.path.dirname(os.path.abspath(__file__))
ROOT = os.path.normpath(os.path.join(HERE, "..", "..", ".."))
REL_DIR = "dev/experiments/o19_stage_e_renames"
TOOL = f"{REL_DIR}/reissue_o19.py"
STAGE = "O19"
# master commit where the O18 issues (chain and D-C2.2) are current: PR #56,
# the O18 post-merge fix (its tree equals the stage D merge 4e447ab in src/
# and every manifest)
BASE = "67f48088914b027bdc98b60e23d00a60135812b2"
# the clean branch HEAD the O19 re-issue ran at, named by every O19 record;
# never read (see "The authorized state")
RECORDED_REVISION = "68d567d189812b83cc888e08fd89b56c9db05a96"


def _load(name, rel):
    if name in sys.modules:
        return sys.modules[name]
    spec = importlib.util.spec_from_file_location(name, os.path.join(ROOT, rel))
    mod = importlib.util.module_from_spec(spec)
    sys.modules[name] = mod
    spec.loader.exec_module(mod)
    return mod


o18 = _load("reissue_o18", "dev/experiments/o18_stage_d_behaviour/reissue_o18.py")
m, t = o18.m, o18.t   # the same D-C2.3 and D-C2.2 tool modules O18 uses
GIT = o18.GIT         # O18's read-only cat-file transport (m.git and t.git are it)

# BEGIN PINS (content pins: git blob id and SHA-256 of the LF bytes, at BASE and after)
PINNED = {
    "src/quaids.sdf": dict(old_blob="f812d8f3465d74233dff3a6f614489ca74ad5b59", old_sha256="600c28dcf7382f89b6341ab813c966b3511270d30266ef1afaf3757ce2bc5a6c",
        blob="6816429278a5ecc7cf414b6ac2d744fce09114c4", sha256="327485b8312042e3abe5eb6542fabb41b0829c39a8345118dd08bc350646c2f4"),
    "src/quaids.src": dict(old_blob="d37d19cc5da1b5232aad184082d25d5283eca8be", old_sha256="5df1615954ad43018a57865a73da6a04d2d09ff55864603e3a1daca2e9106085",
        blob="082e36fc5f0e49a3a56a463cf6930a5beb3863fb", sha256="1704efa54c6513f47c37ea5024d33a45ef2295a4193283b18052f9516bde296c"),
    "src/quaidscurvature.src": dict(old_blob="595b92b4e96933106beba98262ffdbecacf74fd8", old_sha256="9dc6c3aea3c15929786f01fcf594f0cc0d92e9c985ea94a0929905e9cc67bc06",
        blob="08e3add75f04be8bc4a2b08e3ef4932de517593e", sha256="de5d1637f577a0befd2493a91c247bf53479a3973e538b4c87e1782ab7b3af0f"),
    "src/quaidsdata.src": dict(old_blob="699c220f2a43ca5910382641b74fba9945ecb0ea", old_sha256="e1ed6c722f194f17dfa1ea4ca74f153fe66d79f6f2a9a039b1cfe80cf14bd4a8",
        blob="1b9c236f3209bab3a326cc96e2579c8dd6e29b6c", sha256="44ba9136745f656ce9938da80f154c1d9f295d17c07b4f87cb50008067c00770"),
    "src/quaidselas.src": dict(old_blob="4a666e8919fcb7bd9dd5ccc99ec6b6eb1e06afaf", old_sha256="f957c56103653800f6bdc347fb24aa5854bd2e62cd4ca3b4cec505dc69493862",
        blob="91dc610d73792e6d4be94f02dbfa2b9d082bd97b", sha256="4f9bd734b93f71892d61d8312522f8fe78f512cc6c5acac22f1960ba591fbfaa"),
    "src/quaidsendog.src": dict(old_blob="aa5dc7c0083c57ceb6107867b3a25f8aa11b3b56", old_sha256="bc5a8d52d915847bc457a82251e4bdadceb2edd546f85a0df006509e2241cbeb",
        blob="117e716914f48d4405251b943df2580507f2088d", sha256="823add91ebee2731f5671bcf0cbe63c3729dfc488c374d925c129a24d2f9eae5"),
    "src/quaidsformula.src": dict(old_blob="f834b6f61cc4effc138a72543cc467a7998f8715", old_sha256="1749dd01bb612380fa482ec0cfb4579e9f69cb276c00e2e1556aa0b9b2a3db12",
        blob="aa57474d782cade2becbe9af32fc5d43ace53167", sha256="3d32e7911c41e4e758777214160b63e5e5d29ab180bd0622f2c8f40964845840"),
    "src/quaidspost.src": dict(old_blob="f73896caa23657bf92425aa2c05a6078ceede9bb", old_sha256="386edeaa2b0ea9dbc30e7d1fc49e891484410ed6fe34522d20cfb1f1f7001ef5",
        blob="6252c5fe6e8aee88c8e57c24613babf24f4069e8", sha256="092338c8c932f68145c1eb2fec41244fd19c874a68c911e8b6b09cad98d1f32c"),
    "src/quaidsscenario.src": dict(old_blob="6b910ed3dbfe906f471dc3740567f01df52e33a7", old_sha256="cfc5f9643803918dd1d37bb0e21600132b6ae409b58b7b5a0c727cc7e8636fa0",
        blob="e0f5def708990056cdc0871d0524300465a82815", sha256="6d1c97a29a18cecf1799c1095b995a84df9f845ec614a1802665405880ef855b"),
    "src/quaidsshares.src": dict(old_blob="7ee5b6792848cf8bc38f6a65c471ff6c1cf9b8b2", old_sha256="276dd0f9a1e5c12e6f8e987e63e72d79a613dc3c707c1c1dcf67a7b6bcfa4980",
        blob="7debb5f166062abcd101ea443c32821beb3deb0c", sha256="5d9ea484b6101be450563f6b50e757859287c21a3ff0e21b471ac1a6ce26db1b"),
    "src/quaidssurvey.src": dict(old_blob="f3c059a496f6f6787b035ba9e298fb7ea5440db6", old_sha256="80acd51a6f4d7ace9dd7455b9b5776ff838e2ecc7c6ca6a18ad9287200dd2729",
        blob="e8f0f1839f1ad937650f103fd8993659e065108c", sha256="2ec7bc263f46ac59b259d5e927a4d6ef32c80a08e4f9137a0975f9ac6802ac3f"),
    "src/quaidstests.src": dict(old_blob="14bb003fa03db5b03e421b4ba15447cdcda9aaeb", old_sha256="24d4b33212b47c13b8f5cc6a618c374f4443c0da51882c83f4c4d0c985416467",
        blob="05d8a11beafcfb9015b7254a702bc5f8e0c16bc4", sha256="0969a0db62301a3b44a222d90e2232fc4eeeefad1a6b18e8418a19dbb388d396"),
    "src/quaidstrend.src": dict(old_blob="4557b2b17d8af960d77786cc417e1f5c51fda641", old_sha256="7dc7641452b456a2843070b2b2f9bd19151f1dfdc3f95681d0cdaeab684bb6f4",
        blob="fc14f93f6be3a0f858760af18dbe3f4425f94681", sha256="c06ee9ab6ad3dc0fd674ebbc9127e04a89bcc34c4ad3e495d3d6e640cf7e57ab"),
    "src/quaidsutil.src": dict(old_blob="cee65369fcf1bb729467b24dd650a4d587fc9d2a", old_sha256="cc2192d5c182d3b8130d50b5c7b88607fedb89c9fc59aa62571a5829b402c845",
        blob="cd2abd5dc9902fb4e68d3df7a4f3fc4e3955cd98", sha256="72d97e3f7eb7547070bb50bac570adaeafe78d1168ed0baae0b9426a3604620b"),
    "src/quaidsworkflow.src": dict(old_blob="efc1c2e1c6388940e3bf2b3cb9b771f11ae82291", old_sha256="49973501c131560a4aaeb2b430da1dcff039d86757e2f957da6be09ae9b1d199",
        blob="8a7974d7d33333c729ebcfc9df08773371151634", sha256="9f4b80674e6d842ec3ced9c8a8059448fdbde576f604d8d9eb63fb91c870bebd"),
}
# END PINS

CHAIN_PINNED = ("src/quaids.sdf", "src/quaids.src", "src/quaidselas.src", "src/quaidsutil.src")

MANIFESTS = [
    (n, path, side, sections,
     (f"{REL_DIR}/kept/tvp_speed_t2.{os.path.basename(path).replace('.json', '.pre-o19.json')}"
      if n in ("t2", "t2prerun") else
      "SYM_FREEZE_MANIFEST.v5.json" if n == "sym" else
      os.path.basename(path).replace(".json", ".pre-o19.json")), srt)
    for n, path, side, sections, _copy, srt in o18.MANIFESTS]
DIGEST_FIELDS = o18.DIGEST_FIELDS

# manifest digests (LF) at BASE -- the O18 issues
PRIOR = {
    "anderson": "2cce974c", "d1": "db7c5549", "sym": "9447dda9", "d2": "10ab6214", "prerun": "356963eb",
    "d5": "6ba29f22", "a1": "b3868f2b", "t2": "32b023ec", "t2prerun": "96c2f6bb",
}  # prefixes; the full digests are read at BASE and must start with these

DC22 = o18.DC22
R5_DIGEST = "856e4443dd50d7f7178c8106efa0c629eea1f3d1c5aca1bcebbb44f8f91f73f3"
R5_COPY = f"{DC22}/FREEZE_MANIFEST.r5.json"

GOLDEN = o18.GOLDEN
GOLDEN_KEPT = o18.GOLDEN_KEPT

# procedures whose code stage E changes (derived from the pinned files'
# bodies, comments and string contents stripped, and required to equal this
# list); the reach screen adds every src procedure that calls one,
# transitively, case-insensitively
DIRECT_CHANGED = (
    "quaidsControlCreate", "getDefaultQuaidsControl", "quaidsSetHomogeneity", "quaidsGetHomogeneity",
    "quaidsFit", "quaidsElasFit", "quaidsElas_", "quaidsSharesFit", "quaidsTrendFit",
    "quaidsFull", "quaidsFullData", "quaidsFullFit",
    "quaidsWorkflowScenarioFit", "quaidsSurveyWorkflowFit", "quaidsScenarioWorkflowFit",
    "quaidsScenarioCompare", "quaidsScenarioReplicateFit", "quaidsScenarioBootstrapFit",
    "printQuaidsScenarioCompare", "_quaidsEndogCore",
)
# message text only (string contents, so not a code change): quaidsHomogeneityTest, quaidsJointTest,
# quaidsQuadraticTest, quaidsCurvatureFit, quaidsCurvatureBootstrapFit and quaidsTrendFit's errorlog
# texts name quaidsSetRestrictions instead of quaidsSetHomogeneity
CHANGED_PROCS = DIRECT_CHANGED
# new definitions in the pinned files; none may occur in the frozen set
ADDED_NAMES = {
    "_quaidsNoticeOnce", "_quaidsDeprecated", "_quaidsCtlNames", "quaidsSetModel", "quaidsSetRestrictions",
    "quaidsGetRestrictions", "quaidsSetControlNames", "quaidsWorkflowWelfareFit",
    "_quaidsScenarioCompare", "_quaidsScenarioReplicateFit", "_quaidsScenarioBootstrapFit",
    "_printQuaidsScenarioCompare",
}

_CTL = ("a control from the bare quaidsControlCreate() (or a hand-set one) with othnam \"\" and the new name "
        "fields unset, so _quaidsCtlNames returns 0 and quaidsFit/quaidsElasFit/quaidsSharesFit/quaidsTrendFit "
        "use the same default names as at BASE; nothing else in them changes (the G0 numeric golden, 28 IV "
        "fits, every field, is bit-identical)")
# D-C2.4 driver calls into the changed closure that are known to be compatible:
# (driver file, lower-case name) -> (exact number of calls, reason)
REACH_ALLOWED = {
    ("dc2_lib.src", "quaidsfit"): (2, "lines 549 and 635, unchanged from O18's review: " + _CTL),
    ("dc2_lib.src", "_quaidsauxivfit"): (1, "line 652: refits quaidsFit on the same sample with the same "
                                          "control; " + _CTL),
    ("dc2_lib.src", "quaidscontrolcreate"): (1, "the bare quaidsControlCreate(), still without parameters: "
                                              "every field gets its BASE default, the three new name fields "
                                              "are 0 and nothing is printed"),
    ("dc2_prereq.e", "quaidsfit"): (2, "lines 162 and 196: " + _CTL),
    ("dc2_prereq.e", "quaidscontrolcreate"): (1, "the bare quaidsControlCreate(): BASE defaults, nothing "
                                               "printed"),
}

# frozen callers of a renamed or re-signed public name (frozen_scan):
# (path, lower-case name) -> (exact number of calls, reason)
WATCHED = ("getDefaultQuaidsControl", "quaidsSetHomogeneity", "quaidsGetHomogeneity", "quaidsFull",
           "quaidsFullData", "quaidsFullFit", "quaidsWorkflowScenarioFit", "quaidsElas_",
           "quaidsScenarioCompare", "quaidsScenarioReplicateFit", "quaidsScenarioBootstrapFit",
           "printQuaidsScenarioCompare", "quaidsScenarioWorkflowFit", "quaidsSurveyWorkflowFit")
_TIMING = ("dc4_4_validation/timing_h10000.e is a descriptive timing run (wall-clock per stage); no gate "
           "compares its output, its reference_rerun_hashes.txt covers only the R1/R2 Python references, and "
           "the old names give the same numbers. It will print ")
SCAN_ALLOWED = {
    ("dev/experiments/dc4_4_validation/timing_h10000.e", "quaidsscenarioworkflowfit"):
        (1, _TIMING + "the one-time clusterId note (des.psu is set, clusterId omitted; still HC1 as at BASE)"),
    ("dev/experiments/dc4_4_validation/timing_h10000.e", "quaidsscenarioreplicatefit"):
        (1, _TIMING + "the one-time deprecation notice of the internal alias (it now calls "
            "_quaidsScenarioReplicateFit with the same arguments)"),
}
_EXOG = ("tests/quaids_exogenous_test.e (hashed by the D-C2.3 chain; not edited) is an assertion test: the "
         "old name gives the same result as before and its checks compare results only; it prints the "
         "one-time deprecation notice, which no check or gate compares (run_source_tests.ps1 keys on its "
         "ALL N CHECKS PASSED line)")
SCAN_ALLOWED.update({
    ("tests/quaids_exogenous_test.e", "quaidsfull"): (3, _EXOG + "; quaidsFull's body is unchanged apart "
                                                      "from the notice"),
    ("tests/quaids_exogenous_test.e", "quaidsworkflowscenariofit"): (1, _EXOG + "; the alias returns "
                                                                     "quaidsWorkflowWelfareFit with the same arguments"),
    ("tests/quaids_exogenous_test.e", "quaidssurveyworkflowfit"): (1, "tests/quaids_exogenous_test.e line 272 "
        "passes a non-constant T x 1 weight positionally, which still binds to weight=; the new missing-weight "
        "guard does not fire, no notice is printed and the result is as at BASE"),
})
# othnam assignments that are not the quaidsControl field: (path, normalized "lhs=rhs") -> reason
OTHNAM_ALLOWED = {
    ("dev/experiments/tvp_p6_scale/p6_fit_body.inc", "tvpctl.othnam=goodnames"):
        "tvpCtl is a quaidsTVPControl, whose own othnam is a matrix field that stage E does not change",
    ("tests/quaidstvpfit_test.e", "tvpctl.othnam=customnames"):
        "tvpCtl is a quaidsTVPControl (its own matrix othnam, unchanged by stage E)",
    ("tests/quaidstvpfit_test.e", "tvpctlbare.othnam=0"):
        "tvpCtlBare is a quaidsTVPControl (its own matrix othnam, unchanged by stage E)",
}
# procedures whose parameter list stage E changes (compared with BASE in the pinned files). A
# frozen file may call them only with parentheses and the reviewed arguments: GAUSS rejects a
# keyword-default procedure named without parentheses (G0159), which is why quaidsControlCreate
# keeps its empty parameter list
CHANGED_SIGNATURES = {"quaidsfullfit", "quaidsfulldata", "quaidssurveyworkflowfit", "quaidsscenarioworkflowfit"}
SCAN_ROOTS = ("dev/experiments/", "dev/prototypes/")
SCAN_EXT = (".e", ".src", ".inc")
NEW_FIELDS = ("goodNames", "shifterNames", "instrNames")

REACH = ("stage E renames and signature changes, all with a deprecation path: the old procedure names "
         "(getDefaultQuaidsControl, quaidsSetHomogeneity, quaidsGetHomogeneity, quaidsFull, "
         "quaidsWorkflowScenarioFit, quaidsElas_ and the four internal scenario helpers now named with a "
         "leading underscore) still work and give the same results, plus a one-time printed notice; "
         "quaidsSetModel(aCtl, model) is new, and quaidsControlCreate() still takes no arguments (so the "
         "no-parentheses spelling still compiles), keeps its defaults and prints nothing; quaidsControl "
         "gains goodNames/shifterNames/instrNames at the end, read by quaidsFit, quaidsElasFit, quaidsSharesFit "
         "and quaidsTrendFit only when set (othnam \"\" and unset fields give the BASE names; a non-empty "
         "othnam, which always stopped with G0053 at BASE, is now read as space- or comma-separated names "
         "in its documented layout, with a one-time notice); quaidsEndogOut gains ten aligned fields at the end; "
         "quaidsSurveyWorkflowFit takes weight= as a keyword (positional still binds) and refuses a missing "
         "weight; quaidsScenarioWorkflowFit keeps HC1 when clusterId is omitted and prints a note if des.psu is "
         "set; quaidsFullFit/quaidsFullData (unreleased) take the shifters second; error-message text names "
         "quaidsSetRestrictions. No estimate, variance, seed, iteration, gate or protocol changes for any "
         "input a frozen file uses: the G0 print golden and the G0 numeric golden (28 IV fits) are "
         "unchanged. Frozen callers (case-insensitive scan of dev/experiments, dev/prototypes and the "
         "manifest-hashed tests and examples): quaidsControlCreate is always called with no arguments, no "
         "quaidsControl othnam is set to anything but \"\" (the TVP control's own matrix othnam is set in "
         + ", ".join(sorted({p for p, _ in OTHNAM_ALLOWED})) + ", unchanged), the new fields are never named, and the renamed "
         "or re-signed names are called only by "
         + "; ".join(f"{p}: {k} x{n} ({why})" for (p, k), (n, why) in sorted(SCAN_ALLOWED.items()))
         + ". D-C2.4 drivers (screened against the changed procedures and every src procedure that calls "
           "one): only the allow-listed compatible calls "
         + ("; ".join(f"{f} {k} x{n} ({why})" for (f, k), (n, why) in sorted(REACH_ALLOWED.items())) or "none")
         + "; see dev/ROADMAP.md O19")


DECISION = "owner decision O19 (2027-01-01), dev/ROADMAP.md"
DATE = "2027-01-01"


def provenance(rel):
    return "stage E (ec78/stage-e-renames), owner decision O19"


# ------------------------------------------------------------------ chain
def install():
    if m.MANIFESTS is not MANIFESTS:
        m._blob_cache.clear()
    m.MANIFESTS = MANIFESTS
    m.DIGEST_FIELDS = DIGEST_FIELDS
    m.STAGE = STAGE
    m.TOOL = TOOL


def copy_path(c):
    return c["copy"] if "/" in c["copy"] else os.path.dirname(c["path"]) + "/" + c["copy"]


def blob_id(rev, rel):
    try:
        return m.git("rev-parse", f"{rev}:{rel}").strip()
    except Exception:
        return "missing"


def prior_digest(name):
    b = m.blob(BASE, m.cfgs()[name]["path"])
    d = m.sha(m.lf(b)) if b is not None else "missing"
    return d if d.startswith(PRIOR[name]) else "prior-mismatch"


def chain_pin_problems(name, plan, rev, verbose):
    bad = []
    for key, rel, full, kind, info in plan:
        if kind != "frozen":
            continue
        pin = PINNED.get(full) if full in CHAIN_PINNED else None
        if pin is None:
            bad.append(f"{name}: {full} changed but is not an O19 pinned file")
            continue
        b = m.blob(rev, full)
        now_lf = m.sha(m.lf(b)) if b is not None else "missing"
        ok = (info["old"] == pin["old_sha256"] and info["form"] in ("blob", "lf")
              and blob_id(rev, full) == pin["blob"] and now_lf == pin["sha256"]
              and blob_id(BASE, full) == pin["old_blob"])
        if verbose:
            print(f"  {'OK  ' if ok else 'FAIL'} pinned {full}: {pin['old_sha256'][:12]} -> {pin['sha256'][:12]} "
                  f"(blob {pin['old_blob'][:10]} -> {pin['blob'][:10]}; +{info['linesAdded']} -{info['linesDeleted']})")
        if not ok:
            bad.append(f"{name}: {full} is not the pinned O19 change")
    return bad


def chain_check(rev="HEAD", verbose=True):
    install()
    allp, pending = {}, {}
    for name in m.cfgs():
        if verbose:
            print(f"== {name}: {m.cfgs()[name]['path']}")
        p, plan = m.check_manifest(name, rev, verbose, pending)
        # a pinned file may delete lines
        p = [x for x in p if not any(x == f"{name}: {f} is not an additions-only change from its frozen base"
                                     for f in CHAIN_PINNED)]
        # a rewritten or moved proc line reads as an added definition; a name
        # the same pinned file already defined at BASE is a redefinition in
        # place, not shadowing (new names: dc22_reach)
        keep = []
        for x in p:
            hit = re.match(re.escape(name) + r": (\S+) adds definition\(s\) (.+) already in the frozen set$", x)
            if hit and hit.group(1) in CHAIN_PINNED:
                own = set(t.defined_names((t.blob(BASE, hit.group(1)) or b"").decode("utf-8", errors="replace")))
                if set(hit.group(2).split(", ")) <= own:
                    if verbose:
                        print(f"  OK   {hit.group(1)}: {hit.group(2)} redefined in place (defined there at BASE)")
                    continue
            keep.append(x)
        p = keep
        p += chain_pin_problems(name, plan, rev, verbose)
        cur = m.blob(rev, m.cfgs()[name]["path"])
        cur_d = m.sha(m.lf(cur)) if cur is not None else "missing"
        if cur_d != prior_digest(name):
            p.append(f"{name}: manifest digest {cur_d[:12]} is not the O18 issue at BASE")
        allp[name] = (p, plan)
        if plan:
            pending[name] = cur_d
    return allp


_STATE = []


def authorized_state():
    """The commit every O19 rebuild (and the re-issue) reads: BASE's tree
    with exactly the PINNED blobs substituted, parent BASE, made once per
    process in GIT's private object directory (nothing is written to the
    repository). Needs only BASE and the pinned blobs, never a branch
    commit. Returns (commit id, problems)."""
    if _STATE:
        return _STATE[0]
    env = dict(GIT.env(), GIT_INDEX_FILE=os.path.join(GIT._tmp, "index-o19"),
               GIT_AUTHOR_NAME="O19 verifier", GIT_AUTHOR_EMAIL="o19@invalid", GIT_AUTHOR_DATE="2027-01-01T00:00:00Z",
               GIT_COMMITTER_NAME="O19 verifier", GIT_COMMITTER_EMAIL="o19@invalid",
               GIT_COMMITTER_DATE="2027-01-01T00:00:00Z")

    def run(*a, inp=None):
        return subprocess.run(["git", *a], cwd=ROOT, env=env, input=inp, capture_output=True,
                              check=True).stdout.decode().strip()

    bad, info = [], []
    try:
        run("cat-file", "-e", BASE + "^{commit}")
    except subprocess.CalledProcessError:
        _STATE.append((None, [f"BASE {BASE[:12]} is not in this repository"]))
        return _STATE[0]
    for rel, pin in sorted(PINNED.items()):
        line = run("ls-tree", BASE, "--", rel)
        mode, typ, oid = line.split("\t")[0].split() if line else ("", "", "")
        if typ != "blob" or oid != pin["old_blob"]:
            bad.append(f"{rel} at BASE is not the pinned previous blob {pin['old_blob'][:12]}")
        r = GIT.batch("--batch", pin["blob"])
        if r is None or r[1] != "blob" or m.sha(m.lf(r[2])) != pin["sha256"]:
            bad.append(f"pinned blob {pin['blob'][:12]} of {rel} is missing or not its pinned LF SHA-256")
        info.append(f"{mode or '100644'} {pin['blob']}\t{rel}")
    if bad:
        _STATE.append((None, bad))
        return _STATE[0]
    run("read-tree", BASE)
    run("update-index", "--index-info", inp=("\n".join(info) + "\n").encode())
    tree = run("write-tree")
    commit = run("commit-tree", tree, "-p", BASE, "-m",
                 f"O19 authorized state: BASE plus the {len(PINNED)} pinned blobs (private to the verifier)")
    _STATE.append((commit, []))
    return _STATE[0]


def reissue_outputs():
    """the paths the O19 re-issue writes: every chain, A1 and T2 manifest and
    sidecar, their kept pre-o19 copies, the D-C2.2 issue and its r5 copy"""
    out = {f"{DC22}/FREEZE_MANIFEST.json", f"{DC22}/FREEZE_MANIFEST.sha256", R5_COPY}
    for _n, path, side, _sec, copy, _srt in MANIFESTS:
        out.add(path)
        if side:
            out.add(side)
        out.add(copy if "/" in copy else os.path.dirname(path) + "/" + copy)
    return out


def state_matches(rev, reissued=False):
    """every path a manifest hashes, and every src/ file, is the same blob at
    rev as in the authorized state (the re-issue precondition that makes the
    rebuild from the state equal to one from rev). With reissued=True (rev is
    after the re-issue commit) the re-issue outputs are skipped: they differ
    from BASE by design and chain_verify_rebuild / dc22_verify check them."""
    st, probs = authorized_state()
    if st is None:
        return probs
    bad = []
    paths = set(t.src_tree_at(rev)) | set(t.src_tree_at(st))
    for c in m.cfgs().values():
        man = json.loads(m.lf(m.blob(rev, c["path"]) or b"{}"))
        for key, prefix in c["sections"]:
            for rel in man.get(key, {}):
                paths.add(prefix + rel)
    man = json.loads(t.blob(rev, f"{DC22}/FREEZE_MANIFEST.json") or b"{}")
    paths |= set(man.get("files", {}))
    if reissued:
        paths -= reissue_outputs()
    for rel in sorted(paths):
        if blob_id(rev, rel) != blob_id(st, rel):
            bad.append(f"{rel} at {rev} is not the authorized state's blob (BASE plus the pins)")
    return bad


def chain_build(head, decision, date, recorded=None):
    """The complete expected O19 issue of every chain, A1 and T2 manifest,
    built from the manifests and sources at `head`, the pins and the
    approved decision and date. Returns ({name: dict(old, new, side, copy)}, problems)."""
    install()
    allp = chain_check(head, verbose=False)
    probs = [p for v in allp.values() for p in v[0]]
    if probs:
        return {}, probs
    out, newdig = {}, {}
    for name, c in m.cfgs().items():
        plan = allp[name][1]
        old_b = m.blob(head, c["path"])
        if not plan or old_b is None:
            probs.append(f"{name}: nothing to re-issue at {head}")
            continue
        old_bytes = m.lf(old_b)
        old_d = m.sha(old_bytes)
        man = json.loads(old_bytes)
        rec = {}
        for key, rel, full, kind, info in plan:
            if kind == "frozen":
                new = m.sha(m.FORMS[info["form"]](m.blob(head, full)))
                man[key][rel] = new
                pin = PINNED[full]
                rec[full] = dict(kind="pinned-modification", old=info["old"], new=new,
                                 previousBlob=pin["old_blob"], blob=pin["blob"], frozenBase=info["base"],
                                 hashForm=info["form"], linesAdded=info["linesAdded"],
                                 linesDeleted=info["linesDeleted"], provenance=provenance(full))
            elif kind == "field":
                new = newdig[info["owner"]]
                man[rel] = new
                rec["field:" + rel] = dict(kind="chained-digest-field", old=info["old"], new=new)
            else:
                owner = info["owner"]
                new = (newdig[owner] if kind == "chained-manifest"
                       else m.sha(m.sidecar_text(newdig[owner], m.cfgs()[owner]["path"])))
                man[key][rel] = new
                rec[full] = dict(kind=kind, old=info["old"], new=new)
        cp = copy_path(c)
        man.setdefault("reissues", []).append(dict(
            stage=STAGE, date=date, decision=decision,
            reason=("pinned modifications of the stage E source files this manifest hashes (renames and "
                    "signature changes with a deprecation path; not additions only; pinned by content on both "
                    "sides), and digests of re-issued manifests of the same chain; every other entry is "
                    "unchanged"),
            reach=REACH, previousManifestSha256=old_d, previousManifestCopy=cp, gitHead=recorded or head,
            entries=rec, tool=TOOL))
        nb = m.dump(man, c["sort"])
        newdig[name] = m.sha(nb)
        out[name] = dict(old=old_bytes, new=nb, copy=cp,
                         side=m.sidecar_text(newdig[name], c["path"]) if c["sidecar"] else None)
    return out, probs


def chain_reissue(decision, date):
    head = m.git("rev-parse", "HEAD").strip()
    st, probs = authorized_state()
    if st is None:
        print("\n".join(probs))
        sys.exit("REFUSED: no authorized state")
    built, probs = chain_build(st, decision, date, recorded=head)
    if probs:
        print("\n".join(probs))
        sys.exit("REFUSED: chain re-issue preconditions fail")
    for name, c in m.cfgs().items():
        if os.path.exists(os.path.join(ROOT, built[name]["copy"])):
            sys.exit(f"REFUSED: {built[name]['copy']} exists")
    for name, c in m.cfgs().items():
        b = built[name]
        os.makedirs(os.path.dirname(os.path.join(ROOT, b["copy"])), exist_ok=True)
        with open(os.path.join(ROOT, b["copy"]), "wb") as fh:
            fh.write(b["old"])
        with open(os.path.join(ROOT, c["path"]), "wb") as fh:
            fh.write(b["new"])
        if b["side"] is not None:
            with open(os.path.join(ROOT, c["sidecar"]), "wb") as fh:
                fh.write(b["side"])
        n_ent = len(json.loads(b["new"])["reissues"][-1]["entries"])
        print(f"{name}: re-issued {n_ent} entr{'y' if n_ent == 1 else 'ies'}; "
              f"{m.sha(b['old'])[:12]} -> {m.sha(b['new'])[:12]}; previous kept as {b['copy']}")


def chain_verify_rebuild(rev="HEAD"):
    """Each kept copy is the O18 issue at BASE; each committed manifest and
    sidecar equals, byte for byte, the complete O19 issue rebuilt from the
    authorized revision, the pins and the approved decision and date."""
    bad = []
    for full in CHAIN_PINNED:
        if blob_id(rev, full) != PINNED[full]["blob"]:
            bad.append(f"{full} at {rev} is not the pinned O19 blob {PINNED[full]['blob'][:12]}")
    if RECORDED_REVISION is None:
        return bad + ["chain: RECORDED_REVISION is not pinned (set it to the revision the re-issue ran at)"]
    head, probs = authorized_state()
    if head is None:
        return bad + [f"chain: authorized state: {p}" for p in probs]
    built, probs = chain_build(head, DECISION, DATE, recorded=RECORDED_REVISION)
    bad += [f"chain at the authorized state (BASE plus the pins): {p}" for p in probs]
    for name, c in m.cfgs().items():
        if name not in built:
            bad.append(f"{name}: no expected O19 issue could be built")
            continue
        b = built[name]
        cur_b, kept_b = m.blob(rev, c["path"]), m.blob(rev, copy_path(c))
        if cur_b is None or kept_b is None:
            bad.append(f"{name}: manifest or kept copy {copy_path(c)} not committed at {rev}")
            continue
        cur_b, kept_b = m.lf(cur_b), m.lf(kept_b)
        base_b = m.blob(BASE, c["path"])
        if (base_b is None or m.lf(base_b) != kept_b or kept_b != b["old"]
                or not m.sha(kept_b).startswith(PRIOR[name])):
            bad.append(f"{name}: kept copy is not the O18 issue at BASE {PRIOR[name]}")
        if cur_b != b["new"]:
            bad.append(f"{name}: committed manifest is not the complete expected O19 issue "
                       f"(expected {m.sha(b['new'])[:12]}, committed {m.sha(cur_b)[:12]}; every record field "
                       f"is rebuilt from BASE plus the pins, the recorded revision, the decision and the date)")
        if c["sidecar"]:
            sb = m.blob(rev, c["sidecar"])
            if sb is None or m.lf(sb) != b["side"]:
                bad.append(f"{name}: sidecar is not exactly the expected text for {m.sha(b['new'])[:12]}")
    return bad


# ------------------------------------------------------------------ D-C2.2
def dc22_build(head, decision, date, recorded=None):
    """The complete expected sixth issue and its sidecar, from the fifth
    issue at `head` (which must be the one at BASE), the pins and the
    approved decision and date."""
    r5_b = t.blob(head, f"{DC22}/FREEZE_MANIFEST.json")
    if r5_b is None or t.sha(r5_b) != R5_DIGEST:
        return None, [f"D-C2.2 manifest at {head} is not the fifth issue {R5_DIGEST[:12]}"]
    r5_bytes = t.lf(r5_b)
    r5 = json.loads(r5_bytes)
    rec = dict(
        stage=STAGE, date=date, decision=decision,
        reason=(f"{len(PINNED)} pinned modifications of src/ files (stage E renames and signature changes "
                "with a deprecation path; not additions only; pinned by content on both sides); no other "
                "entry, seed, gate or design changes, no src/ file added, and any other change under src/ "
                "still fails"),
        previousManifestSha256=R5_DIGEST, previousManifestCopy=R5_COPY,
        checkedRevision=recorded or head,
        modified={rel: dict(previousSha256=p["old_sha256"], previousBlob=p["old_blob"], sha256=p["sha256"],
                            blob=p["blob"], provenance=provenance(rel)) for rel, p in sorted(PINNED.items())},
        reach=REACH,
        gCompatNote=("protocol section 8.2 G-COMPAT is unchanged: the run commit is still a branch from the "
                     "freeze commit, where the v1 manifest verifies"),
        hashForm="sha256 of committed blob bytes after CRLF -> LF (the make_freeze_manifest.py rule)",
        tool=TOOL)
    man = json.loads(json.dumps(r5))
    for rel, pin in PINNED.items():
        man["files"][rel] = pin["sha256"]
    man["reissues"] = r5["reissues"] + [rec]
    data = t.dump(man)
    return dict(old=r5_bytes, new=data, side=f"{t.sha(data)}  FREEZE_MANIFEST.json\n".encode()), []


_strip_strings = o18._strip_strings
_bodies = o18._bodies
_calls = o18._calls
_call_texts = o18._call_texts


def _src_bodies(rev, rels):
    out = {}
    for r in rels:
        for k, v in _bodies((t.blob(rev, r) or b"").decode("utf-8", errors="replace")).items():
            out[k] = out.get(k, "") + v
    return out


def direct_changed(rev):
    """lower-case names of the procedures in the pinned files whose body
    (comments and string contents stripped, whitespace collapsed) differs
    from BASE, or which are new"""
    rels = sorted(PINNED)
    before, after = _src_bodies(BASE, rels), _src_bodies(rev, rels)
    norm = lambda s: re.sub(r"\s+", " ", s).strip()  # noqa: E731
    return {k for k, v in after.items() if k not in before or norm(before[k]) != norm(v)}


def changed_closure(rev):
    """the directly changed procedures plus every src procedure that calls
    one, transitively; lower case"""
    bodies = _src_bodies(rev, t.src_tree_at(rev))
    calls = {k: set(_calls(v)) for k, v in bodies.items()}
    closure = {p.lower() for p in DIRECT_CHANGED}
    grew = True
    while grew:
        grew = False
        for k, c in calls.items():
            if k not in closure and c & closure:
                closure.add(k)
                grew = True
    return closure


def harness_drivers(rev):
    """the D-C2.4 harness driver paths at rev (the tests substitute this)"""
    return [p for p in t.git("ls-tree", "--name-only", rev, "--", t.HARNESS_DIR + "/").splitlines()
            if p.lower().endswith(t.HARNESS_EXT)]


# deprecated names that can be used without parentheses (GAUSS calls a
# zero-argument procedure named bare, e.g. `aCtl = getDefaultQuaidsControl;`);
# both reach screens count every reference, not only calls
DEPRECATED = ("getDefaultQuaidsControl", "quaidsSetHomogeneity", "quaidsGetHomogeneity", "quaidsFull",
              "quaidsWorkflowScenarioFit", "quaidsElas_", "quaidsScenarioCompare", "quaidsScenarioReplicateFit",
              "quaidsScenarioBootstrapFit", "printQuaidsScenarioCompare")


def _refs(text):
    """every reference (lower case) -> count: whole-word identifiers, with
    proc definitions (`proc ... = name(`) and struct member reads (`x.name`)
    left out, and preprocessor lines (`#include quaids.src;` names a file).
    `text` must have comments and string contents stripped"""
    text = re.sub(r"(?m)^[ \t]*#.*$", "", text)
    defs =re.compile(r"(?im)^[ \t]*proc\b[^=\n]*=\s*([A-Za-z_]\w*)")
    text = defs.sub(lambda mm: mm.group(0)[:mm.start(1) - mm.start(0)], text)
    cnt = {}
    for mm in re.finditer(r"(?<![\w.])([A-Za-z_]\w*)(?![\w])", text):
        k = mm.group(1).lower()
        cnt[k] = cnt.get(k, 0) + 1
    return cnt


def dc22_reach(rev, verbose=False):
    """no D-C2.4 harness driver calls a changed procedure, directly or through
    a src procedure that calls one (case-insensitive), except the
    allow-listed calls, each with its exact count, its BASE call text and
    reason; the pinned files keep every name they defined at BASE and add
    exactly ADDED_NAMES, none of which occurs in the frozen set"""
    bad = []
    got_direct = direct_changed(rev) - {n.lower() for n in ADDED_NAMES}
    want_direct = {p.lower() for p in DIRECT_CHANGED}
    if got_direct != want_direct:
        bad.append(f"changed procedures {sorted(got_direct)} are not DIRECT_CHANGED "
                   f"(extra {sorted(got_direct - want_direct)}, missing {sorted(want_direct - got_direct)})")
    drivers = [p for p in harness_drivers(rev) if t.blob(rev, p) is not None]
    if not drivers:
        bad.append("no D-C2.4 harness drivers found")
    # every driver at BASE must still be there, under its BASE path (a deleted or
    # renamed driver would otherwise take its reviewed calls out of the screen)
    base_drivers = [p for p in harness_drivers(BASE) if t.blob(BASE, p) is not None]
    for p in sorted(set(base_drivers) - set(drivers)):
        bad.append(f"D-C2.4 harness driver {p} (present at BASE) is missing at {rev}")
    for f, _k in sorted(REACH_ALLOWED):
        if f"{t.HARNESS_DIR}/{f}" not in base_drivers:
            bad.append(f"allow-listed D-C2.4 harness driver {t.HARNESS_DIR}/{f} is not a driver at BASE")
    closure = changed_closure(rev)
    deprecated = {d.lower() for d in DEPRECATED}
    observed = {}
    for p in drivers:
        text = _strip_strings(t.strip_comments((t.blob(rev, p) or b"").decode("utf-8", errors="replace")))
        own = set(_bodies(text))
        refs = _refs(text)
        # calls into the closure, plus bare references (no parentheses) to them or to a deprecated name
        got = {k: v for k, v in refs.items() if (k in closure or k in deprecated) and k not in own}
        for k, v in got.items():
            observed[(p, k)] = v
        for k, n in sorted(got.items()):
            allow = REACH_ALLOWED.get((os.path.basename(p), k))
            if allow is not None and allow[0] == n:
                if verbose:
                    print(f"  OK   {p}: {k} x{n} allowed: {allow[1]}")
                continue
            name = next((c for c in DIRECT_CHANGED if c.lower() == k), k)
            bad.append(f"D-C2.4 harness driver {p} calls {name} ({n} call(s); "
                       + ("not allow-listed" if allow is None else f"allow-listed for {allow[0]}") + ")")
        if any(f == os.path.basename(p) for f, _ in REACH_ALLOWED):
            base_raw = t.blob(BASE, p)
            if base_raw is None or t.lf(base_raw) != t.lf(t.blob(rev, p) or b""):
                bad.append(f"D-C2.4 harness driver {p} differs from BASE; its allow-listed calls were reviewed there")
            base_text = _strip_strings(t.strip_comments((base_raw or b"").decode("utf-8", errors="replace")))
            for (f, k), (n, why) in REACH_ALLOWED.items():
                if f != os.path.basename(p):
                    continue
                now_calls, base_calls = _call_texts(text, k), _call_texts(base_text, k)
                if now_calls != base_calls:
                    bad.append(f"D-C2.4 harness driver {p}: allow-listed {k} calls differ from BASE "
                               f"(now {now_calls}, BASE {base_calls})")
    # the complete observed (driver, procedure, count) set must be exactly the allow-list
    want = {(f"{t.HARNESS_DIR}/{f}", k): n for (f, k), (n, _why) in REACH_ALLOWED.items()}
    for key, n in sorted(want.items()):
        if observed.get(key) != n:
            bad.append(f"allow-listed call {key[0]}: {key[1]} x{n} "
                       + ("not present" if key not in observed else f"found x{observed[key]}")
                       + f" at {rev}; review the allow-list")
    for key, n in sorted(observed.items()):
        if key not in want and not any(b.startswith(f"D-C2.4 harness driver {key[0]} calls") for b in bad):
            bad.append(f"D-C2.4 harness driver {key[0]} references {key[1]} x{n} (not allow-listed)")
    added_names = set()
    for rel in PINNED:
        before = set(t.defined_names((t.blob(BASE, rel) or b"").decode("utf-8", errors="replace")))
        after = set(t.defined_names((t.blob(rev, rel) or b"").decode("utf-8", errors="replace")))
        if before - after:
            bad.append(f"{rel}: O19 removes defined names {sorted(before - after)}")
        added_names |= after - before
    if added_names != ADDED_NAMES:
        bad.append(f"O19 added definitions {sorted(added_names)}, expected {sorted(ADDED_NAMES)}")
    corpus = "\n".join((t.blob(BASE, r) or b"").decode("utf-8", errors="replace")
                       for r in t.src_tree_at(BASE)) + "\n".join(
        (t.blob(rev, p) or b"").decode("utf-8", errors="replace") for p in drivers)
    for n in added_names:
        if re.search(r"(?<![\w])" + re.escape(n) + r"(?![\w])", corpus, re.I):
            bad.append(f"added name {n} already occurs in the frozen set")
    return bad


# ------------------------------------------------------------------ frozen callers
def _hashed_paths(rev):
    """tests/ and examples/ GAUSS files any chain or D-C2.2 manifest hashes (at BASE)"""
    out = set()
    texts = [m.lf(m.blob(BASE, c["path"]) or b"").decode("utf-8", errors="replace") for c in m.cfgs().values()]
    texts.append(t.lf(t.blob(BASE, f"{DC22}/FREEZE_MANIFEST.json") or b"").decode("utf-8", errors="replace"))
    for x in texts:
        for mm in re.finditer(r"((?:tests|examples)/[\w./-]+?\.(?:e|src|inc))\"", x):
            out.add(mm.group(1))
    return sorted(out)


def _signatures(rev, rels):
    out = {}
    for r in rels:
        text = _strip_strings(t.strip_comments((t.blob(rev, r) or b"").decode("utf-8", errors="replace")))
        for mm in re.finditer(r"(?im)^[ \t]*proc\b[^=\n]*=\s*([A-Za-z_]\w*)\s*\(([^)]*)\)", text):
            out[mm.group(1).lower()] = re.sub(r"\s+", "", mm.group(2)).lower()
    return out


def signature_problems(rev):
    before, after = _signatures(BASE, sorted(PINNED)), _signatures(rev, sorted(PINNED))
    changed = {k for k in before if k in after and before[k] != after[k]}
    if changed != CHANGED_SIGNATURES:
        return [f"changed signatures {sorted(changed)} are not CHANGED_SIGNATURES {sorted(CHANGED_SIGNATURES)}"]
    return []


def frozen_files(rev):
    files = [p for p in t.git("ls-tree", "-r", "--name-only", rev, "--", *SCAN_ROOTS).splitlines()
             if p.lower().endswith(SCAN_EXT) and not p.startswith(REL_DIR + "/")]
    return sorted(set(files) | {p for p in _hashed_paths(rev) if t.blob(rev, p) is not None})


def frozen_scan(rev, verbose=False, files=None):
    """frozen callers of the renamed or re-signed names; quaidsControlCreate
    arguments; othnam assignments; the new control fields"""
    bad = []
    watched = {w.lower(): w for w in WATCHED}
    pat = re.compile(r"(?<![\w])(?:" + "|".join(map(re.escape, WATCHED + ("quaidsControlCreate", "othnam")
                                                     + NEW_FIELDS)) + r")(?![\w])", re.I)
    seen = set()
    if files is None:
        # preselect with git grep (case-insensitive, whole words); every hit is then read and screened
        words = WATCHED + ("quaidsControlCreate", "othnam") + NEW_FIELDS
        args = ["grep", "-l", "-i", "-w"] + [x for w in words for x in ("-e", w)] + [rev, "--"]
        specs = [f"{r}*{e}" for r in SCAN_ROOTS for e in SCAN_EXT] + _hashed_paths(rev)
        allf = set(frozen_files(rev))
        try:
            out = t.git(*args, *specs)
        except Exception:   # git grep exits 1 when nothing matches
            out = ""
        files = sorted({h.split(":", 1)[1] for h in out.splitlines() if ":" in h} & allf)
        files_given = None
    else:
        files_given = files
    for p in files:
        raw = (t.blob(rev, p) or b"").decode("utf-8", errors="replace")
        if not pat.search(raw):
            continue
        nocom = t.strip_comments(raw)
        text = _strip_strings(nocom)
        own = set(_bodies(text))
        cnt = _refs(text)   # calls and bare references (a bare zero-argument call also runs)
        for k, n in sorted(cnt.items()):
            if k not in watched or k in own:
                continue
            allow = SCAN_ALLOWED.get((p, k))
            if allow is not None and allow[0] == n:
                seen.add((p, k))
                if verbose:
                    print(f"  OK   {p}: {watched[k]} x{n} allowed: {allow[1][:80]}...")
                continue
            bad.append(f"frozen file {p} calls {watched[k]} ({n} call(s); "
                       + ("not allow-listed" if allow is None else f"allow-listed for {allow[0]}") + ")")
        for k in CHANGED_SIGNATURES:
            if re.search(r"(?<![\w])" + re.escape(k) + r"(?![\w])(?!\s*\()", text, re.I):
                bad.append(f"frozen file {p} names {k} without parentheses (its parameter list changed)")
        for c in _call_texts(text, "quaidsControlCreate"):
            if c.lower() != "quaidscontrolcreate()":
                bad.append(f"frozen file {p} calls {c} (only the bare quaidsControlCreate() is reviewed)")
        for mm in re.finditer(r"([A-Za-z_]\w*)\s*\.\s*othnam\s*=\s*([^;]*);", nocom, re.I):
            rhs = mm.group(2).strip()
            key = re.sub(r"\s+", "", f"{mm.group(1)}.othnam={rhs}").lower()
            if rhs != '""' and (p, key) not in OTHNAM_ALLOWED:
                bad.append(f"frozen file {p} assigns {mm.group(1)}.othnam = {rhs[:40]}")
        for f in NEW_FIELDS:
            if re.search(r"\.\s*" + f + r"(?![\w])", text, re.I):
                bad.append(f"frozen file {p} names the new control field {f}")
    bad += signature_problems(rev)
    for (p, k), (n, why) in SCAN_ALLOWED.items():
        if (p, k) not in seen and (files_given is None or p in files_given):
            bad.append(f"allow-listed frozen call {p}: {k} x{n} not found; review the allow-list")
        base_raw = t.blob(BASE, p)
        if base_raw is None or t.lf(base_raw) != t.lf(t.blob(rev, p) or b""):
            bad.append(f"allow-listed frozen file {p} differs from BASE; its calls were reviewed there")
    return bad


def dc22_check(rev="HEAD", verbose=True):
    bad = []
    say = print if verbose else (lambda *a, **k: None)
    cur = t.blob(rev, f"{DC22}/FREEZE_MANIFEST.json")
    if cur is None or t.sha(cur) != R5_DIGEST:
        bad.append(f"D-C2.2 manifest at {rev} is not the fifth issue {R5_DIGEST[:12]}")
        return bad
    man = json.loads(cur)
    if t.src_tree_at(rev) != t.src_tree_at(BASE):
        bad.append("src/ tree membership differs from BASE")
    for rel, digest in sorted(man["files"].items()):
        now = t.digest_at(rev, rel)
        if rel in PINNED:
            pin = PINNED[rel]
            ok = (digest == pin["old_sha256"] and t.blob_id_at(BASE, rel) == pin["old_blob"]
                  and now == pin["sha256"] and t.blob_id_at(rev, rel) == pin["blob"])
            say(f"{'OK  ' if ok else 'FAIL'} O19 pinned {rel}: {digest[:12]} -> {now[:12]}")
            if not ok:
                bad.append(f"{rel}: not the pinned O19 change")
        elif now != digest:
            bad.append(f"{rel}: changed at {rev} and not an O19 pin")
    missing = [r for r in PINNED if r not in man["files"]]
    if missing:
        bad.append(f"pinned files not in the manifest: {missing}")
    r = dc22_reach(rev, verbose)
    say(f"{'OK  ' if not r else 'FAIL'} D-C2.4 harness and shadowing screen")
    return bad + r


def dc22_reissue(decision, date):
    head = t.git("rev-parse", "HEAD").strip()
    probs = dc22_check(head)
    if os.path.exists(os.path.join(ROOT, R5_COPY)):
        probs.append(f"{R5_COPY} exists")
    st, p1 = authorized_state()
    probs += p1
    b, p2 = dc22_build(st, decision, date, recorded=head) if st is not None else (None, [])
    probs += p2
    if probs:
        print("\n".join(probs))
        sys.exit("REFUSED: D-C2.2 re-issue preconditions fail")
    with open(os.path.join(ROOT, R5_COPY), "wb") as fh:
        fh.write(b["old"])
    with open(os.path.join(ROOT, DC22, "FREEZE_MANIFEST.json"), "wb") as fh:
        fh.write(b["new"])
    with open(os.path.join(ROOT, DC22, "FREEZE_MANIFEST.sha256"), "wb") as fh:
        fh.write(b["side"])
    print(f"D-C2.2: sixth issue {t.sha(b['new'])[:12]}; fifth kept as {R5_COPY}")


def dc22_verify(rev="HEAD"):
    """the committed sixth issue and sidecar equal, byte for byte, the
    complete issue rebuilt from the authorized revision, the pins and the
    approved decision and date"""
    bad = []
    cur, side, kept = (t.blob(rev, f"{DC22}/FREEZE_MANIFEST.json"), t.blob(rev, f"{DC22}/FREEZE_MANIFEST.sha256"),
                       t.blob(rev, R5_COPY))
    if cur is None or side is None or kept is None:
        return [f"D-C2.2: manifest, sidecar or {R5_COPY} not committed at {rev}"]
    if t.sha(kept) != R5_DIGEST or t.blob(BASE, f"{DC22}/FREEZE_MANIFEST.json") != kept:
        bad.append("D-C2.2: kept r5 copy is not the fifth issue at BASE")
    if RECORDED_REVISION is None:
        return bad + ["D-C2.2: RECORDED_REVISION is not pinned"]
    head, probs = authorized_state()
    if head is None:
        return bad + [f"D-C2.2: authorized state: {p}" for p in probs]
    b, probs = dc22_build(head, DECISION, DATE, recorded=RECORDED_REVISION)
    bad += [f"D-C2.2 at the authorized state (BASE plus the pins): {p}" for p in probs]
    if b is not None:
        if t.lf(kept) != b["old"]:
            bad.append("D-C2.2: kept r5 copy is not the fifth issue at the authorized state")
        if t.lf(cur) != b["new"]:
            bad.append(f"D-C2.2: committed manifest is not the complete expected sixth issue (expected "
                       f"{t.sha(b['new'])[:12]}, committed {t.sha(cur)[:12]}; every record field is rebuilt "
                       f"from BASE plus the pins, the recorded revision, the decision and the date)")
        if t.lf(side) != b["side"]:
            bad.append("D-C2.2: sidecar is not exactly the expected text (digest, two spaces, "
                       "FREEZE_MANIFEST.json, newline)")
    if t.lf(side) != f"{t.sha(cur)}  FREEZE_MANIFEST.json\n".encode():
        bad.append("D-C2.2: sidecar does not match the committed manifest")
    return bad + dc22_retained(rev) + dc22_state(rev)


DC22_RETAINED = [f"{DC22}/FREEZE_MANIFEST.{s_}.json" for s_ in ("v1", "r1", "r2", "r3", "r4")]


def dc22_expected_files():
    """the sixth issue's file map, derived without reading the candidate:
    the fifth issue at BASE (authenticated by R5_DIGEST) with the pinned
    digests substituted. Returns (map or None, problems)."""
    r5 = t.blob(BASE, f"{DC22}/FREEZE_MANIFEST.json")
    if r5 is None or t.sha(r5) != R5_DIGEST:
        return None, [f"D-C2.2: manifest at BASE is not the fifth issue {R5_DIGEST[:12]}"]
    files = dict(json.loads(r5)["files"])
    missing = sorted(rel for rel in PINNED if rel not in files)
    if missing:
        return None, [f"D-C2.2: pinned files not in the fifth issue: {missing}"]
    for rel, pin in PINNED.items():
        files[rel] = pin["sha256"]
    return files, []


def dc22_retained(rev="HEAD"):
    """the retained v1, r1-r4 copies at REV are the BASE copies, byte for
    byte (LF); r5 is checked by dc22_verify"""
    bad = []
    for rel in DC22_RETAINED:
        base, now = t.blob(BASE, rel), t.blob(rev, rel)
        if base is None:
            bad.append(f"D-C2.2: retained copy {rel} missing at BASE")
        elif now is None:
            bad.append(f"D-C2.2: retained copy {rel} missing at {rev}")
        elif now != base:
            bad.append(f"D-C2.2: retained copy {rel} at {rev} differs from BASE")
    return bad


def dc22_state(rev="HEAD"):
    """REV is covered by the sixth issue: the committed file map is exactly
    the independently derived one, every expected entry hashes to it at REV,
    the src/ tree is BASE's, the pinned files are the pinned blobs, and the
    D-C2.4 reach screen passes. No digest is taken from the candidate."""
    bad = []
    cur = t.blob(rev, f"{DC22}/FREEZE_MANIFEST.json")
    if cur is None:
        return [f"D-C2.2: manifest not committed at {rev}"]
    exp, probs = dc22_expected_files()
    if exp is None:
        return probs
    got = json.loads(cur).get("files", {})
    if not isinstance(got, dict):
        got = {}
    for rel in sorted(set(exp) - set(got)):
        bad.append(f"D-C2.2: entry {rel} missing from the committed manifest")
    for rel in sorted(set(got) - set(exp)):
        bad.append(f"D-C2.2: extra entry {rel} in the committed manifest")
    for rel in sorted(set(exp) & set(got)):
        if got[rel] != exp[rel]:
            bad.append(f"D-C2.2: entry {rel} is not the expected digest {exp[rel][:12]}")
    for rel, digest in sorted(exp.items()):
        if t.digest_at(rev, rel) != digest:
            bad.append(f"D-C2.2: hash mismatch {rel} at {rev}")
    if t.src_tree_at(rev) != t.src_tree_at(BASE):
        bad.append("D-C2.2: src/ tree membership differs from BASE")
    for rel, p in PINNED.items():
        if t.blob_id_at(rev, rel) != p["blob"]:
            bad.append(f"D-C2.2: {rel} at {rev} is not the pinned blob")
    return bad + dc22_reach(rev)


# ------------------------------------------------------------------ golden
def golden_verify(rev="HEAD"):
    """stage E leaves the G0 print golden and its kept pre-O18 copy as they
    are at BASE: the O18 golden, blob for blob"""
    bad = []
    for rel, want_blob in ((GOLDEN, o18.GOLDEN_NEW_BLOB), (GOLDEN_KEPT, None)):
        now, base = m.blob(rev, rel), m.blob(BASE, rel)
        if now is None or base is None:
            bad.append(f"G0 golden: {rel} missing at {rev} or BASE")
            continue
        if m.lf(now) != m.lf(base):
            bad.append(f"G0 golden: {rel} differs from BASE (stage E must not change the print golden)")
        if want_blob is not None and (blob_id(rev, rel) != want_blob
                                      or m.sha(m.lf(now)) != o18.GOLDEN_NEW_SHA256):
            bad.append(f"G0 golden: {rel} is not the pinned O18 golden")
    if m.blob(rev, GOLDEN_KEPT) is not None and m.sha(m.lf(m.blob(rev, GOLDEN_KEPT))) != o18.GOLDEN_OLD_LF_SHA256:
        bad.append("G0 golden: kept pre-O18 copy is not the adce0bd golden")
    return bad


# ------------------------------------------------------------------ CLI
def pins(rev="HEAD"):
    changed = [p for p in t.git("diff", "--name-only", BASE, rev, "--", "src/").splitlines() if p]
    lines = ["PINNED = {"]
    for rel in sorted(changed):
        ob, nb = blob_id(BASE, rel), blob_id(rev, rel)
        os_, ns = t.digest_at(BASE, rel), t.digest_at(rev, rel)
        lines.append(f'    "{rel}": dict(old_blob="{ob}", old_sha256="{os_}",')
        lines.append(f'        blob="{nb}", sha256="{ns}"),')
    lines.append("}")
    return "\n".join(lines)


def check(rev="HEAD"):
    probs = [p for v in chain_check(rev).values() for p in v[0]]
    probs += dc22_check(rev)
    probs += frozen_scan(rev, verbose=True)
    probs += golden_verify(rev)
    return probs


def verify(rev="HEAD"):
    install()
    bad = []
    try:
        GIT("merge-base", "--is-ancestor", BASE, rev)
    except subprocess.CalledProcessError:
        bad.append(f"BASE {BASE[:12]} is not an ancestor of {rev}")
    bad += chain_verify_rebuild(rev)
    bad += [f"chain: {b}" for b in m.verify(rev)]
    bad += dc22_verify(rev)
    bad += frozen_scan(rev)
    bad += golden_verify(rev)
    # the earlier issues, at BASE on master (O18 verify there runs O16, D-C2.3 and D-C2.2 at 177816f)
    bad += [f"O18 at BASE: {b}" for b in o18.verify(BASE)]
    install()
    for b in bad:
        print(b)
    print(f"O19 verify {'OK' if not bad else 'FAILED'} at {rev}")
    return bad


def main():
    ap = argparse.ArgumentParser()
    sub = ap.add_subparsers(dest="cmd", required=True)
    sub.add_parser("check").add_argument("--rev", default="HEAD")
    sub.add_parser("pins").add_argument("--rev", default="HEAD")
    r = sub.add_parser("reissue")
    r.add_argument("--decision", default=DECISION)
    r.add_argument("--date", default=DATE)
    sub.add_parser("verify").add_argument("--rev", default="HEAD")
    a = ap.parse_args()
    if a.cmd == "pins":
        print(pins(a.rev))
        return 0
    if a.cmd == "check":
        probs = check(a.rev)
        for p in probs:
            print(p)
        print("check " + ("FAILED" if probs else "OK: re-issue preconditions hold"))
        return 1 if probs else 0
    if a.cmd == "reissue":
        if (a.decision, a.date) != (DECISION, DATE):
            sys.exit(f"REFUSED: the approved record is decision {DECISION!r}, date {DATE!r}")
        if m.git("status", "--porcelain").strip():
            sys.exit("REFUSED: working tree not clean; commit first (the tool hashes committed blobs at HEAD)")
        probs = check("HEAD") + state_matches("HEAD")
        if probs:
            print("\n".join(probs))
            sys.exit("REFUSED: re-issue preconditions fail")
        chain_reissue(a.decision, a.date)
        dc22_reissue(a.decision, a.date)
        return 0
    return 1 if verify(a.rev) else 0


if __name__ == "__main__":
    sys.exit(main())
