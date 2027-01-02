"""Pinned re-issue of every freeze manifest that hashes a file changed by
stage D of the fresh-user audit (owner decision O18, 2027-01-01), plus the
additions-only re-issue of the D-C2.3 G0 print golden.

EXPERIMENT ONLY. Stage D edits thirteen src/ files and the changes are not
additions only (message text, comments, a rewritten quaidsSlutzky body).
The O16 pattern is kept: each changed file is pinned by content on both
sides (git blob id and LF SHA-256, before at BASE and after at REV), every
previous manifest is kept, and `verify` rebuilds each re-issued manifest
from its kept copy with only the permitted substitutions and one O18
record and requires byte equality. What differs from O16 is only that a
pinned file may have deleted lines; a drift in any file that is not
pinned still fails, whether or not it is additions only.

Two manifest families:

  * the D-C2.3 chain plus A1 and TVP T2 (the O16 set, same order, digest
    fields and sidecars), through the frozen D-C2.3 tool
    dev/experiments/dc2_exogenous/reissue_frozen_manifests.py, imported
    unchanged. The pinned files they hash: src/quaids.sdf, src/quaids.src,
    src/quaidsslutzky.src and src/quaidsutil.src (all nine that hash
    sources) and src/quaidsrobust.src (A1). Kept copies: <stem>.pre-o18.json next to the
    manifest; symmetry SYM_FREEZE_MANIFEST.v4.json; the T2 pair in kept/
    here (its pre-run manifest covers every tracked file in its directory);
  * D-C2.2 (dev/experiments/dc2_size_power_d2/FREEZE_MANIFEST.json, which
    hashes the whole src/ tree): a fifth issue with all thirteen pins,
    through dc2_reissue_manifest.py, imported unchanged. The fourth issue is
    kept as FREEZE_MANIFEST.r4.json.

The earlier issues are verified at BASE (the last commit where they are
the current issues): `verify` runs the O16 chain verify and the D-C2.2
verify at BASE, then checks that each kept pre-O18 copy is that BASE
manifest byte for byte, so the chain v1 -> ... -> O16/O17 -> O18 is
checked end to end.

G0 print golden: tests/fixtures/g0/g0_print_golden.txt is re-issued
additions only (printQuaids' warning for a fit that did not converge adds
one 4-line block before fits 3 and 4); the original is kept as
g0_print_golden.pre-o18.txt. `verify` checks the kept copy against the
digest recorded when it was generated (sha256 a81f52c4... of the CRLF
file, dev/experiments/dc2_exogenous/README.md) and against BASE, the new
golden against its pin, and that the new golden is the old one plus
exactly the two blocks at lines 348 and 844 (the GAUSS test
tests/quaids_iv_regression_golden_test.e checks the same, with negative
cases).

The authorized state (post-merge fix, 2027-01-01). The re-issue ran at
the clean branch commit RECORDED_REVISION (2cac67c, ec78/stage-d-behaviour),
and every O18 record names it (`gitHead`, D-C2.2 `checkedRevision`). PR #55
was squash-merged as MERGE_COMMIT (4e447ab), so that commit is not in
master's history, and the first verifier, which read it from git history
(the parent of the last commit that changed a re-issued manifest), rebuilt
from 177816f on master and failed. The verifier no longer reads any branch
commit: it rebuilds from AUTHORIZED STATE = BASE's tree with exactly the
PINNED blobs substituted (a commit object made in a private temporary
object directory, parent BASE; nothing is written to the repository). For
every path the re-issue read, the content at RECORDED_REVISION was that
state: the re-issue preconditions (checked there) allow no other change to
a hashed file, and the rebuild from this state reproduces every committed
record and sidecar byte for byte. RECORDED_REVISION is pinned here as the
text the records carry; a forged `gitHead` or `checkedRevision` still
fails. Only BASE (on master) and the pinned blobs (in master's tree since
MERGE_COMMIT) are needed, so a squash merge cannot break it again.

Git transport. The imported tools read the repository through one
`git(...)` function each; this tool replaces it (the files are not edited)
with GIT below: blobs and object ids through one `git cat-file --batch`
process, every other read-only command memoized for the process, so
`verify` runs in seconds instead of minutes (about 12 000 `git show`
subprocesses before). test_reissue_o18.py checks it returns the same bytes
as plain `git show` / `git rev-parse`.

The stock dc2_size_power_d2/dc2_reissue_manifest.py (issues 1-4) defers
its `verify` and `check` to this tool when the D-C2.2 manifest's fifth
`reissues` record is the O18 one (stage O18, tool this file): it verifies
issues 1-4 at BASE itself and calls dc22_verify here for both. dc22_verify
checks the retained v1-r3 copies at REV against BASE byte for byte
(dc22_retained), and dc22_state derives the file map from BASE's fourth
issue plus the pins, never from the candidate (review, 2027-01-01).

Usage (git on PATH; hashes committed blobs, never the working tree):
  python -I dev/experiments/o18_stage_d_behaviour/reissue_o18.py check   [--rev REV]
  python -I dev/experiments/o18_stage_d_behaviour/reissue_o18.py reissue --decision TEXT --date YYYY-MM-DD
  python -I dev/experiments/o18_stage_d_behaviour/reissue_o18.py verify  [--rev REV]
Negative tests: test_reissue_o18.py (no GAUSS).

Reach (why no frozen result depends on the changed behaviour; recorded in
dev/ROADMAP.md O18 and in each record) is REACH below.
"""
import argparse
import atexit
import importlib.util
import json
import os
import re
import shutil
import subprocess
import sys
import tempfile

HERE = os.path.dirname(os.path.abspath(__file__))
ROOT = os.path.normpath(os.path.join(HERE, "..", "..", ".."))
REL_DIR = "dev/experiments/o18_stage_d_behaviour"
TOOL = f"{REL_DIR}/reissue_o18.py"
STAGE = "O18"
# last commit where O16 (chain) and O17 (D-C2.2) are the current issues
BASE = "177816f52dbf339fb98c05af09dd4ada04ea0c2d"
# the clean branch HEAD the O18 re-issue ran at, named by every O18 record;
# dropped by the squash merge, never read (see "The authorized state")
RECORDED_REVISION = "2cac67c996293f69cee230717ec4a9a1e8aaa189"
# PR #55's squash merge on master (provenance only)
MERGE_COMMIT = "4e447ab"


def _load(name, rel):
    spec = importlib.util.spec_from_file_location(name, os.path.join(ROOT, rel))
    mod = importlib.util.module_from_spec(spec)
    spec.loader.exec_module(mod)
    return mod


class _Git:
    """Read-only git transport for the imported tools: `show REV:PATH`,
    `rev-parse NAME` and `cat-file blob ID` through persistent
    `git cat-file --batch` / `--batch-check` processes, every other command
    run once and memoized (except `status`). All commands see a private
    temporary object directory with the repository's as an alternate, so the
    authorized-state commit can be made without writing to the repository."""

    def __init__(self):
        self._memo, self._cat, self._procs = {}, {}, {}
        self._env = self._tmp = self.state = None

    def env(self):
        if self._env is None:
            objects = subprocess.run(["git", "rev-parse", "--git-path", "objects"], cwd=ROOT, capture_output=True,
                                     check=True).stdout.decode().strip()
            objects = os.path.abspath(os.path.join(ROOT, objects))
            self._tmp = tempfile.mkdtemp(prefix="o18-objects-")
            for d in ("pack", "info"):
                os.makedirs(os.path.join(self._tmp, d))
            alt = os.environ.get("GIT_ALTERNATE_OBJECT_DIRECTORIES")
            self._env = dict(os.environ, GIT_OBJECT_DIRECTORY=self._tmp,
                             GIT_ALTERNATE_OBJECT_DIRECTORIES=objects + (os.pathsep + alt if alt else ""))
            atexit.register(self.close)
        return self._env

    def close(self):
        for p in self._procs.values():
            try:
                p.stdin.close()
                p.wait(timeout=10)
            except Exception:
                p.kill()
        self._procs.clear()
        if self._tmp:
            shutil.rmtree(self._tmp, ignore_errors=True)

    def batch(self, mode, spec):
        """(object id, type, content or None) for spec, or None if missing"""
        key = (mode, spec)
        if key not in self._cat:
            p = self._procs.get(mode)
            if p is None:
                p = self._procs[mode] = subprocess.Popen(["git", "cat-file", mode], cwd=ROOT, env=self.env(),
                                                         stdin=subprocess.PIPE, stdout=subprocess.PIPE)
            p.stdin.write(spec.encode("utf-8") + b"\n")
            p.stdin.flush()
            head = p.stdout.readline().rstrip(b"\n").split(b" ")
            res = None
            if len(head) == 3 and head[1] in (b"blob", b"tree", b"commit", b"tag") and head[2].isdigit():
                data = None
                if mode == "--batch":
                    data = p.stdout.read(int(head[2]))
                    p.stdout.read(1)
                res = (head[0].decode(), head[1].decode(), data)
            self._cat[key] = res
        return self._cat[key]

    def _raw(self, args):
        fail = subprocess.CalledProcessError(128, ["git", *args])
        if args[0] == "show" and len(args) == 2 and ":" in args[1] and not args[1].startswith("-"):
            r = self.batch("--batch", args[1])
            if r is None:
                raise fail
            if r[1] == "blob":
                return r[2]
        elif args[0] == "rev-parse" and len(args) == 2 and not args[1].startswith("-"):
            r = self.batch("--batch-check", args[1])
            if r is None:
                raise fail
            return (r[0] + "\n").encode()
        elif args[:2] == ("cat-file", "blob") and len(args) == 3:
            r = self.batch("--batch", args[2])
            if r is None or r[1] != "blob":
                raise fail
            return r[2]
        return subprocess.run(["git", *args], cwd=ROOT, env=self.env(), capture_output=True, check=True).stdout

    def __call__(self, *args, binary=False):
        key = (args, binary)
        if key in self._memo:
            r = self._memo[key]
            if isinstance(r, subprocess.CalledProcessError):
                raise r
            return r
        try:
            out = self._raw(args)
        except subprocess.CalledProcessError as e:
            if args[0] != "status":
                self._memo[key] = e
            raise
        r = out if binary else out.decode("utf-8")
        if args[0] != "status":
            self._memo[key] = r
        return r


GIT = _Git()
m = _load("dc23", "dev/experiments/dc2_exogenous/reissue_frozen_manifests.py")
o16 = _load("reissue_o16", "dev/experiments/o16_stone_quaids_label/reissue_o16.py")
t = _load("dc22", "dev/experiments/dc2_size_power_d2/dc2_reissue_manifest.py")
for _mod in (m, o16.m, t):
    _mod.git = GIT

# BEGIN PINS (content pins: git blob id and SHA-256 of the LF bytes, at BASE and after)
PINNED = {
    "src/pubtable_quaids.src": dict(old_blob="5aa8170bae7d3b19f185272b2f10f528cb174b38", old_sha256="47a5c1ab5b119c30d46b4ad9df9958ffd8b3ee09c855aac564a7c456117096d3",
        blob="4746013f2f859140efafacf84f97fdb3391c363c", sha256="a5ebdd1a4a8d0e0386951e1d19db3f6048d92e341f23417b9bf6beaa7862f31c"),
    "src/pubtable_quaidsext.src": dict(old_blob="aaa9e957a9da981961a54da2ddc3e3906d13fa96", old_sha256="46fc0247453447cd745434a454a81c2d3afa25601e47fea73bfd21134a844850",
        blob="f9cdbfce2514cc70e9391f53912e57ddd1988fd0", sha256="2e4b905f876415b5712d0a9e1f2b2fd29ea2d609a5e59eec5282f88e4e8b02a6"),
    "src/quaids.sdf": dict(old_blob="b3b790a3c6b184fb3e04fef35d5c5d6537df1b94", old_sha256="1bd60ba2dcc56c5bf2eb8bc5472a2a7d3591367dbc6ec506d6c6551dfa1a6972",
        blob="f812d8f3465d74233dff3a6f614489ca74ad5b59", sha256="600c28dcf7382f89b6341ab813c966b3511270d30266ef1afaf3757ce2bc5a6c"),
    "src/quaids.src": dict(old_blob="e0615c6963681f51b6fb4a3d0e18626495d6f993", old_sha256="0a8c72e9057a00dec120cded370a52dd72a7cefc922fc64f19de8562458f1bc4",
        blob="d37d19cc5da1b5232aad184082d25d5283eca8be", sha256="5df1615954ad43018a57865a73da6a04d2d09ff55864603e3a1daca2e9106085"),
    "src/quaidscurvature.src": dict(old_blob="a179d2e41c5feb7a7e1e320b163e7aa00d2df988", old_sha256="46e6678d6fac0da88a9ed289868e08767db36fbd65f97e61bd56b6e102d78c93",
        blob="595b92b4e96933106beba98262ffdbecacf74fd8", sha256="9dc6c3aea3c15929786f01fcf594f0cc0d92e9c985ea94a0929905e9cc67bc06"),
    "src/quaidsformula.src": dict(old_blob="e51e14eb12ebc325aa9af67658a013a87db66dff", old_sha256="de5334ac8487e05d06fb2159b72e5c6e686d3b5d43c021c2241bcf51c401db73",
        blob="f834b6f61cc4effc138a72543cc467a7998f8715", sha256="1749dd01bb612380fa482ec0cfb4579e9f69cb276c00e2e1556aa0b9b2a3db12"),
    "src/quaidspost.src": dict(old_blob="c5020c805600f6b8a83bdc9d30e7849da322534f", old_sha256="a990c28571cab212a52bb63a9d5a5ede67467f01033d786065d016262419fb1f",
        blob="f73896caa23657bf92425aa2c05a6078ceede9bb", sha256="386edeaa2b0ea9dbc30e7d1fc49e891484410ed6fe34522d20cfb1f1f7001ef5"),
    "src/quaidsrobust.src": dict(old_blob="a2be0230c78c9b3a5cc995750545ca5acdfb4c5e", old_sha256="b8e44db344b67a5ee09ee1f88bfbe4cdbb5022c1f9e34b98442e8c73ed4cb2c0",
        blob="7b11857252385276530d0fde95f9090f44648975", sha256="82b598c3f7e5d258f922fdafa7c1cf8c83394c3ab722cc7dafaf86f861ca0cd2"),
    "src/quaidsslutzky.src": dict(old_blob="d2d04f2ece6320884480c07f45dceda98953fe47", old_sha256="8a0599390f7baddd69c75b13acf08cf15640f2a25ce4a1dcdd55f298ff1f15b6",
        blob="7db606cb9aefbc6ee68bed7a640d2efe93f701f1", sha256="7cc9d508be92c2540c956f6927e643d9c2df55c2273c6352888886f6d825f714"),
    "src/quaidsslutzkyfit.src": dict(old_blob="e1cc10ac8982daa51e2c5ae8ce23e87745507a84", old_sha256="45005d4fbc2940649a5676bce0c47c47344783b5aed133c4a368d301a7bae45a",
        blob="74367f47720c6acb0df53b60ecc73f4db1810a5b", sha256="54a9b82d4ec47abeb7f8660c5e92f113c5b9f02da0cb214e92a74df95be101e9"),
    "src/quaidstests.src": dict(old_blob="c31689283e2e1bc2b6016691fe261ec607fd69da", old_sha256="88d9f606ce03ed598b4d0a0b5c85aec4f2dd245603175430a1707bbbb20321ae",
        blob="14bb003fa03db5b03e421b4ba15447cdcda9aaeb", sha256="24d4b33212b47c13b8f5cc6a618c374f4443c0da51882c83f4c4d0c985416467"),
    "src/quaidstrend.src": dict(old_blob="eff17fc6d16e23f06f52a3efdd35d4e1009daadc", old_sha256="27ae56341fab829955140e2a38be32612ba10e044b974a12599f0c282e1db6aa",
        blob="4557b2b17d8af960d77786cc417e1f5c51fda641", sha256="7dc7641452b456a2843070b2b2f9bd19151f1dfdc3f95681d0cdaeab684bb6f4"),
    "src/quaidsutil.src": dict(old_blob="2cb174a9600cbd1ae5a2f57207555c20978c154a", old_sha256="8c35a998784e443753988d0ab5f461392e7ee9b23a0bb3ec895f76294c0030af",
        blob="cee65369fcf1bb729467b24dd650a4d587fc9d2a", sha256="cc2192d5c182d3b8130d50b5c7b88607fedb89c9fc59aa62571a5829b402c845"),
}
GOLDEN_NEW_SHA256 = "e4934f88972f7478ce5d02ab243958a4a65376a4a3f55476cc0fd54160df5b76"
GOLDEN_NEW_BLOB = "0c097e4808602ece5a4dc8787c4849f0f647f6cd"
# END PINS

CHAIN_PINNED = ("src/quaids.sdf", "src/quaids.src", "src/quaidsslutzky.src", "src/quaidsrobust.src",
                "src/quaidsutil.src")

MANIFESTS = [
    (n, path, side, sections,
     (f"{REL_DIR}/kept/tvp_speed_t2.{os.path.basename(path).replace('.json', '.pre-o18.json')}"
      if n in ("t2", "t2prerun") else
      "SYM_FREEZE_MANIFEST.v4.json" if n == "sym" else
      os.path.basename(path).replace(".json", ".pre-o18.json")), srt)
    for n, path, side, sections, _copy, srt in o16.MANIFESTS]
DIGEST_FIELDS = o16.DIGEST_FIELDS

# manifest digests (LF) at BASE -- the O16 issues
PRIOR = {
    "anderson": "e9fbbc62", "d1": "f877799a", "sym": "7d73150c", "d2": "8bda4040", "prerun": "70afdb7e",
    "d5": "44405850", "a1": "ecc5c449", "t2": "52e9e8b2", "t2prerun": "8499212d",
}  # prefixes; the full digests are read at BASE and must start with these

DC22 = "dev/experiments/dc2_size_power_d2"
R4_DIGEST = "d9c45af135c3b6ef639677820d1f8d0ed56bdb5a5c727c45fa112039cb78fd0e"
R4_COPY = f"{DC22}/FREEZE_MANIFEST.r4.json"

GOLDEN = "tests/fixtures/g0/g0_print_golden.txt"
GOLDEN_KEPT = "tests/fixtures/g0/g0_print_golden.pre-o18.txt"
GOLDEN_OLD_CRLF_SHA256 = "a81f52c4fc9c716d0ea927e7170c848682e0caac684bf68e773bdceb6e7b08c5"
GOLDEN_OLD_LF_SHA256 = "39548e82cdb14b6087a0ed489b222f780e9b3d83885d86262e4f6e4823e6baa5"
_W2 = "         The estimates, standard errors and tests below are not valid results;"
_W3 = "         raise aCtl.maxiter, change the start, or see TROUBLESHOOTING_GUIDE.md."
GOLDEN_BLOCKS = (
    (347, ["WARNING: this fit did not converge (qOut.converged = 0, 200 iterations, last change 7.987).", _W2, _W3, ""]),
    (843, ["WARNING: this fit did not converge (qOut.converged = 0, 200 iterations, last change 190.8).", _W2, _W3, ""]),
)

# procedures whose behaviour stage D changes directly; the reach screen adds
# every src procedure that calls one, transitively (changed_closure), and
# matches case-insensitively (GAUSS names are case-insensitive)
DIRECT_CHANGED = ("quaidsSlutzky", "printQuaids", "quaidsRobustFit", "quaidsRobustBootstrapFit",
                  "ptFromQuaids", "ptModelFromQuaids", "quaidsHomogeneityTest", "quaidsJointTest",
                  "quaidsQuadraticTest", "quaidsFull", "quaidsTrendFit", "quaidsCurvatureFit",
                  "quaidsCurvatureBootstrapFit", "quaidsFit", "_quaidsNormalizeWeight")
CHANGED_PROCS = DIRECT_CHANGED
# D-C2.4 driver calls into the changed set that are known to be compatible:
# (driver file, lower-case name) -> (exact number of calls, reason)
_FIT_OK = ("the fit's own consistent sample: w, prices and totexp with T rows, the shifters and instruments "
           "T-row matrices or scalar 0, no sampling weight; the new row guards pass, weightNorm is ones and "
           "effN = nobs as before, and no estimate changes (the G0 numeric golden, 28 IV fits, every field, "
           "is bit-identical)")
_UNW = ("called with weight 0 (the default): _quaidsNormalizeWeight's unweighted branch returns "
        "(0, ones(T,1), nobs, nobs) exactly as at BASE; the scaled Kish n applies only to a real weight "
        "below 1e-100")
REACH_ALLOWED = {
    ("dc2_lib.src", "quaidsfit"): (2, "lines 549 and 635: " + _FIT_OK),
    ("dc2_lib.src", "_quaidsauxivfit"): (1, "line 652, weight 0: refits quaidsFit on the same consistent sample; "
                                          + _FIT_OK),
    ("dc2_lib.src", "_quaidsnormalizeweight"): (1, "line 302, _quaidsNormalizeWeight(0, nobs, ...): " + _UNW),
    ("dc2_lib.src", "quaidsweakivfit"): (1, "line 702, no weight argument: " + _UNW),
    ("dc2_prereq.e", "quaidsfit"): (2, "lines 162 and 196 (intcpt 0 at 196): " + _FIT_OK),
}
# the two frozen files that name quaidsSlutzky/quaidsRobustFit and why the change does not reach them
REACH_EXCEPTIONS = {
    "dev/experiments/convergence-anderson/slutzky_eig_check.e":
        "calls quaidsSlutzky on a fit with symmetry imposed (aCtl.homogenous = 1): gamma is symmetric, where "
        "the new and old matrices agree to rounding (tests/quaids_slutzky_legacy_test.e, max diff 3e-16); its "
        "conclusions use its own replica _slutzkyMaxEig, which is unchanged; no output of it is recorded",
    "dev/prototypes/aids_direct_lm/quaidsdirectcov_test.e":
        "calls quaidsRobustFit on an unweighted fit with the fit's own full sample, where the U8 guard passes "
        "and the result is unchanged (it is run in tests/run_source_tests.ps1)",
}

REACH = ("stage D changes, all outside every frozen computation: quaidsSlutzky (printed eigenvalue summaries "
         "only; unchanged for symmetric gamma), quaidsRobustFit (refuses a sample or weight that is not the "
         "fit's, up to scale, compared elementwise with the new qOut.weightNorm; unchanged otherwise), errorlog instead of print+stop and a quaidsFit row-count guard (error "
         "paths only; only a nonmissing scalar 0 is a shifter or instrument sentinel), Kish n scaled before "
         "squaring only when every weight is below 1e-100 (otherwise bit-identical), printQuaids warning for a fit that did not converge (print only), ptFromQuaids/"
         "ptModelFromQuaids (refusal, exogenous export, names, notes), new quaidsRobustBootOut and quaidsOut fields, "
         "comments (quaids.sdf, docs in source). No estimate, variance, seed, iteration, gate or protocol "
         "changes for valid inputs: the G0 numeric golden (28 IV fits, every field) stays bit-identical. "
         "Every other frozen driver (case-insensitive scan of dev/experiments and dev/prototypes): quaidsFit "
         "is called in 164 files, always with matrix or scalar-0 shifters and instruments (no other scalar), "
         "weighted only in dc4_4_validation/timing_h10000.e, a timing run with ordinary weights (Kish n "
         "unchanged there); quaidsStabilityMultiStart (pr202 d3/d5) refits through quaidsFit on its "
         "own unweighted samples; _quaidsNormalizeWeight(0, ...) in convergence-anderson/pilot_lib.src is the "
         "unchanged unweighted branch, and quaidsfit_anderson_prototype.src keeps its own copy of quaidsFit; "
         "quaidsSlutzky and quaidsRobustFit are named only by "
         + "; ".join(f"{k}: {v}" for k, v in REACH_EXCEPTIONS.items())
         + ". D-C2.4 drivers (screened case-insensitively against the changed procedures and every src "
           "procedure that calls one, including the legacy quaids() wrapper): only the allow-listed "
           "compatible calls "
         + "; ".join(f"{f} {k} x{n} ({why})" for (f, k), (n, why) in sorted(REACH_ALLOWED.items()))
         + "; see dev/ROADMAP.md O18")


DECISION = "owner decision O18 (2027-01-01), dev/ROADMAP.md"
DATE = "2027-01-01"


def provenance(rel):
    return "stage D (ec78/stage-d-behaviour), owner decision O18"


# ------------------------------------------------------------------ chain
def install():
    # the blob cache is keyed by (rev, path), so it is valid under either
    # configuration; it is cleared only when switching from another one
    # (clearing it on every call would also drop the in-memory blobs the
    # negative tests substitute)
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
            bad.append(f"{name}: {full} changed but is not an O18 pinned file")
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
            bad.append(f"{name}: {full} is not the pinned O18 change")
    return bad


def chain_check(rev="HEAD", verbose=True):
    install()
    allp, pending = {}, {}
    for name in m.cfgs():
        if verbose:
            print(f"== {name}: {m.cfgs()[name]['path']}")
        p, plan = m.check_manifest(name, rev, verbose, pending)
        # a pinned file may delete lines (the O18 difference from O16)
        p = [x for x in p if not any(x == f"{name}: {f} is not an additions-only change from its frozen base"
                                     for f in CHAIN_PINNED)]
        # the D-C2.3 shadowing screen reads a rewritten or moved proc line as an
        # added definition; a name the same pinned file already defined at BASE
        # is a redefinition in place, not shadowing (new names: dc22_reach)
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
            p.append(f"{name}: manifest digest {cur_d[:12]} is not the O16 issue at BASE")
        allp[name] = (p, plan)
        if plan:
            pending[name] = cur_d
    return allp


def authorized_state():
    """The commit the rebuild reads: BASE's tree with exactly the PINNED
    blobs substituted, parent BASE, made once per process in GIT's private
    object directory (nothing is written to the repository). Needs only BASE
    and the pinned blobs, never a branch commit (see "The authorized state").
    Returns (commit id, problems)."""
    if GIT.state is not None:
        return GIT.state
    env = dict(GIT.env(), GIT_INDEX_FILE=os.path.join(GIT._tmp, "index"),
               GIT_AUTHOR_NAME="O18 verifier", GIT_AUTHOR_EMAIL="o18@invalid", GIT_AUTHOR_DATE="2027-01-01T00:00:00Z",
               GIT_COMMITTER_NAME="O18 verifier", GIT_COMMITTER_EMAIL="o18@invalid",
               GIT_COMMITTER_DATE="2027-01-01T00:00:00Z")

    def run(*a, inp=None):
        return subprocess.run(["git", *a], cwd=ROOT, env=env, input=inp, capture_output=True,
                              check=True).stdout.decode().strip()

    bad, info = [], []
    try:
        run("cat-file", "-e", BASE + "^{commit}")
    except subprocess.CalledProcessError:
        GIT.state = (None, [f"BASE {BASE[:12]} is not in this repository"])
        return GIT.state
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
        GIT.state = (None, bad)
        return GIT.state
    run("read-tree", BASE)
    run("update-index", "--index-info", inp=("\n".join(info) + "\n").encode())
    tree = run("write-tree")
    commit = run("commit-tree", tree, "-p", BASE, "-m",
                 f"O18 authorized state: BASE plus the {len(PINNED)} pinned blobs (private to the verifier)")
    GIT.state = (commit, [])
    return GIT.state


def chain_build(head, decision, date, recorded=None):
    """The complete expected O18 issue of every chain, A1 and T2 manifest,
    built from the manifests and sources at `head` (where the re-issue
    preconditions must hold), the pins and the approved decision and date;
    the records name `recorded` (default `head`).
    Returns ({name: dict(old, new, side, copy)}, problems)."""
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
            reason=("pinned modifications of the stage D source files this manifest hashes (not additions "
                    "only; pinned by content on both sides), and digests of re-issued manifests of the same "
                    "chain; every other entry is unchanged"),
            reach=REACH, previousManifestSha256=old_d, previousManifestCopy=cp, gitHead=recorded or head,
            entries=rec, tool=TOOL))
        nb = m.dump(man, c["sort"])
        newdig[name] = m.sha(nb)
        out[name] = dict(old=old_bytes, new=nb, copy=cp,
                         side=m.sidecar_text(newdig[name], c["path"]) if c["sidecar"] else None)
    return out, probs


def chain_reissue(decision, date):
    head = m.git("rev-parse", "HEAD").strip()
    built, probs = chain_build(head, decision, date)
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
    """Each kept copy is the O16 issue at BASE; each committed manifest and
    sidecar equals, byte for byte, the complete O18 issue rebuilt from the
    authorized state (BASE plus the pins), the recorded revision, the pins
    and the approved decision and date -- no field of the committed record
    is trusted; the sources at REV are the pinned blobs."""
    bad = []
    for full in CHAIN_PINNED:
        if blob_id(rev, full) != PINNED[full]["blob"]:
            bad.append(f"{full} at {rev} is not the pinned O18 blob {PINNED[full]['blob'][:12]}")
    head, probs = authorized_state()
    if head is None:
        return bad + [f"chain: authorized state: {p}" for p in probs]
    built, probs = chain_build(head, DECISION, DATE, recorded=RECORDED_REVISION)
    bad += [f"chain at the authorized state (BASE plus the pins): {p}" for p in probs]
    for name, c in m.cfgs().items():
        if name not in built:
            bad.append(f"{name}: no expected O18 issue could be built")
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
            bad.append(f"{name}: kept copy is not the O16 issue at BASE {PRIOR[name]}")
        if cur_b != b["new"]:
            bad.append(f"{name}: committed manifest is not the complete expected O18 issue "
                       f"(expected {m.sha(b['new'])[:12]}, committed {m.sha(cur_b)[:12]}; every record field "
                       f"is rebuilt from BASE plus the pins, the recorded revision {RECORDED_REVISION[:12]}, "
                       f"the decision and the date)")
        if c["sidecar"]:
            sb = m.blob(rev, c["sidecar"])
            if sb is None or m.lf(sb) != b["side"]:
                bad.append(f"{name}: sidecar is not exactly the expected text for {m.sha(b['new'])[:12]}")
    return bad


# ------------------------------------------------------------------ D-C2.2
def dc22_build(head, decision, date, recorded=None):
    """The complete expected fifth issue and its sidecar, from the fourth
    issue at `head` (which must be the one at BASE), the pins and the
    approved decision and date; the record names `recorded` (default
    `head`)."""
    r4_b = t.blob(head, f"{DC22}/FREEZE_MANIFEST.json")
    if r4_b is None or t.sha(r4_b) != R4_DIGEST:
        return None, [f"D-C2.2 manifest at {head} is not the fourth issue {R4_DIGEST[:12]}"]
    r4_bytes = t.lf(r4_b)
    r4 = json.loads(r4_bytes)
    rec = dict(
        stage=STAGE, date=date, decision=decision,
        reason=(f"{len(PINNED)} pinned modifications of src/ files (stage D behaviour changes; not additions "
                "only; pinned by content on both sides); no other entry, seed, gate or design changes, and any "
                "other change under src/ still fails"),
        previousManifestSha256=R4_DIGEST, previousManifestCopy=R4_COPY,
        checkedRevision=recorded or head,
        modified={rel: dict(previousSha256=p["old_sha256"], previousBlob=p["old_blob"], sha256=p["sha256"],
                            blob=p["blob"], provenance=provenance(rel)) for rel, p in sorted(PINNED.items())},
        reach=REACH,
        gCompatNote=("protocol section 8.2 G-COMPAT is unchanged: the run commit is still a branch from the "
                     "freeze commit, where the v1 manifest verifies"),
        hashForm="sha256 of committed blob bytes after CRLF -> LF (the make_freeze_manifest.py rule)",
        tool=TOOL)
    man = json.loads(json.dumps(r4))
    for rel, pin in PINNED.items():
        man["files"][rel] = pin["sha256"]
    man["reissues"] = r4["reissues"] + [rec]
    data = t.dump(man)
    return dict(old=r4_bytes, new=data, side=f"{t.sha(data)}  FREEZE_MANIFEST.json\n".encode()), []


def _strip_strings(text):
    return re.sub(r'"(?:[^"\\\n]|\\.)*"', '""', text)


def _bodies(text):
    """proc name (lower case) -> body text, lexical, comments and string
    literal contents stripped (a name inside a message is not a call)"""
    text = _strip_strings(t.strip_comments(text))
    out = {}
    for mm in re.finditer(r"(?im)^[ \t]*proc\b[^=\n]*=\s*([A-Za-z_]\w*)\s*\(", text):
        end = re.compile(r"(?im)^[ \t]*endp\s*;").search(text, mm.end())
        body = text[mm.end():end.start() if end else len(text)]
        out[mm.group(1).lower()] = out.get(mm.group(1).lower(), "") + "\n" + body
    return out


def _calls(text):
    """called identifiers (lower case) -> count; GAUSS names are case-insensitive"""
    cnt = {}
    for mm in re.finditer(r"(?<![\w])([A-Za-z_]\w*)\s*\(", text):
        k = mm.group(1).lower()
        cnt[k] = cnt.get(k, 0) + 1
    return cnt


def _call_texts(text, name):
    """every call of `name` (case-insensitive) with its argument text,
    whitespace collapsed, in order"""
    out = []
    for mm in re.finditer(r"(?<![\w])" + re.escape(name) + r"\s*\(", text, re.I):
        i, depth = mm.end(), 1
        while i < len(text) and depth:
            depth += {"(": 1, ")": -1}.get(text[i], 0)
            i += 1
        out.append(name + "(" + re.sub(r"\s+", "", text[mm.end():i - 1]) + ")")
    return out


def changed_closure(rev):
    """the directly changed procedures plus every src procedure that calls
    one, transitively (the legacy quaids() wrapper, quaidsRobustFullFit(),
    the workflows, ...); lower case"""
    bodies = {}
    for r in t.src_tree_at(rev):
        for k, v in _bodies((t.blob(rev, r) or b"").decode("utf-8", errors="replace")).items():
            bodies[k] = bodies.get(k, "") + v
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


def dc22_reach(rev, verbose=False):
    """no D-C2.4 harness driver calls a changed procedure, directly or through
    a src procedure that calls one (case-insensitive), except the
    allow-listed calls, each with its exact count and reason; the modified
    files define the same names as at BASE, except the one new private
    helper, which no frozen file or driver names"""
    bad = []
    drivers = [p for p in t.git("ls-tree", "--name-only", rev, "--", t.HARNESS_DIR + "/").splitlines()
               if p.lower().endswith(t.HARNESS_EXT)]
    if not drivers:
        bad.append("no D-C2.4 harness drivers found")
    closure = changed_closure(rev)
    for p in drivers:
        text = _strip_strings(t.strip_comments((t.blob(rev, p) or b"").decode("utf-8", errors="replace")))
        own = set(_bodies(text))
        got = {k: v for k, v in _calls(text).items() if k in closure and k not in own}
        for k, n in sorted(got.items()):
            allow = REACH_ALLOWED.get((os.path.basename(p), k))
            if allow is not None and allow[0] == n:
                if verbose:
                    print(f"  OK   {p}: {k} x{n} allowed: {allow[1]}")
                continue
            name = next((c for c in DIRECT_CHANGED if c.lower() == k), k)
            bad.append(f"D-C2.4 harness driver {p} calls {name} ({n} call(s); "
                       + ("not allow-listed" if allow is None else f"allow-listed for {allow[0]}") + ")")
        for (f, k), (n, why) in REACH_ALLOWED.items():
            if f == os.path.basename(p) and k not in got:
                bad.append(f"allow-listed call {f}: {k} x{n} no longer present; review the allow-list")
        # an allow-list entry was reviewed against the driver as it is at BASE:
        # the driver must be unchanged, and each allowed call (arguments
        # included) must be the BASE call, so a same-count substitution such
        # as weight 0 -> seqa(1, 1, nobs) fails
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
    added_names = set()
    for rel in PINNED:
        before = set(t.defined_names((t.blob(BASE, rel) or b"").decode("utf-8", errors="replace")))
        after = set(t.defined_names((t.blob(rev, rel) or b"").decode("utf-8", errors="replace")))
        if before - after:
            bad.append(f"{rel}: O18 removes defined names {sorted(before - after)}")
        added_names |= after - before
    if added_names != {"_quaidsSlutzkyEigObs"}:
        bad.append(f"O18 added definitions {sorted(added_names)}, expected only _quaidsSlutzkyEigObs")
    corpus = "\n".join((t.blob(BASE, r) or b"").decode("utf-8", errors="replace")
                       for r in t.src_tree_at(BASE)) + "\n".join(
        (t.blob(rev, p) or b"").decode("utf-8", errors="replace") for p in drivers)
    for n in added_names:
        if re.search(r"(?<![\w])" + re.escape(n) + r"(?![\w])", corpus, re.I):
            bad.append(f"added name {n} already occurs in the frozen set")
    return bad


def dc22_check(rev="HEAD", verbose=True):
    bad = []
    say = print if verbose else (lambda *a, **k: None)
    cur = t.blob(rev, f"{DC22}/FREEZE_MANIFEST.json")
    if cur is None or t.sha(cur) != R4_DIGEST:
        bad.append(f"D-C2.2 manifest at {rev} is not the fourth issue {R4_DIGEST[:12]}")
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
            say(f"{'OK  ' if ok else 'FAIL'} O18 pinned {rel}: {digest[:12]} -> {now[:12]}")
            if not ok:
                bad.append(f"{rel}: not the pinned O18 change")
        elif now != digest:
            bad.append(f"{rel}: changed at {rev} and not an O18 pin")
    missing = [r for r in PINNED if r not in man["files"]]
    if missing:
        bad.append(f"pinned files not in the manifest: {missing}")
    r = dc22_reach(rev, verbose)
    say(f"{'OK  ' if not r else 'FAIL'} D-C2.4 harness and shadowing screen")
    return bad + r


def dc22_reissue(decision, date):
    head = t.git("rev-parse", "HEAD").strip()
    probs = dc22_check(head)
    if os.path.exists(os.path.join(ROOT, R4_COPY)):
        probs.append(f"{R4_COPY} exists")
    b, p2 = dc22_build(head, decision, date)
    probs += p2
    if probs:
        print("\n".join(probs))
        sys.exit("REFUSED: D-C2.2 re-issue preconditions fail")
    with open(os.path.join(ROOT, R4_COPY), "wb") as fh:
        fh.write(b["old"])
    with open(os.path.join(ROOT, DC22, "FREEZE_MANIFEST.json"), "wb") as fh:
        fh.write(b["new"])
    with open(os.path.join(ROOT, DC22, "FREEZE_MANIFEST.sha256"), "wb") as fh:
        fh.write(b["side"])
    print(f"D-C2.2: fifth issue {t.sha(b['new'])[:12]}; fourth kept as {R4_COPY}")


def dc22_verify(rev="HEAD"):
    """the committed fifth issue and sidecar equal, byte for byte, the
    complete issue rebuilt from the authorized state (BASE plus the pins),
    the recorded revision, the pins and the approved decision and date; then
    the state at REV (dc22_state)"""
    bad = []
    cur, side, kept = (t.blob(rev, f"{DC22}/FREEZE_MANIFEST.json"), t.blob(rev, f"{DC22}/FREEZE_MANIFEST.sha256"),
                       t.blob(rev, R4_COPY))
    if cur is None or side is None or kept is None:
        return [f"D-C2.2: manifest, sidecar or {R4_COPY} not committed at {rev}"]
    if t.sha(kept) != R4_DIGEST or t.blob(BASE, f"{DC22}/FREEZE_MANIFEST.json") != kept:
        bad.append("D-C2.2: kept r4 copy is not the fourth issue at BASE")
    head, probs = authorized_state()
    if head is None:
        return bad + [f"D-C2.2: authorized state: {p}" for p in probs]
    b, probs = dc22_build(head, DECISION, DATE, recorded=RECORDED_REVISION)
    bad += [f"D-C2.2 at the authorized state (BASE plus the pins): {p}" for p in probs]
    if b is not None:
        if t.lf(kept) != b["old"]:
            bad.append("D-C2.2: kept r4 copy is not the fourth issue at the authorized state")
        if t.lf(cur) != b["new"]:
            bad.append(f"D-C2.2: committed manifest is not the complete expected fifth issue (expected "
                       f"{t.sha(b['new'])[:12]}, committed {t.sha(cur)[:12]}; every record field is rebuilt "
                       f"from BASE plus the pins, the recorded revision {RECORDED_REVISION[:12]}, the decision "
                       f"and the date)")
        if t.lf(side) != b["side"]:
            bad.append("D-C2.2: sidecar is not exactly the expected text (digest, two spaces, "
                       "FREEZE_MANIFEST.json, newline)")
    if t.lf(side) != f"{t.sha(cur)}  FREEZE_MANIFEST.json\n".encode():
        bad.append("D-C2.2: sidecar does not match the committed manifest")
    return bad + dc22_retained(rev) + dc22_state(rev)


DC22_RETAINED = [f"{DC22}/FREEZE_MANIFEST.{s}.json" for s in ("v1", "r1", "r2", "r3")]


def dc22_expected_files():
    """the fifth issue's file map, derived without reading the candidate:
    the fourth issue at BASE (authenticated by R4_DIGEST) with the 13 pinned
    digests substituted. Returns (map or None, problems)."""
    r4 = t.blob(BASE, f"{DC22}/FREEZE_MANIFEST.json")
    if r4 is None or t.sha(r4) != R4_DIGEST:
        return None, [f"D-C2.2: manifest at BASE is not the fourth issue {R4_DIGEST[:12]}"]
    files = dict(json.loads(r4)["files"])
    missing = sorted(rel for rel in PINNED if rel not in files)
    if missing:
        return None, [f"D-C2.2: pinned files not in the fourth issue: {missing}"]
    for rel, pin in PINNED.items():
        files[rel] = pin["sha256"]
    return files, []


def dc22_retained(rev="HEAD"):
    """the retained v1, r1, r2 and r3 copies at REV are the BASE copies,
    byte for byte (LF); r4 is checked by dc22_verify"""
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
    """REV is covered by the fifth issue: the committed file map is exactly
    the independently derived one (dc22_expected_files: no missing, extra or
    rehashed entry), every expected entry hashes to it at REV, the src/ tree
    is BASE's, the pinned files are the pinned blobs, and the D-C2.4 reach
    screen passes. No digest is taken from the candidate manifest."""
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
    bad = []
    kept, new, base = m.blob(rev, GOLDEN_KEPT), m.blob(rev, GOLDEN), m.blob(BASE, GOLDEN)
    if kept is None or new is None or base is None:
        return ["G0 golden: kept copy, golden or BASE golden missing"]
    kept_lf, new_lf = m.lf(kept), m.lf(new)
    if m.sha(kept_lf) != GOLDEN_OLD_LF_SHA256 or m.sha(m.crlf(kept_lf)) != GOLDEN_OLD_CRLF_SHA256:
        bad.append("G0 golden: kept pre-O18 copy is not the adce0bd golden (recorded a81f52c4)")
    if m.lf(base) != kept_lf:
        bad.append("G0 golden: kept pre-O18 copy differs from the golden at BASE")
    if m.sha(new_lf) != GOLDEN_NEW_SHA256 or blob_id(rev, GOLDEN) != GOLDEN_NEW_BLOB:
        bad.append("G0 golden: re-issued golden is not the pinned O18 golden")
    old_l, new_l = kept_lf.decode().split("\n"), new_lf.decode().split("\n")
    exp, prev = [], 0
    for at, block in GOLDEN_BLOCKS:
        exp += old_l[prev:at] + block
        prev = at
    exp += old_l[prev:]
    if new_l != exp:
        bad.append("G0 golden: re-issued golden is not the kept golden plus exactly the two warning blocks")
    return bad


# ------------------------------------------------------------------ CLI
def check(rev="HEAD"):
    probs = [p for v in chain_check(rev).values() for p in v[0]]
    # new definitions in the chain's pinned files: only _quaidsSlutzkyEigObs (dc22_reach checks it is
    # absent from the frozen set)
    probs += dc22_check(rev)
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
    bad += golden_verify(rev)
    # the earlier issues, at BASE
    o16.install()
    bad += [f"O16 at BASE: {b}" for b in o16.verify_rebuild(BASE)]
    bad += [f"O16 at BASE: {b}" for b in o16.m.verify(BASE)]
    install()
    bad += [f"D-C2.2 at BASE: {b}" for b in t.verify(BASE)]
    for b in bad:
        print(b)
    print(f"O18 verify {'OK' if not bad else 'FAILED'} at {rev}")
    return bad


def main():
    ap = argparse.ArgumentParser()
    sub = ap.add_subparsers(dest="cmd", required=True)
    sub.add_parser("check").add_argument("--rev", default="HEAD")
    r = sub.add_parser("reissue")
    r.add_argument("--decision", default=DECISION)
    r.add_argument("--date", default=DATE)
    sub.add_parser("verify").add_argument("--rev", default="HEAD")
    a = ap.parse_args()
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
        probs = check("HEAD")
        if probs:
            print("\n".join(probs))
            sys.exit("REFUSED: re-issue preconditions fail")
        chain_reissue(a.decision, a.date)
        dc22_reissue(a.decision, a.date)
        return 0
    return 1 if verify(a.rev) else 0


if __name__ == "__main__":
    sys.exit(main())
