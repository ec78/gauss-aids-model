"""Additions-only re-issue of the D-C2.2 freeze manifest (owner-approved,
2026-12-24), modelled on dev/prototypes/aids_direct_lm/sym_reissue_manifest.py
(the A0 symmetry re-issue, PR #18).

EXPERIMENT ONLY. make_freeze_manifest.py (itself a frozen file) hashes the
whole src/ tree and its --verify reports any file under src/ that is not in
the manifest ("new file under src/, not in manifest"). PR #24 (D-C4.3
scenario engine) adds src/quaidsscenario.src and changes no frozen file, so
after it merges the pre-run check of protocol section 11.3 step 1 would
fail on master. This tool adds exactly the files in ADDED to the manifest's
`files` map, and nothing else:

  * every v1 entry and its digest is kept byte for byte (the v1 lines of the
    JSON are unchanged; `groups` and every other v1 key are unchanged);
  * the v1 manifest is kept as FREEZE_MANIFEST.v1.json (digest 0017b9c0...);
  * a `reissues` record (date, decision, reason, previous digest, added
    files with digest and source commit) is appended;
  * make_freeze_manifest.py and the protocol are not edited (both are
    frozen files; the protocol has no re-issue clause to record).

Second re-issue, one pinned modification (owner decision O15, 2026-12-30).
The quaidsFull() G0071 fix (branch ec78/fix-quaidsfull-one-instrument)
changes src/quaidsformula.src, a v1 entry. The owner accepted exactly that
one changed file, pinned by content, on the evidence that no D-C2.4 harness
driver reaches it (dev/ROADMAP.md O15). MODIFIED holds that one entry: the v1 blob it
replaces and the new blob, each by git blob id and LF SHA-256. Nothing else
is loosened: a different change to quaidsformula.src, or any change to any
other v1 file, still fails `check` and `verify`. `reissue-modified` keeps
the first re-issue byte for byte as FREEZE_MANIFEST.r1.json (digest
7d6ffde6...), replaces only that one digest, appends a second `reissues`
record and rewrites the sidecar. `check` also runs the no-reach screen
(see check_no_reach()).

Third re-issue, two pinned modifications (owner decision O16, 2026-12-31).
The "Stone QUAIDS" model label changes src/quaids.src (a v1 entry, which the
D-C2.4 harness does include) and src/quaidsscenario.src (an ADDED entry the
harness does not include). Both changes are additions only and only assign
a label string for linear == 0, maxiter == 1, a combination no harness cell
uses (cells: LA-AIDS linear = 1/maxiter = 1, iterated AIDS, QUAIDS
maxiter = 100); no harness driver compares .model or reads a tier.
MODIFIED_O16 pins both files by content on both sides. `reissue-modified-o16`
keeps the second re-issue byte for byte as FREEZE_MANIFEST.r2.json (digest
ff45d887...), replaces only those two digests, appends a third `reissues`
record and rewrites the sidecar; `check` runs check_o16_reach() (zero
deleted lines, same defined names, lexical harness screen).

Fourth re-issue, four pinned additions (owner decision O17, 2027-01-01).
Stage C of the fresh-user audit (branch ec78/stage-c-api) adds new public
API in new files only and edits no file this manifest records:
src/quaidspost.src, src/quaidsslutzkyfit.src, src/quaidsdata.src (in the
package.json src array) and src/pubtable_quaidsext.src (optional module).
ADDED_O17 pins each by git blob id and LF SHA-256. `reissue-added-o17`
keeps the third re-issue byte for byte as FREEZE_MANIFEST.r3.json (digest
aede2818...), adds exactly those four entries (no digest of any earlier
entry changes), appends a fourth `reissues` record and rewrites the
sidecar. `check` (issue 4, the default) runs check_o17_reach(): the four
files are not among the harness src includes, no harness driver names any
of their files or defined names (comments included), no frozen src/ file
names them outside comments, and the no-shadowing screen covers them
against the v1 entries plus the earlier ADDED file.

Usage (from any directory; needs git on PATH):
  python -I dc2_reissue_manifest.py check   [--rev REV]
  python -I dc2_reissue_manifest.py reissue --decision TEXT --date YYYY-MM-DD [--rev REV]
  python -I dc2_reissue_manifest.py reissue-modified --decision TEXT --date YYYY-MM-DD [--rev REV]
  python -I dc2_reissue_manifest.py reissue-modified-o16 --decision TEXT --date YYYY-MM-DD [--rev REV]
  python -I dc2_reissue_manifest.py reissue-added-o17 --decision TEXT --date YYYY-MM-DD [--rev REV]
  python -I dc2_reissue_manifest.py verify  [--rev REV]

All four hash committed blobs at REV (default HEAD) with CRLF normalized to
LF, the rule of make_freeze_manifest.py, so they are checkout-independent.
`check` and `verify` need a REV that contains the added files (master from
the PR #24 squash merge c81dc7d on); on a revision without them they fail
with "missing", as make_freeze_manifest.py --verify would.

`check` (read only; reads the v1 manifest: FREEZE_MANIFEST.json before the
re-issue, the kept FREEZE_MANIFEST.v1.json after it):
  * the v1 manifest matches V1_DIGEST;
  * every v1 entry hashes at REV to its frozen digest;
  * each ADDED file is under src/, absent from v1, present at REV, and at
    REV has the pinned git blob id and the pinned LF SHA-256 (no source
    commit is read; the commits in ADDED are provenance only);
  * the src/ tree at REV is exactly the v1 src/ entries plus ADDED (another
    new src file fails);
  * no-shadowing guard: no name DEFINED in an added file (`proc ... = name`,
    `struct name {`, `#define name`, `fn name`, `keyword name`) occurs as a
    word, case-insensitively, anywhere in the frozen set (all v1 entries at
    REV). This catches both a redefinition of a frozen name and a frozen
    reference to an added name. It is a lexical screen, not a parser.

Limits (as in the A0 tool). The screen does not see names built by macros
or behaviour reached through global state. For src/quaidsscenario.src the
manual review is: it is not in package.json's frozen-file set, no frozen
file names it, the D-C2.2 harness `#include`s only the src/ files it needs
(section 11.2), and none of its 58 defined names occurs in the frozen set.

`reissue` runs `check`, refuses if FREEZE_MANIFEST.v1.json exists, keeps the
v1 manifest byte for byte, appends the ADDED entries and the record, and
rewrites the sidecar.

`verify` reads the manifest, its sidecar and the kept v1 and r1 copies
from the committed blobs at REV (the same revision it hashes; never the
working tree), checks the sidecar against the manifest, each kept copy
against its recorded digest, that r1 equals v1 plus only the recorded
additions, that the current manifest equals r1 with only the MODIFIED
digests replaced by their pins (two `reissues` records, the first equal to
r1's), and then reruns `check` at REV.

The stock make_freeze_manifest.py --verify reads FREEZE_MANIFEST.json (the
current re-issue) and hashes the working tree, as after the first
re-issue; it passes on the re-issued manifest. The v1 freeze state stays
in FREEZE_MANIFEST.v1.json, which is never edited.

Fifth issue (owner decision O18, 2027-01-01; deferral added after the PR #55
squash merge). Stage D's pinned re-issue is made and verified by
dev/experiments/o18_stage_d_behaviour/reissue_o18.py, and the fifth
`reissues` record says so (`stage` "O18", `tool` that file); the fourth
issue is kept as FREEZE_MANIFEST.r4.json. This tool knows issues 1-4 only,
so when the manifest at REV has exactly five records and the fifth is that
O18 record (_o18_issue), it defers:
  * `verify` runs its own issue 1-4 verify at the O18 tool's BASE (177816f,
    the last master commit where the fourth issue is current), then the O18
    tool's dc22_verify(REV): the kept r4 copy is the BASE manifest, the
    manifest and sidecar are the complete fifth issue rebuilt byte for byte,
    and the state at REV (below);
  * `check` (default `--issue`: 5 for such a manifest, else 4) runs the same
    dc22_verify(REV), so a forged O18 record cannot trigger or satisfy a
    weaker check: the retained v1-r3 copies must be the BASE copies byte for
    byte, the file map is derived from BASE's fourth issue plus the thirteen
    pins (missing, extra and rehashed entries fail), every entry hashes to
    it at REV, the src/ tree is BASE's, and the D-C2.4 reach screen passes.
Issues 1-4 are checked exactly as before; `--issue 2/3/4` still selects the
earlier states.

Sixth issue (owner decision O19, 2027-01-01, stage E). Made and verified by
dev/experiments/o19_stage_e_renames/reissue_o19.py, whose sixth `reissues`
record says so; the fifth issue is kept as FREEZE_MANIFEST.r5.json. When the
manifest at REV has exactly six records, the fifth the O18 one and the sixth
that O19 record (_o19_issue), `verify` runs its own verify at the O19 tool's
BASE (master 67f4808, where the fifth issue is current, so issues 1-5 are
checked there through the O18 deferral above), then the O19 tool's
dc22_verify(REV) (the sixth issue rebuilt byte for byte from BASE plus the
pins, the retained v1-r4 copies, the file map from BASE's fifth issue plus
the pins, the state and the reach screen); `check` (default `--issue` 6 for
such a manifest) runs the same dc22_verify(REV).
"""
import argparse
import hashlib
import importlib.util
import json
import os
import re
import subprocess
import sys

HERE = os.path.dirname(os.path.abspath(__file__))
ROOT = os.path.normpath(os.path.join(HERE, "..", "..", ".."))
MANIFEST = os.path.join(HERE, "FREEZE_MANIFEST.json")
SIDECAR = os.path.join(HERE, "FREEZE_MANIFEST.sha256")
V1_COPY = os.path.join(HERE, "FREEZE_MANIFEST.v1.json")
R1_COPY = os.path.join(HERE, "FREEZE_MANIFEST.r1.json")
R2_COPY = os.path.join(HERE, "FREEZE_MANIFEST.r2.json")
R3_COPY = os.path.join(HERE, "FREEZE_MANIFEST.r3.json")
REL_DIR = "dev/experiments/dc2_size_power_d2"

V1_DIGEST = "0017b9c0a49a99ab384721500bb626907dd8dbe7bb22b7a81ab71d31a7d89219"
# Approved additions, pinned by content: the git blob id and the SHA-256 of
# the LF bytes (the make_freeze_manifest.py rule). The commits are
# provenance only and are never read: PR #24 head 5f04e44 is not reachable
# from master after the squash merge c81dc7d, so a fresh clone lacks it.
ADDED = {
    "src/quaidsscenario.src": dict(
        group="src_tree",
        blob="d28b383dba277288a41c24bf4b94355ef91f9c17",
        sha256="6a4a9de723a1877da003c7f9d5115b95896dc24c4323cc454e5f1a41e27ad1c9",
        provenance={"approvedAt": "5f04e44c58b226808b15295dd370c47d084c8c32 (PR #24 head)",
                    "mergedAs": "c81dc7d (PR #24 squash merge to master)"}),
}
SOURCE_NOTE = "PR #24 (D-C4.3 distributional scenario engine) head"

# First re-issue (additions only, PR #24 / PR #32), kept as FREEZE_MANIFEST.r1.json.
R1_DIGEST = "7d6ffde64873ed466eead99f490a188b96caebd0463378c2e2cc0a518590a089"
# Second re-issue: exactly one pinned modification of a v1 entry (owner
# decision O15, 2026-12-30). Both sides are pinned by content (git blob id
# and LF SHA-256); the commits are provenance only and are never read.
MODIFIED = {
    "src/quaidsformula.src": dict(
        group="src_tree",
        v1_blob="abf27caee24142bfb9e98caa08020e9f4426c5ba",
        v1_sha256="8357607e59292a09e8b50e37e60d6b8c94ee11b4939df5b91bdcca44c4482fef",
        blob="e51e14eb12ebc325aa9af67658a013a87db66dff",
        sha256="de5334ac8487e05d06fb2159b72e5c6e686d3b5d43c021c2241bcf51c401db73",
        provenance={"fix": ("quaidsFull() stopped with error G0071 when instrVars was one instrument "
                            "name longer than 8 characters (CHANGELOG Unreleased, Fixed)"),
                    "branch": "ec78/fix-quaidsfull-one-instrument (commits 0554235, d9b1fbe)",
                    "v1From": "92574e7 (D-C2.3, PR #22)",
                    "decision": "owner decision O15 (2026-12-30), dev/ROADMAP.md"}),
}
# Second re-issue (O15), kept as FREEZE_MANIFEST.r2.json by the third.
R2_DIGEST = "ff45d88733f234c4247b2b22ca4149d5b159a6f735ec80188a0293a6b64f668c"
# Third re-issue: two pinned modifications (owner decision O16, 2026-12-31),
# one v1 entry and one ADDED entry. Both sides pinned by content; the
# commit is provenance only and is never read.
MODIFIED_O16 = {
    "src/quaids.src": dict(
        group="src_tree", entry="v1",
        prev_blob="4c29795a106ecc2de59a0193d3e9a52d8dac4bad",
        prev_sha256="115d0e0bd5d70103e913afcdceb51315daad441964049991c05c3276ac0ebcd1",
        blob="e0615c6963681f51b6fb4a3d0e18626495d6f993",
        sha256="0a8c72e9057a00dec120cded370a52dd72a7cefc922fc64f19de8562458f1bc4"),
    "src/quaidsscenario.src": dict(
        group="src_tree", entry="added",
        prev_blob="d28b383dba277288a41c24bf4b94355ef91f9c17",
        prev_sha256="6a4a9de723a1877da003c7f9d5115b95896dc24c4323cc454e5f1a41e27ad1c9",
        blob="6b910ed3dbfe906f471dc3740567f01df52e33a7",
        sha256="cfc5f9643803918dd1d37bb0e21600132b6ae409b58b7b5a0c727cc7e8636fa0"),
}
O16_PROVENANCE = {"change": ("quaidsFit()/_qsModelName label linear == 0, maxiter == 1 as \"Stone QUAIDS\" "
                             "(tier Experimental) instead of \"LA-AIDS\" (CHANGELOG Unreleased, Changed), and printQuaids' one-step heading for it"),
                  "branch": "ec78/stage-a-docs-correctness (commits 33a8e0e, df16d3e)",
                  "decision": "owner decision O16 (2026-12-31), dev/ROADMAP.md"}
# lexical screen: no harness driver may compare a model label or read a tier
O16_HARNESS_SCREEN = re.compile(r"\.model\s*\$==|\$==\s*[\w.]*\.model\b|\btier\b|_qsTier|_qsModelName|Stone QUAIDS",
                                re.I)

# Third re-issue (O16), kept as FREEZE_MANIFEST.r3.json by the fourth.
R3_DIGEST = "aede2818314a1d110098eb5a8d9caf18617e8768dd047ea62f7612c63f0f5565"
# Fourth re-issue: four pinned additions (owner decision O17, 2027-01-01),
# stage C of the fresh-user audit. New files only; no earlier entry changes.
ADDED_O17 = {
    "src/pubtable_quaidsext.src": dict(group="src_tree", blob="aaa9e957a9da981961a54da2ddc3e3906d13fa96", sha256="46fc0247453447cd745434a454a81c2d3afa25601e47fea73bfd21134a844850"),
    "src/quaidsdata.src": dict(group="src_tree", blob="699c220f2a43ca5910382641b74fba9945ecb0ea", sha256="e1ed6c722f194f17dfa1ea4ca74f153fe66d79f6f2a9a039b1cfe80cf14bd4a8"),
    "src/quaidspost.src": dict(group="src_tree", blob="c5020c805600f6b8a83bdc9d30e7849da322534f", sha256="a990c28571cab212a52bb63a9d5a5ede67467f01033d786065d016262419fb1f"),
    "src/quaidsslutzkyfit.src": dict(group="src_tree", blob="e1cc10ac8982daa51e2c5ae8ce23e87745507a84", sha256="45005d4fbc2940649a5676bce0c47c47344783b5aed133c4a368d301a7bae45a"),
}
O17_PROVENANCE = {"change": ("stage C (additive API) of the fresh-user audit: new public procedures in new "
                             "files only (CHANGELOG Unreleased, Added); no recorded file is edited"),
                  "branch": "ec78/stage-c-api",
                  "decision": "owner decision O17 (2027-01-01), dev/ROADMAP.md"}

# No-reach evidence: the D-C2.4 harness (which runs the D-C2.2 protocol)
# #includes exactly these src/ files, through dc2_includes.inc.
HARNESS_DIR = "dev/experiments/dc2_size_power_d4"
HARNESS_SRC_INCLUDES = ["src/quaids.sdf", "src/quaidsutil.src", "src/quaidsiv.src", "src/quaidselas.src",
                        "src/quaidsslutzky.src", "src/quaids.src", "src/quaidsrobust.src", "src/quaidsendog.src"]
HARNESS_EXT = (".e", ".src", ".inc", ".ps1")
NO_REACH_WORDS = ("quaidsformula", "quaidsFull")

DEF_PATTERNS = (
    re.compile(r"^\s*proc\b[^=\n]*=\s*([A-Za-z_]\w*)", re.I | re.M),
    re.compile(r"^\s*struct\s+([A-Za-z_]\w*)\s*\{", re.I | re.M),
    re.compile(r"^\s*#define\s+([A-Za-z_]\w*)", re.I | re.M),
    re.compile(r"^\s*(?:fn|keyword)\s+([A-Za-z_]\w*)", re.I | re.M),
)


def sha(b):
    return hashlib.sha256(b).hexdigest()


def lf(b):
    return b.replace(b"\r\n", b"\n")


def git(*args, binary=False):
    out = subprocess.run(["git", *args], cwd=ROOT, capture_output=True, check=True)
    return out.stdout if binary else out.stdout.decode("utf-8")


def blob(rev, rel):
    try:
        return lf(git("show", f"{rev}:{rel}", binary=True))
    except subprocess.CalledProcessError:
        return None


def digest_at(rev, rel):
    b = blob(rev, rel)
    return "missing" if b is None else sha(b)


def blob_id_at(rev, rel):
    try:
        return git("rev-parse", f"{rev}:{rel}").strip()
    except subprocess.CalledProcessError:
        return "missing"


def src_tree_at(rev):
    return sorted(p for p in git("ls-tree", "-r", "--name-only", rev, "--", "src/").splitlines() if p)


def read_lf(path):
    with open(path, "rb") as fh:
        return lf(fh.read())


def dump(man):
    # identical to make_freeze_manifest.py's dump(), so v1 lines are unchanged
    return (json.dumps(man, indent=1, sort_keys=False) + "\n").encode("utf-8")


def strip_comments(text):
    # GAUSS /* ... */ blocks and // line comments; lexical, like the screens
    text = re.sub(r"/\*.*?\*/", " ", text, flags=re.S)
    return re.sub(r"//[^\n]*", " ", text)


def defined_names(text):
    return sorted({m.group(1) for p in DEF_PATTERNS for m in p.finditer(text)})


def load_v1():
    path = V1_COPY if os.path.exists(V1_COPY) else MANIFEST
    return path, read_lf(path)


def check(rev="HEAD", verbose=True, v1=None, o16=True, o17=True):
    # o16: check the third-issue (O16) state -- the O16 pins and the O16
    # reach screen. False checks the second-issue (O15) state: quaids.src at
    # its v1 digest and quaidsscenario.src at its first-issue pin.
    # o17 (needs o16): the fourth-issue state -- the ADDED_O17 files are
    # approved additions with their pins and the O17 reach screen.
    o17 = o17 and o16
    problems = []
    say = print if verbose else (lambda *a, **k: None)
    if v1 is None:
        path, v1_bytes = load_v1()
    else:
        path, v1_bytes = v1
    rev_sha = git("rev-parse", rev).strip()
    say(f"v1 manifest: {path if v1 is not None else os.path.relpath(path, ROOT)}")
    say(f"compared revision: {rev} = {rev_sha}")
    if sha(v1_bytes) != V1_DIGEST:
        problems.append(f"v1 manifest digest {sha(v1_bytes)} != {V1_DIGEST}")
    v1 = json.loads(v1_bytes)
    if v1.get("reissues"):
        problems.append("v1 manifest already carries a reissues record")
    say(f"{'OK  ' if not problems else 'FAIL'} v1 digest {sha(v1_bytes)}")
    for rel, digest in sorted(v1["files"].items()):
        now = digest_at(rev, rel)
        if rel in MODIFIED:
            pin = MODIFIED[rel]
            bid = blob_id_at(rev, rel)
            v1_ok = digest == pin["v1_sha256"]
            ok = v1_ok and now == pin["sha256"] and bid == pin["blob"]
            say(f"{'OK  ' if ok else 'FAIL'} modified {rel} ({pin['group']}): v1 sha256 {digest[:12]} "
                f"(pinned v1 {pin['v1_sha256'][:12]}, blob {pin['v1_blob'][:12]}); {rev} blob {bid[:12]} "
                f"sha256 {now[:12]}; approved blob {pin['blob'][:12]} sha256 {pin['sha256'][:12]}")
            if not v1_ok:
                problems.append(f"{rel}: v1 digest {digest[:12]} is not the pinned v1 {pin['v1_sha256'][:12]}")
            elif not ok:
                problems.append(f"{rel}: changed since the freeze and not the approved blob "
                                f"{pin['blob'][:12]} (sha256 {pin['sha256'][:12]}); {rev} has {bid[:12]} ({now[:12]})")
            continue
        if o16 and rel in MODIFIED_O16 and MODIFIED_O16[rel]["entry"] == "v1":
            pin = MODIFIED_O16[rel]
            bid = blob_id_at(rev, rel)
            ok = digest == pin["prev_sha256"] and now == pin["sha256"] and bid == pin["blob"]
            say(f"{'OK  ' if ok else 'FAIL'} O16 modified {rel}: v1 sha256 {digest[:12]} (pinned "
                f"{pin['prev_sha256'][:12]}); {rev} blob {bid[:12]} sha256 {now[:12]}; approved blob "
                f"{pin['blob'][:12]} sha256 {pin['sha256'][:12]}")
            if not ok:
                problems.append(f"{rel}: not the O16-approved blob {pin['blob'][:12]} "
                                f"(sha256 {pin['sha256'][:12]}); {rev} has {bid[:12]} ({now[:12]})")
            continue
        ok = now == digest
        say(f"{'OK  ' if ok else 'FAIL'} {rel}: {now[:12]} {'unchanged' if ok else 'CHANGED'}")
        if not ok:
            problems.append(f"{rel}: changed since the freeze ({now[:12]} != {digest[:12]})")
    for rel, pin in sorted(ADDED.items()):
        now, bid = digest_at(rev, rel), blob_id_at(rev, rel)
        o16pin = MODIFIED_O16.get(rel) if o16 else None
        if o16pin is not None and o16pin["entry"] == "added":
            if o16pin["prev_sha256"] != pin["sha256"] or o16pin["prev_blob"] != pin["blob"]:
                problems.append(f"{rel}: O16 previous pin is not the approved addition")
            pin = o16pin
        ok = (rel.startswith("src/") and rel not in v1["files"]
              and now == pin["sha256"] and bid == pin["blob"])
        say(f"{'OK  ' if ok else 'FAIL'} added {rel} ({pin['group']}): {rev} blob {bid[:12]} sha256 {now[:12]}; "
            f"approved blob {pin['blob'][:12]} sha256 {pin['sha256'][:12]}")
        if not ok:
            problems.append(f"{rel}: added file missing at {rev} or not the approved blob "
                            f"{pin['blob'][:12]} (sha256 {pin['sha256'][:12]})")
    if o17:
        for rel, pin in sorted(ADDED_O17.items()):
            now, bid = digest_at(rev, rel), blob_id_at(rev, rel)
            ok = (rel.startswith("src/") and rel not in v1["files"] and rel not in ADDED
                  and now == pin["sha256"] and bid == pin["blob"])
            say(f"{'OK  ' if ok else 'FAIL'} O17 added {rel}: {rev} blob {bid[:12]} sha256 {now[:12]}; "
                f"approved blob {pin['blob'][:12]} sha256 {pin['sha256'][:12]}")
            if not ok:
                problems.append(f"{rel}: O17 added file missing at {rev} or not the approved blob "
                                f"{pin['blob'][:12]} (sha256 {pin['sha256'][:12]})")
    expected = sorted({r for r in v1["files"] if r.startswith("src/")} | set(ADDED)
                      | (set(ADDED_O17) if o17 else set()))
    actual = src_tree_at(rev)
    extra = [r for r in actual if r not in expected]
    gone = [r for r in expected if r not in actual]
    ok = not extra and not gone
    say(f"{'OK  ' if ok else 'FAIL'} src/ tree at {rev}: {len(actual)} files = v1 src/ entries + added"
        + (f"; unexpected: {', '.join(extra)}" if extra else "")
        + (f"; missing: {', '.join(gone)}" if gone else ""))
    for r in extra:
        problems.append(f"{r}: new file under src/, not an approved addition")
    for r in gone:
        problems.append(f"{r}: expected under src/ at {rev}, missing")
    corpus = "\n".join((blob(rev, r) or b"").decode("utf-8", errors="replace") for r in v1["files"])
    for rel in sorted(ADDED):
        b = blob(rev, rel)
        names = defined_names(b.decode("utf-8", errors="replace")) if b is not None else []
        hits = [n for n in names if re.search(r"(?<![\w])" + re.escape(n) + r"(?![\w])", corpus, re.I)]
        say(f"{'OK  ' if not hits else 'FAIL'} no-shadowing screen {rel}: {len(names)} defined names; "
            f"already in the frozen set: {', '.join(hits) or 'none'}")
        if hits:
            problems.append(f"{rel}: defined name(s) {', '.join(hits)} occur in the frozen set (possible shadowing)")
    problems += check_no_reach(rev, v1, say)
    if o16:
        problems += check_o16_reach(rev, v1, say)
    if o17:
        problems += check_o17_reach(rev, v1, say)
    say("note: hashes, the src/ tree and a lexical screen only; see Limits in the docstring")
    return problems, v1, v1_bytes


def check_no_reach(rev, v1, say):
    """No-reach screen for MODIFIED (lexical, like the shadowing screen).

    * each pinned v1 blob exists and hashes (LF) to its pinned v1 digest;
    * the modified file defines exactly the names its v1 blob defined;
    * dc2_includes.inc #includes exactly HARNESS_SRC_INCLUDES from src/;
    * every harness driver (top-level .e/.src/.inc/.ps1 in HARNESS_DIR)
      #includes only dc2_includes.inc, its own files or tests/quaidsdgp.src,
      has no `library` statement, and does not name quaidsformula or quaidsFull;
    * no src/ file other than the modified one, and not tests/quaidsdgp.src,
      names quaidsformula or quaidsFull (case-insensitive word) outside GAUSS
      comments (src/pubtable_quaids.src names quaidsFull() in its header
      comment only; it is not in the harness include list either).
    """
    problems = []
    if not MODIFIED:
        return problems
    word = re.compile(r"(?<![\w])(?:" + "|".join(NO_REACH_WORDS) + r")(?![\w])", re.I)
    inc = re.compile(r"^\s*#include\s+([^\s;]+)", re.I | re.M)
    lib = re.compile(r"^\s*library\b", re.I | re.M)
    for rel, pin in sorted(MODIFIED.items()):
        try:
            old = lf(git("cat-file", "blob", pin["v1_blob"], binary=True))
        except subprocess.CalledProcessError:
            old = None
        ok = old is not None and sha(old) == pin["v1_sha256"] and v1["files"].get(rel) == pin["v1_sha256"]
        say(f"{'OK  ' if ok else 'FAIL'} pinned v1 blob {pin['v1_blob'][:12]} of {rel} hashes to the v1 entry")
        if not ok:
            problems.append(f"{rel}: pinned v1 blob {pin['v1_blob'][:12]} missing or not the v1 entry")
        new = blob(rev, rel)
        if old is not None and new is not None:
            a = defined_names(old.decode("utf-8", errors="replace"))
            b = defined_names(new.decode("utf-8", errors="replace"))
            ok = a == b
            say(f"{'OK  ' if ok else 'FAIL'} {rel} defines the same {len(b)} names as v1")
            if not ok:
                problems.append(f"{rel}: defined names differ from v1 (added {sorted(set(b) - set(a))}, "
                                f"removed {sorted(set(a) - set(b))})")
    drivers = [p for p in git("ls-tree", "--name-only", rev, "--", HARNESS_DIR + "/").splitlines()
               if p.lower().endswith(HARNESS_EXT)]
    if not drivers:
        problems.append(f"no harness drivers found under {HARNESS_DIR} at {rev}")
    inc_rel = f"{HARNESS_DIR}/dc2_includes.inc"
    allowed_local = {os.path.basename(p).lower() for p in drivers}
    for p in drivers:
        text = (blob(rev, p) or b"").decode("utf-8", errors="replace")
        bad = []
        targets = [t.replace("\\", "/") for t in inc.findall(text)]
        srcs = [os.path.normpath(os.path.join(HARNESS_DIR, t)).replace("\\", "/") for t in targets]
        if p == inc_rel:
            got = [t for t in srcs if t.startswith("src/")]
            if got != HARNESS_SRC_INCLUDES:
                bad.append(f"src includes {got} != {HARNESS_SRC_INCLUDES}")
        for t, full in zip(targets, srcs):
            if full.startswith("src/") and p == inc_rel:
                continue
            if full == "tests/quaidsdgp.src" or ("/" not in t and t.lower() in allowed_local):
                continue
            bad.append(f"includes {t}")
        if p.lower().endswith((".e", ".src", ".inc")) and lib.search(text):
            bad.append("has a library statement")
        hits = sorted({m.group(0) for m in word.finditer(text)})  # comments included: stricter
        if hits:
            bad.append(f"names {', '.join(hits)}")
        say(f"{'OK  ' if not bad else 'FAIL'} no-reach harness driver {p}" + (f": {'; '.join(bad)}" if bad else ""))
        problems += [f"{p}: {b}" for b in bad]
    others = [r for r in src_tree_at(rev) if r not in MODIFIED] + ["tests/quaidsdgp.src"]
    hits = []
    for r in others:
        if word.search(strip_comments((blob(rev, r) or b"").decode("utf-8", errors="replace"))):
            hits.append(r)
    say(f"{'OK  ' if not hits else 'FAIL'} no-reach screen: {len(others) - 1} other src/ files and "
        f"tests/quaidsdgp.src name neither quaidsformula nor quaidsFull outside comments" + (f"; found in {', '.join(hits)}" if hits else ""))
    problems += [f"{r}: names quaidsformula or quaidsFull" for r in hits]
    return problems


def check_o16_reach(rev, v1, say):
    """Reach screen for MODIFIED_O16 (lexical; see the module docstring).

    * each pinned previous blob exists, hashes (LF) to its pinned digest and
      is the digest the earlier issue recorded (v1 entry or ADDED pin);
    * the change from the previous blob to the approved blob deletes no line
      and defines exactly the same names;
    * src/quaidsscenario.src is not among the harness's src includes;
    * no harness driver compares a model label, reads a tier or names the
      new label (O16_HARNESS_SCREEN), comments included.
    """
    problems = []
    for rel, pin in sorted(MODIFIED_O16.items()):
        try:
            old = lf(git("cat-file", "blob", pin["prev_blob"], binary=True))
        except subprocess.CalledProcessError:
            old = None
        recorded = v1["files"].get(rel) if pin["entry"] == "v1" else ADDED.get(rel, {}).get("sha256")
        ok = old is not None and sha(old) == pin["prev_sha256"] and recorded == pin["prev_sha256"]
        say(f"{'OK  ' if ok else 'FAIL'} O16 pinned previous blob {pin['prev_blob'][:12]} of {rel} is the recorded entry")
        if not ok:
            problems.append(f"{rel}: O16 pinned previous blob missing or not the recorded entry")
        num = git("diff", "--numstat", "--no-renames", pin["prev_blob"], pin["blob"]).split()
        dels = int(num[1]) if num else 0
        ok = bool(num) and dels == 0
        say(f"{'OK  ' if ok else 'FAIL'} O16 {rel}: +{num[0] if num else 0} -{dels} lines (additions only)")
        if not ok:
            problems.append(f"{rel}: the O16 change is not additions only")
        new = blob(rev, rel)
        if old is not None and new is not None:
            a = defined_names(old.decode("utf-8", errors="replace"))
            b = defined_names(new.decode("utf-8", errors="replace"))
            ok = a == b
            say(f"{'OK  ' if ok else 'FAIL'} O16 {rel} defines the same {len(b)} names as before")
            if not ok:
                problems.append(f"{rel}: O16 change alters the defined names")
    if "src/quaidsscenario.src" in HARNESS_SRC_INCLUDES:
        problems.append("harness include list names src/quaidsscenario.src")
    drivers = [p for p in git("ls-tree", "--name-only", rev, "--", HARNESS_DIR + "/").splitlines()
               if p.lower().endswith(HARNESS_EXT)]
    hits = []
    for p in drivers:
        text = (blob(rev, p) or b"").decode("utf-8", errors="replace")
        found = sorted({mm.group(0) for mm in O16_HARNESS_SCREEN.finditer(text)})
        if found:
            hits.append(f"{p} ({', '.join(found)})")
    say(f"{'OK  ' if not hits else 'FAIL'} O16 harness screen: {len(drivers)} drivers compare no model label "
        f"and read no tier" + (f"; found in {'; '.join(hits)}" if hits else ""))
    problems += [f"O16 harness screen: {h}" for h in hits]
    return problems


def check_o17_reach(rev, v1, say):
    """Reach and shadowing screen for ADDED_O17 (lexical; see the docstring).

    * no ADDED_O17 file is among the harness's src includes;
    * no name DEFINED in an ADDED_O17 file, and no ADDED_O17 file stem,
      occurs as a word (case-insensitive) in the frozen set: every v1 entry
      and every ADDED file at REV (comments included: stricter);
    * no harness driver (top-level .e/.src/.inc/.ps1 in HARNESS_DIR) names
      an ADDED_O17 file stem or defined name, comments included.
    """
    problems = []
    for rel in sorted(ADDED_O17):
        if rel in HARNESS_SRC_INCLUDES:
            problems.append(f"harness include list names {rel}")
    names, stems = {}, {}
    for rel in sorted(ADDED_O17):
        b = blob(rev, rel)
        names[rel] = defined_names(b.decode("utf-8", errors="replace")) if b is not None else []
        stems[rel] = os.path.splitext(os.path.basename(rel))[0]
    frozen = sorted(set(v1["files"]) | set(ADDED))
    corpus = "\n".join((blob(rev, r) or b"").decode("utf-8", errors="replace") for r in frozen)

    def words_in(text, words):
        return sorted({w for w in words if re.search(r"(?<![\w])" + re.escape(w) + r"(?![\w])", text, re.I)})

    for rel in sorted(ADDED_O17):
        hits = words_in(corpus, names[rel] + [stems[rel]])
        say(f"{'OK  ' if not hits else 'FAIL'} O17 no-shadowing screen {rel}: {len(names[rel])} defined names "
            f"and the file stem; in the frozen set ({len(frozen)} files): {', '.join(hits) or 'none'}")
        if hits:
            problems.append(f"{rel}: name(s) {', '.join(hits)} occur in the frozen set (possible shadowing or reach)")
    drivers = [p for p in git("ls-tree", "--name-only", rev, "--", HARNESS_DIR + "/").splitlines()
               if p.lower().endswith(HARNESS_EXT)]
    if not drivers:
        problems.append(f"no harness drivers found under {HARNESS_DIR} at {rev}")
    every = sorted({w for rel in ADDED_O17 for w in names[rel] + [stems[rel]]})
    found = []
    for p in drivers:
        hits = words_in((blob(rev, p) or b"").decode("utf-8", errors="replace"), every)
        if hits:
            found.append(f"{p} ({', '.join(hits)})")
    say(f"{'OK  ' if not found else 'FAIL'} O17 harness screen: {len(drivers)} drivers name no O17 file or "
        f"defined name" + (f"; found in {'; '.join(found)}" if found else ""))
    problems += [f"O17 harness screen: {f}" for f in found]
    return problems


def reissue_added_o17(decision, date, rev):
    if os.path.exists(R3_COPY):
        sys.exit(f"REFUSED: {R3_COPY} exists; the O17 additions were already re-issued")
    r3_bytes = read_lf(MANIFEST)
    if sha(r3_bytes) != R3_DIGEST:
        sys.exit(f"REFUSED: FREEZE_MANIFEST.json digest {sha(r3_bytes)} is not the third re-issue {R3_DIGEST}")
    problems = check(rev, o16=True, o17=True)[0]
    if problems:
        print("\n".join(problems))
        sys.exit("REFUSED: re-issue preconditions fail")
    man = json.loads(r3_bytes)
    entries = {}
    for rel, pin in sorted(ADDED_O17.items()):
        if rel in man["files"]:
            sys.exit(f"REFUSED: {rel} is already in FREEZE_MANIFEST.json")
        entries[rel] = dict(group=pin["group"], sha256=pin["sha256"], blob=pin["blob"],
                            provenance=O17_PROVENANCE, kind="new file, additions only, pinned by content")
        man["files"][rel] = pin["sha256"]
    man["files"] = dict(sorted(man["files"].items()))
    man["reissues"].append(dict(
        date=date, decision=decision,
        reason=("four pinned additions: new files under src/ (stage C additive API) that "
                "make_freeze_manifest.py --verify would report as not in the manifest; no earlier entry, "
                "digest, seed, gate or design changes, and any other change under src/ still fails"),
        previousManifestSha256=R3_DIGEST,
        previousManifestCopy=f"{REL_DIR}/FREEZE_MANIFEST.r3.json",
        checkedRevision=git("rev-parse", rev).strip(),
        added=entries,
        reachEvidence=("dc2_includes.inc #includes " + ", ".join(HARNESS_SRC_INCLUDES) + " (none of the "
                       "four); no harness driver and no frozen src/ file names any of the four files or any "
                       "name they define (checked by dc2_reissue_manifest.py check)"),
        gCompatNote=("protocol section 8.2 G-COMPAT is unchanged: the run commit is still a branch "
                     "from the freeze commit, where the v1 manifest verifies"),
        hashForm="sha256 of committed blob bytes after CRLF -> LF (the make_freeze_manifest.py rule)",
        tool=f"{REL_DIR}/dc2_reissue_manifest.py"))
    data = dump(man)
    with open(R3_COPY, "wb") as fh:
        fh.write(r3_bytes)
    with open(MANIFEST, "wb") as fh:
        fh.write(data)
    with open(SIDECAR, "w", encoding="utf-8", newline="\n") as fh:
        fh.write(f"{sha(data)}  FREEZE_MANIFEST.json\n")
    print(f"re-issued; new manifest digest {sha(data)}; third re-issue kept as FREEZE_MANIFEST.r3.json ({R3_DIGEST})")


def verify_fourth(man, r3, recs, bad):
    # the current manifest is r3 plus only the ADDED_O17 entries
    rec4 = recs[3]
    if r3.get("reissues") != recs[:3]:
        bad.append("first three reissues records differ from the kept r3 copy")
    if rec4.get("previousManifestSha256") != R3_DIGEST:
        bad.append("fourth reissues record does not name the third re-issue")
    for k, val in r3.items():
        if k not in ("files", "reissues") and man.get(k) != val:
            bad.append(f"key {k!r} differs from the third re-issue")
    if set(man) != set(r3):
        bad.append(f"top-level keys differ from the third re-issue: {sorted(set(man) ^ set(r3))}")
    for rel, h in r3["files"].items():
        if man["files"].get(rel) != h:
            bad.append(f"third-issue entry {rel} changed or removed in the fourth re-issue")
    added = {r: h for r, h in man["files"].items() if r not in r3["files"]}
    recorded = {r: e.get("sha256") for r, e in rec4.get("added", {}).items()}
    pinned = {r: p["sha256"] for r, p in ADDED_O17.items()}
    if added != pinned or recorded != pinned:
        bad.append(f"O17 additions {sorted(added)} differ from the recorded {sorted(recorded)} "
                   f"or the approved {sorted(pinned)}")
    for rel, pin in ADDED_O17.items():
        if rec4.get("added", {}).get(rel, {}).get("blob") != pin["blob"]:
            bad.append(f"{rel}: fourth record does not carry the pinned blob")


def reissue(decision, date, rev):
    if os.path.exists(V1_COPY):
        sys.exit(f"REFUSED: {V1_COPY} exists; the manifest was already re-issued")
    problems, man, v1_bytes = check(rev, o16=False)
    if problems:
        print("\n".join(problems))
        sys.exit("REFUSED: re-issue preconditions fail")
    entries = {}
    for rel, pin in sorted(ADDED.items()):
        entries[rel] = dict(group=pin["group"], sha256=pin["sha256"],
                            sourceCommit=pin["provenance"]["approvedAt"].split()[0],
                            source=SOURCE_NOTE, kind="new file, additions only")
        man["files"][rel] = entries[rel]["sha256"]
    man["files"] = dict(sorted(man["files"].items()))
    man["reissues"] = [dict(
        date=date, decision=decision,
        reason=("additions only: a new file under src/ that make_freeze_manifest.py --verify would "
                "report as not in the manifest; no frozen file, digest, seed, gate or design changes"),
        previousManifestSha256=V1_DIGEST,
        previousManifestCopy=f"{REL_DIR}/FREEZE_MANIFEST.v1.json",
        checkedRevision=git("rev-parse", rev).strip(),
        added=entries,
        groupsNote="the v1 `groups` map is kept unchanged; each added entry records its group",
        gCompatNote=("protocol section 8.2 G-COMPAT is unchanged: the run commit is still a branch "
                     "from the freeze commit, where the v1 manifest verifies"),
        hashForm="sha256 of committed blob bytes after CRLF -> LF (the make_freeze_manifest.py rule)",
        tool=f"{REL_DIR}/dc2_reissue_manifest.py")]
    data = dump(man)
    with open(V1_COPY, "wb") as fh:
        fh.write(v1_bytes)
    with open(MANIFEST, "wb") as fh:
        fh.write(data)
    with open(SIDECAR, "w", encoding="utf-8", newline="\n") as fh:
        fh.write(f"{sha(data)}  FREEZE_MANIFEST.json\n")
    print(f"re-issued; new manifest digest {sha(data)}; v1 kept as FREEZE_MANIFEST.v1.json ({V1_DIGEST})")


def reissue_modified(decision, date, rev):
    if os.path.exists(R1_COPY):
        sys.exit(f"REFUSED: {R1_COPY} exists; the modification was already re-issued")
    r1_bytes = read_lf(MANIFEST)
    if sha(r1_bytes) != R1_DIGEST:
        sys.exit(f"REFUSED: FREEZE_MANIFEST.json digest {sha(r1_bytes)} is not the first re-issue {R1_DIGEST}")
    problems = check(rev, o16=False)[0]
    if problems:
        print("\n".join(problems))
        sys.exit("REFUSED: re-issue preconditions fail")
    man = json.loads(r1_bytes)
    entries = {}
    for rel, pin in sorted(MODIFIED.items()):
        if man["files"].get(rel) != pin["v1_sha256"]:
            sys.exit(f"REFUSED: {rel} in FREEZE_MANIFEST.json is not the pinned v1 digest")
        entries[rel] = dict(group=pin["group"], previousSha256=pin["v1_sha256"], previousBlob=pin["v1_blob"],
                            sha256=pin["sha256"], blob=pin["blob"], provenance=pin["provenance"],
                            kind="modified v1 entry, pinned by content")
        man["files"][rel] = pin["sha256"]
    man["reissues"].append(dict(
        date=date, decision=decision,
        reason=("one pinned modification: src/quaidsformula.src (the quaidsFull() G0071 fix) replaces its v1 "
                "blob; the D-C2.2/D-C2.4 harness never reaches it; every other v1 entry, digest, seed, gate "
                "and design is unchanged, and any other change under src/ still fails"),
        previousManifestSha256=R1_DIGEST,
        previousManifestCopy=f"{REL_DIR}/FREEZE_MANIFEST.r1.json",
        checkedRevision=git("rev-parse", rev).strip(),
        modified=entries,
        noReachEvidence=("dev/experiments/dc2_size_power_d4/dc2_includes.inc #includes only " +
                         ", ".join(HARNESS_SRC_INCLUDES) + " (plus tests/quaidsdgp.src and dc2_lib.src); "
                         "no harness driver and no other src/ file includes quaidsformula.src or names "
                         "quaidsFull; quaidsformula.src defines the same names as its v1 blob "
                         "(checked by dc2_reissue_manifest.py check)"),
        gCompatNote=("protocol section 8.2 G-COMPAT is unchanged: the run commit is still a branch "
                     "from the freeze commit, where the v1 manifest verifies"),
        hashForm="sha256 of committed blob bytes after CRLF -> LF (the make_freeze_manifest.py rule)",
        tool=f"{REL_DIR}/dc2_reissue_manifest.py"))
    data = dump(man)
    with open(R1_COPY, "wb") as fh:
        fh.write(r1_bytes)
    with open(MANIFEST, "wb") as fh:
        fh.write(data)
    with open(SIDECAR, "w", encoding="utf-8", newline="\n") as fh:
        fh.write(f"{sha(data)}  FREEZE_MANIFEST.json\n")
    print(f"re-issued; new manifest digest {sha(data)}; first re-issue kept as FREEZE_MANIFEST.r1.json ({R1_DIGEST})")


def reissue_modified_o16(decision, date, rev):
    if os.path.exists(R2_COPY):
        sys.exit(f"REFUSED: {R2_COPY} exists; the O16 modification was already re-issued")
    r2_bytes = read_lf(MANIFEST)
    if sha(r2_bytes) != R2_DIGEST:
        sys.exit(f"REFUSED: FREEZE_MANIFEST.json digest {sha(r2_bytes)} is not the second re-issue {R2_DIGEST}")
    problems = check(rev, o16=True, o17=False)[0]
    if problems:
        print("\n".join(problems))
        sys.exit("REFUSED: re-issue preconditions fail")
    man = json.loads(r2_bytes)
    entries = {}
    for rel, pin in sorted(MODIFIED_O16.items()):
        if man["files"].get(rel) != pin["prev_sha256"]:
            sys.exit(f"REFUSED: {rel} in FREEZE_MANIFEST.json is not the pinned previous digest")
        entries[rel] = dict(group=pin["group"], entryKind=pin["entry"], previousSha256=pin["prev_sha256"],
                            previousBlob=pin["prev_blob"], sha256=pin["sha256"], blob=pin["blob"],
                            provenance=O16_PROVENANCE, kind="modified entry, pinned by content")
        man["files"][rel] = pin["sha256"]
    man["reissues"].append(dict(
        date=date, decision=decision,
        reason=("two pinned modifications, additions only: src/quaids.src (v1 entry) and src/quaidsscenario.src "
                "(first re-issue addition) label linear == 0, maxiter == 1 as \"Stone QUAIDS\"; no harness cell "
                "uses that combination and no harness driver compares a model label or reads a tier; every "
                "other entry, digest, seed, gate and design is unchanged, and any other change under src/ "
                "still fails"),
        previousManifestSha256=R2_DIGEST,
        previousManifestCopy=f"{REL_DIR}/FREEZE_MANIFEST.r2.json",
        checkedRevision=git("rev-parse", rev).strip(),
        modified=entries,
        reachEvidence=("dc2_includes.inc #includes " + ", ".join(HARNESS_SRC_INCLUDES) + " (not "
                       "quaidsscenario.src); dc2_lib.src cells set linear = 1/maxiter = 1, linear = 1/maxiter "
                       "= 100 and linear = 0/maxiter = 100 only; .model appears in the harness only as a print "
                       "label (dc2_prereq.e) on linear = 1 cells; the analyzers key models by integer codes; "
                       "both changes are additions only with unchanged defined names (checked by "
                       "dc2_reissue_manifest.py check)"),
        gCompatNote=("protocol section 8.2 G-COMPAT is unchanged: the run commit is still a branch "
                     "from the freeze commit, where the v1 manifest verifies"),
        hashForm="sha256 of committed blob bytes after CRLF -> LF (the make_freeze_manifest.py rule)",
        tool=f"{REL_DIR}/dc2_reissue_manifest.py"))
    data = dump(man)
    with open(R2_COPY, "wb") as fh:
        fh.write(r2_bytes)
    with open(MANIFEST, "wb") as fh:
        fh.write(data)
    with open(SIDECAR, "w", encoding="utf-8", newline="\n") as fh:
        fh.write(f"{sha(data)}  FREEZE_MANIFEST.json\n")
    print(f"re-issued; new manifest digest {sha(data)}; second re-issue kept as FREEZE_MANIFEST.r2.json ({R2_DIGEST})")


def verify_additions(r1, v1, rec, bad):
    # the first re-issue (r1) is v1 plus only the recorded, approved additions
    for k, val in v1.items():
        if k != "files" and r1.get(k) != val:
            bad.append(f"key {k!r} of the first re-issue differs from v1")
    for rel, h in v1["files"].items():
        if r1["files"].get(rel) != h:
            bad.append(f"v1 entry {rel} changed or removed in the first re-issue")
    added = {r: h for r, h in r1["files"].items() if r not in v1["files"]}
    recorded = {r: e["sha256"] for r, e in rec["added"].items()}
    if added != recorded or set(added) != set(ADDED):
        bad.append(f"additions {sorted(added)} differ from the recorded/approved {sorted(recorded)}")
    if set(r1) - set(v1) != {"reissues"}:
        bad.append(f"new top-level keys other than reissues: {sorted(set(r1) - set(v1) - {'reissues'})}")


def verify_second(man, r1, v1, rec1, rec2, bad):
    # `man` (the second re-issue) is r1 with only the MODIFIED digests replaced
    if rec2["previousManifestSha256"] != R1_DIGEST:
        bad.append("second reissues record does not name the first re-issue")
    if r1.get("reissues") != [rec1]:
        bad.append("first reissues record differs from the kept r1 copy")
    verify_additions(r1, v1, rec1, bad)
    for k, val in r1.items():
        if k not in ("files", "reissues") and man.get(k) != val:
            bad.append(f"key {k!r} differs from the first re-issue")
    if set(man) != set(r1):
        bad.append(f"top-level keys differ from the first re-issue: {sorted(set(man) ^ set(r1))}")
    if set(man["files"]) != set(r1["files"]):
        bad.append("file set differs from the first re-issue")
    changed = {r for r in r1["files"] if man["files"].get(r) != r1["files"][r]}
    if changed != set(MODIFIED):
        bad.append(f"changed entries {sorted(changed)} differ from the approved {sorted(MODIFIED)}")
    mod = rec2.get("modified", {})
    if set(mod) != set(MODIFIED):
        bad.append(f"recorded modifications {sorted(mod)} differ from the approved {sorted(MODIFIED)}")
    for rel, pin in MODIFIED.items():
        e = mod.get(rel, {})
        if (r1["files"].get(rel) != pin["v1_sha256"] or man["files"].get(rel) != pin["sha256"]
                or e.get("previousSha256") != pin["v1_sha256"] or e.get("sha256") != pin["sha256"]
                or e.get("previousBlob") != pin["v1_blob"] or e.get("blob") != pin["blob"]):
            bad.append(f"{rel}: manifest or record does not carry the pinned v1 -> new digests")


def verify_third(man, r2, recs, bad):
    # the current manifest is r2 with only the MODIFIED_O16 digests replaced
    rec3 = recs[2]
    if r2.get("reissues") != recs[:2]:
        bad.append("first two reissues records differ from the kept r2 copy")
    if rec3["previousManifestSha256"] != R2_DIGEST:
        bad.append("third reissues record does not name the second re-issue")
    for k, val in r2.items():
        if k not in ("files", "reissues") and man.get(k) != val:
            bad.append(f"key {k!r} differs from the second re-issue")
    if set(man) != set(r2) or set(man["files"]) != set(r2["files"]):
        bad.append("top-level keys or file set differ from the second re-issue")
    changed = {r for r in r2["files"] if man["files"].get(r) != r2["files"][r]}
    if changed != set(MODIFIED_O16):
        bad.append(f"O16 changed entries {sorted(changed)} differ from the approved {sorted(MODIFIED_O16)}")
    mod = rec3.get("modified", {})
    if set(mod) != set(MODIFIED_O16):
        bad.append(f"O16 recorded modifications {sorted(mod)} differ from the approved {sorted(MODIFIED_O16)}")
    for rel, pin in MODIFIED_O16.items():
        e = mod.get(rel, {})
        if (r2["files"].get(rel) != pin["prev_sha256"] or man["files"].get(rel) != pin["sha256"]
                or e.get("previousSha256") != pin["prev_sha256"] or e.get("sha256") != pin["sha256"]
                or e.get("previousBlob") != pin["prev_blob"] or e.get("blob") != pin["blob"]):
            bad.append(f"{rel}: manifest or record does not carry the pinned O16 digests")


O18_TOOL = "dev/experiments/o18_stage_d_behaviour/reissue_o18.py"


def _o18_issue(man):
    """the manifest's current issue is the O18 fifth issue (its own record says so)"""
    recs = man.get("reissues", [])
    return len(recs) == 5 and recs[4].get("stage") == "O18" and recs[4].get("tool") == O18_TOOL


def _o18():
    mod = sys.modules.get("reissue_o18")
    if mod is None:
        spec = importlib.util.spec_from_file_location("reissue_o18", os.path.join(ROOT, O18_TOOL))
        mod = importlib.util.module_from_spec(spec)
        sys.modules["reissue_o18"] = mod
        spec.loader.exec_module(mod)
    return mod


O19_TOOL = "dev/experiments/o19_stage_e_renames/reissue_o19.py"


def _o19_issue(man):
    """the manifest's current issue is the O19 sixth issue (its own records say so)"""
    recs = man.get("reissues", [])
    return (len(recs) == 6 and recs[4].get("stage") == "O18" and recs[4].get("tool") == O18_TOOL
            and recs[5].get("stage") == "O19" and recs[5].get("tool") == O19_TOOL)


def _o19():
    mod = sys.modules.get("reissue_o19")
    if mod is None:
        spec = importlib.util.spec_from_file_location("reissue_o19", os.path.join(ROOT, O19_TOOL))
        mod = importlib.util.module_from_spec(spec)
        sys.modules["reissue_o19"] = mod
        spec.loader.exec_module(mod)
    return mod


def verify_o19(rev, man, side):
    o19 = _o19()
    print(f"sixth issue (O19): issues 1-5 are verified at {o19.BASE[:12]}, the sixth by {O19_TOOL}")
    bad = [f"issues 1-5 at {o19.BASE[:12]}: {b}" for b in verify(o19.BASE)]
    bad += o19.dc22_verify(rev)
    for b in dict.fromkeys(bad):
        print(b)
    print(f"manifest {'OK' if not bad else 'FAILED'} against committed blobs at {rev} "
          f"({len(man['files'])} files; sidecar {side}; sixth issue O19, verified by {O19_TOOL})")
    return bad


def verify_o18(rev, man, side):
    o18 = _o18()
    print(f"fifth issue (O18): issues 1-4 are verified at {o18.BASE[:12]}, the fifth by {O18_TOOL}")
    bad = [f"issues 1-4 at {o18.BASE[:12]}: {b}" for b in verify(o18.BASE)]
    bad += o18.dc22_verify(rev)
    for b in dict.fromkeys(bad):
        print(b)
    print(f"manifest {'OK' if not bad else 'FAILED'} against committed blobs at {rev} "
          f"({len(man['files'])} files; sidecar {side}; fifth issue O18, verified by {O18_TOOL})")
    return bad


def check_issue(rev="HEAD", issue=None):
    """`check` for an issue: None = the manifest's current one (5 for the O18
    fifth issue, which defers to reissue_o18.py dc22_verify, else 4). Issue 5
    runs the complete fifth-issue verify, not a state check on the
    candidate's own entries, so a forged O18 record can neither trigger a
    weaker check nor satisfy it"""
    if issue is None:
        cur = blob(rev, f"{REL_DIR}/FREEZE_MANIFEST.json")
        cur_man = json.loads(cur) if cur is not None else {}
        issue = 6 if _o19_issue(cur_man) else 5 if _o18_issue(cur_man) else 4
    if issue == 6:
        print(f"sixth issue (O19): {rev} is checked by {O19_TOOL} (dc22_verify: the rebuilt sixth issue, "
              f"the retained copies, the file map from BASE plus the pins, and the state)")
        return _o19().dc22_verify(rev)
    if issue == 5:
        print(f"fifth issue (O18): {rev} is checked by {O18_TOOL} (dc22_verify: the rebuilt fifth issue, "
              f"the retained copies, the file map from BASE plus the pins, and the state)")
        return _o18().dc22_verify(rev)
    return check(rev, o16=issue >= 3, o17=issue == 4)[0]


def verify(rev="HEAD"):
    # The manifest, its sidecar and the kept v1, r1 and r2 copies are read
    # from the same committed revision whose blobs are hashed, never from the
    # working tree. Two records: current = second re-issue (O15). Three
    # records: current = third re-issue (O16), r2 = second re-issue.
    bad = []
    man_bytes = blob(rev, f"{REL_DIR}/FREEZE_MANIFEST.json")
    side_bytes = blob(rev, f"{REL_DIR}/FREEZE_MANIFEST.sha256")
    v1_bytes = blob(rev, f"{REL_DIR}/FREEZE_MANIFEST.v1.json")
    r1_bytes = blob(rev, f"{REL_DIR}/FREEZE_MANIFEST.r1.json")
    r2_bytes = blob(rev, f"{REL_DIR}/FREEZE_MANIFEST.r2.json")
    r3_bytes = blob(rev, f"{REL_DIR}/FREEZE_MANIFEST.r3.json")
    if man_bytes is None or side_bytes is None:
        print(f"manifest FAILED: FREEZE_MANIFEST.json or its sidecar is not committed at {rev}")
        return ["missing manifest or sidecar"]
    side = side_bytes.split()[0].decode()
    if sha(man_bytes) != side:
        bad.append("manifest does not match its sidecar")
    man = json.loads(man_bytes)
    if _o19_issue(man):
        return bad + verify_o19(rev, man, side)
    if _o18_issue(man):
        return bad + verify_o18(rev, man, side)
    recs = man.get("reissues", [])
    if (v1_bytes is None or r1_bytes is None or len(recs) not in (2, 3, 4)
            or (len(recs) >= 3 and r2_bytes is None) or (len(recs) == 4 and r3_bytes is None)):
        bad.append(f"expected two reissues records (or three with FREEZE_MANIFEST.r2.json, or four with "
                   f"FREEZE_MANIFEST.r2.json and FREEZE_MANIFEST.r3.json) and the kept "
                   f"FREEZE_MANIFEST.v1.json and FREEZE_MANIFEST.r1.json at {rev}")
    else:
        v1, r1 = json.loads(v1_bytes), json.loads(r1_bytes)
        rec1, rec2 = recs[0], recs[1]
        if sha(v1_bytes) != rec1["previousManifestSha256"] or rec1["previousManifestSha256"] != V1_DIGEST:
            bad.append("kept v1 copy does not match the recorded digest")
        if sha(r1_bytes) != rec2["previousManifestSha256"]:
            bad.append("kept r1 copy does not match the recorded digest")
        if len(recs) == 2:
            verify_second(man, r1, v1, rec1, rec2, bad)
        else:
            if sha(r2_bytes) != recs[2]["previousManifestSha256"]:
                bad.append("kept r2 copy does not match the recorded digest")
            r2 = json.loads(r2_bytes)
            verify_second(r2, r1, v1, rec1, rec2, bad)
            if len(recs) == 3:
                verify_third(man, r2, recs, bad)
            else:
                if sha(r3_bytes) != recs[3]["previousManifestSha256"]:
                    bad.append("kept r3 copy does not match the recorded digest")
                r3 = json.loads(r3_bytes)
                verify_third(r3, r2, recs[:3], bad)
                verify_fourth(man, r3, recs, bad)
    # the checks of the issue the manifest is at: four records = O17 pins and
    # screen; three records = O16 pins and screen; two records = the O15
    # state (O15 pins, no O16 screen)
    problems = check(rev, verbose=False,
                     v1=(f"{rev}:{REL_DIR}/FREEZE_MANIFEST.v1.json", v1_bytes) if v1_bytes is not None else None,
                     o16=len(recs) >= 3, o17=len(recs) == 4)[0]
    bad += problems
    for rel, digest in sorted(man["files"].items()):
        if digest_at(rev, rel) != digest:
            bad.append(f"hash mismatch {rel} at {rev}")
    for b in dict.fromkeys(bad):
        print(b)
    print(f"manifest {'OK' if not bad else 'FAILED'} against committed blobs at {rev} "
          f"({len(man['files'])} files; sidecar {side})")
    return bad


def main():
    ap = argparse.ArgumentParser()
    sub = ap.add_subparsers(dest="cmd", required=True)
    c = sub.add_parser("check")
    c.add_argument("--rev", default="HEAD")
    c.add_argument("--issue", type=int, choices=(2, 3, 4, 5, 6), default=None,
                   help="default: 6 if the manifest at REV is the O19 sixth issue, 5 if the O18 fifth issue, "
                        "else 4; 6: the O19 state (reissue_o19.py dc22_verify); 5: the O18 state "
                        "(reissue_o18.py dc22_verify); 4: the O17 state; 3: the O16 state and its pins; "
                        "2: the O15 state")
    r = sub.add_parser("reissue")
    r.add_argument("--decision", required=True)
    r.add_argument("--date", required=True)
    r.add_argument("--rev", default="HEAD")
    m = sub.add_parser("reissue-modified")
    m.add_argument("--decision", required=True)
    m.add_argument("--date", required=True)
    m.add_argument("--rev", default="HEAD")
    o = sub.add_parser("reissue-modified-o16")
    o.add_argument("--decision", required=True)
    o.add_argument("--date", required=True)
    o.add_argument("--rev", default="HEAD")
    o17 = sub.add_parser("reissue-added-o17")
    o17.add_argument("--decision", required=True)
    o17.add_argument("--date", required=True)
    o17.add_argument("--rev", default="HEAD")
    v = sub.add_parser("verify")
    v.add_argument("--rev", default="HEAD")
    a = ap.parse_args()
    if a.cmd == "check":
        problems = check_issue(a.rev, a.issue)
        for p in problems:
            print(p)
        print("check " + ("FAILED" if problems else "OK: re-issue preconditions hold"))
        return 1 if problems else 0
    if a.cmd == "reissue":
        reissue(a.decision, a.date, a.rev)
        return 0
    if a.cmd == "reissue-modified":
        reissue_modified(a.decision, a.date, a.rev)
        return 0
    if a.cmd == "reissue-modified-o16":
        reissue_modified_o16(a.decision, a.date, a.rev)
        return 0
    if a.cmd == "reissue-added-o17":
        reissue_added_o17(a.decision, a.date, a.rev)
        return 0
    return 1 if verify(a.rev) else 0


if __name__ == "__main__":
    sys.exit(main())
